# The public R functions: accosts() on RasterLayers and accumcosts() on files.

to_raster <- function(m) {
  r <- raster::raster(nrows = nrow(m), ncols = ncol(m), xmn = 0, xmx = ncol(m), ymn = 0, ymx = nrow(m),
                      crs = "+proj=utm +zone=31 +datum=WGS84 +units=m")
  raster::setValues(r, as.vector(t(m)))
}
as_matrix <- function(layer) matrix(raster::values(layer), raster::nrow(layer), byrow = TRUE)

test_that("only accosts and accumcosts are exported", {
  expect_setequal(getNamespaceExports("rtravelcost")[!startsWith(getNamespaceExports("rtravelcost"), ".")],
                  c("accosts", "accumcosts"))
})

test_that("accosts() on RasterLayers matches the core computation", {
  case <- random_case(12, 15, n_targets = 3, seed = 21)
  res <- accosts(to_raster(case$friction), to_raster(case$targets), 8)
  expect_s4_class(res, "RasterStack")
  expect_equal(raster::nlayers(res), 2)
  ref <- run_accost(case$friction, case$targets, directions = 8)
  expect_equal(as_matrix(res[[1]]), ref$cost, tolerance = 1e-12)
  expect_equal(as_matrix(res[[2]]), ref$zone)
})

test_that("accosts() passes nblocks and wrapping through", {
  case <- random_case(12, 12, n_targets = 3, seed = 22)
  res <- accosts(to_raster(case$friction), to_raster(case$targets), 4, nblocks = 3, rollX = TRUE, rollY = TRUE)
  ref <- run_accost(case$friction, case$targets, directions = 4, rollX = TRUE, rollY = TRUE)
  expect_equal(as_matrix(res[[1]]), ref$cost, tolerance = 1e-12)
})

test_that("the README example runs", {
  x <- to_raster(matrix(c(2, 2, 1, 1, 5, 5, 5,
                          2, 2, 8, 8, 5, 2, 1,
                          7, 1, 1, 8, 2, 2, 2,
                          8, 7, 8, 8, 8, 8, 5,
                          8, 8, 1, 1, 5, 3, 9,
                          8, 1, 1, 2, 5, 3, 9), 6, 7, byrow = TRUE))
  y <- to_raster(matrix(NA, 6, 7)); y[5 * 7 - 1] <- 10  # row 5, column 6
  result <- accosts(x, y, 4, 1, FALSE, FALSE)
  expect_equal(as_matrix(result[[1]])[5, 6], 0)
  expect_true(all(as_matrix(result[[2]]) == 10))
})

test_that("accumcosts() writes both rasters and returns them", {
  dir <- withr::local_tempdir()
  case <- random_case(10, 12, n_targets = 3, seed = 23)
  friction <- round(case$friction, 3)
  f <- write_asc(file.path(dir, "f.asc"), friction)
  t <- write_asc(file.path(dir, "t.asc"), case$targets)
  out <- file.path(dir, c("cost.tif", "zone.tif"))
  res <- accumcosts(f, t, 8, outputpath1 = out[1], outputpath2 = out[2])
  expect_true(all(file.exists(out)))
  expect_s4_class(res, "RasterStack")
  ref <- run_accost(friction, case$targets, directions = 8)
  expect_equal(as_matrix(res[[1]]), ref$cost, tolerance = 1e-6)  # Float32 file
  expect_equal(as_matrix(res[[2]]), ref$zone)
})

test_that("accumcosts() checks that the inputs exist", {
  expect_error(accumcosts("no_such_friction.tif", "no_such_targets.tif"), "friction file is invalid")
})

test_that("directions defaults to 8 when omitted", {
  # S4 methods with extra arguments run inside .local(): a default set only on the method was never
  # used, and omitting `directions` failed with "argument is missing".
  case <- random_case(8, 9, n_targets = 2, seed = 24)
  ref <- run_accost(case$friction, case$targets, directions = 8)
  res <- accosts(to_raster(case$friction), to_raster(case$targets))
  expect_equal(as_matrix(res[[1]]), ref$cost, tolerance = 1e-12)
  dir <- withr::local_tempdir()
  f <- write_asc(file.path(dir, "f.asc"), round(case$friction, 3))
  t <- write_asc(file.path(dir, "t.asc"), case$targets)
  res <- accumcosts(f, t, outputpath1 = file.path(dir, "c.tif"), outputpath2 = file.path(dir, "z.tif"))
  expect_equal(as_matrix(res[[2]]), ref$zone)
})
