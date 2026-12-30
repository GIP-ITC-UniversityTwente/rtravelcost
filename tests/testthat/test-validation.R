# Input validation in R and for target raster files (R7).

asc_lines <- function(m, xll = 0, nodata = "-9999") {
  c(paste("ncols", ncol(m)), paste("nrows", nrow(m)), paste("xllcorner", xll), "yllcorner 0", "cellsize 1",
    if (!is.null(nodata)) paste("NODATA_value", nodata),
    apply(m, 1, paste, collapse = " "))
}

test_that("directions, nblocks, rollX and rollY are checked in every method", {
  dir <- withr::local_tempdir()
  case <- random_case(6, 6, n_targets = 2, seed = 41)
  sr <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 6, crs = "")
  terra::values(sr) <- as.vector(t(case$friction))
  st <- terra::rast(sr); terra::values(st) <- as.vector(t(case$targets))
  f <- write_asc(file.path(dir, "f.asc"), case$friction)
  t <- write_asc(file.path(dir, "t.asc"), case$targets)
  outs <- file.path(dir, c("c.tif", "z.tif"))
  calls <- list(
    spat   = function(...) accosts(sr, st, ...),
    raster = function(...) accosts(raster::raster(sr), raster::raster(st), ...),
    files  = function(...) accosts(f, t, ..., outputpath1 = outs[1], outputpath2 = outs[2]),
    accum  = function(...) accumcosts(f, t, ..., outputpath1 = outs[1], outputpath2 = outs[2]))
  for (run in calls) {
    expect_error(run(directions = 6), "`directions` must be one of 4, 8, 16, 20, 24 or 32")
    expect_error(run(directions = NA), "`directions` must be one of")
    expect_error(run(directions = c(4, 8)), "`directions` must be one of")
    expect_error(run(directions = "8"), "`directions` must be one of")
    expect_error(run(nblocks = 0), "`nblocks` must be a whole number of at least 1")
    expect_error(run(nblocks = NA), "`nblocks` must be a whole number")
    expect_error(run(nblocks = 1.5), "`nblocks` must be a whole number")
    expect_error(run(rollX = NA), "`rollX` must be TRUE or FALSE")
    expect_error(run(rollY = "yes"), "`rollY` must be TRUE or FALSE")
    expect_error(run(rollY = c(TRUE, FALSE)), "`rollY` must be TRUE or FALSE")
    expect_silent(run(rollX = 1, rollY = 0))  # 0/1, as the old documentation used, still work
  }
})

test_that("RasterLayer friction and targets must share the grid, and a CRS mismatch warns", {
  case <- random_case(6, 6, n_targets = 2, seed = 42)
  x <- raster::raster(nrows = 6, ncols = 6, xmn = 0, xmx = 6, ymn = 0, ymx = 6,
                      crs = "+proj=utm +zone=31 +datum=WGS84 +units=m +no_defs")
  x[] <- as.vector(t(case$friction))
  y <- x; y[] <- as.vector(t(case$targets))
  expect_error(accosts(x, raster::crop(y, raster::extent(0, 5, 0, 6))), "same extent")
  y2 <- y; raster::crs(y2) <- "+proj=utm +zone=32 +datum=WGS84 +units=m +no_defs"
  expect_warning(accosts(x, y2), "different coordinate reference systems")
  sx <- terra::rast(x); sy <- terra::rast(y2)
  expect_warning(accosts(sx, sy), "different coordinate reference systems")
})

test_that("a target raster file must be on the friction's grid", {
  dir <- withr::local_tempdir()
  m <- matrix(1, 4, 5)
  tg <- matrix(-9999, 4, 5); tg[2, 2] <- 7
  f <- write_asc(file.path(dir, "f.asc"), m)
  writeLines(asc_lines(tg[, 1:4]), file.path(dir, "small.asc"))
  writeLines(asc_lines(cbind(tg, -9999)), file.path(dir, "large.asc"))
  writeLines(asc_lines(tg, xll = 2), file.path(dir, "shifted.asc"))
  run <- function(t) accosts(f, file.path(dir, t), outputpath1 = file.path(dir, "c.tif"),
                             outputpath2 = file.path(dir, "z.tif"))
  expect_error(run("small.asc"), "target raster has 4 rows x 4 columns, the friction 4 x 5")
  expect_error(run("large.asc"), "target raster has 4 rows x 6 columns")
  expect_error(run("shifted.asc"), "extent or resolution differs")
  expect_false(any(file.exists(file.path(dir, c("c.tif", "z.tif")))))
})

test_that("a target raster without nodata, where every cell would be a target, is rejected", {
  dir <- withr::local_tempdir()
  f <- write_asc(file.path(dir, "f.asc"), matrix(1, 4, 5))
  tg <- matrix(0, 4, 5); tg[2, 2] <- 7
  writeLines(asc_lines(tg, nodata = NULL), file.path(dir, "t.asc"))
  expect_error(accosts(f, file.path(dir, "t.asc")), "no nodata value, so all of its 20 cells are targets")
  # With the background as nodata it works
  writeLines(asc_lines(tg, nodata = "0"), file.path(dir, "t0.asc"))
  res <- accosts(f, file.path(dir, "t0.asc"))
  expect_true(all(terra::values(res$target) == 7))
})

test_that("the two output paths must be different files, however they are written", {
  dir <- withr::local_tempdir()
  withr::local_dir(dir)
  case <- random_case(4, 4, n_targets = 1, seed = 43)
  f <- write_asc("f.asc", case$friction)
  t <- write_asc("t.asc", case$targets)
  expect_error(accosts(f, t, outputpath1 = "out.tif", outputpath2 = "./out.tif"), "must be different files")
  expect_error(accumcosts(f, t, outputpath1 = file.path(dir, "out.tif"), outputpath2 = "out.tif"),
               "must be different files")
})
