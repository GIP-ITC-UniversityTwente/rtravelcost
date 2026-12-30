# accosts() on terra objects: SpatRaster friction with SpatRaster, SpatVector or sf targets (D1).

# PROJ strings rather than EPSG codes: they need no proj.db, so the tests do not depend on how the
# PROJ used by terra and sf is set up (a PROJ_LIB from another installation breaks EPSG lookups).
UTM31 <- "+proj=utm +zone=31 +datum=WGS84 +units=m +no_defs"
LONLAT <- "+proj=longlat +datum=WGS84 +no_defs"

spat <- function(m, crs = UTM31, xmin = 0, ymin = 0, res = 1) {
  r <- terra::rast(nrows = nrow(m), ncols = ncol(m), xmin = xmin, xmax = xmin + ncol(m) * res,
                   ymin = ymin, ymax = ymin + nrow(m) * res, crs = crs)
  terra::values(r) <- as.vector(t(m))
  r
}
spat_matrix <- function(r) terra::as.matrix(r, wide = TRUE)

test_that("SpatRaster friction and targets give a SpatRaster that matches the core computation", {
  case <- random_case(12, 15, n_targets = 3, seed = 31)
  res <- accosts(spat(case$friction), spat(case$targets), 8)
  expect_s4_class(res, "SpatRaster")
  expect_equal(names(res), c("cost", "target"))
  expect_true(terra::compareGeom(res, spat(case$friction)))
  ref <- run_accost(case$friction, case$targets, directions = 8)
  expect_equal(spat_matrix(res$cost), ref$cost, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(spat_matrix(res$target), ref$zone, ignore_attr = TRUE)
})

test_that("SpatRaster and RasterLayer methods agree, including tiling, wrapping and lon/lat", {
  case <- random_case(9, 18, n_targets = 4, seed = 32)
  f <- spat(case$friction, crs = LONLAT, xmin = -180, ymin = -90, res = 20)  # a global grid
  t <- spat(case$targets, crs = LONLAT, xmin = -180, ymin = -90, res = 20)
  a <- accosts(f, t, 16, nblocks = 3, rollX = TRUE, rollY = TRUE)
  b <- accosts(raster::raster(f), raster::raster(t), 16, nblocks = 3, rollX = TRUE, rollY = TRUE)
  expect_s4_class(b, "RasterStack")
  expect_equal(unname(terra::values(a)), unname(raster::values(b)))
  ref <- run_accost(case$friction, case$targets, directions = 16, res = 20, latlon = TRUE,
                    xmin = -180, ymax = 90, rollX = TRUE, rollY = TRUE)
  expect_equal(spat_matrix(a$cost), ref$cost, ignore_attr = TRUE)
})

test_that("SpatVector point targets give the same result as raster targets", {
  case <- random_case(10, 12, n_targets = 3, seed = 33)
  idx <- which(!is.na(case$targets), arr.ind = TRUE)
  pts <- terra::vect(cbind(idx[, "col"] - 0.5, nrow(case$targets) - idx[, "row"] + 0.5),
                     atts = data.frame(id = case$targets[idx], name = "t"), crs = UTM31)
  f <- spat(case$friction)
  expect_equal(terra::values(accosts(f, pts, 8, field = "id")),
               terra::values(accosts(f, spat(case$targets), 8)))
})

test_that("SpatVector polygon targets are burned as accumcosts() burns a vector file", {
  dir <- withr::local_tempdir()
  case <- random_case(10, 12, n_targets = 1, nodata_frac = 0, seed = 34)
  friction <- round(case$friction, 3)
  gj <- file.path(dir, "poly.geojson")
  writeLines(c('{"type": "FeatureCollection", "features": [',
               '{"type": "Feature", "properties": {"id": 3}, "geometry": {"type": "Polygon",',
               ' "coordinates": [[[1.2, 1.3], [4.7, 1.1], [3.9, 4.6], [1.2, 1.3]]]}},',
               '{"type": "Feature", "properties": {"id": 8}, "geometry": {"type": "Polygon",',
               ' "coordinates": [[[7.5, 6.5], [11.5, 6.2], [11.2, 9.6], [8.1, 9.1], [7.5, 6.5]]]}}',
               ']}'), gj)
  f <- write_asc(file.path(dir, "f.asc"), friction)
  files <- run_accosts_files(f, gj, nrow(friction), ncol(friction), dir, directions = 8, field = "id")
  # The .asc has no CRS, so neither path reprojects the GeoJSON
  mem <- accosts(spat(friction, crs = ""), terra::vect(gj), 8, field = "id")
  expect_equal(spat_matrix(mem$target), files$zone, ignore_attr = TRUE)
  expect_equal(spat_matrix(mem$cost), files$cost, tolerance = 1e-5, ignore_attr = TRUE)
  expect_setequal(unique(as.vector(files$zone)), c(3, 8))
})

test_that("vector targets in another CRS are projected to the friction's CRS", {
  # 100 m cells just north of the equator on the central meridian of UTM zone 31 (3 E)
  f <- terra::rast(nrows = 10, ncols = 10, xmin = 500000, xmax = 501000, ymin = 0, ymax = 1000,
                   crs = UTM31, vals = 1)
  pt <- terra::vect(cbind(3.004, 0.004), atts = data.frame(id = 7), crs = LONLAT)
  res <- accosts(f, pt, 8, field = "id")
  expect_equal(unname(which(spat_matrix(res$cost) == 0, arr.ind = TRUE)), matrix(c(6, 5), 1))
})

test_that("sf targets work like SpatVector targets", {
  skip_if_not_installed("sf")
  case <- random_case(8, 9, n_targets = 2, seed = 35)
  idx <- which(!is.na(case$targets), arr.ind = TRUE)
  df <- data.frame(x = idx[, "col"] - 0.5, y = nrow(case$targets) - idx[, "row"] + 0.5,
                   id = case$targets[idx])
  pts_sf <- sf::st_as_sf(df, coords = c("x", "y"), crs = UTM31)
  f <- spat(case$friction)
  expect_equal(terra::values(accosts(f, pts_sf, 8, field = "id")),
               terra::values(accosts(f, spat(case$targets), 8)))
})

test_that("invalid terra inputs raise clear errors", {
  case <- random_case(6, 6, n_targets = 2, seed = 36)
  f <- spat(case$friction); t <- spat(case$targets)
  pts <- terra::vect(cbind(c(1.5, 3.5), c(1.5, 3.5)), atts = data.frame(id = 1:2, name = c("a", "b")),
                     crs = UTM31)
  expect_error(accosts(c(f, f), t), "`x` must have one layer, not 2")
  expect_error(accosts(f, c(t, t)), "`y` must have one layer, not 2")
  expect_error(accosts(f, spat(case$targets[, 1:5])), "same extent")
  expect_error(accosts(f, pts), "`field` is required.*Numeric fields: id")
  expect_error(accosts(f, pts, field = "nope"), "Field 'nope' not found")
  expect_error(accosts(f, pts, field = "name"), "Field 'name' must be numeric")
  expect_error(accosts(f, data.frame(id = 1)), "must be a SpatRaster, a SpatVector or an sf object, not data.frame")
})

test_that("doAccost rejects inputs that do not match the grid", {
  expect_error(doAccost(rep(1, 11), rep(NA_real_, 11), 3, 4, 1, 8, 1, -1, 0, 3, -9999, FALSE, FALSE, FALSE),
               "friction has 11 cells")
  expect_error(doAccost(rep(1, 12), rep(NA_real_, 10), 3, 4, 1, 8, 1, -1, 0, 3, -9999, FALSE, FALSE, FALSE),
               "targets have 10 cells")
})
