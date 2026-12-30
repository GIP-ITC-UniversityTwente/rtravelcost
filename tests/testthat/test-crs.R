# Vector targets in a CRS: GDAL needs a proj.db that matches its PROJ to resolve EPSG codes and
# reproject. On Windows the package bundles one and .onLoad points GDAL at it (R6). Before that, the
# static PROJ used PROJ_LIB, and with PROJ_LIB set by other software (here PostGIS, with an older
# proj.db) the first case burned no target and failed with "No targets".

utm_friction <- function(dir) {
  # 10 x 10 cells of 100 m, just north of the equator on the central meridian of UTM zone 31 (3 E)
  f <- raster::raster(nrows = 10, ncols = 10, xmn = 500000, xmx = 501000, ymn = 0, ymx = 1000,
                      crs = "+proj=utm +zone=31 +datum=WGS84 +units=m +no_defs")
  f[] <- 1
  path <- file.path(dir, "friction.tif")
  raster::writeRaster(f, path)
  path
}

geojson_point <- function(path, x, y, crs = NULL) {
  writeLines(c('{"type": "FeatureCollection",',
               if (!is.null(crs)) sprintf('"crs": {"type": "name", "properties": {"name": "%s"}},', crs),
               '"features": [{"type": "Feature", "properties": {"id": 7},',
               sprintf('"geometry": {"type": "Point", "coordinates": [%s, %s]}}]}', x, y)), path)
  path
}

zone_matrix <- function(dir, friction, targets) {
  res <- accumcosts(friction, targets, 8, field = "id",
                    outputpath1 = file.path(dir, "cost.tif"), outputpath2 = file.path(dir, "zone.tif"))
  cost <- matrix(raster::values(res[[1]]), 10, byrow = TRUE)
  which(cost == 0, arr.ind = TRUE)
}

test_that("vector targets with an EPSG code are burned into a projected grid", {
  dir <- withr::local_tempdir()
  f <- utm_friction(dir)
  t <- geojson_point(file.path(dir, "t.geojson"), 500450, 550, crs = "EPSG:32631")
  expect_equal(unname(zone_matrix(dir, f, t)), matrix(c(5, 5), 1))  # row 5 (500-600 m), column 5
})

test_that("lon/lat vector targets are reprojected onto a projected grid", {
  dir <- withr::local_tempdir()
  f <- utm_friction(dir)
  # GeoJSON without a crs member is lon/lat. 3.004 E, 0.004 N is about 445 m east of the central
  # meridian and 442 m north of the equator: column 5 (400-500 m), row 6 from the top (400-500 m).
  t <- geojson_point(file.path(dir, "t.geojson"), 3.004, 0.004)
  expect_equal(unname(zone_matrix(dir, f, t)), matrix(c(6, 5), 1))
})
