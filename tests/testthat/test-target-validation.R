# Targets that cannot produce any target cell must raise an error, not return an all-unreachable grid (C7).

vector_case <- function(dir, props = '"fid":5,"name":"a"') {
  f <- write_asc(file.path(dir, "f.asc"), matrix(1, 3, 3))
  t <- file.path(dir, "t.geojson")
  writeLines(sprintf('{"type":"FeatureCollection","features":[{"type":"Feature","properties":{%s},
    "geometry":{"type":"Point","coordinates":[1.5,1.5]}}]}', props), t)
  list(friction = f, targets = t, out = file.path(dir, c("c.envi", "z.envi")))
}
run_vec <- function(v, field, target = v$targets) {
  do_Accosts(v$friction, target, 8, 1, v$out[1], v$out[2], field, "ENVI", FALSE, FALSE)
}

test_that("vector targets need a field, and the error lists the usable fields", {
  v <- vector_case(withr::local_tempdir())
  expect_error(run_vec(v, ""), "`field` is required.*fid")
})

test_that("an unknown field is rejected", {
  v <- vector_case(withr::local_tempdir())
  expect_error(run_vec(v, "nofield"), "nofield.*not found.*fid")
})

test_that("a non-numeric field is rejected", {
  v <- vector_case(withr::local_tempdir())
  expect_error(run_vec(v, "name"), "name.*numeric")
})

test_that("a multi-layer source uses its first layer", {
  dir <- withr::local_tempdir()
  v <- vector_case(dir)
  vrt <- file.path(dir, "two_layers.vrt")
  # A GeoJSON file's layer is named after the file ("t")
  layer <- '<OGRVRTLayer name="%s"><SrcDataSource>%s</SrcDataSource><SrcLayer>t</SrcLayer></OGRVRTLayer>'
  writeLines(c("<OGRVRTDataSource>", sprintf(layer, "first", v$targets), sprintf(layer, "second", v$targets),
               "</OGRVRTDataSource>"), vrt)
  run_vec(v, "fid", target = vrt)
  expect_true(all(read_envi(v$out[2], 3, 3, "int") == 5L))
})

test_that("a vector layer without features inside the grid is rejected", {
  dir <- withr::local_tempdir()
  v <- vector_case(dir)
  writeLines('{"type":"FeatureCollection","features":[{"type":"Feature","properties":{"fid":5},
    "geometry":{"type":"Point","coordinates":[100,100]}}]}', v$targets)
  expect_error(run_vec(v, "fid"), "No targets")
})

test_that("a target raster without target cells is rejected", {
  dir <- withr::local_tempdir()
  f <- write_asc(file.path(dir, "f.asc"), matrix(1, 3, 3))
  t <- write_asc(file.path(dir, "t.asc"), matrix(NA, 3, 3))
  expect_error(run_accosts_files(f, t, 3, 3, dir), "No targets")
})

test_that("in-memory targets that are all NA are rejected", {
  expect_error(run_accost(matrix(1, 2, 2), matrix(NA, 2, 2)), "No targets")
})
