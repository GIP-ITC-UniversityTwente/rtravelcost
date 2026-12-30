# File-based path (do_Accosts): inputs written as ASCII grids / GeoJSON, outputs read back as ENVI.

# 6 x 8 grid, friction 1, nodata wall in column 5, target id 5 at row 3, column 2.
wall_inputs <- function(dir, target_nodata = -9999) {
  friction <- matrix(1, 6, 8); friction[, 5] <- NA
  targets <- matrix(NA, 6, 8); targets[3, 2] <- 5
  list(friction = write_asc(file.path(dir, "friction.asc"), friction),
       targets = write_asc(file.path(dir, "targets.asc"), targets, nodata = target_nodata))
}

test_that("file results match the in-memory results", {
  dir <- withr::local_tempdir()
  case <- random_case(12, 10, n_targets = 3, seed = 3)
  f <- write_asc(file.path(dir, "f.asc"), round(case$friction, 3))
  t <- write_asc(file.path(dir, "t.asc"), case$targets)
  got <- run_accosts_files(f, t, 12, 10, dir)
  mem <- run_accost(round(case$friction, 3), case$targets, directions = 8)
  expect_equal(got$cost, ifelse(is.na(mem$cost), -9999, mem$cost), tolerance = 1e-5)
  expect_equal(got$zone, ifelse(is.na(mem$zone), -9999L, as.integer(mem$zone)))
})

test_that("unreachable and nodata cells are written as -9999 (C2)", {
  dir <- withr::local_tempdir()
  inp <- wall_inputs(dir)
  res <- run_accosts_files(inp$friction, inp$targets, 6, 8, dir)
  expect_true(all(res$cost[, 5:8] == -9999))
  expect_true(all(res$zone[, 5:8] == -9999))
  expect_true(all(res$cost[, 1:4] >= 0))
  expect_true(all(res$zone[, 1:4] == 5))
})

test_that("a target raster whose nodata is 0 does not break friction barriers (C4)", {
  dir <- withr::local_tempdir()
  inp <- wall_inputs(dir, target_nodata = 0)
  res <- run_accosts_files(inp$friction, inp$targets, 6, 8, dir)
  expect_true(all(res$cost[res$cost != -9999] >= 0))
  expect_true(all(res$cost[, 5:8] == -9999))
  # Same answer as with a target raster whose nodata is -9999
  dir2 <- withr::local_tempdir()
  inp2 <- wall_inputs(dir2, target_nodata = -9999)
  expect_equal(res$cost, run_accosts_files(inp2$friction, inp2$targets, 6, 8, dir2)$cost)
})

test_that("vector targets are rasterized using the id field", {
  dir <- withr::local_tempdir()
  f <- write_asc(file.path(dir, "friction.asc"), matrix(1, 6, 8))
  # Cell centres: x = col - 0.5, y = 6 - row + 0.5
  pts <- data.frame(x = c(1.5, 6.5), y = c(3.5, 3.5), fid = c(11L, 22L))
  t <- write_geojson_points(file.path(dir, "targets.geojson"), pts)
  res <- run_accosts_files(f, t, 6, 8, dir, directions = 4, field = "fid")
  expect_equal(res$cost[3, 2], 0)
  expect_equal(res$cost[3, 7], 0)
  expect_equal(res$zone[3, 1:3], c(11L, 11L, 11L))
  expect_equal(res$zone[3, 6:8], c(22L, 22L, 22L))
})

test_that("invalid arguments raise errors and leave no output files", {
  dir <- withr::local_tempdir()
  inp <- wall_inputs(dir)
  out <- file.path(dir, c("c.envi", "z.envi"))
  run <- function(directions = 8, nblocks = 1, format = "ENVI", o1 = out[1], f = inp$friction) {
    do_Accosts(f, inp$targets, directions, nblocks, o1, out[2], "", format, FALSE, FALSE)
  }
  expect_error(run(directions = 5), "directions must be one of")
  expect_error(run(nblocks = 7), "cannot exceed")
  expect_error(run(format = "NOPE"), "Unknown output format")
  expect_error(run(f = file.path(dir, "missing.asc")), "friction dataset")
  expect_false(any(file.exists(out)))
  expect_error(run(o1 = file.path(dir, "no", "such", "dir", "c.envi")), "Cannot create output file")
})

test_that("repeated runs in one session keep working (R2)", {
  dir <- withr::local_tempdir()
  inp <- wall_inputs(dir)
  first <- run_accosts_files(inp$friction, inp$targets, 6, 8, dir)
  for (i in 1:3) {
    expect_equal(run_accosts_files(inp$friction, inp$targets, 6, 8, dir)$cost, first$cost)
  }
})

test_that("errors include GDAL's own reason (R3)", {
  dir <- withr::local_tempdir()
  inp <- wall_inputs(dir)
  out <- file.path(dir, c("c.envi", "z.envi"))
  expect_error(do_Accosts(file.path(dir, "missing.asc"), inp$targets, 8, 1, out[1], out[2], "", "ENVI", FALSE, FALSE),
               "GDAL: .*missing\\.asc")
  expect_error(do_Accosts(inp$friction, inp$targets, 8, 1, file.path(dir, "no", "c.envi"), out[2], "", "ENVI", FALSE, FALSE),
               "Cannot create output file .*GDAL: ")
})

test_that("all files are released after successful and failed runs (R4)", {
  # On Windows a file that is still open cannot be deleted, so this fails if any dataset is left open
  dir <- withr::local_tempdir()
  inp <- wall_inputs(dir)
  vec <- write_geojson_points(file.path(dir, "t.geojson"), data.frame(x = 1.5, y = 3.5, fid = 5L))
  out <- file.path(dir, c("c.envi", "z.envi"))
  run <- function(target, nblocks = 1, field = "") {
    do_Accosts(inp$friction, target, 8, nblocks, out[1], out[2], field, "ENVI", FALSE, FALSE)
  }
  run(inp$targets)
  run(vec, field = "fid")
  expect_true(all(file.remove(out[file.exists(out)])))
  expect_error(run(inp$targets, nblocks = 7))
  expect_error(run(vec, nblocks = 7, field = "fid"))
  expect_true(all(file.remove(c(inp$friction, inp$targets, vec))))
})

test_that("output formats and paths are validated before anything is written (C8)", {
  dir <- withr::local_tempdir()
  inp <- wall_inputs(dir)
  run <- function(format = "GTiff", o1 = file.path(dir, "c.out"), o2 = file.path(dir, "z.out")) {
    do_Accosts(inp$friction, inp$targets, 8, 1, o1, o2, "", format, FALSE, FALSE)
  }
  expect_error(run(format = "ESRI Shapefile"), "not a raster format")    # used to crash R
  expect_error(run(format = "AAIGrid"), "cannot write rasters directly")
  expect_error(run(format = "MEM"), "in memory only")                    # used to fail with a C++ string error
  expect_error(run(format = ""), "Unknown output format")
  expect_error(run(o1 = ""), "must not be empty")
  expect_error(run(o2 = file.path(dir, "c.out")), "must be different files")  # used to succeed silently
  expect_length(setdiff(list.files(dir), basename(c(inp$friction, inp$targets))), 0)
})
