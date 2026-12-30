# Target ids become the catchment (zone) values. They must survive unchanged, whatever their sign or size
# within the Int32 range of the zone output.

test_that("negative and zero ids are kept in memory", {
  # Targets at both ends of a 2 x 8 grid; with 4 neighbours, columns 1-4 are closer to the left one
  friction <- matrix(1, 2, 8)
  targets <- matrix(NA, 2, 8); targets[1, 1] <- -5; targets[1, 8] <- 0
  expected <- matrix(rep(c(-5, -5, -5, -5, 0, 0, 0, 0), each = 2), 2, 8)
  for (nb in c(1, 2)) {
    zone <- run_accost(friction, targets, directions = 4, nblocks = nb)$zone
    expect_equal(zone, expected, label = paste("nblocks =", nb))
  }
})

test_that("ids above 2^24 are not rounded (in memory)", {
  friction <- matrix(1, 2, 2)
  targets <- matrix(NA, 2, 2); targets[1, 1] <- 16777217  # 2^24 + 1, not representable as float
  expect_true(all(run_accost(friction, targets)$zone == 16777217))
})

test_that("ids above 2^24 are not rounded (raster file targets)", {
  dir <- withr::local_tempdir()
  f <- write_asc(file.path(dir, "f.asc"), matrix(1, 3, 3))
  tm <- matrix(NA, 3, 3); tm[2, 2] <- 16777217
  t <- write_asc(file.path(dir, "t.asc"), tm)
  expect_true(all(run_accosts_files(f, t, 3, 3, dir)$zone == 16777217L))
})

test_that("ids above 2^24 are not rounded (vector targets)", {
  dir <- withr::local_tempdir()
  f <- write_asc(file.path(dir, "f.asc"), matrix(1, 3, 3))
  t <- write_geojson_points(file.path(dir, "t.geojson"), data.frame(x = 1.5, y = 1.5, fid = 16777217L))
  expect_true(all(run_accosts_files(f, t, 3, 3, dir, field = "fid")$zone == 16777217L))
})

test_that("negative ids are kept in file outputs", {
  dir <- withr::local_tempdir()
  f <- write_asc(file.path(dir, "f.asc"), matrix(1, 3, 3))
  tm <- matrix(NA, 3, 3); tm[2, 2] <- -7
  t <- write_asc(file.path(dir, "t.asc"), tm)
  expect_true(all(run_accosts_files(f, t, 3, 3, dir)$zone == -7L))
})

test_that("ids that are not whole numbers are rejected", {
  friction <- matrix(1, 2, 2)
  targets <- matrix(NA, 2, 2); targets[1, 1] <- 2.5
  expect_error(run_accost(friction, targets), "whole number")
})

test_that("ids outside the Int32 range are rejected", {
  friction <- matrix(1, 2, 2)
  targets <- matrix(NA, 2, 2); targets[1, 1] <- 3e9
  expect_error(run_accost(friction, targets), "range")
})

test_that("id -9999 is rejected for file outputs, where it marks nodata", {
  dir <- withr::local_tempdir()
  f <- write_asc(file.path(dir, "f.asc"), matrix(1, 3, 3))
  tm <- matrix(NA, 3, 3); tm[2, 2] <- -9999
  t <- write_asc(file.path(dir, "t.asc"), tm, nodata = -1)
  expect_error(run_accosts_files(f, t, 3, 3, dir), "-9999")
})
