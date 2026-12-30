# Splitting the grid into nblocks x nblocks tiles (parallel threads) must not change the result.

test_that("tiled runs equal the single-tile run for 4 and 8 neighbours", {
  case <- random_case(60, 60, n_targets = 6, seed = 7)
  for (dirs in c(4, 8)) {
    single <- run_accost(case$friction, case$targets, directions = dirs, nblocks = 1)
    for (nb in c(2, 3, 4, 5, 6)) {
      tiled <- run_accost(case$friction, case$targets, directions = dirs, nblocks = nb)
      lbl <- paste0("directions = ", dirs, ", nblocks = ", nb)
      expect_equal(tiled$cost, single$cost, tolerance = 1e-6, label = lbl)
      expect_equal(tiled$zone, single$zone, label = lbl)
    }
  }
})

test_that("repeated tiled runs are deterministic", {
  case <- random_case(60, 60, n_targets = 6, seed = 11)
  first <- run_accost(case$friction, case$targets, directions = 8, nblocks = 6)
  for (i in 1:5) {
    expect_identical(run_accost(case$friction, case$targets, directions = 8, nblocks = 6), first)
  }
})

test_that("tiled runs equal the single-tile run for 16+ neighbours", {
  case <- random_case(60, 60, n_targets = 6, seed = 7)
  for (dirs in c(16, 20, 24, 32)) {
    single <- run_accost(case$friction, case$targets, directions = dirs, nblocks = 1)
    tiled <- run_accost(case$friction, case$targets, directions = dirs, nblocks = 4)
    lbl <- paste0("directions = ", dirs, ", nblocks = 4")
    expect_equal(tiled$cost, single$cost, tolerance = 1e-6, label = lbl)
    expect_equal(tiled$zone, single$zone, label = lbl)
  }
})

test_that("tiled runs equal the single-tile run with wrapping", {
  case <- random_case(60, 60, n_targets = 6, seed = 5)
  for (dirs in c(8, 32)) {
    single <- run_accost(case$friction, case$targets, directions = dirs, nblocks = 1, rollX = TRUE, rollY = TRUE)
    tiled <- run_accost(case$friction, case$targets, directions = dirs, nblocks = 4, rollX = TRUE, rollY = TRUE)
    lbl <- paste0("directions = ", dirs, ", nblocks = 4, wrapped")
    expect_equal(tiled$cost, single$cost, tolerance = 1e-6, label = lbl)
    expect_equal(tiled$zone, single$zone, label = lbl)
  }
})

test_that("a target with id 0 spreads across tile seams", {
  friction <- matrix(1, 4, 4)
  targets <- matrix(NA, 4, 4); targets[1, 1] <- 0
  single <- run_accost(friction, targets, directions = 8, nblocks = 1)
  tiled <- run_accost(friction, targets, directions = 8, nblocks = 2)
  expect_equal(tiled$cost, single$cost, tolerance = 1e-6)
  expect_true(all(tiled$zone == 0))
})

test_that("nblocks need not divide the grid: uneven tiles equal the single-tile run (P1)", {
  case <- random_case(47, 53, n_targets = 5, seed = 13)
  for (dirs in c(8, 32)) {
    single <- run_accost(case$friction, case$targets, directions = dirs, nblocks = 1)
    for (nb in c(2, 3, 5, 7, 10)) {
      tiled <- run_accost(case$friction, case$targets, directions = dirs, nblocks = nb)
      lbl <- paste0("47 x 53, directions = ", dirs, ", nblocks = ", nb)
      expect_equal(tiled$cost, single$cost, tolerance = 1e-6, label = lbl)
      expect_equal(tiled$zone, single$zone, label = lbl)
    }
    wrapped1 <- run_accost(case$friction, case$targets, directions = dirs, rollX = TRUE, rollY = TRUE)
    wrapped7 <- run_accost(case$friction, case$targets, directions = dirs, nblocks = 7, rollX = TRUE, rollY = TRUE)
    expect_equal(wrapped7$cost, wrapped1$cost, tolerance = 1e-6)
    expect_equal(wrapped7$zone, wrapped1$zone)
  }
})

test_that("tiles of a single row or column, and more tiles than threads, give the same result (P1)", {
  case <- random_case(13, 11, n_targets = 3, seed = 17)
  single <- run_accost(case$friction, case$targets, directions = 16, nblocks = 1)
  thin <- run_accost(case$friction, case$targets, directions = 16, nblocks = 11)  # 121 tiles, 1 column wide
  expect_equal(thin$cost, single$cost, tolerance = 1e-6)
  expect_equal(thin$zone, single$zone)
  big <- random_case(120, 120, n_targets = 8, seed = 19)
  single <- run_accost(big$friction, big$targets, directions = 8, nblocks = 1)
  many <- run_accost(big$friction, big$targets, directions = 8, nblocks = 12)    # 144 tiles
  expect_equal(many$cost, single$cost, tolerance = 1e-6)
  expect_equal(many$zone, single$zone)
})
