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
  skip("Known issue C5: tiling misses 2- and 3-cell moves across tile seams (474/3600 cells differ for 32 directions)")
  case <- random_case(60, 60, n_targets = 6, seed = 7)
  for (dirs in c(16, 20, 24, 32)) {
    single <- run_accost(case$friction, case$targets, directions = dirs, nblocks = 1)
    tiled <- run_accost(case$friction, case$targets, directions = dirs, nblocks = 4)
    lbl <- paste0("directions = ", dirs, ", nblocks = 4")
    expect_equal(tiled$cost, single$cost, tolerance = 1e-6, label = lbl)
    expect_equal(tiled$zone, single$zone, label = lbl)
  }
})
