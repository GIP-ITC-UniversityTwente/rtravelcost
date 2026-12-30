test_that("4-neighbour costs on a uniform grid are Manhattan distances", {
  friction <- matrix(1, 3, 4)
  targets <- matrix(NA, 3, 4); targets[1, 1] <- 7
  res <- run_accost(friction, targets, directions = 4)
  expect_equal(res$cost, rbind(c(0, 1, 2, 3), c(1, 2, 3, 4), c(2, 3, 4, 5)))
  expect_true(all(res$zone == 7))
})

test_that("8-neighbour costs use sqrt(2) for diagonal steps", {
  friction <- matrix(1, 3, 3)
  targets <- matrix(NA, 3, 3); targets[2, 2] <- 1
  res <- run_accost(friction, targets, directions = 8)
  d <- sqrt(2)
  expect_equal(res$cost, rbind(c(d, 1, d), c(1, 0, 1), c(d, 1, d)), tolerance = 1e-6)
})

test_that("step cost is the mean friction of the two cells times the step length", {
  friction <- matrix(c(2, 4, 6), 1, 3)
  targets <- matrix(c(9, NA, NA), 1, 3)
  res <- run_accost(friction, targets, directions = 4, res = 10)
  expect_equal(res$cost, matrix(c(0, 30, 80), 1, 3))
})

test_that("each cell is assigned to its cheapest target", {
  friction <- matrix(1, 1, 7)
  targets <- matrix(NA, 1, 7); targets[1, 1] <- 1; targets[1, 7] <- 2
  res <- run_accost(friction, targets, directions = 4)
  expect_equal(as.vector(res$zone[1, c(1:3, 5:7)]), c(1, 1, 1, 2, 2, 2))
})

test_that("results match a reference Dijkstra for every neighbourhood", {
  case <- random_case(14, 17, n_targets = 4, seed = 42)
  for (dirs in c(4, 8, 16, 20, 24, 32)) {
    got <- run_accost(case$friction, case$targets, directions = dirs)
    ref <- reference_accost(case$friction, case$targets, directions = dirs)
    expect_equal(got$cost, ref$cost, tolerance = 1e-5, label = paste("cost, directions =", dirs))
    expect_equal(got$zone, ref$zone, label = paste("zone, directions =", dirs))
  }
})

test_that("geographic grids use ellipsoidal step lengths", {
  # 1-degree cells; the middle row is centred on the equator
  friction <- matrix(1, 3, 3)
  targets <- matrix(NA, 3, 3); targets[2, 2] <- 1
  res <- run_accost(friction, targets, directions = 4, latlon = TRUE, xmin = -1.5, ymax = 1.5)
  expect_equal(res$cost[2, 3], 111319.5, tolerance = 1e-4)  # 1 degree of longitude on the equator
  expect_equal(res$cost[1, 2], 110575, tolerance = 1e-3)    # 1 degree of latitude near the equator
})
