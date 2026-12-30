test_that("nodata cells are barriers and are returned as NA", {
  friction <- matrix(1, 3, 5); friction[, 3] <- NA
  friction[3, 3] <- 1  # gap at the bottom
  targets <- matrix(NA, 3, 5); targets[1, 1] <- 3
  res <- run_accost(friction, targets, directions = 4)
  expect_true(all(is.na(res$cost[1:2, 3])))
  # The only way to the right side is through the gap at row 3
  expect_equal(res$cost[1, 5], 8)
})

test_that("unreachable cells are NA, not a negative sentinel (C2)", {
  friction <- matrix(1, 6, 8); friction[, 5] <- NA
  targets <- matrix(NA, 6, 8); targets[3, 2] <- 5
  for (nb in c(1, 2)) {
    res <- run_accost(friction, targets, directions = 8, nblocks = nb)
    expect_true(all(is.na(res$cost[, 6:8])), label = paste("cost, nblocks =", nb))
    expect_true(all(is.na(res$zone[, 6:8])), label = paste("zone, nblocks =", nb))
    expect_true(all(res$cost[, 1:4] >= 0))
  }
})
