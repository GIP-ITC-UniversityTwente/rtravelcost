# The 6 x 7 example from the README, with one target (id 10) at row 5, column 6. The expected
# values are worked out by hand: a step costs the mean friction of its two cells times its length.

toy_friction <- matrix(c(2, 2, 1, 1, 5, 5, 5,
                         2, 2, 8, 8, 5, 2, 1,
                         7, 1, 1, 8, 2, 2, 2,
                         8, 7, 8, 8, 8, 8, 5,
                         8, 8, 1, 1, 5, 3, 9,
                         8, 1, 1, 2, 5, 3, 9), 6, 7, byrow = TRUE)
toy_targets <- matrix(NA_real_, 6, 7)
toy_targets[5, 6] <- 10

test_that("the toy example gives the hand-computed costs with 4 neighbours", {
  res <- run_accost(toy_friction, toy_targets, directions = 4)
  expect_equal(res$cost[5, 6], 0)                    # the target (friction 3)
  expect_equal(res$cost[5, 5], (3 + 5) / 2)          # 4
  expect_equal(res$cost[5, 7], (3 + 9) / 2)          # 6
  expect_equal(res$cost[4, 6], (3 + 8) / 2)          # 5.5
  expect_equal(res$cost[6, 6], (3 + 3) / 2)          # 3
  expect_equal(res$cost[6, 5], 3 + (3 + 5) / 2)      # 7 via (6,6); 9 via (5,5)
  expect_equal(res$cost[5, 4], 4 + (5 + 1) / 2)      # 7 via (5,5); 8.5 + 1.5 via (6,4)
  expect_equal(res$cost[5, 3], 7 + (1 + 1) / 2)      # 8
  expect_equal(res$cost[6, 4], 7 + (1 + 2) / 2)      # 8.5 via (5,4); 7 + 3.5 = 10.5 via (6,5)
  expect_true(all(res$zone == 10))
  # and every cell agrees with the independent reference
  expect_equal(res$cost, reference_accost(toy_friction, toy_targets, 4)$cost, tolerance = 1e-12)
})

test_that("the toy example gives the hand-computed costs with 8 neighbours", {
  res <- run_accost(toy_friction, toy_targets, directions = 8)
  expect_equal(res$cost[5, 5], 4)
  expect_equal(res$cost[4, 5], (3 + 8) / 2 * sqrt(2))  # 7.78 diagonal; 4 + 6.5 = 10.5 via (5,5)
  expect_equal(res$cost[6, 5], (3 + 5) / 2 * sqrt(2))  # 5.66 diagonal; 7 via (6,6)
  expect_equal(res$cost[5, 4], 7)                      # via (5,5); 5.66 + 3 * sqrt(2) = 9.9 via (6,5)
  expect_equal(res$cost[4, 7], (3 + 5) / 2 * sqrt(2))  # 5.66 diagonal; 6 + 7 via (5,7)
  expect_equal(res$cost, reference_accost(toy_friction, toy_targets, 8)$cost, tolerance = 1e-12)
})
