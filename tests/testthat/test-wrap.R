# 3 x 4 grid, friction 1, target in the top-left cell, 4 neighbours (see C1 in the docs)
wrap_case <- function(rollX, rollY) {
  friction <- matrix(1, 3, 4)
  targets <- matrix(NA, 3, 4); targets[1, 1] <- 7
  run_accost(friction, targets, directions = 4, rollX = rollX, rollY = rollY)$cost
}

test_that("without wrapping, edges are closed", {
  expect_equal(wrap_case(FALSE, FALSE)[1, ], c(0, 1, 2, 3))
})

test_that("rollX connects the east and west edges", {
  expect_equal(wrap_case(TRUE, FALSE)[1, ], c(0, 1, 2, 1))
})

test_that("rollY crosses the north pole to the opposite meridian (C1)", {
  # Moving north from column 1 re-enters row 1 at column 1 + ncols/2 = column 3
  expect_equal(wrap_case(FALSE, TRUE)[1, ], c(0, 1, 1, 2))
})

test_that("rollX and rollY combine", {
  expect_equal(wrap_case(TRUE, TRUE)[1, ], c(0, 1, 1, 1))
})

test_that("rollY crosses the south pole", {
  friction <- matrix(1, 3, 4)
  targets <- matrix(NA, 3, 4); targets[3, 1] <- 7
  cost <- run_accost(friction, targets, directions = 4, rollY = TRUE)$cost
  expect_equal(cost[3, 3], 1)
})
