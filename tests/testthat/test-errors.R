# Invalid arguments must raise R errors and never terminate the R session (R1).

grid <- matrix(1, 3, 4)
tgt <- matrix(NA, 3, 4); tgt[1, 1] <- 1

test_that("nblocks below 1 is rejected", {
  expect_error(run_accost(grid, tgt, nblocks = 0), "nblocks must be at least 1")
})

test_that("nblocks larger than the number of rows or columns is rejected", {
  expect_error(run_accost(grid, tgt, nblocks = 4), "cannot exceed the number of rows \\(3\\) or of columns \\(4\\)")
  expect_error(run_accost(t(grid), t(tgt), nblocks = 4), "cannot exceed")
  expect_equal(run_accost(grid, tgt, nblocks = 3), run_accost(grid, tgt, nblocks = 1))
})

test_that("unsupported directions are rejected", {
  for (d in c(0, 5, 12, 64)) {
    expect_error(run_accost(grid, tgt, directions = d), "directions must be one of")
  }
})

test_that("the session keeps working after an error", {
  expect_error(run_accost(grid, tgt, directions = 5))
  expect_equal(run_accost(grid, tgt, directions = 4)$cost[3, 4], 5)
})
