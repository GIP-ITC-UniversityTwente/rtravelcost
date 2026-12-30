# Geographic (lat/lon) grids: ellipsoidal step lengths (WGS84), accumulated in double precision (C9).

deg_equator <- 6378137 * pi / 180  # 1 degree of longitude on the equator: a * pi / 180 = 111319.49079... m

# Independent reference: WGS84 meridian arc length (m) between two latitudes (degrees), by numerically
# integrating the meridian radius of curvature M(phi) = a (1 - e^2) / (1 - e^2 sin^2 phi)^(3/2).
meridian_arc <- function(lat1, lat2) {
  a <- 6378137; f <- 1 / 298.257223563; e2 <- f * (2 - f)
  M <- function(phi) a * (1 - e2) / (1 - e2 * sin(phi)^2)^1.5
  integrate(M, lat1 * pi / 180, lat2 * pi / 180, rel.tol = 1e-12)$value
}

test_that("costs along the equator accumulate without rounding", {
  # One row centred on the equator, 180 cells of 1 degree, friction 1
  friction <- matrix(1, 1, 180)
  targets <- matrix(NA, 1, 180); targets[1, 1] <- 1
  cost <- run_accost(friction, targets, directions = 4, latlon = TRUE, xmin = 0, ymax = 0.5)$cost
  expect_equal(cost[1, 2], deg_equator, tolerance = 1e-12)
  expect_equal(cost[1, 180], 179 * deg_equator, tolerance = 1e-12)
})

test_that("north-south costs are symmetric", {
  # 1-degree cells from 50N to 40N; cost from row 2 to row 9 must equal the cost from row 9 to row 2
  friction <- matrix(1, 10, 3)
  one_way <- function(from, to) {
    targets <- matrix(NA, 10, 3); targets[from, 2] <- 1
    run_accost(friction, targets, directions = 4, latlon = TRUE, xmin = 0, ymax = 50)$cost[to, 2]
  }
  expect_equal(one_way(2, 9), one_way(9, 2), tolerance = 1e-12)
  # Diagonal moves too
  friction8 <- matrix(1, 10, 10)
  diag_way <- function(from, to) {
    targets <- matrix(NA, 10, 10); targets[from[1], from[2]] <- 1
    run_accost(friction8, targets, directions = 8, latlon = TRUE, xmin = 0, ymax = 50)$cost[to[1], to[2]]
  }
  expect_equal(diag_way(c(1, 1), c(8, 8)), diag_way(c(8, 8), c(1, 1)), tolerance = 1e-12)
})

test_that("north-south steps follow the meridian arc", {
  # Rows of 1 degree centred on 45.5N ... 40.5N; walking south from row 1 to row 6 spans 45.5N -> 40.5N
  friction <- matrix(1, 6, 1)
  targets <- matrix(NA, 6, 1); targets[1, 1] <- 1
  cost <- run_accost(friction, targets, directions = 4, latlon = TRUE, xmin = 0, ymax = 46)$cost
  expect_equal(cost[6, 1], meridian_arc(40.5, 45.5), tolerance = 1e-9)
})

test_that("rollY crosses the pole with the true distance", {
  # Global grid: 4 columns of 90 degrees, rows of 1 degree from 90N. Going north from row 1 (89.5N)
  # crosses the pole and lands on row 1 at the opposite meridian: twice the arc from 89.5N to the pole.
  friction <- matrix(1, 3, 4)
  targets <- matrix(NA, 3, 4); targets[1, 1] <- 1
  r <- doAccost(as.vector(t(friction)), as.vector(t(targets)), 3, 4, 1, 4, 90, -1, -180, 90, -9999,
                TRUE, TRUE, TRUE)
  cost <- matrix(r$cost, 3, byrow = TRUE)
  expect_equal(cost[1, 3], 2 * meridian_arc(89.5, 90), tolerance = 1e-9)
})
