# Helpers shared by the tests. Grids are R matrices: row 1 is the northern row, column 1 the western one.
# The C++ code takes values in row-major order (as raster::getValues returns them), hence as.vector(t(m)).

# Run the in-memory computation and return cost and zone matrices.
run_accost <- function(friction, targets, directions = 8, nblocks = 1, res = 1,
                       latlon = FALSE, xmin = 0, ymax = nrow(friction) * res,
                       rollX = FALSE, rollY = FALSE) {
  r <- doAccost(as.vector(t(friction)), as.vector(t(targets)), nrow(friction), ncol(friction),
                nblocks, directions, res, -res, xmin, ymax, -9999, latlon, rollX, rollY)
  list(cost = matrix(r$cost, nrow(friction), byrow = TRUE),
       zone = matrix(as.numeric(r$target), nrow(friction), byrow = TRUE))
}

# Neighbourhoods as (dx, dy) offsets, identical to the tables in src/core.cpp.
moves_for <- function(directions) {
  base8  <- c(-1,-1, 0,-1, 1,-1, -1,0, 1,0, -1,1, 0,1, 1,1)
  knight <- c(-1,-2, -2,-1, -2,1, -1,2, 1,2, 2,1, 2,-1, 1,-2)
  m <- switch(as.character(directions),
    "4"  = c(0,-1, -1,0, 1,0, 0,1),
    "8"  = base8,
    "16" = c(base8, knight),
    "20" = c(base8, knight, 0,-2, -2,0, 2,0, 0,2),
    "24" = c(base8, knight, 0,-2, -2,0, 2,0, 0,2, -2,-2, -2,2, 2,2, 2,-2),
    "32" = c(base8, knight, -3,-2, -3,-1, -3,1, -3,2, -2,3, -1,3, 1,3, 2,3,
                            3,2, 3,1, 3,-1, 3,-2, 2,-3, 1,-3, -1,-3, -2,-3),
    stop("unsupported directions"))
  matrix(m, ncol = 2, byrow = TRUE, dimnames = list(NULL, c("dx", "dy")))
}

# Straightforward multi-source Dijkstra on a projected grid, used as an independent reference.
# Step cost = mean friction of the two cells * step length. NA friction = barrier.
reference_accost <- function(friction, targets, directions, res = 1) {
  nr <- nrow(friction); nc <- ncol(friction); mv <- moves_for(directions)
  cost <- matrix(Inf, nr, nc); zone <- matrix(NA_real_, nr, nc)
  done <- is.na(friction)
  t_idx <- which(!is.na(targets))
  cost[t_idx] <- 0; zone[t_idx] <- targets[t_idx]; done[t_idx] <- FALSE
  repeat {
    open <- which(!done & is.finite(cost))
    if (length(open) == 0) break
    i <- open[which.min(cost[open])]
    done[i] <- TRUE
    rc <- arrayInd(i, dim(cost))
    for (k in seq_len(nrow(mv))) {
      r2 <- rc[1] + mv[k, "dy"]; c2 <- rc[2] + mv[k, "dx"]
      if (r2 < 1 || r2 > nr || c2 < 1 || c2 > nc) next
      j <- (c2 - 1) * nr + r2
      if (done[j]) next
      step <- sqrt((mv[k, "dx"] * res)^2 + (mv[k, "dy"] * res)^2)
      s <- cost[i] + (friction[i] + friction[j]) / 2 * step
      if (s < cost[j]) { cost[j] <- s; zone[j] <- zone[i] }
    }
  }
  cost[!is.finite(cost)] <- NA
  zone[is.na(cost)] <- NA
  list(cost = cost, zone = zone)
}

# A reproducible random grid with some nodata cells and a few targets with distinct ids.
random_case <- function(nr, nc, n_targets = 4, nodata_frac = 0.08, seed = 1) {
  set.seed(seed)
  friction <- matrix(runif(nr * nc, 1, 10), nr, nc)
  friction[sample(nr * nc, round(nodata_frac * nr * nc))] <- NA
  targets <- matrix(NA_real_, nr, nc)
  valid <- which(!is.na(friction))
  targets[sample(valid, n_targets)] <- seq_len(n_targets) * 10
  list(friction = friction, targets = targets)
}

# --- File helpers: no GDAL R package needed --------------------------------------------------------

# Write an ESRI ASCII grid (GDAL "AAIGrid"); NA becomes `nodata`. Lower-left corner at (0, 0).
write_asc <- function(path, m, nodata = -9999, cellsize = 1) {
  m[is.na(m)] <- nodata
  header <- c(paste("ncols", ncol(m)), paste("nrows", nrow(m)), "xllcorner 0", "yllcorner 0",
              paste("cellsize", cellsize), paste("NODATA_value", nodata))
  body <- apply(m, 1, function(r) paste(format(r, scientific = FALSE, trim = TRUE), collapse = " "))
  writeLines(c(header, body), path)
  path
}

# Write point targets as GeoJSON. `pts` is a data.frame with x, y (map coordinates) and fid.
write_geojson_points <- function(path, pts) {
  feats <- sprintf('{"type":"Feature","properties":{"fid":%d},"geometry":{"type":"Point","coordinates":[%s,%s]}}',
                   as.integer(pts$fid), pts$x, pts$y)
  writeLines(sprintf('{"type":"FeatureCollection","features":[%s]}', paste(feats, collapse = ",")), path)
  path
}

# Read a single-band ENVI raster written by the package (raw, band-sequential, little endian).
read_envi <- function(path, nr, nc, type = c("float", "int")) {
  type <- match.arg(type)
  con <- file(path, "rb"); on.exit(close(con))
  v <- if (type == "float") readBin(con, "numeric", n = nr * nc, size = 4, endian = "little")
       else readBin(con, "integer", n = nr * nc, size = 4, endian = "little")
  matrix(v, nr, nc, byrow = TRUE)
}

# Run the file-based computation with ENVI outputs and return the two grids.
run_accosts_files <- function(friction_path, target_path, nr, nc, dir, directions = 8, nblocks = 1,
                              field = "", format = "ENVI") {
  out1 <- file.path(dir, "cost.envi"); out2 <- file.path(dir, "zone.envi")
  do_Accosts(friction_path, target_path, directions, nblocks, out1, out2, field, format, FALSE, FALSE)
  list(cost = read_envi(out1, nr, nc, "float"), zone = read_envi(out2, nr, nc, "int"),
       paths = c(out1, out2))
}
