#' Accumulated travel cost and catchments
#'
#' For every cell of a friction raster, computes the lowest accumulated cost of travelling to any
#' target, and which target that is.
#'
#' One function for all inputs; the method follows from the classes of `x` and `y`:
#'
#' | `x` (friction)  | `y` (targets)                         | Result                         |
#' |-----------------|---------------------------------------|--------------------------------|
#' | `SpatRaster`    | `SpatRaster`, `SpatVector` or `sf`    | `SpatRaster` in memory         |
#' | `RasterLayer`   | `RasterLayer`                         | `RasterStack` in memory        |
#' | file path       | file path (raster or vector)          | `SpatRaster` read from files   |
#'
#' With file paths, the inputs are read with GDAL and the results are written to two raster files
#' without passing through R: use it for rasters that are too large to hold in memory. New code
#' should use `terra` objects or files: the `raster` package is no longer developed.
#'
#' @param x The friction: the cost of crossing one map unit (one metre on a geographic raster) of
#'   the cell. Values should be positive. `NA` (or nodata) cells are barriers: paths do not cross
#'   them. A single-layer `SpatRaster`, a `RasterLayer`, or the path to a raster file in any format
#'   GDAL reads (band 1 is used).
#' @param y The targets, either as a raster or as vector data.
#'
#'   A raster (a single-layer `SpatRaster` with a `SpatRaster` friction, a `RasterLayer` with a
#'   `RasterLayer` friction, or a raster file with a friction file) must have the same extent,
#'   resolution and number of cells as `x`. Every cell that is not `NA` or nodata is a target, and
#'   its value is the target id. Ids must be whole numbers in the 32-bit integer range. Several cells
#'   can share an id, for example to represent one large target.
#'
#'   Vector data (points, lines or polygons) is burned into the grid of `x`, taking the ids from the
#'   attribute `field`: a `SpatVector` or `sf` object with a `SpatRaster` friction, or a vector file
#'   (only its first layer) with a friction file. If it has a different coordinate reference
#'   system, it is first projected to that of `x`. Note that GeoJSON without a `crs` member is
#'   longitude/latitude.
#' @param directions The number of neighbours each cell connects to: 4, 8, 16, 20, 24 or 32. More
#'   neighbours give paths closer to straight lines, at a higher cost in time.
#' @param nblocks The number of tiles in each direction: the raster is split into
#'   `nblocks * nblocks` tiles of nearly equal size, computed in parallel on up to as many threads as
#'   the machine runs at once. At most the number of rows and of columns. The result does not depend
#'   on `nblocks`.
#' @param rollX `TRUE` to connect the east and west edges of the raster. Use it for a global
#'   raster.
#' @param rollY `TRUE` to let paths cross the north and south edges as they cross a pole: a step
#'   past the top or bottom row continues on the opposite meridian. Use it for a global raster.
#' @param field For vector targets: the name of the numeric attribute that holds the target ids.
#'   Ignored for raster targets.
#' @param outputpath1,outputpath2 With file paths only: where to write the accumulated cost
#'   (Float32) and the target ids (Int32). Existing files are overwritten. By default, temporary
#'   files that last for the R session.
#' @param format With file paths only: the GDAL driver for both outputs, for example `"GTiff"`,
#'   `"HFA"` or `"ENVI"`. The driver must be able to create files.
#' @param ... Arguments passed to methods.
#'
#' @return Two layers, in the geometry of `x`:
#' 1. The accumulated cost to the nearest target: 0 on targets, `NA` on barriers and on cells that
#'    cannot reach a target.
#' 2. The id of that target, so cells with the same value form a catchment. `NA` where the cost is
#'    `NA`.
#'
#' For a `SpatRaster` friction, a `SpatRaster` with layers named `cost` and `target`. For file
#' paths, the same, read from the two output files, where barriers and unreachable cells hold the
#' nodata value -9999. For a `RasterLayer` friction, a `RasterStack`, as in earlier versions.
#'
#' The cost of a step is the mean friction of the two cells times the length of the step. See
#' [rtravelcost-package] for the units.
#'
#' @seealso [accumcosts()], the earlier function for files, which returns a `RasterStack`.
#'
#' @examples
#' friction <- terra::rast(nrows = 6, ncols = 7, xmin = 0, xmax = 7, ymin = 0, ymax = 6,
#'                         crs = "+proj=utm +zone=31 +datum=WGS84 +units=m +no_defs")
#' terra::values(friction) <- c(2, 2, 1, 1, 5, 5, 5,
#'                              2, 2, 8, 8, 5, 2, 1,
#'                              7, 1, 1, 8, 2, 2, 2,
#'                              8, 7, 8, 8, 8, 8, 5,
#'                              8, 8, 1, 1, 5, 3, 9,
#'                              8, 1, 1, 2, 5, 3, 9)
#'
#' # Two targets, with ids 1 and 2
#' targets <- terra::rast(friction)
#' targets[2, 2] <- 1
#' targets[5, 6] <- 2
#'
#' result <- accosts(friction, targets, directions = 8)
#' terra::as.matrix(result$cost, wide = TRUE)
#' terra::as.matrix(result$target, wide = TRUE)
#'
#' # The same targets as points, with their ids in the attribute "id"
#' points <- terra::vect(cbind(x = c(1.5, 5.5), y = c(4.5, 1.5)), atts = data.frame(id = 1:2),
#'                       crs = "+proj=utm +zone=31 +datum=WGS84 +units=m +no_defs")
#' result2 <- accosts(friction, points, field = "id")
#' all.equal(terra::values(result), terra::values(result2))
#'
#' # In parallel, as 3 x 3 tiles: the same result
#' result3 <- accosts(friction, targets, directions = 8, nblocks = 3)
#' all.equal(terra::values(result), terra::values(result3))
#'
#' # raster objects work too, and return a RasterStack
#' result4 <- accosts(raster::raster(friction), raster::raster(targets))
#'
#' # Files: read with GDAL, results written to files (here temporary ones). The targets can also be
#' # a vector file, such as a GeoPackage or shapefile, with `field` naming the id attribute.
#' dir <- tempfile("rtravelcost")
#' dir.create(dir)
#' terra::writeRaster(friction, file.path(dir, "friction.tif"))
#' terra::writeRaster(targets, file.path(dir, "targets.tif"))
#' result5 <- accosts(file.path(dir, "friction.tif"), file.path(dir, "targets.tif"),
#'                    outputpath1 = file.path(dir, "cost.tif"),
#'                    outputpath2 = file.path(dir, "target.tif"))
#' terra::sources(result5)
#' all.equal(terra::values(result), terra::values(result5), tolerance = 1e-6)  # costs are Float32
#' unlink(dir, recursive = TRUE)
#'
#' @export
setGeneric("accosts", function(x, y, directions = 8, ...)
  standardGeneric("accosts") )

#' @rdname accosts
#' @export
setMethod("accosts",
          signature(x = "SpatRaster", y = "SpatRaster"),
          def = function(x, y, directions = 8, nblocks = 1, rollX = FALSE, rollY = FALSE)
{
  .check_one_layer(x, "x")
  .check_one_layer(y, "y")
  if (!terra::compareGeom(x, y, crs = FALSE, ext = TRUE, rowcol = TRUE, res = TRUE, stopOnError = FALSE)) {
    stop("`x` and `y` must have the same extent, number of rows and columns, and resolution.")
  }
  if (nzchar(terra::crs(x)) && nzchar(terra::crs(y)) && !terra::same.crs(x, y)) {
    .warn_crs()
  }
  .accost_spat(x, terra::values(y, mat = FALSE), directions, nblocks, rollX, rollY)
})

#' @rdname accosts
#' @export
setMethod("accosts",
          signature(x = "SpatRaster", y = "SpatVector"),
          def = function(x, y, directions = 8, nblocks = 1, rollX = FALSE, rollY = FALSE, field)
{
  .check_one_layer(x, "x")
  .check_options(directions, nblocks, rollX, rollY)
  if (missing(field)) field <- ""
  .accost_spat(x, .rasterize_targets(x, y, field), directions, nblocks, rollX, rollY)
})

# sf is not a dependency, and S4 does not see sf objects as data.frames, so catch any other `y` and
# convert sf objects with terra.
#' @rdname accosts
#' @export
setMethod("accosts",
          signature(x = "SpatRaster", y = "ANY"),
          def = function(x, y, directions = 8, nblocks = 1, rollX = FALSE, rollY = FALSE, field)
{
  if (!inherits(y, "sf")) {
    stop("With a SpatRaster friction, `y` must be a SpatRaster, a SpatVector or an sf object, not ",
         class(y)[1], ".")
  }
  if (missing(field)) field <- ""
  accosts(x, terra::vect(y), directions = directions, nblocks = nblocks, rollX = rollX, rollY = rollY,
          field = field)
})

# Check the options shared by all methods before any work is done. C++ checks them again, but in R an
# NA or a vector would arrive there as a meaningless number (nblocks) or as TRUE (rollX, rollY).
.check_options <- function(directions, nblocks, rollX, rollY) {
  if (!is.numeric(directions) || length(directions) != 1 || !(directions %in% c(4, 8, 16, 20, 24, 32))) {
    stop("`directions` must be one of 4, 8, 16, 20, 24 or 32.")
  }
  if (!is.numeric(nblocks) || length(nblocks) != 1 || is.na(nblocks) || nblocks < 1 ||
      nblocks != round(nblocks) || nblocks > .Machine$integer.max) {
    stop("`nblocks` must be a whole number of at least 1.")
  }
  for (flag in list(list(rollX, "rollX"), list(rollY, "rollY"))) {
    v <- flag[[1]]
    if (length(v) != 1 || !(is.logical(v) || is.numeric(v)) || is.na(v) || !(v %in% c(0, 1))) {
      stop(sprintf("`%s` must be TRUE or FALSE.", flag[[2]]))
    }
  }
}

.warn_crs <- function() {
  warning("`x` and `y` have different coordinate reference systems. The targets are used on the grid ",
          "of `x` as they are, without reprojection.", call. = FALSE)
}

.check_one_layer <- function(r, name) {
  if (terra::nlyr(r) != 1) {
    stop(sprintf("`%s` must have one layer, not %d. Select one with %s[[i]].", name, terra::nlyr(r), name))
  }
}

# Burn vector targets into the grid of x, as accumcosts() does for vector files.
.rasterize_targets <- function(x, y, field) {
  numeric_fields <- names(y)[vapply(terra::values(y), is.numeric, logical(1))]
  listed <- if (length(numeric_fields)) paste(numeric_fields, collapse = ", ") else "none"
  if (!is.character(field) || length(field) != 1 || !nzchar(field)) {
    stop("`field` is required for vector targets: name the attribute that holds the target ids. ",
         "Numeric fields: ", listed, ".")
  }
  if (!field %in% names(y)) {
    stop(sprintf("Field '%s' not found. Numeric fields: %s.", field, listed))
  }
  if (!field %in% numeric_fields) {
    stop(sprintf("Field '%s' must be numeric to hold target ids. Numeric fields: %s.", field, listed))
  }
  if (nzchar(terra::crs(x)) && nzchar(terra::crs(y)) && !terra::same.crs(x, y)) {
    y <- terra::project(y, x)
  }
  terra::values(terra::rasterize(y, x, field = field), mat = FALSE)
}

.accost_spat <- function(x, targets, directions, nblocks, rollX, rollY) {
  .check_options(directions, nblocks, rollX, rollY)
  result <- doAccost(terra::values(x, mat = FALSE), targets, terra::nrow(x), terra::ncol(x), nblocks,
                     directions, terra::xres(x), -terra::yres(x), terra::xmin(x), terra::ymax(x), -9999.0,
                     nzchar(terra::crs(x)) && isTRUE(terra::is.lonlat(x, perhaps = FALSE, warn = FALSE)),
                     as.logical(rollX), as.logical(rollY))
  c(terra::rast(x, names = "cost", vals = result$cost), terra::rast(x, names = "target", vals = result$target))
}

#' @rdname accosts
#' @export
setMethod("accosts",
          signature(x = "character", y = "character"),
          def = function(x, y, directions = 8, nblocks = 1, rollX = FALSE, rollY = FALSE, field = "",
                         outputpath1 = tempfile("cost", fileext = ".tif"),
                         outputpath2 = tempfile("target", fileext = ".tif"), format = "GTiff")
{
  .accost_files(x, y, directions, nblocks, rollX, rollY, outputpath1, outputpath2, field, format)
  out <- terra::rast(c(outputpath1, outputpath2))
  names(out) <- c("cost", "target")
  out
})

#' @rdname accosts
#' @export
setMethod("accosts",
          signature(x = "RasterLayer", y= "RasterLayer"),
          def = function(x, y, directions = 8,
                         nblocks=1, rollX=FALSE, rollY=FALSE)
{
  return (.Taccost(x, y, directions, nblocks, rollX, rollY))

})

.Taccost <- function(x, y, directions, nblocks, rollX, rollY)
{
  .check_options(directions, nblocks, rollX, rollY)
  if (!raster::compareRaster(x, y, extent = TRUE, rowcol = TRUE, res = TRUE, crs = FALSE,
                             stopiffalse = FALSE)) {
    stop("`x` and `y` must have the same extent, number of rows and columns, and resolution.")
  }
  if (!raster::compareCRS(x, y, unknown = TRUE)) {  # a missing CRS counts as a match
    .warn_crs()
  }
  ncols <- ncol(x)
  nrows <- nrow(x)

  nodataval <- -9999.0

  # Call the c++ accost function
  # The result is a matrix of travel cost and catchments values

  result <- doAccost(getValues(x), getValues(y), nrows, ncols, nblocks, directions, xres(x), -yres(x), xmin(x), ymax(x), nodataval, isLonLat(x), as.logical(rollX), as.logical(rollY))

  # Create a rasterstack
  c1 <- as(x, 'RasterLayer')
  c1 <- setValues(c1, result$cost)

  c2 <- as(x, 'RasterLayer')
  c2 <- setValues(c2, result$target)

  return(raster::stack(c1, c2))
}
