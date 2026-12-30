#' Accumulated travel cost and catchments for in-memory rasters
#'
#' For every cell of a friction raster, computes the lowest accumulated cost of travelling to any
#' target, and which target that is.
#'
#' Methods exist for `terra` objects (`SpatRaster` friction, with `SpatRaster`, `SpatVector` or `sf`
#' targets) and for `raster` objects (`RasterLayer` friction and targets). New code should use
#' `terra`: the `raster` package is no longer developed.
#'
#' @param x The friction, as a single-layer `SpatRaster` or a `RasterLayer`: the cost of crossing
#'   one map unit (one metre on a geographic raster) of the cell. Values should be positive. `NA`
#'   cells are barriers: paths do not cross them.
#' @param y The targets, either as a raster or as vector data.
#'
#'   A raster (`SpatRaster` with one layer for a `SpatRaster` friction, `RasterLayer` for a
#'   `RasterLayer` friction) must have the same extent, resolution and number of cells as `x`.
#'   Every non-`NA` cell is a target, and its value is the target id. Ids must be whole numbers in
#'   the 32-bit integer range. Several cells can share an id, for example to represent one large
#'   target.
#'
#'   Vector data (`SpatVector` or `sf`; points, lines or polygons, only with a `SpatRaster`
#'   friction) is burned into the grid of `x` with [terra::rasterize()], taking the ids from the
#'   attribute `field`. If it has a different coordinate reference system, it is first projected to
#'   that of `x`.
#' @param directions The number of neighbours each cell connects to: 4, 8, 16, 20, 24 or 32. More
#'   neighbours give paths closer to straight lines, at a higher cost in time.
#' @param nblocks The number of tiles in each direction: the raster is split into
#'   `nblocks * nblocks` tiles computed in parallel, one thread each. It must divide both the number
#'   of rows and the number of columns. The result does not depend on `nblocks`.
#' @param rollX `TRUE` to connect the east and west edges of the raster. Use it for a global
#'   raster.
#' @param rollY `TRUE` to let paths cross the north and south edges as they cross a pole: a step
#'   past the top or bottom row continues on the opposite meridian. Use it for a global raster.
#' @param field For vector targets: the name of the numeric attribute that holds the target ids.
#' @param ... Arguments passed to methods.
#'
#' @return Two layers, in the geometry of `x`:
#' 1. The accumulated cost to the nearest target: 0 on targets, `NA` on barriers and on cells that
#'    cannot reach a target.
#' 2. The id of that target, so cells with the same value form a catchment. `NA` where the cost is
#'    `NA`.
#'
#' For a `SpatRaster` friction, a `SpatRaster` with layers named `cost` and `target`. For a
#' `RasterLayer` friction, a `RasterStack`, as in earlier versions.
#'
#' The cost of a step is the mean friction of the two cells times the length of the step. See
#' [rtravelcost-package] for the units.
#'
#' @seealso [accumcosts()] for rasters and vector data in files, without loading them into R.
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
#' # On 4 threads (2 x 2 tiles need an even number of rows and columns)
#' friction2 <- terra::disagg(friction, 2)
#' targets2 <- terra::disagg(targets, 2)
#' result3 <- accosts(friction2, targets2, directions = 16, nblocks = 2)
#'
#' # raster objects work too, and return a RasterStack
#' result4 <- accosts(raster::raster(friction), raster::raster(targets))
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
  .accost_spat(x, terra::values(y, mat = FALSE), directions, nblocks, rollX, rollY)
})

#' @rdname accosts
#' @export
setMethod("accosts",
          signature(x = "SpatRaster", y = "SpatVector"),
          def = function(x, y, directions = 8, nblocks = 1, rollX = FALSE, rollY = FALSE, field)
{
  .check_one_layer(x, "x")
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
  result <- doAccost(terra::values(x, mat = FALSE), targets, terra::nrow(x), terra::ncol(x), nblocks,
                     directions, terra::xres(x), -terra::yres(x), terra::xmin(x), terra::ymax(x), -9999.0,
                     nzchar(terra::crs(x)) && isTRUE(terra::is.lonlat(x, perhaps = FALSE, warn = FALSE)),
                     rollX, rollY)
  out <- terra::rast(x, nlyrs = 2, names = c("cost", "target"))
  terra::values(out) <- t(result)
  out
}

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
  ncols <- ncol(x)
  nrows <- nrow(x)

  nodataval <- -9999.0

  # Call the c++ accost function
  # The result is a matrix of travel cost and catchments values

  result <- doAccost(getValues(x), getValues(y), nrows, ncols, nblocks, directions, xres(x), -yres(x), xmin(x), ymax(x), nodataval, isLonLat(x), rollX, rollY)

  # Create a rasterstack
  c1 <- as(x, 'RasterLayer')
  c1 <- setValues(c1, result[1,])

  c2 <- as(x, 'RasterLayer')
  c2 <- setValues(c2, result[2,])

  return(raster::stack(c1, c2))
}
