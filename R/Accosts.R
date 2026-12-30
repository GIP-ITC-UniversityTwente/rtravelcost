#' Accumulated travel cost and catchments for in-memory rasters
#'
#' For every cell of a friction raster, computes the lowest accumulated cost of travelling to any
#' target, and which target that is.
#'
#' @param x A `RasterLayer`: the friction, the cost of crossing one map unit (one metre on a
#'   geographic raster) of the cell. Values should be positive. `NA` cells are barriers: paths do
#'   not cross them.
#' @param y A `RasterLayer` with the same extent, resolution and number of cells as `x`: the
#'   targets. Every non-`NA` cell is a target, and its value is the target id. Ids must be whole
#'   numbers in the 32-bit integer range. Several cells can share an id, for example to represent
#'   one large target.
#' @param directions The number of neighbours each cell connects to: 4, 8, 16, 20, 24 or 32. More
#'   neighbours give paths closer to straight lines, at a higher cost in time.
#' @param nblocks The number of tiles in each direction: the raster is split into
#'   `nblocks * nblocks` tiles computed in parallel, one thread each. It must divide both the number
#'   of rows and the number of columns. The result does not depend on `nblocks`.
#' @param rollX `TRUE` to connect the east and west edges of the raster. Use it for a global
#'   raster.
#' @param rollY `TRUE` to let paths cross the north and south edges as they cross a pole: a step
#'   past the top or bottom row continues on the opposite meridian. Use it for a global raster.
#' @param ... Arguments passed to methods.
#'
#' @return A `RasterStack` with two layers, in the geometry of `x`:
#' 1. The accumulated cost to the nearest target: 0 on targets, `NA` on barriers and on cells that
#'    cannot reach a target.
#' 2. The id of that target, so cells with the same value form a catchment. `NA` where the cost is
#'    `NA`.
#'
#' The cost of a step is the mean friction of the two cells times the length of the step. See
#' [rtravelcost-package] for the units.
#'
#' @seealso [accumcosts()] for rasters in files and for vector targets.
#'
#' @examples
#' friction <- raster::raster(nrows = 6, ncols = 7, xmn = 0, xmx = 7, ymn = 0, ymx = 6,
#'                            crs = "+proj=utm +zone=31 +datum=WGS84 +units=m")
#' friction[] <- c(2, 2, 1, 1, 5, 5, 5,
#'                 2, 2, 8, 8, 5, 2, 1,
#'                 7, 1, 1, 8, 2, 2, 2,
#'                 8, 7, 8, 8, 8, 8, 5,
#'                 8, 8, 1, 1, 5, 3, 9,
#'                 8, 1, 1, 2, 5, 3, 9)
#'
#' # Two targets, with ids 1 and 2
#' targets <- raster::raster(friction)
#' targets[] <- NA
#' targets[2, 2] <- 1
#' targets[5, 6] <- 2
#'
#' result <- accosts(friction, targets, directions = 8)
#' cost <- result[[1]]
#' catchment <- result[[2]]
#' raster::as.matrix(cost)
#' raster::as.matrix(catchment)
#'
#' # The same, on 4 threads (2 x 2 tiles would need an even number of rows and columns)
#' friction2 <- raster::disaggregate(friction, 2)
#' targets2 <- raster::disaggregate(targets, 2)
#' result2 <- accosts(friction2, targets2, directions = 16, nblocks = 2)
#'
#' @export
setGeneric("accosts", function(x, y, directions, ...)
  standardGeneric("accosts") )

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
