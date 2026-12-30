#' Accumulated travel cost and catchments for files (earlier interface)
#'
#' The earlier function for files, kept so that existing code keeps working. It computes the same
#' as [accosts()] with file paths, but returns a `RasterStack` and by default writes its outputs to
#' the working directory. New code should call [accosts()], which returns a `SpatRaster`.
#'
#' @inheritParams accosts
#' @param x Path to the friction raster, in any format GDAL reads. See [accosts()].
#' @param y Path to the targets: a raster file with the grid of `x`, or a vector file. See
#'   [accosts()].
#' @param outputpath1,outputpath2 Where to write the accumulated cost (Float32) and the target ids
#'   (Int32). Existing files are overwritten.
#' @param format The GDAL driver for both outputs, for example `"GTiff"`, `"HFA"` or `"ENVI"`. The
#'   driver must be able to create files.
#'
#' @return A `RasterStack` that reads the two output files. In the files, barriers and unreachable
#'   cells hold the nodata value -9999; they read as `NA`.
#'
#' @seealso [accosts()], which handles files, `terra` and `raster` objects.
#'
#' @examples
#' dir <- tempfile("rtravelcost")
#' dir.create(dir)
#'
#' # A 10 x 10 friction raster of 0.1 degree cells near the equator. With a friction of 1,
#' # the cost is the distance in metres.
#' friction <- raster::raster(nrows = 10, ncols = 10, xmn = 30, xmx = 31, ymn = -1, ymx = 0,
#'                            crs = "+proj=longlat +datum=WGS84")
#' friction[] <- 1
#' friction[3:8, 5] <- NA  # a wall, with gaps at both ends
#' friction_file <- file.path(dir, "friction.tif")
#' raster::writeRaster(friction, friction_file)
#'
#' # Raster targets: cell values are target ids
#' targets <- raster::raster(friction)
#' targets[] <- NA
#' targets[5, 2] <- 1
#' targets[5, 9] <- 2
#' targets_file <- file.path(dir, "targets.tif")
#' raster::writeRaster(targets, targets_file)
#'
#' result <- accumcosts(friction_file, targets_file, directions = 8,
#'                      outputpath1 = file.path(dir, "cost.tif"),
#'                      outputpath2 = file.path(dir, "zones.tif"))
#' round(raster::as.matrix(result[[1]]))
#' raster::as.matrix(result[[2]])
#'
#' # Vector targets: the same two points, with their ids in the attribute "id".
#' # GeoJSON coordinates are longitude and latitude.
#' points_file <- file.path(dir, "targets.geojson")
#' writeLines(c('{"type": "FeatureCollection", "features": [',
#'   '{"type": "Feature", "properties": {"id": 1},',
#'   ' "geometry": {"type": "Point", "coordinates": [30.15, -0.45]}},',
#'   '{"type": "Feature", "properties": {"id": 2},',
#'   ' "geometry": {"type": "Point", "coordinates": [30.85, -0.45]}}',
#'   ']}'), points_file)
#'
#' result2 <- accumcosts(friction_file, points_file, directions = 16, field = "id",
#'                       outputpath1 = file.path(dir, "cost2.tif"),
#'                       outputpath2 = file.path(dir, "zones2.tif"))
#' raster::as.matrix(result2[[2]])
#'
#' unlink(dir, recursive = TRUE)
#'
#' @export
setGeneric("accumcosts", function(x, y, directions = 8, ...)
  standardGeneric("accumcosts") )

#' @rdname accumcosts
#' @export
setMethod("accumcosts",
          signature(x = "character", y = "character"),
          def = function(x, y, directions = 8, nblocks = 1, rollX = FALSE, rollY = FALSE,
                         outputpath1 = "access_min.tif", outputpath2 = "access_zones.tif", field = "",
                         format = "GTiff")
{
  .accost_files(x, y, directions, nblocks, rollX, rollY, outputpath1, outputpath2, field, format)
  raster::stack(raster::raster(outputpath1), raster::raster(outputpath2))
})

# The file path shared by accosts(<character>, <character>) and accumcosts(): GDAL reads the inputs
# and writes both outputs, or stops with an error and writes nothing.
.accost_files <- function(x, y, directions, nblocks, rollX, rollY, outputpath1, outputpath2, field, format) {
  for (arg in list(list(x, "x"), list(y, "y"), list(outputpath1, "outputpath1"),
                   list(outputpath2, "outputpath2"), list(field, "field"), list(format, "format"))) {
    if (!is.character(arg[[1]]) || length(arg[[1]]) != 1 || is.na(arg[[1]])) {
      stop(sprintf("`%s` must be a single string.", arg[[2]]))
    }
  }
  .check_options(directions, nblocks, rollX, rollY)
  # C++ compares the two output paths as strings; also catch the same file written differently
  same_file <- function(a, b) {
    norm <- function(p) file.path(normalizePath(dirname(p), winslash = "/", mustWork = FALSE), basename(p))
    if (.Platform$OS.type == "windows") tolower(norm(a)) == tolower(norm(b)) else norm(a) == norm(b)
  }
  if (nzchar(outputpath1) && same_file(outputpath1, outputpath2)) {
    stop("`outputpath1` and `outputpath2` must be different files.")
  }
  if (!file.exists(x)) {
    stop("Path for the input friction file is invalid: ", x)
  }
  if (!file.exists(y)) {
    stop("Path for the input target file is invalid: ", y)
  }
  do_Accosts(x, y, directions, nblocks, outputpath1, outputpath2, field, format, as.logical(rollX),
             as.logical(rollY))
  invisible(c(outputpath1, outputpath2))
}
