#' Accumulated travel cost and catchments for files
#'
#' The file-based version of [accosts()]: reads the friction and the targets with GDAL, writes the
#' accumulated cost and the catchments to two raster files, and returns them.
#'
#' @param x Path to the friction raster, in any format GDAL reads. Band 1 is used. Values should be
#'   positive; nodata cells are barriers. See [accosts()].
#' @param y Path to the targets: either a raster with the same size and resolution as `x`, where
#'   every cell that is not nodata is a target and its value is the target id, or a vector dataset
#'   (points, lines or polygons), which is burned into the grid of `x`. Only its first layer is
#'   used. If the vector and `x` have different coordinate reference systems, the vector is
#'   reprojected to that of `x`. Note that GeoJSON without a `crs` member is longitude/latitude.
#'   Ids must be whole numbers in the 32-bit integer range.
#' @param directions The number of neighbours each cell connects to: 4, 8, 16, 20, 24 or 32.
#' @param nblocks,rollX,rollY Tiling and wrapping, as in [accosts()].
#' @param outputpath1 Path of the output raster with the accumulated cost. An existing file is
#'   overwritten.
#' @param outputpath2 Path of the output raster with the target id of each cell (the catchments).
#'   Must differ from `outputpath1`.
#' @param field For vector targets, the name of the numeric attribute that holds the target ids.
#'   Ignored for raster targets.
#' @param format The GDAL driver for both outputs, for example `"GTiff"`, `"HFA"` or `"ENVI"`. The
#'   driver must be able to create files.
#' @param ... Arguments passed to methods.
#'
#' @return A `RasterStack` that reads the two output files: the accumulated cost (Float32) and the
#'   target ids (Int32). In the files, barriers and unreachable cells hold the nodata value -9999;
#'   they read as `NA`.
#'
#' @seealso [accosts()] for rasters in memory.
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
          signature(x = "character", y= "character"),
          def = function(x, y, directions=8,
                         nblocks=1, rollX=FALSE, rollY=FALSE, outputpath1="access_min.tif",
                         outputpath2="access_zones.tif", field="", format="GTiff")
          {
            return (.Taccosts(x, y, directions, nblocks, rollX, rollY, outputpath1, outputpath2, field, format))
})

.Taccosts <- function(x, y, directions, nblocks, rollX, rollY, outputpath1, outputpath2, field, format){
  if(!file.exists(x)){
    stop(paste('Path for the input friction file is invalid: ', x, sep=" "))
  }
  if(!file.exists(y)){
    stop(paste('Path for the input target file is invalid: ', y, sep=" "))
  }
  do_Accosts(x, y, directions, nblocks,outputpath1, outputpath2, field, format, rollX, rollY)
  if (file.exists(outputpath1) && file.exists(outputpath2))
    return (raster::stack(raster::raster(outputpath1), raster::raster(outputpath2)))
}
