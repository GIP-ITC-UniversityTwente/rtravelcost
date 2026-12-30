#' rtravelcost: accumulated travel cost and catchments
#'
#' Computes, for every cell of a friction raster, the accumulated cost of travelling to the nearest
#' target, and the target that cell belongs to (its catchment). The search is a multi-source
#' Dijkstra on 4 to 32 neighbours per cell, optionally split into tiles that run in parallel.
#'
#' Two functions are provided:
#' * [accosts()] works on rasters in R: `terra` `SpatRaster` objects (with raster, `SpatVector` or
#'   `sf` targets), or `raster` `RasterLayer` objects.
#' * [accumcosts()] works on files read with GDAL and writes its results to files. Use it for
#'   rasters too large to hold in memory or for vector targets.
#'
#' @section Costs:
#' The cost of a step between two neighbouring cells is the mean of their two friction values
#' times the length of the step. Step lengths are in map units for projected rasters, and in
#' metres on the WGS84 ellipsoid for geographic (longitude/latitude) rasters. So with a friction
#' in hours per metre, the accumulated cost is in hours.
#'
#' @keywords internal
#' @useDynLib rtravelcost, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom methods as setGeneric setMethod signature
#' @importClassesFrom raster RasterLayer
#' @importClassesFrom terra SpatRaster SpatVector
#' @importFrom raster getValues setValues xres yres xmin ymax isLonLat ncol nrow stack raster
"_PACKAGE"
