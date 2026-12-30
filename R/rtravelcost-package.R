#' rtravelcost: accumulated travel cost and catchments
#'
#' Computes, for every cell of a friction raster, the accumulated cost of travelling to the nearest
#' target, and the target that cell belongs to (its catchment). The search is a multi-source
#' Dijkstra on 4 to 32 neighbours per cell, optionally split into tiles that run in parallel.
#'
#' [accosts()] does it all. It takes `terra` objects (a `SpatRaster` friction with `SpatRaster`,
#' `SpatVector` or `sf` targets), `raster` objects (`RasterLayer`), or file paths. With file paths,
#' GDAL reads the inputs and the results are written to files, so rasters too large to hold in
#' memory work too. [accumcosts()] is the earlier interface for files, kept for existing code.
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
