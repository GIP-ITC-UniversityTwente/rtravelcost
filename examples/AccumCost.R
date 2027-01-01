# File example: friction raster + target cities (shapefile, attribute "fid"), split into 5 x 5 tiles.
# Run from the repository root.
library(terra)
library(rtravelcost)

friction_file <- "examples/inputs/frictiongrid.tif"
targets_file  <- "examples/inputs/targetcities.shp"
dir.create("examples/outputs", showWarnings = FALSE)

# 1. File paths: GDAL reads the inputs and writes both outputs; the result is a file-backed SpatRaster
t0 <- Sys.time()
result <- accosts(friction_file, targets_file, directions = 8, nblocks = 5, field = "fid",
                  outputpath1 = "examples/outputs/cost.tif",
                  outputpath2 = "examples/outputs/target.tif")
print(Sys.time() - t0)
result

# 2. The same in memory, from terra objects (targets are rasterized onto the friction grid)
friction <- rast(friction_file)
cities <- vect(targets_file)
t0 <- Sys.time()
result_mem <- accosts(friction, cities, directions = 8, nblocks = 5, field = "fid")
print(Sys.time() - t0)

plot(result$cost, main = "Accumulated cost")
plot(cities, add = TRUE, pch = 20)
plot(result$target, main = "Catchments (target id)", type = "classes", legend = FALSE)
