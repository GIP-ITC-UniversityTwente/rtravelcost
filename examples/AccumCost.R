library(raster)
library(rtravelcost)

memory.limit(999999999999)
memory.size(999999999999)


startTime = Sys.time()
result <- accumcosts(x="/inputs/frictiongrid.tif", y="/inputs/targetcities.shp",
           directions=8, outputpath1="/outputs/result1.tif",
           outputpath2="/outputs/result2.tif", nblocks=5, format="GTiff", field="fid", rollX=FALSE, rollY=FALSE)

print(Sys.time() - startTime)

