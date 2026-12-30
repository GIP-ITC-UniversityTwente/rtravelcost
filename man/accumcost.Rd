\name{accumcosts}
\docType{methods}
\alias{accumcosts}

\title{Accumulative Costs, Catchments}

\description{
Calculates accumulative costs for a friction grid based on targets. The costs is the travel time from every pixel (source) to the targets. The result of this function is a \code{RasterStack}.
}

\usage{
\S4method{accumcosts}{character,character}(x, y, directions=8)
\S4method{accumcosts}{character,character}(x, y, directions=8, nblocks=1, rollX=1, rollY=1,)
\S4method{accumcosts}{character,character}(x, y, directions=8, nblocks=5, rollX=1, rollY=1, outputpath1="access_min.tif", outputpath2="access_zones.tif", field="", format="GTiff")
}

\arguments{
\item{x}{character. The path to the friction raster}

\item{y}{character. The path to the targets raster/vector data. Accepts points, linestring, polygons in vector or raster format. \code{Must be in the same reference and resolution as the friction raster}}

\item{directions}{numeric. Specifies the number of neighbors for each cell. Cells can have 4, 8, 16, 20, 24, 32 neighbors. The default option is 8.}

\item{...}{Additional arguments:

\code{nblocks}{numeric. Set this option to enable parallel computation. Blocksize is the number of partitions of the raster in the x and y direction.}

\code{rollX}{Logical. Set this option to \code{TRUE} to wrap the grid in the E-W direction if your friction raster is using a spherical reference system.}

\code{rollY}{Logical. Set this option to \code{TRUE} to wrap the grid in the N-E direction if your friction raster is using a spherical reference system.}

\code{outputpath1}{character. Points to the path of the output accumulative costs raster. If this output path is not specified, the output raster will be written to the disk with a default name of \code{access_min.tif}}

\code{outputpath2}{character. Points to the path of the output catchments raster.  If this output path is not specified, the output raster will be written to the disk with a default name of \code{access_zones.tif}}

\code{field}{character. If \code{y} is a vector, specify the attribute with unique identifier for the targets}

\code{format}{character. Choose this to indicate the format for the output rasters. Default is GTiff}
}
}

\value{
RasterStack
}

\examples{

result <- accosts(x="inputs/friction.tif", y="inputs/targets.tif", directions=8)

result <- accosts(x=friction, y="inputs/targets.shp", directions=8,  nblocks=2, field="Id")

result <- accosts(x="inputs/friction.tif", y="inputs/targets.shp", directions=8, field="Id",  nblocks=2, rollX=1, rollY=1)

result <- accosts(x="inputs/friction.tif", y="inputs/targets.shp", directions=8, field="Id", outputpath1="outputs/myoutput1.tif", outputpath2="outputs/myoutput2.tif",,  nblocks=2, rollX=1, rollY=1)

traveltime <- result$layer.1

catchments <- result$layer.2

}

\keyword{methods}
\keyword{spatial}
