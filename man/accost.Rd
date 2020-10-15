\name{accosts}
\docType{methods}
\alias{accosts}

\title{Accumulative Costs, Catchments}

\description{
Calculates accumulative costs for a friction grid based on targets. The costs is the travel time from every pixel (source) to the targets. The result of this function is a \code{RasterStack}.
}

\usage{
\S4method{accosts}{Raster,Raster}(x, y, directions=8)
\S4method{accosts}{Raster,Raster}(x, y, directions=8, nblocks=1, xWrap=1, yWrap=1)
\S4method{accosts}{Raster,Raster}(x, y, directions=8, nblocks=5, xWrap=1, yWrap=1)
}

\arguments{
\item{x}{Raster* object. The friction raster}

\item{y}{Raster* object. The targets raster. \code{Must be in the same reference and resolution as the friction raster}}

\item{directions}{numeric. Specifies the number of neighbors for each cell. Cells can have 4, 8, 16, 20, 24, 32 neighbors. The default option is 8.}

\item{nblocks}{numeric. Set this option to enable parallel computation. Blocksize is the number of partitions of the raster in the x and y direction.}

\item{xWrap}{numeric. Set this option to \code{1} to wrap the grid in the E-W direction if your friction raster is using a spherical reference system.}

\item{yWrap}{numeric. Set this option to \code{1} to wrap the grid in the N-E direction if your friction raster is using a spherical reference system.}
}

\value{
RasterStack
}

\examples{
friction <- raster("inputs/friction.tif")

targets <- raster("inputs/targets.tif")

result < accosts(x=friction, y=targets, directions=8)

result < accosts(x=friction, y=targets, directions=8,  nblocks=2)

result < accosts(x=friction, y=targets, directions=8,  nblocks=2, wrapX=1, wrapY=1)

traveltime = result$layer.1

catchments = result$layer.2

}

\keyword{methods}
\keyword{spatial}
