# rtravelcost

Accumulated travel cost and catchments over a friction raster, for R.

For every cell of a friction raster (the cost of crossing a cell, for example travel time per
metre), rtravelcost computes the lowest accumulated cost of reaching any of a set of targets, such
as health facilities, markets or cities, and which target that is. The result is two rasters: the
accumulated cost, and the catchments, the area each target serves.

- Multi-source Dijkstra search with 4, 8, 16, 20, 24 or 32 neighbours per cell.
- Parallel: the raster can be split into tiles that are computed on separate threads, with the same
  result as a single tile.
- Geodesic step lengths (WGS84 ellipsoid) on longitude/latitude rasters, and wrapping of global
  grids east-west and across the poles.
- Inputs as `terra` or `raster` objects, or as files in any raster or vector format GDAL reads.
  With files, GDAL reads the inputs and writes the results, so rasters too large for R's memory
  work too.
- The core is written in C++17.

## Installation

rtravelcost compiles C++ code against GDAL and PROJ.

- **Windows:** install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching your R
  version. It includes GDAL, PROJ and GEOS.
- **Ubuntu/Debian:** `sudo apt-get install libgdal-dev libproj-dev libgeos-dev libsqlite3-dev`
- **macOS:** `brew install gdal proj geos pkg-config`

Then install from GitHub:

```r
# install.packages("remotes")
remotes::install_github("GIP-ITC-UniversityTwente/rtravelcost")
```

or from a clone of this repository, with `R CMD INSTALL .` in its folder.

## Usage

One function, `accosts()`, takes the friction `x` and the targets `y`. Its method depends on what
you pass.

### `terra` objects

```r
library(rtravelcost)

friction <- terra::rast(nrows = 6, ncols = 7, xmin = 0, xmax = 7, ymin = 0, ymax = 6,
                        crs = "+proj=utm +zone=31 +datum=WGS84 +units=m +no_defs")
terra::values(friction) <- c(2, 2, 1, 1, 5, 5, 5,
                             2, 2, 8, 8, 5, 2, 1,
                             7, 1, 1, 8, 2, 2, 2,
                             8, 7, 8, 8, 8, 8, 5,
                             8, 8, 1, 1, 5, 3, 9,
                             8, 1, 1, 2, 5, 3, 9)

# Targets as a raster: every cell that is not NA is a target, and its value is the target's id
targets <- terra::rast(friction)
targets[2, 2] <- 1
targets[5, 6] <- 2

result <- accosts(friction, targets, directions = 8)
result            # a SpatRaster with layers "cost" and "target"
terra::plot(result)

# Targets as points (or lines, or polygons), with their ids in an attribute
points <- terra::vect(cbind(x = c(1.5, 5.5), y = c(4.5, 1.5)), atts = data.frame(id = 1:2),
                      crs = "+proj=utm +zone=31 +datum=WGS84 +units=m +no_defs")
result <- accosts(friction, points, field = "id")
```

`sf` objects work as targets too.

### Files

```r
result <- accosts("friction.tif", "facilities.gpkg", field = "id", directions = 16, nblocks = 4,
                  outputpath1 = "cost.tif", outputpath2 = "catchments.tif")
```

The targets can be a raster file with the same grid as the friction, or a vector file (only its
first layer is used). The result is a `SpatRaster` that reads the two output files. Without
`outputpath1` and `outputpath2`, the outputs go to temporary files.

### `raster` objects and `accumcosts()`

Earlier versions worked with the `raster` package, and that still works:

```r
result <- accosts(raster::raster(friction), raster::raster(targets))  # a RasterStack
```

`accumcosts()` is the earlier function for files. It returns a `RasterStack` and by default writes
`access_min.tif` and `access_zones.tif` to the working directory. New code should use `accosts()`
with `terra` objects or files: `raster` is no longer developed.

## Arguments

| Argument | Meaning |
|---|---|
| `x` | The friction: a single-layer `SpatRaster`, a `RasterLayer`, or a raster file path. |
| `y` | The targets: a raster with the grid of `x`, or vector data (`SpatVector`, `sf` or a vector file path). |
| `directions` | Neighbours per cell: 4, 8 (default), 16, 20, 24 or 32. More neighbours give paths closer to straight lines but take longer. |
| `nblocks` | Split the raster into `nblocks` × `nblocks` tiles computed in parallel, on at most as many threads as the machine runs at once. At most the number of rows and of columns. Default 1. |
| `rollX` | `TRUE` to connect the east and west edges, for a global raster. |
| `rollY` | `TRUE` to let paths cross the north and south edges as they cross a pole, continuing on the opposite meridian, for a global raster. |
| `field` | For vector targets: the numeric attribute that holds the target ids. |
| `outputpath1`, `outputpath2` | For files: where to write the cost and the target ids. |
| `format` | For files: the GDAL driver for the outputs, for example `"GTiff"` (default), `"HFA"` or `"ENVI"`. |

See `?accosts` for the details.

## How costs are computed

The cost of a step between two neighbouring cells is the mean of their two friction values times
the length of the step. A cell's accumulated cost is the sum along the cheapest path to a target.

- **Units.** Step lengths are in map units on projected rasters, and in metres on
  longitude/latitude rasters. The cost is in friction units × length units: with a friction in
  minutes per metre, the cost is in minutes.
- **Targets** have cost 0. Ids must be whole numbers in the 32-bit integer range. Several cells (or
  features) can share an id.
- **Barriers.** `NA` (or nodata) friction cells are never crossed.
- **Output values.** Cells that are barriers, or that cannot reach any target, are `NA` in both
  layers. In output files they hold the nodata value -9999. Costs are written as Float32 and ids as
  Int32.
- **Catchments.** The `target` layer holds the id of the target each cell reaches most cheaply.

## Development

- Build and install: `R CMD INSTALL .`, or *Build → Build Binary Package* in RStudio. On Windows
  you need Rtools.
- Tests: `testthat` is in `tests/testthat`. Run them with `devtools::test()`, or with
  `R CMD check`.
- Documentation: the help pages and `NAMESPACE` are generated with roxygen2 from the comments in
  `R/`. Edit those comments and run `roxygen2::roxygenise()`.
- C++ entry points: after changing an `// [[Rcpp::export]]` function, run
  `Rcpp::compileAttributes()`.

## License

GPL (>= 3)
