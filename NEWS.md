# rtravelcost 0.2.0

This release makes `accosts()` the main entry point and adds support for terra. It also fixes several
bugs that gave wrong results or crashed R. **Some results differ from 0.1.2**: see the changes below
that can affect results.

## Changes that can affect results

* **Geographic (longitude/latitude) rasters:** step lengths are now exact ellipsoidal distances. In
  0.1.2 they could be off by up to 0.34%, north–south moves cost more than the same moves south–north,
  and paths across a pole were about 40% too long. On a typical grid, costs change by a median of 0.16%
  and a few cells near catchment boundaries change catchment. Costs are now accumulated in double
  precision.
* **Unreachable cells** (cut off from every target by barriers) are now `NA`, or nodata (-9999) in
  output files. In 0.1.2 they had cost -2 and catchment 0.
* **Tiled runs (`nblocks > 1`)** now give exactly the same result as `nblocks = 1`. In 0.1.2 they were
  wrong near tile edges with 16, 20, 24 or 32 directions or with `rollX`/`rollY`, and a target with id 0
  did not spread across tiles.
* **Target rasters with a nodata value** (for example 0) are read correctly. In 0.1.2 that value was
  also used as the friction's nodata, which could give large negative costs.
* **Target ids** are kept exact over the whole Int32 range. In 0.1.2, ids above 2^24 were rounded and
  negative ids came out as huge numbers.
* **`rollY`** now crosses the north edge correctly.

## Changes that can break existing code

* `field` is required for vector targets. In 0.1.2, a missing or wrong `field` returned a result
  without targets.
* Target ids must be whole numbers in the Int32 range. File outputs also reject the id -9999, because
  -9999 marks nodata there.
* A target raster must have the same grid as the friction. A target raster without a nodata value, in
  which every cell is a target, is rejected.
* `accumcosts()` raises an error when it fails, instead of returning `NULL`. Its default zone file is
  now `access_zones.tif` instead of `access_zones.tiff`.
* `nblocks` must be at least 1 and at most the number of rows and of columns.
* Arguments are checked in R. Invalid values such as `NA`, vectors or unsupported `directions` now
  raise an error.
* Only `accosts()` and `accumcosts()` are exported. The internal `doAccost()`, `do_Accosts()` and
  `doPixFromCell()` are no longer available.

## New features

* `accosts()` accepts terra objects: a `SpatRaster` friction with `SpatRaster`, `SpatVector` or sf
  targets. It returns a `SpatRaster` with layers `cost` and `target`. Vector targets are reprojected to
  the friction's CRS when needed.
* `accosts(<character>, <character>)` works on files in any raster or vector format that GDAL reads.
  By default it writes the outputs to temporary files and returns a file-backed `SpatRaster`.
  `accumcosts()` remains available for existing code.
* `directions` defaults to 8 in every method.
* `nblocks` no longer has to divide the number of rows and columns. Tiles run on at most as many
  threads as the machine has cores (0.1.2 started `nblocks²` threads).
* Lower memory use: peak extra memory per cell drops from 52 to 42 bytes in memory, and from 57 to 33
  bytes with vector files.

## Bug fixes

* Invalid input no longer ends the R session. It raises an R error, and GDAL's own message is
  included when GDAL fails.
* Fixed crashes with multi-layer vector sources and with non-raster output formats.
* The package no longer shuts down GDAL after each call, which could break sf or terra in the same
  session.
* Output paths and the output format are checked before any work is done, so a failed run leaves no
  files behind.
* On Windows, the bundled GDAL and PROJ data are used. This means a `PROJ_LIB` set by QGIS, PostGIS or
  OSGeo4W no longer makes CRS lookups fail, which used to leave vector targets with nothing burned in.
* The package installs on Linux and macOS again (the `configure` script was broken).
* Fixed GDAL resource leaks, and a race between threads on the visited flags.

## Other

* Documentation is generated with roxygen2, with runnable examples. The README is rewritten.
* Added a testthat suite (291 expectations) and a stand-alone C++ test of the algorithm. R CMD check
  runs on Windows, macOS and Ubuntu in GitHub Actions.
* raster and terra are declared in Imports, so `library(raster)` is no longer needed.
* The algorithm is now plain C++17 with no R or GDAL dependency.
