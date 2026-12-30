.onLoad <- function(libname, pkgname) {
  # Windows builds bundle GDAL and PROJ statically, with their data files in gdal/ and proj/ (see
  # src/Makevars.ucrt). Point GDAL and PROJ at them, so that a PROJ_LIB or GDAL_DATA set for other
  # software (QGIS, PostGIS, ...) with another version is not used: a mismatched proj.db makes CRS
  # lookups and reprojection fail. Elsewhere the system GDAL and PROJ find their own data, and these
  # folders do not exist.
  gdal_data <- system.file("gdal", package = pkgname, lib.loc = libname)
  proj_data <- system.file("proj", package = pkgname, lib.loc = libname)
  if (nzchar(gdal_data) || nzchar(proj_data)) {
    setGdalDataPaths(gdal_data, proj_data)
  }
}
