#pragma once
// GDAL file input and output, and helpers for GDAL datasets and errors. Used by the R entry points.
#include <vector>
#include <Rcpp.h>
#include "objects.h"

#include <gdal_priv.h>
#include<cpl_conv.h>
#include "limits.h"
#include<gdal_alg.h>
#include <cpl_error.h>
#include <memory>
#include <string>

// Closes a GDAL dataset when it goes out of scope, including when Rcpp::stop unwinds the stack.
struct GDALDatasetCloser {
  void operator()(GDALDataset* ds) const { if (ds != NULL) GDALClose((GDALDatasetH)ds); }
};
typedef std::unique_ptr<GDALDataset, GDALDatasetCloser> DatasetPtr;

// Computes the costs and writes both output rasters. Takes ownership of the target dataset.
void writeRaster(GDALDataset* poDataset, DatasetPtr srcDataset, options opts);

// Stops GDAL from printing its own error messages while in scope, and restores the previous handler
// on exit (also when an R error unwinds the stack). GDAL still records the last error, so it can be
// added to R error messages with gdalErrorDetail().
struct ScopedQuietGDALErrors {
  ScopedQuietGDALErrors() { CPLErrorReset(); CPLPushErrorHandler(CPLQuietErrorHandler); }
  ~ScopedQuietGDALErrors() { CPLPopErrorHandler(); }
  ScopedQuietGDALErrors(const ScopedQuietGDALErrors&) = delete;
  ScopedQuietGDALErrors& operator=(const ScopedQuietGDALErrors&) = delete;
};

// " (GDAL: <last error message>)", or "" if GDAL recorded no error.
inline std::string gdalErrorDetail() {
  const char* msg = CPLGetLastErrorMsg();
  return (msg != NULL && *msg != '\0') ? std::string(" (GDAL: ") + msg + ")" : std::string();
}
