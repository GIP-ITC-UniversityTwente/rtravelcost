// File input and output with GDAL: reads the friction and the targets, runs accost, writes both rasters.
#include "core.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>

using namespace Rcpp;
using namespace std;

// Takes ownership of the target dataset, to close it as soon as its target cells are read.
void writeRaster(GDALDataset* poDataset, DatasetPtr srcDataset, options opts)
{
  // Validate the outputs first, so a bad path or format fails before anything is read or computed
  if (opts.filename1.empty() || opts.filename2.empty()) {
    Rcpp::stop("Output paths must not be empty.");
  }
  if (opts.filename1 == opts.filename2) {
    Rcpp::stop("The cost and zone outputs must be different files (both are '%s').", opts.filename1);
  }
  GDALDriver* poDriver = GetGDALDriverManager()->GetDriverByName(opts.format.c_str());
  if (poDriver == NULL) {
    Rcpp::stop("Unknown output format: '%s'.", opts.format);
  }
  const std::string driverName = poDriver->GetDescription();
  if (poDriver->GetMetadataItem(GDAL_DCAP_RASTER) == NULL) {
    Rcpp::stop("Output format '%s' is not a raster format.", driverName);
  }
  if (poDriver->GetMetadataItem(GDAL_DCAP_CREATE) == NULL) {
    Rcpp::stop("Output format '%s' cannot write rasters directly (its GDAL driver has no Create support). "
               "Use a format such as GTiff.", driverName);
  }
  if (EQUAL(driverName.c_str(), "MEM")) {
    Rcpp::stop("Output format 'MEM' keeps rasters in memory only, so no output files would be written.");
  }

  const size_t ncols = poDataset->GetRasterXSize();
  const size_t nrows = poDataset->GetRasterYSize();
  // const int nbands = poDataset->GetRasterCount();

  OGRSpatialReference osr(poDataset->GetProjectionRef());
  bool isLatLon = osr.IsGeographic();

  double xres = 1, yres = 1, xmin = 0, ymax = 0;
  float nodataval = -9999.0f;

  double adfGeoTransform[6];
  if (poDataset->GetGeoTransform(adfGeoTransform) == CE_None)
  {
    xmin = adfGeoTransform[0];
    ymax = adfGeoTransform[3];
    xres = adfGeoTransform[1];
    yres = adfGeoTransform[5];
  }

  // Friction: map the band's own nodata (if it has one) and NaN to -9999, the value accost treats as a barrier
  GDALRasterBand* poBand;
  poBand = poDataset->GetRasterBand(1);
  int frictionHasNoData = FALSE;
  const float frictionNoData = (float)poBand->GetNoDataValue(&frictionHasNoData);

  vector<float> indata(nrows * ncols);

  std::vector<float> pafScanline(ncols);

  for (size_t i = 0; i < nrows; i++) {
    if (poBand->RasterIO(GF_Read, 0, i, ncols, 1, pafScanline.data(), ncols, 1, GDT_Float32, 0, 0) != CE_None) {
      Rcpp::stop("Reading row %d of the friction raster failed.%s", (int)i, gdalErrorDetail());
    }
    for (size_t j = 0; j < ncols; j++) {
      const float v = pafScanline[j];
      if (std::isnan(v) || (frictionHasNoData && v == frictionNoData)) {
        indata[i * ncols + j] = nodataval;
      }
      else {
        indata[i * ncols + j] = v;
      }

    }
  }

  // The targets must be on the friction's grid: a larger raster would otherwise be read as its top-left
  // corner, and a shifted one would be misaligned. (Rasterized vector targets are made on that grid.)
  if ((size_t)srcDataset->GetRasterXSize() != ncols || (size_t)srcDataset->GetRasterYSize() != nrows) {
    Rcpp::stop("The target raster has %d rows x %d columns, the friction %d x %d: they must have the same grid.",
               srcDataset->GetRasterYSize(), srcDataset->GetRasterXSize(), (int)nrows, (int)ncols);
  }
  double targetTransform[6];
  if (srcDataset->GetGeoTransform(targetTransform) == CE_None &&
      poDataset->GetGeoTransform(adfGeoTransform) == CE_None) {
    const double tol = 1e-6 * std::max(std::fabs(xres), std::fabs(yres));
    for (int k = 0; k < 6; k++) {
      if (std::fabs(targetTransform[k] - adfGeoTransform[k]) > tol) {
        Rcpp::stop("The target raster's extent or resolution differs from the friction's: they must have the same grid.");
      }
    }
  }

  // Targets: every cell that is not the target band's nodata (and not NaN) is a target.
  // The target nodata is only used here; it must not be passed to accost, which expects -9999.
  GDALRasterBand* srcBand;
  srcBand = srcDataset->GetRasterBand(1);
  int targetHasNoData = FALSE;
  const double targetNoData = srcBand->GetNoDataValue(&targetHasNoData);

  vector<Point> points;
  // Read ids as Float64: Float32 is exact only up to 2^24
  std::vector<double> pntsScanline(ncols);  // freed automatically, also when an invalid id raises an error

  size_t count = 1;
  for (size_t i = 0; i < nrows; i++) {
    if (srcBand->RasterIO(GF_Read, 0, i, ncols, 1, pntsScanline.data(), ncols, 1, GDT_Float64, 0, 0) != CE_None) {
      Rcpp::stop("Reading row %d of the target raster failed.%s", (int)i, gdalErrorDetail());
    }
    for (size_t j = 0; j < ncols; j++) {
      const double v = pntsScanline[j];
      if (!std::isnan(v) && !(targetHasNoData && v == targetNoData)) {
        const int32_t id = toTargetId(v);
        if (id == -9999) {
          Rcpp::stop("Target id -9999 cannot be used: it marks nodata in the zone output.");
        }
        points.push_back(Point(id, j, i));
        points.resize(count);
        count++;
      }
    }
  }
  // Without a nodata value every cell is a target, and all costs are 0: almost always a raster whose
  // background (often 0) was meant as nodata.
  if (!targetHasNoData && nrows * ncols > 1 && points.size() == nrows * ncols) {
    Rcpp::stop("The target raster has no nodata value, so all of its %.0f cells are targets. "
               "Set its nodata value to the background value (for example 0).", (double)(nrows * ncols));
  }

  srcDataset.reset();  // the targets are in `points` now; a rasterized vector is 8 bytes per cell

  Options options(nrows, ncols, opts.xblocksize, opts.yblocksize, opts.directions, xres, yres, xmin, ymax, nodataval, isLatLon, opts.rollX, opts.rollY);

  // Compute before creating any output, so invalid arguments fail without touching the disk
  States states = accost(ref(indata), ref(points), ref(options));
  std::vector<float>().swap(indata);   // free the friction and the targets before writing
  std::vector<Point>().swap(points);

  const string& outFilename1 = opts.filename1;
  const string& outFilename2 = opts.filename2;

  // Output datasets are closed (and flushed) when they go out of scope, also when an error is raised
  DatasetPtr dstDstDS1(poDriver->Create(outFilename1.c_str(), ncols, nrows, 1, GDT_Float32, NULL));
  if (!dstDstDS1) {
    Rcpp::stop("Cannot create output file '%s'.%s", outFilename1, gdalErrorDetail());
  }
  dstDstDS1->SetGeoTransform(adfGeoTransform);
  dstDstDS1->SetProjection(poDataset->GetProjectionRef());
  GDALRasterBand* dstBand1;
  dstBand1 = dstDstDS1->GetRasterBand(1);
  dstBand1->SetNoDataValue(-9999.0);

  DatasetPtr dstDstDS2(poDriver->Create(outFilename2.c_str(), ncols, nrows, 1, GDT_Int32, NULL));
  if (!dstDstDS2) {
    Rcpp::stop("Cannot create output file '%s'.%s", outFilename2, gdalErrorDetail());
  }
  dstDstDS2->SetGeoTransform(adfGeoTransform);
  dstDstDS2->SetProjection(poDataset->GetProjectionRef());
  GDALRasterBand* dstBand2;
  dstBand2 = dstDstDS2->GetRasterBand(1);
  dstBand2->SetNoDataValue(-9999);

  std::vector<float> rowBuff1(ncols);
  std::vector<int32_t> rowBuff2(ncols);

  for (size_t i = 0; i < nrows; i++) {
    for (size_t j = 0; j < ncols; j++) {
      size_t index = i * ncols + j;
      // Negative costs are sentinels (-1 nodata, -2 unreachable): both are written as nodata
      bool missing = states.costs[index] < 0;
      rowBuff1[j] = missing ? -9999.0f : (float)states.costs[index];
      rowBuff2[j] = missing ? -9999 : states.sources[index];
    }
    if (dstBand1->RasterIO(GF_Write, 0, i, ncols, 1, rowBuff1.data(), ncols, 1, GDT_Float32, 0, 0) != CE_None ||
        dstBand2->RasterIO(GF_Write, 0, i, ncols, 1, rowBuff2.data(), ncols, 1, GDT_Int32, 0, 0) != CE_None) {
      Rcpp::stop("Writing row %d of the output rasters failed.%s", (int)i, gdalErrorDetail());
    }
  }
}

