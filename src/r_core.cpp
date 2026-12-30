#include "core.h"
#include <memory>
#include <ogrsf_frmts.h>
#include <ogr_srs_api.h>

using namespace Rcpp;
using namespace std;

// Point GDAL and PROJ at the data files bundled with the package (Windows builds copy them into
// inst/gdal and inst/proj). Otherwise the statically linked PROJ follows PROJ_LIB / PROJ_DATA, which
// QGIS, PostGIS or OSGeo4W often set to their own, different PROJ version: its proj.db is then
// rejected, EPSG codes do not resolve, and vector targets in another CRS silently burn nothing.
// An empty path leaves that setting unchanged. Called from .onLoad. Sets GDAL's own options rather
// than environment variables, so other software using GDAL_DATA / PROJ_LIB is not affected.
// [[Rcpp::export]]
void setGdalDataPaths(std::string gdalData, std::string projData) {
  if (!gdalData.empty()) {
    CPLSetConfigOption("GDAL_DATA", gdalData.c_str());
  }
  if (!projData.empty()) {
#if GDAL_VERSION_NUM >= 3000000
    const char* paths[] = { projData.c_str(), nullptr };
    OSRSetPROJSearchPaths(paths);
#else
    CPLSetConfigOption("PROJ_LIB", projData.c_str());
#endif
  }
}


// [[Rcpp::export]]
NumericMatrix doPixFromCell(unsigned ncols, NumericVector cell) {
  size_t len = cell.size();
  NumericMatrix result(len, 2);
  for (size_t i = 0; i < len; i++) {
    int c = cell[i] - 1;
    int row = floor(c / ncols);
    int col = c - row * ncols;
    result(i,0) = row;
    result(i,1) = col;
  }
  return result;
}

std::vector<Point> doGetPoints(unsigned ncols, NumericVector vals) {
  size_t len = vals.size();
  vector<Point> points;
  int count = 0;
  for (size_t i = 0; i < len; i++) {
    if(!NumericVector::is_na(vals[i])){
      size_t row = i / ncols;
      size_t col = i - row * ncols;
      points.push_back(Point(toTargetId(vals[i]), col, row));
      count++;
    }
  }
  points.resize(count);
  return points;
}


std::vector<float> replaceNA(NumericVector vals, float toVal) {
  size_t len = vals.size();
  std::vector<float> result(len);
  for (size_t i = 0; i < len; i++) {
    if(NumericVector::is_na(vals[i])){
      result[i] = toVal;
    }else{
      result[i] = vals[i];
    }
  }
  return result;
}

IntegerVector getNoDataCells(
  NumericVector vals, float nodataVal
) {
  size_t len = vals.size();
  IntegerVector result;
  for (size_t i = 0; i < len; i++) {
    if(NumericVector::is_na(vals[i])){
      result.push_back(i);
    }
  }
  return result;
}


// Returns a list of two vectors, cost (double) and target (integer), with NA where a cell is a
// barrier or cannot reach a target.
// [[Rcpp::export]]
List doAccost(
  NumericVector  x, NumericVector y, size_t nrows, size_t ncols,
  size_t nblocks, size_t directions, double xres, double yres, double xmin, double ymax, float nodataval,
  bool isLatLon, bool wrapX, bool wrapY
) {

  // accost indexes both vectors as nrows x ncols grids: a size mismatch would read past their end
  if ((double)x.size() != (double)nrows * (double)ncols) {
    Rcpp::stop("The friction has %d cells, but the grid has %d rows x %d columns.", (double)x.size(), (double)nrows, (double)ncols);
  }
  if (y.size() != x.size()) {
    Rcpp::stop("The targets have %d cells and the friction %d: they must have the same grid.", (double)y.size(), (double)x.size());
  }
  vector<Point> points = doGetPoints(ncols, y);

  std::vector<float> data =  replaceNA(x, nodataval);

  Options opts(nrows, ncols, nblocks, nblocks, directions, xres, yres, xmin, ymax, nodataval, isLatLon, wrapX, wrapY);
  const size_t size = x.size();

  States states = accost(ref(data), ref(points), ref(opts));
  // Free the inputs before allocating the results, to lower the peak memory use
  std::vector<float>().swap(data);
  std::vector<Point>().swap(points);

  NumericVector cost(size);
  IntegerVector target(size);  // ids are Int32
  for (size_t i = 0; i < size; i++) {
    if (states.costs[i] < 0) {  // -1 nodata, -2 unreachable
      cost[i] = NA_REAL;
      target[i] = NA_INTEGER;
    } else {
      cost[i] = states.costs[i];
      target[i] = states.sources[i];
    }
  }
  return List::create(Named("cost") = cost, Named("target") = target);
}

// [[Rcpp::export]]
void do_Accosts(
  std::string srcFilename, std::string sourceLayer, size_t directions, size_t nblocks,
  std::string outputpath1, std::string outputpath2, std::string field, std::string format, bool rollX, bool rollY
){

  options opts(directions, nblocks, nblocks, rollX, rollY, outputpath1, outputpath2, field, format);

  // Quiet GDAL's own messages for this call only; the previous handler is restored on every exit path
  ScopedQuietGDALErrors quietGdalErrors;
  // Idempotent. Never call GDALDestroyDriverManager(): it would tear down GDAL for every
  // other package in the R session that shares the same libgdal (sf, terra, ...).
  GDALAllRegister();

  DatasetPtr frictionDs((GDALDataset*)GDALOpen(srcFilename.c_str(), GA_ReadOnly));
  if (!frictionDs)
  {
    Rcpp::stop("Invalid format or path for the friction dataset: %s%s", srcFilename, gdalErrorDetail());
  }

  DatasetPtr layerDs((GDALDataset*)GDALOpen(sourceLayer.c_str(), GA_ReadOnly));
  if (!layerDs)
  {
    CPLErrorReset();
    layerDs.reset((GDALDataset*)GDALOpenEx(sourceLayer.c_str(), GDAL_OF_VECTOR, NULL, NULL, NULL));
    if (!layerDs)
    {
      Rcpp::stop("Invalid format or path for the target dataset: %s%s", sourceLayer, gdalErrorDetail());
    }

    // Only the first layer is rasterized. Its target ids come from `field`, which must be numeric.
    OGRLayer* layer = layerDs->GetLayer(0);
    if (layer == NULL) {
      Rcpp::stop("The target dataset has no vector layer: %s", sourceLayer);
    }
    OGRFeatureDefn* layerDefn = layer->GetLayerDefn();
    std::string numericFields;
    for (int k = 0; k < layerDefn->GetFieldCount(); k++) {
      OGRFieldType type = layerDefn->GetFieldDefn(k)->GetType();
      if (type == OFTInteger || type == OFTInteger64 || type == OFTReal) {
        numericFields += (numericFields.empty() ? "" : ", ") + std::string(layerDefn->GetFieldDefn(k)->GetNameRef());
      }
    }
    if (numericFields.empty()) numericFields = "none";
    if (field.empty()) {
      Rcpp::stop("`field` is required for vector targets: name the attribute that holds the target ids. "
                 "Numeric fields in layer '%s': %s.", layer->GetName(), numericFields);
    }
    const int fieldIndex = layerDefn->GetFieldIndex(field.c_str());
    if (fieldIndex < 0) {
      Rcpp::stop("Field '%s' not found in layer '%s'. Numeric fields: %s.", field, layer->GetName(), numericFields);
    }
    const OGRFieldType fieldType = layerDefn->GetFieldDefn(fieldIndex)->GetType();
    if (fieldType != OFTInteger && fieldType != OFTInteger64 && fieldType != OFTReal) {
      Rcpp::stop("Field '%s' must be numeric to hold target ids. Numeric fields in layer '%s': %s.",
                 field, layer->GetName(), numericFields);
    }

    GDALDriver* poDriver;
    poDriver = GetGDALDriverManager()->GetDriverByName("Mem");
    if (poDriver == NULL) {
      Rcpp::stop("GDAL in-memory driver is not available.");
    }

    DatasetPtr rasterizeDs(poDriver->Create("",
                                   frictionDs->GetRasterXSize(), frictionDs->GetRasterYSize(), 1, GDT_Float64, NULL));  // Float64 keeps ids above 2^24 exact
    if (!rasterizeDs) {
      Rcpp::stop("Cannot allocate the in-memory raster for rasterizing the targets.%s", gdalErrorDetail());
    }
    double adfGeoTransform[6];
    if (frictionDs->GetGeoTransform(adfGeoTransform) == CE_None) {
    }
    rasterizeDs->SetGeoTransform(adfGeoTransform);
    rasterizeDs->SetProjection(frictionDs->GetProjectionRef());
    rasterizeDs->GetRasterBand(1)->SetNoDataValue(-9999.0);
    rasterizeDs->GetRasterBand(1)->Fill(-9999.0);
    int bands[1] = { 1 };

    OGRLayerH pahLayers[1];
    pahLayers[0] = (OGRLayerH)layer;
    double burnValue = -9999.0;  // not used when ATTRIBUTE is set, but GDAL requires the array

    char** options = nullptr;
    options = CSLSetNameValue(options, "ATTRIBUTE",field.c_str());

    // One layer: pahLayers holds exactly one entry (passing GetLayerCount() read past its end)
    CPLErr rasterizeErr = GDALRasterizeLayers(rasterizeDs.get(), 1, bands, 1, pahLayers, NULL, NULL, &burnValue, options, NULL, NULL);
    CSLDestroy(options);
    if (rasterizeErr != CE_None) {
      Rcpp::stop("Rasterizing the target layer failed.%s", gdalErrorDetail());
    }
    layerDs.reset();  // the vector data is burned in: close it before the search
    writeRaster(frictionDs.get(), std::move(rasterizeDs), opts);
  }else{
    writeRaster(frictionDs.get(), std::move(layerDs), opts);
  }
}
