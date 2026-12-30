#include "core.h"
#include <memory>

using namespace Rcpp;
using namespace std;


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


// [[Rcpp::export]]
NumericMatrix doAccost(
  NumericVector  x, NumericVector y, size_t nrows, size_t ncols,
  size_t nblocks, size_t directions, float xres, float yres, float xmin, float ymax, float nodataval,
  bool isLatLon, bool wrapX, bool wrapY
) {
  /*int nr = y.nrow();
  vector<Point> points(nr);
  for( size_t i=0; i<nr; i++) {
    points[i] = Point(int(y(i, 0)), int(y(i, 1)), int(y(i, 2)));
  }*/

  vector<Point> points = doGetPoints(ncols, y);

  std::vector<float> data =  replaceNA(x, nodataval);

  Options opts(nrows, ncols, nblocks, nblocks, directions, xres, yres, xmin, ymax, nodataval, isLatLon, wrapX, wrapY);
  size_t size = x.size();
  NumericMatrix res(2, size);

  States states = accost(ref(data), ref(points), ref(opts));

  for (size_t i = 0; i < size; i++) {
    float cost = states.costs[i];
    if (cost < 0) {  // -1 nodata, -2 unreachable
      res(0, i) = NA_REAL;
      res(1, i) = NA_REAL;
    }else{
      res(0, i) = cost;
      res(1, i) = states.sources[i];
    }
  }
  return res;
}

// Closes a GDAL dataset when it goes out of scope, including when Rcpp::stop unwinds the stack.
struct GDALDatasetCloser {
  void operator()(GDALDataset* ds) const { if (ds != NULL) GDALClose((GDALDatasetH)ds); }
};
typedef std::unique_ptr<GDALDataset, GDALDatasetCloser> DatasetPtr;

// [[Rcpp::export]]
void do_Accosts(
  std::string srcFilename, std::string sourceLayer, size_t directions, size_t nblocks,
  std::string outputpath1, std::string outputpath2, std::string field, std::string format, bool rollX, bool rollY
){

  options opts(directions, nblocks, nblocks, rollX, rollY, outputpath1, outputpath2, field, format);

  CPLPushErrorHandler(CPLQuietErrorHandler);
  // Idempotent. Never call GDALDestroyDriverManager(): it would tear down GDAL for every
  // other package in the R session that shares the same libgdal (sf, terra, ...).
  GDALAllRegister();

  DatasetPtr frictionDs((GDALDataset*)GDALOpen(srcFilename.c_str(), GA_ReadOnly));
  if (!frictionDs)
  {
    Rcpp::stop("Invalid format or path for the friction dataset: %s", srcFilename);
  }

  DatasetPtr layerDs((GDALDataset*)GDALOpen(sourceLayer.c_str(), GA_ReadOnly));
  if (!layerDs)
  {
    layerDs.reset((GDALDataset*)GDALOpenEx(sourceLayer.c_str(), GDAL_OF_VECTOR, NULL, NULL, NULL));
    if (!layerDs)
    {
      Rcpp::stop("Invalid format or path for the target dataset: %s", sourceLayer);
    }

    GDALDriver* poDriver;
    poDriver = GetGDALDriverManager()->GetDriverByName("Mem");
    if (poDriver == NULL) {
      Rcpp::stop("GDAL in-memory driver is not available.");
    }

    DatasetPtr rasterizeDs(poDriver->Create("",
                                   frictionDs->GetRasterXSize(), frictionDs->GetRasterYSize(), 1, GDT_Float64, NULL));  // Float64 keeps ids above 2^24 exact
    if (!rasterizeDs) {
      Rcpp::stop("Cannot allocate the in-memory raster for rasterizing the targets.");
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
    pahLayers[0] = (OGRLayerH*)layerDs->GetLayer(0);
    double* burn_values_list = (double*)CPLMalloc(sizeof(double) * 1);
    for (int i = 0; i < 1; i++)
      burn_values_list[i] = -9999.0;

    char** options = nullptr;
    options = CSLSetNameValue(options, "ATTRIBUTE",field.c_str());

    GDALRasterizeLayers(rasterizeDs.get(), 1, bands, layerDs->GetLayerCount(), pahLayers, NULL, NULL, burn_values_list, options, NULL, NULL);
    CPLFree(burn_values_list);
    writeRaster(frictionDs.get(), rasterizeDs.get(), opts);
  }else{
    writeRaster(frictionDs.get(), layerDs.get(), opts);
  }
}
