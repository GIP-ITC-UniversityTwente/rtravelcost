#include <Rcpp.h>
using namespace Rcpp;
using namespace std;
#include "core.h"
#include <tuple>
#include <queue>
#include<map>
#include <thread>
#include<functional>
#include <string>
#include <sstream>
#include <algorithm>
#include <iterator>
#include <limits>


// Define the radius of the semi-major and semi minor axes
#define semi_major 6378137
#define semi_minor 6356752.314245

// Calculate the flattening f
#define f (semi_major - semi_minor)/semi_major

// Constant for converting degree to radian
#define P M_PI / 180.0

struct Cell {
  size_t x, y;
  size_t index;
  float cost;
  Cell() : x(0), y(0), index(0), cost(-1) {}
  Cell(size_t x, size_t y, size_t index, float cost)
    : x(x), y(y), index(index), cost(cost) {}
  ~Cell() {}
};

using Heap = priority_queue<Cell>;


inline bool operator<(const Cell& lhs, const Cell& rhs)
{
  return lhs.cost > rhs.cost;
}

/**
 * Calculating the great circle distance using the Vincenty algorithm
 **/
float vincenty_distance(float lon1, float lat1, float lon2, float lat2)
{    // tan U1
  lat1 = lat1 * P;
  lon1 = lon1 * P;
  lat2 = lat2 * P;
  lon2 = lon2 * P;

  const float tan_U1 = (1 - f) * std::tan(lat1);
  const float tan_U2 = (1 - f) * std::tan(lat2);

  // Longitudinal Distance
  const float cos_U1 = 1 / std::sqrt(1 + tan_U1 * tan_U1);
  const float cos_U2 = 1 / std::sqrt(1 + tan_U2 * tan_U2);
  const float sin_U1 = tan_U1 * cos_U1;
  const float sin_U2 = tan_U2 * cos_U2;

  // Iterate until complete
  const float L = lon2 - lon1;
  float lambda = L;
  float diff, sigma;
  float cos_alpha_sq, cos_2sigma_m;
  float cos_sigma, sin_sigma;

  float f16 = f / 16.0;
  while (true) {
    float sin_lambda = sin(lambda);
    float cos_lambda = cos(lambda);

    float c1 = (cos_U2 * sin_lambda) * (cos_U2 * sin_lambda);
    float c2 = (cos_U1 * sin_U2);
    float c3 = (sin_U1 * cos_U2 * cos_lambda);


    sin_sigma = sqrt(c1 + (c2 - c3) * (c2 - c3));
    cos_sigma = sin_U1 * sin_U2 + cos_U1 * cos_U2 * cos_lambda;
    sigma = atan2(sin_sigma, cos_sigma);

    float sin_alpha = (cos_U1 * cos_U2 * sin_lambda) / (sin_sigma);
    cos_alpha_sq = 1 - (sin_alpha * sin_alpha);

    cos_2sigma_m = 0;
    if (cos_alpha_sq != 0) {
      cos_2sigma_m = cos_sigma - (2 * sin_U1 * sin_U2) / (cos_alpha_sq);
    }

    float C = f16 * cos_alpha_sq * (4 + f * (4 - 3 * cos_alpha_sq));

    diff = lambda;
    lambda = L + (1 - C) * f * sin_alpha * (sigma + C * sin_sigma * (cos_2sigma_m + C * cos_sigma * (-1 + 2 * cos_2sigma_m * cos_2sigma_m)));
    diff = lambda - diff;
    if (std::fabs(diff) < 0.00001) { break; }
  }

  // U2
  float semi_minor_squared = pow(semi_minor, 2);
  float u_sq = cos_alpha_sq * (pow(semi_major, 2) - semi_minor_squared) / semi_minor_squared;

  // Compute A, B
  float a = 1 + (u_sq / 16384) * (4096 + u_sq * (-768 + u_sq * (320 - 175 * u_sq)));
  float b = u_sq / 1024 * (256 + u_sq * (-128 + u_sq * (74 - 47 * u_sq)));
  float cos_2sigma_m_squared = cos_2sigma_m * cos_2sigma_m;
  float delta_sigma = b * sin_sigma * (cos_2sigma_m + b / 4 * (cos_sigma * (-1 + 2 * cos_2sigma_m_squared) - b / 6 * cos_2sigma_m * (-3 + 4 * sin_sigma * sin_sigma) * (-3 + 4 * cos_2sigma_m_squared)));
  float s = semi_minor * a * (sigma-delta_sigma);
  return s;
}

int32_t toTargetId(double value)
{
  if (value != std::floor(value)) {
    Rcpp::stop("Target ids must be whole numbers (got %g).", value);
  }
  if (value < std::numeric_limits<int32_t>::min() || value > std::numeric_limits<int32_t>::max()) {
    Rcpp::stop("Target id %.0f is outside the Int32 range of the zone output.", value);
  }
  return (int32_t)value;
}

void calcCost(size_t xoff, size_t yoff, size_t width, size_t height, std::vector<float>& data, States& states, Heap& heap, Options& opts)
{
  size_t xm = xoff + width; //xm
  size_t ym = yoff + height; // ym

  while (!heap.empty()) {
    Cell cell = heap.top();
    heap.pop();
    if (states.visited[cell.index]) continue;
    states.visited[cell.index] = true;

    float val = data[cell.index];
    int32_t source = states.sources[cell.index];

    for (int i = 0; i < opts.directions; i++) {
      Move& m = states.moves[i];
      // Neighbour coordinates can be negative before wrapping: use a signed type.
      const long long ncols = (long long)opts.ncols, nrows = (long long)opts.nrows;
      long long nx = (long long)cell.x + m.x, ny = (long long)cell.y + m.y;

      if (opts.rollY && (ny < 0 || ny >= nrows)) {
        // Cross the pole: reflect the row and shift half way around the globe.
        ny = ny < 0 ? -ny - 1 : 2 * nrows - ny - 1;
        nx = ((nx + ncols / 2) % ncols + ncols) % ncols;
      }
      if (opts.rollX && (nx < 0 || nx >= ncols)) {
        nx = (nx % ncols + ncols) % ncols;
      }

      if (nx < (long long)xoff || nx >= (long long)xm || ny < (long long)yoff || ny >= (long long)ym) {
        continue;
      }
      size_t x = (size_t)nx, y = (size_t)ny;
      size_t index = y * opts.ncols + x;

      float neighborcost = states.costs[index];

      if (neighborcost == 0 || neighborcost == -1) {
        continue;
      }

      if (states.visited[index]) continue;

      float sum = (data[index] + val) * states.dist[y][i] * 0.5 + cell.cost;

      if (neighborcost < -1 || sum < neighborcost) {
        states.costs[index] = sum;
        states.sources[index] = source;
        heap.emplace(Cell{ x, y, index, sum });
      }
    }
  }
}

States accost(std::vector<float>& data, vector<Point>& points, Options& opts) {
  // Validate block counts: raise an R error, never terminate the R session
  if (opts.xblocksize < 1 || opts.yblocksize < 1) {
    Rcpp::stop("nblocks must be at least 1 (got %d).", opts.xblocksize);
  }
  if (opts.ncols % opts.xblocksize) {
    Rcpp::stop("nblocks (%d) must divide the number of columns (%d).", opts.xblocksize, (int)opts.ncols);
  }
  if (opts.nrows % opts.yblocksize) {
    Rcpp::stop("nblocks (%d) must divide the number of rows (%d).", opts.yblocksize, (int)opts.nrows);
  }
  if (points.empty()) {
    Rcpp::stop("No targets: the targets contain no target cell inside the friction grid.");
  }
  size_t size = opts.nrows * opts.ncols;

  States states;
  states.costs.resize(size);
  states.sources.resize(size);
  states.visited.resize(size, false);

  // Calculate block sizes
  size_t row_size = opts.nrows / opts.yblocksize;
  size_t col_size = opts.ncols / opts.xblocksize;
  size_t nblocks = opts.xblocksize * opts.yblocksize;

  for (size_t i = 0; i < size; i++) {
    if (data[i] == opts.nodataval) {
      states.visited[i] = true;
      states.costs[i] = -1;
    }
    else {
      states.costs[i] = -2;
    }
  }
  // Create heaps
  std::vector<Heap> heaps(nblocks);

  for (size_t i = 0; i < points.size(); i++) {
    size_t row = points[i].y, col = points[i].x;
    size_t index = row * opts.ncols + col;
    states.costs[index] = 0;
    states.sources[index] = points[i].id;
    states.visited[index] = false;
    if (nblocks == 1) {
      heaps[0].emplace(Cell{ points[i].x, points[i].y, index, 0 });
    }
    else {
      size_t h = points[i].y / row_size * opts.xblocksize + points[i].x / col_size;
      heaps[h].emplace(Cell{ points[i].x, points[i].y, index, 0 });
    }
  }

  states.moves.resize(opts.directions);
  switch (opts.directions) {
  case 4:
    states.moves = { {0, -1}, {-1, 0}, {1, 0}, {0, 1} };
    break;
  case 8:
    states.moves = { {-1, -1}, {0, -1}, {1, -1}, {-1, 0}, {1, 0}, {-1, 1}, {0, 1}, {1, 1} };
    break;
  case 16:
    states.moves = { {-1, -1}, {0, -1}, {1, -1}, {-1, 0}, {1, 0}, {-1, 1}, {0, 1}, {1, 1},
                     {-1, -2}, {-2, -1}, {-2, 1}, {-1, 2}, {1, 2}, {2, 1}, {2, -1}, {1, -2} };
    break;
  case 20:
    states.moves = { {-1, -1}, {0, -1}, {1, -1}, {-1, 0}, {1, 0}, {-1, 1}, {0, 1}, {1, 1},
                     {-1, -2}, {-2, -1}, {-2, 1}, {-1, 2}, {1, 2}, {2, 1}, {2, -1}, {1, -2},
                     {0, -2}, {-2, 0}, {2, 0}, {0, 2} };
    break;
  case 24:
    states.moves = { {-1, -1}, {0, -1}, {1, -1}, {-1, 0}, {1, 0}, {-1, 1}, {0, 1}, {1, 1},
                     {-1, -2}, {-2, -1}, {-2, 1}, {-1, 2}, {1, 2}, {2, 1}, {2, -1}, {1, -2},
                     {0, -2}, {-2, 0}, {2, 0}, {0, 2}, {-2, -2}, {-2, 2}, {2, 2}, {2, -2} };
    break;
  case 32:
    states.moves = { {-1, -1}, {0, -1}, {1, -1}, {-1, 0}, {1, 0}, {-1, 1}, {0, 1}, {1, 1},
                     {-1, -2}, {-2, -1}, {-2, 1}, {-1, 2}, {1, 2}, {2, 1}, {2, -1}, {1, -2},
                     {-3, -2}, {-3, -1}, {-3, 1}, {-3, 2}, {-2, 3}, {-1, 3}, {1, 3}, {2, 3},
                     {3, 2}, {3, 1}, {3, -1}, {3, -2}, {2, -3}, {1, -3}, {-1, -3}, {-2, -3}};
    break;
  default:
    Rcpp::stop("directions must be one of 4, 8, 16, 20, 24, 32 (got %d).", opts.directions);
  }

  states.dist.resize(opts.nrows, std::vector<float>(opts.directions));

  if (opts.isLatLon) {
    // double rdx = opts.xres * M_PI / 360;
    // double rdy = opts.yres * M_PI / 360;
    float y = opts.ymax + opts.yres / 2;
    float lon1 = 0.5 * opts.xres + opts.xmin;
    for (size_t i = 0; i < opts.nrows; i++) {
      for (int j = 0; j < opts.directions; j++) {
        Move& m = states.moves[j];
        float drx = m.x * opts.xres;
        // float dry = m.y * opts.yres
        float lon2 = lon1 + drx;
        states.dist[i][j] = vincenty_distance(lon1, y, lon2, y + double(m.y) * opts.yres);
      }
      y += opts.yres;
    }
  }
  else {
    for (size_t i = 0; i < opts.nrows; i++) {
      for (int j = 0; j < opts.directions; j++) {
        Move& m = states.moves[j];
        states.dist[i][j] = (sqrt(pow((m.x) * opts.xres, 2) + pow((m.y) * opts.yres, 2)));
      }
    }
  }

  std::vector<thread> threads(nblocks);

  int t = 0;
  for (int i = 0; i < opts.xblocksize; i++) {
    int row = i * row_size;
    for (int j = 0; j < opts.yblocksize; j++) {
      threads[t] = thread(calcCost, j * col_size, row, col_size, row_size, ref(data), ref(states), ref(heaps[i * opts.xblocksize + j]), ref(opts));
      t++;
    }
  }
  for_each(threads.begin(), threads.end(), [](thread& x) {x.join(); });

  if (nblocks > 1) {
    // Merge phase. In the parallel phase every move that leaves its tile (or wraps around the grid)
    // was skipped. Such a move starts at most `reach` cells from a tile seam or a wrapped edge, so
    // seeding every reached cell in those bands relaxes all skipped moves. Cells whose cost then
    // improves are pushed again, so the corrections spread as far as they need to.
    long long reach = 0;
    for (const Move& m : states.moves) {
      reach = std::max(reach, (long long)std::max(std::abs(m.x), std::abs(m.y)));
    }
    const long long nrows = (long long)opts.nrows, ncols = (long long)opts.ncols;
    std::vector<uint8_t> seedRow(opts.nrows, 0), seedCol(opts.ncols, 0);
    auto markBand = [](std::vector<uint8_t>& band, long long from, long long to) {
      for (long long k = std::max(0LL, from); k < std::min((long long)band.size(), to); k++) band[k] = 1;
    };
    for (long long seam = (long long)row_size; seam < nrows; seam += row_size) markBand(seedRow, seam - reach, seam + reach);
    for (long long seam = (long long)col_size; seam < ncols; seam += col_size) markBand(seedCol, seam - reach, seam + reach);
    if (opts.rollY) { markBand(seedRow, 0, reach); markBand(seedRow, nrows - reach, nrows); }
    if (opts.rollX) { markBand(seedCol, 0, reach); markBand(seedCol, ncols - reach, ncols); }

    Heap heap;
    for (size_t row = 0; row < opts.nrows; row++) {
      for (size_t col = 0; col < opts.ncols; col++) {
        if (!seedRow[row] && !seedCol[col]) continue;
        size_t index = row * opts.ncols + col;
        // Seed every reached cell, including targets whatever their id (0 and negative ids too)
        if (states.costs[index] >= 0) heap.emplace(Cell{ col, row, index, states.costs[index] });
      }
    }
    states.visited.clear();
    states.visited.resize(size, false);
    calcCost(0, 0, opts.ncols, opts.nrows, ref(data), ref(states), heap, opts);
  }
  //states.costs.clear();
  //states.sources.clear();
  states.visited.clear();
  states.dist.clear();
  states.moves.clear();
  return states;
}

void writeRaster(GDALDataset* poDataset, GDALDataset* srcDataset, options opts)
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

  float xres = 1, yres = 1, xmin = 0, ymax = 0, nodataval = -9999.0;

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

  Options options(nrows, ncols, opts.xblocksize, opts.yblocksize, opts.directions, xres, yres, xmin, ymax, nodataval, isLatLon, opts.rollX, opts.rollY);

  // Compute before creating any output, so invalid arguments fail without touching the disk
  States states = accost(ref(indata), ref(points), ref(options));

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
      rowBuff1[j] = missing ? -9999.0 : states.costs[index];
      rowBuff2[j] = missing ? -9999 : states.sources[index];
    }
    if (dstBand1->RasterIO(GF_Write, 0, i, ncols, 1, rowBuff1.data(), ncols, 1, GDT_Float32, 0, 0) != CE_None ||
        dstBand2->RasterIO(GF_Write, 0, i, ncols, 1, rowBuff2.data(), ncols, 1, GDT_Int32, 0, 0) != CE_None) {
      Rcpp::stop("Writing row %d of the output rasters failed.%s", (int)i, gdalErrorDetail());
    }
  }
}

