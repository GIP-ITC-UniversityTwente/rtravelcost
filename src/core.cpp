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
#include <atomic>
#include <iterator>
#include <limits>


// WGS84 ellipsoid
constexpr double WGS84_A = 6378137.0;                   // semi-major axis (m)
constexpr double WGS84_F = 1.0 / 298.257223563;         // flattening
constexpr double WGS84_B = WGS84_A * (1.0 - WGS84_F);   // semi-minor axis (m)
constexpr double DEG_TO_RAD = M_PI / 180.0;

struct Cell {
  // 16 bytes: the heap can hold millions of cells (every target cell is seeded). GDAL raster sizes
  // are int, so 32-bit coordinates suffice; the cell index is y * ncols + x.
  uint32_t x, y;
  double cost;
  Cell() : x(0), y(0), cost(-1) {}
  Cell(size_t x, size_t y, double cost) : x((uint32_t)x), y((uint32_t)y), cost(cost) {}
};

using Heap = priority_queue<Cell>;


inline bool operator<(const Cell& lhs, const Cell& rhs)
{
  return lhs.cost > rhs.cost;
}

/**
 * Ellipsoidal (WGS84) distance in metres between two points given in degrees, using Vincenty's
 * inverse formula in double precision. Grid steps are short, so the formula always converges;
 * the iteration count is capped anyway.
 **/
double vincenty_distance(double lon1, double lat1, double lon2, double lat2)
{
  const double L = std::remainder((lon2 - lon1) * DEG_TO_RAD, 2.0 * M_PI);
  const double U1 = std::atan((1.0 - WGS84_F) * std::tan(lat1 * DEG_TO_RAD));
  const double U2 = std::atan((1.0 - WGS84_F) * std::tan(lat2 * DEG_TO_RAD));
  const double sinU1 = std::sin(U1), cosU1 = std::cos(U1);
  const double sinU2 = std::sin(U2), cosU2 = std::cos(U2);

  double lambda = L, sinSigma = 0, cosSigma = 0, sigma = 0, cosSqAlpha = 0, cos2SigmaM = 0;
  for (int iteration = 0; iteration < 200; iteration++) {
    const double sinLambda = std::sin(lambda), cosLambda = std::cos(lambda);
    const double t1 = cosU2 * sinLambda;
    const double t2 = cosU1 * sinU2 - sinU1 * cosU2 * cosLambda;
    sinSigma = std::sqrt(t1 * t1 + t2 * t2);
    if (sinSigma == 0) return 0.0;  // coincident points
    cosSigma = sinU1 * sinU2 + cosU1 * cosU2 * cosLambda;
    sigma = std::atan2(sinSigma, cosSigma);
    const double sinAlpha = cosU1 * cosU2 * sinLambda / sinSigma;
    cosSqAlpha = 1.0 - sinAlpha * sinAlpha;
    cos2SigmaM = (cosSqAlpha != 0) ? cosSigma - 2.0 * sinU1 * sinU2 / cosSqAlpha : 0.0;  // 0 on the equator
    const double C = WGS84_F / 16.0 * cosSqAlpha * (4.0 + WGS84_F * (4.0 - 3.0 * cosSqAlpha));
    const double lambdaPrev = lambda;
    lambda = L + (1.0 - C) * WGS84_F * sinAlpha *
      (sigma + C * sinSigma * (cos2SigmaM + C * cosSigma * (-1.0 + 2.0 * cos2SigmaM * cos2SigmaM)));
    if (std::fabs(lambda - lambdaPrev) < 1e-12) break;
  }

  const double uSq = cosSqAlpha * (WGS84_A * WGS84_A - WGS84_B * WGS84_B) / (WGS84_B * WGS84_B);
  const double A = 1.0 + uSq / 16384.0 * (4096.0 + uSq * (-768.0 + uSq * (320.0 - 175.0 * uSq)));
  const double B = uSq / 1024.0 * (256.0 + uSq * (-128.0 + uSq * (74.0 - 47.0 * uSq)));
  const double c2 = cos2SigmaM * cos2SigmaM;
  const double deltaSigma = B * sinSigma * (cos2SigmaM + B / 4.0 * (cosSigma * (-1.0 + 2.0 * c2) -
    B / 6.0 * cos2SigmaM * (-3.0 + 4.0 * sinSigma * sinSigma) * (-3.0 + 4.0 * c2)));
  return WGS84_B * A * (sigma - deltaSigma);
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
    const size_t cellIndex = (size_t)cell.y * opts.ncols + cell.x;
    if (states.visited[cellIndex]) continue;
    states.visited[cellIndex] = true;

    const double val = data[cellIndex];
    int32_t source = states.sources[cellIndex];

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

      const double neighborcost = states.costs[index];

      if (neighborcost == 0 || neighborcost == -1) {
        continue;
      }

      if (states.visited[index]) continue;

      // The step length belongs to the row the move starts from, so A->B and B->A cost the same
      const double sum = (data[index] + val) * 0.5 * states.dist[cell.y][i] + cell.cost;

      if (neighborcost < -1 || sum < neighborcost) {
        states.costs[index] = sum;
        states.sources[index] = source;
        heap.emplace(Cell{ x, y, sum });
      }
    }
  }
}

States accost(std::vector<float>& data, vector<Point>& points, Options& opts) {
  // Validate block counts: raise an R error, never terminate the R session
  if (opts.xblocksize < 1 || opts.yblocksize < 1) {
    Rcpp::stop("nblocks must be at least 1 (got %d).", opts.xblocksize);
  }
  if ((size_t)opts.xblocksize > opts.ncols || (size_t)opts.yblocksize > opts.nrows) {
    Rcpp::stop("nblocks (%d) cannot exceed the number of rows (%d) or of columns (%d).",
               std::max(opts.xblocksize, opts.yblocksize), (int)opts.nrows, (int)opts.ncols);
  }
  if (points.empty()) {
    Rcpp::stop("No targets: the targets contain no target cell inside the friction grid.");
  }
  size_t size = opts.nrows * opts.ncols;

  States states;
  states.costs.resize(size);
  states.sources.resize(size);
  states.visited.resize(size, false);

  // Tiles: nx x ny of them. Tile k spans columns colStart[k] to colStart[k + 1] - 1 (rows likewise);
  // sizes differ by at most one cell, so nblocks need not divide the grid.
  const size_t nx = (size_t)opts.xblocksize, ny = (size_t)opts.yblocksize;
  const size_t nblocks = nx * ny;
  std::vector<size_t> colStart(nx + 1), rowStart(ny + 1);
  for (size_t k = 0; k <= nx; k++) colStart[k] = k * opts.ncols / nx;
  for (size_t k = 0; k <= ny; k++) rowStart[k] = k * opts.nrows / ny;
  auto tileOf = [&](size_t col, size_t row) {
    const size_t tx = std::upper_bound(colStart.begin(), colStart.end(), col) - colStart.begin() - 1;
    const size_t ty = std::upper_bound(rowStart.begin(), rowStart.end(), row) - rowStart.begin() - 1;
    return ty * nx + tx;
  };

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
    heaps[tileOf(col, row)].emplace(Cell{ col, row, 0 });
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

  // Step length per row and move: dist[row][move] is the length of `move` starting from `row`.
  states.dist.resize(opts.nrows, std::vector<double>(opts.directions));

  if (opts.isLatLon) {
    const double lon1 = opts.xmin + 0.5 * opts.xres;
    for (size_t i = 0; i < opts.nrows; i++) {
      const double lat1 = opts.ymax + (i + 0.5) * opts.yres;  // centre of row i (yres < 0)
      for (int j = 0; j < opts.directions; j++) {
        const Move& m = states.moves[j];
        double lon2 = lon1 + m.x * opts.xres;
        double lat2 = lat1 + m.y * opts.yres;
        // A move past a pole (only taken with rollY) arrives on the opposite meridian
        if (lat2 > 90.0)  { lat2 = 180.0 - lat2;  lon2 += 180.0; }
        if (lat2 < -90.0) { lat2 = -180.0 - lat2; lon2 += 180.0; }
        states.dist[i][j] = vincenty_distance(lon1, lat1, lon2, lat2);
      }
    }
  }
  else {
    for (size_t i = 0; i < opts.nrows; i++) {
      for (int j = 0; j < opts.directions; j++) {
        const Move& m = states.moves[j];
        states.dist[i][j] = std::sqrt(std::pow(m.x * opts.xres, 2) + std::pow(m.y * opts.yres, 2));
      }
    }
  }

  // Parallel phase: tiles are independent (moves that leave a tile are left to the merge phase), so
  // any number of threads can take them in any order. Use no more threads than the hardware runs.
  // calcCost makes no R calls, which must not happen off the main thread.
  std::atomic<size_t> nextTile(0);
  auto worker = [&]() {
    for (size_t t = nextTile++; t < nblocks; t = nextTile++) {
      const size_t tx = t % nx, ty = t / nx;
      calcCost(colStart[tx], rowStart[ty], colStart[tx + 1] - colStart[tx], rowStart[ty + 1] - rowStart[ty],
               data, states, heaps[t], opts);
    }
  };
  const size_t nthreads = std::min(nblocks, (size_t)std::max(1u, std::thread::hardware_concurrency()));
  if (nthreads == 1) {
    worker();
  } else {
    std::vector<thread> threads;
    for (size_t k = 0; k < nthreads; k++) threads.emplace_back(worker);
    for (thread& th : threads) th.join();
  }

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
    for (size_t k = 1; k < ny; k++) markBand(seedRow, (long long)rowStart[k] - reach, (long long)rowStart[k] + reach);
    for (size_t k = 1; k < nx; k++) markBand(seedCol, (long long)colStart[k] - reach, (long long)colStart[k] + reach);
    if (opts.rollY) { markBand(seedRow, 0, reach); markBand(seedRow, nrows - reach, nrows); }
    if (opts.rollX) { markBand(seedCol, 0, reach); markBand(seedCol, ncols - reach, ncols); }

    Heap heap;
    for (size_t row = 0; row < opts.nrows; row++) {
      for (size_t col = 0; col < opts.ncols; col++) {
        if (!seedRow[row] && !seedCol[col]) continue;
        size_t index = row * opts.ncols + col;
        // Seed every reached cell, including targets whatever their id (0 and negative ids too)
        if (states.costs[index] >= 0) heap.emplace(Cell{ col, row, states.costs[index] });
      }
    }
    states.visited.clear();
    states.visited.resize(size, false);
    calcCost(0, 0, opts.ncols, opts.nrows, ref(data), ref(states), heap, opts);
  }
  // Only costs and sources are returned: free the rest now (clear() would keep the memory)
  std::vector<uint8_t>().swap(states.visited);
  std::vector<std::vector<double>>().swap(states.dist);
  std::vector<Move>().swap(states.moves);
  return states;
}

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

