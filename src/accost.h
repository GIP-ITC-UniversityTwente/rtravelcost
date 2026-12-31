#pragma once
// The accumulated-cost algorithm, free of R and GDAL: the R entry points (r_core.cpp) and the GDAL
// file path (core.cpp) both call accost(). Errors are thrown as AccostError; Rcpp turns them into R
// errors with the same message.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

struct Move {
  int x, y;
  Move(int x, int y) : x(x), y(y) {}
  Move():x(0), y(0){}
  ~Move(){}
};

struct Point {
  int32_t id;    // target id: becomes the zone value (Int32 in the output rasters)
  uint32_t x, y; // column and row; 12 bytes in all, as large targets have millions of cells
  Point(int32_t id, size_t x, size_t y) : id(id), x((uint32_t)x), y((uint32_t)y) {}
  Point():id(0), x(0), y(0) {}
  ~Point() {}
};

struct States {
  std::vector<double> costs;  // accumulated in double; written to files as Float32
  std::vector<int32_t> sources;  // zone: id of the cheapest target (signed, may be 0 or negative)
  // One byte per cell, not std::vector<bool>: each byte is a separate memory location, so threads
  // marking cells of neighbouring tiles do not race. vector<bool> packs cells into shared bits.
  std::vector<uint8_t> visited;
  std::vector<Move> moves;
  std::vector<std::vector<double>> dist;
  States(std::vector<double> costs, std::vector<int32_t> sources,
         std::vector<uint8_t> visited, std::vector<Move> moves, std::vector<std::vector<double>> dist)
    : costs(costs), sources(sources), visited(visited), moves(moves), dist(dist) {}
  States() : costs(std::vector<double>(0)),
  sources(std::vector<int32_t>(0)), visited(std::vector<uint8_t>(0)),
  moves(std::vector<Move>(0)), dist(std::vector<std::vector<double>>(0, std::vector<double>(0))) {}
  ~States() {}
};

struct Options {
  size_t nrows, ncols;
  int xblocksize, yblocksize, directions;
  double xres, yres, xmin, ymax;  // grid geometry in double: float loses precision on large coordinates
  float nodataval;
  bool isLatLon, rollX, rollY;
  Options(size_t nrows, size_t ncols, int xblocksize, int yblocksize, int directions, double xres, double yres, double xmin, double ymax, float nodataval, bool isLatLon, bool rollX, bool rollY)
    : nrows(nrows), ncols(ncols), xblocksize(xblocksize), yblocksize(yblocksize), directions(directions), xres(xres), yres(yres), xmin(xmin), ymax(ymax), nodataval(nodataval), isLatLon(isLatLon), rollX(rollX), rollY(rollY) {}

};

// An invalid input (block count, neighbourhood, target id, no targets).
class AccostError : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

// Accumulated cost and zone of every cell. data: friction in row-major order, opts.nodataval marks
// barriers. points: target cells with their ids. Returns costs (-1 barrier, -2 unreached) and sources.
States accost(std::vector<float>& data, std::vector<Point>& points, Options& opts);

// Converts a target value to a zone id; throws AccostError unless it is a whole number in the Int32 range.
int32_t toTargetId(double value);

// Ellipsoidal (WGS84) distance in metres between two points given in degrees.
double vincenty_distance(double lon1, double lat1, double lon2, double lat2);
