// Tests of the algorithm in src/accost.cpp on its own, without R or GDAL. Build and run with:
//
//   g++ -std=c++17 -O2 -pthread -Wall -Isrc tests/cpp/test_accost.cpp src/accost.cpp -o test_accost
//   ./test_accost
//
// The R tests (tests/testthat) cover the package as a whole; these show that the core builds and
// works as plain C++.
#include "accost.h"
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

static int failures = 0, checks = 0;

#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
  std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); } } while (0)
#define CHECK_NEAR(a, b, tol) do { checks++; double a_ = (a), b_ = (b); \
  if (!(std::fabs(a_ - b_) <= (tol))) { failures++; \
  std::printf("FAIL %s:%d: %s = %.10g, expected %.10g\n", __FILE__, __LINE__, #a, a_, b_); } } while (0)

static const float NODATA = -9999.0f;

static Options grid_options(size_t nrows, size_t ncols, int directions, int nblocks = 1) {
  return Options(nrows, ncols, nblocks, nblocks, directions, 1.0, -1.0, 0.0, (double)nrows, NODATA,
                 false, false, false);
}

template <class F>
static std::string error_of(F f) {
  try { f(); } catch (const AccostError& e) { return e.what(); }
  return "";
}

static void test_uniform_grid() {
  std::vector<float> data(5 * 6, 1.0f);
  std::vector<Point> pts = { Point(7, 0, 0) };
  Options o4 = grid_options(5, 6, 4);
  States s4 = accost(data, pts, o4);
  CHECK_NEAR(s4.costs[4 * 6 + 5], 9.0, 1e-12);  // Manhattan distance to the opposite corner
  CHECK(s4.sources[4 * 6 + 5] == 7);
  Options o8 = grid_options(5, 6, 8);
  States s8 = accost(data, pts, o8);
  CHECK_NEAR(s8.costs[4 * 6 + 5], 4 * std::sqrt(2.0) + 1, 1e-12);
}

static void test_toy_example() {
  // The 6 x 7 example of the README, one target (id 10) at row 5, column 6 (1-based)
  const float f[] = { 2, 2, 1, 1, 5, 5, 5,
                      2, 2, 8, 8, 5, 2, 1,
                      7, 1, 1, 8, 2, 2, 2,
                      8, 7, 8, 8, 8, 8, 5,
                      8, 8, 1, 1, 5, 3, 9,
                      8, 1, 1, 2, 5, 3, 9 };
  std::vector<float> data(f, f + 42);
  std::vector<Point> pts = { Point(10, 5, 4) };
  auto at = [](const States& s, int row, int col) { return s.costs[(row - 1) * 7 + (col - 1)]; };
  Options o4 = grid_options(6, 7, 4);
  States s = accost(data, pts, o4);
  CHECK_NEAR(at(s, 5, 6), 0.0, 0);
  CHECK_NEAR(at(s, 5, 5), 4.0, 1e-12);
  CHECK_NEAR(at(s, 6, 5), 7.0, 1e-12);
  CHECK_NEAR(at(s, 5, 4), 7.0, 1e-12);
  CHECK_NEAR(at(s, 6, 4), 8.5, 1e-12);
  Options o8 = grid_options(6, 7, 8);
  s = accost(data, pts, o8);
  CHECK_NEAR(at(s, 4, 5), 5.5 * std::sqrt(2.0), 1e-12);
  CHECK_NEAR(at(s, 6, 5), 4.0 * std::sqrt(2.0), 1e-12);
}

static void test_barrier() {
  std::vector<float> data(3 * 3, 1.0f);
  for (int r = 0; r < 3; r++) data[r * 3 + 1] = NODATA;  // a wall down the middle column
  std::vector<Point> pts = { Point(1, 0, 0) };
  Options o = grid_options(3, 3, 8);
  States s = accost(data, pts, o);
  CHECK(s.costs[1] == -1);  // barrier
  CHECK(s.costs[2] == -2);  // unreachable
}

static void test_tiling_matches_single_tile() {
  const size_t nr = 47, nc = 53;
  std::mt19937 rng(3);
  std::uniform_real_distribution<float> friction(1.0f, 10.0f);
  std::vector<float> data(nr * nc);
  for (auto& v : data) v = friction(rng);
  for (size_t i = 0; i < data.size(); i += 13) data[i] = NODATA;
  std::vector<Point> pts = { Point(1, 3, 4), Point(2, 50, 10), Point(3, 20, 40), Point(0, 30, 25) };
  for (int dirs : { 8, 32 }) {
    std::vector<float> d1 = data, dk = data;
    std::vector<Point> p1 = pts, pk = pts;
    Options o1 = grid_options(nr, nc, dirs, 1), ok = grid_options(nr, nc, dirs, 7);
    States s1 = accost(d1, p1, o1), sk = accost(dk, pk, ok);
    bool same = true;
    for (size_t i = 0; i < nr * nc; i++) {
      if (std::fabs(s1.costs[i] - sk.costs[i]) > 1e-9 || s1.sources[i] != sk.sources[i]) same = false;
    }
    CHECK(same);
  }
}

static void test_errors() {
  std::vector<float> data(4 * 4, 1.0f);
  std::vector<Point> pts = { Point(1, 0, 0) }, none;
  Options bad_dirs = grid_options(4, 4, 5), bad_blocks = grid_options(4, 4, 8, 0),
          too_many = grid_options(4, 4, 8, 5), ok = grid_options(4, 4, 8);
  CHECK(error_of([&] { accost(data, pts, bad_dirs); }).find("directions must be one of") == 0);
  CHECK(error_of([&] { accost(data, pts, bad_blocks); }).find("nblocks must be at least 1") == 0);
  CHECK(error_of([&] { accost(data, pts, too_many); }).find("cannot exceed") != std::string::npos);
  CHECK(error_of([&] { accost(data, none, ok); }).find("No targets") == 0);
  CHECK(error_of([] { toTargetId(1.5); }).find("whole numbers") != std::string::npos);
  CHECK(error_of([] { toTargetId(3e9); }).find("Int32 range") != std::string::npos);
  CHECK(toTargetId(-4) == -4);
}

static void test_vincenty() {
  CHECK_NEAR(vincenty_distance(0, 0, 1, 0), 111319.49079327357, 1e-6);  // 1 degree on the equator
  CHECK_NEAR(vincenty_distance(10, 20, 10, 20), 0.0, 0);
}

int main() {
  test_uniform_grid();
  test_toy_example();
  test_barrier();
  test_tiling_matches_single_tile();
  test_errors();
  test_vincenty();
  std::printf("%d checks, %d failures\n", checks, failures);
  return failures == 0 ? 0 : 1;
}
