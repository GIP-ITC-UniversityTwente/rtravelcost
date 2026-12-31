#pragma once
// Options of the GDAL file path (do_Accosts, writeRaster). The algorithm's own structs (Options,
// States, Point, Move) are in accost.h.
#include "accost.h"
#include <string>

struct options {
  int directions, xblocksize, yblocksize;
  bool rollX, rollY;
  std::string filename1, filename2, field, format;
  options(int directions, int xblocksize, int yblocksize, bool rollX, bool rollY, std::string filename1,
          std::string filename2, std::string field, std::string format):
    directions(directions), xblocksize(xblocksize), yblocksize(yblocksize), rollX(rollX), rollY(rollY), filename1(filename1),
    filename2(filename2), field(field), format(format){}
};
