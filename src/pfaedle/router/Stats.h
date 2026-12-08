// Copyright 2018, University of Freiburg,
// Chair of Algorithms and Data Structures.
// Authors: Patrick Brosi <brosi@informatik.uni-freiburg.de>

#ifndef PFAEDLE_ROUTER_STATS_H_
#define PFAEDLE_ROUTER_STATS_H_

#include <algorithm>
#include <iostream>
#include <string>
#include "util/String.h"

namespace pfaedle {
namespace router {

struct Stats {
  Stats()
      : totNumTrips(0),
        numTries(0),
        numTrieLeafs(0),
        solveTime(0),
        dijkstraIters(0),
        totalHops(0),
        straightLineHops(0),
        refMatchedTrips(0),
        refRejectedGeom(0),
        refRejectedOsmfit(0),
        inputShapesDropped(0),
        relationsRejected(0) {}
  size_t totNumTrips;
  size_t numTries;
  size_t numTrieLeafs;
  double solveTime;
  size_t dijkstraIters;
  // total number of inter-stop hops processed and number of hops for which
  // no network path was found (straight-line fallback); a high ratio
  // indicates matching quality problems
  size_t totalHops;
  size_t straightLineHops;
  // reference-shape matching statistics
  size_t refMatchedTrips;
  size_t refRejectedGeom;
  size_t refRejectedOsmfit;
  size_t inputShapesDropped;
  // number of OSM relation line annotations dropped by validation
  size_t relationsRejected;
};

inline Stats operator+ (const Stats& c1, const Stats& c2) {
  Stats ret = c1;
  ret.totNumTrips += c2.totNumTrips;
  ret.numTries += c2.numTries;
  ret.numTrieLeafs += c2.numTrieLeafs;
  ret.solveTime += c2.solveTime;
  ret.dijkstraIters += c2.dijkstraIters;
  ret.totalHops += c2.totalHops;
  ret.straightLineHops += c2.straightLineHops;
  ret.refMatchedTrips += c2.refMatchedTrips;
  ret.refRejectedGeom += c2.refRejectedGeom;
  ret.refRejectedOsmfit += c2.refRejectedOsmfit;
  ret.inputShapesDropped += c2.inputShapesDropped;
  ret.relationsRejected += c2.relationsRejected;
  return ret;
}

inline Stats& operator+= (Stats& c1, const Stats& c2) {
  c1 = c1 + c2;
  return c1;
}

}  // namespace router
}  // namespace pfaedle

#endif  // PFAEDLE_ROUTER_STATS_H_
