// Copyright 2018, University of Freiburg,
// Chair of Algorithms and Data Structures.
// Authors: Patrick Brosi <brosi@informatik.uni-freiburg.de>

#ifndef PFAEDLE_CONFIG_PFAEDLECONFIG_H_
#define PFAEDLE_CONFIG_PFAEDLECONFIG_H_

#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "ad/cppgtfs/gtfs/Route.h"
#include "util/geo/Geo.h"

namespace pfaedle {
namespace config {

using ad::cppgtfs::gtfs::Route;

struct Config {
  Config()
      : dbgOutputPath("."),
        solveMethod("global"),
        outputPath("gtfs-out"),
        dropShapes(false),
        useHMM(false),
        writeGraph(false),
        buildTransitGraph(false),
        useCaching(false),
        writeOverpass(false),
        writeOsmfilter(false),
        inPlace(false),
        writeColors(false),
        noFastHops(false),
        noAStar(false),
        noTrie(false),
        noHopCache(false),
        writeStats(false),
        parseAdditionalGTFSFields(false),
        gridSize(2000 / util::geo::M_PER_DEG),
        boxPadding(20000),
        gaussianNoise(0),
        verbosity(0),
        simplifyTolerance(3.0),
        validateInputShapes(true),
        refVerifyRouting(true),
        refVerifyMaxExcess(100.0),
        refVerifyMaxRatio(0.30),
        osmFitMinCoverage(0.90),
        osmFitMaxGap(200.0),
        osmFitMaxDist(25.0),
        relationMinStopCoverage(0.7),
        relationValidateRadius(150.0) {}
  // paths to reference GTFS feeds (zip or directory) whose shapes are used
  // with priority if they pass stop-sequence and OSM-fit validation
  std::vector<std::string> refShapePaths;
  // explicit output path for the machine-readable stats JSON; if non-empty,
  // implies writeStats
  std::string statsJsonPath;
  // Douglas-Peucker simplification tolerance in meters applied to all
  // written shapes (0 disables simplification)
  double simplifyTolerance;
  // whether shapes already present in the input feed are validated against
  // the OSM network and dropped if they do not fit it
  bool validateInputShapes;
  // whether reference-matched trips are additionally routed through the
  // network and the reference shape is rejected when the network path is
  // significantly shorter for the same stop sequence (catches outdated
  // shapes that still geometrically fit, like removed-roundabout loops
  // whose roads still exist as channelized connectors)
  bool refVerifyRouting;
  // verification thresholds: a hop of the reference shape is excessive if
  // it is longer than the routed hop by both refVerifyMaxExcess meters and
  // refVerifyMaxRatio times the routed hop length
  double refVerifyMaxExcess;
  double refVerifyMaxRatio;
  // OSM-fit validation thresholds: minimum fraction of the shape length
  // covered by network edges, maximum continuous uncovered gap in meters,
  // maximum distance to network edges in meters
  double osmFitMinCoverage;
  double osmFitMaxGap;
  double osmFitMaxDist;
  // relation validation: minimum fraction of a GTFS line's stops projecting
  // within relationValidateRadius meters of the relation footprint; below
  // this the relation is considered outdated and its line annotations are
  // dropped from the network
  double relationMinStopCoverage;
  double relationValidateRadius;
  std::string dbgOutputPath;
  std::string solveMethod;
  std::string shapeTripId;
  std::string outputPath;
  std::string writeOsm;
  std::string osmPath;
  std::string motCfgParam;
  std::vector<std::string> feedPaths;
  std::vector<std::string> configPaths;
  std::set<Route::TYPE> mots;
  bool dropShapes;
  bool useHMM;
  bool writeGraph;
  bool buildTransitGraph;
  bool useCaching;
  bool writeOverpass;
  bool writeOsmfilter;
  bool inPlace;
  bool writeColors;
  bool noFastHops;
  bool noAStar;
  bool noTrie;
  bool noHopCache;
  bool writeStats;
  bool parseAdditionalGTFSFields;
  double gridSize;
  double boxPadding;
  double gaussianNoise;
  uint8_t verbosity;

  std::string toString() {
    std::stringstream ss;
    ss << "trip-id: " << shapeTripId << "\n"
       << "output-path: " << outputPath << "\n"
       << "write-osm-path: " << writeOsm << "\n"
       << "read-osm-path: " << osmPath << "\n"
       << "debug-output-path: " << dbgOutputPath << "\n"
       << "drop-shapes: " << dropShapes << "\n"
       << "use-hmm: " << useHMM << "\n"
       << "write-graph: " << writeGraph << "\n"
       << "grid-size: " << gridSize << "\n"
       << "box-padding: " << boxPadding << "\n"
       << "use-cache: " << useCaching << "\n"
       << "write-overpass: " << writeOverpass << "\n"
       << "write-osmfilter: " << writeOsmfilter << "\n"
       << "inplace: " << inPlace << "\n"
       << "write-colors: " << writeColors << "\n"
       << "no-fast-hops: " << noFastHops << "\n"
       << "no-a-star: " << noAStar << "\n"
       << "no-trie: " << noTrie << "\n"
       << "no-hop-cache: " << noHopCache << "\n"
       << "verbosity: " << verbosity << "\n"
       << "parse-additional-gtfs-fields: " << parseAdditionalGTFSFields << "\n"
       << "write-stats: " << writeStats << "\n"
       << "feed-paths: ";

    for (const auto& p : feedPaths) {
      ss << p << " ";
    }

    ss << "\nconfig-paths: ";

    for (const auto& p : configPaths) {
      ss << p << " ";
    }

    ss << "\nmots: ";

    for (const auto& mot : mots) {
      ss << mot << " ";
    }

    ss << "\n";

    return ss.str();
  }
};

}  // namespace config
}  // namespace pfaedle

#endif  // PFAEDLE_CONFIG_PFAEDLECONFIG_H_
