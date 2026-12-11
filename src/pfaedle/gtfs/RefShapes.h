// Copyright 2024, flowride
// Chair of Algorithms and Data Structures (original pfaedle)
//
// Reference shapes: shapes from external GTFS feeds (e.g. native operator
// exports) which are used with priority if they (a) match a trip's stop
// sequence and (b) fit the current OSM network. This is a C++ port of the
// proven matching logic of otp-tools' gtfs-tpg-inject-shapes.js.

#ifndef PFAEDLE_GTFS_REFSHAPES_H_
#define PFAEDLE_GTFS_REFSHAPES_H_

#include <stdint.h>

#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pfaedle {
namespace gtfs {

// A deduplicated reference pattern: an ordered sequence of stop positions
// (lat/lng) served by one shape of a reference feed, keyed by the raw
// route short name of that feed.
struct RefPattern {
  std::string rawShortName;
  std::vector<std::pair<double, double>> stopCoords;  // lat, lng
  std::string shapeId;
  int sourceIndex = 0;
};

class RefShapes {
 public:
  // Loads all reference feeds (zip or directory GTFS). The index of a feed
  // in the paths vector defines its priority: lower index wins when
  // several sources cover the same line.
  void load(const std::vector<std::string>& paths, uint8_t verbosity);

  bool empty() const { return _patterns.empty(); }

  // patterns indexed by raw route short name
  const std::unordered_map<std::string, std::vector<RefPattern>>&
  patternsByName() const {
    return _patterns;
  }

  // shape geometry (lat/lng in sequence order), keyed by
  // sourceIndex + "\x1f" + shapeId
  const std::vector<std::pair<double, double>>* shapePoints(
      int sourceIndex, const std::string& shapeId) const {
    auto it = _shapeGeom.find(std::to_string(sourceIndex) + "\x1f" + shapeId);
    if (it == _shapeGeom.end()) return nullptr;
    return &it->second;
  }

  // matching tuning constants, ported from gtfs-tpg-inject-shapes.js
  static constexpr double STOP_MATCH_RADIUS_M = 150;
  static constexpr double SHAPE_VALIDATE_RADIUS_M = 150;
  static constexpr size_t LOOKAHEAD_STOPS = 10;
  static constexpr double MIN_DICE = 0.6;
  static constexpr size_t MIN_MATCHED_STOPS = 3;
  static constexpr size_t MAX_CANDIDATES_TO_VALIDATE = 5;
  static constexpr double PREFILTER_FIRST_STOP_M = 500;

 private:
  std::unordered_map<std::string, std::vector<RefPattern>> _patterns;
  std::unordered_map<std::string, std::vector<std::pair<double, double>>>
      _shapeGeom;
};

}  // namespace gtfs
}  // namespace pfaedle

#endif  // PFAEDLE_GTFS_REFSHAPES_H_
