// Copyright 2024, flowride
// Chair of Algorithms and Data Structures (original pfaedle)

#include "pfaedle/gtfs/RefShapes.h"

#include <set>

#include "ad/cppgtfs/Parser.h"
#include "ad/cppgtfs/gtfs/Feed.h"
#include "util/log/Log.h"

using util::INFO;
using util::WARN;

namespace pfaedle {
namespace gtfs {

// _____________________________________________________________________________
void RefShapes::load(const std::vector<std::string>& paths, uint8_t verbosity) {
  int sourceIndex = 0;
  for (const auto& path : paths) {
    ad::cppgtfs::gtfs::Feed feed;
    try {
      ad::cppgtfs::Parser p(path);
      p.parse(&feed);
    } catch (const ad::cppgtfs::ParserException& ex) {
      LOG(WARN) << "Could not parse reference GTFS feed " << path
                << ", skipping it. Reason was: " << ex.what();
      sourceIndex++;
      continue;
    }

    // stop positions
    std::unordered_map<std::string, std::pair<double, double>> stopPos;
    for (const auto& s : feed.getStops()) {
      stopPos[s.second->getId()] = {s.second->getLat(), s.second->getLng()};
    }

    // shape geometries, in sequence order (guaranteed sorted by cppgtfs)
    for (const auto& shpIt : feed.getShapes()) {
      const auto* shp = shpIt.second;
      std::vector<std::pair<double, double>> pts;
      pts.reserve(shp->getPoints().size());
      for (const auto& pt : shp->getPoints()) {
        pts.push_back({static_cast<double>(pt.lat), static_cast<double>(pt.lng)});
      }
      _shapeGeom[std::to_string(sourceIndex) + "\x1f" + shp->getId()] =
          std::move(pts);
    }

    // deduplicated patterns keyed by shortName|stopIds, exactly like the
    // reference JS implementation
    std::set<std::string> seen;
    size_t numPatterns = 0;
    for (const auto& tIt : feed.getTrips()) {
      const auto& t = *tIt.second;
      const auto* shpRef = t.getShape();
      if (!shpRef) continue;

      std::string stopKey;
      std::vector<std::pair<double, double>> coords;
      bool complete = true;
      for (const auto& st : t.getStopTimes()) {
        const auto it = stopPos.find(st.getStop()->getId());
        if (it == stopPos.end()) {
          complete = false;
          break;
        }
        coords.push_back(it->second);
        stopKey += st.getStop()->getId();
        stopKey += ',';
      }
      if (!complete || coords.empty()) continue;

      const std::string& shortName = t.getRoute()->getShortName();
      std::string key = shortName + "|" + stopKey;
      if (!seen.insert(key).second) continue;

      RefPattern pat;
      pat.rawShortName = shortName;
      pat.stopCoords = std::move(coords);
      pat.shapeId = shpRef->getId();
      pat.sourceIndex = sourceIndex;
      _patterns[shortName].push_back(std::move(pat));
      numPatterns++;
    }

    LOG(INFO) << "Reference shapes " << path << ": " << numPatterns
              << " unique patterns, " << feed.getShapes().size()
              << " shapes";
    sourceIndex++;
  }
}

}  // namespace gtfs
}  // namespace pfaedle
