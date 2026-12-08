// Copyright 2024, flowride
// Chair of Algorithms and Data Structures (original pfaedle)
//
// OSM-fit validation of external shapes: a shape is only trusted if its
// geometry actually follows the current OSM network. If it does not, the
// shape is considered outdated and the OSM-derived geometry must win.

#ifndef PFAEDLE_ROUTER_OSMFITVALIDATOR_H_
#define PFAEDLE_ROUTER_OSMFITVALIDATOR_H_

#include <utility>
#include <vector>

#include "pfaedle/trgraph/Graph.h"
#include "util/geo/Geo.h"

namespace pfaedle {
namespace router {

// Validates how well a polyline (given as lat/lng pairs) is covered by the
// edges of a transit network graph. Coverage is measured by sampling the
// polyline at regular arc-length intervals; a sample is covered if it lies
// within maxDistMeters of any network edge. Both continuous gaps and the
// total coverage fraction are reported.
class OsmFitValidator {
 public:
  struct Result {
    Result() : passed(false), coverage(0), maxGapMeters(0) {}
    bool passed;
    double coverage;
    double maxGapMeters;
  };

  // Builds a geometric coverage index over ALL edges of the graph,
  // regardless of one-way restrictions or road level: coverage is a purely
  // geometric question (a bus legitimately travels along one-way streets).
  OsmFitValidator(const trgraph::Graph* g, double gridSize,
                  const util::geo::DBox& box)
      : _grid(gridSize, gridSize, box, false) {
    for (auto* n : g->getNds()) {
      for (auto* e : n->getAdjListOut()) {
        const LINE* geom = e->pl().getGeom();
        if (geom && geom->size() > 1) {
          _grid.add(*geom, e);
        } else {
          // edges without geometry are represented by their endpoints
          LINE l{*e->getFrom()->pl().getGeom(), *e->getTo()->pl().getGeom()};
          _grid.add(l, e);
        }
      }
    }
  }

  // Checks coverage of the shape (lat/lng pairs) against the network.
  // Passes if coverage >= minCoverage and the longest continuous uncovered
  // run is <= maxGapMeters. Segments are sampled at ~10 m intervals.
  Result validate(const std::vector<std::pair<double, double>>& shapeLatLng,
                  double maxDistMeters, double minCoverage,
                  double maxGapMeters) const {
    Result res;
    if (shapeLatLng.size() < 2) return res;

    const double STEP = 10.0;
    double coveredLen = 0;
    double totalLen = 0;
    double curGap = 0;

    for (size_t i = 0; i + 1 < shapeLatLng.size(); i++) {
      double aLat = shapeLatLng[i].first, aLng = shapeLatLng[i].second;
      double bLat = shapeLatLng[i + 1].first, bLng = shapeLatLng[i + 1].second;
      double segLen = util::geo::haversine(aLat, aLng, bLat, bLng);
      if (segLen == 0) continue;

      size_t steps = std::max<size_t>(1, static_cast<size_t>(segLen / STEP));
      double stepLen = segLen / steps;

      for (size_t s = 0; s < steps; s++) {
        double t = (s + 0.5) / steps;
        double lat = aLat + t * (bLat - aLat);
        double lng = aLng + t * (bLng - aLng);

        totalLen += stepLen;
        if (isCovered(lat, lng, maxDistMeters)) {
          coveredLen += stepLen;
          if (curGap > res.maxGapMeters) res.maxGapMeters = curGap;
          curGap = 0;
        } else {
          curGap += stepLen;
        }
      }
    }

    if (curGap > res.maxGapMeters) res.maxGapMeters = curGap;
    if (totalLen == 0) return res;

    res.coverage = coveredLen / totalLen;
    res.passed =
        res.coverage >= minCoverage && res.maxGapMeters <= maxGapMeters;
    return res;
  }

 private:
  bool isCovered(double lat, double lng, double maxDistMeters) const {
    POINT pos(lng, lat);
    double distor = util::geo::latLngDistFactor(pos);

    std::set<trgraph::Edge*> cand;
    _grid.get(util::geo::pad(util::geo::getBoundingBox(pos),
                             (maxDistMeters / util::geo::M_PER_DEG) / distor),
              &cand);

    for (auto* e : cand) {
      const LINE* geom = e->pl().getGeom();
      double d;
      if (geom && geom->size() > 1) {
        d = util::geo::dist(pos, *geom) * distor * util::geo::M_PER_DEG;
      } else {
        LINE l{*e->getFrom()->pl().getGeom(), *e->getTo()->pl().getGeom()};
        d = util::geo::dist(pos, l) * distor * util::geo::M_PER_DEG;
      }
      if (d <= maxDistMeters) return true;
    }
    return false;
  }

  trgraph::EdgeGrid _grid;
};

}  // namespace router
}  // namespace pfaedle

#endif  // PFAEDLE_ROUTER_OSMFITVALIDATOR_H_
