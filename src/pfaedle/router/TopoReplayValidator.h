// Copyright 2024, flowride
//
// Topological replay validation of external shapes: a shape is only trusted
// if it can be replayed as a continuous legal path through the DIRECTED
// network graph. Geometric proximity alone cannot detect outdated shapes in
// dense channelized junctions (e.g. a removed roundabout whose connectors
// still exist): every point fits some edge, but the circulation requires
// transitions that are illegal or far longer on the network than along the
// shape. Replay measures exactly that.

#ifndef PFAEDLE_ROUTER_TOPOREPLAYVALIDATOR_H_
#define PFAEDLE_ROUTER_TOPOREPLAYVALIDATOR_H_

#include <cmath>
#include <set>
#include <utility>
#include <vector>

#include "pfaedle/trgraph/Graph.h"
#include "util/geo/Geo.h"

namespace pfaedle {
namespace router {

class TopoReplayValidator {
 public:
  struct Result {
    Result() : passed(false), coverage(0), maxGapMeters(0), noGrid(0),
               distRej(0), bearingRej(0), candOk(0) {}
    bool passed;
    double coverage;
    double maxGapMeters;
    mutable size_t noGrid, distRej, bearingRej, candOk;
  };

  TopoReplayValidator(const trgraph::Graph* g, double gridSize,
                      const util::geo::DBox& box)
      : _grid(gridSize, gridSize, box, false) {
    for (auto* n : g->getNds()) {
      for (auto* e : n->getAdjListOut()) {
        const LINE* geom = e->pl().getGeom();
        if (geom && geom->size() > 1) {
          _grid.add(*geom, e);
        } else {
          LINE l{*e->getFrom()->pl().getGeom(), *e->getTo()->pl().getGeom()};
          _grid.add(l, e);
        }
      }
    }
  }

  // bearing of a lat/lng segment, degrees clockwise from north
  static double bearing(double latA, double lngA, double latB, double lngB) {
    double mlat = (latA + latB) / 2 * M_PI / 180.0;
    double dx = (lngB - lngA) * cos(mlat);
    double dy = latB - latA;
    double brng = atan2(dx, dy) * 180.0 / M_PI;
    if (brng < 0) brng += 360.0;
    return brng;
  }

  static double angDiff(double a, double b) {
    double d = fabs(a - b);
    while (d >= 360.0) d -= 360.0;
    return d > 180.0 ? 360.0 - d : d;
  }

  // depth-limited forward search: is target edge reachable from the end of
  // startEdge within the network-distance budget, following directed
  // connectivity? position positions along edges are ignored — urban edges
  // are short and the budget carries slack.
  bool reachable(trgraph::Edge* startEdge, double startFrac,
                 trgraph::Edge* targetEdge, double budget) const {
    if (startEdge == targetEdge) return true;
    // depth-first forward search with budget; the cost to exit the start
    // edge is only its REMAINING length after the current position
    std::vector<std::pair<trgraph::Node*, double>> stack;
    std::set<trgraph::Node*> seen;
    double exitCost = (1.0 - startFrac) * startEdge->pl().getLength();
    if (exitCost > budget) return false;
    seen.insert(startEdge->getTo());
    stack.push_back(std::make_pair(startEdge->getTo(), exitCost));
    while (!stack.empty()) {
      auto cur = stack.back();
      stack.pop_back();
      trgraph::Node* n = cur.first;
      double cost = cur.second;
      for (auto* e : n->getAdjListOut()) {
        if (e == targetEdge) return true;
        double nc = cost + e->pl().getLength();
        if (nc > budget) continue;
        trgraph::Node* to = e->getTo();
        if (seen.count(to)) continue;
        seen.insert(to);
        stack.push_back(std::make_pair(to, nc));
      }
    }
    return false;
  }

  // fractional position (0..1) of a point projected on an edge geometry
  static double fracOnGeom(POINT pos, const LINE& g) {
    double bestD = 1e18;
    double bestFrac = 0;
    double total = 0;
    double acc = 0;
    std::vector<double> seglens(g.size() > 0 ? g.size() - 1 : 0);
    for (size_t i = 0; i + 1 < g.size(); i++) {
      seglens[i] = util::geo::dist(g[i], g[i + 1]);
      total += seglens[i];
    }
    if (total <= 0) return 0;
    for (size_t i = 0; i + 1 < g.size(); i++) {
      LINE seg{g[i], g[i + 1]};
      double sd = util::geo::dist(pos, seg);
      if (sd < bestD) {
        bestD = sd;
        bestFrac = (acc + seglens[i] * 0.5) / total;
      }
      acc += seglens[i];
    }
    return bestFrac;
  }

  // best edge candidate for a shape point traveling with bearing brng:
  // within maxDist meters and bearing aligned within maxAng degrees
  trgraph::Edge* cand(double lat, double lng, double brng, double maxDist,
                      double maxAng, double* outFrac, Result* diag = 0) const {
    POINT pos(lng, lat);
    double distor = util::geo::latLngDistFactor(pos);

    std::set<trgraph::Edge*> cands;
    _grid.get(util::geo::pad(util::geo::getBoundingBox(pos),
                             (maxDist / util::geo::M_PER_DEG) / distor),
              &cands);

    double bestScore = 1e18;
    trgraph::Edge* best = 0;
    for (auto* e : cands) {
      const LINE* geom = e->pl().getGeom();
      if (!geom || geom->size() < 2) {
        continue;
      }
      double d = util::geo::dist(pos, *geom) * distor * util::geo::M_PER_DEG;
      if (d > maxDist) {
        if (diag) diag->distRej++;
        continue;
      }
      const auto& g = *geom;
      // bearing of the geometry segment nearest to the sample — endpoint
      // bearings of long curving edges are meaningless locally
      double eb = 0;
      double bestSegD = 1e18;
      for (size_t gi = 0; gi + 1 < g.size(); gi++) {
        LINE seg{g[gi], g[gi + 1]};
        double sd = util::geo::dist(pos, seg);
        if (sd < bestSegD) {
          bestSegD = sd;
          eb = bearing(g[gi].getY(), g[gi].getX(),
                       g[gi + 1].getY(), g[gi + 1].getX());
        }
      }
      // reverse-twin edges carry the payload geometry in the forward
      // digitization direction, opposite to their travel direction
      if (e->pl().isRev()) eb = fmod(eb + 180.0, 360.0);
      double dd = angDiff(brng, eb);
      if (dd > maxAng) {
        if (diag) diag->bearingRej++;
        continue;
      }
      double score = d + dd * 0.3;
      if (score < bestScore) {
        bestScore = score;
        best = e;
        if (outFrac) {
          *outFrac = fracOnGeom(pos, g);
          if (e->pl().isRev()) *outFrac = 1.0 - *outFrac;
        }
      }
    }
    return best;
  }

  // replays the shape on the directed graph. Samples every ~15 m; each
  // consecutive pair of tracked samples must be connectable forward within
  // budget = shapeAdvance * factor + flat meters.
  Result validate(const std::vector<std::pair<double, double>>& shape,
                  double maxDist, double maxAng, double minCoverage,
                  double maxGapMeters) const {
    Result res;
    if (shape.size() < 2) return res;

    const double STEP = 15.0;
    const double BUDGET_FACT = 2.5;
    const double BUDGET_FLAT = 60.0;

    // resample
    std::vector<std::pair<std::pair<double, double>, double>> samples;
    double acc = 0;
    for (size_t i = 0; i + 1 < shape.size(); i++) {
      double aLat = shape[i].first, aLng = shape[i].second;
      double bLat = shape[i + 1].first, bLng = shape[i + 1].second;
      double segLen = util::geo::haversine(aLat, aLng, bLat, bLng);
      if (segLen < 0.5) continue;
      double brng = bearing(aLat, aLng, bLat, bLng);
      size_t steps = std::max<size_t>(1, static_cast<size_t>(segLen / STEP));
      double stepLen = segLen / steps;
      for (size_t s = 0; s < steps; s++) {
        double t = (s + 0.5) / steps;
        double lat = aLat + t * (bLat - aLat);
        double lng = aLng + t * (bLng - aLng);
        acc += stepLen;
        samples.push_back(std::make_pair(std::make_pair(lat, lng), brng));
      }
    }
    if (samples.empty()) return res;

    // walk samples, tracking legal continuity
    double totalLen = 0;
    double trackedLen = 0;
    double curGap = 0;
    trgraph::Edge* curEdge = 0;
    double curFrac = 0;
    double gapLen = 0;
    const double SAMPLE_LEN =
        util::geo::haversine(shape.front().first, shape.front().second,
                             shape.back().first, shape.back().second) > 0
            ? (acc / samples.size())
            : STEP;

    for (size_t i = 0; i < samples.size(); i++) {
      double lat = samples[i].first.first;
      double lng = samples[i].first.second;
      double brng = samples[i].second;
      totalLen += SAMPLE_LEN;

      double frac = 0;
      trgraph::Edge* e = cand(lat, lng, brng, maxDist, maxAng, &frac, &res);
      bool ok = false;
      if (e) res.candOk++;
      if (e) {
        if (!curEdge) {
          ok = true;  // (re)initialize tracking here
        } else if (e == curEdge) {
          // same edge: forward progress or small positional noise only;
          // significant backward movement means the shape doubles back
          // against the edge direction
          ok = frac >= curFrac - 0.05;
        } else {
          double remaining = (1.0 - curFrac) * curEdge->pl().getLength();
          double budget = (SAMPLE_LEN + gapLen) * BUDGET_FACT + BUDGET_FLAT +
                          remaining;
          ok = reachable(curEdge, curFrac, e, budget);
        }
      }

      if (ok) {
        trackedLen += SAMPLE_LEN;
        curEdge = e;
        curFrac = frac;
        if (curGap > res.maxGapMeters) res.maxGapMeters = curGap;
        curGap = 0;
        gapLen = 0;
      } else {
        // tracking broken but NOT reset: reconnection is only possible
        // when the shape rejoins a legally reachable position. The budget
        // scales with the accumulated gap — rejoining after a long illegal
        // section legitimately costs more network distance.
        curGap += SAMPLE_LEN;
        gapLen += SAMPLE_LEN;
      }
    }
    if (curGap > res.maxGapMeters) res.maxGapMeters = curGap;
    res.coverage = totalLen > 0 ? trackedLen / totalLen : 0;
    res.passed = res.coverage >= minCoverage && res.maxGapMeters <= maxGapMeters;
    return res;
  }

 private:
  trgraph::EdgeGrid _grid;
};

}  // namespace router
}  // namespace pfaedle

#endif  // PFAEDLE_ROUTER_TOPOREPLAYVALIDATOR_H_
