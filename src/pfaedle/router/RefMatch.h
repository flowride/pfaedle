// Copyright 2024, flowride
// Chair of Algorithms and Data Structures (original pfaedle)
//
// Pure matching logic for reference shapes — exact C++ port of the proven
// logic of otp-tools' gtfs-tpg-inject-shapes.js. Coordinates are
// (lat, lng) pairs. Free functions, no dependencies on pfaedle internals,
// so they can be unit-tested in isolation.

#ifndef PFAEDLE_ROUTER_REFMATCH_H_
#define PFAEDLE_ROUTER_REFMATCH_H_

#include <cmath>
#include <utility>
#include <vector>

namespace pfaedle {
namespace router {
namespace refmatch {

typedef std::pair<double, double> LatLng;

// approximate distance in meters (equirectangular, sufficient at European
// latitudes; same approximation as the JS reference)
inline double distM(const LatLng& a, const LatLng& b) {
  double dLat = (a.first - b.first) * 111320;
  double dLon = (a.second - b.second) * 111320 * 0.666;  // cos(~48 deg)
  return std::sqrt(dLat * dLat + dLon * dLon);
}

// distance point -> segment in meters
inline double pointSegDistM(const LatLng& p, const LatLng& a, const LatLng& b) {
  double ax = a.second * 111320 * 0.666, ay = a.first * 111320;
  double bx = b.second * 111320 * 0.666, by = b.first * 111320;
  double px = p.second * 111320 * 0.666, py = p.first * 111320;
  double dx = bx - ax, dy = by - ay;
  if (dx == 0 && dy == 0) return std::hypot(px - ax, py - ay);
  double t = ((px - ax) * dx + (py - ay) * dy) / (dx * dx + dy * dy);
  if (t < 0) t = 0;
  if (t > 1) t = 1;
  return std::hypot(px - ax - t * dx, py - ay - t * dy);
}

struct MatchScore {
  double dice = 0;
  size_t matched = 0;
  double avgDist = -1;
};

// Ordered matching score between two stop position sequences.
// Two-pointer with lookahead: for each stop of A, find the first stop of B
// within radius starting at the current position. Exact port of the JS
// matchScore().
inline MatchScore matchScore(const std::vector<LatLng>& a,
                             const std::vector<LatLng>& b, double radiusM,
                             size_t lookahead) {
  MatchScore ret;
  size_t i = 0, j = 0;
  double sumDist = 0;
  while (i < a.size() && j < b.size()) {
    if (distM(a[i], b[j]) <= radiusM) {
      sumDist += distM(a[i], b[j]);
      ret.matched++;
      i++;
      j++;
      continue;
    }
    long found = -1;
    size_t jMax = std::min(b.size(), j + lookahead);
    for (size_t k = j + 1; k < jMax; k++) {
      if (distM(a[i], b[k]) <= radiusM) {
        found = static_cast<long>(k);
        break;
      }
    }
    if (found >= 0)
      j = static_cast<size_t>(found);
    else
      i++;  // no match for this stop of A: move on
  }
  ret.dice = (2.0 * ret.matched) / (a.size() + b.size());
  ret.avgDist = ret.matched ? sumDist / ret.matched : -1;
  return ret;
}

// Validates that a shape actually serves the stop sequence: every stop must
// project within radiusM of the polyline and projected positions must be
// globally increasing (tolerating inversions over < 5% of stops, with the
// 0.02 position-drop tolerance of the JS reference). Exact port of the JS
// shapeCoversStops().
inline bool shapeCoversStops(const std::vector<LatLng>& stops,
                             const std::vector<LatLng>& shapePts,
                             double radiusM) {
  if (shapePts.size() < 2 || stops.empty()) return false;
  double prevPos = 0;
  size_t inversions = 0;
  size_t maxInversions = static_cast<size_t>(std::ceil(stops.size() * 0.05));
  for (const auto& p : stops) {
    double bestD = HUGE_VAL;
    double bestPos = 0;
    for (size_t i = 0; i + 1 < shapePts.size(); i++) {
      double d = pointSegDistM(p, shapePts[i], shapePts[i + 1]);
      if (d < bestD) {
        bestD = d;
        bestPos = (i + 0.5) / (shapePts.size() - 1);
      }
    }
    if (bestD > radiusM) return false;
    if (bestPos < prevPos - 0.02) {
      if (++inversions > maxInversions) return false;
    }
    prevPos = std::max(prevPos, bestPos);
  }
  return true;
}

// Projects each stop onto the shape polyline and returns arc-length
// distances in meters, clamped to be monotonically non-decreasing as
// required by the GTFS spec for shape_dist_traveled. Unlike the fractional
// position measure of shapeCoversStops, this uses true arc length so the
// result is a valid GTFS distance.
inline std::vector<float> projectStopsOntoShape(
    const std::vector<LatLng>& stops, const std::vector<LatLng>& shapePts) {
  std::vector<float> ret;
  if (shapePts.size() < 2) {
    ret.assign(stops.size(), 0);
    return ret;
  }

  // cumulative arc length at each shape vertex, meters
  std::vector<double> cum(shapePts.size(), 0);
  for (size_t i = 1; i < shapePts.size(); i++) {
    cum[i] = cum[i - 1] + distM(shapePts[i - 1], shapePts[i]);
  }

  double prevDist = 0;
  for (const auto& p : stops) {
    double bestD = HUGE_VAL;
    double bestArc = 0;
    for (size_t i = 0; i + 1 < shapePts.size(); i++) {
      // interpolate projection position along the segment
      double ax = shapePts[i].second * 111320 * 0.666;
      double ay = shapePts[i].first * 111320;
      double bx = shapePts[i + 1].second * 111320 * 0.666;
      double by = shapePts[i + 1].first * 111320;
      double px = p.second * 111320 * 0.666;
      double py = p.first * 111320;
      double dx = bx - ax, dy = by - ay;
      double lenSq = dx * dx + dy * dy;
      double t = 0;
      if (lenSq > 0) {
        t = ((px - ax) * dx + (py - ay) * dy) / lenSq;
        if (t < 0) t = 0;
        if (t > 1) t = 1;
      }
      double d = std::hypot(px - ax - t * dx, py - ay - t * dy);
      if (d < bestD) {
        bestD = d;
        bestArc = cum[i] + t * std::sqrt(lenSq);
      }
    }
    if (bestArc < prevDist) bestArc = prevDist;
    ret.push_back(static_cast<float>(bestArc));
    prevDist = bestArc;
  }
  return ret;
}

}  // namespace refmatch
}  // namespace router
}  // namespace pfaedle

#endif  // PFAEDLE_ROUTER_REFMATCH_H_
