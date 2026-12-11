// Copyright 2024, flowride
// Chair of Algorithms and Data Structures (original pfaedle)
//
// Douglas-Peucker simplification for GTFS shape point sequences.
// Points are projected to Web Mercator (meters) so that the tolerance
// is a true metric distance, independent of latitude distortion.

#ifndef PFAEDLE_GTFS_SHAPESIMPLIFY_H_
#define PFAEDLE_GTFS_SHAPESIMPLIFY_H_

#include <cmath>
#include <vector>

#include "ad/cppgtfs/gtfs/flat/Shape.h"

namespace pfaedle {
namespace gtfs {

// Douglas-Peucker simplification of a single shape's point sequence.
// Points must be in sequence order. The travelDist attribute of surviving
// points is preserved unchanged; shape_pt_sequence values are renumbered
// contiguously from 1 over the survivors (like the legacy JS sidecar did),
// so written shapes always carry dense 1-based sequences regardless of how
// many points were dropped. First and last points are always kept.
// A tolerance <= 0 leaves the sequence untouched.
inline void simplifyShapePoints(
    std::vector<ad::cppgtfs::gtfs::flat::ShapePoint>* pts,
    double toleranceMeters) {
  if (toleranceMeters <= 0 || pts->size() < 3) return;

  const size_t n = pts->size();

  // project to pseudo-Web-Mercator meters; cheap spherical variant is
  // sufficient at the metric tolerances we work with
  std::vector<double> xs(n), ys(n);
  for (size_t i = 0; i < n; i++) {
    xs[i] = (*pts)[i].lng * 111319.49079327358;  // R * pi/180 in meters
    double latRad = (*pts)[i].lat * M_PI / 180.0;
    if (latRad > 1.4844) latRad = 1.4844;    // clamp near poles (85 deg)
    if (latRad < -1.4844) latRad = -1.4844;
    ys[i] = 6378137.0 * std::log(std::tan(M_PI / 4.0 + latRad / 2.0));
  }

  // iterative Douglas-Peucker with explicit stack to avoid recursion depth
  // issues on very long shapes
  std::vector<bool> keep(n, false);
  keep[0] = true;
  keep[n - 1] = true;

  std::vector<std::pair<size_t, size_t>> stack;
  stack.push_back({0, n - 1});

  const double tolSq = toleranceMeters * toleranceMeters;

  while (!stack.empty()) {
    auto range = stack.back();
    stack.pop_back();

    const size_t iA = range.first;
    const size_t iB = range.second;
    if (iB <= iA + 1) continue;

    const double ax = xs[iA], ay = ys[iA];
    const double bx = xs[iB], by = ys[iB];
    const double dx = bx - ax, dy = by - ay;
    const double lenSq = dx * dx + dy * dy;

    double maxDistSq = -1;
    size_t maxIdx = iA;

    for (size_t i = iA + 1; i < iB; i++) {
      double distSq;
      if (lenSq == 0) {
        const double ex = xs[i] - ax, ey = ys[i] - ay;
        distSq = ex * ex + ey * ey;
      } else {
        double t = ((xs[i] - ax) * dx + (ys[i] - ay) * dy) / lenSq;
        if (t < 0) t = 0;
        if (t > 1) t = 1;
        const double px = ax + t * dx - xs[i];
        const double py = ay + t * dy - ys[i];
        distSq = px * px + py * py;
      }
      if (distSq > maxDistSq) {
        maxDistSq = distSq;
        maxIdx = i;
      }
    }

    if (maxDistSq > tolSq) {
      keep[maxIdx] = true;
      stack.push_back({iA, maxIdx});
      stack.push_back({maxIdx, iB});
    }
  }

  std::vector<ad::cppgtfs::gtfs::flat::ShapePoint> out;
  out.reserve(n);
  for (size_t i = 0; i < n; i++) {
    if (!keep[i]) continue;
    ad::cppgtfs::gtfs::flat::ShapePoint pt = (*pts)[i];
    pt.seq = static_cast<uint32_t>(out.size()) + 1;
    out.push_back(pt);
  }
  pts->swap(out);
}

}  // namespace gtfs
}  // namespace pfaedle

#endif  // PFAEDLE_GTFS_SHAPESIMPLIFY_H_
