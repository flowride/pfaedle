// Copyright 2024, flowride
// Chair of Algorithms and Data Structures (original pfaedle)
//
// Reads shape geometry from a feed's shapes.txt for a selected set of
// shape ids. Implemented in its own translation unit because cppgtfs'
// Parser.h leaks global-scope using declarations which collide with
// pfaedle's own gtfs class names in other translation units.

#ifndef PFAEDLE_GTFS_INPUTSHAPEGEOMS_H_
#define PFAEDLE_GTFS_INPUTSHAPEGEOMS_H_

#include <stdint.h>

#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pfaedle {
namespace gtfs {

// returns shape id -> sequence-ordered (seq, (lat, lng)) points for the
// requested ids present in the feed's shapes.txt
std::unordered_map<std::string,
                   std::vector<std::pair<uint32_t, std::pair<double, double>>>>
readInputShapeGeoms(const std::string& feedPath,
                    const std::set<std::string>& ids);

}  // namespace gtfs
}  // namespace pfaedle

#endif  // PFAEDLE_GTFS_INPUTSHAPEGEOMS_H_
