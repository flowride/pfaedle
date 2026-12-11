// Copyright 2024, flowride
// Chair of Algorithms and Data Structures (original pfaedle)

#include "pfaedle/gtfs/InputShapeGeoms.h"

#include "ad/cppgtfs/Parser.h"
#include "ad/cppgtfs/gtfs/flat/Shape.h"

namespace pfaedle {
namespace gtfs {

// _____________________________________________________________________________
std::unordered_map<std::string,
                   std::vector<std::pair<uint32_t, std::pair<double, double>>>>
readInputShapeGeoms(const std::string& feedPath,
                    const std::set<std::string>& ids) {
  std::unordered_map<
      std::string, std::vector<std::pair<uint32_t, std::pair<double, double>>>>
      ret;

  ad::cppgtfs::Parser p(feedPath);
  auto csvp = p.getCsvParser("shapes.txt");
  if (!csvp->isGood()) return ret;

  auto flds = ad::cppgtfs::Parser::getShapeFlds(csvp.get());
  ad::cppgtfs::gtfs::flat::ShapePoint sp;
  while (p.nextShapePoint(csvp.get(), &sp, flds)) {
    if (!ids.count(sp.id)) continue;
    ret[sp.id].push_back({sp.seq, {sp.lat, sp.lng}});
  }

  return ret;
}

}  // namespace gtfs
}  // namespace pfaedle
