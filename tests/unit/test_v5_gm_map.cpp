// Map triangulation of the layered generator (STX-TN-19 section 5.2, step 1).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>

#include "../stx_test.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/triangulate.hpp"

using namespace stratonix;
using P2 = std::array<double, 2>;

namespace {
double angle(const P2& a, const P2& b, const P2& c) {  // at a
  const double u = b[0] - a[0], v = b[1] - a[1], w = c[0] - a[0], z = c[1] - a[1];
  return std::atan2(std::fabs(u * z - v * w), u * w + v * z) * 180 / 3.14159265358979323846;
}
struct Seen { double area = 0, angle = 180, angle_free = 180; bool valid = true; };
/// Every edge has two triangles or lies on the outside; no point lies inside the circle of a neighbour is not asked for
/// (smoothing moves points). angle_free leaves out corners between two pieces of the lines.
Seen look(const Triangulation& t, const TriangulationInput& in) {
  Seen r;
  std::map<std::pair<int, int>, int> edges;
  std::set<std::pair<int, int>> line;
  for (auto& p : t.pieces) line.insert(std::minmax(p.a, p.b));
  auto P = [&](int i) { return t.points[static_cast<std::size_t>(i)]; };
  for (auto& T : t.triangles) {
    if (orientation(P(T[0]), P(T[1]), P(T[2])) <= 0) r.valid = false;
    r.area += 0.5 * ((P(T[1])[0] - P(T[0])[0]) * (P(T[2])[1] - P(T[0])[1]) - (P(T[1])[1] - P(T[0])[1]) * (P(T[2])[0] - P(T[0])[0]));
    for (int k = 0; k < 3; ++k) {
      const int a = T[static_cast<std::size_t>(k)], b = T[static_cast<std::size_t>((k + 1) % 3)], c = T[static_cast<std::size_t>((k + 2) % 3)];
      ++edges[std::minmax(a, b)];
      const double w = angle(P(a), P(b), P(c));
      r.angle = std::min(r.angle, w);
      if (!line.count(std::minmax(a, b)) || !line.count(std::minmax(a, c))) r.angle_free = std::min(r.angle_free, w);
    }
  }
  for (auto& [e, n] : edges) {
    const P2 a = P(e.first), b = P(e.second);
    const bool out = (a[0] == b[0] && (a[0] == in.lo[0] || a[0] == in.hi[0])) || (a[1] == b[1] && (a[1] == in.lo[1] || a[1] == in.hi[1]));
    if (n != (out ? 1 : 2)) r.valid = false;
  }
  for (auto& p : line)
    if (!edges.count(p)) r.valid = false;
  return r;
}
void check(const char* name, const TriangulationInput& in, double lowest) {
  const auto t = triangulate(in);
  const auto s = look(t, in);
  std::printf("  %s: %zu points, %zu triangles, %zu pieces, smallest angle %.3g deg (%.3g with the corners between lines)\n", name, t.points.size(), t.triangles.size(), t.pieces.size(), s.angle_free, s.angle);
  CHECK(s.valid);
  CHECK(std::fabs(s.area / ((in.hi[0] - in.lo[0]) * (in.hi[1] - in.lo[1])) - 1) <= 1e-12);
  CHECK(s.angle_free >= lowest);
  for (std::size_t k = 0; k < in.points.size(); ++k) CHECK(t.points[k] == in.points[k]);
  const auto u = triangulate(in);
  CHECK(u.points == t.points);
  CHECK(u.triangles == t.triangles);
}
}  // namespace

TEST_CASE("Mp1 exact tests of position") {
  // points on one line whose coordinates are rounded: the sign follows from the stored numbers
  const P2 a{0.5, 0.5}, b{12, 12}, c{24, 24};
  CHECK(orientation(a, b, c) == 0);
  const double e = std::ldexp(1.0, -52);
  CHECK(orientation({0.5 + e, 0.5}, b, c) == -orientation({0.5, 0.5 + e}, b, c));
  CHECK(orientation({0.5 + e, 0.5}, b, c) != 0);
  CHECK(orientation({0, 0}, {1, 0}, {0, 1}) == 1);
  CHECK(in_circle({0, 0}, {1, 0}, {1, 1}, {0, 1}) == 0);
  CHECK(in_circle({0, 0}, {1, 0}, {1, 1}, {0, 1 - e}) == 1);
  CHECK(in_circle({0, 0}, {1, 0}, {1, 1}, {0, 1 + 2 * e}) == -1);
}
TEST_CASE("Mp2 lines stay edges and no corner is thin") {
  TriangulationInput in;
  in.lo = {0, 0};
  in.hi = {10000, 6000};
  in.size = [](const P2&) { return 700.0; };
  check("no lines", in, 20);
  // one line across the map, and one that ends inside
  in.points = {{4000, 0}, {5200, 6000}, {7000, 1000}, {8200, 4100}};
  in.lines = {{0, 1, 0}, {2, 3, 1}};
  auto far = [](const P2& p, const P2& a, const P2& b) {
    const double ux = b[0] - a[0], uy = b[1] - a[1], s = std::clamp(((p[0] - a[0]) * ux + (p[1] - a[1]) * uy) / (ux * ux + uy * uy), 0.0, 1.0);
    return std::hypot(p[0] - a[0] - s * ux, p[1] - a[1] - s * uy);
  };
  in.size = [&](const P2& p) { return std::min(1000.0, 150 + 0.25 * std::min(far(p, in.points[0], in.points[1]), far(p, in.points[2], in.points[3]))); };
  check("two lines", in, 20);
}
TEST_CASE("Mp3 lines that cross are refused") {
  TriangulationInput in;
  in.lo = {0, 0};
  in.hi = {1000, 1000};
  in.size = [](const P2&) { return 100.0; };
  in.points = {{100, 100}, {900, 900}, {100, 870}, {930, 100}};
  in.lines = {{0, 1, 0}, {2, 3, 1}};
  bool refused = false;
  try { triangulate(in); } catch (const Error& e) { refused = e.code() == ErrorCode::Build; }
  CHECK(refused);
}

STX_TEST_MAIN()
