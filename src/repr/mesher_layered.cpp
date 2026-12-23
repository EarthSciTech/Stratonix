// Generator A: layered prisms with clean faults (STX-TN-19 section 5.2).
//
// The map is triangulated at a reference depth with every fault trace a chain of edges. Its corners are
// carried up and down along pillars: those on a trace stay on their fault, the others follow smoothly.
// On each pillar the horizons are found in the block on each side of the fault, and joined to prisms.
// A curved fault that flattens below its last cut-off cannot be followed by pillars; from there on it
// becomes a boundary between layers.
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>

#include "mesher_internal.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/roots.hpp"
#include "stratonix/core/triangulate.hpp"
#include "stratonix/core/util.hpp"

namespace stratonix::repr {
namespace {
using P2 = std::array<double, 2>;
using std::size_t;
size_t S(int i) { return static_cast<size_t>(i); }
constexpr double kThin = 0.01;   // m: thinner parts of a layer close up
constexpr double kGrow = 0.25;   // growth of the cell size per metre of distance from a fault

std::string place(const Vec3& p) { return "x = " + fmt_fixed(p.x, 0) + " m, y = " + fmt_fixed(p.y, 0) + " m, depth " + fmt_fixed(-p.z, 0) + " m"; }

struct Generator {
  const Model& model;
  const MesherOptions& opt;
  const ModelInfo& info;
  double x0, x1, y0, y1, top, bottom;  // the block; top and bottom as depths
  double ref = 0;                      // reference depth of the map
  size_t nh;

  [[noreturn]] void refuse(const std::string& why) const { throw Error(ErrorCode::Build, "layered mesh: " + why + "; the mesher cut_tetrahedra suits such faults"); }

  // ---- traces ---------------------------------------------------------------------------------------
  enum class End { Tip, Side, Branch };
  struct Stop { End kind; double u; int side = -1; int other = -1; };  // side: 0 x0, 1 x1, 2 y0, 3 y1; other: fault met at a branch
  struct Trace {
    FaultSurfacePoints surf;
    std::vector<Stop> stops;     // ascending along strike; the first and last are the ends
    bool linear = true;          // the stops move linearly with depth
    std::vector<double> ua, ub;  // stops at the top and bottom of the range
  };
  std::vector<Trace> traces;
  std::vector<int> trace_of;     // fault -> trace, -1: not in the map
  double range_top = 0, range_bottom = 0;  // depths where pillars follow the faults
  int turn = -1;                 // trace of the fault that turns into a layer boundary at range_bottom

  explicit Generator(const Model& m, const MesherOptions& o) : model(m), opt(o), info(m.info()), nh(m.info().horizons.size()) {
    const auto& d = info.domain;
    x0 = d.x0 - o.sides; x1 = d.x0 + d.sx + o.sides;
    y0 = d.y0 - o.sides; y1 = d.y0 + d.sy + o.sides;
    top = -d.z_top; bottom = -d.z_base + o.below;
    if (!(o.size_fault > 0) || !(o.size_far > 0) || !(o.layer_default > 0)) throw Error(ErrorCode::InvalidArgument, "a layered mesh needs the cell sizes and the thickest layer");
  }
  double side_value(int k) const { return k == 0 ? x0 : k == 1 ? x1 : k == 2 ? y0 : y1; }
  static double coordinate(const Vec3& p, int k) { return k < 2 ? p.x : p.y; }
  bool in_map(const Vec3& p, double e = 1e-6) const { return p.x >= x0 - e && p.x <= x1 + e && p.y >= y0 - e && p.y <= y1 + e; }

  /// Position of a stop along strike at a depth, near `guess`.
  std::optional<double> stop_at(const Trace& t, const Stop& s, double depth, double guess) const {
    if (s.kind == End::Tip) return s.u;
    auto f = [&](double u) {
      const auto p = t.surf.at(u, depth);
      if (!p) return kNaN;
      return s.kind == End::Side ? coordinate(*p, s.side) - side_value(s.side) : traces[S(trace_of[S(s.other)])].surf.distance(*p);
    };
    const double f0 = f(guess);
    if (!std::isfinite(f0)) return {};
    const double u = expand_and_solve(f, guess, 20.0, 2 * (x1 - x0 + y1 - y0), 1e-11);
    if (!std::isfinite(u)) return {};
    return u;
  }
  std::vector<double> stops_at(const Trace& t, double depth) const {
    std::vector<double> u(t.stops.size());
    const double w = range_bottom > range_top ? (depth - range_top) / (range_bottom - range_top) : 0;
    for (size_t k = 0; k < u.size(); ++k) {
      u[k] = t.ua[k] + w * (t.ub[k] - t.ua[k]);
      if (!t.linear) {
        const auto v = stop_at(t, t.stops[k], depth, u[k]);
        if (!v) refuse("fault " + t.surf.info().name + " loses the end of its trace at depth " + fmt_fixed(depth, 0) + " m");
        u[k] = *v;
      }
    }
    return u;
  }

  /// Position along strike beyond which the fault is outside its tip line at every depth. Younger faults may have
  /// shifted the fault, so this is not exactly the half length of the description.
  double tip(const FaultSurfacePoints& s, double sign) const {
    const double L = s.info().half_length;
    double u = L;
    for (int k = 0; k < 40; ++k) {
      double inside = 1;
      for (int i = 0; i <= 40; ++i) {
        const auto p = s.at(sign * u, top + (bottom - top) * i / 40);
        if (p && in_map(*p)) inside = std::min(inside, s.extent(*p));
      }
      if (inside >= 1 - 1e-9) break;
      u += 1.01 * (1 - inside) * L + 0.1;
    }
    return sign * u;
  }
  /// A fault without a trace at the reference depth must not move rock anywhere in the block.
  void missing(const FaultSurfacePoints& s) const {
    const Vec3 mid{0.5 * (x0 + x1), 0.5 * (y0 + y1), -ref};
    const double L = s.info().half_length, uc = s.along(mid), wide = std::hypot(x1 - x0, y1 - y0);
    const double a = std::max(-L, uc - wide), b = std::min(L, uc + wide);
    for (int i = 0; i <= 60 && b > a; ++i)
      for (int j = 0; j <= 60; ++j) {
        const auto p = s.at(a + (b - a) * i / 60, top + (bottom - top) * j / 60);
        if (p && in_map(*p) && s.extent(*p) < 1 && s.moves(*p))
          refuse("fault " + s.info().name + " moves rock near " + place(*p) + " but is not found at the reference depth of the map, " + fmt_fixed(ref, 0) + " m");
      }
  }

  void find_traces() {
    trace_of.assign(info.faults.size(), -1);
    const Vec3 mid{0.5 * (x0 + x1), 0.5 * (y0 + y1), -ref};
    const double reach = 0.75 * std::hypot(x1 - x0, y1 - y0);
    // a fault that others end on comes before them
    std::vector<int> order;
    std::vector<int> depth_in(info.faults.size(), 0);
    for (size_t f = 0; f < info.faults.size(); ++f)
      for (int g = abutted_fault(model, static_cast<int>(f)), n = 0; g >= 0 && n < 100; g = abutted_fault(model, g), ++n) ++depth_in[f];
    for (size_t f = 0; f < info.faults.size(); ++f) order.push_back(static_cast<int>(f));
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return depth_in[S(a)] < depth_in[S(b)]; });
    for (int f : order) {
      Trace t{FaultSurfacePoints(model, f), {}, true, {}, {}};
      const double uc = t.surf.along(mid), wide = reach + std::fabs(dot(mid - info.faults[S(f)].ref_point, t.surf.across()));
      const double lo = std::max(tip(t.surf, -1), uc - wide), hi = std::min(tip(t.surf, 1), uc + wide);
      if (!(hi > lo)) { missing(t.surf); continue; }
      const int n = 512;
      int first = -1, last = -1, runs = 0;
      auto u_of = [&](int i) { return lo + (hi - lo) * i / n; };
      std::vector<char> in(S(n + 1), 0);
      for (int i = 0; i <= n; ++i) {
        const auto p = t.surf.at(u_of(i), ref);
        in[S(i)] = p && in_map(*p, 0);
        if (in[S(i)]) {
          if (first < 0) first = i;
          if (i == 0 || !in[S(i - 1)]) ++runs;
          last = i;
        }
      }
      if (runs == 0) { missing(t.surf); continue; }
      if (runs > 1) refuse("the trace of fault " + info.faults[S(f)].name + " leaves the map and returns");
      auto end = [&](int inside, int outside) -> Stop {
        if (outside < 0 || outside > n) return {End::Tip, u_of(inside)};
        const auto q = t.surf.at(u_of(outside), ref);
        if (!q) refuse("fault " + info.faults[S(f)].name + " does not reach the reference depth everywhere");
        // the side that is crossed first
        Stop best{End::Side, 0};
        double nearest = 1e300;
        for (int k = 0; k < 4; ++k) {
          const auto p = t.surf.at(u_of(inside), ref);
          const double a = coordinate(*p, k) - side_value(k), b = coordinate(*q, k) - side_value(k);
          if ((k % 2 == 0) ? b >= 0 : b <= 0) continue;
          const double u = a == 0 ? u_of(inside) : illinois([&](double v) { return coordinate(*t.surf.at(v, ref), k) - side_value(k); }, u_of(inside), u_of(outside), a, b, 1e-11);
          if (std::fabs(u - u_of(inside)) < nearest) { nearest = std::fabs(u - u_of(inside)); best.u = u; best.side = k; }
        }
        return best;
      };
      t.stops = {end(first, first - 1), end(last, last + 1)};
      const int g = abutted_fault(model, f);
      if (g >= 0 && trace_of[S(g)] >= 0) {
        // the part that moves rock lies on one side of the other fault
        const auto& G = traces[S(trace_of[S(g)])];
        double score[2] = {0, 0};
        for (int i = 0; i <= 64; ++i) {
          const double u = t.stops[0].u + (t.stops[1].u - t.stops[0].u) * (i + 0.5) / 65;
          const auto p = t.surf.at(u, ref);
          if (t.surf.moves(*p)) ++score[G.surf.distance(*p) > 0];
        }
        const int side = score[1] > score[0];
        auto dg = [&](double u) { return G.surf.distance(*t.surf.at(u, ref)); };
        const double a = dg(t.stops[0].u), b = dg(t.stops[1].u);
        if ((a > 0) != (b > 0)) {
          const Stop s{End::Branch, illinois(dg, t.stops[0].u, t.stops[1].u, a, b, 1e-11), -1, g};
          t.stops[(a > 0) == (side == 1) ? 1 : 0] = s;
        } else if ((a > 0) != (side == 1)) {
          continue;  // no part of it moves rock in the map
        }
      }
      trace_of[S(f)] = static_cast<int>(traces.size());
      traces.push_back(std::move(t));
    }
    // branches are stops of the main fault too
    for (size_t k = 0; k < traces.size(); ++k)
      for (size_t e = 0; e < traces[k].stops.size(); e += traces[k].stops.size() - 1) {
        const auto s = traces[k].stops[e];
        if (s.kind != End::Branch) continue;
        auto& M = traces[S(trace_of[S(s.other)])];
        const double u = M.surf.along(*traces[k].surf.at(s.u, ref));
        if (u <= M.stops.front().u || u >= M.stops.back().u) refuse("fault " + traces[k].surf.info().name + " ends on fault " + M.surf.info().name + " beyond the end of that fault");
        auto it = std::find_if(M.stops.begin(), M.stops.end(), [&](const Stop& q) { return q.u > u; });
        M.stops.insert(it, Stop{End::Branch, u, -1, traces[k].surf.fault()});
      }
  }

  /// Follows every stop from the reference depth to a depth; empty when a trace cannot be kept in the map.
  std::optional<std::string> follow(double to, std::vector<std::vector<double>>& u) const {
    u.clear();
    for (auto& t : traces) {
      std::vector<double> v;
      for (auto& s : t.stops) v.push_back(s.u);
      u.push_back(v);
    }
    const int n = std::max(1, static_cast<int>(std::ceil(std::fabs(to - ref) / 50)));
    for (int i = 1; i <= n; ++i) {
      const double d = ref + (to - ref) * i / n;
      for (size_t k = 0; k < traces.size(); ++k) {
        const auto& t = traces[k];
        const std::string who = "fault " + t.surf.info().name;
        for (size_t e = 0; e < t.stops.size(); ++e) {
          const auto v = stop_at(t, t.stops[e], d, u[k][e]);
          if (!v) return who + " cannot be followed to depth " + fmt_fixed(d, 0) + " m";
          u[k][e] = *v;
        }
        for (size_t e = 0; e + 1 < t.stops.size(); ++e) {
          if (!(u[k][e + 1] > u[k][e])) return "the pieces of the trace of " + who + " run into each other at depth " + fmt_fixed(d, 0) + " m";
          for (int j = 0; j <= 4; ++j) {
            const auto p = t.surf.at(u[k][e] + (u[k][e + 1] - u[k][e]) * j / 4, d);
            if (!p || !in_map(*p, 1e-3)) return who + " leaves the block through a side at depth " + fmt_fixed(d, 0) + " m";
          }
        }
      }
    }
    return {};
  }
  /// Deepest point where a horizon meets a fault from either side.
  double deepest_cutoff(const Trace& t) const {
    double deep = top;
    for (int j = 0; j <= 16; ++j) {
      const double u = t.stops.front().u + (t.stops.back().u - t.stops.front().u) * (j + 0.5) / 17;
      std::array<int, 2> unit{-1, -1};
      for (double d = top; d <= bottom; d += 5) {
        const auto p = t.surf.at(u, d);
        if (!p || !in_map(*p)) break;
        for (int k = 0; k < 2; ++k) {
          const int v = model.unit_at(*p + t.surf.across() * (k ? 1.0 : -1.0));
          if (unit[S(k)] >= 0 && v != unit[S(k)]) deep = std::max(deep, d);
          unit[S(k)] = v;
        }
      }
    }
    return deep;
  }

  void find_range() {
    range_top = top;
    range_bottom = bottom;
    ref = 0.5 * (top + bottom);
    find_traces();
    std::vector<std::vector<double>> ua, ub;
    auto why = follow(bottom, ub);
    if (why) {
      // a curved fault that flattens: pillars down to its last cut-off, a layer boundary from there
      if (traces.size() != 1 || traces[0].surf.info().geometry == "planar") refuse(*why);
      range_bottom = std::min(bottom, deepest_cutoff(traces[0]) + 0.5 * opt.layer_default);
      ref = 0.5 * (top + range_bottom);
      traces.clear();
      find_traces();
      if (traces.size() != 1 || traces[0].stops.front().kind != End::Side || traces[0].stops.back().kind != End::Side)
        refuse("fault " + info.faults[0].name + " flattens and also ends inside the block");
      why = follow(range_bottom, ub);
      if (why) refuse(*why);
      turn = 0;
    }
    why = follow(top, ua);
    if (why) refuse(*why);
    for (size_t k = 0; k < traces.size(); ++k) {
      traces[k].ua = ua[k];
      traces[k].ub = ub[k];
      for (double w : {0.25, 0.5, 0.8}) {
        const double d = range_top + w * (range_bottom - range_top);
        for (size_t e = 0; e < traces[k].stops.size(); ++e) {
          const double u = ua[k][e] + w * (ub[k][e] - ua[k][e]);
          const auto v = stop_at(traces[k], traces[k].stops[e], d, u);
          if (!v || std::fabs(*v - u) > 1e-8) traces[k].linear = false;
        }
      }
    }
  }

  // ---- map -------------------------------------------------------------------------------------------
  std::vector<P2> map;                      // corner positions at the reference depth
  std::vector<std::array<int, 3>> tri;
  struct On { int trace, piece; double share; };  // place of a corner between two stops
  std::vector<std::vector<On>> on;          // per corner; empty: on no trace
  struct Edge { int a, b, trace; };
  std::vector<Edge> edges;                  // edges on traces
  std::vector<char> held;                   // corners on wells do not move
  double smallest = 180;

  void make_map() {
    TriangulationInput in;
    in.lo = {x0, y0};
    in.hi = {x1, y1};
    std::map<std::pair<int, int>, int> branch;  // (main trace, stop) -> point
    struct Src { int trace, piece; double a, b; };
    std::vector<Src> src;                       // per line
    std::vector<std::array<double, 5>> seg;     // for the size: ends and length
    std::vector<std::vector<On>> given;
    const double h = opt.size_fault;
    auto place_at = [&](const Trace& t, double u, const Stop* s) {
      Vec3 p = *t.surf.at(u, ref);
      if (s && s->kind == End::Side) (s->side < 2 ? p.x : p.y) = side_value(s->side);
      return P2{std::clamp(p.x, x0, x1), std::clamp(p.y, y0, y1)};
    };
    for (size_t k = 0; k < traces.size(); ++k) {
      const auto& t = traces[k];
      // the sharpest corner at each stop, and the distances from it that keep triangles there well shaped
      auto direction = [&](const Trace& q, double u, double sign) {
        const Vec3 a = *q.surf.at(u, ref), b = *q.surf.at(u + sign * 1.0, ref);
        return normalized(b - a);
      };
      auto sharp = [&](size_t e, double sign) {
        const auto& s = t.stops[e];
        double least = 180;
        if (s.kind != End::Branch) return least;
        const Vec3 d = direction(t, s.u, sign);
        const auto& o = traces[S(trace_of[S(s.other)])];
        for (size_t j = 0; j < o.stops.size(); ++j) {
          if (o.stops[j].kind != End::Branch || o.stops[j].other != t.surf.fault()) continue;
          for (double g : {-1.0, 1.0}) {
            if ((g < 0 && j == 0) || (g > 0 && j + 1 == o.stops.size())) continue;
            least = std::min(least, rad2deg(std::acos(std::clamp(dot(d, direction(o, o.stops[j].u, g)), -1.0, 1.0))));
          }
        }
        return least;
      };
      std::vector<int> stop_point(t.stops.size(), -1);
      for (size_t e = 0; e < t.stops.size(); ++e) {
        const auto& s = t.stops[e];
        const bool end = e == 0 || e + 1 == t.stops.size();
        if (s.kind == End::Branch && end) {  // made with the main fault
          const auto& M = traces[S(trace_of[S(s.other)])];
          for (size_t j = 0; j < M.stops.size(); ++j)
            if (M.stops[j].kind == End::Branch && M.stops[j].other == t.surf.fault()) stop_point[e] = branch.at({trace_of[S(s.other)], static_cast<int>(j)});
          given[S(stop_point[e])].push_back({static_cast<int>(k), static_cast<int>(e == 0 ? 0 : e - 1), e == 0 ? 0.0 : 1.0});
          continue;
        }
        stop_point[e] = static_cast<int>(in.points.size());
        in.points.push_back(place_at(t, s.u, &s));
        given.push_back({{static_cast<int>(k), static_cast<int>(e == 0 ? 0 : e - 1), e == 0 ? 0.0 : 1.0}});
        if (s.kind == End::Branch) branch[{static_cast<int>(k), static_cast<int>(e)}] = stop_point[e];
      }
      for (size_t e = 0; e + 1 < t.stops.size(); ++e) {
        const double a = t.stops[e].u, b = t.stops[e + 1].u, len = b - a;
        auto from_corner = [&](double angle) {
          std::vector<double> r;
          if (angle > 50) return r;
          for (double q = h; q < 0.45 * len;) {
            r.push_back(q);
            const double step = std::min(h, 2 * q * std::sin(0.5 * deg2rad(angle)));
            if (step > 0.95 * h) break;
            q += step;
          }
          return r;
        };
        const auto ra = from_corner(sharp(e, 1)), rb = from_corner(sharp(e + 1, -1));
        std::vector<double> s{0};
        for (double r : ra) s.push_back(r / len);
        const double end = rb.empty() ? 1 : 1 - rb.back() / len, start = s.back();
        const int n = std::max(1, static_cast<int>(std::ceil((end - start) * len / h - 1e-9)));
        for (int j = 1; j <= n; ++j) s.push_back(start + (end - start) * j / n);
        for (size_t j = rb.size(); j-- > 0;)
          if (j + 1 < rb.size()) s.push_back(1 - rb[j] / len);
        if (!rb.empty()) s.push_back(1);
        s.back() = 1;
        int prev = stop_point[e];
        for (size_t j = 1; j < s.size(); ++j) {
          int next = stop_point[e + 1];
          if (j + 1 < s.size()) {
            next = static_cast<int>(in.points.size());
            in.points.push_back(place_at(t, a + s[j] * len, nullptr));
            given.push_back({{static_cast<int>(k), static_cast<int>(e), s[j]}});
          }
          in.lines.push_back({prev, next, static_cast<int>(src.size())});
          src.push_back({static_cast<int>(k), static_cast<int>(e), s[j - 1], s[j]});
          const P2 &p = in.points[S(prev)], &q = in.points[S(next)];
          seg.push_back({p[0], p[1], q[0], q[1], std::hypot(p[0] - q[0], p[1] - q[1])});
          prev = next;
        }
      }
    }
    const size_t nf = in.points.size();
    const double hw = opt.size_well > 0 ? opt.size_well : h;
    for (auto& w : opt.well_points) {
      if (std::find(in.points.begin(), in.points.end(), w) == in.points.end()) in.points.push_back(w);
    }
    in.size = [&, wells = std::vector<P2>(in.points.begin() + static_cast<std::ptrdiff_t>(nf), in.points.end())](const P2& p) {
      double v = opt.size_far;
      for (auto& s : seg) {
        const double ux = s[2] - s[0], uy = s[3] - s[1], w = std::clamp(((p[0] - s[0]) * ux + (p[1] - s[1]) * uy) / (ux * ux + uy * uy), 0.0, 1.0);
        v = std::min(v, std::min(h, std::max(s[4], 0.25 * h)) + kGrow * std::hypot(p[0] - s[0] - w * ux, p[1] - s[1] - w * uy));
      }
      for (auto& w : wells) v = std::min(v, hw + kGrow * std::hypot(p[0] - w[0], p[1] - w[1]));
      return v;
    };
    const auto t = triangulate(in);
    map = t.points;
    tri = t.triangles;
    on.assign(map.size(), {});
    held.assign(map.size(), 0);
    for (size_t i = 0; i < given.size(); ++i) on[i] = given[i];
    for (size_t i = nf; i < in.points.size(); ++i) held[i] = 1;
    std::set<std::pair<int, int>> line;
    for (auto& p : t.pieces) {
      const auto& s = src[S(p.line)];
      for (auto [v, w] : {std::pair{p.a, p.ta}, {p.b, p.tb}})
        if (on[S(v)].empty()) on[S(v)].push_back({s.trace, s.piece, s.a + w * (s.b - s.a)});
      edges.push_back({p.a, p.b, s.trace});
      line.insert(std::minmax(p.a, p.b));
    }
    // corners that two traces make with each other are given by the model, not by the mesh
    for (auto& T : tri)
      for (size_t k = 0; k < 3; ++k) {
        const int a = T[k], b = T[(k + 1) % 3], c = T[(k + 2) % 3];
        if (line.count(std::minmax(a, b)) && line.count(std::minmax(a, c))) continue;
        const P2 &p = map[S(a)], &q = map[S(b)], &r = map[S(c)];
        const double u = q[0] - p[0], v = q[1] - p[1], w = r[0] - p[0], z = r[1] - p[1];
        smallest = std::min(smallest, rad2deg(std::atan2(std::fabs(u * z - v * w), u * w + v * z)));
      }
  }

  // ---- pillars ----------------------------------------------------------------------------------------
  std::vector<double> station;             // depths where the free corners are placed
  std::vector<std::vector<P2>> spot;       // [station][corner]

  /// A corner on a trace, at any depth of the range, exactly on its fault.
  Vec3 on_fault(int v, double depth, const std::vector<std::vector<double>>* stops = nullptr) const {
    const On& o = on[S(v)][0];
    const auto& t = traces[S(o.trace)];
    const auto u = stops ? (*stops)[S(o.trace)] : stops_at(t, depth);
    const auto p = t.surf.at(u[S(o.piece)] + o.share * (u[S(o.piece + 1)] - u[S(o.piece)]), depth);
    if (!p) refuse("fault " + t.surf.info().name + " is not found at depth " + fmt_fixed(depth, 0) + " m");
    Vec3 q = *p;
    const Stop* s = o.share == 0 ? &t.stops[S(o.piece)] : o.share == 1 ? &t.stops[S(o.piece + 1)] : nullptr;
    if (s && s->kind == End::Side) (s->side < 2 ? q.x : q.y) = side_value(s->side);
    return q;
  }
  Vec3 at(int v, double depth) const {
    const double d = std::clamp(depth, range_top, range_bottom);
    if (!on[S(v)].empty()) {
      Vec3 p = on_fault(v, d);
      p.z = -depth;
      return p;
    }
    if (station.size() < 2) return {map[S(v)][0], map[S(v)][1], -depth};
    const size_t k = std::min(static_cast<size_t>(std::upper_bound(station.begin(), station.end(), d) - station.begin()), station.size() - 1);
    const double w = (d - station[k - 1]) / (station[k] - station[k - 1]);
    const P2 &a = spot[k - 1][S(v)], &b = spot[k][S(v)];
    return {a[0] + w * (b[0] - a[0]), a[1] + w * (b[1] - a[1]), -depth};
  }

  void make_pillars() {
    if (traces.empty()) return;
    // from the reference depth up and down in small steps, each a small move of the sheet before it
    const int up = std::max(1, static_cast<int>(std::ceil((ref - range_top) / 25))), down = std::max(1, static_cast<int>(std::ceil((range_bottom - ref) / 25)));
    for (int i = 0; i < up; ++i) station.push_back(range_top + (ref - range_top) * i / up);
    for (int i = 0; i <= down; ++i) station.push_back(ref + (range_bottom - ref) * i / down);
    spot.assign(station.size(), map);
    for (int way : {-1, 1})
      for (int k = up + way; k >= 0 && k < static_cast<int>(station.size()); k += way) step(spot[S(k - way)], station[S(k)], spot[S(k)]);
  }
  /// Moves the sheet `from` to a depth: corners on faults to their place there, the others smoothly with them.
  void step(const std::vector<P2>& from, double depth, std::vector<P2>& to) const {
    // stiffness of a sheet in which small triangles are stiffer
    std::vector<std::map<int, double>> K(map.size());
    for (auto& T : tri) {
      const P2 &a = from[S(T[0])], &b = from[S(T[1])], &c = from[S(T[2])];
      const double e[3][2] = {{c[0] - b[0], c[1] - b[1]}, {a[0] - c[0], a[1] - c[1]}, {b[0] - a[0], b[1] - a[1]}};
      const double A = 0.5 * (e[2][0] * -e[1][1] + e[2][1] * e[1][0]), w = 1 / (4 * A * A);
      for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j) K[S(T[i])][T[j]] += w * (e[i][0] * e[j][0] + e[i][1] * e[j][1]);
    }
    std::vector<std::vector<std::pair<int, double>>> row(map.size());
    for (size_t v = 0; v < map.size(); ++v) row[v].assign(K[v].begin(), K[v].end());
    std::vector<std::vector<double>> stops;
    for (auto& t : traces) stops.push_back(stops_at(t, depth));
    to = from;
    for (size_t c = 0; c < 2; ++c) {
      std::vector<char> fixed(map.size(), 0);
      std::vector<double> u(map.size(), 0);
      for (size_t v = 0; v < map.size(); ++v) {
        const double w = map[v][c];
        if (!on[v].empty()) {
          const Vec3 p = on_fault(static_cast<int>(v), depth, &stops);
          u[v] = (c == 0 ? p.x : p.y) - from[v][c];
          fixed[v] = 1;
        } else if (held[v] || w == (c == 0 ? x0 : y0) || w == (c == 0 ? x1 : y1)) {
          fixed[v] = 1;  // corners on a side slide along it
        }
      }
      relax(row, fixed, u);
      for (size_t v = 0; v < map.size(); ++v) to[v][c] = from[v][c] + u[v];
    }
    for (auto& T : tri) {
      const P2 &a = to[S(T[0])], &b = to[S(T[1])], &c = to[S(T[2])];
      if ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) <= 0)
        refuse("the pillars between the faults cross at " + place({(a[0] + b[0] + c[0]) / 3, (a[1] + b[1] + c[1]) / 3, -depth}));
    }
  }
  /// Conjugate gradients on the free entries of a symmetric matrix with zero right-hand side.
  static void relax(const std::vector<std::vector<std::pair<int, double>>>& row, const std::vector<char>& fixed, std::vector<double>& u) {
    const size_t n = u.size();
    std::vector<double> r(n, 0), z(n, 0), p(n, 0), q(n, 0), diag(n, 1);
    double scale = 0;
    for (size_t i = 0; i < n; ++i) {
      if (fixed[i]) { scale = std::max(scale, std::fabs(u[i])); continue; }
      for (auto& [j, v] : row[i]) {
        r[i] -= v * u[S(j)];
        if (S(j) == i) diag[i] = v;
      }
    }
    if (scale == 0) {
      for (size_t i = 0; i < n; ++i)
        if (!fixed[i]) u[i] = 0;
      return;
    }
    double rz = 0;
    for (size_t i = 0; i < n; ++i) { z[i] = r[i] / diag[i]; p[i] = z[i]; rz += r[i] * z[i]; }
    for (int it = 0; it < 5000; ++it) {
      double worst = 0;
      for (size_t i = 0; i < n; ++i) worst = std::max(worst, std::fabs(r[i] / diag[i]));
      if (worst <= 1e-9 * scale) break;
      double pq = 0;
      for (size_t i = 0; i < n; ++i) {
        q[i] = 0;
        if (fixed[i]) continue;
        for (auto& [j, v] : row[i])
          if (!fixed[S(j)]) q[i] += v * p[S(j)];
        pq += p[i] * q[i];
      }
      const double a = rz / pq;
      double next = 0;
      for (size_t i = 0; i < n; ++i) {
        u[i] += a * p[i];
        r[i] -= a * q[i];
        z[i] = r[i] / diag[i];
        next += r[i] * z[i];
      }
      for (size_t i = 0; i < n; ++i) p[i] = z[i] + next / rz * p[i];
      rz = next;
    }
  }

  // ---- copies of the corners, one per group of triangles between faults ------------------------------
  struct Copy {
    int corner;
    int look = -1;                          // a triangle of the group: its middle tells the block (corners on faults)
    double from, to;                        // depths of the stack
    std::vector<double> key;                // depths of the top, the horizons and the base of the stack
    std::vector<double> level;
    std::vector<int> node;
  };
  std::vector<Copy> copy;
  std::vector<std::array<int, 3>> use;      // per triangle: its copies
  std::vector<std::array<int, 3>> below;    // per triangle under the turned fault: its copies; -1: none
  std::vector<std::vector<int>> groups;     // per corner: its copies

  static int index_of(const std::array<int, 3>& T, int v) { return T[0] == v ? 0 : T[1] == v ? 1 : 2; }
  void make_copies() {
    std::map<std::pair<int, int>, std::vector<int>> side;  // edge -> triangles
    for (size_t k = 0; k < tri.size(); ++k)
      for (size_t e = 0; e < 3; ++e) side[std::minmax(tri[k][e], tri[k][(e + 1) % 3])].push_back(static_cast<int>(k));
    std::set<std::pair<int, int>> closed;
    for (auto& e : edges) closed.insert(std::minmax(e.a, e.b));
    std::vector<std::vector<int>> around(map.size());
    for (size_t k = 0; k < tri.size(); ++k)
      for (int v : tri[k]) around[S(v)].push_back(static_cast<int>(k));
    use.assign(tri.size(), {-1, -1, -1});
    groups.assign(map.size(), {});
    auto size_of = [&](int k) {
      const P2 &a = map[S(tri[S(k)][0])], &b = map[S(tri[S(k)][1])], &c = map[S(tri[S(k)][2])];
      return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    };
    for (size_t v = 0; v < map.size(); ++v) {
      std::set<int> left(around[v].begin(), around[v].end());
      while (!left.empty()) {
        std::vector<int> todo{*left.begin()};
        left.erase(left.begin());
        Copy c{static_cast<int>(v), -1, top, bottom, {}, {}, {}};
        const int id = static_cast<int>(copy.size());
        while (!todo.empty()) {
          const int k = todo.back();
          todo.pop_back();
          use[S(k)][S(index_of(tri[S(k)], static_cast<int>(v)))] = id;
          if (c.look < 0 || size_of(k) > size_of(c.look)) c.look = k;
          for (int w : tri[S(k)]) {
            if (w == static_cast<int>(v) || closed.count(std::minmax(w, static_cast<int>(v)))) continue;
            for (int m : side[std::minmax(w, static_cast<int>(v))])
              if (left.erase(m)) todo.push_back(m);
          }
        }
        groups[v].push_back(id);
        copy.push_back(c);
      }
      if (groups[v].size() == 1) copy[S(groups[v][0])].look = -1;
    }
    // the copy below its faults comes first: the others take their layers from it
    for (size_t v = 0; v < map.size(); ++v)
      if (groups[v].size() > 1)
        std::stable_sort(groups[v].begin(), groups[v].end(), [&](int a, int b) { return walls_above(a) < walls_above(b); });
    below.assign(tri.size(), {-1, -1, -1});
    if (turn < 0) return;
    // triangles above the turned fault: their stacks end on it, and new ones start below it
    const auto& surf = traces[S(turn)].surf;
    std::map<int, int> under;
    for (size_t k = 0; k < tri.size(); ++k) {
      if (surf.distance(middle(static_cast<int>(k), ref)) <= 0) continue;
      for (size_t e = 0; e < 3; ++e) {
        const int v = tri[k][e], c = use[k][e];
        if (!on[S(v)].empty()) {
          copy[S(c)].to = range_bottom;
          below[k][e] = groups[S(v)][0];
          continue;
        }
        auto it = under.find(v);
        if (it == under.end()) {
          const Vec3 p = at(v, range_bottom);
          auto f = [&](double d) { return surf.distance({p.x, p.y, -d}); };
          const double a = f(range_bottom), b = f(bottom);
          if (!(a > 0 && b < 0)) refuse("fault " + surf.info().name + " does not stay between depth " + fmt_fixed(range_bottom, 0) + " m and the base of the block at " + place(p));
          const double d = illinois(f, range_bottom, bottom, a, b, 1e-10);
          if (surf.extent({p.x, p.y, -d}) > 1) refuse("fault " + surf.info().name + " ends inside the block where it is flat, at " + place({p.x, p.y, -d}));
          copy[S(c)].to = d;
          it = under.emplace(v, static_cast<int>(copy.size())).first;
          copy.push_back({v, -1, d, bottom, {}, {}, {}});
        }
        below[k][e] = it->second;
      }
    }
  }
  Vec3 middle(int k, double depth) const {
    const auto& T = tri[S(k)];
    const Vec3 a = at(T[0], depth), b = at(T[1], depth), c = at(T[2], depth);
    return {(a.x + b.x + c.x) / 3, (a.y + b.y + c.y) / 3, -depth};
  }
  int walls_above(int c) const {
    int n = 0;
    std::set<int> seen;
    for (auto& o : on[S(copy[S(c)].corner)])
      if (seen.insert(o.trace).second) n += traces[S(o.trace)].surf.distance(middle(copy[S(c)].look, ref)) > 0;
    return n;
  }

  // ---- layers -----------------------------------------------------------------------------------------
  /// Horizon values at one depth of each stack, as seen from its own block; out[h * n + i].
  void scalars(const std::vector<int>& c, const std::vector<double>& depth, std::vector<double>& out) const {
    const size_t n = c.size();
    out.assign(n * nh, 0);
    std::vector<Vec3> p(n), q(n);
    parallel_for(n, 256, [&](size_t a, size_t b) {
      for (size_t i = a; i < b; ++i) {
        const Copy& k = copy[S(c[i])];
        p[i] = at(k.corner, depth[i]);
        q[i] = k.look >= 0 ? middle(k.look, depth[i]) : p[i];
        // On a fault itself rounding would decide the side, and with it whether a fault that ends there acts:
        // look from a micrometre inside the block.
        if (k.look >= 0) p[i] += normalized(q[i] - p[i]) * 1e-6;
      }
    });
    EvalResult e;
    model.evaluate(q, kEvalBlock | kEvalScalars, e);
    std::map<BlockCode, std::vector<size_t>> by;
    for (size_t i = 0; i < n; ++i) {
      if (copy[S(c[i])].look >= 0) by[e.block[i]].push_back(i);
      else
        for (size_t h = 0; h < nh; ++h) out[h * n + i] = e.s(h, i);
    }
    std::vector<Vec3> pts;
    std::vector<double> v;
    for (auto& [code, list] : by) {
      pts.clear();
      for (size_t i : list) pts.push_back(p[i]);
      v.resize(list.size());
      for (size_t h = 0; h < nh; ++h) {
        model.scalar_in_block(pts, code, static_cast<int>(h), v);
        for (size_t j = 0; j < list.size(); ++j) out[h * n + list[j]] = v[j];
      }
    }
  }
  void find_horizons() {
    for (auto& c : copy) {
      c.key.assign(nh + 2, c.to);
      c.key[0] = c.from;
    }
    std::vector<int> all(copy.size());
    std::iota(all.begin(), all.end(), 0);
    const int n = std::max(8, static_cast<int>(std::ceil((bottom - top) / 40)));
    struct Root { int c; size_t h; double a, b, fa, fb; int side = 0; };
    std::vector<Root> open;
    std::vector<double> last, now, depth(copy.size());
    auto depth_at = [&](size_t i, int k) {
      // the ends of a stack that touch a fault are looked at from just inside
      const Copy& c = copy[i];
      const double e = 1e-6;
      return std::clamp(c.from + (c.to - c.from) * k / n, c.from + (c.from > top ? e : 0), c.to - (c.to < bottom ? e : 0));
    };
    std::vector<char> found(copy.size() * nh, 0);
    for (int k = 0; k <= n; ++k) {
      for (size_t i = 0; i < copy.size(); ++i) depth[i] = depth_at(i, k);
      scalars(all, depth, now);
      for (size_t h = 0; h < nh; ++h)
        for (size_t i = 0; i < copy.size(); ++i) {
          const size_t j = h * copy.size() + i;
          if (found[j] || !(now[j] < 0)) continue;
          found[j] = 1;
          if (k == 0) copy[i].key[h + 1] = copy[i].from;
          else open.push_back({static_cast<int>(i), h, depth_at(i, k - 1), depth[i], last[j], now[j]});
        }
      last = now;
    }
    std::vector<int> c;
    std::vector<double> d, v;
    for (int it = 0; it < 100 && !open.empty(); ++it) {
      c.clear();
      d.clear();
      for (auto& r : open) {
        double x = (r.a * r.fb - r.b * r.fa) / (r.fb - r.fa);
        if (!(x > r.a && x < r.b) || it > 40) x = 0.5 * (r.a + r.b);
        c.push_back(r.c);
        d.push_back(x);
      }
      scalars(c, d, v);
      std::vector<Root> rest;
      for (size_t i = 0; i < open.size(); ++i) {
        Root r = open[i];
        const double f = v[r.h * open.size() + i];
        if (f >= 0) {
          r.a = d[i];
          r.fa = f;
          if (r.side == 1) r.fb *= 0.5;
          r.side = 1;
        } else {
          r.b = d[i];
          r.fb = f;
          if (r.side == -1) r.fa *= 0.5;
          r.side = -1;
        }
        if (r.b - r.a < 1e-9 || std::fabs(f) < 1e-10) copy[S(r.c)].key[r.h + 1] = d[i];
        else rest.push_back(r);
      }
      open.swap(rest);
    }
    for (auto& r : open) copy[S(r.c)].key[r.h + 1] = 0.5 * (r.a + r.b);
    // a point belongs to the unit below the last horizon that lies above it
    for (auto& k : copy)
      for (size_t h = nh; h-- > 1;) k.key[h] = std::min(k.key[h], k.key[h + 1]);
  }

  struct Layer { int unit; int part, parts; };  // part of the unit between two horizons
  std::vector<Layer> layers, layers_above;      // whole stacks; stacks that end on a turned fault
  size_t turn_level = 0;                        // level of the whole stacks where the turned fault starts
  int turn_unit = -1;
  double limit(int unit) const {
    const double v = S(unit) < opt.layer_unit.size() ? opt.layer_unit[S(unit)] : 0;
    return v > 0 ? v : opt.layer_default;
  }
  void make_layers() {
    std::vector<double> thick(nh + 1, 0), over(nh + 1, 0);
    double before = 0, after = 0;               // the unit in which the fault turns, above and below that level
    std::vector<char> ends(copy.size(), 0), starts(copy.size(), 0);
    for (size_t c = 0; c < copy.size(); ++c) {
      ends[c] = copy[c].to < bottom;
      starts[c] = copy[c].from > top;
    }
    if (turn >= 0) {
      for (size_t c = 0; c < copy.size(); ++c) {  // the unit just below the fault at the turn
        if (ends[c] || starts[c] || on[S(copy[c].corner)].empty()) continue;
        int u = 0;
        while (S(u) < nh && copy[c].key[S(u) + 1] <= range_bottom) ++u;
        if (turn_unit >= 0 && u != turn_unit) refuse("the flat part of fault " + traces[S(turn)].surf.info().name + " starts in different units");
        turn_unit = u;
      }
    }
    for (size_t c = 0; c < copy.size(); ++c)
      for (size_t u = 0; u <= nh; ++u) {
        const double a = copy[c].key[u], b = copy[c].key[u + 1];
        if (static_cast<int>(u) == turn_unit && !ends[c]) {
          const double m = starts[c] ? copy[c].from : std::clamp(range_bottom, a, b);
          before = std::max(before, m - a);
          after = std::max(after, b - m);
        } else {
          auto& t = (ends[c] ? over : thick)[u];
          t = std::max(t, b - a);
        }
      }
    auto fill = [&](std::vector<Layer>& l, int unit, double t) {
      if (t < kThin) return;
      const int n = std::max(1, static_cast<int>(std::ceil(t / limit(unit) - 1e-9)));
      for (int k = 0; k < n; ++k) l.push_back({unit, k, n});
    };
    size_t split = 0;
    for (int u = 0; u <= static_cast<int>(nh); ++u) {
      if (u == turn_unit) {
        fill(layers, u, before);
        split = turn_level = layers.size();
        fill(layers, u, after);
      } else {
        fill(layers, u, thick[S(u)]);
      }
      if (turn >= 0) fill(layers_above, u, over[S(u)]);
    }
    // depths of the levels of one stack
    auto levels = [&](Copy& c, const std::vector<Layer>& l, size_t from, bool whole) {
      c.level.clear();
      for (size_t k = from; k < l.size(); ++k) {
        double a = c.key[S(l[k].unit)], b = c.key[S(l[k].unit) + 1];
        if (whole && l[k].unit == turn_unit) (k < split ? b : a) = c.from > top ? c.from : std::clamp(range_bottom, a, b);
        c.level.push_back(a + (b - a) * l[k].part / l[k].parts);
      }
      c.level.push_back(c.to);
      for (size_t k = 1; k < c.level.size(); ++k) c.level[k] = std::max(c.level[k], c.level[k - 1]);
    };
    for (size_t c = 0; c < copy.size(); ++c) {
      if (ends[c]) levels(copy[c], layers_above, 0, false);
      else levels(copy[c], layers, starts[c] ? turn_level : 0, true);
    }
    // beside a fault, the levels of all copies agree outside the tip line
    if (turn < 0)
      for (auto& g : groups)
        if (g.size() > 1) match(g);
  }
  /// Part of a pillar where some fault at it is inside its tip line.
  std::pair<double, double> open_part(int v) const {
    std::set<int> t;
    for (auto& o : on[S(v)]) t.insert(o.trace);
    auto e = [&](double d) {
      double m = 1e300;
      for (int k : t) m = std::min(m, traces[S(k)].surf.extent(at(v, d)) - 1);
      return m;
    };
    const int n = 200;
    double a = kNaN, b = kNaN, fd = 0;
    for (int k = 0; k <= n; ++k) {
      const double d = top + (bottom - top) * k / n, f = e(d);
      if (f < 0) {
        if (std::isnan(a)) a = k == 0 ? top : illinois(e, d - (bottom - top) / n, d, fd, f, 1e-10);
        b = d;
      } else if (k > 0 && fd < 0) {
        b = illinois(e, d - (bottom - top) / n, d, fd, f, 1e-10);
      }
      fd = f;
    }
    return {a, b};
  }
  void match(const std::vector<int>& g) {
    const auto [a, b] = open_part(copy[S(g[0])].corner);
    const Copy& base = copy[S(g[0])];
    for (size_t j = 1; j < g.size(); ++j) {
      Copy& c = copy[S(g[j])];
      if (std::isnan(a)) { c.level = base.level; continue; }
      // depth in the first copy -> depth in this one: the horizons and the tips
      std::vector<std::pair<double, double>> knot{{top, top}};
      for (size_t h = 1; h <= nh; ++h)
        if (base.key[h] > a && base.key[h] < b) knot.push_back({base.key[h], std::clamp(c.key[h], a, b)});
        else knot.push_back({base.key[h], base.key[h]});
      if (a > top) knot.push_back({a, a});
      if (b < bottom) knot.push_back({b, b});
      knot.push_back({bottom, bottom});
      std::stable_sort(knot.begin(), knot.end());
      for (size_t k = 0; k < c.level.size(); ++k) {
        const double d = base.level[k];
        size_t i = 1;
        while (i + 1 < knot.size() && knot[i].first < d) ++i;
        const auto &p = knot[i - 1], &q = knot[i];
        c.level[k] = q.first > p.first ? p.second + (q.second - p.second) * (d - p.first) / (q.first - p.first) : q.second;
      }
      // horizons at the same depth on this side need not be so on the other: then its own depths count
      for (size_t k = 0; k < layers.size(); ++k)
        if (layers[k].part == 0) {
          const double own = c.key[S(layers[k].unit)], first = base.key[S(layers[k].unit)];
          if (first > a && first < b) c.level[k] = own;
        }
      for (size_t k = 0; k < layers.size(); ++k) {
        const auto& l = layers[k];
        const double p = base.key[S(l.unit)], q = base.key[S(l.unit) + 1];
        if (l.part > 0 && q - p < kThin && p > a && q < b) c.level[k] = c.key[S(l.unit)] + (c.key[S(l.unit) + 1] - c.key[S(l.unit)]) * l.part / l.parts;
      }
      for (size_t k = 1; k < c.level.size(); ++k) c.level[k] = std::max(c.level[k], c.level[k - 1]);
    }
  }

  // ---- cells ------------------------------------------------------------------------------------------
  VolumeMesh mesh;
  std::vector<int> parent;  // node -> node it is the same as
  int find(int n) {
    while (parent[S(n)] != n) n = parent[S(n)] = parent[S(parent[S(n)])];
    return n;
  }
  void make_nodes() {
    std::vector<Vec3> pos;
    for (auto& c : copy) {
      size_t n = c.level.size();
      // parts thinner than kThin close; the ends of the stack keep their place
      double kept = c.level[0];
      for (size_t k = 0; k < n; ++k) {
        double& d = c.level[k];
        if (k > 0 && (d - kept < kThin)) d = kept;
        if (c.level[n - 1] - d < kThin) d = c.level[n - 1];
        if (k > 0 && d == kept && !c.node.empty()) { c.node.push_back(c.node.back()); continue; }
        kept = d;
        c.node.push_back(static_cast<int>(pos.size()));
        pos.push_back(at(c.corner, d));
      }
    }
    parent.resize(pos.size());
    std::iota(parent.begin(), parent.end(), 0);
    // copies of a corner that no fault keeps apart at a level are one node there
    if (turn < 0)
      for (auto& e : edges)
        for (int v : {e.a, e.b}) {
          const auto [p, q] = beside(e, v);
          if (p == q) continue;
          const auto& surf = traces[S(e.trace)].surf;
          for (size_t k = 0; k < copy[S(p)].level.size(); ++k) {
            const int a = copy[S(p)].node[k], b = copy[S(q)].node[k];
            if (find(a) == find(b) || norm(pos[S(a)] - pos[S(b)]) > 1e-6) continue;
            if (surf.extent(pos[S(a)]) >= 1 - 1e-9) parent[S(std::max(find(a), find(b)))] = std::min(find(a), find(b));
          }
        }
    std::vector<int> index(pos.size(), -1);
    for (size_t n = 0; n < pos.size(); ++n)
      if (find(static_cast<int>(n)) == static_cast<int>(n)) {
        index[n] = static_cast<int>(mesh.nodes.size());
        mesh.nodes.push_back(pos[n]);
      }
    for (auto& c : copy)
      for (int& n : c.node) n = index[S(find(n))];
  }
  std::map<std::pair<int, int>, std::array<int, 2>> sides;  // edge of a trace -> triangle in the footwall, in the hanging wall
  /// The copies of corner v in the footwall and in the hanging wall of an edge.
  std::pair<int, int> beside(const Edge& e, int v) const {
    const auto& s = sides.at(std::minmax(e.a, e.b));
    return {use[S(s[0])][S(index_of(tri[S(s[0])], v))], use[S(s[1])][S(index_of(tri[S(s[1])], v))]};
  }
  void find_sides() {
    std::map<std::pair<int, int>, int> trace;
    for (auto& e : edges) trace[std::minmax(e.a, e.b)] = e.trace;
    for (size_t k = 0; k < tri.size(); ++k)
      for (size_t e = 0; e < 3; ++e) {
        const auto key = std::minmax(tri[k][e], tri[k][(e + 1) % 3]);
        const auto it = trace.find(key);
        if (it == trace.end()) continue;
        auto& s = sides.emplace(key, std::array<int, 2>{-1, -1}).first->second;
        s[traces[S(it->second)].surf.distance(middle(static_cast<int>(k), ref)) > 0] = static_cast<int>(k);
      }
    for (auto& [e, s] : sides)
      if (s[0] < 0 || s[1] < 0) throw Error(ErrorCode::Internal, "an edge of a fault trace has no triangle on one side, at " + place(at(e.first, ref)));
  }

  int add(CellType t, std::initializer_list<int> n, int unit) {
    mesh.add_cell(t, n, unit);
    const size_t c = mesh.cells() - 1;
    if (cell_volume(mesh, c) < 0) {
      int* k = mesh.cell_nodes.data() + mesh.start[c];
      if (t == CellType::Tetrahedron) std::swap(k[2], k[3]);
      else if (t == CellType::Pyramid) std::swap(k[1], k[3]);
      else for (int j = 0; j < 3; ++j) std::swap(k[j], k[j + 3]);
    }
    return static_cast<int>(c);
  }
  /// The cells between two levels of a triangle; a corner whose two levels are one node closes the prism.
  void prism(const std::array<int, 3>& u, const std::array<int, 3>& l, int unit) {
    std::vector<size_t> open;
    for (size_t k = 0; k < 3; ++k)
      if (u[k] != l[k]) open.push_back(k);
    if (open.empty()) return;
    if (open.size() == 1) {
      const size_t k = open[0];
      add(CellType::Tetrahedron, {l[(k + 1) % 3], l[(k + 2) % 3], l[k], u[k]}, unit);
      return;
    }
    if (open.size() == 2) {
      const size_t a = 3 - open[0] - open[1], b = (a + 1) % 3, c = (a + 2) % 3;
      if (!opt.split_prisms) { add(CellType::Pyramid, {l[b], l[c], u[c], u[b], u[a]}, unit); return; }
      const int m = std::min({l[b], l[c], u[c], u[b]});
      if (m == l[b] || m == u[c]) { add(CellType::Tetrahedron, {l[b], l[c], u[c], u[a]}, unit); add(CellType::Tetrahedron, {l[b], u[c], u[b], u[a]}, unit); }
      else { add(CellType::Tetrahedron, {l[c], u[c], u[b], u[a]}, unit); add(CellType::Tetrahedron, {l[c], u[b], l[b], u[a]}, unit); }
      return;
    }
    if (!opt.split_prisms) { add(CellType::Prism, {l[0], l[1], l[2], u[0], u[1], u[2]}, unit); return; }
    // three tetrahedra; every side is cut through its lowest node, so neighbours agree
    std::array<int, 6> v{l[0], l[1], l[2], u[0], u[1], u[2]}, w{};
    const size_t m = static_cast<size_t>(std::min_element(v.begin(), v.end()) - v.begin()), r = m % 3, flip = m / 3 * 3;
    for (size_t k = 0; k < 3; ++k) {
      w[k] = v[(r + k) % 3 + flip];
      w[k + 3] = v[(r + k) % 3 + 3 - flip];
    }
    if (std::min(w[1], w[5]) < std::min(w[2], w[4])) {
      add(CellType::Tetrahedron, {w[0], w[1], w[2], w[5]}, unit);
      add(CellType::Tetrahedron, {w[0], w[1], w[5], w[4]}, unit);
    } else {
      add(CellType::Tetrahedron, {w[0], w[1], w[2], w[4]}, unit);
      add(CellType::Tetrahedron, {w[0], w[4], w[2], w[5]}, unit);
    }
    add(CellType::Tetrahedron, {w[0], w[4], w[5], w[3]}, unit);
  }
  void wall(std::array<int, 4> n, int fault, int side) {
    std::vector<int> c;
    for (int k : n)
      if (k >= 0 && std::find(c.begin(), c.end(), k) == c.end()) c.push_back(k);
    if (c.size() < 3) return;
    if (c.size() == 4 && opt.split_prisms) {
      const size_t m = static_cast<size_t>(std::min_element(c.begin(), c.end()) - c.begin());
      wall({c[m], c[(m + 1) % 4], c[(m + 2) % 4], -1}, fault, side);
      wall({c[m], c[(m + 2) % 4], c[(m + 3) % 4], -1}, fault, side);
      return;
    }
    WallFace w{fault, side, {c[0], c[1], c[2], c.size() == 4 ? c[3] : -1}, -1};
    mesh.walls.push_back(w);
  }
  void make_cells() {
    for (auto& u : info.units) mesh.unit_names.push_back(u.name);
    for (auto& f : info.faults) mesh.fault_names.push_back(f.name);
    for (size_t k = 0; k < tri.size(); ++k) {
      const bool under = below[k][0] >= 0;
      auto stack = [&](const std::array<int, 3>& c, const std::vector<Layer>& l, size_t first, const std::array<size_t, 3>& skip) {
        for (size_t j = first; j < l.size(); ++j) {
          std::array<int, 3> u{}, d{};
          for (size_t e = 0; e < 3; ++e) {
            u[e] = copy[S(c[e])].node[j - skip[e]];
            d[e] = copy[S(c[e])].node[j - skip[e] + 1];
          }
          prism(u, d, l[j].unit);
        }
      };
      stack(use[k], under ? layers_above : layers, 0, {0, 0, 0});
      if (!under) continue;
      std::array<size_t, 3> skip{};
      std::array<int, 4> hang{-1, -1, -1, -1}, foot{-1, -1, -1, -1};
      for (size_t e = 0; e < 3; ++e) {
        const Copy& b = copy[S(below[k][e])];
        skip[e] = b.from > top ? turn_level : 0;
        foot[e] = b.node[turn_level - skip[e]];
        hang[e] = copy[S(use[k][e])].node.back();
      }
      stack(below[k], layers, turn_level, skip);
      wall(foot, traces[S(turn)].surf.fault(), 0);
      wall(hang, traces[S(turn)].surf.fault(), 1);
    }
    for (auto& e : edges) {
      const auto [af, ah] = beside(e, e.a);
      const auto [bf, bh] = beside(e, e.b);
      const int f = traces[S(e.trace)].surf.fault();
      auto faces = [&](int a, int b, size_t n) {
        std::vector<std::array<int, 4>> r;
        for (size_t k = 0; k < n; ++k)
          r.push_back({copy[S(a)].node[k], copy[S(b)].node[k], copy[S(b)].node[k + 1], copy[S(a)].node[k + 1]});
        return r;
      };
      auto key = [](std::array<int, 4> n) { std::sort(n.begin(), n.end()); return n; };
      const auto F = faces(af, bf, turn >= 0 ? turn_level : layers.size()), H = faces(ah, bh, turn >= 0 ? layers_above.size() : layers.size());
      std::set<std::array<int, 4>> kf, kh;
      for (auto& n : F) kf.insert(key(n));
      for (auto& n : H) kh.insert(key(n));
      for (auto& n : F)
        if (!kh.count(key(n))) wall(n, f, 0);
      for (auto& n : H)
        if (!kf.count(key(n))) wall(n, f, 1);
    }
    // nodes that no cell uses are left out
    std::vector<int> index(mesh.nodes.size(), -1);
    for (int n : mesh.cell_nodes) index[S(n)] = 0;
    size_t kept = 0;
    for (size_t n = 0; n < mesh.nodes.size(); ++n)
      if (index[n] == 0) { index[n] = static_cast<int>(kept); mesh.nodes[kept++] = Vec3(mesh.nodes[n]); }
    mesh.nodes.resize(kept);
    for (int& n : mesh.cell_nodes) n = index[S(n)];
    const auto all = all_cell_faces(mesh);
    for (auto& w : mesh.walls) {
      for (int& n : w.node)
        if (n >= 0) n = index[S(n)];
      auto k = w.node;
      std::sort(k.begin(), k.end());
      const auto it = std::lower_bound(all.begin(), all.end(), k, [](const CellFace& a, const std::array<int, 4>& b) { return a.key < b; });
      if (it == all.end() || it->key != k) throw Error(ErrorCode::Internal, "a wall face belongs to no cell, at " + place(mesh.nodes[S(w.node[0])]));
      w.cell = it->cell;
    }
    std::stable_sort(mesh.walls.begin(), mesh.walls.end(), [](const WallFace& a, const WallFace& b) { return a.fault != b.fault ? a.fault < b.fault : a.wall < b.wall; });
  }

  MeshResult run() {
    find_range();
    make_map();
    make_pillars();
    make_copies();
    find_horizons();
    make_layers();
    if (!edges.empty()) find_sides();
    make_nodes();
    make_cells();
    MeshResult r;
    r.mesh = std::move(mesh);
    r.mesher = "layered";
    r.min_map_angle = smallest;
    return r;
  }
};
}  // namespace

MeshResult layered_mesh(const Model& m, const MesherOptions& o) {
  Generator g(m, o);
  return g.run();
}

}  // namespace stratonix::repr
