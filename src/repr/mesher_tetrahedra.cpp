// Generator B: cut tetrahedra with clean faults (STX-TN-19 section 5.3).
//
// The block is filled with regular tetrahedra, smaller near faults and wells (bisection after Maubach 1995).
// Each fault cuts them and its two walls are opened before the next, older fault cuts each side on its own.
// Then every horizon cuts each block on its own. Corners close to a surface are moved onto it first. At the
// end poor cells are improved by moving corners along the surfaces they lie on, by swapping faces and edges,
// and by removing short edges.
#include <algorithm>
#include <bitset>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>

#include "mesher_internal.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/roots.hpp"
#include "stratonix/core/util.hpp"

namespace stratonix::repr {
namespace {
using std::size_t;
size_t S(int i) { return static_cast<size_t>(i); }
constexpr int kSides = 6;                // x0 x1 y0 y1 base top
using Surfaces = std::bitset<256>;       // the sides, the faults, the horizons, and two planes through every well
using Tet = std::array<int, 4>;
constexpr double kInside = 1e-6;         // m: surfaces are looked at from this far inside the rock

std::string place(const Vec3& p) { return "x = " + fmt_fixed(p.x, 0) + " m, y = " + fmt_fixed(p.y, 0) + " m, depth " + fmt_fixed(-p.z, 0) + " m"; }
double volume6(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) { return dot(cross(b - a, c - a), d - a); }
/// 1 - cos of the smallest angle between two faces; -1 for a cell without positive volume.
double shape(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
  if (!(volume6(a, b, c, d) > 0)) return -1;
  const Vec3 n[4] = {normalized(cross(c - b, d - b)), normalized(cross(d - a, c - a)), normalized(cross(b - a, d - a)), normalized(cross(c - a, b - a))};
  double m = -1;
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j) m = std::max(m, -dot(n[i], n[j]));
  return 1 - m;
}
double of_angle(double degrees) { return 1 - std::cos(deg2rad(degrees)); }

struct Cutter {
  const Model& model;
  const MesherOptions& opt;
  const ModelInfo& info;
  size_t nf, nh;
  double lo[3], hi[3];
  double stretch = 1;                    // the cells are regular in coordinates with z multiplied by this
  std::vector<FaultSurfacePoints> fault;
  /// Upright planes through the lines where a fault bends sharply: with corners on them, the straight edges of the
  /// cells follow the fault on both sides of the bend.
  struct Guide { Vec3 across; double at = 0, height = 0; Surfaces of; };
  std::vector<Guide> guides;

  std::vector<Vec3> x;                   // corners, z stretched
  std::vector<Surfaces> on;              // the surfaces a corner lies on
  std::vector<char> fixed;               // corners that stay: the edge of open faults
  std::vector<std::vector<int>> around;  // cells at a corner
  std::vector<Tet> t;
  std::vector<char> live;
  std::vector<int> unit;                 // per cell
  std::vector<int> opened;               // the faults that were cut
  std::vector<char> is_open;

  Cutter(const Model& m, const MesherOptions& o) : model(m), opt(o), info(m.info()), nf(m.info().faults.size()), nh(m.info().horizons.size()) {
    const auto& d = info.domain;
    lo[0] = d.x0 - o.sides; hi[0] = d.x0 + d.sx + o.sides;
    lo[1] = d.y0 - o.sides; hi[1] = d.y0 + d.sy + o.sides;
    lo[2] = d.z_base - o.below; hi[2] = d.z_top;
    if (!(o.size_fault > 0) || !(o.size_far > 0) || !(o.layer_default > 0)) throw Error(ErrorCode::InvalidArgument, "a mesh needs the cell sizes and the thickest layer");
    if (surfaces() > on_limit()) throw Error(ErrorCode::Build, "cut tetrahedra: too many faults, horizons and wells");
    double thin = o.layer_default;
    for (double v : o.layer_unit)
      if (v > 0) thin = std::min(thin, v);
    stretch = std::max(1.0, o.size_fault / thin);
    lo[2] *= stretch;
    hi[2] *= stretch;
    for (size_t f = 0; f < nf; ++f) fault.emplace_back(m, static_cast<int>(f));
    is_open.assign(nf, 0);
  }
  static size_t on_limit() { return Surfaces{}.size(); }
  [[noreturn]] void refuse(const std::string& why) const { throw Error(ErrorCode::Build, "cut tetrahedra: " + why); }
  Vec3 real(const Vec3& p) const { return {p.x, p.y, p.z / stretch}; }
  double side(size_t g) const { return g % 2 ? hi[g / 2] : lo[g / 2]; }
  size_t horizon(size_t h) const { return kSides + nf + h; }
  size_t well(size_t w) const { return kSides + nf + nh + 2 * w; }  // x of the well, then y
  size_t guide(size_t k) const { return well(opt.well_points.size()) + k; }
  size_t surfaces() const { return guide(guides.size()); }

  // ---- values of the surfaces -------------------------------------------------------------------------
  /// Of fault f at p, looked at from just inside the rock towards `in`.
  double fault_value(size_t f, const Vec3& p, const Vec3& in, double from = kInside) const {
    const Vec3 a = real(p), b = real(in);
    return fault[f].level(a, normalized(b - a), std::max(kInside, std::min(from, 0.25 * norm(b - a))));
  }
  /// Of the top of everything below horizon h: negative where the rock belongs to a unit below it.
  double horizon_value(size_t h, const Vec3& p, const Vec3& in, bool at_fault) const {
    const Vec3 a = real(p), b = real(in), q = a + normalized(b - a) * kInside;
    double v = 1e300;
    if (at_fault) {
      const BlockCode code = model.block_at(b);
      for (size_t k = h; k < nh; ++k) {
        double s;
        model.scalar_in_block({&q, 1}, code, static_cast<int>(k), {&s, 1});
        v = std::min(v, s);
      }
      return v;
    }
    thread_local EvalResult e;
    model.evaluate({&q, 1}, kEvalScalars, e);
    for (size_t k = h; k < nh; ++k) v = std::min(v, e.s(k, 0));
    return v;
  }
  bool at_fault(const Surfaces& s) const {
    for (size_t f = 0; f < nf; ++f)
      if (s[kSides + f]) return true;
    return false;
  }
  /// `from`: how far inside the rock faults are looked at.
  double value(size_t g, const Vec3& p, const Vec3& in, const Surfaces& s, double from = kInside) const {
    if (g < kSides) {
      const double c = g < 2 ? p.x : g < 4 ? p.y : p.z;
      return c - side(g);
    }
    if (g < kSides + nf) return fault_value(g - kSides, p, in, from);
    if (g >= guide(0)) return dot(p, guides[g - guide(0)].across) - guides[g - guide(0)].at;
    if (g >= well(0)) {
      const auto& w = opt.well_points[(g - well(0)) / 2];
      return (g - well(0)) % 2 ? p.y - w[1] : p.x - w[0];
    }
    return horizon_value(g - kSides - nf, p, in, at_fault(s));
  }
  Vec3 slope(size_t g, const Vec3& p, const Vec3& in, const Surfaces& s, double from = kInside) const {
    if (g < kSides) return {g < 2 ? 1.0 : 0.0, g / 2 == 1 ? 1.0 : 0.0, g / 2 == 2 ? 1.0 : 0.0};
    if (g >= guide(0)) return guides[g - guide(0)].across;
    if (g >= well(0)) return (g - well(0)) % 2 ? Vec3{0, 1, 0} : Vec3{1, 0, 0};
    const double e = from > kInside ? 0.005 : 0.05;
    const Vec3 d[3] = {{e, 0, 0}, {0, e, 0}, {0, 0, e}};
    double c[3];
    for (int k = 0; k < 3; ++k) c[k] = (value(g, p + d[k], in + d[k], s, from) - value(g, p - d[k], in - d[k], s, from)) / (2 * e);
    return {c[0], c[1], c[2]};
  }
  /// Moves p onto all surfaces of s by the shortest way; false when that fails.
  bool project(Vec3& p, const Surfaces& s, const Vec3& in) const {
    std::vector<size_t> list;
    for (size_t g = 0; g < surfaces(); ++g)
      if (s[g]) list.push_back(g);
    if (list.empty()) return true;
    const size_t n = list.size();
    if (n > 6) return false;
    // Where two faults meet, the older one jumps across the younger one. On the way there both are looked at from
    // well inside the block.
    size_t faults = 0;
    for (size_t g : list) faults += g >= kSides && g < kSides + nf;
    Vec3 q = p;
    double from = faults > 1 ? 1.0 : kInside;
    for (int it = 0; it < 30; ++it) {
      double r[6], worst = 0;
      for (size_t i = 0; i < n; ++i) {
        r[i] = value(list[i], q, in, s, from);
        worst = std::max(worst, std::fabs(r[i]));
      }
      if (faults > 1 && from > kInside && worst < 0.01 * from) {
        from = std::max(kInside, 0.02 * from);
        continue;
      }
      if (worst <= (at_fault(s) ? 1e-9 : 1e-7)) {
        for (size_t g : list) {  // sides and wells exactly
          double* c[3] = {&q.x, &q.y, &q.z};
          if (g < kSides) *c[g / 2] = side(g);
          else if (g >= well(0) && g < guide(0)) *c[(g - well(0)) % 2] = opt.well_points[(g - well(0)) / 2][(g - well(0)) % 2];
        }
        // Beyond a younger fault an older one lies elsewhere: stay in the block.
        if (nf > 1 || at_fault(s)) {
          const Vec3 a = real(q), b = real(in);
          BlockCode other = model.block_at(a + normalized(b - a) * kInside) ^ model.block_at(b);
          for (size_t f = 0; f < nf && other; ++f)  // a fault keeps nothing apart before it cuts, nor outside its tip line; on a fault, rounding decides the side
            if ((other >> f & 1U) && (s[kSides + f] || !is_open[f] || fault[f].extent(a) >= 1)) other &= ~(BlockCode(1) << f);
          if (other) return false;
        }
        p = q;
        return true;
      }
      Vec3 g[6];
      for (size_t i = 0; i < n; ++i) g[i] = slope(list[i], q, in, s, faults > 1 ? 0.5 : kInside);
      // least squares of the smallest move: J J^T w = r (surfaces that touch each other are damped)
      double A[6][7];
      for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) A[i][j] = dot(g[i], g[j]) + (i == j ? 1e-12 * (1 + dot(g[i], g[i])) : 0);
        A[i][n] = r[i];
      }
      for (size_t k = 0; k < n; ++k) {
        size_t m = k;
        for (size_t i = k + 1; i < n; ++i)
          if (std::fabs(A[i][k]) > std::fabs(A[m][k])) m = i;
        if (std::fabs(A[m][k]) < 1e-14) return false;
        for (size_t j = 0; j <= n; ++j) std::swap(A[k][j], A[m][j]);
        for (size_t i = 0; i < n; ++i) {
          if (i == k) continue;
          const double w = A[i][k] / A[k][k];
          for (size_t j = k; j <= n; ++j) A[i][j] -= w * A[k][j];
        }
      }
      Vec3 step;
      for (size_t i = 0; i < n; ++i) step += g[i] * (A[i][n] / A[i][i]);
      if (!std::isfinite(norm(step))) return false;
      // folded surfaces have kinks, where whole steps can jump to and fro
      double w = 1;
      for (int half = 0; half < 5; ++half, w *= 0.5) {
        double next = 0;
        for (size_t i = 0; i < n; ++i) next = std::max(next, std::fabs(value(list[i], q - step * w, in, s, from)));
        if (next < worst || half == 4) break;
      }
      q = q - step * w;
    }
    return false;
  }

  /// The same, but where that fails the planes through bends are given up: a horizon can meet a fault in its bend.
  bool onto(Vec3& p, Surfaces& s, const Vec3& in) const {
    if (project(p, s, in)) return true;
    bool meets = false;
    for (size_t h = 0; h < nh; ++h) meets = meets || s[horizon(h)];
    if (!meets || !at_fault(s)) return false;
    Surfaces less = s;
    for (size_t g = guide(0); g < surfaces(); ++g) less.reset(g);
    if (less == s || !project(p, less, in)) return false;
    s = less;
    return true;
  }

  // ---- cells ------------------------------------------------------------------------------------------
  int add_corner(const Vec3& p, const Surfaces& s) {
    x.push_back(p);
    on.push_back(s);
    fixed.push_back(0);
    around.emplace_back();
    return static_cast<int>(x.size()) - 1;
  }
  int add_cell(const Tet& n, int u) {
    const int k = static_cast<int>(t.size());
    t.push_back(n);
    live.push_back(1);
    unit.push_back(u);
    for (int v : n) around[S(v)].push_back(k);
    return k;
  }
  void remove(int k) {
    live[S(k)] = 0;
    for (int v : t[S(k)]) {
      auto& a = around[S(v)];
      a.erase(std::find(a.begin(), a.end(), k));
    }
  }
  bool has(int k, int v) const { return std::find(t[S(k)].begin(), t[S(k)].end(), v) != t[S(k)].end(); }
  std::vector<int> cells_at(int a, int b) const {
    std::vector<int> r;
    for (int k : around[S(a)])
      if (has(k, b)) r.push_back(k);
    return r;
  }
  Vec3 centre(int k) const { return (x[S(t[S(k)][0])] + x[S(t[S(k)][1])] + x[S(t[S(k)][2])] + x[S(t[S(k)][3])]) / 4.0; }
  double quality(int k) const { return shape(x[S(t[S(k)][0])], x[S(t[S(k)][1])], x[S(t[S(k)][2])], x[S(t[S(k)][3])]); }
  /// A point inside cell k on its side of the faults of s: its middle, or where a curved fault leaves that beyond it, a
  /// point close to the corner furthest from the fault. Returns the least distance from the faults.
  double middle(int k, const Surfaces& s, Vec3& p) const {
    p = centre(k);
    double size = 0;
    for (int v : t[S(k)]) size = std::max(size, norm(x[S(v)] - p));
    auto least = [&](const Vec3& q, Vec3* from) {  // negative on the wrong side
      double w = 1e300;
      for (size_t f = 0; f < nf; ++f) {
        if (!s[kSides + f]) continue;
        const double d = fault[f].distance(real(q));
        double r = std::fabs(d);
        if (r < 0.05 * size) {
          double far = 0;
          for (int v : t[S(k)]) {
            if (on[S(v)][kSides + f]) continue;
            const double e = fault[f].distance(real(x[S(v)] + normalized(p - x[S(v)]) * kInside));
            if (std::fabs(e) > std::max(1e-5, std::fabs(far))) { far = e; if (from) *from = x[S(v)]; }
          }
          if (far != 0 && (far > 0) != (d > 0)) return -r;
        }
        w = std::min(w, r);
      }
      return w;
    };
    Vec3 corner = p;
    const Vec3 c = p;
    double w = least(p, &corner);
    if (w >= 0) return w;
    for (double u : {0.5, 0.25, 0.1, 0.03, 0.01, 0.003}) {
      const Vec3 q = corner + (c - corner) * u;
      const double r = least(q, nullptr);
      if (r > 0) { p = q; return r; }
    }
    return 0;
  }
  /// A point in the rock that these cells fill: the middle of the largest one. Beside a fault, the middle that is
  /// furthest from it: where the fault bends, the middle of a thin cell can lie beyond it.
  Vec3 inside(const std::vector<int>& cells, const Surfaces& s) const {
    Vec3 p;
    double most = -1;
    if (!at_fault(s)) {
      for (int k : cells) {
        const auto& n = t[S(k)];
        const double w = volume6(x[S(n[0])], x[S(n[1])], x[S(n[2])], x[S(n[3])]);
        if (w > most * (1 + 1e-9)) { most = w; p = centre(k); }
      }
      return p;
    }
    std::vector<int> ring = cells, seen = cells;
    for (int round = 0; round < 4 && !ring.empty(); ++round) {
      double size = 0;
      for (int k : ring) {
        Vec3 c;
        const double w = middle(k, s, c);
        if (w > most * (1 + 1e-9)) { most = w; p = c; }
        for (int v : t[S(k)]) size = std::max(size, norm(x[S(v)] - c));
      }
      if (most > 0.01 * size) break;  // flat cells that lie in the fault do not tell: ask the ones behind them
      std::vector<int> next;
      for (int k : ring)
        for (int v : t[S(k)])
          if (const int m = beyond(k, v); m >= 0 && std::find(seen.begin(), seen.end(), m) == seen.end()) { next.push_back(m); seen.push_back(m); }
      ring = std::move(next);
    }
    return p;
  }
  Vec3 inside(int v) const { return around[S(v)].empty() ? x[S(v)] : inside(around[S(v)], on[S(v)]); }
  /// The cell beyond the face of k opposite its corner v, or -1.
  int beyond(int k, int v) const {
    int f[3], n = 0;
    for (int w : t[S(k)])
      if (w != v) f[n++] = w;
    for (int m : around[S(f[0])])
      if (m != k && has(m, f[1]) && has(m, f[2])) return m;
    return -1;
  }
  /// The surfaces an edge lies in: both ends lie on it, and so does a face between two sides of it.
  Surfaces edge_surfaces(int a, int b, const std::vector<int>& cells) const {
    const Surfaces both = on[S(a)] & on[S(b)];
    Surfaces r;
    if (both.none()) return r;
    for (int k : cells)
      for (int c : t[S(k)]) {
        if (c == a || c == b) continue;
        const Surfaces s = both & on[S(c)] & ~r;
        if (s.none()) continue;
        int d = -1;
        for (int v : t[S(k)])
          if (v != a && v != b && v != c) d = v;
        const int m = beyond(k, d);
        for (size_t g = 0; g < surfaces(); ++g) {
          if (!s[g]) continue;
          if (g >= well(0)) continue;
          if (g < kSides + nf ? m < 0 : (m >= 0 && unit[S(m)] != unit[S(k)])) r.set(g);
        }
      }
    // an edge of a side of the block lies in it whatever its faces do
    for (size_t g = 0; g < kSides; ++g)
      if (both[g]) r.set(g);
    for (size_t g = well(0); g < surfaces(); ++g)
      if (both[g]) r.set(g);
    return r;
  }
  int split(int a, int b, const Vec3& p, const Surfaces& s, const std::vector<int>& cells) {
    const int v = add_corner(p, s);
    for (int k : cells) {
      Tet p1 = t[S(k)], p2 = p1;
      for (int& c : p1)
        if (c == a) c = v;
      for (int& c : p2)
        if (c == b) c = v;
      const int u = unit[S(k)];
      remove(k);
      add_cell(p1, u);
      add_cell(p2, u);
    }
    return v;
  }

  // ---- regular cells ---------------------------------------------------------------------------------
  std::unordered_map<long long, std::vector<Vec3>> cloud;  // points on faults and wells, by box
  double box = 1;
  long long key(double a, double b, double c) const {
    return static_cast<long long>(std::floor(a / box)) * 73856093LL ^ static_cast<long long>(std::floor(b / box)) * 19349663LL ^ static_cast<long long>(std::floor(c / box)) * 83492791LL;
  }
  /// Places where two faults end on a third one close to each other: finer cells tell their edges apart.
  std::vector<Vec3> narrow;
  double narrow_size = 0;
  double wanted(const Vec3& p) const {
    double w = regular(p);
    for (auto& q : narrow) w = std::min(w, narrow_size + 0.25 * norm(p - q));
    return w;
  }
  double regular(const Vec3& p) const {
    // cells grow by a quarter of the distance from faults and wells
    double d = 1e300;
    const double far = opt.size_far, near = std::min(opt.size_fault, opt.size_well > 0 && !opt.well_points.empty() ? opt.size_well : opt.size_fault);
    const int n = static_cast<int>(std::ceil(4 * (far - near) / box)) + 1;
    for (int r = 0; r <= n && d > (r - 1) * box; ++r)
      for (int i = -r; i <= r; ++i)
        for (int j = -r; j <= r; ++j)
          for (int k = -r; k <= r; ++k) {
            if (std::max({std::abs(i), std::abs(j), std::abs(k)}) != r) continue;
            const auto it = cloud.find(key(p.x + i * box, p.y + j * box, p.z + k * box));
            if (it == cloud.end()) continue;
            for (auto& q : it->second) d = std::min(d, norm(p - q));
          }
    return std::min(far, near + 0.25 * std::max(0.0, d - near));
  }
  void find_narrow(double h) {
    std::map<int, std::vector<std::vector<Vec3>>> edge;  // main fault -> where each fault that ends on it meets it
    for (size_t f = 0; f < nf; ++f) {
      const int main = abutted_fault(model, static_cast<int>(f));
      if (main < 0) continue;
      const auto& F = fault[f];
      const Vec3 mid{0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0};
      const double reach = 0.75 * std::hypot(hi[0] - lo[0], hi[1] - lo[1]), uc = F.along(mid), L = F.info().half_length, a = std::max(-L, uc - reach), b = std::min(L, uc + reach);
      const double top = -hi[2] / stretch, base = -lo[2] / stretch;
      const int nu = std::max(1, static_cast<int>(std::ceil((b - a) / (0.25 * h)))), nd = std::max(8, static_cast<int>(std::ceil((base - top) * stretch / h)));
      std::vector<Vec3> line;
      for (int i = 0; i <= nu && b > a; ++i) {
        std::optional<Vec3> last;
        double before = 0;
        for (int j = 0; j <= nd; ++j) {
          const auto p = F.at(a + (b - a) * i / nu, top + (base - top) * j / nd);
          if (!p) { last.reset(); continue; }
          const double d = fault[S(main)].distance(*p);
          if (last && (d > 0) != (before > 0)) {
            const Vec3 q = *last + (*p - *last) * (before / (before - d));
            if (q.x > lo[0] - h && q.x < hi[0] + h && q.y > lo[1] - h && q.y < hi[1] + h && F.extent(q) < 1) line.push_back({q.x, q.y, q.z * stretch});
          }
          last = p;
          before = d;
        }
      }
      edge[main].push_back(std::move(line));
    }
    narrow_size = 0.25 * h;
    // bends of one fault that follow each other closely
    for (auto& g : guides)
      for (auto& o : guides) {
        if (&g == &o || (g.of & o.of).none() || std::fabs(g.at - o.at) > 0.5 * h || std::fabs(g.height - o.height) > 0.5 * h) continue;
        const Vec3 along{-g.across.y, g.across.x, 0}, mid{0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0};
        const double reach = 0.5 * std::hypot(hi[0] - lo[0], hi[1] - lo[1]);
        for (double l = -reach; l <= reach; l += 0.25 * h) {
          const Vec3 p = mid + g.across * (g.at - dot(mid, g.across)) + along * l;
          if (p.x >= lo[0] && p.x <= hi[0] && p.y >= lo[1] && p.y <= hi[1]) narrow.push_back({p.x, p.y, g.height * stretch});
        }
        break;
      }
    for (auto& [main, lines] : edge)
      for (size_t i = 0; i < lines.size(); ++i)
        for (size_t j = i + 1; j < lines.size(); ++j)
          for (auto& p : lines[i])
            for (auto& q : lines[j])
              if (norm(p - q) < 0.5 * h) { narrow.push_back(p); break; }
  }
  /// Finds the bends of the faults in a section across them, and cuts the cells along each of them.
  void find_guides(double h) {
    const Vec3 mid{0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0};
    const double reach = 0.5 * std::hypot(hi[0] - lo[0], hi[1] - lo[1]), dx = h / 40;
    for (auto& F : fault) {
      if (F.info().profile.empty()) continue;
      const int n = static_cast<int>(2 * reach / dx), nz = std::max(20, static_cast<int>((hi[2] - lo[2]) / stretch / (h / 4)));
      std::vector<std::vector<double>> z(S(n + 1));  // heights of the fault above each point of the section
      parallel_for(z.size(), 8, [&](size_t a, size_t b) {
        for (size_t i = a; i < b; ++i) {
          const Vec3 o = mid + F.across() * (-reach + static_cast<double>(i) * dx);
          if (o.x < lo[0] || o.x > hi[0] || o.y < lo[1] || o.y > hi[1]) continue;
          auto f = [&](double v) { return F.distance({o.x, o.y, v}); };
          double last = lo[2] / stretch, fl = f(last);
          for (int k = 1; k <= nz; ++k) {
            const double v = (lo[2] + (hi[2] - lo[2]) * k / nz) / stretch, fv = f(v);
            if ((fv > 0) != (fl > 0)) {
              double p = last, q = v;
              for (int it = 0; it < 50; ++it) { const double m = 0.5 * (p + q); ((f(m) > 0) == (fl > 0) ? p : q) = m; }
              const Vec3 at{o.x, o.y, 0.5 * (p + q)};
              if (F.extent(at) < 1) z[i].push_back(at.z);
            }
            last = v;
            fl = fv;
          }
        }
      });
      // follow each branch: a bend lies where the lines through the points on its two sides meet
      auto near = [&](size_t i, double v) { double best = kNaN; for (double w : z[i]) if (!(std::fabs(w - v) >= std::fabs(best - v))) best = w; return best; };
      for (size_t i = 3; i + 3 < z.size(); ++i)
        for (double v : z[i]) {
          const double l1 = near(i - 1, v), r1 = near(i + 1, v);
          if (!(std::fabs(l1 - v) < 2 * dx) || !(std::fabs(r1 - v) < 2 * dx)) continue;
          const double l2 = near(i - 2, l1), l3 = near(i - 3, l2), r2 = near(i + 2, r1), r3 = near(i + 3, r2);
          const double left = (l2 - l3) / dx, right = (r3 - r2) / dx;
          if (!(std::fabs(l2 - l1) < 2 * dx && std::fabs(l3 - l2) < 2 * dx && std::fabs(r2 - r1) < 2 * dx && std::fabs(r3 - r2) < 2 * dx)) continue;
          if (std::fabs(std::atan(right) - std::atan(left)) < deg2rad(5)) continue;
          const double u = ((r2 - right * 2 * dx) - (l2 + left * 2 * dx)) / (left - right);  // from point i
          if (std::fabs(u) > 0.5 * dx + 1e-9) continue;
          double at = dot(mid, F.across()) - reach + static_cast<double>(i) * dx + u;
          // Other bends within these points make false ones: look again from close by.
          const double e = 0.02 * dx;
          auto height = [&](double to) {
            const Vec3 o = mid + F.across() * (to - dot(mid, F.across()));
            double best = kNaN, last = v - 2 * dx, fl = F.distance({o.x, o.y, last});
            for (int c = 1; c <= 40; ++c) {
              const double w = v - 2 * dx + 4 * dx * c / 40, fw = F.distance({o.x, o.y, w});
              if ((fw > 0) != (fl > 0)) {
                double p = last, q = w;
                for (int it = 0; it < 50; ++it) { const double m = 0.5 * (p + q); ((F.distance({o.x, o.y, m}) > 0) == (fl > 0) ? p : q) = m; }
                if (!(std::fabs(0.5 * (p + q) - v) >= std::fabs(best - v))) best = 0.5 * (p + q);
              }
              last = w;
              fl = fw;
            }
            return best;
          };
          const double a1 = height(at - e), a2 = height(at - 3 * e), b1 = height(at + e), b2 = height(at + 3 * e);
          const double sa = (a1 - a2) / (2 * e), sb = (b2 - b1) / (2 * e);
          if (!(std::fabs(std::atan(sa) - std::atan(sb)) > deg2rad(5))) continue;
          const double shift = ((b1 - sb * e) - (a1 + sa * e)) / (sa - sb);
          if (!(std::fabs(shift) < e)) continue;
          at += shift;
          const size_t self = kSides + static_cast<size_t>(&F - fault.data());
          bool known = false;
          for (auto& g : guides) {
            if (norm(cross(g.across, F.across())) > 1e-6 || std::fabs(g.height - v) > 0.25 * h) continue;
            const double off = std::fabs(g.at * dot(g.across, F.across()) - at);
            if (off < 1e-4) { g.of.set(self); known = true; }  // faults can share a bend
            known = known || (g.of[self] && off < 0.03 * h);
          }
          if (!known) { guides.push_back({F.across(), at, v, {}}); guides.back().of.set(self); }
        }
    }
    if (surfaces() > on_limit()) refuse("too many faults, horizons, wells and bends");
  }
  void fill() {
    const double h = opt.size_fault;
    box = std::max(h, 0.5 * opt.size_far);
    auto put = [&](const Vec3& p) { cloud[key(p.x, p.y, p.z)].push_back(p); };
    for (auto& f : fault) {
      const Vec3 mid{0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0};
      const double reach = 0.75 * std::hypot(hi[0] - lo[0], hi[1] - lo[1]), uc = f.along(mid), off = std::fabs(dot(mid - f.info().ref_point, f.across()));
      const double L = f.info().half_length, a = std::max(-L, uc - reach - off), b = std::min(L, uc + reach + off);
      const double top = -hi[2] / stretch, base = -lo[2] / stretch;
      const int nu = std::max(1, static_cast<int>(std::ceil((b - a) / h))), nd = std::max(1, static_cast<int>(std::ceil((base - top) * stretch / h)));
      for (int i = 0; i <= nu && b > a; ++i)
        for (int j = 0; j <= nd; ++j) {
          const auto p = f.at(a + (b - a) * i / nu, top + (base - top) * j / nd);
          if (p && p->x > lo[0] - h && p->x < hi[0] + h && p->y > lo[1] - h && p->y < hi[1] + h && f.extent(*p) < 1.05) put({p->x, p->y, p->z * stretch});
        }
    }
    // Parts that lie flat, and folded ones, are not found at a depth: look down from a grid of points instead.
    for (auto& f : fault) {
      if (f.info().profile.empty()) continue;
      const int nx = static_cast<int>(std::ceil((hi[0] - lo[0]) / h)), ny = static_cast<int>(std::ceil((hi[1] - lo[1]) / h)), nz = static_cast<int>(std::ceil((hi[2] - lo[2]) / h));
      std::vector<std::vector<Vec3>> found(S(nx + 1));
      parallel_for(S(nx + 1), 1, [&](size_t a, size_t) {
        for (int j = 0; j <= ny; ++j) {
          double before = 0;
          for (int k = 0; k <= nz; ++k) {
            const Vec3 p{lo[0] + (hi[0] - lo[0]) * static_cast<double>(a) / nx, lo[1] + (hi[1] - lo[1]) * j / ny, lo[2] + (hi[2] - lo[2]) * k / nz};
            const double d = f.distance(real(p));
            if (k > 0 && (d > 0) != (before > 0)) {
              const Vec3 q = p - Vec3{0, 0, (hi[2] - lo[2]) / nz * std::clamp(d / (d - before), 0.0, 1.0)};
              if (f.extent(real(q)) < 1.05) found[a].push_back(q);
            }
            before = d;
          }
        }
      });
      for (auto& l : found)
        for (auto& p : l) put(p);
    }
    for (auto& w : opt.well_points)
      for (double z = lo[2]; z <= hi[2]; z += 0.5 * h) put({w[0], w[1], z});
    find_narrow(h);
    // cubes of the largest size, six tetrahedra each around the same diagonal
    double H = h;
    while (2 * H <= opt.size_far * 1.001) H *= 2;
    int n[3];
    for (int a = 0; a < 3; ++a) n[a] = std::max(1, static_cast<int>(std::ceil((hi[a] - lo[a]) / H - 1e-9)));
    auto id = [&](int i, int j, int k) { return i + (n[0] + 1) * (j + (n[1] + 1) * k); };
    for (int k = 0; k <= n[2]; ++k)
      for (int j = 0; j <= n[1]; ++j)
        for (int i = 0; i <= n[0]; ++i) {
          const int q[3] = {i, j, k};
          double p[3];
          Surfaces s;
          for (int a = 0; a < 3; ++a) {
            p[a] = q[a] == n[a] ? hi[a] : lo[a] + (hi[a] - lo[a]) * q[a] / n[a];
            if (q[a] == 0) s.set(S(2 * a));
            if (q[a] == n[a]) s.set(S(2 * a + 1));
          }
          add_corner({p[0], p[1], p[2]}, s);
        }
    std::vector<int> kind;  // Maubach's tag
    int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    for (int k = 0; k < n[2]; ++k)
      for (int j = 0; j < n[1]; ++j)
        for (int i = 0; i < n[0]; ++i)
          for (auto& p : perm) {
            int q[3] = {i, j, k};
            Tet c;
            c[0] = id(q[0], q[1], q[2]);
            for (size_t m = 0; m < 3; ++m) {
              ++q[p[m]];
              c[m + 1] = id(q[0], q[1], q[2]);
            }
            add_cell(c, 0);
            kind.push_back(3);
          }
    // bisection where cells are larger than wanted
    auto target = [&](int k) { return std::make_pair(t[S(k)][0], t[S(k)][S(kind[S(k)])]); };
    std::vector<int> todo(t.size());
    std::iota(todo.begin(), todo.end(), 0);
    const std::function<void(int)> bisect = [&](int k) {
      const auto e = target(k);
      for (;;) {  // the cells around the edge must be cut there too
        int other = -1;
        for (int m : cells_at(e.first, e.second)) {
          const auto g = target(m);
          if (std::minmax(g.first, g.second) != std::minmax(e.first, e.second)) { other = m; break; }
        }
        if (other < 0) break;
        bisect(other);
      }
      const int v = add_corner((x[S(e.first)] + x[S(e.second)]) * 0.5, on[S(e.first)] & on[S(e.second)]);
      for (int m : cells_at(e.first, e.second)) {
        const Tet c = t[S(m)];
        const size_t g = S(kind[S(m)]);
        Tet a = c, b = c;
        a[g] = v;
        for (size_t i = 0; i < g; ++i) b[i] = c[i + 1];
        b[g] = v;
        remove(m);
        for (auto& q : {a, b}) {
          todo.push_back(add_cell(q, 0));
          kind.push_back(g == 1 ? 3 : static_cast<int>(g) - 1);
        }
      }
    };
    for (size_t i = 0; i < todo.size(); ++i) {
      const int k = todo[i];
      if (!live[S(k)]) continue;
      const auto& c = t[S(k)];
      const double s = std::cbrt(std::fabs(volume6(x[S(c[0])], x[S(c[1])], x[S(c[2])], x[S(c[3])])));
      if (s > 1.3 * wanted(centre(k))) bisect(k);
      if (t.size() > 60000000) refuse("the mesh needs too many cells; use larger sizes");
    }
    for (size_t k = 0; k < t.size(); ++k) {
      auto& c = t[k];
      if (live[k] && volume6(x[S(c[0])], x[S(c[1])], x[S(c[2])], x[S(c[3])]) < 0) std::swap(c[2], c[3]);
    }
    for (size_t w = 0; w < opt.well_points.size(); ++w) pin(w);
    pack();
  }
  /// Moves the nearest column of corners to a well, so that it has corners all the way down.
  void pin(size_t number) {
    const auto& w = opt.well_points[number];
    std::map<double, std::pair<double, int>> best;  // height -> distance, corner
    for (size_t v = 0; v < x.size(); ++v) {
      const double d = std::hypot(x[v].x - w[0], x[v].y - w[1]);
      auto it = best.find(x[v].z);
      if (it == best.end()) best[x[v].z] = {d, static_cast<int>(v)};
      else if (d < it->second.first) it->second = {d, static_cast<int>(v)};
    }
    for (auto& [z, b] : best) {
      const size_t v = S(b.second);
      if (b.first > opt.size_far || on[v][0] || on[v][1] || on[v][2] || on[v][3]) continue;
      const Vec3 old = x[v];
      x[v] = {w[0], w[1], z};
      for (int k : around[v])
        if (quality(k) < of_angle(8)) { x[v] = old; break; }
      if (x[v].x == w[0] && x[v].y == w[1]) { on[v].set(well(number)); on[v].set(well(number) + 1); }
    }
  }
  /// Leaves out what is no longer used; the order stays.
  void pack() {
    std::vector<int> index(x.size(), -1);
    size_t n = 0;
    for (size_t v = 0; v < x.size(); ++v) {
      if (around[v].empty()) continue;
      index[v] = static_cast<int>(n);
      if (n != v) { x[n] = Vec3(x[v]); on[n] = on[v]; fixed[n] = fixed[v]; }
      ++n;
    }
    x.resize(n);
    on.resize(n);
    fixed.resize(n);
    size_t m = 0;
    for (size_t k = 0; k < t.size(); ++k) {
      if (!live[k]) continue;
      Tet c = t[k];
      for (int& v : c) v = index[S(v)];
      t[m] = c;
      unit[m++] = unit[k];
    }
    t.resize(m);
    unit.resize(m);
    live.assign(m, 1);
    around.assign(n, {});
    for (size_t k = 0; k < m; ++k)
      for (int v : t[k]) around[S(v)].push_back(static_cast<int>(k));
  }

  // ---- one surface cuts the cells -------------------------------------------------------------------
  /// `part`: whether the surface is wanted at a point (faults end; horizons do not).
  /// Returns the value at every corner, 0 on the surface.
  std::vector<double> cut(size_t g, const std::function<bool(const Vec3&, const Vec3&)>& part) {
    std::vector<double> d(x.size());
    parallel_for(x.size(), 512, [&](size_t a, size_t b) {
      for (size_t v = a; v < b; ++v) d[v] = value(g, x[v], inside(static_cast<int>(v)), on[v]);
    });
    // corners close to the surface move onto it, the closest first, unless that spoils a cell
    std::vector<std::pair<double, int>> close;
    for (size_t v = 0; v < x.size(); ++v) {
      double l = 1e300;
      bool cross = d[v] == 0;
      for (int k : around[v])
        for (int w : t[S(k)])
          if (w != static_cast<int>(v)) {
            l = std::min(l, norm(x[S(w)] - x[v]));
            cross = cross || (d[S(w)] > 0) != (d[v] > 0);
          }
      if (cross && std::fabs(d[v]) < 0.6 * l) close.push_back({std::fabs(d[v]), static_cast<int>(v)});
    }
    std::sort(close.begin(), close.end());
    for (auto& [w, v] : close) {
      const size_t i = S(v);
      const Vec3 in = inside(v), old = x[i];
      Surfaces s = on[i];
      s.set(g);
      Vec3 p = old;
      if (!onto(p, s, in) || !part(p, in)) continue;
      double l = 1e300, before = 1e300, after = 1e300;
      for (int k : around[i]) {
        before = std::min(before, quality(k));
        for (int q : t[S(k)])
          if (q != v) l = std::min(l, norm(x[S(q)] - old));
      }
      if (norm(p - old) > 0.35 * l) continue;
      if (fixed[i]) {  // the edge of an open fault may move along the fault, but not inside its tip line
        bool outside = true;
        for (size_t f = 0; f < nf; ++f)
          if (on[i][kSides + f]) outside = outside && fault[f].extent(real(p) + normalized(real(in) - real(p)) * kInside) >= 1 - 1e-9;
        if (!outside) continue;
      }
      const Surfaces bends = across_bends(around[i]);
      x[i] = p;
      for (int k : around[i]) after = std::min(after, quality(k));
      if (after > 0 && (across_bends(around[i]) & ~bends).any()) after = 0;
      if (after < std::min(0.7 * before, of_angle(12)) || after <= 0) { x[i] = old; continue; }
      on[i] = s;
      d[i] = 0;
    }
    for (size_t v = 0; v < x.size(); ++v)
      if (std::fabs(d[v]) <= 1e-7) {  // it was there already
        if (!on[v][g] && part(x[v], inside(static_cast<int>(v)))) on[v].set(g);
        d[v] = 0;
      }
    // edges with one end on each side get a corner where they meet the surface
    std::vector<std::pair<int, int>> edges;
    for (size_t k = 0; k < t.size(); ++k)
      if (live[k])
        for (size_t i = 0; i < 4; ++i)
          for (size_t j = i + 1; j < 4; ++j)
            if (d[S(t[k][i])] * d[S(t[k][j])] < 0) edges.push_back(std::minmax(t[k][i], t[k][j]));
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    for (auto [a, b] : edges) {
      const auto cells = cells_at(a, b);
      if (cells.empty()) continue;
      const Surfaces s = edge_surfaces(a, b, cells);
      const Vec3 in = at_fault(s) ? inside(cells, s) : (x[S(a)] + x[S(b)]) * 0.5;
      const Vec3 A = x[S(a)], B = x[S(b)];
      auto f = [&](double w) { return value(g, A + (B - A) * w, in, s); };
      double w = d[S(a)] / (d[S(a)] - d[S(b)]);
      const double fa = f(1e-9), fb = f(1 - 1e-9);
      if ((fa > 0) != (fb > 0)) w = illinois(f, 1e-9, 1 - 1e-9, fa, fb, 1e-13);
      Vec3 p = A + (B - A) * std::clamp(w, 1e-6, 1 - 1e-6);
      if (!part(p, in)) continue;
      Surfaces all = s;
      all.set(g);
      Vec3 q = p;
      Surfaces less = all;
      if (onto(q, less, in) && norm(q - p) < 0.2 * norm(B - A)) {
        bool good = true;  // for curved surfaces the corner leaves the straight edge
        for (int k : cells) {
          Tet c1 = t[S(k)], c2 = c1;
          auto vol = [&](Tet& c, int from) {
            Vec3 y[4];
            for (size_t i = 0; i < 4; ++i) y[i] = c[i] == from ? q : x[S(c[i])];
            return volume6(y[0], y[1], y[2], y[3]);
          };
          good = good && vol(c1, a) > 0 && vol(c2, b) > 0;
        }
        if (good) { p = q; all = less; }
      }
      const int v = split(a, b, p, all, cells);
      if (fixed[S(a)] && fixed[S(b)] && at_fault(s)) fixed[S(v)] = 1;  // the edge of an open fault keeps its place
      d.push_back(0);
    }
    return d;
  }

  /// Whether the edge a-b, between two corners on a fault, passes over a bend of it.
  bool over_bend(size_t k, int a, int b) const { return over_bend(k, a, b, guides[k].of); }
  bool over_bend(size_t k, int a, int b, const Surfaces& of) const {
    const auto& g = guides[k];
    if ((on[S(a)] & on[S(b)] & of).none()) return false;
    const double u = dot(x[S(a)], g.across) - g.at, v = dot(x[S(b)], g.across) - g.at, least = 1e-3 * opt.size_fault;
    if (!(u * v < 0) || std::min(std::fabs(u), std::fabs(v)) < least) return false;
    const double z = (x[S(a)].z + (x[S(b)].z - x[S(a)].z) * (u / (u - v))) / stretch;
    return std::fabs(z - g.height) < 0.5 * opt.size_fault;
  }
  /// Straight edges cannot follow a fault across its bends: there the edges between corners on fault g get a corner.
  /// A fault can come out of an older cut in its bend: that cut, `there`, needs corners in the bend first.
  void crease(size_t g, size_t there) {
    Surfaces of;
    of.set(there);
    for (size_t k = 0; k < guides.size(); ++k) {
      if (!guides[k].of[g]) continue;
      auto shared = [&](int a, int b) {
        if (g == there) return true;
        const double u = dot(x[S(a)], guides[k].across) - guides[k].at, v = dot(x[S(b)], guides[k].across) - guides[k].at;
        const auto cells = cells_at(a, b);
        return std::fabs(fault_value(g - kSides, x[S(a)] + (x[S(b)] - x[S(a)]) * (u / (u - v)), inside(cells, of))) < 1e-3 * opt.size_fault;
      };
      const size_t plane = guide(k);
      // An older cut that runs through the bend has corners in it already. An edge above it goes through the rock: it
      // is no edge of the fault.
      std::vector<std::array<double, 2>> made;
      const Vec3 along{-guides[k].across.y, guides[k].across.x, 0};
      if (g == there)
        for (size_t c = 0; c < t.size(); ++c)
          if (live[c])
            for (size_t i = 0; i < 4; ++i)
              for (size_t j = i + 1; j < 4; ++j) {
                const Surfaces both = on[S(t[c][i])] & on[S(t[c][j])];
                if (!both[g] || !both[plane]) continue;
                bool old = false;
                for (int o : opened) old = old || both[kSides + S(o)];
                const double l = dot(x[S(t[c][i])], along), r = dot(x[S(t[c][j])], along);
                if (old) made.push_back({std::min(l, r), std::max(l, r)});
              }
      std::sort(made.begin(), made.end());
      made.erase(std::unique(made.begin(), made.end()), made.end());
      auto bridge = [&](int a, int b) {
        const double u = dot(x[S(a)], guides[k].across) - guides[k].at, v = dot(x[S(b)], guides[k].across) - guides[k].at;
        const double y = dot(x[S(a)] + (x[S(b)] - x[S(a)]) * (u / (u - v)), along);
        for (auto& m : made)
          if (y > m[0] - 1e-6 && y < m[1] + 1e-6) return true;
        return false;
      };
      auto over = [&] {
        std::vector<std::pair<int, int>> edges;
        for (size_t c = 0; c < t.size(); ++c)
          if (live[c])
            for (size_t i = 0; i < 4; ++i)
              for (size_t j = i + 1; j < 4; ++j)
                if (over_bend(k, t[c][i], t[c][j], of) && shared(t[c][i], t[c][j])) edges.push_back(std::minmax(t[c][i], t[c][j]));
        std::sort(edges.begin(), edges.end());
        edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
        edges.erase(std::remove_if(edges.begin(), edges.end(), [&](auto& e) { return bridge(e.first, e.second); }), edges.end());
        return edges;
      };
      auto off = [&](int v) { return std::fabs(dot(x[S(v)], guides[k].across) - guides[k].at); };
      // corners close to the bend move into it, the closest first
      std::vector<std::pair<double, int>> close;
      for (auto& [a, b] : over())
        for (int v : {a, b})
          if (off(v) < 0.35 * norm(x[S(a)] - x[S(b)])) close.push_back({off(v), v});
      std::sort(close.begin(), close.end());
      close.erase(std::unique(close.begin(), close.end()), close.end());
      for (auto& [w, v] : close) {
        const size_t i = S(v);
        if (fixed[i] || on[i][plane]) continue;
        Surfaces s = on[i];
        s.set(plane);
        const Vec3 old = x[i];
        Vec3 p = old;
        if (!project(p, s, inside(v))) continue;
        double before = 1e300, after = 1e300, l = 1e300;
        for (int c : around[i]) {
          before = std::min(before, quality(c));
          for (int q : t[S(c)])
            if (q != v) l = std::min(l, norm(x[S(q)] - old));
        }
        if (norm(p - old) > 0.5 * l) continue;
        x[i] = p;
        for (int c : around[i]) after = std::min(after, quality(c));
        if (after < std::min(0.7 * before, of_angle(12)) || after <= 0) { x[i] = old; continue; }
        on[i] = s;
      }
      for (auto [a, b] : over()) {
        const auto cells = cells_at(a, b);
        if (cells.empty() || bridge(a, b)) continue;
        Surfaces s = edge_surfaces(a, b, cells);
        if (g == there) s.set(g);
        s.set(plane);
        const Vec3 A = x[S(a)], B = x[S(b)];
        const double u = dot(A, guides[k].across) - guides[k].at, v = dot(B, guides[k].across) - guides[k].at;
        Vec3 p = A + (B - A) * (u / (u - v)), q = p;
        if (project(q, s, inside(cells, s)) && norm(q - p) < 0.3 * norm(B - A)) {
          bool good = true;
          for (int c : cells)
            for (int from : {a, b}) {
              Vec3 y[4];
              for (size_t i = 0; i < 4; ++i) y[i] = t[S(c)][i] == from ? q : x[S(t[S(c)][i])];
              good = good && volume6(y[0], y[1], y[2], y[3]) > 0;
            }
          if (good) p = q;
        }
        const int m = split(a, b, p, s, cells);
        if (fixed[S(a)] && fixed[S(b)]) fixed[S(m)] = 1;
      }
    }
  }

  // ---- faults ----------------------------------------------------------------------------------------
  std::vector<int> order() const {
    // the youngest first: older faults are offset by it. A fault that ends on another comes after that one.
    std::vector<int> r, left(nf);
    std::iota(left.begin(), left.end(), 0);
    std::stable_sort(left.begin(), left.end(), [&](int a, int b) { return info.faults[S(a)].age > info.faults[S(b)].age; });
    while (!left.empty()) {
      size_t i = 0;
      for (; i < left.size(); ++i) {
        const int g = abutted_fault(model, left[i]);
        if (g < 0 || std::find(left.begin(), left.end(), g) == left.end()) break;
      }
      if (i == left.size()) i = 0;
      r.push_back(left[i]);
      left.erase(left.begin() + static_cast<std::ptrdiff_t>(i));
    }
    return r;
  }
  void cut_fault(int f) {
    const size_t g = kSides + S(f);
    const auto& F = fault[S(f)];
    const int main = abutted_fault(model, f);
    bool above = false;  // the side of the main fault on which this one acts
    if (main >= 0) {
      double score[2] = {0, 0};
      for (auto& [k, list] : cloud)
        for (auto& p : list) {
          const Vec3 q = real(p);
          if (std::fabs(F.distance(q)) < 1e-6 && F.extent(q) < 1 && F.moves(q)) ++score[fault[S(main)].distance(q) > 0];
        }
      above = score[1] >= score[0];
    }
    auto acts = [&](const Vec3& in) { return main < 0 || (fault[S(main)].distance(real(in)) > 0) == above; };
    // a little further than the tip line, so that no cell with a part inside it is left whole
    auto part = [&](const Vec3& p, const Vec3& in) {
      if (!acts(in)) return false;
      const Vec3 q = real(p);
      const Vec3 down = normalized(cross(F.strike(), normalized(F.info().normal)));
      if (F.extent(q) < 1) return true;
      const double h = 2.5 * wanted(p);
      for (int k = 0; k < 8; ++k)
        for (double w : {0.2, 0.4, 0.6, 0.8, 1.0}) {
          const double c = std::cos(k * kPi / 4), n = std::sin(k * kPi / 4);
          if (F.extent(q + (F.strike() * c + down * n) * (w * h)) < 1) return true;
        }
      return false;
    };
    for (int o : opened) crease(g, kSides + S(o));
    // nor may an edge of the rock right beside a bend pass over it: it could become an edge of the fault
    for (size_t k = 0; k < guides.size(); ++k)
      if (guides[k].of[g]) cut(guide(k), [&](const Vec3& p, const Vec3&) { return std::fabs(p.z / stretch - guides[k].height) < 0.25 * opt.size_fault; });
    cut(g, part);
    crease(g, g);
    open(g, F);
    opened.push_back(f);
    is_open[S(f)] = 1;
  }
  /// The side of fault F, surface g, on which cell k lies. Its corner v opposite the face on the fault decides: where the
  /// fault bends, the middle of a thin cell can lie beyond it.
  bool hanging(size_t g, const FaultSurfacePoints& F, int k, int v) const {
    const Vec3 c = real(centre(k));
    if (!on[S(v)][g]) {
      const Vec3 p = real(x[S(v)]);
      const double d = F.distance(p + normalized(c - p) * kInside);
      if (std::fabs(d) > 1e-5) return d > 0;
    }
    return F.distance(c) > 0;
  }
  /// Faces on a fault between cells on its two sides, any part of which lies inside the tip line.
  std::set<std::array<int, 3>> wall_faces(size_t g, const FaultSurfacePoints& F, const std::function<bool(const Vec3&, const Vec3&)>& inside_tip) const {
    std::set<std::array<int, 3>> wall;
    for (size_t k = 0; k < t.size(); ++k) {
      if (!live[k]) continue;
      for (int v : t[k]) {
        std::array<int, 3> w{};
        size_t n = 0;
        bool all = true;
        for (int c : t[k])
          if (c != v) { w[n++] = c; all = all && on[S(c)][g]; }
        if (!all) continue;
        const int m = beyond(static_cast<int>(k), v);
        if (m < 0 || m < static_cast<int>(k)) continue;
        int u = -1;
        for (int c : t[S(m)])
          if (!has(static_cast<int>(k), c)) u = c;
        if (u < 0) continue;
        if (hanging(g, F, static_cast<int>(k), v) == hanging(g, F, m, u)) continue;
        // open where any part of the face is inside the tip line
        const Vec3 in = centre(static_cast<int>(k)), a = x[S(w[0])], b = x[S(w[1])], c = x[S(w[2])];
        bool some = false;
        for (int i = 0; i <= 4 && !some; ++i)
          for (int j = 0; i + j <= 4 && !some; ++j) some = inside_tip((a * i + b * j + c * (4 - i - j)) / 4.0, in);
        if (!some) continue;
        std::sort(w.begin(), w.end());
        wall.insert(w);
      }
    }
    return wall;
  }
  /// Opens the walls: a copy of each corner per group of cells that can be reached around it without crossing the fault.
  void open(size_t g, const FaultSurfacePoints& F) {
    auto inside_tip = [&](const Vec3& p, const Vec3& in) {
      const Vec3 a = real(p), b = real(in);
      return F.extent(a + normalized(b - a) * kInside) < 1 - 1e-9;
    };
    std::set<std::array<int, 3>> wall;
    std::vector<char> used;
    for (int round = 0;; ++round) {
      wall = wall_faces(g, F, inside_tip);
      used.assign(x.size(), 0);
      std::map<std::pair<int, int>, int> edge;  // faces at every edge
      for (auto& w : wall)
        for (size_t i = 0; i < 3; ++i) {
          used[S(w[i])] = 1;
          ++edge[std::minmax(w[i], w[(i + 1) % 3])];
        }
      if (round == 4) break;
      // Both walls share the corners outside the tip line. An edge between two of them that runs inside it would
      // be shared as well: it gets a corner there.
      size_t made = 0;
      for (auto& [e, count] : edge) {
        if (count < 2) continue;
        const Vec3 a = x[S(e.first)], b = x[S(e.second)], in = inside(e.first);
        if (inside_tip(a, in) || inside_tip(b, inside(e.second))) continue;
        double most = 1, at = -1;
        for (int k = 1; k < 8; ++k) {
          const double v = F.extent(real(a + (b - a) * (k / 8.0)));
          if (v < most - 1e-9) { most = v; at = k / 8.0; }
        }
        if (at < 0) continue;
        const auto cells = cells_at(e.first, e.second);
        if (cells.empty()) continue;
        Surfaces s = (on[S(e.first)] & on[S(e.second)]) & edge_surfaces(e.first, e.second, cells);
        s.set(g);
        Vec3 p = a + (b - a) * at, q = p;
        if (project(q, s, in) && norm(q - p) < 0.1 * norm(b - a)) p = q;
        split(e.first, e.second, p, s, cells);
        ++made;
      }
      if (!made) break;
    }
    const size_t n = x.size();
    std::vector<std::vector<std::pair<int, int>>> change(n);  // corner -> cell, copy
    std::vector<char> split_up(n, 0);
    for (size_t v = 0; v < n; ++v) {
      if (!used[v]) { on[v].reset(g); continue; }
      std::map<int, int> group;
      for (int k : around[v]) group[k] = k;
      auto find = [&](int k) { while (group[k] != k) k = group[k]; return k; };
      for (int k : around[v])
        for (int c : t[S(k)]) {
          if (c == static_cast<int>(v)) continue;
          std::array<int, 3> w{};
          size_t i = 0;
          for (int q : t[S(k)])
            if (q != c) w[i++] = q;
          std::sort(w.begin(), w.end());
          if (wall.count(w)) continue;
          const int m = beyond(k, c);
          if (m < 0) continue;
          const int a = find(k), b = find(m);
          if (a != b) group[std::max(a, b)] = std::min(a, b);
        }
      std::map<int, int> copy;
      for (auto& [k, unused] : group) {
        (void)unused;
        const int r = find(k);
        if (!copy.count(r)) copy[r] = copy.empty() ? static_cast<int>(v) : -1;
      }
      if (copy.size() == 1) { fixed[v] = 1; continue; }  // the edge of the open part
      split_up[v] = 1;
      for (auto& [r, id] : copy)
        if (id < 0) {
          id = add_corner(Vec3(x[v]), on[v]);
          fixed.back() = fixed[v];
        }
      for (auto& [k, unused] : group) {
        (void)unused;
        const int id = copy[find(k)];
        if (id != static_cast<int>(v)) change[v].push_back({k, id});
      }
    }
    for (size_t v = 0; v < n; ++v)
      for (auto& [k, id] : change[v]) {
        for (int& c : t[S(k)])
          if (c == static_cast<int>(v)) c = id;
        around[v].erase(std::find(around[v].begin(), around[v].end(), k));
        around[S(id)].push_back(k);
      }
  }

  void cut_horizon(size_t h) {
    const auto d = cut(horizon(h), [](const Vec3&, const Vec3&) { return true; });
    for (size_t k = 0; k < t.size(); ++k)
      if (live[k]) {
        // the corners decide: where the surface bends, the middle of a cell can lie beyond it
        double v = 0;
        for (int c : t[k])
          if (std::fabs(d[S(c)]) > std::fabs(v)) v = d[S(c)];
        if (v == 0) {
          const Vec3 c = centre(static_cast<int>(k));
          v = horizon_value(h, c, c, false);
        }
        if (v < 0) unit[k] = static_cast<int>(h) + 1;
      }
  }

  // ---- better cells ------------------------------------------------------------------------------------
  /// The bends across which these cells have an edge between two corners on the fault: such an edge cuts the corner there.
  Surfaces across_bends(const Tet& c) const {
    Surfaces r;
    for (size_t k = 0; k < guides.size(); ++k)
      for (size_t i = 0; i < 4 && !r[k]; ++i)
        for (size_t j = i + 1; j < 4 && !r[k]; ++j)
          if (over_bend(k, c[i], c[j])) r.set(k);
    return r;
  }
  Surfaces across_bends(const std::vector<int>& cells) const {
    Surfaces r;
    if (!guides.empty())
      for (int k : cells) r |= across_bends(t[S(k)]);
    return r;
  }
  /// Replaces cells when the worst of the new ones is better than the worst of the old ones.
  bool replace(const std::vector<int>& old, const std::vector<Tet>& made, int u) {
    double before = 1e300;
    for (int k : old) before = std::min(before, quality(k));
    for (auto& c : made)
      if (shape(x[S(c[0])], x[S(c[1])], x[S(c[2])], x[S(c[3])]) <= before * 1.0001) return false;
    if (!guides.empty()) {
      const Surfaces now = across_bends(old);
      for (auto& c : made)
        if ((across_bends(c) & ~now).any()) return false;
    }
    for (int k : old) remove(k);
    for (auto& c : made) touched.push_back(add_cell(c, u));
    return true;
  }
  std::vector<int> touched;
  static Tet with(const Tet& c, int from, int to) {
    Tet r = c;
    for (int& v : r)
      if (v == from) v = to;
    return r;
  }
  /// Removes corner v by moving it to its neighbour w.
  bool collapse(int v, int w) {
    if (fixed[S(v)] || (on[S(v)] & ~on[S(w)]).any()) return false;
    const auto cells = around[S(v)];
    const auto gone = cells_at(v, w);
    if (on[S(v)].any() && (on[S(v)] & ~edge_surfaces(v, w, gone)).any()) return false;
    double before = 1e300, total = 0, after = 0, longest = 0;
    std::map<int, double> units;
    for (int k : cells) {
      before = std::min(before, quality(k));
      const auto& c = t[S(k)];
      const double o = volume6(x[S(c[0])], x[S(c[1])], x[S(c[2])], x[S(c[3])]);
      total += o;
      units[unit[S(k)]] += o;
      for (int q : c) longest = std::max(longest, norm(x[S(q)] - x[S(v)]));
    }
    for (int k : cells) {
      if (has(k, w)) continue;
      const Tet c = with(t[S(k)], v, w);
      const double q = shape(x[S(c[0])], x[S(c[1])], x[S(c[2])], x[S(c[3])]);
      if (q <= before * 1.0001) return false;
      const double o = volume6(x[S(c[0])], x[S(c[1])], x[S(c[2])], x[S(c[3])]);
      after += o;
      units[unit[S(k)]] -= o;
      for (int p : c)
        if (norm(x[S(p)] - x[S(w)]) > 1.5 * longest) return false;
    }
    if (std::fabs(after - total) > (at_fault(on[S(v)]) ? 1e-4 : 1e-9) * total) return false;
    for (auto& [u, o] : units)
      if (std::fabs(o) > 0.02 * total) return false;
    const std::vector<int> old = cells;
    if (!guides.empty()) {
      const Surfaces now = across_bends(old);
      for (int k : old)
        if (!has(k, w) && (across_bends(with(t[S(k)], v, w)) & ~now).any()) return false;
    }
    for (int k : old) {
      const Tet c = with(t[S(k)], v, w);
      const bool keep = !has(k, w);
      const int u = unit[S(k)];
      remove(k);
      if (keep) touched.push_back(add_cell(c, u));
    }
    return true;
  }
  /// Two cells that share a face become three around the edge between their far corners.
  bool swap_face(int k, int v) {
    const int m = beyond(k, v);
    if (m < 0 || unit[S(m)] != unit[S(k)]) return false;
    int w = -1;
    for (int c : t[S(m)])
      if (!has(k, c)) w = c;
    if (w < 0) return false;  // folded cells with the same corners
    std::vector<Tet> made;
    for (int c : t[S(k)])
      if (c != v) made.push_back(with(t[S(k)], c, w));
    return replace({k, m}, made, unit[S(k)]);
  }
  /// Removes an edge inside a unit: the ring of corners around it is filled with triangles in the best way.
  bool swap_edge(int a, int b) {
    const auto cells = cells_at(a, b);
    const size_t n = cells.size();
    if (n < 3 || n > 7) return false;
    std::map<int, int> next;  // the ring, turning around a-b
    for (int k : cells) {
      if (unit[S(k)] != unit[S(cells[0])]) return false;
      int c = -1, d = -1;
      for (int q : t[S(k)])
        if (q != a && q != b) (c < 0 ? c : d) = q;
      if (volume6(x[S(a)], x[S(b)], x[S(c)], x[S(d)]) < 0) std::swap(c, d);
      if (next.count(c)) return false;
      next[c] = d;
    }
    std::vector<int> ring{next.begin()->first};
    while (ring.size() < n) {
      const auto it = next.find(ring.back());
      if (it == next.end() || it->second == ring[0]) return false;
      ring.push_back(it->second);
    }
    if (!next.count(ring.back()) || next[ring.back()] != ring[0]) return false;
    double before = 1e300;
    for (int k : cells) before = std::min(before, quality(k));
    // the best triangulation of the ring (Klincsek 1980)
    auto worst = [&](size_t i, size_t j, size_t k) {
      return std::min(shape(x[S(ring[i])], x[S(ring[j])], x[S(ring[k])], x[S(b)]), shape(x[S(ring[j])], x[S(ring[i])], x[S(ring[k])], x[S(a)]));
    };
    std::vector<std::vector<double>> q(n, std::vector<double>(n, 1e300));
    std::vector<std::vector<size_t>> via(n, std::vector<size_t>(n, 0));
    for (size_t len = 2; len < n; ++len)
      for (size_t i = 0; i + len < n; ++i) {
        const size_t j = i + len;
        q[i][j] = -1e300;
        for (size_t k = i + 1; k < j; ++k) {
          const double v = std::min({q[i][k], q[k][j], worst(i, k, j)});
          if (v > q[i][j]) { q[i][j] = v; via[i][j] = k; }
        }
      }
    if (q[0][n - 1] <= before * 1.0001) return false;
    std::vector<Tet> made;
    std::vector<std::pair<size_t, size_t>> todo{{0, n - 1}};
    while (!todo.empty()) {
      const auto [i, j] = todo.back();
      todo.pop_back();
      if (j < i + 2) continue;
      const size_t k = via[i][j];
      made.push_back({ring[i], ring[k], ring[j], b});
      made.push_back({ring[k], ring[i], ring[j], a});
      todo.push_back({i, k});
      todo.push_back({k, j});
    }
    return replace(cells, made, unit[S(cells[0])]);
  }
  /// Moves a corner, along the surfaces it lies on, to where the worst cell at it is better.
  bool move(int v) {
    const size_t i = S(v);
    if (fixed[i]) return false;
    size_t bound = on[i].count();
    if (bound >= 3) return false;
    const auto& cells = around[i];
    double best = 1e300, l = 0;
    size_t n = 0;
    for (int k : cells) {
      best = std::min(best, quality(k));
      for (int w : t[S(k)])
        if (w != v) { l += norm(x[S(w)] - x[i]); ++n; }
    }
    l /= static_cast<double>(n);
    const Vec3 in = inside(v);
    std::vector<Vec3> across;  // directions that leave the surfaces, at right angles to each other
    if (bound)
      for (size_t g = 0; g < surfaces(); ++g) {
        if (!on[i][g]) continue;
        Vec3 out = slope(g, x[i], in, on[i]);
        for (const Vec3& a : across) out = out - a * dot(out, a);
        if (norm(out) > 1e-6) across.push_back(normalized(out));
      }
    bool better = false;
    const Surfaces now = across_bends(cells);
    auto worst_at = [&](const Vec3& p) {
      const Vec3 old = x[i];
      x[i] = p;
      double q = 1e300;
      for (int k : cells) {
        q = std::min(q, quality(k));
        if (q <= best * 1.0001) break;
      }
      if (q > best * 1.0001 && (across_bends(cells) & ~now).any()) q = -1;
      x[i] = old;
      return q;
    };
    auto attempt = [&](const Vec3& d) {
      Vec3 e = d;
      for (const Vec3& a : across) e = e - a * dot(e, a);
      if (norm(e) < 0.1 * norm(d)) return false;
      Vec3 p = x[i] + e;
      double q = worst_at(p);  // first along the surfaces as if they were flat, which costs little
      if (q <= best * 1.0001) return false;
      if (bound) {
        if (!project(p, on[i], in)) return false;
        q = worst_at(p);
        if (q <= best * 1.0001) return false;
      }
      x[i] = p;
      best = q;
      better = true;
      return true;
    };
    for (double step : {0.3, 0.12, 0.05}) {
      const double s = step * l;
      for (int round = 0; round < 3; ++round) {
        bool any = false;
        for (const Vec3& d : {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}, Vec3{0.577, 0.577, 0.577}, Vec3{0.577, -0.577, 0.577}, Vec3{0.577, 0.577, -0.577}, Vec3{0.577, -0.577, -0.577}})
          for (double w : {s, -s}) any = attempt(d * w) || any;
        if (!any) break;
      }
    }
    if (better) touched.insert(touched.end(), cells.begin(), cells.end());
    return better;
  }
  /// Works on the cells with an angle below `degrees`, the worst first, as long as that helps.
  void improve(double degrees, int rounds) {
    const double goal = of_angle(degrees);
    std::vector<int> todo(t.size());
    std::iota(todo.begin(), todo.end(), 0);
    for (int round = 0; round < rounds && !todo.empty(); ++round) {
      std::vector<std::pair<double, int>> bad;
      for (int k : todo)
        if (live[S(k)]) {
          const double q = quality(k);
          if (q < goal) bad.push_back({q, k});
        }
      std::sort(bad.begin(), bad.end());
      bad.erase(std::unique(bad.begin(), bad.end()), bad.end());
      touched.clear();
      for (auto& [unused, k] : bad) {
        (void)unused;
        if (!live[S(k)] || quality(k) >= goal) continue;
        const Tet c = t[S(k)];
        bool done = false;
        for (size_t i = 0; i < 4 && !done; ++i)
          for (size_t j = 0; j < 4 && !done; ++j)
            if (i < j) done = swap_edge(c[i], c[j]);
        for (size_t i = 0; i < 4 && !done; ++i) done = swap_face(k, c[i]);
        for (size_t i = 0; i < 4 && !done; ++i)
          for (size_t j = 0; j < 4 && !done; ++j)
            if (i != j) done = collapse(c[i], c[j]);
        for (size_t i = 0; i < 4 && live[S(k)]; ++i) done = move(c[i]) || done;
        if (done && live[S(k)]) touched.push_back(k);
      }
      if (touched.empty()) break;
      std::set<int> again;
      for (int k : touched)
        if (live[S(k)])
          for (int v : t[S(k)]) again.insert(around[S(v)].begin(), around[S(v)].end());
      todo.assign(again.begin(), again.end());
    }
    pack();
  }

  /// Corners made on a bent fault stay on the straight edge when other corners are in the way. They are put onto their
  /// surfaces step by step, and the corners and cells around them make room.
  size_t settle() {
    size_t left = 0, moved = 0;
    for (size_t v = 0; v < x.size(); ++v) {
      if (around[v].empty() || !at_fault(on[v])) continue;
      auto off = [&](const Vec3& in) {
        double worst = 0;
        for (size_t f = 0; f < nf; ++f)
          if (on[v][kSides + f]) worst = std::max(worst, std::fabs(fault_value(f, x[v], in)));
        return worst;
      };
      bool good = off(inside(static_cast<int>(v))) <= 1e-7;
      if (good) continue;
      for (int round = 0; round < 12 && !good; ++round) {
        const Vec3 in = inside(static_cast<int>(v)), old = x[v];
        Surfaces s = on[v];
        Vec3 p = old;
        if (!onto(p, s, in)) break;
        double w = 1;
        for (; w > 0.05; w *= 0.6) {
          x[v] = w == 1 ? p : old + (p - old) * w;
          double q = 1e300;
          for (int k : around[v]) q = std::min(q, quality(k));
          if (q > (w == 1 ? 0 : of_angle(0.2))) break;
        }
        if (w == 1) { on[v] = s; good = true; }
        else if (w <= 0.05) x[v] = old;
        // room for the next step
        const std::vector<int> cells = around[v];
        for (int k : cells) {
          if (!live[S(k)] || quality(k) > of_angle(15)) continue;
          const Tet c = t[S(k)];
          bool done = false;
          for (size_t i = 0; i < 4 && !done; ++i)
            for (size_t j = i + 1; j < 4 && !done; ++j) done = swap_edge(c[i], c[j]);
          for (size_t i = 0; i < 4 && !done; ++i) done = swap_face(k, c[i]);
          for (size_t i = 0; i < 4 && live[S(k)]; ++i)
            if (c[i] != static_cast<int>(v)) move(c[i]);
        }
      }
      if (!good && around[v].size() == 1) {
        // the last thin cell between an edge and the fault: without it, its inner face lies on the fault
        const Tet c = t[S(around[v][0])];
        if (at_fault(on[S(c[0])] & on[S(c[1])] & on[S(c[2])] & on[S(c[3])])) {
          remove(around[v][0]);
          good = true;
        }
      }
      good ? ++moved : ++left;
    }
    if (std::getenv("STRATONIX_MESH_TRACE")) std::printf("      settle: %zu left, %zu moved\n", left, moved);
    return left;
  }

  /// Where a horizon bends, a corner that was moved can end up just beyond it: such corners are put onto it.
  size_t repair() {
    size_t left = 0;
    for (size_t v = 0; v < x.size(); ++v) {
      if (around[v].empty()) continue;
      int least = 1 << 30, most = -1;  // the units of the cells around it
      for (int k : around[v]) {
        least = std::min(least, unit[S(k)]);
        most = std::max(most, unit[S(k)]);
      }
      const Vec3 in = inside(static_cast<int>(v));
      const bool f = at_fault(on[v]);
      for (int h = 0; h < static_cast<int>(nh); ++h) {
        const size_t g = horizon(S(h));
        if (on[v][g] || (least <= h && most > h)) continue;  // on it, or on its two sides through another horizon
        const double d = horizon_value(S(h), x[v], in, f);
        if (most <= h ? d >= -1e-6 : d <= 1e-6) continue;
        const Vec3 old = x[v];
        Surfaces s = on[v];
        s.set(g);
        Vec3 p = old;
        bool good = !fixed[v] && project(p, s, in);
        if (good) {
          x[v] = p;
          for (int k : around[v]) good = good && quality(k) > of_angle(0.5);
        }
        if (good) on[v] = s;
        else { x[v] = old; ++left; }
      }
    }
    return left;
  }

  /// Leaves out thin cells with all corners on one curved fault. Their inner faces lie on the fault as well and become
  /// the wall; such a cell itself would not tell on which side of the fault it is.
  void peel() {
    for (bool any = true; any;) {
      any = false;
      for (size_t k = 0; k < t.size(); ++k) {
        if (!live[k] || !at_fault(on[S(t[k][0])] & on[S(t[k][1])] & on[S(t[k][2])] & on[S(t[k][3])])) continue;
        int inner = 0;
        for (int v : t[k]) inner += beyond(static_cast<int>(k), v) >= 0;
        if (inner == 4) continue;
        remove(static_cast<int>(k));
        any = true;
      }
    }
    pack();
  }
  /// The side of fault f on which cell k lies, once the walls are open. A thin cell with all corners on a curved fault does
  /// not tell: it is on the side of the cells around it.
  bool upper(size_t f, int k, int v) const {
    std::vector<int> seen{k};
    for (size_t i = 0; i < seen.size() && i < 200; ++i) {
      const Tet& c = t[S(seen[i])];
      for (int w : c)
        if (!on[S(w)][kSides + f]) return hanging(kSides + f, fault[f], seen[i], w);
      for (int w : c)
        if (const int n = beyond(seen[i], w); n >= 0 && std::find(seen.begin(), seen.end(), n) == seen.end()) seen.push_back(n);
    }
    return hanging(kSides + f, fault[f], k, v);
  }

  // ---- result -----------------------------------------------------------------------------------------
  MeshResult finish() {
    MeshResult r;
    r.mesher = "cut_tetrahedra";
    auto& m = r.mesh;
    for (auto& u : info.units) m.unit_names.push_back(u.name);
    for (auto& f : info.faults) m.fault_names.push_back(f.name);
    for (auto& p : x) m.nodes.push_back(real(p));
    for (size_t v = 0; v < x.size(); ++v) {  // the block exactly
      if (on[v][4]) m.nodes[v].z = info.domain.z_base - opt.below;
      if (on[v][5]) m.nodes[v].z = info.domain.z_top;
    }
    for (size_t k = 0; k < t.size(); ++k) m.add_cell(CellType::Tetrahedron, {t[k][0], t[k][1], t[k][2], t[k][3]}, unit[k]);
    const auto all = all_cell_faces(m);
    for (size_t i = 0; i < all.size(); ++i) {
      if ((i > 0 && all[i].key == all[i - 1].key) || (i + 1 < all.size() && all[i].key == all[i + 1].key)) continue;
      Surfaces s;
      s.set();
      for (int v : all[i].key)
        if (v >= 0) s &= on[S(v)];
      bool side = false;
      for (size_t g = 0; g < kSides; ++g) side = side || s[g];
      if (side) continue;
      const Vec3 c = real(centre(all[i].cell));
      int far = t[S(all[i].cell)][0];
      for (int v : t[S(all[i].cell)])
        if (std::find(all[i].key.begin(), all[i].key.end(), v) == all[i].key.end()) far = v;
      Vec3 mid, corner[3];
      size_t nc = 0;
      for (int v : all[i].key)
        if (v >= 0) { corner[nc++] = m.nodes[S(v)]; mid += m.nodes[S(v)] / 3.0; }
      Vec3 out = normalized(cross(corner[1] - corner[0], corner[2] - corner[0]));
      if (dot(out, m.nodes[S(far)] - mid) > 0) out = out * -1.0;
      // A thin face with all corners on the curve where two faults meet belongs to the one that it faces the right way:
      // as part of the other one it would lie folded over its neighbours.
      size_t faults = 0;
      for (size_t f = 0; f < nf; ++f) faults += s[kSides + f];
      int best = -1;
      double near = 1e300;
      for (int pass = 0; pass < 2 && best < 0; ++pass)
        for (size_t f = 0; f < nf; ++f)
          if (s[kSides + f]) {
            if (pass == 0 && faults > 1) {
              const Vec3 to = normalized(c - mid), p = mid + to * 0.01;
              const double e = 0.001;
              const Vec3 up{fault[f].distance(p + Vec3{e, 0, 0}) - fault[f].distance(p - Vec3{e, 0, 0}), fault[f].distance(p + Vec3{0, e, 0}) - fault[f].distance(p - Vec3{0, e, 0}),
                            fault[f].distance(p + Vec3{0, 0, e}) - fault[f].distance(p - Vec3{0, 0, e})};
              if (dot(up, out) * (upper(f, all[i].cell, far) ? -1 : 1) <= 0) continue;
            }
            const double d = std::fabs(fault[f].level(mid, normalized(c - mid)));
            // where faults share a surface, the youngest: older ones can lie there on one side only
            if (best < 0 || d < near - 1e-7 || (d < near + 1e-7 && info.faults[f].age > info.faults[S(best)].age)) { near = std::min(near, d); best = static_cast<int>(f); }
          }
      if (best < 0) refuse("neighbouring cells do not fit together near " + place(c));
      WallFace w{best, upper(S(best), all[i].cell, far) ? 1 : 0, {-1, -1, -1, -1}, all[i].cell};
      size_t n = 0;
      for (int v : all[i].key)
        if (v >= 0) w.node[n++] = v;
      m.walls.push_back(w);
    }
    std::stable_sort(m.walls.begin(), m.walls.end(), [](const WallFace& a, const WallFace& b) { return a.fault != b.fault ? a.fault < b.fault : a.wall < b.wall; });
    return r;
  }

  void report(const char* what) const {
    if (!std::getenv("STRATONIX_MESH_TRACE")) return;
    double q = 1e300;
    size_t n = 0, low = 0;
    for (size_t k = 0; k < t.size(); ++k)
      if (live[k]) { const double v = quality(static_cast<int>(k)); q = std::min(q, v); ++n; low += v < of_angle(10); }
    std::printf("    %-22s %8zu cells, smallest angle %.3g, below 10 deg: %zu\n", what, n, q < 0 ? -1.0 : rad2deg(std::acos(1 - q)), low);
  }

  MeshResult run() {
    find_guides(opt.size_fault);
    fill();
    report("filled");
    if (std::getenv("STRATONIX_MESH_TRACE"))
      for (auto& g : guides) std::printf("      bend at %.2f, height %.1f, across (%.2f, %.2f)\n", g.at, g.height, g.across.x, g.across.y);
    for (int f : order()) {
      cut_fault(f);
      report(info.faults[S(f)].name.c_str());
      settle();
      improve(12, 6);
      report("  improved");
      for (size_t left = settle(), before = left + 1, round = 0; left && left < before && round < 6; ++round) {
        improve(12, 3);
        before = left;
        left = settle();
      }
      for (size_t k = 0; k < t.size(); ++k)  // later cuts would not mend that
        if (live[k] && !(quality(static_cast<int>(k)) > 0)) refuse("folded cells where the faults are cut, near " + place(real(centre(static_cast<int>(k)))) + "; smaller cells at the faults can help");
    }
    for (size_t h = 0; h < nh; ++h) {
      cut_horizon(h);
      report(info.horizons[h].name.c_str());
      settle();
      improve(12, 6);
      report("  improved");
      settle();
    }
    improve(15, 30);
    for (int round = 0; round < 4; ++round) {
      repair();
      report("  horizons repaired");
      if (round == 3) break;
      improve(8, 3);
    }
    peel();
    report("at the end");
    return finish();
  }
};
}  // namespace

MeshResult cut_tetrahedra_mesh(const Model& m, const MesherOptions& o) {
  Cutter c(m, o);
  return c.run();
}

}  // namespace stratonix::repr
