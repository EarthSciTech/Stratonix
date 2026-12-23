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

  std::vector<Vec3> x;                   // corners, z stretched
  std::vector<Surfaces> on;              // the surfaces a corner lies on
  std::vector<char> fixed;               // corners that stay: the edge of open faults
  std::vector<std::vector<int>> around;  // cells at a corner
  std::vector<Tet> t;
  std::vector<char> live;
  std::vector<int> unit;                 // per cell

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
  }
  static size_t on_limit() { return Surfaces{}.size(); }
  [[noreturn]] void refuse(const std::string& why) const { throw Error(ErrorCode::Build, "cut tetrahedra: " + why); }
  Vec3 real(const Vec3& p) const { return {p.x, p.y, p.z / stretch}; }
  double side(size_t g) const { return g % 2 ? hi[g / 2] : lo[g / 2]; }
  size_t horizon(size_t h) const { return kSides + nf + h; }
  size_t well(size_t w) const { return kSides + nf + nh + 2 * w; }  // x of the well, then y
  size_t surfaces() const { return well(opt.well_points.size()); }

  // ---- values of the surfaces -------------------------------------------------------------------------
  /// Of fault f at p, looked at from just inside the rock towards `in`.
  double fault_value(size_t f, const Vec3& p, const Vec3& in) const {
    const Vec3 a = real(p), b = real(in);
    const Vec3 n = normalized(b - a) * kInside;
    return 2 * fault[f].distance(a + n) - fault[f].distance(a + n * 2.0);  // carried back to p itself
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
  double value(size_t g, const Vec3& p, const Vec3& in, const Surfaces& s) const {
    if (g < kSides) {
      const double c = g < 2 ? p.x : g < 4 ? p.y : p.z;
      return c - side(g);
    }
    if (g < kSides + nf) return fault_value(g - kSides, p, in);
    if (g >= well(0)) {
      const auto& w = opt.well_points[(g - well(0)) / 2];
      return (g - well(0)) % 2 ? p.y - w[1] : p.x - w[0];
    }
    return horizon_value(g - kSides - nf, p, in, at_fault(s));
  }
  Vec3 slope(size_t g, const Vec3& p, const Vec3& in, const Surfaces& s) const {
    if (g < kSides) return {g < 2 ? 1.0 : 0.0, g / 2 == 1 ? 1.0 : 0.0, g / 2 == 2 ? 1.0 : 0.0};
    if (g >= well(0)) return (g - well(0)) % 2 ? Vec3{0, 1, 0} : Vec3{1, 0, 0};
    const double e = 0.05;
    const Vec3 d[3] = {{e, 0, 0}, {0, e, 0}, {0, 0, e}};
    double c[3];
    for (int k = 0; k < 3; ++k) c[k] = (value(g, p + d[k], in + d[k], s) - value(g, p - d[k], in - d[k], s)) / (2 * e);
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
    Vec3 q = p;
    for (int it = 0; it < 30; ++it) {
      double r[6], worst = 0;
      for (size_t i = 0; i < n; ++i) {
        r[i] = value(list[i], q, in, s);
        worst = std::max(worst, std::fabs(r[i]));
      }
      if (worst <= (at_fault(s) ? 1e-9 : 1e-7)) {
        for (size_t g : list) {  // sides and wells exactly
          double* c[3] = {&q.x, &q.y, &q.z};
          if (g < kSides) *c[g / 2] = side(g);
          else if (g >= well(0)) *c[(g - well(0)) % 2] = opt.well_points[(g - well(0)) / 2][(g - well(0)) % 2];
        }
        // Beyond a younger fault an older one lies elsewhere: stay in the block.
        if (nf > 1 || at_fault(s)) {
          const Vec3 a = real(q), b = real(in);
          BlockCode other = model.block_at(a + normalized(b - a) * kInside) ^ model.block_at(b);
          for (size_t f = 0; f < nf && other; ++f)  // outside its tip line a fault keeps nothing apart
            if ((other >> f & 1U) && fault[f].extent(a) >= 1) other &= ~(BlockCode(1) << f);
          if (other) return false;
        }
        p = q;
        return true;
      }
      Vec3 g[6];
      for (size_t i = 0; i < n; ++i) g[i] = slope(list[i], q, in, s);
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
      q = q - step;
    }
    return false;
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
  /// A point in the rock beside a corner: the middle of its largest cell.
  Vec3 inside(int v) const {
    double most = -1;
    Vec3 p = x[S(v)];
    for (int k : around[S(v)]) {
      const auto& n = t[S(k)];
      const double w = volume6(x[S(n[0])], x[S(n[1])], x[S(n[2])], x[S(n[3])]);
      if (w > most * (1 + 1e-9)) { most = w; p = centre(k); }
    }
    return p;
  }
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
  double wanted(const Vec3& p) const {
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
    for (auto& w : opt.well_points)
      for (double z = lo[2]; z <= hi[2]; z += 0.5 * h) put({w[0], w[1], z});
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
      if (!project(p, s, in) || !part(p, in)) continue;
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
      x[i] = p;
      for (int k : around[i]) after = std::min(after, quality(k));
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
      Vec3 in;
      for (int k : cells) in += centre(k) / static_cast<double>(cells.size());
      if (!at_fault(s)) in = (x[S(a)] + x[S(b)]) * 0.5;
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
      if (project(q, all, in) && norm(q - p) < 0.2 * norm(B - A)) {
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
        if (good) p = q;
      }
      const int v = split(a, b, p, all, cells);
      if (fixed[S(a)] && fixed[S(b)] && at_fault(s)) fixed[S(v)] = 1;  // the edge of an open fault keeps its place
      d.push_back(0);
    }
    return d;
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
    cut(g, part);
    open(g, F);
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
        if ((F.distance(real(centre(static_cast<int>(k)))) > 0) == (F.distance(real(centre(m))) > 0)) continue;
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
  /// Replaces cells when the worst of the new ones is better than the worst of the old ones.
  bool replace(const std::vector<int>& old, const std::vector<Tet>& made, int u) {
    double before = 1e300;
    for (int k : old) before = std::min(before, quality(k));
    for (auto& c : made)
      if (shape(x[S(c[0])], x[S(c[1])], x[S(c[2])], x[S(c[3])]) <= before * 1.0001) return false;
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
    auto worst_at = [&](const Vec3& p) {
      const Vec3 old = x[i];
      x[i] = p;
      double q = 1e300;
      for (int k : cells) {
        q = std::min(q, quality(k));
        if (q <= best * 1.0001) break;
      }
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
      int best = -1;
      double near = 1e300;
      for (size_t f = 0; f < nf; ++f)
        if (s[kSides + f]) {
          Vec3 mid;
          for (int v : all[i].key)
            if (v >= 0) mid += m.nodes[S(v)] / 3.0;
          const double d = std::fabs(fault[f].distance(mid + normalized(c - mid) * kInside));
          if (d < near) { near = d; best = static_cast<int>(f); }
        }
      if (best < 0) refuse("neighbouring cells do not fit together near " + place(c));
      WallFace w{best, fault[S(best)].distance(c) > 0 ? 1 : 0, {-1, -1, -1, -1}, all[i].cell};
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
    fill();
    report("filled");
    for (int f : order()) {
      cut_fault(f);
      report(info.faults[S(f)].name.c_str());
      improve(12, 6);
      report("  improved");
    }
    for (size_t h = 0; h < nh; ++h) {
      cut_horizon(h);
      report(info.horizons[h].name.c_str());
      improve(12, 6);
      report("  improved");
    }
    improve(15, 30);
    for (int round = 0; round < 4; ++round) {
      repair();
      report("  horizons repaired");
      if (round == 3) break;
      improve(8, 3);
    }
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
