// Unstructured meshes with clean faults (STX-TN-19 section 5): opening of fault walls and overlap
// polygons (part GM-2). The generators follow in GM-3 and GM-4.
#include "mesher_internal.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>

#include "stratonix/core/error.hpp"
#include "stratonix/core/linalg.hpp"
#include "stratonix/core/roots.hpp"
#include "stratonix/core/util.hpp"

namespace stratonix::repr {
namespace {
using Point2 = std::array<double, 2>;

std::string place(const Vec3& p) { return "(" + fmt_fixed(p.x, 1) + ", " + fmt_fixed(p.y, 1) + ", " + fmt_fixed(p.z, 1) + ")"; }

std::array<int, 4> face_key(const std::array<int, 4>& n) {
  auto k = n;
  std::sort(k.begin(), k.end());
  return k;
}
/// The corners of a wall face without repeated nodes.
std::vector<int> corners(const WallFace& w) {
  std::vector<int> c;
  for (int n : w.node)
    if (n >= 0 && std::find(c.begin(), c.end(), n) == c.end()) c.push_back(n);
  return c;
}
/// Vector area of a face (half the sum of the cross products around it).
Vec3 vector_area(const VolumeMesh& m, const std::vector<int>& c) {
  Vec3 a;
  const Vec3 o = m.nodes[static_cast<std::size_t>(c[0])];
  for (std::size_t i = 1; i + 1 < c.size(); ++i) a += cross(m.nodes[static_cast<std::size_t>(c[i])] - o, m.nodes[static_cast<std::size_t>(c[i + 1])] - o) * 0.5;
  return a;
}
Vec3 cell_centre(const VolumeMesh& m, int cell) {
  Vec3 p;
  const auto c = static_cast<std::size_t>(cell);
  for (std::size_t q = m.start[c]; q < m.start[c + 1]; ++q) p += m.nodes[static_cast<std::size_t>(m.cell_nodes[q])];
  return p / static_cast<double>(m.start[c + 1] - m.start[c]);
}

/// Normal of the plane that fits a set of points best, upward (or towards +x, then +y, when vertical).
Vec3 fitted_normal(const std::vector<Vec3>& pts, Vec3& mean) {
  mean = {};
  for (auto& p : pts) mean += p;
  mean = mean / static_cast<double>(std::max<std::size_t>(1, pts.size()));
  double c[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  for (auto& q : pts) {
    const Vec3 d = q - mean;
    const double v[3] = {d.x, d.y, d.z};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) c[3 * i + j] += v[i] * v[j];
  }
  double ev[3], vec[9];
  symmetric_eigen3(c, ev, vec);
  Vec3 n = normalized({vec[0], vec[3], vec[6]});  // the direction of least spread
  const double e = 1e-9;
  if (n.z < -e || (std::fabs(n.z) <= e && (n.x < -e || (std::fabs(n.x) <= e && n.y < 0)))) n = n * -1.0;
  return n;
}

double area(const std::vector<Point2>& p) {
  double a = 0;
  for (std::size_t i = 0; i < p.size(); ++i) {
    const auto &q = p[i], &r = p[(i + 1) % p.size()];
    a += (q[0] - p[0][0]) * (r[1] - p[0][1]) - (r[0] - p[0][0]) * (q[1] - p[0][1]);
  }
  return 0.5 * a;
}
/// Convex polygon P clipped by the convex counter-clockwise polygon Q (Sutherland and Hodgman 1974).
std::vector<Point2> clip(std::vector<Point2> P, const std::vector<Point2>& Q) {
  std::vector<Point2> R;
  std::vector<double> s;
  for (std::size_t i = 0; i < Q.size() && P.size() >= 3; ++i) {
    const auto &a = Q[i], &b = Q[(i + 1) % Q.size()];
    const double ex = b[0] - a[0], ey = b[1] - a[1];
    s.clear();
    for (auto& p : P) s.push_back(ex * (p[1] - a[1]) - ey * (p[0] - a[0]));
    R.clear();
    for (std::size_t j = 0; j < P.size(); ++j) {
      const std::size_t k = (j + 1) % P.size();
      if (s[j] >= 0) R.push_back(P[j]);
      if ((s[j] > 0 && s[k] < 0) || (s[j] < 0 && s[k] > 0)) {
        const double t = s[j] / (s[j] - s[k]);
        R.push_back({P[j][0] + t * (P[k][0] - P[j][0]), P[j][1] + t * (P[k][1] - P[j][1])});
      }
    }
    P.swap(R);
  }
  return P;
}
}  // namespace

FaultSurfacePoints::FaultSurfacePoints(const Model& m, int fault) : m_(m), fault_(fault), info_(&m.info().faults.at(static_cast<std::size_t>(fault))) {
  const Vec3 up{0, 0, 1};
  s_ = normalized({info_->strike_dir.x, info_->strike_dir.y, 0});
  h_ = cross(s_, up);
  if (dot(h_, info_->normal) < 0) h_ = h_ * -1.0;
  if (std::fabs(info_->dip_dir.z) > 1e-9) slope_ = dot(info_->dip_dir, h_) / -info_->dip_dir.z;
  for (std::size_t g = 0; g < m.info().faults.size(); ++g)
    jumps_ = jumps_ || (m.info().faults[g].age > info_->age && abutted_fault(m, static_cast<int>(g)) == fault);
  const auto& d = m.info().domain;
  span_ = 4 * std::hypot(d.sx, d.sy) + 4 * (d.z_top - d.z_base);
}
double FaultSurfacePoints::distance(const Vec3& p) const {
  FaultEval e;
  m_.evaluate_fault_geometry(fault_, {&p, 1}, e);
  return e.distance[0];
}
double FaultSurfacePoints::level(const Vec3& p, const Vec3& in, double from) const {
  auto seen = [&](const Vec3& q, const Vec3& n) { return 2 * distance(q + n) - distance(q + n * 2.0); };
  const Vec3 n = in * from;
  const double d = seen(p, n);
  if (!jumps_) return d;
  const auto q = at(along(p), -p.z);
  if (!q) return d;
  for (const Vec3& to : {n, h_ * (d > 0 ? 1e-6 : -1e-6)})
    if ((distance(*q + to) > 0) == (d > 0)) return d - seen(*q, to);
  return d;
}
double FaultSurfacePoints::extent(const Vec3& p) const {
  FaultEval e;
  m_.evaluate_fault_geometry(fault_, {&p, 1}, e);
  return e.extent[0];
}
bool FaultSurfacePoints::moves(const Vec3& p) const {
  FaultEval e;
  const Vec3 up{0, 0, 0.01}, q[4] = {p + h_ * 0.01, p - h_ * 0.01, p + up, p - up};  // flat parts are left upwards
  m_.evaluate_fault(fault_, q, e);
  return *std::max_element(e.displacement.begin(), e.displacement.end()) > 1e-6;
}
std::optional<Vec3> FaultSurfacePoints::at(double u, double depth) const {
  const Vec3 r = info_->ref_point;
  const Vec3 o{r.x + s_.x * u, r.y + s_.y * u, -depth};
  auto f = [&](double x) { return distance(o + h_ * x); };
  double x = info_->profile.empty() ? slope_ * (depth + r.z) : 0;
  if (!info_->profile.empty()) {  // start from the drawn profile
    const auto& q = info_->profile;
    std::size_t k = 1;
    while (k + 1 < q.size() && q[k].second < depth) ++k;
    const double dz = q[k].second - q[k - 1].second;
    x = dz > 1e-9 ? q[k - 1].first + (depth - q[k - 1].second) * (q[k].first - q[k - 1].first) / dz : q[k].first;
  }
  if (jumps_ && (f(x - 1e-9) > 0) != (f(x + 1e-9) > 0)) return o + h_ * x;  // a jump gives a root finder nothing to go by
  x = expand_and_solve(f, std::clamp(x, -span_, span_), 1.0, span_, 1e-11);
  if (!std::isfinite(x)) return {};
  return o + h_ * x;
}

int abutted_fault(const Model& m, int fault) {
  const auto& all = m.info().faults;
  for (auto& r : all[static_cast<std::size_t>(fault)].relations)
    for (const char* w : {"abuts ", "splay of "})
      if (r.rfind(w, 0) == 0)
        for (std::size_t g = 0; g < all.size(); ++g)
          if (all[g].name == r.substr(std::string(w).size())) return static_cast<int>(g);
  return -1;
}

std::optional<Crossing> crossing_faults(const Model& m) {
  const auto& inf = m.info();
  const auto box = inf.domain.box();
  const int n = static_cast<int>(inf.faults.size());
  for (int f = 0; f < n; ++f) {
    const FaultSurfacePoints F(m, f);
    const double reach = std::hypot(inf.domain.sx, inf.domain.sy), uc = F.along({inf.domain.x0 + 0.5 * inf.domain.sx, inf.domain.y0 + 0.5 * inf.domain.sy, 0});
    const double L = inf.faults[static_cast<std::size_t>(f)].half_length, a = std::max(-L, uc - reach), b = std::min(L, uc + reach);
    if (!(b > a)) continue;
    for (int k = 0; k <= 20; ++k) {
      const double depth = -inf.domain.z_top + (inf.domain.z_top - inf.domain.z_base) * k / 20;
      std::vector<Vec3> p;
      for (int i = 0; i <= 200; ++i) {
        const auto q = F.at(a + (b - a) * i / 200, depth);
        if (q && q->x >= box.lo.x && q->x <= box.hi.x && q->y >= box.lo.y && q->y <= box.hi.y) p.push_back(*q);
      }
      for (int g = 0; g < n; ++g) {
        if (g == f || abutted_fault(m, f) == g || abutted_fault(m, g) == f || p.size() < 2) continue;
        FaultEval e, own;
        m.evaluate_fault_geometry(g, p, e);
        m.evaluate_fault_geometry(f, p, own);
        for (std::size_t i = 1; i < p.size(); ++i)
          if ((e.distance[i] > 0) != (e.distance[i - 1] > 0) && std::max({e.extent[i], e.extent[i - 1], own.extent[i], own.extent[i - 1]}) < 1 &&
              FaultSurfacePoints(m, g).moves(p[i]) && F.moves(p[i]))
            return Crossing{f, g, p[i]};
      }
    }
  }
  return {};
}

namespace {
class LayeredMesher final : public Mesher {
 public:
  MeshResult generate(const Model& m, const MesherOptions& o) const override { return layered_mesh(m, o); }
};
class CutTetrahedraMesher final : public Mesher {
 public:
  MeshResult generate(const Model& m, const MesherOptions& o) const override { return cut_tetrahedra_mesh(m, o); }
};
}  // namespace

MeshResult generate_mesh(const Model& m, const MesherOptions& o) {
  auto make = [&](const std::string& name, const MesherOptions& sizes) { return registry::Registry::global().create<Mesher>(registry::Kind::Mesher, name)->generate(m, sizes); };
  if (o.mesher != "auto" && !registry::Registry::global().find(registry::Kind::Mesher, o.mesher))
    throw Error(ErrorCode::InvalidArgument, "mesher '" + o.mesher + "': auto, layered, cut_tetrahedra or the name of a mesher plug-in");
  // rule 6: a mesh that does not keep the rules is never handed over
  auto check = [&](const MeshResult& r) {
    const auto stop = [&](const std::string& w) { throw Error(ErrorCode::Build, (r.mesher == "layered" ? "layered mesh: " : r.mesher == "cut_tetrahedra" ? "cut tetrahedra: " : r.mesher + ": ") + w); };
    const auto q = volume_mesh_quality(r.mesh);
    const auto c = clean_faults(m, r.mesh);
    if (c.crossing_fault) stop(std::to_string(c.crossing_fault) + " cells cross a fault, the first near " + place(c.where) + "; smaller cells at the faults can help");
    if (c.crossing_unit) stop(std::to_string(c.crossing_unit) + " cells reach into another unit, the first near " + place(c.where));
    if (c.max_distance > 1e-6) stop("a wall lies " + fmt_shortest(c.max_distance) + " m from its fault");
    if (!(q.min_jacobian > 0)) stop("a cell is folded");
    if (q.open_faces || q.shared_by_more) stop("neighbouring cells do not fit together");
    for (std::size_t f = 0; f < m.info().faults.size(); ++f) {
      const auto w = overlap_polygons(r.mesh, static_cast<int>(f), fault_coordinates(m, static_cast<int>(f)), &m);
      if (w.uncovered > 1e-6) stop("the two walls of fault " + m.info().faults[f].name + " do not cover each other: a share of " + fmt_shortest(w.uncovered) + " of a face is left");
    }
  };
  std::string why = "asked for";
  if (o.mesher == "auto" || o.mesher == "layered") {
    try {
      if (const auto x = crossing_faults(m)) {
        const auto& f = m.info().faults;
        throw Error(ErrorCode::Build, "layered mesh: faults " + f[static_cast<std::size_t>(x->a)].name + " and " + f[static_cast<std::size_t>(x->b)].name + " cross near " + place(x->at));
      }
      auto r = make("layered", o);
      check(r);
      r.reason = o.mesher == "layered" ? why : "pillars can follow all faults";
      return r;
    } catch (const Error& e) {
      if (e.code() != ErrorCode::Build) throw;
      if (o.mesher == "layered") throw Error(ErrorCode::Build, std::string(e.what()) + "; the mesher cut_tetrahedra may suit this model");
      why = e.what();
    }
  }
  const std::string name = o.mesher == "auto" ? "cut_tetrahedra" : o.mesher;
  if (name != "cut_tetrahedra") {
    auto r = make(name, o);
    check(r);
    r.reason = why;
    return r;
  }
  // Where many faults cross, an unlucky place of the cells can spoil a few of them: other sizes at the faults place them anew.
  std::string first;
  for (double part : {1.0, 0.93, 0.86, 0.8}) {
    MesherOptions sizes = o;
    sizes.size_fault *= part;
    try {
      auto r = make(name, sizes);
      check(r);
      r.reason = why;
      if (part < 1) r.reason += "; cells of " + fmt_shortest(sizes.size_fault) + " m at the faults, because with " + fmt_shortest(o.size_fault) + " m: " + first;
      return r;
    } catch (const Error& e) {
      if (e.code() != ErrorCode::Build) throw;
      if (first.empty()) first = e.what();
      if (part == 0.8) throw Error(ErrorCode::Build, first);
    }
  }
  throw Error(ErrorCode::Build, first);
}

FaultCoordinates fault_coordinates(const Model& m, int fault) {
  const FaultSurfacePoints f(m, fault);
  // down the dip, horizontal distance and depth grow together, so their sum also serves flat faults
  return [r = f.info().ref_point, s = f.strike(), h = f.across()](const Vec3& p) { return Point2{dot(p - r, s), dot(p - r, h) - p.z}; };
}

namespace {
/// Faults seen from the cells of a mesh.
struct FaultViews {
  std::vector<FaultSurfacePoints> of;
  explicit FaultViews(const Model& m) {
    for (std::size_t f = 0; f < m.info().faults.size(); ++f) of.emplace_back(m, static_cast<int>(f));
  }
  /// The distance of fault f at p, seen towards `middle`, a point inside a cell. A thin cell beside a curved fault can lead
  /// from a corner on that fault to its middle by way of the other side, where older faults lie elsewhere: p is looked at
  /// from the side of every other fault through p on which the middle lies.
  double seen(std::size_t f, const Vec3& p, const Vec3& middle) const {
    Vec3 to = normalized(middle - p);
    std::vector<std::size_t> near;
    for (std::size_t g = 0; g < of.size(); ++g)
      if (g != f && std::fabs(of[g].distance(p + to * 1e-6)) < 1e-5) near.push_back(g);
    for (int pass = 0; pass < 10; ++pass) {
      bool good = true;
      for (std::size_t g : near) {
        const double side = of[g].distance(middle) > 0 ? 1.0 : -1.0;
        if (of[g].distance(p + to * 1e-6) * side > 0) continue;
        const double e = 0.002;
        const Vec3 q = p + normalized(middle - p) * (10 * e);
        const Vec3 up = normalized(Vec3{of[g].distance(q + Vec3{e, 0, 0}) - of[g].distance(q - Vec3{e, 0, 0}), of[g].distance(q + Vec3{0, e, 0}) - of[g].distance(q - Vec3{0, e, 0}),
                                        of[g].distance(q + Vec3{0, 0, e}) - of[g].distance(q - Vec3{0, 0, e})}) * side;
        to = normalized(to + up * std::max(0.02, 0.05 - dot(to, up)));
        good = false;
      }
      if (good) break;
    }
    return of[f].level(p, to);
  }
  /// A point inside a cell on its side of the faults on which it has corners. That is its middle; but where that of a thin
  /// cell lies beyond a curved fault, the corner furthest from the fault tells the side, and a point close to it is taken.
  Vec3 inside(const VolumeMesh& v, std::size_t c, const std::function<double(std::size_t, std::size_t)>& distance) const {
    const Vec3 centre = cell_centre(v, static_cast<int>(c));
    std::vector<std::pair<std::size_t, bool>> sides;
    std::size_t from = v.start[c];
    bool beyond = false;
    for (std::size_t f = 0; f < of.size(); ++f) {
      double least = 1e300, most = 0;
      std::size_t far = v.start[c];
      for (std::size_t q = v.start[c]; q < v.start[c + 1]; ++q) {
        const double d = distance(f, q);
        least = std::min(least, std::fabs(d));
        if (std::fabs(d) > std::fabs(most)) { most = d; far = q; }
      }
      if (least > 1e-6 || std::fabs(most) < 1e-6) continue;
      sides.push_back({f, most > 0});
      if ((of[f].distance(centre) > 0) != (most > 0)) { beyond = true; from = far; }
    }
    if (!beyond) return centre;
    const Vec3 corner = v.nodes[static_cast<std::size_t>(v.cell_nodes[from])];
    for (double w : {0.5, 0.25, 0.1, 0.03, 0.01, 0.003}) {
      const Vec3 p = corner + (centre - corner) * w;
      if (std::all_of(sides.begin(), sides.end(), [&](auto& g) { return (of[g.first].distance(p) > 0) == g.second; })) return p;
    }
    return centre;
  }
};
}  // namespace

CleanFaults clean_faults(const Model& m, const VolumeMesh& v) {
  CleanFaults r;
  const std::size_t nf = m.info().faults.size(), nh = m.info().horizons.size();
  // Every corner is looked at from just inside its cell: on a fault that shifts another one, rounding would
  // decide which part of the shifted fault is meant.
  std::vector<Vec3> mid(v.cells()), in(v.cell_nodes.size()), further(v.cell_nodes.size());
  for (std::size_t c = 0; c < v.cells(); ++c) {
    mid[c] = cell_centre(v, static_cast<int>(c));
    for (std::size_t q = v.start[c]; q < v.start[c + 1]; ++q) {
      const Vec3 p = v.nodes[static_cast<std::size_t>(v.cell_nodes[q])];
      in[q] = p + normalized(mid[c] - p) * 1e-6;
      further[q] = p + normalized(mid[c] - p) * 2e-6;
    }
  }
  std::vector<std::vector<double>> dist(nf), ext(nf);  // of every corner of every cell
  parallel_for(nf, 1, [&](std::size_t f, std::size_t end) {
    for (; f < end; ++f) {
      FaultEval e;
      m.evaluate_fault_geometry(static_cast<int>(f), in, e);
      dist[f] = e.distance;
      ext[f] = e.extent;
      std::vector<std::size_t> near;  // carried back to the corner, which matters close to the fault only
      std::vector<Vec3> p;
      for (std::size_t q = 0; q < in.size(); ++q)
        if (std::fabs(dist[f][q]) < 0.01) { near.push_back(q); p.push_back(further[q]); }
      m.evaluate_fault_geometry(static_cast<int>(f), p, e);
      for (std::size_t k = 0; k < near.size(); ++k) dist[f][near[k]] = 2 * dist[f][near[k]] - e.distance[k];
    }
  });
  const FaultViews faults(m);
  for (std::size_t c = 0; c < v.cells(); ++c) {
    const Vec3 p = faults.inside(v, c, [&](std::size_t f, std::size_t q) { return dist[f][q]; });
    if (p == mid[c]) continue;
    mid[c] = p;
    for (std::size_t q = v.start[c]; q < v.start[c + 1]; ++q) {
      const Vec3 n = v.nodes[static_cast<std::size_t>(v.cell_nodes[q])], to = normalized(p - n);
      in[q] = n + to * 1e-6;
      further[q] = n + to * 2e-6;
      for (std::size_t f = 0; f < nf; ++f) dist[f][q] = 2 * faults.of[f].distance(in[q]) - faults.of[f].distance(further[q]);
    }
  }
  for (auto& w : v.walls)
    for (int n : corners(w))
      for (std::size_t q = v.start[static_cast<std::size_t>(w.cell)]; q < v.start[static_cast<std::size_t>(w.cell) + 1]; ++q)
        if (v.cell_nodes[q] == n) {
          const auto f = static_cast<std::size_t>(w.fault);
          double d = std::fabs(dist[f][q]);
          const Vec3 p = v.nodes[static_cast<std::size_t>(n)], &middle = mid[static_cast<std::size_t>(w.cell)];
          if (d > 1e-7) d = std::fabs(faults.of[f].level(p, normalized(middle - p)));
          if (d > 1e-7) d = std::min(d, std::fabs(faults.seen(f, p, middle)));
          r.max_distance = std::max(r.max_distance, d);
        }
  // faults: a cell with corners on both sides, where the fault moves rock
  for (std::size_t c = 0; c < v.cells(); ++c) {
    bool cut = false;
    for (std::size_t f = 0; f < nf && !cut; ++f) {
      const std::size_t first = v.start[c], n = v.start[c + 1] - first;
      double d[8];
      auto crossed = [&] {
        Vec3 at;
        int cuts = 0;
        for (std::size_t a = 0; a < n; ++a)
          for (std::size_t b = 0; b < n; ++b)
            if (d[a] < -1e-6 && d[b] > 1e-6) { at += in[first + a] + (in[first + b] - in[first + a]) * (d[a] / (d[a] - d[b])); ++cuts; }
        if (!cuts) return false;
        at = at / static_cast<double>(cuts);
        return faults.of[f].extent(at) < 1 && faults.of[f].moves(at);
      };
      for (std::size_t a = 0; a < n; ++a) d[a] = dist[f][first + a];
      if (!crossed()) continue;
      for (std::size_t a = 0; a < n; ++a) d[a] = faults.seen(f, v.nodes[static_cast<std::size_t>(v.cell_nodes[first + a])], mid[c]);
      cut = crossed();
    }
    if (cut && !r.crossing_fault) r.where = mid[c];
    r.crossing_fault += cut;
  }
  // units: every corner lies within 0.02 m of the unit of its cell (a mesh may close parts of a layer thinner
  // than 0.01 m). Horizon values can jump at a fault or an erosion surface, so each corner is looked at from
  // just inside the cell, and 0.02 m above and below.
  if (nh == 0) return r;
  EvalResult seen, own;
  m.evaluate(mid, kEvalBlock, seen);
  std::vector<Vec3> p(v.cell_nodes.size());
  std::map<BlockCode, std::vector<std::size_t>> forced;  // corners on a fault, by the block of their cell
  for (std::size_t c = 0; c < v.cells(); ++c)
    for (std::size_t q = v.start[c]; q < v.start[c + 1]; ++q) {
      const auto n = static_cast<std::size_t>(v.cell_nodes[q]);
      p[q] = v.nodes[n] + normalized(mid[c] - v.nodes[n]) * 1e-4;
      for (std::size_t f = 0; f < nf; ++f)
        if (std::fabs(dist[f][q]) <= 1e-6 && ext[f][q] <= 1) {
          forced[seen.block[c]].push_back(q);
          break;
        }
    }
  std::vector<char> below_top(p.size(), 0), above_base(p.size(), 0);  // where a unit is missing, both hold only at its two sides
  std::vector<Vec3> at, shifted(p.size());
  std::vector<double> s;
  for (double up : {0.0, 0.02, -0.02}) {
    for (std::size_t q = 0; q < p.size(); ++q) shifted[q] = p[q] + Vec3{0, 0, up};
    m.evaluate(shifted, kEvalScalars, own);
    for (auto& [code, list] : forced) {
      at.clear();
      for (std::size_t q : list) at.push_back(shifted[q]);
      s.resize(list.size());
      for (std::size_t h = 0; h < nh; ++h) {
        m.scalar_in_block(at, code, static_cast<int>(h), s);
        for (std::size_t k = 0; k < list.size(); ++k) own.scalar[h * own.n + list[k]] = s[k];
      }
    }
    for (std::size_t c = 0; c < v.cells(); ++c)
      for (std::size_t q = v.start[c]; q < v.start[c + 1]; ++q) {
        const auto u = static_cast<std::size_t>(v.cell_unit[c]);
        if (u == 0 || own.s(u - 1, q) <= 1e-3) below_top[q] = 1;
        bool above = true;
        for (std::size_t h = u; h < nh; ++h) above = above && own.s(h, q) >= -1e-3;
        if (above) above_base[q] = 1;
      }
  }
  for (std::size_t c = 0; c < v.cells(); ++c) {
    bool out = false;
    for (std::size_t q = v.start[c]; q < v.start[c + 1]; ++q) out = out || !below_top[q] || !above_base[q];
    if (out && !r.crossing_unit && !r.crossing_fault) r.where = mid[c];
    r.crossing_unit += out;
  }
  return r;
}

FaultCoordinates fitted_plane_coordinates(const VolumeMesh& m, int fault) {
  std::set<int> on;
  for (auto& w : m.walls)
    if (w.fault == fault)
      for (int n : corners(w)) on.insert(n);
  if (on.size() < 3) throw Error(ErrorCode::Build, "fault " + std::to_string(fault) + " has no walls in the mesh");
  std::vector<Vec3> pts;
  for (int n : on) pts.push_back(m.nodes[static_cast<std::size_t>(n)]);
  Vec3 mean;
  const Vec3 n = fitted_normal(pts, mean);
  Vec3 strike = cross({0, 0, 1}, n);
  strike = norm(strike) > 1e-9 ? normalized(strike) : Vec3{1, 0, 0};
  const Vec3 down = normalized(cross(n, strike)) * -1.0;  // down the plane
  return [mean, strike, down](const Vec3& p) { return Point2{dot(p - mean, strike), dot(p - mean, down)}; };
}

OverlapResult overlap_polygons(const VolumeMesh& m, int fault, const FaultCoordinates& uv, const Model* model) {
  struct Face {
    int index;
    std::vector<Point2> p;  // counter-clockwise in fault coordinates
    std::vector<std::vector<Point2>> part;  // the face, or the triangles into which corners of the other wall divide it
    std::vector<double> sign;  // of the parts: -1 where a thin face folds over itself that way
    double flat, factor;    // area in fault coordinates; true area / that
    Vec3 normal;            // from the footwall to the hanging wall
    double lo[2], hi[2], covered = 0;
  };
  std::vector<Face> wall[2];
  for (std::size_t k = 0; k < m.walls.size(); ++k) {
    const auto& w = m.walls[k];
    if (w.fault != fault) continue;
    const auto c = corners(w);
    if (c.size() < 3) continue;
    Face f;
    f.index = static_cast<int>(k);
    for (int n : c) f.p.push_back(uv(m.nodes[static_cast<std::size_t>(n)]));
    double a = area(f.p);
    if (a < 0) {
      std::reverse(f.p.begin(), f.p.end());
      a = -a;
    }
    const Vec3 va = vector_area(m, c);
    const double t = norm(va);
    if (!(t > 0)) continue;
    if (!(a > 1e-9 * t)) throw Error(ErrorCode::Build, "a wall face has no area in the coordinates of its fault, near " + place(m.nodes[static_cast<std::size_t>(c[0])]));
    f.flat = a;
    f.factor = t / a;
    f.normal = va / t;
    // the outward normal of a footwall cell points to the hanging wall
    const Vec3 out = m.nodes[static_cast<std::size_t>(c[0])] - cell_centre(m, w.cell);
    if ((dot(f.normal, out) < 0) != (w.wall == 1)) f.normal = f.normal * -1.0;
    for (int d = 0; d < 2; ++d) {
      f.lo[d] = 1e300;
      f.hi[d] = -1e300;
      for (auto& q : f.p) {
        f.lo[d] = std::min(f.lo[d], q[static_cast<std::size_t>(d)]);
        f.hi[d] = std::max(f.hi[d], q[static_cast<std::size_t>(d)]);
      }
    }
    wall[w.wall].push_back(std::move(f));
  }
  OverlapResult r;
  if (wall[0].empty() && wall[1].empty()) return r;
  // Where a curved fault ends on a side of the block or on another fault, each wall follows the curve with corners of its
  // own. There the outer edge of a face runs through all corners on that curve, or gaps would stay between the straight
  // edges of the two walls. This needs the model.
  struct Edge { int a, b; std::size_t face; int next; };  // next: the fault whose wall begins there, or -1
  std::vector<Edge> outer[2];
  std::vector<std::pair<double, std::size_t>> ends[2];  // x of an end of an outer edge; 2 * edge + end
  const auto node = [&](int n) { return m.nodes[static_cast<std::size_t>(n)]; };
  std::array<Vec3, 2> block_ends{Vec3{1e300, 1e300, 1e300}, Vec3{-1e300, -1e300, -1e300}};  // of the block
  for (auto& p : m.nodes) {
    block_ends[0] = {std::min(block_ends[0].x, p.x), std::min(block_ends[0].y, p.y), std::min(block_ends[0].z, p.z)};
    block_ends[1] = {std::max(block_ends[1].x, p.x), std::max(block_ends[1].y, p.y), std::max(block_ends[1].z, p.z)};
  }
  std::optional<FaultViews> faults;
  std::map<std::pair<int, int>, int> next;
  if (model) {
    faults.emplace(*model);
    std::set<int> own;
    for (auto& w : wall)
      for (auto& f : w)
        for (int c : corners(m.walls[static_cast<std::size_t>(f.index)])) own.insert(c);
    for (auto& w : m.walls) {
      if (w.fault == fault) continue;
      const auto c = corners(w);
      for (std::size_t i = 0; i < c.size(); ++i)
        if (own.count(c[i]) && own.count(c[(i + 1) % c.size()])) next.emplace(std::minmax(c[i], c[(i + 1) % c.size()]), w.fault);
    }
  }
  for (int side = 0; side < 2 && model; ++side) {
    std::map<std::pair<int, int>, std::pair<int, std::size_t>> count;
    for (std::size_t k = 0; k < wall[side].size(); ++k) {
      const auto c = corners(m.walls[static_cast<std::size_t>(wall[side][k].index)]);
      for (std::size_t i = 0; i < c.size(); ++i) {
        const auto it = count.emplace(std::minmax(c[i], c[(i + 1) % c.size()]), std::pair{0, k}).first;
        ++it->second.first;
      }
    }
    for (auto& [e, n] : count)
      if (n.first == 1) {
        ends[side].push_back({node(e.first).x, 2 * outer[side].size()});
        ends[side].push_back({node(e.second).x, 2 * outer[side].size() + 1});
        const auto it = next.find(e);
        outer[side].push_back({e.first, e.second, n.second, it == next.end() ? -1 : it->second});
      }
    std::sort(ends[side].begin(), ends[side].end());
  }
  for (int side = 0; side < 2; ++side) {
    std::map<std::size_t, std::map<std::pair<int, int>, std::vector<std::pair<double, Point2>>>> between;  // face -> edge -> places along it
    for (auto& e : outer[side]) {
      const Vec3 A = node(e.a), B = node(e.b), d = B - A;
      const double l = norm(d), slack = 0.05 * l;
      std::vector<std::pair<double, Point2>> list;
      std::vector<std::size_t> on;  // the faults that the edge lies on
      Vec3 inner;
      bool known = false;
      for (int from = 0; from < 2; ++from) {  // an older fault that ends on this one leaves a seam in one wall
        auto it = std::lower_bound(ends[from].begin(), ends[from].end(), std::pair{std::min(A.x, B.x) - slack, std::size_t{0}});
        for (; it != ends[from].end() && it->first <= std::max(A.x, B.x) + slack; ++it) {
          const auto& o = outer[from][it->second / 2];
          if (o.next != e.next) continue;
          const Vec3 P = node(it->second % 2 ? o.b : o.a);
          const double w = dot(P - A, d) / (l * l), off = norm(A + d * w - P);
          if (!(w > 1e-9 && w < 1 - 1e-9) || off < 1e-7 * l || off > 0.1 * l) continue;
          if (!known) {
            const auto c = static_cast<std::size_t>(m.walls[static_cast<std::size_t>(wall[side][e.face].index)].cell);
            auto distance = [&](std::size_t f, const Vec3& p) { return faults->of[f].level(p, normalized(cell_centre(m, static_cast<int>(c)) - p)); };
            inner = faults->inside(m, c, [&](std::size_t f, std::size_t q) { return distance(f, node(m.cell_nodes[q])); });
            on.push_back(static_cast<std::size_t>(fault));
            if (e.next >= 0) on.push_back(static_cast<std::size_t>(e.next));
            known = true;
          }
          // on a side of the block, which is upright; an edge on the fault alone is one of its tip line, where both walls meet
          auto beside = [&](double Vec3::*x) {
            return std::any_of(block_ends.begin(), block_ends.end(), [&](const Vec3& c) { return std::fabs(A.*x - c.*x) < 1e-9 && std::fabs(B.*x - c.*x) < 1e-9 && std::fabs(P.*x - c.*x) < 1e-9; });
          };
          if (on.size() < 2 && !beside(&Vec3::x) && !beside(&Vec3::y)) continue;
          if (!std::all_of(on.begin(), on.end(), [&](std::size_t f) { return std::fabs(faults->seen(f, P, inner)) < 1e-6; })) continue;
          list.push_back({w, uv(P)});
        }
      }
      if (list.empty()) continue;
      std::sort(list.begin(), list.end());
      list.erase(std::unique(list.begin(), list.end(), [](auto& p, auto& q) { return q.first - p.first < 1e-9; }), list.end());
      between[e.face][{e.a, e.b}] = std::move(list);
    }
    for (auto& [k, edges] : between) {
      auto& f = wall[side][k];
      const auto c = corners(m.walls[static_cast<std::size_t>(f.index)]);
      std::vector<Point2> round;
      for (std::size_t i = 0; i < c.size(); ++i) {
        round.push_back(uv(node(c[i])));
        const int p = c[i], q = c[(i + 1) % c.size()];
        const auto it = edges.find(std::minmax(p, q));
        if (it == edges.end()) continue;
        auto list = it->second;
        if (p > q) std::reverse(list.begin(), list.end());
        for (auto& g : list) round.push_back(g.second);
      }
      if (area(round) < 0) std::reverse(round.begin(), round.end());
      // into triangles, ear by ear, the fattest first
      std::vector<std::vector<Point2>> part;
      double sum = 0;
      auto cross2 = [](const Point2& a, const Point2& b, const Point2& c) { return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]); };
      while (round.size() >= 3) {
        const std::size_t n = round.size();
        std::size_t best = n;
        double most = 0;
        for (std::size_t i = 0; i < n; ++i) {
          const Point2 &a = round[(i + n - 1) % n], &b = round[i], &c = round[(i + 1) % n];
          const double s = cross2(a, b, c);
          if (!(s > 0)) continue;
          bool ear = true;
          for (std::size_t k = 0; k < n && ear; ++k)
            if (k != i && k != (i + 1) % n && k != (i + n - 1) % n) ear = !(cross2(a, b, round[k]) >= 0 && cross2(b, c, round[k]) >= 0 && cross2(c, a, round[k]) >= 0);
          const double l = std::max({std::hypot(b[0] - a[0], b[1] - a[1]), std::hypot(c[0] - b[0], c[1] - b[1]), std::hypot(a[0] - c[0], a[1] - c[1])});
          if (ear && s / (l * l) > most) { most = s / (l * l); best = i; }
        }
        if (best == n) break;
        part.push_back({round[(best + n - 1) % n], round[best], round[(best + 1) % n]});
        sum += area(part.back());
        round.erase(round.begin() + static_cast<std::ptrdiff_t>(best));
      }
      std::vector<double> sign(part.size(), 1.0);
      for (std::size_t i = 1; i + 1 < round.size(); ++i) {  // what is left is folded
        std::vector<Point2> p{round[0], round[i], round[i + 1]};
        const double a = area(p);
        if (a == 0) continue;
        if (a < 0) std::reverse(p.begin(), p.end());
        part.push_back(std::move(p));
        sign.push_back(a > 0 ? 1.0 : -1.0);
        sum += a;
      }
      if (!(sum > 0)) continue;
      f.sign = std::move(sign);
      f.part = std::move(part);
      f.factor *= f.flat / sum;
      f.flat = sum;
      for (auto& piece : f.part)
        for (auto& q : piece)
        for (int j = 0; j < 2; ++j) {
          f.lo[j] = std::min(f.lo[j], q[static_cast<std::size_t>(j)]);
          f.hi[j] = std::max(f.hi[j], q[static_cast<std::size_t>(j)]);
        }
    }
    for (auto& f : wall[side])
      if (f.part.empty()) { f.part.push_back(f.p); f.sign.push_back(1.0); }
  }
  // A fault shifted by a younger one is in several pieces, which can overlap in these coordinates. Pieces are
  // groups of faces that share edges; each belongs with the pieces of the other wall that lie closest to it.
  std::vector<int> piece[2];
  int pieces[2] = {0, 0};
  for (int side = 0; side < 2; ++side) {
    auto& W = wall[side];
    std::vector<int> up(W.size());
    std::iota(up.begin(), up.end(), 0);
    auto find = [&](int k) { while (up[static_cast<std::size_t>(k)] != k) k = up[static_cast<std::size_t>(k)]; return k; };
    std::map<std::pair<int, int>, int> edge;
    for (std::size_t k = 0; k < W.size(); ++k) {
      const auto c = corners(m.walls[static_cast<std::size_t>(W[k].index)]);
      for (std::size_t i = 0; i < c.size(); ++i) {
        const auto [it, fresh] = edge.emplace(std::minmax(c[i], c[(i + 1) % c.size()]), static_cast<int>(k));
        if (fresh) continue;
        const int p = find(it->second), q = find(static_cast<int>(k));
        up[static_cast<std::size_t>(std::max(p, q))] = std::min(p, q);
      }
    }
    std::map<int, int> number;
    for (std::size_t k = 0; k < W.size(); ++k) piece[side].push_back(number.emplace(find(static_cast<int>(k)), static_cast<int>(number.size())).first->second);
    pieces[side] = static_cast<int>(number.size());
  }
  // candidates: faces of wall 1 sorted by their start along strike
  auto& W1 = wall[1];
  std::vector<std::size_t> order(W1.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return W1[a].lo[0] != W1[b].lo[0] ? W1[a].lo[0] < W1[b].lo[0] : a < b; });
  double widest = 0;
  for (auto& f : W1) widest = std::max(widest, f.hi[0] - f.lo[0]);
  struct Pair { std::size_t a, b; std::vector<Point2> p; double s, sign; };
  std::vector<Pair> found;
  for (std::size_t ia = 0; ia < wall[0].size(); ++ia) {
    const auto& a = wall[0][ia];
    auto it = std::lower_bound(order.begin(), order.end(), a.lo[0] - widest, [&](std::size_t k, double v) { return W1[k].lo[0] < v; });
    std::vector<std::size_t> hit;
    for (; it != order.end() && W1[*it].lo[0] < a.hi[0]; ++it) {
      const auto& b = W1[*it];
      if (b.hi[0] > a.lo[0] && b.lo[1] < a.hi[1] && b.hi[1] > a.lo[1]) hit.push_back(*it);
    }
    std::sort(hit.begin(), hit.end());
    for (std::size_t k : hit) {
      const auto& b = W1[k];
      for (std::size_t i = 0; i < a.part.size(); ++i)
        for (std::size_t j = 0; j < b.part.size(); ++j) {
          auto p = clip(a.part[i], b.part[j]);
          if (p.size() < 3) continue;
          const double s = area(p);
          if (!(s > 1e-12 * std::min(a.flat, b.flat))) continue;
          found.push_back({ia, k, std::move(p), s, a.sign[i] * b.sign[j]});
        }
    }
  }
  std::vector<char> joined(static_cast<std::size_t>(pieces[0] * pieces[1]), 1);
  auto at = [&](int i, int j) { return static_cast<std::size_t>(i * pieces[1] + j); };
  if (!model && (pieces[0] > 1 || pieces[1] > 1)) {  // the model tells it below
    // mean distance between the two pieces where they overlap, across the fault
    std::vector<double> gap(joined.size(), 0), size(joined.size(), 0);
    for (auto& o : found) {
      const auto &a = wall[0][o.a], &b = W1[o.b];
      const Vec3 pa = m.nodes[static_cast<std::size_t>(m.walls[static_cast<std::size_t>(a.index)].node[0])], pb = m.nodes[static_cast<std::size_t>(m.walls[static_cast<std::size_t>(b.index)].node[0])];
      const auto k = at(piece[0][o.a], piece[1][o.b]);
      gap[k] += o.s * dot(pb - pa, normalized(a.normal + b.normal));
      size[k] += o.s;
    }
    std::fill(joined.begin(), joined.end(), 0);
    auto distance = [&](int i, int j) { return size[at(i, j)] > 0 ? std::fabs(gap[at(i, j)] / size[at(i, j)]) : 1e300; };
    // one piece can face several that lie in the same surface: all that are about as close as the closest
    auto close = [](double d, double best) { return d < 1e300 && d <= 1e-3 + 4 * best; };
    for (int i = 0; i < pieces[0]; ++i) {
      double best = 1e300;
      for (int j = 0; j < pieces[1]; ++j) best = std::min(best, distance(i, j));
      for (int j = 0; j < pieces[1]; ++j)
        if (close(distance(i, j), best)) joined[at(i, j)] = 1;
    }
    for (int j = 0; j < pieces[1]; ++j) {
      double best = 1e300;
      for (int i = 0; i < pieces[0]; ++i) best = std::min(best, distance(i, j));
      for (int i = 0; i < pieces[0]; ++i)
        if (close(distance(i, j), best)) joined[at(i, j)] = 1;
    }
  }
  for (auto& q : found)
    if (!joined[at(piece[0][q.a], piece[1][q.b])]) q.s = 0;
  // Parts that a younger fault put one over the other can still hang together somewhere else. Where a face meets two faces
  // in the same place, its partner is the one on the same side of the younger faults, or without a model the nearer one.
  std::map<int, Vec3> middles;
  auto inside = [&](const Face& f) {
    const int cell = m.walls[static_cast<std::size_t>(f.index)].cell;
    const auto it = middles.find(cell);
    if (it != middles.end()) return it->second;
    const Vec3 c = cell_centre(m, cell);
    return middles[cell] = faults->inside(m, static_cast<std::size_t>(cell), [&](std::size_t k, std::size_t q) { const Vec3 p = node(m.cell_nodes[q]); return faults->of[k].level(p, normalized(c - p)); });
  };
  auto apart = [&](const Pair& p, const Vec3& at) {
    if (!model) return false;
    const Vec3 a = inside(wall[0][p.a]), b = inside(W1[p.b]);
    for (std::size_t g = 0; g < faults->of.size(); ++g)
      if (abutted_fault(*model, static_cast<int>(g)) != fault &&  // one that ends here moves the rock of one wall only
          model->info().faults[g].age > model->info().faults[static_cast<std::size_t>(fault)].age && (faults->of[g].distance(a) > 0) != (faults->of[g].distance(b) > 0) && faults->of[g].extent(at) < 1.5) return true;
    return false;
  };
  auto lift = [&](const Face& f, const Point2& c) {  // the point of a face above a place in fault coordinates
    const auto n = corners(m.walls[static_cast<std::size_t>(f.index)]);
    const Vec3 p[3] = {m.nodes[static_cast<std::size_t>(n[0])], m.nodes[static_cast<std::size_t>(n[1])], m.nodes[static_cast<std::size_t>(n[2])]};
    const Point2 o = uv(p[0]), i = uv(p[1]), j = uv(p[2]);
    const double a = i[0] - o[0], b = j[0] - o[0], d = i[1] - o[1], e = j[1] - o[1], det = a * e - b * d, x = c[0] - o[0], y = c[1] - o[1];
    return p[0] + (p[1] - p[0]) * ((x * e - b * y) / det) + (p[2] - p[0]) * ((a * y - x * d) / det);
  };
  for (int side = 0; side < 2; ++side) {
    std::vector<std::vector<std::size_t>> of(wall[side].size());
    for (std::size_t k = 0; k < found.size(); ++k)
      if (found[k].s > 0) of[side ? found[k].b : found[k].a].push_back(k);
    for (std::size_t f = 0; f < of.size(); ++f) {
      double sum = 0;
      for (std::size_t k : of[f]) sum += found[k].s * found[k].sign;
      if (sum <= wall[side][f].flat * (1 + 1e-9)) continue;
      for (std::size_t i = 0; i < of[f].size(); ++i)
        for (std::size_t j = i + 1; j < of[f].size(); ++j) {
          Pair &p = found[of[f][i]], &q = found[of[f][j]];
          if (!(p.s > 0 && q.s > 0)) continue;
          const auto both = clip(p.p, q.p);
          if (both.size() < 3 || !(area(both) > 1e-9 * wall[side][f].flat)) continue;
          Point2 c{0, 0};
          for (auto& v : both) { c[0] += v[0] / static_cast<double>(both.size()); c[1] += v[1] / static_cast<double>(both.size()); }
          const Vec3 own = lift(wall[side][f], c);
          const bool ap = apart(p, own), aq = apart(q, own);
          if (ap != aq) (ap ? p : q).s = 0;
          if (model) continue;  // the shares that are covered tell the rest
          const double dp = norm(lift(side ? wall[0][p.a] : W1[p.b], c) - own), dq = norm(lift(side ? wall[0][q.a] : W1[q.b], c) - own);
          (dp <= dq ? q : p).s = 0;
        }
    }
  }
  for (auto& q : found) {
    if (!(q.s > 0)) continue;
    auto &a = wall[0][q.a], &b = W1[q.b];
    a.covered += q.s * q.sign;
    b.covered += q.s * q.sign;
    if (q.sign < 0) continue;
    Overlap o;
    o.fault = fault;
    o.face0 = a.index;
    o.face1 = b.index;
    o.polygon = std::move(q.p);
    for (auto [face, to] : {std::pair{a.index, &o.corners0}, {b.index, &o.corners1}})
      for (std::size_t c = 0; c < 4; ++c)
        if (const int n = m.walls[static_cast<std::size_t>(face)].node[c]; n >= 0) (*to)[c] = uv(m.nodes[static_cast<std::size_t>(n)]);
    o.area_factor = 0.5 * (a.factor + b.factor);
    o.normal = normalized(a.normal + b.normal);
    r.overlaps.push_back(std::move(o));
  }
  for (auto& w : wall)
    for (auto& f : w) r.uncovered = std::max(r.uncovered, std::fabs(f.covered / f.flat - 1));
  return r;
}

std::vector<int> open_walls(VolumeMesh& m, const std::vector<WallFace>& faces) {
  std::vector<int> source(m.nodes.size());
  std::iota(source.begin(), source.end(), 0);
  if (faces.empty()) return source;
  // the two cells of every fault face
  const auto all = all_cell_faces(m);
  auto cells_of = [&](const std::array<int, 4>& key) {
    auto a = std::lower_bound(all.begin(), all.end(), key, [](const CellFace& f, const std::array<int, 4>& k) { return f.key < k; });
    auto b = a;
    while (b != all.end() && b->key == key) ++b;
    return std::pair{a, b};
  };
  std::map<std::array<int, 4>, int> fault_of;
  std::map<int, std::vector<Vec3>> points;
  std::set<int> on;
  for (auto& f : faces) {
    const auto [a, b] = cells_of(face_key(f.node));
    if (b - a != 2)
      throw Error(ErrorCode::Build, "a face of the shared surface of fault " + (static_cast<std::size_t>(f.fault) < m.fault_names.size() ? m.fault_names[static_cast<std::size_t>(f.fault)] : std::to_string(f.fault)) +
                                        " does not lie between two cells, near " + place(m.nodes[static_cast<std::size_t>(f.node[0])]));
    if (!fault_of.emplace(face_key(f.node), f.fault).second) throw Error(ErrorCode::Build, "a fault face is listed twice, near " + place(m.nodes[static_cast<std::size_t>(f.node[0])]));
    for (int n : corners(f)) {
      on.insert(n);
      points[f.fault].push_back(m.nodes[static_cast<std::size_t>(n)]);
    }
  }
  std::map<int, Vec3> up;  // per fault: from the footwall to the hanging wall
  for (auto& [f, p] : points) {
    Vec3 mean;
    up[f] = fitted_normal(p, mean);
  }
  // cells around every fault node, and the pairs of them joined by a face that is no fault
  std::map<int, std::vector<int>> around;
  for (std::size_t c = 0; c < m.cells(); ++c)
    for (std::size_t q = m.start[c]; q < m.start[c + 1]; ++q)
      if (on.count(m.cell_nodes[q])) around[m.cell_nodes[q]].push_back(static_cast<int>(c));
  std::map<int, std::vector<std::pair<int, int>>> joined;
  for (std::size_t i = 0; i + 1 < all.size(); ++i)
    if (all[i].key == all[i + 1].key && !fault_of.count(all[i].key))
      for (int n : all[i].key)
        if (n >= 0 && on.count(n)) joined[n].push_back({all[i].cell, all[i + 1].cell});
  const std::vector<int> before = m.cell_nodes;
  for (int n : on) {
    auto& cells = around[n];
    std::sort(cells.begin(), cells.end());
    cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    std::map<int, int> group;  // cell -> lowest cell of its group
    for (int c : cells) group[c] = c;
    auto find = [&](int c) {
      while (group[c] != c) c = group[c];
      return c;
    };
    for (auto [a, b] : joined[n]) {
      const int ra = find(a), rb = find(b);
      if (ra != rb) group[std::max(ra, rb)] = std::min(ra, rb);
    }
    std::map<int, int> copy;  // the group of the lowest cell keeps the node
    for (int c : cells) {
      const int g = find(c);
      if (!copy.count(g)) {
        if (copy.empty()) {
          copy[g] = n;
        } else {
          copy[g] = static_cast<int>(m.nodes.size());
          m.nodes.push_back(Vec3(m.nodes[static_cast<std::size_t>(n)]));
          source.push_back(n);
        }
      }
      for (std::size_t q = m.start[static_cast<std::size_t>(c)]; q < m.start[static_cast<std::size_t>(c) + 1]; ++q)
        if (before[q] == n) m.cell_nodes[q] = copy[g];
    }
  }
  // the walls, each face with the nodes of its own cell
  for (auto& f : faces) {
    const auto [a, b] = cells_of(face_key(f.node));
    (void)b;
    Vec3 n = normalized(vector_area(m, corners(f)));
    if (dot(n, up[f.fault]) < 0) n = n * -1.0;
    const Vec3 at = m.nodes[static_cast<std::size_t>(f.node[0])];
    for (int k = 0; k < 2; ++k) {
      const CellFace& cf = *(a + k);
      WallFace w = f;
      w.cell = cf.cell;
      w.wall = dot(cell_centre(m, cf.cell) - at, n) > 0 ? 1 : 0;
      const std::size_t s = m.start[static_cast<std::size_t>(cf.cell)];
      for (int& node : w.node) {
        if (node < 0) continue;
        for (std::size_t q = s; q < m.start[static_cast<std::size_t>(cf.cell) + 1]; ++q)
          if (before[q] == node) {
            node = m.cell_nodes[q];
            break;
          }
      }
      m.walls.push_back(w);
    }
  }
  return source;
}

}  // namespace stratonix::repr

STRATONIX_REGISTER(mesher_layered, ::stratonix::registry::Kind::Mesher, "layered", "1.0.0",
                   "Layered prisms on pillars that follow the faults",
                   [] { return std::make_unique<::stratonix::repr::LayeredMesher>(); })
STRATONIX_REGISTER(mesher_cut_tetrahedra, ::stratonix::registry::Kind::Mesher, "cut_tetrahedra", "1.0.0",
                   "Tetrahedra cut by the faults, then by the horizons in every fault block",
                   [] { return std::make_unique<::stratonix::repr::CutTetrahedraMesher>(); })
