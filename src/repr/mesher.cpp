// Unstructured meshes with clean faults (STX-TN-19 section 5): opening of fault walls and overlap
// polygons (part GM-2). The generators follow in GM-3 and GM-4.
#include "stratonix/repr/mesher.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>

#include "stratonix/core/error.hpp"
#include "stratonix/core/linalg.hpp"
#include "stratonix/core/util.hpp"

namespace stratonix::repr {
namespace {
using Point2 = std::array<double, 2>;

[[noreturn]] void todo(const char* f, const char* part) {
  throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part " + part + " (STX-TN-19)");
}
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

MeshResult generate_mesh(const Model&, const MesherOptions& o) { todo("generate_mesh", o.mesher == "cut_tetrahedra" ? "GM-4" : "GM-3"); }
FaultCoordinates fault_coordinates(const Model&, int) { todo("fault_coordinates", "GM-3"); }
CleanFaults clean_faults(const Model&, const VolumeMesh&) { todo("clean_faults", "GM-3"); }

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

OverlapResult overlap_polygons(const VolumeMesh& m, int fault, const FaultCoordinates& uv) {
  struct Face {
    int index;
    std::vector<Point2> p;  // counter-clockwise in fault coordinates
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
  // candidates: faces of wall 1 sorted by their start along strike
  auto& W1 = wall[1];
  std::vector<std::size_t> order(W1.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return W1[a].lo[0] != W1[b].lo[0] ? W1[a].lo[0] < W1[b].lo[0] : a < b; });
  double widest = 0;
  for (auto& f : W1) widest = std::max(widest, f.hi[0] - f.lo[0]);
  for (auto& a : wall[0]) {
    auto it = std::lower_bound(order.begin(), order.end(), a.lo[0] - widest, [&](std::size_t k, double v) { return W1[k].lo[0] < v; });
    std::vector<std::size_t> hit;
    for (; it != order.end() && W1[*it].lo[0] < a.hi[0]; ++it) {
      const auto& b = W1[*it];
      if (b.hi[0] > a.lo[0] && b.lo[1] < a.hi[1] && b.hi[1] > a.lo[1]) hit.push_back(*it);
    }
    std::sort(hit.begin(), hit.end());
    for (std::size_t k : hit) {
      auto& b = W1[k];
      auto p = clip(a.p, b.p);
      if (p.size() < 3) continue;
      const double s = area(p);
      if (!(s > 1e-12 * std::min(a.flat, b.flat))) continue;
      a.covered += s;
      b.covered += s;
      Overlap o;
      o.fault = fault;
      o.face0 = a.index;
      o.face1 = b.index;
      o.polygon = std::move(p);
      o.area_factor = 0.5 * (a.factor + b.factor);
      o.normal = normalized(a.normal + b.normal);
      r.overlaps.push_back(std::move(o));
    }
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
