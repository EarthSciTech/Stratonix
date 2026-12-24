// Finite-element pressure solver (STX-TN-19 section 6).
//
// Linear shape functions, storage on the diagonal, backward Euler. The unknown is the pressure rise above the
// initial state, so gravity drops out. The matrix changes only on its diagonal from step to step.
#include "stratonix/engines/flow.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <tuple>

#include "stratonix/core/detmath.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/engines/walls.hpp"

namespace stratonix::flow {
namespace {
using std::size_t;
constexpr double kPiF = 3.14159265358979323846;
size_t S(int i) { return static_cast<size_t>(i); }

/// Conductance matrix of every cell: integral of grad N . (k / viscosity) grad N, and of N times the storage.
struct Cells {
  std::vector<double> stiffness, storage;  // n x n per cell, one after the other; per cell node
  std::vector<size_t> at{0};               // first entry of a cell in `stiffness`
};
/// Integration points for vertical flow in prisms and hexahedra: the corners in the horizontal plane, two points in the
/// vertical. Exact for linear pressures in prisms, and in hexahedra whose plan view is a parallelogram. `nodes`: at the
/// corners of the cell in all directions.
const std::vector<ShapePoint>& corner_quadrature(CellType t, bool nodes = false) {
  static const auto make = [](CellType c, bool nodes) {
    std::vector<ShapePoint> q;
    const double e = nodes ? 1 : 1 / std::sqrt(3.0);
    static const double C[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    for (double z : {-e, e})
      for (int at = 0; at < (c == CellType::Prism ? 3 : 4); ++at) {
        ShapePoint s;
        s.weight = c == CellType::Prism ? 1.0 / 6 : 1.0;
        for (double g : {-1.0, 1.0}) {
          const double h = (1 + g * z) / 2;
          if (c == CellType::Prism) {
            const double L[3] = {at == 0 ? 1.0 : 0.0, at == 1 ? 1.0 : 0.0, at == 2 ? 1.0 : 0.0}, dr[3] = {-1, 1, 0}, ds[3] = {-1, 0, 1};
            for (int i = 0; i < 3; ++i) s.d.push_back({dr[i] * h, ds[i] * h, g * L[i] / 2});
          } else {
            for (auto& p : C) {
              const double a = (1 + p[0] * C[at][0]) / 2, b = (1 + p[1] * C[at][1]) / 2;
              s.d.push_back({p[0] / 2 * b * h, a * p[1] / 2 * h, a * b * g / 2});
            }
          }
        }
        q.push_back(s);
      }
    return q;
  };
  static const std::vector<ShapePoint> prism = make(CellType::Prism, false), hexahedron = make(CellType::Hexahedron, false), prism_nodes = make(CellType::Prism, true), hexahedron_nodes = make(CellType::Hexahedron, true);
  return t == CellType::Prism ? (nodes ? prism_nodes : prism) : (nodes ? hexahedron_nodes : hexahedron);
}

/// `at_nodes`: prisms and hexahedra by their corners alone, which joins nodes along edges only (in boxes) and pushes no
/// fluid the wrong way: for two fluids. Less exact in tapering cells.
Cells cell_matrices(const VolumeMesh& m, const std::vector<std::array<double, 3>>& mobility, const std::vector<double>& storage, bool at_nodes = false, const std::vector<Vec3>& across = {}) {
  Cells r;
  for (size_t c = 0; c < m.cells(); ++c) {
    const size_t n = m.start[c + 1] - m.start[c];
    r.at.push_back(r.at.back() + n * n);
  }
  r.stiffness.assign(r.at.back(), 0.0);
  r.storage.assign(m.cell_nodes.size(), 0.0);
  std::vector<size_t> bad(m.cells() / 1024 + 1, m.cells());
  parallel_for(m.cells(), 1024, [&](size_t a, size_t b) {
    for (size_t c = a; c < b; ++c) {
      const int* id = &m.cell_nodes[m.start[c]];
      const size_t n = m.start[c + 1] - m.start[c];
      const auto& k = mobility[c];
      const Vec3 up = across.empty() ? Vec3{0, 0, 1} : across[c];
      double* H = &r.stiffness[r.at[c]];
      // Cells far wider than thick need care: with the usual points, vertical flow couples neighbours in one layer with
      // the wrong sign, and pressures undershoot. Taken at the corners it does not.
      bool corners = m.type[c] == CellType::Prism;
      if (m.type[c] == CellType::Hexahedron) {
        corners = true;
        for (int f : {0, 4}) {
          const Vec3 e = m.nodes[S(id[f])] + m.nodes[S(id[f + 2])] - m.nodes[S(id[f + 1])] - m.nodes[S(id[f + 3])], u = m.nodes[S(id[f + 1])] - m.nodes[S(id[f])];
          corners = corners && std::fabs(e.x) + std::fabs(e.y) <= 1e-9 * (std::fabs(u.x) + std::fabs(u.y));
        }
      }
      if (corners)
        for (auto& q : corner_quadrature(m.type[c])) {  // every corner must be sound; if not, the usual points
          Vec3 x, y, z;
          for (size_t i = 0; i < n; ++i) { x += m.nodes[S(id[i])] * q.d[i].x; y += m.nodes[S(id[i])] * q.d[i].y; z += m.nodes[S(id[i])] * q.d[i].z; }
          corners = corners && dot(x, cross(y, z)) > 0;
        }
      bool alone = at_nodes && (m.type[c] == CellType::Prism || m.type[c] == CellType::Hexahedron);
      if (alone)
        for (auto& q : corner_quadrature(m.type[c], true)) {
          Vec3 x, y, z;
          for (size_t i = 0; i < n; ++i) { x += m.nodes[S(id[i])] * q.d[i].x; y += m.nodes[S(id[i])] * q.d[i].y; z += m.nodes[S(id[i])] * q.d[i].z; }
          alone = alone && dot(x, cross(y, z)) > 0;
        }
      auto add = [&](const ShapePoint& q, bool volume, double kx, double ky, double kz) {
        Vec3 x, y, z;  // derivatives of the position by the local coordinates
        for (size_t i = 0; i < n; ++i) {
          const Vec3& p = m.nodes[S(id[i])];
          x += p * q.d[i].x;
          y += p * q.d[i].y;
          z += p * q.d[i].z;
        }
        const Vec3 yz = cross(y, z), zx = cross(z, x), xy = cross(x, y);
        const double J = dot(x, yz), w = J * q.weight;
        if (!(J > 0)) bad[a / 1024] = std::min(bad[a / 1024], c);
        Vec3 g[8];
        for (size_t i = 0; i < n; ++i) g[i] = (yz * q.d[i].x + zx * q.d[i].y + xy * q.d[i].z) / J;
        for (size_t i = 0; i < n; ++i) {
          if (volume) r.storage[m.start[c] + i] += q.n[i] * w * storage[c];
          for (size_t j = 0; j < n; ++j) {
            if (across.empty()) { H[i * n + j] += w * (kx * g[i].x * g[j].x + ky * g[i].y * g[j].y + kz * g[i].z * g[j].z); continue; }
            const double steep = dot(g[i], up) * dot(g[j], up);
            H[i * n + j] += w * (kx * (dot(g[i], g[j]) - steep) + kz * steep);
          }
        }
      };
      for (auto& q : cell_quadrature(m.type[c])) add(q, true, alone ? 0 : k[0], alone ? 0 : k[1], corners || alone ? 0 : k[2]);
      if (alone)
        for (auto& q : corner_quadrature(m.type[c], true)) add(q, false, k[0], k[1], k[2]);
      else if (corners)
        for (auto& q : corner_quadrature(m.type[c])) add(q, false, 0, 0, k[2]);
    }
  });
  for (size_t c : bad)
    if (c < m.cells()) throw Error(ErrorCode::InvalidArgument, "pressure: cell " + std::to_string(c) + " is folded");
  return r;
}

using System = Equation;
System assemble(const Input& in) {
  const VolumeMesh& m = *in.mesh;
  const size_t n = m.nodes.size();
  System s;
  s.fixed.assign(n, 0);
  s.value.assign(n, 0.0);
  for (auto& [i, v] : in.fixed) {
    s.fixed.at(S(i)) = 1;
    s.value[S(i)] = v;
  }
  std::vector<std::array<double, 3>> mobility = in.permeability;
  for (auto& k : mobility)
    for (double& v : k) v /= in.viscosity;
  const Cells cells = cell_matrices(m, mobility, in.storage, in.at_corners, in.across);
  s.storage.assign(n, 0.0);
  for (size_t q = 0; q < m.cell_nodes.size(); ++q) s.storage[S(m.cell_nodes[q])] += cells.storage[q];
  Triplets t;
  const size_t guess = cells.stiffness.size();
  t.row.reserve(guess);
  t.col.reserve(guess);
  t.val.reserve(guess);
  for (size_t c = 0; c < m.cells(); ++c) {
    const int* id = &m.cell_nodes[m.start[c]];
    const size_t k = m.start[c + 1] - m.start[c];
    for (size_t i = 0; i < k; ++i)
      for (size_t j = 0; j < k; ++j) t.add(id[i], id[j], cells.stiffness[cells.at[c] + i * k + j]);
  }
  std::vector<std::tuple<int, int, double>> across;
  auto rock_at = [&](int fault, const Vec3& p) {
    const FaultRock f = in.fault_rock ? in.fault_rock(fault, p) : in.faults.at(S(fault));
    if (!(f.thickness > 0) || !(f.permeability >= 0) || !(f.along >= 0)) throw Error(ErrorCode::InvalidArgument, "pressure: a fault needs a permeability and a thickness");
    return f;
  };
  if (in.overlaps && !in.overlaps->empty()) {
    for (auto& j : fem::facing_nodes(fem::wall_points(m, *in.overlaps))) {
      const FaultRock f = rock_at(j.fault, m.nodes[S(j.node)]);
      const double c = f.permeability / (in.viscosity * f.thickness) * j.area;
      if (c == 0) continue;
      std::pair<int, double> one{-1, 0}, other{-1, 0};
      for (auto& [a, wa] : j.weight) {
        for (auto& [b, wb] : j.weight) t.add(a, b, c * wa * wb);
        if (wa < one.second) one = {a, wa};
        if (wa > other.second) other = {a, wa};
      }
      // for the multigrid: the two nodes that face each other most. Tying all of them would hide the changes along the fault.
      if (one.first >= 0 && other.first >= 0) across.push_back({one.first, other.first, -c * one.second * other.second});
    }
    // flow along the fault: permeability times thickness, half of it on each wall
    for (auto& w : m.walls) {
      Vec3 mid;
      const int corners = w.node[3] < 0 ? 3 : 4;
      for (int k = 0; k < corners; ++k) mid += m.nodes[S(w.node[S(k)])] / corners;
      const FaultRock f = rock_at(w.fault, mid);
      if (f.along == 0) continue;
      for (int k = 1; k + 1 < corners; ++k) {
        const int id[3] = {w.node[0], w.node[S(k)], w.node[S(k + 1)]};
        const Vec3 p[3] = {m.nodes[S(id[0])], m.nodes[S(id[1])], m.nodes[S(id[2])]};
        const double twice = norm(cross(p[1] - p[0], p[2] - p[0]));
        if (!(twice > 0)) continue;
        for (int i = 0; i < 3; ++i)
          for (int q = 0; q < 3; ++q)
            t.add(id[i], id[q], 0.5 * f.along * f.thickness / in.viscosity * dot(p[(i + 2) % 3] - p[(i + 1) % 3], p[(q + 2) % 3] - p[(q + 1) % 3]) / (2 * twice));
      }
    }
  }
  const CsrMatrix A = csr_from_triplets(n, n, t);
  {
    Triplets e;
    for (size_t c = 0; c < m.cells(); ++c) {
      const double v = cell_volume(m, c);
      for (size_t i = m.start[c]; i < m.start[c + 1]; ++i)
        for (size_t j = m.start[c]; j < m.start[c + 1]; ++j) {
          const int a = m.cell_nodes[i], b = m.cell_nodes[j];
          if (i == j || s.fixed[S(a)] || s.fixed[S(b)]) continue;
          const Vec3 d = m.nodes[S(a)] - m.nodes[S(b)];
          e.add(a, b, v / std::max(d.x * d.x / mobility[c][0] + d.y * d.y / mobility[c][1] + d.z * d.z / mobility[c][2], 1e-300));
        }
    }
    for (auto& [a, b, v] : across)
      if (!s.fixed[S(a)] && !s.fixed[S(b)]) { e.add(a, b, v); e.add(b, a, v); }
    s.ties = csr_from_triplets(n, n, e);
  }
  s.load.assign(n, 0.0);
  s.row.resize(n);
  s.H.rows = s.H.cols = n;
  s.diagonal.assign(n, 0);
  for (size_t r = 0; r < n; ++r) {
    bool own = false;
    for (size_t k = A.start[r]; k < A.start[r + 1]; ++k) {
      const size_t c = S(A.col[k]);
      if (s.fixed[r]) s.row[r].push_back({A.col[k], A.val[k]});
      if (c == r) {
        own = true;
        s.diagonal[r] = s.H.col.size();
        s.H.col.push_back(A.col[k]);
        s.H.val.push_back(s.fixed[r] ? 1.0 : A.val[k]);
      } else if (s.fixed[c]) {
        if (!s.fixed[r]) s.load[r] -= A.val[k] * s.value[c];
      } else if (!s.fixed[r]) {
        s.H.col.push_back(A.col[k]);
        s.H.val.push_back(A.val[k]);
      }
    }
    if (!own) throw Error(ErrorCode::InvalidArgument, "pressure: node " + std::to_string(r) + " belongs to no cell");
    s.H.start.push_back(s.H.col.size());
  }
  return s;
}

void validate(const Input& in, bool coupled = false) {
  auto refuse = [](const std::string& w) { throw Error(ErrorCode::InvalidArgument, "pressure: " + w); };
  if (!in.mesh || in.mesh->cells() == 0) refuse("no mesh");
  const size_t c = in.mesh->cells(), n = in.mesh->nodes.size();
  if (in.permeability.size() != c || in.storage.size() != c) refuse("permeability and storage are needed for every cell");
  for (size_t k = 0; k < c; ++k) {
    for (double v : in.permeability[k])
      if (!(v > 0)) refuse("the permeability of cell " + std::to_string(k) + " is not positive");
    if (!(in.storage[k] > 0) && !(coupled && in.storage[k] == 0)) refuse("the storage of cell " + std::to_string(k) + " is not positive");
  }
  if (!(in.viscosity > 0)) refuse("the viscosity is not positive");
  if (!in.across.empty() && in.across.size() != c) refuse("the direction across the layers is needed for every cell, or for none");
  if (!in.initial.empty() && in.initial.size() != n) refuse("the initial pressure is needed for every node");
  if (in.end > 0 && !(in.first_step > 0)) refuse("the first time step is not positive");
  if (!(in.growth >= 1)) refuse("time steps cannot shrink");
  for (auto& w : in.wells) {
    if (w.nodes.empty() || w.nodes.size() != w.share.size()) refuse("well " + w.name + " needs nodes and their shares");
    double s = 0;
    for (double v : w.share) s += v;
    if (std::fabs(s - 1) > 1e-9) refuse("the shares of well " + w.name + " do not add up to 1");
    for (auto& p : w.schedule)
      if (p.max_pressure > 0 && !(w.radius > 0)) refuse("a pressure limit of well " + w.name + " needs its radius");
  }
}
}  // namespace

Equation equation(const Input& in) {
  validate(in, true);
  return assemble(in);
}

namespace {
/// The cells of the layers a well is open to. In hexahedra and prisms they are followed from cell to cell over the
/// edges from bottom to top, so that sloping layers stay whole; other meshes: the cells with their middle in the
/// well's height, and those with an edge on the well. `beside`: only the cells at the well.
std::vector<char> open_layers(const VolumeMesh& m, const std::set<int>& on, double top, double base, bool beside) {
  std::vector<char> in(m.cells(), 0);
  auto half = [&](size_t c) { return m.type[c] == CellType::Hexahedron ? 4 : m.type[c] == CellType::Prism ? 3 : 0; };
  auto on_well = [&](size_t c) {
    int k = 0;
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) k += static_cast<int>(on.count(m.cell_nodes[q]));
    return k;
  };
  bool layered = true;
  std::vector<size_t> found;
  for (size_t c = 0; c < m.cells(); ++c) {
    if (on_well(c) < 2) continue;
    in[c] = 1;
    found.push_back(c);
    bool edge = false;
    for (int k = 0; k < half(c); ++k) edge = edge || (on.count(m.cell_nodes[m.start[c] + S(k)]) && on.count(m.cell_nodes[m.start[c] + S(k + half(c))]));
    layered = layered && edge;
  }
  if (layered && !found.empty()) {
    if (beside) return in;
    std::map<std::pair<int, int>, std::vector<size_t>> at;  // cells of every edge from bottom to top
    auto edges = [&](size_t c, auto f) {
      for (int k = 0; k < half(c); ++k) f(std::minmax({m.cell_nodes[m.start[c] + S(k)], m.cell_nodes[m.start[c] + S(k + half(c))]}));
    };
    for (size_t c = 0; c < m.cells(); ++c) edges(c, [&](std::pair<int, int> e) { if (e.first != e.second) at[e].push_back(c); });
    while (!found.empty()) {
      const size_t c = found.back();
      found.pop_back();
      edges(c, [&](std::pair<int, int> e) {
        if (const auto it = at.find(e); it != at.end())
          for (size_t d : it->second)
            if (!in[d]) { in[d] = 1; found.push_back(d); }
      });
    }
    return in;
  }
  for (size_t c = 0; c < m.cells(); ++c) {
    double z = 0;
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) z += m.nodes[S(m.cell_nodes[q])].z / static_cast<double>(m.start[c + 1] - m.start[c]);
    if (z <= top && z >= base && (!beside || on_well(c) > 0)) in[c] = 1;
  }
  return in;
}
}  // namespace

double equivalent_radius(const Input& in, size_t well) {
  // A block of cells around the well with unit mobility: a line source gives p_w at the well, and the logarithmic
  // field around it is held at the outside. The radius at which that field has the value p_w is the answer.
  const VolumeMesh& m = *in.mesh;
  const Well& w = in.wells.at(well);
  Vec3 axis;
  double top = -1e300, base = 1e300;
  for (size_t i = 0; i < w.nodes.size(); ++i) {
    const Vec3& p = m.nodes[S(w.nodes[i])];
    axis += p * w.share[i];
    top = std::max(top, p.z);
    base = std::min(base, p.z);
  }
  const double height = top - base;
  if (!(height > 0)) throw Error(ErrorCode::InvalidArgument, "well " + w.name + ": the completion needs a height");
  std::set<int> on(w.nodes.begin(), w.nodes.end());
  auto off = [&](const Vec3& p) { return std::max(std::fabs(p.x - axis.x), std::fabs(p.y - axis.y)); };
  // cell size at the well: the mean horizontal extent of the cells there
  double size = 0;
  size_t count = 0;
  for (size_t c = 0; c < m.cells(); ++c) {
    double far = 0;
    bool near = false;
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) {
      near = near || on.count(m.cell_nodes[q]);
      far = std::max(far, off(m.nodes[S(m.cell_nodes[q])]));
    }
    if (near) { size += far; ++count; }
  }
  size /= static_cast<double>(std::max<size_t>(1, count));
  // up to 20 cells, but not beyond a side or a fault
  double reach = 20 * size;
  double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
  for (auto& p : m.nodes) {
    x0 = std::min(x0, p.x); x1 = std::max(x1, p.x);
    y0 = std::min(y0, p.y); y1 = std::max(y1, p.y);
  }
  reach = std::min({reach, axis.x - x0, x1 - axis.x, axis.y - y0, y1 - axis.y});
  for (auto& f : m.walls)
    for (int k : f.node)
      if (k >= 0 && m.nodes[S(k)].z <= top + size && m.nodes[S(k)].z >= base - size) reach = std::min(reach, off(m.nodes[S(k)]));
  if (!(reach > 1.5 * size)) throw Error(ErrorCode::InvalidArgument, "well " + w.name + " is too close to a fault or a side for its cells; use smaller cells at wells");
  const double eps = 1e-6 * size;
  const auto open = open_layers(m, on, top, base, false);
  VolumeMesh b;
  std::map<int, int> id;
  std::set<int> outside;
  for (size_t c = 0; c < m.cells(); ++c) {
    Vec3 mid;
    const double n = static_cast<double>(m.start[c + 1] - m.start[c]);
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) mid += m.nodes[S(m.cell_nodes[q])] / n;
    if (!open[c]) continue;
    const bool in_block = off(mid) < reach;
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) {
      if (!in_block) { outside.insert(m.cell_nodes[q]); continue; }
      b.cell_nodes.push_back(id.emplace(m.cell_nodes[q], static_cast<int>(id.size())).first->second);
    }
    if (!in_block) continue;
    b.type.push_back(m.type[c]);
    b.start.push_back(b.cell_nodes.size());
    b.cell_unit.push_back(0);
  }
  b.nodes.resize(id.size());
  for (auto& [from, to] : id) b.nodes[S(to)] = m.nodes[S(from)];
  Input l;
  l.mesh = &b;
  l.permeability.assign(b.cells(), {1.0, 1.0, 1.0});
  l.storage.assign(b.cells(), 1.0);
  l.viscosity = 1;
  l.linear.tolerance = 1e-13;
  l.at_corners = in.at_corners;
  for (auto& [from, to] : id) {
    const Vec3& p = m.nodes[S(from)];
    if (on.count(from) || !(outside.count(from) || off(p) >= reach - eps)) continue;
    l.fixed.push_back({to, det_log(reach / std::sqrt((p.x - axis.x) * (p.x - axis.x) + (p.y - axis.y) * (p.y - axis.y))) / (2 * kPiF * height)});
  }
  Well source;
  source.name = w.name;
  // shares by height, whatever the rock
  std::vector<std::pair<double, size_t>> z;
  for (size_t i = 0; i < w.nodes.size(); ++i) z.push_back({m.nodes[S(w.nodes[i])].z, i});
  std::sort(z.begin(), z.end());
  std::vector<double> part(w.nodes.size(), 0.0);
  for (size_t i = 0; i + 1 < z.size(); ++i) {
    const double h = 0.5 * (z[i + 1].first - z[i].first) / height;
    part[z[i].second] += h;
    part[z[i + 1].second] += h;
  }
  for (size_t i = 0; i < w.nodes.size(); ++i) {
    source.nodes.push_back(id.at(w.nodes[i]));
    source.share.push_back(part[i]);
  }
  source.schedule = {{0, 1.0, 0}};
  l.wells = {source};
  const Result r = run(l);
  if (!r.converged) throw Error(ErrorCode::Build, "well " + w.name + ": the solution around the well did not converge");
  double p = 0;
  for (size_t i = 0; i < source.nodes.size(); ++i) p += part[i] * r.pressure[S(source.nodes[i])];
  return reach * det_exp(-2 * kPiF * height * p);
}

HeatCarrier::HeatCarrier(const Input& in, std::vector<char> fixed) : fixed_(std::move(fixed)) {
  // Linear elements for conduction, capacity on the diagonal, and what the flow carries taken from where it comes from
  // (upwind). No temperature can then leave the range of those around it.
  const Heat& h = *in.heat;
  const VolumeMesh& m = *in.mesh;
  if (h.capacity.size() != m.cells() || h.conductivity.size() != m.cells() || h.initial.size() != m.nodes.size() || !(h.fluid_capacity > 0))
    throw Error(ErrorCode::InvalidArgument, "heat: capacity and conductivity are needed for every cell, and the temperature for every node");
  Input q;
  q.mesh = in.mesh;
  q.overlaps = in.overlaps;
  q.viscosity = 1;
  q.storage = h.capacity;
  double mean = 0;
  for (double k : h.conductivity) { q.permeability.push_back({k, k, k}); mean += k / static_cast<double>(m.cells()); }
  q.faults = in.faults;
  for (auto& f : q.faults) f = {mean, f.thickness, 0};
  if (in.fault_rock) q.fault_rock = [&, mean](int f, const Vec3& p) { return FaultRock{mean, in.fault_rock(f, p).thickness, 0}; };
  for (size_t i = 0; i < fixed_.size(); ++i)
    if (fixed_[i]) q.fixed.push_back({static_cast<int>(i), 0.0});
  validate(q);
  conduction_ = assemble(q);
  initial_ = h.initial;
  warmer.assign(m.nodes.size(), 0.0);
}
bool HeatCarrier::step(const Flow& f, double dt) {
  const size_t n = warmer.size();
  const CsrMatrix I = csr_from_triplets(n, n, f.inflow);
  std::vector<double> enters = f.well;
  for (size_t i = 0; i < n; ++i)
    for (size_t k = I.start[i]; k < I.start[i + 1]; ++k) enters[i] += I.val[k];
  double fastest = 0;
  for (size_t i = 0; i < n; ++i) fastest = std::max(fastest, enters[i] * dt / conduction_.storage[i]);
  const int parts = std::clamp(static_cast<int>(std::ceil(0.5 * fastest)), 1, 20);
  const double step = dt / parts;
  Triplets e;
  std::vector<double> still(n, 0.0);  // what the flow does to the temperature before injection
  for (size_t i = 0; i < n; ++i) {
    if (fixed_[i]) { e.add(static_cast<int>(i), static_cast<int>(i), 1.0); continue; }
    e.add(static_cast<int>(i), static_cast<int>(i), conduction_.storage[i] / step + enters[i]);
    for (size_t k = conduction_.H.start[i]; k < conduction_.H.start[i + 1]; ++k) e.add(static_cast<int>(i), conduction_.H.col[k], conduction_.H.val[k]);
    for (size_t k = I.start[i]; k < I.start[i + 1]; ++k) {
      const size_t j = S(I.col[k]);
      if (!fixed_[j]) e.add(static_cast<int>(i), static_cast<int>(j), -I.val[k]);
      still[i] += I.val[k] * (initial_[j] - initial_[i]);
    }
  }
  const CsrMatrix B = csr_from_triplets(n, n, e);
  const auto D = diagonal_preconditioner(B);
  LinearOptions o;
  o.tolerance = 1e-10;
  for (int k = 0; k < parts; ++k) {
    std::vector<double> b(n, 0.0);
    for (size_t i = 0; i < n; ++i)
      if (!fixed_[i]) b[i] = conduction_.storage[i] / step * warmer[i] + still[i] + f.source[i];
    if (dot(b, b) == 0) { std::fill(warmer.begin(), warmer.end(), 0.0); continue; }
    if (!solve_bicgstab(B, b, warmer, o, D.get()).converged) return false;
  }
  for (double v : warmer) { coldest = std::min(coldest, v); warmest = std::max(warmest, v); }
  return true;
}

std::vector<double> well_index(const Input& in, size_t w, double* radius) {
  const VolumeMesh& m = *in.mesh;
  const Well& W = in.wells.at(w);
  if (!(W.radius > 0)) return {};
  const double re = equivalent_radius(in, w);
  if (radius) *radius = re;
  const double ln = det_log(re / W.radius) + W.skin;
  if (!(ln > 0)) throw Error(ErrorCode::InvalidArgument, "well " + W.name + ": the cells around it are too small for its radius (equivalent radius " + fmt_shortest(re) + " m)");
  std::vector<double> index;
  // permeability x height: of the cells around each node, by half the distance to its neighbours in the well
  std::vector<double> k(W.nodes.size(), 0.0), v(W.nodes.size(), 0.0);
  std::map<int, size_t> at;
  for (size_t i = 0; i < W.nodes.size(); ++i) at[W.nodes[i]] = i;
  double top = -1e300, base = 1e300;
  for (int i : W.nodes) { top = std::max(top, m.nodes[S(i)].z); base = std::min(base, m.nodes[S(i)].z); }
  const auto beside = open_layers(m, {W.nodes.begin(), W.nodes.end()}, top, base, true);
  for (size_t c = 0; c < m.cells(); ++c) {
    if (!beside[c]) continue;
    const double vol = cell_volume(m, c), kh = std::sqrt(in.permeability[c][0] * in.permeability[c][1]);
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q)
      if (const auto i = at.find(m.cell_nodes[q]); i != at.end()) { k[i->second] += vol * kh; v[i->second] += vol; }
  }
  std::vector<std::pair<double, size_t>> z;
  for (size_t i = 0; i < W.nodes.size(); ++i) z.push_back({m.nodes[S(W.nodes[i])].z, i});
  std::sort(z.begin(), z.end());
  index.assign(W.nodes.size(), 0.0);
  for (size_t i = 0; i + 1 < z.size(); ++i)
    for (size_t j : {z[i].second, z[i + 1].second}) index[j] += 0.5 * (z[i + 1].first - z[i].first) * k[j] / std::max(v[j], 1e-300);
  for (double& c : index) c *= 2 * kPiF / ln;
  return index;
}

std::vector<Link> links(const Input& in, const std::vector<int>& rock_of_cell) {
  const VolumeMesh& m = *in.mesh;
  const Cells cells = cell_matrices(m, in.permeability, std::vector<double>(m.cells(), 1.0), true, in.across);
  std::map<std::tuple<int, int, int, bool>, double> sum;
  auto add = [&](int a, int b, int rock, bool through, double v) {
    if (a != b && v != 0) sum[{std::min(a, b), std::max(a, b), rock, through}] += v;
  };
  for (size_t c = 0; c < m.cells(); ++c) {
    const int* id = &m.cell_nodes[m.start[c]];
    const size_t k = m.start[c + 1] - m.start[c];
    for (size_t i = 0; i < k; ++i)
      for (size_t j = i + 1; j < k; ++j) add(id[i], id[j], rock_of_cell.empty() ? 0 : rock_of_cell[c], false, -cells.stiffness[cells.at[c] + i * k + j]);
  }
  std::vector<Link> across;
  if (in.overlaps && !in.overlaps->empty()) {
    auto rock_at = [&](int fault, const Vec3& p) { return in.fault_rock ? in.fault_rock(fault, p) : in.faults.at(S(fault)); };
    std::map<std::tuple<int, int, int>, double> walls;
    for (auto& j : fem::facing_nodes(fem::wall_points(m, *in.overlaps))) {
      const FaultRock f = rock_at(j.fault, m.nodes[S(j.node)]);
      const double c = f.permeability / f.thickness * j.area;
      // from every node of one wall to every node of the other, so that no two nodes of one wall push each other
      for (auto& [a, wa] : j.weight)
        for (auto& [b, wb] : j.weight)
          if (wa < 0 && wb > 0 && c > 0) walls[{a, b, j.fault}] -= c * wa * wb;
    }
    for (auto& [k, v] : walls) across.push_back({std::get<0>(k), std::get<1>(k), -1 - std::get<2>(k), v, true});
    for (auto& w : m.walls) {
      Vec3 mid;
      const int corners = w.node[3] < 0 ? 3 : 4;
      for (int k = 0; k < corners; ++k) mid += m.nodes[S(w.node[S(k)])] / corners;
      const FaultRock f = rock_at(w.fault, mid);
      if (f.along == 0) continue;
      for (int k = 1; k + 1 < corners; ++k) {
        const int id[3] = {w.node[0], w.node[S(k)], w.node[S(k + 1)]};
        const Vec3 p[3] = {m.nodes[S(id[0])], m.nodes[S(id[1])], m.nodes[S(id[2])]};
        const double twice = norm(cross(p[1] - p[0], p[2] - p[0]));
        if (!(twice > 0)) continue;
        for (int i = 0; i < 3; ++i)
          for (int q = i + 1; q < 3; ++q) add(id[i], id[q], -1 - w.fault, false, -0.5 * f.along * f.thickness * dot(p[(i + 2) % 3] - p[(i + 1) % 3], p[(q + 2) % 3] - p[(q + 1) % 3]) / (2 * twice));
      }
    }
  }
  std::vector<Link> r;
  for (auto& [k, v] : sum)
    if (v != 0) r.push_back({std::get<0>(k), std::get<1>(k), std::get<2>(k), v, false});
  r.insert(r.end(), across.begin(), across.end());
  return r;
}

Result run(const Input& in) {
  validate(in, in.exchange != nullptr);
  if (in.exchange && (in.exchange->relaxation.size() != (in.mesh ? in.mesh->nodes.size() : 0) || !in.exchange->opened)) throw Error(ErrorCode::InvalidArgument, "pressure: two-way coupling needs its relaxation for every node and the answer of the rock");
  const VolumeMesh& m = *in.mesh;
  const size_t n = m.nodes.size();
  System s = assemble(in);
  Result r;
  r.wells.resize(in.wells.size());
  r.converged = true;

  // wells: conductance between the bore hole and the nodes (equation 9), per node
  struct Bore { std::vector<double> index; double total = 0; bool on_limit = false; };
  std::vector<Bore> bore(in.wells.size());
  for (size_t w = 0; w < in.wells.size(); ++w) {
    const Well& W = in.wells[w];
    if (!(W.radius > 0)) continue;
    bore[w].index = well_index(in, w, &r.wells[w].equivalent_radius);
    for (double& c : bore[w].index) {
      c /= in.viscosity;
      bore[w].total += c;
    }
  }
  auto period = [&](size_t w, double t) {
    WellPeriod p;
    for (auto& q : in.wells[w].schedule)
      if (q.from <= t + 1e-9 * std::max(1.0, t)) p = q;
    return p;
  };

  CsrMatrix A = s.H;
  std::unique_ptr<Preconditioner> M;
  MultigridOptions mg;
  mg.ties = &s.ties;
  mg.strength = 0.25;
  double built_for = -1;
  int usual = 0;
  std::string built_wells;
  std::vector<double> x = in.initial.empty() ? std::vector<double>(n, 0.0) : in.initial;
  for (size_t i = 0; i < n; ++i)
    if (s.fixed[i]) x[i] = s.value[i];

  // Linear elements can overshoot beside steep fronts and at faults whose walls do not match: a positive coupling pushes
  // one node down as another rises. Away from wells no pressure can leave the range of its neighbours and its own old
  // value. Where one does, the positive couplings of the node are taken out (their flow is moved to zero on both
  // sides, which keeps the matrix symmetric and the volume), and the step is solved again. Nodes of fault
  // walls stay on the list until a schedule changes, because taking their couplings in and out by turns would pump
  // pressure up; the others are looked at anew in every step.
  std::vector<char> limited(n, 0);
  std::vector<int> low;
  std::set<int> needed;
  auto restrain = [&] {
    for (int i : in.restrained)
      if (!s.fixed.at(S(i)) && !limited[S(i)]) { limited[S(i)] = 1; low.push_back(i); }
  };
  restrain();
  std::vector<char> on_wall(n, 0);
  for (auto& w : m.walls)
    for (int k : w.node)
      if (k >= 0) on_wall[S(k)] = 1;
  std::vector<char> fed(n, 0);  // beside a well or a fixed node, where the pressure may have a peak
  for (auto& w : in.wells)
    for (int k : w.nodes) fed[S(k)] = 1;
  for (size_t i = 0; i < n; ++i)
    if (!s.row[i].empty())
      for (auto& [c, v] : s.row[i]) fed[S(c)] = 1;
  auto place = [&](size_t r, size_t c) {
    const auto a = s.H.col.begin() + static_cast<std::ptrdiff_t>(s.H.start[r]), b = s.H.col.begin() + static_cast<std::ptrdiff_t>(s.H.start[r + 1]);
    return static_cast<size_t>(std::lower_bound(a, b, static_cast<int>(c)) - s.H.col.begin());
  };
  auto take_out = [&](size_t i) {
    for (size_t k = s.H.start[i]; k < s.H.start[i + 1]; ++k) {
      const size_t j = S(s.H.col[k]);
      if (j == i || !(A.val[k] > 0)) continue;
      const double v = A.val[k];
      A.val[k] = 0;
      A.val[place(j, i)] = 0;
      A.val[s.diagonal[i]] += v;
      A.val[s.diagonal[j]] += v;
    }
  };

  std::vector<double> opened(n, 0.0);  // by the rock in this step, for the pressure `now`
  std::vector<double> carried(n, 0.0), left_over(n, 0.0);  // volume without balance after the last step, and after this one
  std::vector<double> older;           // pressure one step back, and that step: where the search starts
  double older_dt = 0;
  // The pressure of a step for which the rock opens the pores that the pressure asks for. `solve` gives the pressure for
  // a right-hand side. The sequence is speeded up by combining the last solutions (Anderson 1965).
  auto exchange = [&](const std::vector<double>& old, double dt, const std::vector<double>& right, std::vector<double>& now, const std::function<bool(const std::vector<double>&, std::vector<double>&)>& solve) {
    const Exchange& E = *in.exchange;
    std::vector<double> x = now, g, b(n);
    if (older.size() == n)
      for (size_t i = 0; i < n; ++i)
        if (!s.fixed[i]) x[i] = old[i] + (old[i] - older[i]) * dt / older_dt;
    std::vector<std::vector<double>> dx, dr;
    std::vector<double> last_g, last_r, rest(n);
    int count = 0;
    while (true) {
      opened = E.opened(x);
      if (opened.size() != n) return false;
      ++r.exchanges;
      r.most_exchanges = std::max(r.most_exchanges, ++count);
      for (size_t i = 0; i < n; ++i) b[i] = s.fixed[i] ? 0 : right[i] + (E.relaxation[i] * x[i] - opened[i] + carried[i]) / dt;
      g = x;
      if (!solve(b, g)) return false;
      double most = 0, size = 0;
      for (size_t i = 0; i < n; ++i) {
        rest[i] = g[i] - x[i];
        most = std::max(most, std::fabs(rest[i]));
        size = std::max(size, std::fabs(g[i] - old[i]));
      }
      if (most <= E.tolerance * size || size == 0) {
        // volume that the pressure x leaves without balance: the equation at g less the one at x
        multiply(A, rest, left_over);
        for (size_t i = 0; i < n; ++i) left_over[i] = s.fixed[i] ? 0 : left_over[i] * dt;
        now = x;
        return true;
      }
      if (count >= E.max_iterations) return false;
      if (!last_r.empty()) {
        dx.emplace_back(n);
        dr.emplace_back(n);
        for (size_t i = 0; i < n; ++i) { dx.back()[i] = g[i] - last_g[i]; dr.back()[i] = rest[i] - last_r[i]; }
        if (dx.size() > 6) { dx.erase(dx.begin()); dr.erase(dr.begin()); }
      }
      last_g = g;
      last_r = rest;
      // least squares by orthogonal directions; those that add nothing are left out
      std::vector<double> target = rest;
      std::vector<std::vector<double>> q = dr, y = dx;
      x = g;
      for (size_t k = 0; k < q.size(); ++k) {
        const double before = dot(q[k], q[k]);
        for (size_t j = 0; j < k; ++j) {
          const double jj = dot(q[j], q[j]);
          if (!(jj > 0)) continue;
          const double f = dot(q[k], q[j]) / jj;
          for (size_t i = 0; i < n; ++i) { q[k][i] -= f * q[j][i]; y[k][i] -= f * y[j][i]; }
        }
        const double left = dot(q[k], q[k]);
        if (!(left > 1e-16 * before)) { std::fill(q[k].begin(), q[k].end(), 0.0); continue; }
        const double f = dot(target, q[k]) / left;
        for (size_t i = 0; i < n; ++i) { x[i] -= f * y[k][i]; target[i] -= f * q[k][i]; }
      }
    }
  };

  // One step from `old` to t + dt; dt = 0: the steady state.
  auto solve_step = [&](const std::vector<double>& old, double t, double dt, std::vector<double>& now, std::vector<double>& rate, std::vector<double>& hole) {
    for (auto& b : bore) b.on_limit = false;
    std::vector<int> turns(in.wells.size(), 0);
    double least = 1e300, most = -1e300;
    if (dt > 0)
      for (double p : old) { least = std::min(least, p); most = std::max(most, p); }
    for (size_t i = 0; i < n; ++i)
      if (s.fixed[i]) { least = std::min(least, s.value[i]); most = std::max(most, s.value[i]); }
    bool in_only = true, out_only = true;
    for (size_t w = 0; w < in.wells.size(); ++w) {
      in_only = in_only && period(w, t).rate >= 0;
      out_only = out_only && period(w, t).rate <= 0;
    }
    auto done = [&](bool good) {
      if (!low.empty()) {
        A.val = s.H.val;
        if (good) ++r.limited;
      }
      return good;
    };
    for (int pass = 0; pass < 60; ++pass) {
      if (!low.empty()) A.val = s.H.val;
      std::vector<double> b = s.load, extra(n, 0.0);
      std::string state;
      for (size_t i = 0; i < n; ++i)
        if (!s.fixed[i] && dt > 0) {
          extra[i] = s.storage[i] / dt;
          b[i] += extra[i] * old[i];
          if (in.exchange) extra[i] += in.exchange->relaxation[i] / dt;
        }
      for (size_t w = 0; w < in.wells.size(); ++w) {
        const WellPeriod p = period(w, t);
        state += bore[w].on_limit ? '1' : '0';
        for (size_t i = 0; i < in.wells[w].nodes.size(); ++i) {
          const size_t k = S(in.wells[w].nodes[i]);
          if (bore[w].on_limit) {
            extra[k] += s.fixed[k] ? 0 : bore[w].index[i];
            b[k] += bore[w].index[i] * p.max_pressure;
          } else {
            b[k] += p.rate * in.wells[w].share[i];
          }
        }
      }
      for (size_t i = 0; i < n; ++i) {
        A.val[s.diagonal[i]] = s.fixed[i] ? 1.0 : s.H.val[s.diagonal[i]] + extra[i];
        if (s.fixed[i]) b[i] = now[i] = 0;  // known: kept out of the residual, which they would swamp
      }
      for (int i : low) take_out(S(i));
      // the preconditioner serves several steps: it is made again when the step has grown much or it works badly
      if (!M || dt > 2.5 * built_for || dt < 0.4 * built_for || state != built_wells) {
        M = n > 2000 ? multigrid_preconditioner(A, mg) : diagonal_preconditioner(A);
        built_for = dt;
        built_wells = state;
        usual = 0;
      }
      LinearReport rep;
      if (in.exchange && dt > 0) {
        for (size_t i = 0; i < n; ++i)
          if (s.fixed[i]) now[i] = s.value[i];
        const bool good = exchange(old, dt, b, now, [&](const std::vector<double>& right, std::vector<double>& p) {
          for (size_t i = 0; i < n; ++i)
            if (s.fixed[i]) p[i] = 0;
          rep = solve_cg(A, right, p, in.linear, M.get());
          r.iterations += rep.iterations;
          for (size_t i = 0; i < n; ++i)
            if (s.fixed[i]) p[i] = s.value[i];
          return rep.converged;
        });
        if (!good) return done(false);
      } else {
        rep = solve_cg(A, b, now, in.linear, M.get());
        r.iterations += rep.iterations;
      }
      r.solver = M->describe();
      if (!usual) usual = std::max(5, rep.iterations);
      if (!rep.converged || rep.iterations > 2 * usual) {
        M.reset();
        if (!rep.converged) {
          M = n > 2000 ? multigrid_preconditioner(A, mg) : diagonal_preconditioner(A);
          built_for = dt;
          built_wells = state;
          usual = 0;
          rep = solve_cg(A, b, now, in.linear, M.get());
        }
      }
      if (!rep.converged) return done(false);
      for (size_t i = 0; i < n; ++i)
        if (s.fixed[i]) now[i] = s.value[i];
      bool again = false;
      for (size_t w = 0; w < in.wells.size(); ++w) {
        const WellPeriod p = period(w, t);
        const Well& W = in.wells[w];
        double mean = 0, got = 0;
        for (size_t i = 0; i < W.nodes.size(); ++i) mean += W.share[i] * now[S(W.nodes[i])];
        if (bore[w].on_limit) {
          for (size_t i = 0; i < W.nodes.size(); ++i) got += bore[w].index[i] * (p.max_pressure - now[S(W.nodes[i])]);
          rate[w] = got;
          hole[w] = p.max_pressure;
          // back to the rate when the limit would let more through than was asked for
          if (std::fabs(got) > std::fabs(p.rate) * (1 + 1e-9) && turns[w] < 3) { bore[w].on_limit = false; again = true; ++turns[w]; }
        } else {
          rate[w] = p.rate;
          hole[w] = bore[w].total > 0 ? mean + p.rate / bore[w].total : mean;
          if (p.max_pressure > 0 && p.rate > 0 && hole[w] > p.max_pressure * (1 + 1e-12) && turns[w] < 3) { bore[w].on_limit = true; again = true; ++turns[w]; }
        }
      }
      if (again) continue;
      if (in.exchange || !in.limit) return done(true);  // with the exchange pressures may truly fall, where rock is stretched
      double size = 0;
      for (double p : now) size = std::max(size, std::fabs(p));
      bool more = false;
      for (size_t i = 0; i < n; ++i) {
        if (s.fixed[i]) continue;
        const double miss = in_only && now[i] < least ? least - now[i] : out_only && now[i] > most ? now[i] - most : 0;
        // what is left below the bound at a node on the list, or everywhere by a tiny amount, is rounding in the solver
        const bool rounding = miss > 0 && miss <= (limited[i] ? 1e-6 : 1e-10) * size;
        if (rounding) now[i] = in_only && now[i] < least ? least : most;
        bool wrong = miss > 0 && !rounding;
        if (!wrong && dt > 0 && !fed[i]) {
          double lo = old[i], hi = old[i];
          for (size_t k = s.H.start[i]; k < s.H.start[i + 1]; ++k) {
            const double p = now[S(s.H.col[k])];
            if (static_cast<size_t>(s.H.col[k]) != i) { lo = std::min(lo, p); hi = std::max(hi, p); }
          }
          wrong = now[i] < lo - 1e-2 * size || now[i] > hi + 1e-2 * size;
        }
        if (wrong && !limited[i]) { limited[i] = 1; low.push_back(static_cast<int>(i)); more = true; }
      }
      if (!more) return done(true);
    }
    return done(false);
  };
  auto extremes = [&](const std::vector<double>& v) {
    for (double p : v) { r.lowest = std::min(r.lowest, p); r.highest = std::max(r.highest, p); }
  };
  r.lowest = 1e300;
  r.highest = -1e300;
  auto book = [&](const std::vector<double>& old, const std::vector<double>& now, double dt, const std::vector<double>& rate) {
    for (double q : rate) r.injected += q * dt;
    std::vector<double> part;
    double out = 0, kept = 0;
    for (size_t i = 0; i < n; ++i) {
      if (!s.fixed[i]) { kept += s.storage[i] * (now[i] - old[i]) + (in.exchange ? opened[i] : 0); continue; }
      double q = 0;  // what flows from the node into the rock
      for (auto& [c, v] : s.row[i]) q += v * now[S(c)];
      out -= q * dt;
    }
    r.stored += kept;
    r.outflow += out;
  };
  // wells that feed a fixed node directly count as outflow there: refuse them instead
  for (auto& w : in.wells)
    for (int k : w.nodes)
      if (s.fixed[S(k)]) throw Error(ErrorCode::InvalidArgument, "well " + w.name + " lies on nodes with a fixed pressure");

  std::vector<double> rate(in.wells.size(), 0.0), hole(in.wells.size(), 0.0), now = x;

  std::unique_ptr<HeatCarrier> heat;
  if (in.heat) {
    if (in.heat->injected.size() != in.wells.size()) throw Error(ErrorCode::InvalidArgument, "heat: every well needs the temperature of its fluid");
    heat = std::make_unique<HeatCarrier>(in, s.fixed);
  }
  // heat goes with the flows of the pressure equation, node by node
  auto carry_heat = [&](const std::vector<double>& p, double t, double dt) {
    const Heat& h = *in.heat;
    HeatCarrier::Flow f{{}, std::vector<double>(n, 0.0), std::vector<double>(n, 0.0)};
    auto flow = [&](size_t i, size_t j, double v) {
      const double q = -v * (p[j] - p[i]);  // m3/s from j to i
      if (i != j && q > 0) f.inflow.add(static_cast<int>(i), static_cast<int>(j), h.fluid_capacity * q);
    };
    for (size_t i = 0; i < n; ++i) {
      for (size_t k = s.H.start[i]; k < s.H.start[i + 1]; ++k)
        if (!s.fixed[i]) flow(i, S(s.H.col[k]), s.H.val[k]);
      for (auto& [j, v] : s.row[i])  // from a fixed node: outside water, as warm as the rock there was
        if (!s.fixed[S(j)]) flow(S(j), i, v);
    }
    for (size_t w = 0; w < in.wells.size(); ++w)
      for (size_t i = 0; i < in.wells[w].nodes.size(); ++i) {
        const size_t k = S(in.wells[w].nodes[i]);
        const double q = bore[w].on_limit ? bore[w].index[i] * (period(w, t).max_pressure - p[k]) : rate[w] * in.wells[w].share[i];
        if (q > 0) { f.well[k] += h.fluid_capacity * q; f.source[k] += h.fluid_capacity * q * (h.injected[w] - h.initial[k]); }
      }
    if (!heat->step(f, dt)) return false;
    r.coldest = heat->coldest;
    r.warmest = heat->warmest;
    return true;
  };
  auto record = [&](double t) {
    for (size_t w = 0; w < in.wells.size(); ++w) {
      r.wells[w].time.push_back(t);
      r.wells[w].rate.push_back(rate[w]);
      r.wells[w].bottom_hole.push_back(hole[w]);
      r.wells[w].on_limit.push_back(bore[w].on_limit);
    }
  };
  if (!(in.end > 0)) {
    if (in.fixed.empty()) throw Error(ErrorCode::InvalidArgument, "pressure: a steady state needs a fixed pressure somewhere");
    r.converged = solve_step(x, 0, 0, now, rate, hole);
    record(0);
    extremes(now);
    r.steps = 1;
    r.pressure = now;
    return r;
  }
  // steps end on every output time and every change of a schedule, and start small again after a change
  std::set<double> stops{in.end}, changes;
  for (double t : in.output_times)
    if (t > 0 && t <= in.end) stops.insert(t);
  for (auto& w : in.wells)
    for (auto& p : w.schedule)
      if (p.from > 0 && p.from < in.end) { stops.insert(p.from); changes.insert(p.from); }
  double t = 0, dt = in.first_step;
  size_t written = 0;
  std::vector<double> times = in.output_times;
  std::sort(times.begin(), times.end());
  double changed_at = -1;  // the last change of a schedule after which the steps started small again
  // everything the next step depends on; the matrix and its preconditioner are made anew at every output time
  auto keep_state = [&](Archive& a) {
    keep_all(a, r, t, dt, changed_at, x, limited, low, needed, carried, left_over, older, older_dt);
    if (heat) keep_all(a, heat->warmer, heat->coldest, heat->warmest);
    if (in.checkpoint->with) in.checkpoint->with(a);
  };
  if (in.checkpoint && !in.checkpoint->from.empty()) {
    Archive a(in.checkpoint->from);
    keep_state(a);
    if (!a.finished() || x.size() != n || r.wells.size() != in.wells.size()) throw Error(ErrorCode::InvalidArgument, "restart: the file belongs to another run");
    now = x;
    r.converged = true;
    written = r.at_times.size();
  }
  while (t < in.end * (1 - 1e-12)) {
    if (changes.count(t) && changed_at != t) {
      changed_at = t;
      dt = in.first_step;
      older.clear();
      std::fill(limited.begin(), limited.end(), 0);
      low.clear();
      restrain();
    }
    if (in.longest_step > 0) dt = std::min(dt, in.longest_step);
    const double stop = *stops.upper_bound(t * (1 + 1e-12));
    double d = std::min(dt, stop - t);
    if (stop - t - d < 1e-3 * d) d = stop - t;  // no sliver of a step before a stop
    const bool lands = d == stop - t;
    if (in.exchange && in.exchange->begin) in.exchange->begin(d);
    if (!solve_step(x, t, d, now, rate, hole)) { r.converged = false; break; }  // an unconverged step is not used
    if (in.heat && !carry_heat(now, t, d)) { r.converged = false; break; }
    book(x, now, d, rate);
    extremes(now);
    ++r.steps;
    for (int i : low)
      if (on_wall[S(i)]) needed.insert(i);
    low.erase(std::remove_if(low.begin(), low.end(), [&](int i) {  // only the fault walls stay
      if (on_wall[S(i)]) return false;
      limited[S(i)] = 0;
      return true;
    }), low.end());
    if (in.exchange) {
      older = x;
      older_dt = d;
      carried = left_over;
    }
    x = now;
    t = lands ? stop : t + d;
    if (in.exchange && in.exchange->accept) in.exchange->accept(t, heat ? heat->warmer : std::vector<double>());
    record(t);
    const size_t before = written;
    while (written < times.size() && times[written] <= t * (1 + 1e-12)) {
      r.at_times.push_back(x);
      if (in.heat) r.warmer.push_back(heat->warmer);
      ++written;
    }
    dt *= in.growth;
    if (in.checkpoint && written > before) {
      M.reset();
      if (in.checkpoint->save) {
        Archive a;
        keep_state(a);
        in.checkpoint->save(t, a.bytes());
      }
    }
  }
  r.pressure = x;
  if (r.lowest > r.highest) r.lowest = r.highest = 0;  // not one step was solved
  r.restrained.assign(needed.begin(), needed.end());
  return r;
}

}  // namespace stratonix::flow
