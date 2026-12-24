// Finite elements shared by pressure and mechanics (STX-TN-19 sections 6.1 and 7).
#include "stratonix/engines/fem.hpp"

#include <algorithm>
#include <cmath>
#include <set>

#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/engines/walls.hpp"

namespace stratonix::fem {
namespace {
[[noreturn]] void todo(const char* f, const char* part) {
  throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part " + part + " (STX-TN-19)");
}
}  // namespace

CellShape cell_shape(const VolumeMesh& m, std::size_t cell) {
  CellShape r;
  const int* id = &m.cell_nodes[m.start[cell]];
  r.n = m.start[cell + 1] - m.start[cell];
  for (auto& q : cell_quadrature(m.type[cell])) {
    Vec3 x, y, z;  // derivatives of the position by the local coordinates
    for (std::size_t i = 0; i < r.n; ++i) {
      const Vec3& p = m.nodes[static_cast<std::size_t>(id[i])];
      x += p * q.d[i].x;
      y += p * q.d[i].y;
      z += p * q.d[i].z;
    }
    const Vec3 yz = cross(y, z), zx = cross(z, x), xy = cross(x, y);
    const double J = dot(x, yz);
    if (!(J > 0)) throw Error(ErrorCode::InvalidArgument, "mechanics: cell " + std::to_string(cell) + " is folded");
    CellPoint& p = r.point[r.points++];
    p.weight = J * q.weight;
    for (std::size_t i = 0; i < r.n; ++i) {
      p.n[i] = q.n[i];
      p.g[i] = (yz * q.d[i].x + zx * q.d[i].y + xy * q.d[i].z) / J;
      r.mean[i] += p.g[i] * p.weight;
    }
    r.volume += p.weight;
  }
  for (std::size_t i = 0; i < r.n; ++i) r.mean[i] = r.mean[i] / r.volume;
  return r;
}

Vec3 traction(const Stress6& s, const Vec3& n) {
  return {s[0] * n.x + s[3] * n.y + s[4] * n.z, s[3] * n.x + s[1] * n.y + s[5] * n.z, s[4] * n.x + s[5] * n.y + s[2] * n.z};
}

std::vector<double> internal_force(const VolumeMesh& m, const std::vector<Stress6>& cell_stress) {
  if (cell_stress.size() != m.cells()) throw Error(ErrorCode::InvalidArgument, "mechanics: a stress is needed for every cell");
  std::vector<double> f(3 * m.nodes.size(), 0.0);
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const CellShape s = cell_shape(m, c);
    for (std::size_t i = 0; i < s.n; ++i) {
      const Vec3 t = traction(cell_stress[c], s.mean[i]) * s.volume;
      const std::size_t d = 3 * static_cast<std::size_t>(m.cell_nodes[m.start[c] + i]);
      f[d] += t.x;
      f[d + 1] += t.y;
      f[d + 2] += t.z;
    }
  }
  return f;
}
namespace {
Vec3 place(const VolumeMesh& m, std::size_t c, const CellShape& s, const CellPoint& p) {
  Vec3 x;
  for (std::size_t i = 0; i < s.n; ++i) x += m.nodes[static_cast<std::size_t>(m.cell_nodes[m.start[c] + i])] * p.n[i];
  return x;
}
}  // namespace
std::vector<double> internal_force(const VolumeMesh& m, const StressField& stress) {
  std::vector<double> part(3 * m.cell_nodes.size(), 0.0), f(3 * m.nodes.size(), 0.0);
  parallel_for(m.cells(), 256, [&](std::size_t a, std::size_t b) {
    for (std::size_t c = a; c < b; ++c) {
      const CellShape s = cell_shape(m, c);
      for (std::size_t q = 0; q < s.points; ++q) {
        const Stress6 S = stress(c, place(m, c, s, s.point[q]));
        for (std::size_t i = 0; i < s.n; ++i) {
          const Vec3 t = traction(S, s.point[q].g[i]) * s.point[q].weight;
          double* p = &part[3 * (m.start[c] + i)];
          p[0] += t.x;
          p[1] += t.y;
          p[2] += t.z;
        }
      }
    }
  });
  for (std::size_t q = 0; q < m.cell_nodes.size(); ++q)
    for (std::size_t a = 0; a < 3; ++a) f[3 * static_cast<std::size_t>(m.cell_nodes[q]) + a] += part[3 * q + a];
  return f;
}
std::vector<Stress6> cell_means(const VolumeMesh& m, const StressField& stress) {
  std::vector<Stress6> r(m.cells());
  parallel_for(m.cells(), 256, [&](std::size_t a, std::size_t b) {
    for (std::size_t c = a; c < b; ++c) {
      const CellShape s = cell_shape(m, c);
      r[c].fill(0);
      for (std::size_t q = 0; q < s.points; ++q) {
        const Stress6 S = stress(c, place(m, c, s, s.point[q]));
        for (std::size_t k = 0; k < 6; ++k) r[c][k] += S[k] * s.point[q].weight / s.volume;
      }
    }
  });
  return r;
}
std::vector<OuterFace> outer_faces(const VolumeMesh& m) {
  std::set<std::array<int, 4>> wall;
  for (auto& w : m.walls) {
    auto k = w.node;
    std::sort(k.begin(), k.end());
    wall.insert(k);
  }
  std::vector<OuterFace> r;
  const auto f = all_cell_faces(m);
  for (std::size_t i = 0; i < f.size(); ++i) {
    if ((i > 0 && f[i - 1].key == f[i].key) || (i + 1 < f.size() && f[i + 1].key == f[i].key) || wall.count(f[i].key)) continue;
    const auto c = static_cast<std::size_t>(f[i].cell);
    OuterFace o;
    o.cell = f[i].cell;
    std::size_t n = 0;
    for (int l : cell_faces(m.type[c])[static_cast<std::size_t>(f[i].face)]) o.node[n++] = m.cell_nodes[m.start[c] + static_cast<std::size_t>(l)];
    auto at = [&](std::size_t k) { return m.nodes[static_cast<std::size_t>(o.node[k])]; };
    Vec3 inside, middle;
    for (std::size_t q = m.start[c]; q < m.start[c + 1]; ++q) inside += m.nodes[static_cast<std::size_t>(m.cell_nodes[q])] / static_cast<double>(m.start[c + 1] - m.start[c]);
    for (std::size_t k = 0; k < n; ++k) middle += at(k) / static_cast<double>(n);
    for (std::size_t k = 1; k + 1 < n; ++k) o.normal += cross(at(k) - at(0), at(k + 1) - at(0));
    o.normal = normalized(o.normal);
    if (dot(o.normal, middle - inside) < 0) {
      o.normal = o.normal * -1.0;
      std::reverse(o.node.begin(), o.node.begin() + static_cast<std::ptrdiff_t>(n));
    }
    r.push_back(o);
  }
  return r;
}
std::vector<double> surface_force(const VolumeMesh& m, const std::vector<OuterFace>& faces, const std::function<Vec3(const OuterFace&, const Vec3& x)>& traction) {
  std::vector<double> f(3 * m.nodes.size(), 0.0);
  for (auto& o : faces) {
    const std::size_t n = o.node[3] < 0 ? 3 : 4;
    const double g = 1 / std::sqrt(3.0);
    for (std::size_t q = 0; q < n; ++q) {
      std::array<double, 4> N{};
      Vec3 x, u, v;
      if (n == 3) {
        N = {1.0 / 6, 1.0 / 6, 1.0 / 6, 0};
        N[q] = 2.0 / 3;
        u = m.nodes[static_cast<std::size_t>(o.node[1])] - m.nodes[static_cast<std::size_t>(o.node[0])];
        v = m.nodes[static_cast<std::size_t>(o.node[2])] - m.nodes[static_cast<std::size_t>(o.node[0])];
      } else {
        static const double sx[4] = {-1, 1, 1, -1}, sy[4] = {-1, -1, 1, 1};
        for (std::size_t k = 0; k < 4; ++k) {
          N[k] = 0.25 * (1 + sx[k] * sx[q] * g) * (1 + sy[k] * sy[q] * g);
          u += m.nodes[static_cast<std::size_t>(o.node[k])] * (0.25 * sx[k] * (1 + sy[k] * sy[q] * g));
          v += m.nodes[static_cast<std::size_t>(o.node[k])] * (0.25 * sy[k] * (1 + sx[k] * sx[q] * g));
        }
      }
      for (std::size_t k = 0; k < n; ++k) x += m.nodes[static_cast<std::size_t>(o.node[k])] * N[k];
      const Vec3 t = traction(o, x) * (norm(cross(u, v)) * (n == 3 ? 1.0 / 6 : 1.0));
      for (std::size_t k = 0; k < n; ++k) {
        const std::size_t d = 3 * static_cast<std::size_t>(o.node[k]);
        f[d] += N[k] * t.x;
        f[d + 1] += N[k] * t.y;
        f[d + 2] += N[k] * t.z;
      }
    }
  }
  return f;
}

std::vector<double> wall_force(const VolumeMesh& m, const std::vector<Overlap>& ov, const Stress6& s) {
  return wall_force(m, ov, [&](std::size_t, const Vec3&) { return s; });
}
std::vector<double> wall_force(const VolumeMesh& m, const std::vector<Overlap>& ov, const StressField& stress) {
  std::vector<double> f(3 * m.nodes.size(), 0.0);
  for (auto& p : wall_points(m, ov)) {
    auto side = [&](int face) { return traction(stress(static_cast<std::size_t>(m.walls[static_cast<std::size_t>(face)].cell), p.position), p.normal); };
    const Vec3 t = (side(p.face0) + side(p.face1)) * (0.5 * p.weight);
    auto add = [&](int node, double w) {
      if (node < 0) return;
      const std::size_t d = 3 * static_cast<std::size_t>(node);
      f[d] += w * t.x;
      f[d + 1] += w * t.y;
      f[d + 2] += w * t.z;
    };
    for (std::size_t k = 0; k < 4; ++k) {
      add(p.node0[k], -p.n0[k]);
      add(p.node1[k], p.n1[k]);
    }
  }
  return f;
}
Stress6 mohr_coulomb_step(const MohrCoulomb&, const Stress6&, const Stress6&) { todo("mohr_coulomb_step", "GM-9"); }

}  // namespace stratonix::fem
