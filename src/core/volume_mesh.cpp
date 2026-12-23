// The unstructured volume mesh (STX-TN-19 section 5).
#include "stratonix/core/volume_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "stratonix/core/error.hpp"

namespace stratonix {

const std::vector<std::vector<int>>& cell_faces(CellType t) {
  // outward for a cell of positive volume
  static const std::vector<std::vector<int>> tet{{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {2, 0, 3}};
  static const std::vector<std::vector<int>> pyr{{0, 3, 2, 1}, {0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}};
  static const std::vector<std::vector<int>> pri{{0, 2, 1}, {3, 4, 5}, {0, 1, 4, 3}, {1, 2, 5, 4}, {2, 0, 3, 5}};
  static const std::vector<std::vector<int>> hex{{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
  switch (t) {
    case CellType::Tetrahedron: return tet;
    case CellType::Pyramid: return pyr;
    case CellType::Prism: return pri;
    default: return hex;
  }
}

const std::vector<ShapePoint>& cell_quadrature(CellType t) {
  static const auto make = [](CellType c) {
    std::vector<ShapePoint> q;
    const double g = 1 / std::sqrt(3.0);
    if (c == CellType::Tetrahedron) {
      ShapePoint s;
      s.weight = 1.0 / 6;
      s.n = {0.25, 0.25, 0.25, 0.25};
      s.d = {Vec3{-1, -1, -1}, Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}};
      q.push_back(s);
    } else if (c == CellType::Prism) {
      for (auto [a, b] : {std::pair{1.0 / 6, 1.0 / 6}, {2.0 / 3, 1.0 / 6}, {1.0 / 6, 2.0 / 3}})
        for (double z : {-g, g}) {
          ShapePoint s;
          s.weight = 1.0 / 6;
          const double L[3] = {1 - a - b, a, b}, dr[3] = {-1, 1, 0}, ds[3] = {-1, 0, 1};
          for (int k = 0; k < 2; ++k) {
            const double sg = k ? 1.0 : -1.0, h = (1 + sg * z) / 2;
            for (int i = 0; i < 3; ++i) {
              s.n.push_back(L[i] * h);
              s.d.push_back({dr[i] * h, ds[i] * h, sg * L[i] / 2});
            }
          }
          q.push_back(s);
        }
    } else {
      // hexahedron; the pyramid is the hexahedron whose top face has closed to the apex
      static const double C[8][3] = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1}, {-1, -1, 1}, {1, -1, 1}, {1, 1, 1}, {-1, 1, 1}};
      for (double x : {-g, g})
        for (double y : {-g, g})
          for (double z : {-g, g}) {
            ShapePoint s;
            s.weight = 1;
            for (auto& p : C) {
              const double a = 1 + p[0] * x, b = 1 + p[1] * y, e = 1 + p[2] * z;
              s.n.push_back(a * b * e / 8);
              s.d.push_back({p[0] * b * e / 8, a * p[1] * e / 8, a * b * p[2] / 8});
            }
            if (c == CellType::Pyramid) {
              for (int i = 5; i < 8; ++i) {
                s.n[4] += s.n[static_cast<std::size_t>(i)];
                s.d[4] += s.d[static_cast<std::size_t>(i)];
              }
              s.n.resize(5);
              s.d.resize(5);
            }
            q.push_back(s);
          }
    }
    return q;
  };
  static const std::vector<ShapePoint> tet = make(CellType::Tetrahedron), pyr = make(CellType::Pyramid), pri = make(CellType::Prism), hex = make(CellType::Hexahedron);
  switch (t) {
    case CellType::Tetrahedron: return tet;
    case CellType::Pyramid: return pyr;
    case CellType::Prism: return pri;
    default: return hex;
  }
}

double jacobian(const VolumeMesh& m, std::size_t cell, const ShapePoint& q) {
  Vec3 a, b, c;  // derivatives of the position by the three local coordinates
  const int* n = &m.cell_nodes[m.start[cell]];
  for (std::size_t i = 0; i < q.n.size(); ++i) {
    const Vec3& p = m.nodes[static_cast<std::size_t>(n[i])];
    a += p * q.d[i].x;
    b += p * q.d[i].y;
    c += p * q.d[i].z;
  }
  return dot(a, cross(b, c));
}

double cell_volume(const VolumeMesh& m, std::size_t cell) {
  double v = 0;
  for (auto& q : cell_quadrature(m.type[cell])) v += jacobian(m, cell, q) * q.weight;
  return v;
}

std::vector<CellFace> all_cell_faces(const VolumeMesh& m) {
  std::vector<CellFace> f;
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const auto& faces = cell_faces(m.type[c]);
    const int* n = &m.cell_nodes[m.start[c]];
    for (std::size_t k = 0; k < faces.size(); ++k) {
      CellFace x;
      x.key = {-1, -1, -1, -1};
      for (std::size_t i = 0; i < faces[k].size(); ++i) x.key[i] = n[faces[k][i]];
      std::sort(x.key.begin(), x.key.end());
      x.cell = static_cast<int>(c);
      x.face = static_cast<int>(k);
      f.push_back(x);
    }
  }
  std::sort(f.begin(), f.end(), [](const CellFace& a, const CellFace& b) { return a.key != b.key ? a.key < b.key : a.cell < b.cell; });
  return f;
}

VolumeMeshQuality volume_mesh_quality(const VolumeMesh& m) {
  VolumeMeshQuality q;
  if (!m.cells()) return q;
  const double inf = std::numeric_limits<double>::infinity();
  q.min_volume = q.min_jacobian = inf;
  q.min_angle = 180;
  BBox box;
  for (auto& p : m.nodes) box.add(p);
  std::size_t below = 0;
  for (std::size_t c = 0; c < m.cells(); ++c) {
    double v = 0;
    for (auto& s : cell_quadrature(m.type[c])) {
      const double j = jacobian(m, c, s) * s.weight;
      v += j;
      q.min_jacobian = std::min(q.min_jacobian, j);
    }
    q.volume += v;
    q.min_volume = std::min(q.min_volume, v);
    // angle between two faces that share an edge: 180 degrees less the angle between the outward normals
    const auto& faces = cell_faces(m.type[c]);
    const int* n = &m.cell_nodes[m.start[c]];
    std::vector<Vec3> nr;
    for (auto& f : faces) {
      auto P = [&](std::size_t i) { return m.nodes[static_cast<std::size_t>(n[f[i]])]; };
      nr.push_back(normalized(f.size() == 3 ? cross(P(1) - P(0), P(2) - P(0)) : cross(P(2) - P(0), P(3) - P(1))));
    }
    double worst = 180;
    for (std::size_t a = 0; a < faces.size(); ++a)
      for (std::size_t b = a + 1; b < faces.size(); ++b) {
        int shared = 0;
        for (int i : faces[a]) shared += static_cast<int>(std::count(faces[b].begin(), faces[b].end(), i));
        if (shared == 2) worst = std::min(worst, rad2deg(std::acos(std::clamp(-dot(nr[a], nr[b]), -1.0, 1.0))));
      }
    q.min_angle = std::min(q.min_angle, worst);
    below += worst < 5;
  }
  q.share_below_5deg = static_cast<double>(below) / static_cast<double>(m.cells());
  // faces: two cells inside, one cell on the outside of the block and on fault walls
  std::vector<std::array<int, 4>> walls;
  for (auto& w : m.walls) {
    auto k = w.node;
    std::sort(k.begin(), k.end());
    walls.push_back(k);
  }
  std::sort(walls.begin(), walls.end());
  const double eps = 1e-9 * std::max({box.hi.x - box.lo.x, box.hi.y - box.lo.y, box.hi.z - box.lo.z});
  auto outside = [&](const std::array<int, 4>& k) {
    bool on[6] = {true, true, true, true, true, true};
    for (int i : k) {
      if (i < 0) continue;
      const Vec3& p = m.nodes[static_cast<std::size_t>(i)];
      const double d[6] = {p.x - box.lo.x, box.hi.x - p.x, p.y - box.lo.y, box.hi.y - p.y, p.z - box.lo.z, box.hi.z - p.z};
      for (int s = 0; s < 6; ++s) on[s] = on[s] && d[s] <= eps;
    }
    return on[0] || on[1] || on[2] || on[3] || on[4] || on[5];
  };
  const auto f = all_cell_faces(m);
  for (std::size_t i = 0; i < f.size();) {
    std::size_t j = i + 1;
    while (j < f.size() && f[j].key == f[i].key) ++j;
    if (j - i > 2) ++q.shared_by_more;
    if (j - i == 1 && !std::binary_search(walls.begin(), walls.end(), f[i].key) && !outside(f[i].key)) ++q.open_faces;
    i = j;
  }
  return q;
}

}  // namespace stratonix
