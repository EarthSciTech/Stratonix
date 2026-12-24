// Shared by the geomechanics tests (STX-TN-19 section 10): generic values (assumed; none describes
// a real site), box meshes and small helpers. The input values are those of the note's reference
// scripts (Appendix A and B).
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <set>
#include <string>
#include <vector>

#include "../stx_test.hpp"
#include "stratonix/core/volume_mesh.hpp"
#include "stratonix/engines/flow.hpp"
#include "stratonix/engines/geomech.hpp"
#include "stratonix/repr/mesher.hpp"

namespace gmfx {
using namespace stratonix;

inline constexpr double kPiGm = 3.14159265358979323846, kMilliDarcy = 9.869233e-16, kG = 9.81, kDay = 86400.0, kYear = 365.25 * 86400.0;
// reservoir
inline constexpr double E = 10e9, NU = 0.25, ALPHA = 0.9, PHI = 0.20, K_RES = 300.0, CPP = 3.9e-10;
// brine
inline constexpr double CW = 4.5e-10, VISC = 6.0e-4;
// fault rock
inline constexpr double TF = 0.3, KF = 0.1;

inline double shear_modulus(double e = E, double nu = NU) { return e / (2 * (1 + nu)); }
inline double bulk_modulus(double e = E, double nu = NU) { return e / (3 * (1 - 2 * nu)); }

inline std::vector<double> linspace(double a, double b, int n) {
  std::vector<double> v(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) v[static_cast<std::size_t>(i)] = a + (b - a) * i / (n - 1);
  return v;
}
/// n values from x0 to x1 whose spacing grows from about h0 (reference script: far()).
inline std::vector<double> graded(double x0, double x1, int n, double h0) {
  std::vector<double> v(static_cast<std::size_t>(n));
  const double r = std::log(1 + (x1 - x0) / h0);
  for (int i = 0; i < n; ++i) v[static_cast<std::size_t>(i)] = x0 + (std::exp(r * i / (n - 1)) - 1) * h0;
  v.back() = x1;
  return v;
}
/// Sorted, with values closer than 1e-6 m merged.
inline std::vector<double> merged(std::vector<std::vector<double>> parts) {
  std::vector<double> v, o;
  for (auto& p : parts) v.insert(v.end(), p.begin(), p.end());
  std::sort(v.begin(), v.end());
  for (double x : v)
    if (o.empty() || x - o.back() > 1e-6) o.push_back(x);
  return o;
}
inline std::vector<double> negated(std::vector<double> v) {
  for (double& x : v) x = -x;
  return v;
}

enum class Shape { Hexahedra, Prisms, Tetrahedra };
inline const char* shape_name(Shape s) { return s == Shape::Hexahedra ? "hexahedra" : s == Shape::Prisms ? "prisms" : "tetrahedra"; }

/// Append a block of cells on the grid lines xs, ys, zs; `map` moves the nodes. Returns the first node number.
inline int add_box(VolumeMesh& m, const std::vector<double>& xs, const std::vector<double>& ys, const std::vector<double>& zs, Shape shape = Shape::Hexahedra,
                   const std::function<Vec3(const Vec3&)>& map = {}) {
  const int base = static_cast<int>(m.nodes.size()), nx = static_cast<int>(xs.size()), ny = static_cast<int>(ys.size()), nz = static_cast<int>(zs.size());
  if (m.unit_names.empty()) m.unit_names = {"Rock"};
  for (double z : zs)
    for (double y : ys)
      for (double x : xs) m.nodes.push_back(map ? map(Vec3{x, y, z}) : Vec3{x, y, z});
  auto id = [&](int i, int j, int k) { return base + i + nx * (j + ny * k); };
  for (int k = 0; k + 1 < nz; ++k)
    for (int j = 0; j + 1 < ny; ++j)
      for (int i = 0; i + 1 < nx; ++i) {
        const int n[8] = {id(i, j, k), id(i + 1, j, k), id(i + 1, j + 1, k), id(i, j + 1, k), id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)};
        if (shape == Shape::Hexahedra) {
          m.add_cell(CellType::Hexahedron, {n[0], n[1], n[2], n[3], n[4], n[5], n[6], n[7]}, 0);
        } else if (shape == Shape::Prisms) {
          m.add_cell(CellType::Prism, {n[0], n[1], n[2], n[4], n[5], n[6]}, 0);
          m.add_cell(CellType::Prism, {n[0], n[2], n[3], n[4], n[6], n[7]}, 0);
        } else {  // six tetrahedra around the diagonal n0-n6
          const int around[7] = {1, 2, 3, 7, 4, 5, 1};
          for (int q = 0; q < 6; ++q) m.add_cell(CellType::Tetrahedron, {n[0], n[around[q]], n[around[q + 1]], n[6]}, 0);
        }
      }
  return base;
}
/// The faces of the cells from `first_cell` on whose nodes are all `on` the fault become its wall.
inline void tag_wall(VolumeMesh& m, int wall, std::size_t first_cell, const std::function<bool(const Vec3&)>& on) {
  static const int hex[6][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
  for (std::size_t c = first_cell; c < m.cells(); ++c) {
    if (m.type[c] != CellType::Hexahedron) throw std::runtime_error("tag_wall: hexahedra only");
    const int* n = &m.cell_nodes[m.start[c]];
    for (auto& f : hex) {
      bool all = true;
      for (int q : f) all = all && on(m.nodes[static_cast<std::size_t>(n[q])]);
      if (all) m.walls.push_back({0, wall, {n[f[0]], n[f[1]], n[f[2]], n[f[3]]}, static_cast<int>(c)});
    }
  }
}
inline std::vector<int> nodes_where(const VolumeMesh& m, const std::function<bool(const Vec3&)>& f) {
  std::vector<int> v;
  for (std::size_t i = 0; i < m.nodes.size(); ++i)
    if (f(m.nodes[i])) v.push_back(static_cast<int>(i));
  return v;
}
inline Vec3 centre(const VolumeMesh& m, std::size_t cell) {
  Vec3 c{0, 0, 0};
  for (std::size_t q = m.start[cell]; q < m.start[cell + 1]; ++q) c = c + m.nodes[static_cast<std::size_t>(m.cell_nodes[q])];
  return c * (1.0 / static_cast<double>(m.start[cell + 1] - m.start[cell]));
}
inline std::array<double, 3> iso(double k) { return {k, k, k}; }
/// Roller supports: no movement across the sides, fixed base.
inline std::vector<geomech::FixedDof> rollers(const VolumeMesh& m) {
  Vec3 lo = m.nodes[0], hi = m.nodes[0];
  for (auto& p : m.nodes) {
    lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
    hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
  }
  std::vector<geomech::FixedDof> f;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const auto& p = m.nodes[i];
    const int n = static_cast<int>(i);
    if (std::fabs(p.x - lo.x) < 1e-9 || std::fabs(p.x - hi.x) < 1e-9) f.push_back({n, 0, 0});
    if (std::fabs(p.y - lo.y) < 1e-9 || std::fabs(p.y - hi.y) < 1e-9) f.push_back({n, 1, 0});
    if (std::fabs(p.z - lo.z) < 1e-9) f.push_back({n, 2, 0});
  }
  return f;
}
/// Relative difference, printed with the names of the test table.
inline double relative(const char* what, double reference, double got, const char* unit) {
  const double e = reference != 0 ? std::fabs(got - reference) / std::fabs(reference) : std::fabs(got);
  std::printf("  %s: known %.7g, got %.7g %s (difference %.3g)\n", what, reference, got, unit, e);
  return e;
}
/// Overlaps of every fault from planes fitted to the walls.
inline std::vector<Overlap> plane_overlaps(const VolumeMesh& m, double* uncovered = nullptr) {
  std::vector<Overlap> all;
  for (std::size_t f = 0; f < m.fault_names.size(); ++f) {
    auto r = repr::overlap_polygons(m, static_cast<int>(f), repr::fitted_plane_coordinates(m, static_cast<int>(f)));
    all.insert(all.end(), r.overlaps.begin(), r.overlaps.end());
    if (uncovered) *uncovered = std::max(*uncovered, r.uncovered);
  }
  return all;
}
}  // namespace gmfx
