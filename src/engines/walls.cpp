// Integration points on fault walls whose faces do not match (STX-TN-19 section 5.5).
#include "stratonix/engines/walls.hpp"

#include <algorithm>
#include <cmath>
#include <map>

#include "stratonix/core/error.hpp"

namespace stratonix::fem {
namespace {
using P2 = std::array<double, 2>;
/// Shape values of a face at a point given in fault coordinates.
void shape(const WallFace& w, const std::array<P2, 4>& c, const P2& p, std::array<int, 4>& node, std::array<double, 4>& n) {
  node = w.node;
  if (w.node[3] < 0) {
    const double ax = c[1][0] - c[0][0], ay = c[1][1] - c[0][1], bx = c[2][0] - c[0][0], by = c[2][1] - c[0][1], d = ax * by - ay * bx;
    const double px = p[0] - c[0][0], py = p[1] - c[0][1];
    n[1] = (px * by - py * bx) / d;
    n[2] = (ax * py - ay * px) / d;
    n[0] = 1 - n[1] - n[2];
    n[3] = 0;
    return;
  }
  double x = 0, y = 0;  // the bilinear map of the square, inverted by Newton's method
  for (int it = 0; it < 30; ++it) {
    const double s[4] = {(1 - x) * (1 - y) / 4, (1 + x) * (1 - y) / 4, (1 + x) * (1 + y) / 4, (1 - x) * (1 + y) / 4};
    const double dx[4] = {-(1 - y) / 4, (1 - y) / 4, (1 + y) / 4, -(1 + y) / 4}, dy[4] = {-(1 - x) / 4, -(1 + x) / 4, (1 + x) / 4, (1 - x) / 4};
    double r[2] = {-p[0], -p[1]}, J[2][2] = {{0, 0}, {0, 0}};
    for (std::size_t k = 0; k < 4; ++k)
      for (std::size_t i = 0; i < 2; ++i) {
        r[i] += s[k] * c[k][i];
        J[i][0] += dx[k] * c[k][i];
        J[i][1] += dy[k] * c[k][i];
      }
    const double d = J[0][0] * J[1][1] - J[0][1] * J[1][0];
    const double ux = (r[0] * J[1][1] - r[1] * J[0][1]) / d, uy = (J[0][0] * r[1] - J[1][0] * r[0]) / d;
    x -= ux;
    y -= uy;
    if (std::fabs(ux) + std::fabs(uy) < 1e-14) break;
  }
  n = {(1 - x) * (1 - y) / 4, (1 + x) * (1 - y) / 4, (1 + x) * (1 + y) / 4, (1 - x) * (1 + y) / 4};
}
}  // namespace

WallPoint wall_point_at(const VolumeMesh& m, const Overlap& o, const std::array<double, 2>& at) {
  WallPoint p;
  p.fault = o.fault;
  p.face0 = o.face0;
  p.face1 = o.face1;
  p.normal = o.normal;
  shape(m.walls[static_cast<std::size_t>(o.face0)], o.corners0, at, p.node0, p.n0);
  shape(m.walls[static_cast<std::size_t>(o.face1)], o.corners1, at, p.node1, p.n1);
  for (std::size_t i = 0; i < 4; ++i)
    if (p.node0[i] >= 0) p.position += m.nodes[static_cast<std::size_t>(p.node0[i])] * p.n0[i];
  return p;
}

std::vector<WallPoint> wall_points(const VolumeMesh& m, const std::vector<Overlap>& overlaps) {
  std::vector<WallPoint> r;
  const double q[3][2] = {{1.0 / 6, 1.0 / 6}, {2.0 / 3, 1.0 / 6}, {1.0 / 6, 2.0 / 3}};
  for (auto& o : overlaps)
    for (std::size_t k = 1; k + 1 < o.polygon.size(); ++k) {
      const P2 &a = o.polygon[0], &b = o.polygon[k], &c = o.polygon[k + 1];
      const double area = 0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
      if (!(area > 0)) continue;
      for (auto& g : q) {
        const P2 at{a[0] + g[0] * (b[0] - a[0]) + g[1] * (c[0] - a[0]), a[1] + g[0] * (b[1] - a[1]) + g[1] * (c[1] - a[1])};
        WallPoint p = wall_point_at(m, o, at);
        p.weight = area * o.area_factor / 3;
        r.push_back(p);
      }
    }
  return r;
}

std::vector<WallJump> wall_jumps(const std::vector<WallPoint>& points) {
  struct Sum { double area = 0; Vec3 normal; std::map<int, double> w; };
  std::map<std::pair<int, int>, Sum> at;  // fault, node of wall 0
  for (auto& p : points)
    for (std::size_t a = 0; a < 4; ++a) {
      if (p.node0[a] < 0) continue;
      Sum& s = at[{p.fault, p.node0[a]}];
      const double w = p.weight * p.n0[a];
      s.area += w;
      s.normal += p.normal * w;
      for (std::size_t b = 0; b < 4; ++b) {
        if (p.node0[b] >= 0) s.w[p.node0[b]] -= w * p.n0[b];
        if (p.node1[b] >= 0) s.w[p.node1[b]] += w * p.n1[b];
      }
    }
  std::vector<WallJump> r;
  for (auto& [key, s] : at) {
    if (!(s.area > 0)) continue;
    WallJump j;
    j.fault = key.first;
    j.node = key.second;
    j.area = s.area;
    j.normal = normalized(s.normal);
    for (auto& [n, w] : s.w) j.weight.push_back({n, w / s.area});
    r.push_back(std::move(j));
  }
  return r;
}

std::vector<WallJump> facing_nodes(const std::vector<WallPoint>& points) {
  // the dual functions of every face of wall 0: psi_a = sum of A(a, b) N_b with A = D M^-1, where M is the matrix of
  // the integrals of N_a N_b over the face and D holds its row sums on the diagonal
  using Matrix = std::array<std::array<double, 4>, 4>;
  struct Face { Matrix M{}, A{}; std::size_t n = 4; };
  std::map<int, Face> face;
  for (auto& p : points) {
    Face& f = face[p.face0];
    f.n = p.node0[3] < 0 ? 3 : 4;
    for (std::size_t a = 0; a < f.n; ++a)
      for (std::size_t b = 0; b < f.n; ++b) f.M[a][b] += p.weight * p.n0[a] * p.n0[b];
  }
  for (auto& [index, f] : face) {  // M is symmetric and positive: elimination without pivots
    const std::size_t n = f.n;
    double B[4][8] = {};
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) { B[i][j] = f.M[i][j]; B[i][n + i] += f.M[i][j]; }
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = i + 1; j < n; ++j) {
        const double q = B[j][i] / B[i][i];
        for (std::size_t k = i; k < 2 * n; ++k) B[j][k] -= q * B[i][k];
      }
    for (std::size_t i = n; i-- > 0;)
      for (std::size_t c = 0; c < n; ++c) {
        double x = B[i][n + c];
        for (std::size_t k = i + 1; k < n; ++k) x -= B[i][k] * f.A[c][k];
        f.A[c][i] = x / B[i][i];
      }
  }
  struct Sum { double area = 0; Vec3 normal; std::map<int, double> w; };
  std::map<std::pair<int, int>, Sum> at;  // fault, node of wall 0
  for (auto& p : points) {
    const Face& f = face.at(p.face0);
    for (std::size_t a = 0; a < f.n; ++a) {
      double psi = 0;
      for (std::size_t b = 0; b < f.n; ++b) psi += f.A[a][b] * p.n0[b];
      Sum& s = at[{p.fault, p.node0[a]}];
      s.area += p.weight * p.n0[a];
      s.normal += p.normal * (p.weight * p.n0[a]);
      for (std::size_t b = 0; b < 4; ++b)
        if (p.node1[b] >= 0) s.w[p.node1[b]] += p.weight * psi * p.n1[b];
    }
  }
  std::vector<WallJump> r;
  for (auto& [key, s] : at) {
    if (!(s.area > 0)) continue;
    WallJump j;
    j.fault = key.first;
    j.node = key.second;
    j.area = s.area;
    j.normal = normalized(s.normal);
    j.weight.push_back({j.node, -1.0});
    double sum = 0;
    for (auto& [n, w] : s.w)
      if (std::fabs(w) > 1e-9 * s.area) sum += w;
    for (auto& [n, w] : s.w)
      if (std::fabs(w) > 1e-9 * s.area) j.weight.push_back({n, w / sum});
    std::sort(j.weight.begin(), j.weight.end());
    r.push_back(std::move(j));
  }
  return r;
}

}  // namespace stratonix::fem
