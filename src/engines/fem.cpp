// Finite elements shared by pressure and mechanics (STX-TN-19 sections 6.1 and 7).
#include "stratonix/engines/fem.hpp"

#include <algorithm>
#include <cmath>
#include <set>

#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/engines/walls.hpp"

namespace stratonix::fem {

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

namespace {
/// Principal values (descending) and axes (columns of Q) of a symmetric tensor, by Jacobi rotations.
void principal(const Stress6& s, double value[3], double Q[3][3]) {
  double A[3][3] = {{s[0], s[3], s[4]}, {s[3], s[1], s[5]}, {s[4], s[5], s[2]}};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) Q[i][j] = i == j ? 1 : 0;
  for (int sweep = 0; sweep < 30; ++sweep) {
    const double off = A[0][1] * A[0][1] + A[0][2] * A[0][2] + A[1][2] * A[1][2], on = A[0][0] * A[0][0] + A[1][1] * A[1][1] + A[2][2] * A[2][2];
    if (off <= 1e-32 * on || off == 0) break;
    for (int p = 0; p < 2; ++p)
      for (int q = p + 1; q < 3; ++q) {
        if (A[p][q] == 0) continue;
        const double h = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = (h >= 0 ? 1.0 : -1.0) / (std::fabs(h) + std::sqrt(h * h + 1)), c = 1 / std::sqrt(t * t + 1), d = t * c;
        for (int k = 0; k < 3; ++k) { const double a = A[k][p], b = A[k][q]; A[k][p] = c * a - d * b; A[k][q] = d * a + c * b; }
        for (int k = 0; k < 3; ++k) { const double a = A[p][k], b = A[q][k]; A[p][k] = c * a - d * b; A[q][k] = d * a + c * b; }
        for (int k = 0; k < 3; ++k) { const double a = Q[k][p], b = Q[k][q]; Q[k][p] = c * a - d * b; Q[k][q] = d * a + c * b; }
      }
  }
  int order[3] = {0, 1, 2};
  std::stable_sort(order, order + 3, [&](int a, int b) { return A[a][a] > A[b][b]; });
  double R[3][3];
  for (int k = 0; k < 3; ++k) {
    value[k] = A[order[k]][order[k]];
    for (int i = 0; i < 3; ++i) R[i][k] = Q[i][order[k]];
  }
  std::copy(&R[0][0], &R[0][0] + 9, &Q[0][0]);
}
/// The planes of the yield surface in principal stresses, compression positive, descending: a . s <= b, with the
/// direction r of plastic flow.
struct Plane { double a[3], r[3], b; };
struct Surface { std::array<Plane, 6> plane; double top; };
Surface surface(const MohrCoulomb& m) {
  const double sp = std::sin(m.friction_angle), sd = std::sin(m.dilation_angle), N = (1 + sp) / (1 - sp), D = (1 + sd) / (1 - sd);
  const double tension = N > 1 ? std::min(m.tensile, m.ucs / (N - 1)) : m.tensile;  // not beyond the tip of the cone
  Surface s;
  s.top = std::max({m.ucs, tension, 1.0});
  s.plane[0] = {{1, 0, -N}, {1, 0, -D}, m.ucs};   // largest and smallest
  s.plane[1] = {{0, 1, -N}, {0, 1, -D}, m.ucs};   // middle and smallest: the edge where the two largest are equal
  s.plane[2] = {{1, -N, 0}, {1, -D, 0}, m.ucs};   // largest and middle: the edge where the two smallest are equal
  s.plane[3] = {{0, 0, -1}, {0, 0, -1}, tension};
  s.plane[4] = {{0, -1, 0}, {0, -1, 0}, tension};
  s.plane[5] = {{-1, 0, 0}, {-1, 0, 0}, tension};
  return s;
}
}  // namespace

double mohr_coulomb_excess(const MohrCoulomb& r, const Stress6& stress) {
  double p[3], Q[3][3];
  principal(flip_sign(stress), p, Q);
  double most = -1e300;
  for (auto& f : surface(r).plane) most = std::max(most, f.a[0] * p[0] + f.a[1] * p[1] + f.a[2] * p[2] - f.b);
  return most;
}

Stress6 mohr_coulomb_step(const MohrCoulomb& r, const Stress6& stress, const Stress6& strain_step, Matrix6* tangent, bool* yields) {
  const double G = r.young / (2 * (1 + r.poisson)), L = r.young * r.poisson / ((1 + r.poisson) * (1 - 2 * r.poisson));
  const double volume = strain_step[0] + strain_step[1] + strain_step[2];
  Stress6 trial = stress;
  for (std::size_t k = 0; k < 6; ++k) trial[k] += k < 3 ? L * volume + 2 * G * strain_step[k] : G * strain_step[k];
  if (tangent)
    for (std::size_t i = 0; i < 6; ++i)
      for (std::size_t j = 0; j < 6; ++j) (*tangent)[i][j] = i < 3 && j < 3 ? L + (i == j ? 2 * G : 0) : i == j ? G : 0;
  if (yields) *yields = false;
  double t[3], Q[3][3];
  principal(flip_sign(trial), t, Q);
  const Surface f = surface(r);
  const double small = 1e-10 * std::max({f.top, std::fabs(t[0]), std::fabs(t[2])});
  auto value = [&](const Plane& p, const double* s) { return p.a[0] * s[0] + p.a[1] * s[1] + p.a[2] * s[2] - p.b; };
  double most = -1e300;
  for (auto& p : f.plane) most = std::max(most, value(p, t));
  if (most <= small) return trial;
  if (yields) *yields = true;
  // which planes the stress returns to: one, two (an edge) or three (a tip); the first set that leaves every plane
  // satisfied with flow outwards
  auto stiff = [&](const double* x, double* y) {
    const double v = L * (x[0] + x[1] + x[2]);
    for (int k = 0; k < 3; ++k) y[k] = v + 2 * G * x[k];
  };
  double s[3], inverse[3][3] = {};
  int set[3] = {0, 0, 0}, many = 0;
  auto attempt = [&](std::initializer_list<int> which) {
    const int n = static_cast<int>(which.size());
    int id[3] = {0, 0, 0};
    std::copy(which.begin(), which.end(), id);
    double M[3][6] = {}, Dr[3][3];
    for (int j = 0; j < n; ++j) stiff(f.plane[static_cast<std::size_t>(id[j])].r, Dr[j]);
    double large = 0;
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) {
        const auto& p = f.plane[static_cast<std::size_t>(id[i])];
        M[i][j] = p.a[0] * Dr[j][0] + p.a[1] * Dr[j][1] + p.a[2] * Dr[j][2];
        M[i][n + j] = i == j ? 1 : 0;
        large = std::max(large, std::fabs(M[i][j]));
      }
    for (int c = 0; c < n; ++c) {
      int best = c;
      for (int i = c + 1; i < n; ++i)
        if (std::fabs(M[i][c]) > std::fabs(M[best][c])) best = i;
      if (!(std::fabs(M[best][c]) > 1e-12 * large)) return false;
      if (best != c) std::swap_ranges(M[c], M[c] + 6, M[best]);
      for (int i = 0; i < n; ++i) {
        if (i == c) continue;
        const double q = M[i][c] / M[c][c];
        for (int k = c; k < 2 * n; ++k) M[i][k] -= q * M[c][k];
      }
      const double d = M[c][c];
      for (int k = c; k < 2 * n; ++k) M[c][k] /= d;
    }
    double x[3] = {t[0], t[1], t[2]};
    for (int i = 0; i < n; ++i) {
      double flow = 0;
      for (int j = 0; j < n; ++j) flow += M[i][n + j] * value(f.plane[static_cast<std::size_t>(id[j])], t);
      if (flow < -1e-12 * std::fabs(most) / G) return false;
      for (int k = 0; k < 3; ++k) x[k] -= flow * Dr[i][k];
    }
    if (x[0] < x[1] - small || x[1] < x[2] - small) return false;
    for (auto& p : f.plane)
      if (value(p, x) > small) return false;
    std::copy(x, x + 3, s);
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < n; ++j) inverse[i][j] = M[i][n + j];
    std::copy(id, id + 3, set);
    many = n;
    return true;
  };
  bool found = false;
  for (int a = 0; a < 6 && !found; ++a) found = attempt({a});
  for (int a = 0; a < 6 && !found; ++a)
    for (int b = a + 1; b < 6 && !found; ++b) found = attempt({a, b});
  for (int a = 0; a < 6 && !found; ++a)
    for (int b = a + 1; b < 6 && !found; ++b)
      for (int c = b + 1; c < 6 && !found; ++c) found = attempt({a, b, c});
  if (!found) {  // the tip
    const double sp = std::sin(r.friction_angle), N = (1 + sp) / (1 - sp), tip = -(N > 1 ? std::min(r.tensile, r.ucs / (N - 1)) : r.tensile);
    s[0] = s[1] = s[2] = tip;
  }
  Stress6 out;
  static const int at[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
  for (std::size_t k = 0; k < 6; ++k) {
    out[k] = 0;
    for (int q = 0; q < 3; ++q) out[k] -= Q[at[k][0]][q] * s[q] * Q[at[k][1]][q];
  }
  if (tangent) {
    // in the principal axes: elastic less what flows; and the turning of the axes, seen as a shear stiffness
    double P[3][3], shear[3];
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) P[i][j] = found ? L + (i == j ? 2 * G : 0) : 0;
    if (found) {
      double Dr[3][3], Da[3][3];
      for (int k = 0; k < many; ++k) {
        stiff(f.plane[static_cast<std::size_t>(set[k])].r, Dr[k]);
        stiff(f.plane[static_cast<std::size_t>(set[k])].a, Da[k]);
      }
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          for (int k = 0; k < many; ++k)
            for (int l = 0; l < many; ++l) P[i][j] -= Dr[k][i] * inverse[k][l] * Da[l][j];
    }
    static const int pair[3][2] = {{0, 1}, {0, 2}, {1, 2}};
    for (int k = 0; k < 3; ++k) {
      const double before = t[pair[k][0]] - t[pair[k][1]];
      shear[k] = before > small ? G * std::max(0.0, s[pair[k][0]] - s[pair[k][1]]) / before : found ? G : 0;
    }
    // strain in the principal axes from the global one (engineering shear), and stress back
    double T[6][6];
    for (int k = 0; k < 6; ++k)
      for (int g = 0; g < 6; ++g) {
        const int a = at[k][0], b = at[k][1], i = at[g][0], j = at[g][1];
        const double v = Q[i][a] * Q[j][b] + (g < 3 ? 0 : Q[j][a] * Q[i][b]);
        T[k][g] = k < 3 ? (g < 3 ? Q[i][a] * Q[i][a] : Q[i][a] * Q[j][a]) : (g < 3 ? 2 * Q[i][a] * Q[i][b] : v);
      }
    double C[6][6] = {};
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) C[i][j] = P[i][j];
      C[3 + i][3 + i] = shear[i];
    }
    for (int g = 0; g < 6; ++g)
      for (int h = 0; h < 6; ++h) {
        double v = 0;
        for (int k = 0; k < 6; ++k)
          for (int l = 0; l < 6; ++l) v += T[k][g] * C[k][l] * T[l][h];
        (*tangent)[static_cast<std::size_t>(g)][static_cast<std::size_t>(h)] = v;
      }
  }
  return out;
}

}  // namespace stratonix::fem
