// Three-dimensional mechanics (STX-TN-19 sections 7 to 9).
//
// Linear shape functions, three displacements per node, and the change of volume averaged over each cell (B-bar).
// The change of total stress is C : strain - biot dp I - 3 K expansion dT I.
//
// Faults: at every node of wall 0 the movement of wall 1 against wall 0 is an unknown of its own and replaces the
// movement of that node (with the dual functions of engines/walls.hpp each node of wall 0 occurs in one jump only). A
// stiff or sliding fault then acts on the diagonal alone, instead of tying many nodes with very stiff springs.
#include "stratonix/engines/geomech.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <tuple>

#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/core/detmath.hpp"
#include "stratonix/engines/walls.hpp"

namespace stratonix::geomech {
namespace {
using std::size_t;
size_t S(int i) { return static_cast<size_t>(i); }
[[noreturn]] void refuse(const std::string& w) { throw Error(ErrorCode::InvalidArgument, "mechanics: " + w); }
double at(const Vec3& v, size_t d) { return d == 0 ? v.x : d == 1 ? v.y : v.z; }

struct Moduli { double bulk, shear; };
Moduli moduli(const Elastic& e) { return {e.young / (3 * (1 - 2 * e.poisson)), e.young / (2 * (1 + e.poisson))}; }

/// Stiffness of one cell (3 n x 3 n), and the forces of pressure, temperature and weight on its nodes.
struct Cell {
  size_t n = 0;
  std::array<double, 576> K;
  std::array<double, 24> f;
};
/// Change of pressure of a cell (Pa).
double cell_pressure(const Input& in, size_t c, const fem::CellShape& s) {
  if (!in.cell_pressure_change.empty()) return in.cell_pressure_change[c];
  if (in.pressure_change.empty()) return 0;
  double mean = 0;
  for (size_t q = 0; q < s.points; ++q)
    for (size_t i = 0; i < s.n; ++i) mean += s.point[q].weight * s.point[q].n[i] * in.pressure_change[S(in.mesh->cell_nodes[in.mesh->start[c] + i])];
  return mean / s.volume;
}
bool layered(const Input& in, size_t c) { return !in.layered.empty() && in.layered[c].young_across > 0; }
/// Pressure and temperature push on a cell like this isotropic stress (Pa).
double push(const Input& in, size_t c, const fem::CellShape& s) {
  double p = 0;
  if (!in.biot.empty()) p = in.biot[c] * cell_pressure(in, c, s);
  if (!in.expansion.empty() && !layered(in, c)) p += 3 * moduli(in.rock[c]).bulk * in.expansion[c] * in.temperature_change[c];
  return p;
}
/// The push of temperature on layered rock, which differs with the direction (tension positive, so that heating is negative).
fem::Stress6 heated(const Input& in, size_t c, const fem::Matrix6& C) {
  fem::Stress6 t{};
  if (!in.expansion.empty())
    for (size_t i = 0; i < 6; ++i) t[i] = -(C[i][0] + C[i][1] + C[i][2]) * in.expansion[c] * in.temperature_change[c];
  return t;
}
void load(const Input& in, size_t c, const fem::CellShape& s, Cell& r) {
  if (layered(in, c) && !in.expansion.empty()) {
    const auto t = heated(in, c, fem::layered_stiffness(in.rock[c].young, in.rock[c].poisson, in.layered[c]));
    for (size_t i = 0; i < s.n; ++i) {
      const Vec3& g = s.mean[i];
      r.f[3 * i] -= s.volume * (t[0] * g.x + t[3] * g.y + t[4] * g.z);
      r.f[3 * i + 1] -= s.volume * (t[3] * g.x + t[1] * g.y + t[5] * g.z);
      r.f[3 * i + 2] -= s.volume * (t[4] * g.x + t[5] * g.y + t[2] * g.z);
    }
  }
  const double p = push(in, c, s), weight = in.density.empty() ? 0 : in.density[c] * in.gravity;
  for (size_t i = 0; i < s.n; ++i) {
    for (size_t a = 0; a < 3; ++a) r.f[3 * i + a] += p * s.volume * at(s.mean[i], a);
    if (weight != 0)
      for (size_t q = 0; q < s.points; ++q) r.f[3 * i + 2] -= weight * s.point[q].weight * s.point[q].n[i];
  }
}
std::array<std::array<double, 24>, 6> strain_rows(const fem::CellShape& s, const fem::CellPoint& q);
Cell layered_matrix(const Input& in, size_t c, const fem::CellShape& s) {
  const fem::Matrix6 C = fem::layered_stiffness(in.rock[c].young, in.rock[c].poisson, in.layered[c]);
  Cell r;
  r.n = s.n;
  const size_t m = 3 * s.n;
  std::fill(r.K.begin(), r.K.begin() + static_cast<std::ptrdiff_t>(m * m), 0.0);
  r.f.fill(0);
  load(in, c, s, r);
  for (size_t q = 0; q < s.points; ++q) {
    const auto B = strain_rows(s, s.point[q]);
    double CB[6][24];
    for (size_t i = 0; i < 6; ++i)
      for (size_t j = 0; j < m; ++j) {
        double v = 0;
        for (size_t l = 0; l < 6; ++l) v += C[i][l] * B[l][j];
        CB[i][j] = v * s.point[q].weight;
      }
    for (size_t i = 0; i < m; ++i)
      for (size_t j = i; j < m; ++j)
        for (size_t l = 0; l < 6; ++l) r.K[i * m + j] += B[l][i] * CB[l][j];
  }
  for (size_t i = 0; i < m; ++i)
    for (size_t j = 0; j < i; ++j) r.K[i * m + j] = r.K[j * m + i];
  return r;
}
Cell cell_matrix(const Input& in, size_t c) {
  const fem::CellShape s = fem::cell_shape(*in.mesh, c);
  if (layered(in, c)) return layered_matrix(in, c, s);
  const auto [bulk, shear] = moduli(in.rock[c]);
  Cell r;
  r.n = s.n;
  const size_t m = 3 * s.n;
  std::fill(r.K.begin(), r.K.begin() + static_cast<std::ptrdiff_t>(m * m), 0.0);
  r.f.fill(0);
  load(in, c, s, r);
  for (size_t i = 0; i < s.n; ++i) {
    for (size_t j = i; j < s.n; ++j) {
      double k[3][3];
      for (size_t a = 0; a < 3; ++a)
        for (size_t b = 0; b < 3; ++b) k[a][b] = bulk * s.volume * at(s.mean[i], a) * at(s.mean[j], b);
      for (size_t q = 0; q < s.points; ++q) {
        const Vec3 &gi = s.point[q].g[i], &gj = s.point[q].g[j];
        const double w = shear * s.point[q].weight, both = dot(gi, gj);
        for (size_t a = 0; a < 3; ++a)
          for (size_t b = 0; b < 3; ++b) k[a][b] += w * ((a == b ? both : 0) + at(gi, b) * at(gj, a) - 2.0 / 3 * at(gi, a) * at(gj, b));
      }
      for (size_t a = 0; a < 3; ++a)
        for (size_t b = 0; b < 3; ++b) {
          r.K[(3 * i + a) * m + 3 * j + b] = k[a][b];
          r.K[(3 * j + b) * m + 3 * i + a] = k[a][b];
        }
    }
  }
  return r;
}
/// The forces alone.
Cell cell_load(const Input& in, size_t c) {
  const fem::CellShape s = fem::cell_shape(*in.mesh, c);
  Cell r;
  r.n = s.n;
  r.f.fill(0);
  load(in, c, s, r);
  return r;
}
/// Strain and change of total stress of a cell, averaged over it.
std::pair<fem::Stress6, fem::Stress6> cell_response(const Input& in, size_t c, const std::vector<double>& u) {
  const fem::CellShape s = fem::cell_shape(*in.mesh, c);
  const auto [bulk, shear] = moduli(in.rock[c]);
  double d[3][3] = {};
  for (size_t i = 0; i < s.n; ++i)
    for (size_t a = 0; a < 3; ++a)
      for (size_t b = 0; b < 3; ++b) d[a][b] += u[3 * S(in.mesh->cell_nodes[in.mesh->start[c] + i]) + a] * at(s.mean[i], b);
  const double volume = d[0][0] + d[1][1] + d[2][2], p = push(in, c, s), iso = (bulk - 2 * shear / 3) * volume - p;
  const fem::Stress6 e{d[0][0], d[1][1], d[2][2], d[0][1] + d[1][0], d[0][2] + d[2][0], d[1][2] + d[2][1]};
  if (layered(in, c)) {
    const auto C = fem::layered_stiffness(in.rock[c].young, in.rock[c].poisson, in.layered[c]);
    fem::Stress6 t = heated(in, c, C);
    for (size_t i = 0; i < 6; ++i) {
      if (i < 3) t[i] -= p;
      for (size_t j = 0; j < 6; ++j) t[i] += C[i][j] * e[j];
    }
    return {e, t};
  }
  return {e, {iso + 2 * shear * e[0], iso + 2 * shear * e[1], iso + 2 * shear * e[2], shear * e[3], shear * e[4], shear * e[5]}};
}

/// The part of a fault that belongs to one node of its wall 0.
struct Contact {
  fem::WallJump jump;
  Vec3 x;
  FaultPoint law;
  double stiffness(size_t a, size_t b) const {  // N/m
    return jump.area * ((a == b ? law.shear_stiffness : 0) + (law.normal_stiffness - law.shear_stiffness) * at(jump.normal, a) * at(jump.normal, b));
  }
};

void validate(const Input& in) {
  if (!in.mesh || in.mesh->cells() == 0) refuse("no mesh");
  const size_t c = in.mesh->cells(), n = in.mesh->nodes.size();
  auto size = [&](size_t have, size_t want, const char* what, bool needed = false) {
    if ((needed || have > 0) && have != want) refuse(std::string(what) + (want == c ? " is needed for every cell" : " is needed for every node"));
  };
  size(in.rock.size(), c, "the stiffness", true);
  size(in.biot.size(), c, "the Biot coefficient");
  size(in.pressure_change.size(), n, "the pressure change");
  size(in.cell_pressure_change.size(), c, "the pressure change");
  size(in.expansion.size(), c, "the thermal expansion");
  size(in.temperature_change.size(), c, "the temperature change", !in.expansion.empty());
  size(in.density.size(), c, "the density");
  size(in.layered.size(), c, "the stiffness across the layers");
  size(in.force.size(), 3 * n, "the outside force");
  for (size_t k = 0; k < c; ++k)
    if (!(in.rock[k].young > 0) || !(in.rock[k].poisson > -1) || !(in.rock[k].poisson < 0.5)) refuse("cell " + std::to_string(k) + " needs a Young's modulus above 0 and a Poisson's ratio between -1 and 0.5");
  for (size_t k = 0; k < in.layered.size(); ++k)
    if (layered(in, k))
      if (const auto why = fem::layered_error(in.rock[k].young, in.rock[k].poisson, in.layered[k]); !why.empty()) refuse("layered rock in cell " + std::to_string(k) + ": " + why);
  for (auto& f : in.fixed)
    if (f.node < 0 || S(f.node) >= n || f.direction < 0 || f.direction > 2) refuse("a fixed movement names no node of the mesh");
  for (auto& g : in.tied)
    if (g.nodes.empty() || g.direction < 0 || g.direction > 2) refuse("nodes that move together are missing");
  if (in.overlaps && !in.overlaps->empty() && !in.fault) refuse("a mesh with open faults needs their properties");
}

/// How the movements of the nodes follow from the unknowns: u = sum of factor * unknown, plus a constant from the
/// movements that are given. Most follow directly (u = x); the others are listed.
struct Links {
  struct Row { std::vector<std::pair<int, double>> x, given; };
  std::vector<int> special;               // per degree of freedom: its row, or -1
  std::vector<Row> row;
  std::vector<char> gone;                 // degrees of freedom that are no unknown
  std::vector<char> held;                 // movements that are given
  std::vector<int> jump_at;               // per node: the contact whose jump takes its place, or -1
  std::vector<int> moves_with;            // per node: the node on the other wall that a closed fault ties it to most, or itself
  bool plain(int node) const { return special[3 * S(node)] < 0 && special[3 * S(node) + 1] < 0 && special[3 * S(node) + 2] < 0; }
  /// The constants, by degree of freedom, for the movements given now.
  std::vector<double> constants(const Input& in) const {
    std::vector<double> value(special.size(), 0.0), r(special.size(), 0.0);
    for (auto& f : in.fixed) value[3 * S(f.node) + S(f.direction)] = f.value;
    for (size_t d = 0; d < r.size(); ++d)
      if (special[d] >= 0)
        for (auto& [h, w] : row[S(special[d])].given) r[d] += w * value[S(h)];
    return r;
  }
  template <class F> void each_given(size_t d, F f) const {
    if (special[d] >= 0)
      for (auto& [h, w] : row[S(special[d])].given) f(h, w);
  }
  template <class F> void each(size_t d, F f) const {
    if (special[d] < 0) f(static_cast<int>(d), 1.0);
    else
      for (auto& [c, w] : row[S(special[d])].x) f(c, w);
  }
};
/// One jump across a fault in terms of the unknowns.
struct JumpRow { std::vector<std::pair<int, double>> x; };

/// Compressed-row pattern with 3 x 3 entries for every pair of nodes that share a group. Every node has its diagonal.
CsrMatrix pattern(size_t n, const std::vector<std::vector<int>>& extra, const VolumeMesh& m, const std::vector<int>& group_of_cell) {
  // groups: the nodes of a cell, or a list in `extra` that takes their place (group_of_cell >= 0) or stands alone
  std::vector<char> alone(extra.size(), 1);
  for (int g : group_of_cell)
    if (g >= 0) alone[S(g)] = 0;
  std::vector<size_t> first(n + 1, 0);
  auto each = [&](auto f) {
    for (size_t c = 0; c < m.cells(); ++c) {
      if (group_of_cell[c] < 0)
        for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) f(m.cell_nodes[q], static_cast<int>(c));
      else
        for (int v : extra[S(group_of_cell[c])]) f(v, -1 - group_of_cell[c]);
    }
    for (size_t g = 0; g < extra.size(); ++g)
      if (alone[g])
        for (int v : extra[g]) f(v, -1 - static_cast<int>(g));
  };
  each([&](int v, int) { ++first[S(v) + 1]; });
  for (size_t i = 0; i < n; ++i) first[i + 1] += first[i];
  std::vector<int> of(first[n]);
  std::vector<size_t> next(first.begin(), first.end() - 1);
  each([&](int v, int g) { of[next[S(v)]++] = g; });
  std::vector<std::vector<int>> chunk((n + 4095) / 4096);
  std::vector<size_t> count(n, 0);
  parallel_for(n, 4096, [&](size_t a, size_t b) {
    std::vector<int> row;
    for (size_t i = a; i < b; ++i) {
      row.assign(1, static_cast<int>(i));
      for (size_t k = first[i]; k < first[i + 1]; ++k) {
        if (of[k] >= 0) row.insert(row.end(), m.cell_nodes.begin() + static_cast<std::ptrdiff_t>(m.start[S(of[k])]), m.cell_nodes.begin() + static_cast<std::ptrdiff_t>(m.start[S(of[k]) + 1]));
        else row.insert(row.end(), extra[S(-1 - of[k])].begin(), extra[S(-1 - of[k])].end());
      }
      std::sort(row.begin(), row.end());
      row.erase(std::unique(row.begin(), row.end()), row.end());
      count[i] = row.size();
      auto& out = chunk[a / 4096];
      out.insert(out.end(), row.begin(), row.end());
    }
  });
  CsrMatrix A;
  A.rows = A.cols = 3 * n;
  A.start.assign(3 * n + 1, 0);
  for (size_t i = 0; i < n; ++i)
    for (size_t a = 0; a < 3; ++a) A.start[3 * i + a + 1] = A.start[3 * i + a] + 3 * count[i];
  A.col.resize(A.start.back());
  A.val.assign(A.start.back(), 0.0);
  size_t i = 0;
  for (auto& c : chunk) {
    size_t k = 0;
    while (k < c.size()) {
      for (size_t a = 0; a < 3; ++a)
        for (size_t j = 0; j < count[i]; ++j)
          for (size_t b = 0; b < 3; ++b) A.col[A.start[3 * i + a] + 3 * j + b] = 3 * c[k + j] + static_cast<int>(b);
      k += count[i++];
    }
  }
  return A;
}
void add_entry(CsrMatrix& A, int r, int c, double v) {
  const auto begin = A.col.begin() + static_cast<std::ptrdiff_t>(A.start[S(r)]), end = A.col.begin() + static_cast<std::ptrdiff_t>(A.start[S(r) + 1]);
  A.val[static_cast<size_t>(std::lower_bound(begin, end, c) - A.col.begin())] += v;
}
/// Adds a 3 x 3 block for nodes i and j.
void add_block(CsrMatrix& A, int i, int j, const double* k, size_t stride) {
  const size_t r = 3 * S(i), first = A.start[r], n = A.start[r + 1] - first;
  const auto it = std::lower_bound(A.col.begin() + static_cast<std::ptrdiff_t>(first), A.col.begin() + static_cast<std::ptrdiff_t>(first + n), 3 * j);
  const size_t at = static_cast<size_t>(it - A.col.begin()) - first;
  for (size_t a = 0; a < 3; ++a)
    for (size_t b = 0; b < 3; ++b) A.val[A.start[r + a] + at + b] += k[a * stride + b];
}
/// A small matrix K between quantities that are sums of unknowns: adds T^T K T to the large one, one side after the other.
struct Condensed {
  std::vector<std::vector<std::pair<int, double>>> row;  // T, by row
  void add_row(const Links& l, size_t d) {
    row.emplace_back();
    l.each(d, [&](int x, double w) { row.back().push_back({x, w}); });
  }
  template <class F> void apply(CsrMatrix& A, F K) const {
    std::vector<int> x;
    for (auto& r : row)
      for (auto& [c, w] : r) x.push_back(c);
    std::sort(x.begin(), x.end());
    x.erase(std::unique(x.begin(), x.end()), x.end());
    const size_t n = row.size(), m = x.size();
    std::vector<std::vector<std::pair<size_t, double>>> t(n);
    for (size_t p = 0; p < n; ++p)
      for (auto& [c, w] : row[p]) t[p].push_back({static_cast<size_t>(std::lower_bound(x.begin(), x.end(), c) - x.begin()), w});
    std::vector<double> KT(n * m, 0.0), out(m * m, 0.0);
    for (size_t p = 0; p < n; ++p)
      for (size_t q = 0; q < n; ++q)
        if (const double k = K(p, q); k != 0)
          for (auto& [c, w] : t[q]) KT[p * m + c] += k * w;
    for (size_t p = 0; p < n; ++p)
      for (auto& [r, w] : t[p])
        for (size_t c = 0; c < m; ++c) out[r * m + c] += w * KT[p * m + c];
    for (size_t r = 0; r < m; ++r) {
      size_t k = A.start[S(x[r])];
      for (size_t c = 0; c < m; ++c) {  // both are in ascending order
        while (A.col[k] != x[c]) ++k;
        A.val[k] += out[r * m + c];
      }
    }
  }
};
template <class F> void add_contact(CsrMatrix& A, const std::array<JumpRow, 3>& jump, F stiffness) {
  Condensed t;
  for (auto& j : jump) t.row.push_back(j.x);
  t.apply(A, stiffness);
}
/// The six movements of a rigid body, by row; zero in the rows that are held.
std::vector<double> rigid_modes(const VolumeMesh& m, const std::vector<char>& held) {
  Vec3 mid;
  for (auto& p : m.nodes) mid += p / static_cast<double>(m.nodes.size());
  double size = 0;
  for (auto& p : m.nodes) size = std::max(size, norm(p - mid));
  std::vector<double> r(18 * m.nodes.size(), 0.0);
  for (size_t i = 0; i < m.nodes.size(); ++i) {
    const Vec3 p = (m.nodes[i] - mid) / size;
    const double row[3][6] = {{1, 0, 0, 0, p.z, -p.y}, {0, 1, 0, -p.z, 0, p.x}, {0, 0, 1, p.y, -p.x, 0}};
    for (size_t a = 0; a < 3; ++a)
      if (!held[3 * i + a]) std::copy(row[a], row[a] + 6, &r[6 * (3 * i + a)]);
  }
  return r;
}
JumpRow jump_row(const Links& l, const Contact& c, size_t direction) {
  std::map<int, double> sum;
  JumpRow r;
  const size_t own = 3 * S(c.jump.node) + direction;
  for (auto& [b, w] : c.jump.weight) {
    const size_t d = 3 * S(b) + direction;
    l.each(d, [&, f = w](int x, double v) { sum[x] += f * v; });
  }
  double most = 0;
  for (auto& [x, v] : sum) most = std::max(most, std::fabs(v));
  for (auto& [x, v] : sum)
    if (std::fabs(v) > 1e-13 * std::max(1.0, most) || x == static_cast<int>(own)) r.x.push_back({x, v});  // the others cancel
  return r;
}
Links make_links(const Input& in, const std::vector<Contact>& contacts) {
  const size_t n = in.mesh->nodes.size(), dofs = 3 * n;
  Links l;
  l.special.assign(dofs, -1);
  l.gone.assign(dofs, 0);
  l.held.assign(dofs, 0);
  l.jump_at.assign(n, -1);
  l.moves_with.resize(n);
  for (size_t i = 0; i < n; ++i) l.moves_with[i] = static_cast<int>(i);
  auto add = [&](size_t d, Links::Row r) {
    if (l.special[d] >= 0) l.row[S(l.special[d])] = std::move(r);
    else { l.special[d] = static_cast<int>(l.row.size()); l.row.push_back(std::move(r)); }
  };
  for (auto& f : in.fixed) {
    const size_t d = 3 * S(f.node) + S(f.direction);
    add(d, {{}, {{static_cast<int>(d), 1.0}}});
    l.gone[d] = l.held[d] = 1;
  }
  std::vector<char> tied(dofs, 0);
  for (auto& g : in.tied)
    for (int v : g.nodes) {
      const size_t d = 3 * S(v) + S(g.direction);
      if (l.held[d]) refuse("a node is both held and tied to others");
      tied[d] = 1;
      if (v == g.nodes[0]) continue;
      add(d, {{{3 * g.nodes[0] + g.direction, 1.0}}, {}});
      l.gone[d] = 1;
    }
  // the jumps: each takes the place of the movement of its node on wall 0. Where faults cross, that node can lie on wall 1
  // of another fault, whose jump then follows from this one: resolved one after the other, and never in a circle.
  for (size_t k = 0; k < contacts.size(); ++k) {
    int& at_node = l.jump_at[S(contacts[k].jump.node)];
    if (at_node < 0) at_node = static_cast<int>(k);
  }
  std::vector<char> state(n, 0);  // 1 being resolved, 2 done
  std::vector<std::pair<int, size_t>> stack;
  for (size_t start = 0; start < n; ++start) {
    if (l.jump_at[start] < 0 || state[start]) continue;
    stack.push_back({static_cast<int>(start), 0});
    state[start] = 1;
    while (!stack.empty()) {
      const int v = stack.back().first;
      if (l.jump_at[S(v)] < 0) { state[S(v)] = 2; stack.pop_back(); continue; }  // found in a circle
      const auto& w = contacts[S(l.jump_at[S(v)])].jump.weight;
      if (stack.back().second < w.size()) {
        const int b = w[stack.back().second++].first;
        if (b == v || l.jump_at[S(b)] < 0 || state[S(b)] == 2) continue;
        if (state[S(b)] == 1) { l.jump_at[S(b)] = -1; continue; }  // a circle: that one stays an ordinary node
        state[S(b)] = 1;
        stack.push_back({b, 0});
        continue;
      }
      stack.pop_back();
      state[S(v)] = 2;
      if (l.jump_at[S(v)] < 0) continue;
      double own = 0;
      for (auto& [b, wb] : w)
        if (b == v) own = wb;
      if (!(own < -1e-6)) { l.jump_at[S(v)] = -1; continue; }
      for (size_t a = 0; a < 3; ++a) {
        const size_t d = 3 * S(v) + a;
        if (l.held[d] || tied[d]) continue;
        std::map<int, double> sum, given;
        Links::Row r;
        for (auto& [b, wb] : w) {
          if (b == v) continue;
          const size_t e = 3 * S(b) + a;
          l.each(e, [&, f = wb / -own](int x, double c) { sum[x] += f * c; });
          l.each_given(e, [&, f = wb / -own](int h, double c) { given[h] += f * c; });
        }
        r.given.assign(given.begin(), given.end());
        sum[static_cast<int>(d)] += 1 / own;
        for (auto& [x, c] : sum)
          if (c != 0) r.x.push_back({x, c});
        add(d, std::move(r));
      }
      int most = v;
      double weight = 0;
      for (auto& [b, wb] : w)
        if (b != v && wb > weight) { weight = wb; most = b; }
      l.moves_with[S(v)] = most;
    }
  }
  // where faults cross, a node of wall 0 has more than one jump. The others take the place of a node they face, unless
  // they already follow from the jumps chosen so far.
  std::map<int, std::vector<int>> used;  // unknown: rows with it, for the rows near crossings
  std::vector<size_t> left;
  for (size_t k = 0; k < contacts.size(); ++k)
    if (l.jump_at[S(contacts[k].jump.node)] != static_cast<int>(k)) left.push_back(k);
  if (left.empty()) return l;
  for (size_t q = 0; q < l.row.size(); ++q)
    for (auto& [x, c] : l.row[q].x) used[x].push_back(static_cast<int>(q));
  for (size_t k : left) {
    int node = -1;
    double most = 0.2;
    for (size_t a = 0; a < 3 && node < 0; ++a)
      for (auto& [x, c] : jump_row(l, contacts[k], a).x)
        if (std::fabs(c) > most && x % 3 == static_cast<int>(a) && l.special[S(x)] < 0 && !tied[S(x)] && l.jump_at[S(x / 3)] < 0) { most = std::fabs(c); node = x / 3; }
    if (node < 0) continue;
    for (size_t a = 0; a < 3; ++a) {
      const int d = 3 * node + static_cast<int>(a);
      if (l.special[S(d)] >= 0 || tied[S(d)]) continue;
      const JumpRow j = jump_row(l, contacts[k], a);
      double own = 0;
      for (auto& [x, c] : j.x)
        if (x == d) own = c;
      if (std::fabs(own) < 0.1) continue;
      Links::Row r;  // the node by the jump, which gets its number
      std::map<int, double> fixed;
      for (auto& [b, wb] : contacts[k].jump.weight) l.each_given(3 * S(b) + a, [&, f = -wb / own](int h, double c) { fixed[h] += f * c; });
      r.given.assign(fixed.begin(), fixed.end());
      for (auto& [x, c] : j.x) r.x.push_back({x, x == d ? 1 / own : -c / own});
      for (int q : used[d]) {
        Links::Row& other = l.row[S(q)];
        double f = 0;
        std::map<int, double> sum;
        for (auto& [x, c] : other.x) (x == d ? f : sum[x]) += c;
        if (f == 0) continue;
        std::map<int, double> given(other.given.begin(), other.given.end());
        for (auto& [h, c] : r.given) given[h] += f * c;
        other.given.assign(given.begin(), given.end());
        for (auto& [x, c] : r.x) {
          if (!sum.contains(x) && x != d) used[x].push_back(q);
          sum[x] += f * c;
        }
        other.x.clear();
        for (auto& [x, c] : sum)
          if (std::fabs(c) > 1e-14) other.x.push_back({x, c});
      }
      for (auto& [x, c] : r.x)
        if (x != d) used[x].push_back(static_cast<int>(l.row.size()));
      used[d].push_back(static_cast<int>(l.row.size()));
      add(S(d), std::move(r));
    }
    l.jump_at[S(node)] = static_cast<int>(k);
    l.moves_with[S(node)] = contacts[k].jump.node;
  }
  return l;
}
std::unique_ptr<Preconditioner> preconditioner(const Input& in, const CsrMatrix& A, const Links& l, const std::vector<Contact>& contacts, bool sliding = false) {
  const VolumeMesh& m = *in.mesh;
  const size_t n = m.nodes.size();
  // which nodes move together, by stiffness over squared distance. Cells far wider than thick do not show it in the
  // entries of the matrix. A node whose place a jump has taken is represented by the node it faces most.
  std::vector<int> as(n);
  std::vector<char> hold(3 * n, 0);
  for (size_t i = 0; i < n; ++i) {
    int v = static_cast<int>(i);
    for (int step = 0; step < 8; ++step) v = l.moves_with[S(v)];
    as[i] = v;
    for (size_t a = 0; a < 3; ++a) hold[3 * i + a] = l.gone[3 * i + a] || l.jump_at[i] >= 0;
  }
  Triplets e;
  for (size_t c = 0; c < m.cells(); ++c) {
    const Moduli k = moduli(in.rock[c]);
    const double v = cell_volume(m, c) * (k.bulk + 4 * k.shear / 3);
    for (size_t i = m.start[c]; i < m.start[c + 1]; ++i)
      for (size_t j = m.start[c]; j < m.start[c + 1]; ++j) {
        const int a = m.cell_nodes[i], b = m.cell_nodes[j];
        if (i == j) continue;
        if (sliding && l.jump_at[S(a)] >= 0 && l.jump_at[S(b)] >= 0 && contacts[S(l.jump_at[S(a)])].jump.fault == contacts[S(l.jump_at[S(b)])].jump.fault) {
          const Vec3 d = m.nodes[S(a)] - m.nodes[S(b)];  // slip varies as evenly along a fault as movement does in the rock
          e.add(a, b, v / dot(d, d));
        }
        if (as[S(a)] == as[S(b)]) continue;
        const Vec3 d = m.nodes[S(a)] - m.nodes[S(b)];
        e.add(as[S(a)], as[S(b)], v / dot(d, d));
      }
  }
  const CsrMatrix ties = csr_from_triplets(n, n, e);
  MultigridOptions mg;
  mg.block = 3;
  mg.ties = &ties;
  mg.smoothing = 3;
  auto modes = rigid_modes(m, hold);
  if (sliding)
    for (size_t i = 0; i < n; ++i)
      for (size_t a = 0; a < 3; ++a)
        if (l.jump_at[i] >= 0 && !l.gone[3 * i + a]) modes[6 * (3 * i + a) + a] = 1;
  return multigrid_preconditioner(A, mg, modes);
}
}  // namespace

/// What stays the same while only the loads change.
struct System {
  std::vector<fem::WallPoint> points;
  std::vector<Contact> contacts;
  Links links;
  std::vector<std::array<JumpRow, 3>> jumps;
  std::vector<std::pair<int, int>> beside;  // per contact: a face on each wall there
  std::vector<int> group_of_cell;  // -1 where all movements of a cell's nodes are unknowns
  std::vector<int> held;           // the movements that are given: which, not how far
  CsrMatrix rock, A;               // without and with the springs of the faults; `rock` only with friction
  std::unique_ptr<Preconditioner> M;
  bool friction = false;
  std::vector<double> volume;      // per cell
  std::vector<Vec3> push;          // per cell node: mean gradient times volume, the force of a unit pressure
  std::vector<double> share;       // per cell node: volume that belongs to it
};

namespace {
std::shared_ptr<System> build(const Input& in) {
  const VolumeMesh& m = *in.mesh;
  const size_t n = m.nodes.size(), dofs = 3 * n;
  auto system = std::make_shared<System>();
  System& y = *system;
  if (in.overlaps && !in.overlaps->empty()) {
    y.points = fem::wall_points(m, *in.overlaps);
    for (auto& j : fem::facing_nodes(y.points)) {
      Contact c;
      c.x = m.nodes[S(j.node)];
      c.law = in.fault(j.fault, c.x);
      if (!(c.law.normal_stiffness > 0) || !(c.law.shear_stiffness > 0)) refuse("a fault needs normal and shear stiffnesses above 0");
      c.jump = std::move(j);
      y.contacts.push_back(std::move(c));
    }
  }

  y.links = make_links(in, y.contacts);
  std::map<std::pair<int, int>, std::pair<int, int>> beside;
  for (auto& p : y.points)
    for (int v : p.node0)
      if (v >= 0) beside.try_emplace({p.fault, v}, std::pair{p.face0, p.face1});
  for (auto& c : y.contacts) y.beside.push_back(beside.at({c.jump.fault, c.jump.node}));
  y.jumps.resize(y.contacts.size());
  const Links& links = y.links;
  const auto& contacts = y.contacts;
  auto& jumps = y.jumps;
  for (size_t k = 0; k < contacts.size(); ++k)
    for (size_t a = 0; a < 3; ++a) jumps[k][a] = jump_row(links, contacts[k], a);

  // nodes that share a cell or a fault, with the ones that take the place of others
  std::vector<std::vector<int>> extra;
  y.group_of_cell.assign(m.cells(), -1);
  auto& group_of_cell = y.group_of_cell;
  auto finish = [&](std::vector<int> v) {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    extra.push_back(std::move(v));
  };
  for (size_t c = 0; c < m.cells(); ++c) {
    bool plain = true;
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q) plain = plain && links.plain(m.cell_nodes[q]);
    if (plain) continue;
    std::vector<int> v;
    for (size_t q = m.start[c]; q < m.start[c + 1]; ++q)
      for (size_t a = 0; a < 3; ++a) links.each(3 * S(m.cell_nodes[q]) + a, [&](int x, double) { v.push_back(x / 3); });
    group_of_cell[c] = static_cast<int>(extra.size());
    finish(std::move(v));
  }
  for (auto& j : jumps) {
    std::vector<int> v;
    for (auto& row : j)
      for (auto& [x, w] : row.x) { (void)w; v.push_back(x / 3); }
    finish(std::move(v));
  }


  y.A = pattern(n, extra, m, group_of_cell);
  CsrMatrix& A = y.A;
  constexpr size_t batch = 2048;
  std::vector<Cell> cell(batch);
  for (size_t first = 0; first < m.cells(); first += batch) {
    const size_t many = std::min(batch, m.cells() - first);
    parallel_for(many, 64, [&](size_t a, size_t b) {
      for (size_t k = a; k < b; ++k) cell[k] = cell_matrix(in, first + k);
    });
    for (size_t k = 0; k < many; ++k) {
      const int* id = &m.cell_nodes[m.start[first + k]];
      const Cell& c = cell[k];
      const size_t w = 3 * c.n;
      if (group_of_cell[first + k] < 0) {
        for (size_t i = 0; i < c.n; ++i)
          for (size_t j = 0; j < c.n; ++j) add_block(A, id[i], id[j], &c.K[3 * i * w + 3 * j], w);
        continue;
      }
      // through the unknowns of its nodes: T^T K T, one side at a time
      Condensed t;
      for (size_t p = 0; p < w; ++p) t.add_row(links, 3 * S(id[p / 3]) + p % 3);
      t.apply(A, [&](size_t p, size_t q) { return c.K[p * w + q]; });
    }
  }
  for (size_t d = 0; d < dofs; ++d)
    if (links.gone[d]) add_entry(A, static_cast<int>(d), static_cast<int>(d), 1);
  for (auto& c : contacts) y.friction = y.friction || !c.law.bonded;
  if (y.friction || in.plastic) y.rock = A;
  for (size_t k = 0; k < contacts.size(); ++k) add_contact(A, jumps[k], [&](size_t a, size_t b) { return contacts[k].stiffness(a, b); });
  for (auto& f : in.fixed) y.held.push_back(3 * f.node + f.direction);
  std::sort(y.held.begin(), y.held.end());
  y.M = preconditioner(in, A, links, contacts);
  y.volume.resize(m.cells());
  y.push.resize(m.cell_nodes.size());
  y.share.assign(m.cell_nodes.size(), 0.0);
  parallel_for(m.cells(), 256, [&](size_t a, size_t b) {
    for (size_t c = a; c < b; ++c) {
      const fem::CellShape s = fem::cell_shape(m, c);
      y.volume[c] = s.volume;
      for (size_t i = 0; i < s.n; ++i) {
        y.push[m.start[c] + i] = s.mean[i] * s.volume;
        for (size_t q = 0; q < s.points; ++q) y.share[m.start[c] + i] += s.point[q].weight * s.point[q].n[i];
      }
    }
  });
  return system;
}
}  // namespace

namespace {
/// What a fault carries at one node: the change of the traction through it (on the footwall by the hanging wall, tension
/// positive), its change with the jump, and what it did.
struct Carried {
  Vec3 change;
  double tangent[3][3] = {}, smooth[3][3] = {};  // exact; and a symmetric part for the preconditioner
  Vec3 along;                                    // direction of sliding, scaled by the slope of the strength (friction)
  double normal = 0, dilated = 0;                // effective normal stress; opening by dilation
  Vec3 shear, slip;
  double strength = kNaN;                        // shear stress it can bear now
  FaultStatus status = FaultStatus::Stick;
};
struct Before { Vec3 slip; double dilated = 0; bool opened = false; };

/// Equations 15 and 16, with dilation, a tensile limit, and friction that weakens with slip.
Carried carried(const FaultPoint& f, const Before& old, const Vec3& jump, const Vec3& n) {
  Carried r;
  const double kn = f.normal_stiffness, ks = f.shear_stiffness, open = dot(jump, n);
  const Vec3 along = jump - n * open;
  auto normal_part = [&](double k) {
    for (size_t a = 0; a < 3; ++a)
      for (size_t b = 0; b < 3; ++b) r.tangent[a][b] += k * at(n, a) * at(n, b);
  };
  auto shear_part = [&](double k) {
    for (size_t a = 0; a < 3; ++a)
      for (size_t b = 0; b < 3; ++b) r.tangent[a][b] += k * ((a == b ? 1 : 0) - at(n, a) * at(n, b));
  };
  auto same = [&] { std::copy(&r.tangent[0][0], &r.tangent[0][0] + 9, &r.smooth[0][0]); };
  if (f.bonded) {
    normal_part(kn);
    shear_part(ks);
    same();
    r.change = n * (kn * open) + along * ks;
    r.normal = f.normal0 - kn * open - (f.pressure - f.pressure0);
    r.shear = f.shear0 + along * ks;
    r.slip = along;
    return r;
  }
  // a fault that has been open bears neither tension nor cohesion; and no tension beyond the tip of the friction line
  const double cohesion = old.opened ? 0 : f.cohesion, limit = old.opened ? 0 : f.friction > 0 ? std::min(f.tensile, f.cohesion / f.friction) : f.tensile;
  const double trial_n = f.normal0 - kn * (open - old.dilated);
  const Vec3 trial = f.shear0 + (along - old.slip) * ks;
  const double size = norm(trial);
  r.slip = old.slip;
  r.dilated = old.dilated;
  if (trial_n < -limit || (trial_n <= 0 && !(cohesion > 0) && limit == 0)) {  // open: carries nothing but the pressure in it
    r.status = FaultStatus::Open;
    r.slip = along + f.shear0 / ks;  // free to follow the walls
    r.normal = 0;
    r.strength = 0;
    normal_part(1e-9 * kn);
    shear_part(1e-9 * ks);
    same();
  } else {
    r.normal = trial_n;
    r.shear = trial;
    const double before = norm(old.slip), drop = f.weakening_slip > 0 ? f.friction - f.friction_after : 0;
    auto friction = [&](double slip) { return f.weakening_slip > 0 ? std::max(f.friction_after, f.friction - drop * slip / f.weakening_slip) : f.friction; };
    double mu = friction(before);
    if (size > cohesion + mu * trial_n) {  // slides: how far, with the strength at the end of the step
      r.status = FaultStatus::Slip;
      const double psi = std::tan(f.dilation);
      double weaker = f.weakening_slip > 0 && before < f.weakening_slip ? drop / f.weakening_slip : 0;  // loss of friction per metre
      double more = 0;
      for (int k = 0; k < 40; ++k) {  // linear but for the weakening
        const double sn = trial_n + kn * psi * more, g = size - ks * more - cohesion - friction(before + more) * sn;
        if (weaker > 0 && before + more >= f.weakening_slip) weaker = 0;
        const double slope = ks + friction(before + more) * kn * psi - weaker * sn, next = std::max(0.0, more + g / slope);
        if (std::fabs(next - more) <= 1e-15 * std::max(1e-3, next)) { more = next; break; }
        more = next;
      }
      const Vec3 m = trial / size;
      mu = friction(before + more);
      r.dilated = old.dilated + psi * more;
      r.normal = trial_n + kn * psi * more;
      r.slip = old.slip + m * more;
      r.shear = m * (size - ks * more);
      const double slope = ks + mu * kn * psi - weaker * r.normal;  // d more = (ks m . dg + mu kn n . dg) / slope
      const double keep = std::max(0.0, norm(r.shear)) / size;
      double full[3][3], even[3][3];
      for (size_t a = 0; a < 3; ++a)
        for (size_t b = 0; b < 3; ++b) {
          const double ma = at(m, a), mb = at(m, b), na = at(n, a), nb = at(n, b), side = (a == b ? 1 : 0) - na * nb - ma * mb;
          const double dmore = (ks * mb + mu * kn * nb) / slope;
          full[a][b] = kn * na * nb - kn * psi * na * dmore + ks * ma * mb - ks * ma * dmore + ks * keep * side;
          even[a][b] = kn * na * nb + std::max(0.0, ks - ks * ks / slope) * ma * mb + ks * keep * side;
        }
      std::copy(&full[0][0], &full[0][0] + 9, &r.tangent[0][0]);
      std::copy(&even[0][0], &even[0][0] + 9, &r.smooth[0][0]);
      r.along = m * mu;
    } else {
      normal_part(kn);
      shear_part(ks);
      same();
    }
    r.strength = cohesion + mu * r.normal;
  }
  // the walls carry the effective stress and the pressure between them
  r.change = n * -((r.normal - f.normal0) + (f.pressure - f.pressure0)) + (r.shear - f.shear0);
  return r;
}
/// Where faults slide, the force along them follows from the normal one. Adding friction times the normal row to the
/// row along the fault takes that dependence out, and what is left suits the symmetric multigrid.
class Sliding final : public Preconditioner {
 public:
  struct Turn { size_t node; Vec3 along, normal; };
  Sliding(std::unique_ptr<Preconditioner> inner, std::vector<Turn> t) : inner_(std::move(inner)), turn_(std::move(t)) {}
  void apply(const std::vector<double>& r, std::vector<double>& z) const override {
    work_ = r;
    for (auto& t : turn_) {
      double* w = &work_[3 * t.node];
      const double f = w[0] * t.normal.x + w[1] * t.normal.y + w[2] * t.normal.z;
      w[0] += f * t.along.x;
      w[1] += f * t.along.y;
      w[2] += f * t.along.z;
    }
    inner_->apply(work_, z);
  }
  std::string describe() const override { return inner_->describe(); }

 private:
  std::unique_ptr<Preconditioner> inner_;
  std::vector<Turn> turn_;
  mutable std::vector<double> work_;
};
/// Strain at an integration point, with the change of volume averaged over the cell; the last three engineering shear.
fem::Stress6 strain_at(const VolumeMesh& m, size_t c, const fem::CellShape& s, const fem::CellPoint& q, const std::vector<double>& u) {
  double d[3][3] = {}, mean = 0;
  for (size_t i = 0; i < s.n; ++i)
    for (size_t a = 0; a < 3; ++a) {
      const double v = u[3 * S(m.cell_nodes[m.start[c] + i]) + a];
      mean += v * at(s.mean[i], a);
      for (size_t b = 0; b < 3; ++b) d[a][b] += v * at(q.g[i], b);
    }
  const double shift = (mean - d[0][0] - d[1][1] - d[2][2]) / 3;
  return {d[0][0] + shift, d[1][1] + shift, d[2][2] + shift, d[0][1] + d[1][0], d[0][2] + d[2][0], d[1][2] + d[2][1]};
}
/// Row d (movement of node i) of the matrix that gives those strains.
std::array<std::array<double, 24>, 6> strain_rows(const fem::CellShape& s, const fem::CellPoint& q) {
  std::array<std::array<double, 24>, 6> B{};
  for (size_t i = 0; i < s.n; ++i)
    for (size_t a = 0; a < 3; ++a) {
      const size_t j = 3 * i + a;
      const double shift = (at(s.mean[i], a) - at(q.g[i], a)) / 3;
      for (size_t k = 0; k < 3; ++k) B[k][j] = shift + (k == a ? at(q.g[i], a) : 0);
      if (a != 2) B[3][j] = at(q.g[i], 1 - a);
      if (a != 1) B[4][j] = at(q.g[i], 2 - a);
      if (a != 0) B[5][j] = at(q.g[i], 3 - a);
    }
  return B;
}
/// What yielding takes from the elastic forces of the cells, and from their stiffness.
struct Yielding {
  std::vector<size_t> cells;                 // that can yield
  std::vector<fem::Stress6> stress;          // start plus what the skeleton carries, 8 per cell, as State
  std::vector<fem::Stress6> start;           // before the change
  std::vector<double> plastic;
  std::vector<double> pressure;              // yield pressure of compacting rock, 8 per cell
  std::vector<char> yields;                  // per cell: at its strength
  std::vector<char> soft;                    // per cell: its stiffness is not the elastic one
  std::vector<std::array<double, 24>> force; // per entry of `cells`: plastic less elastic
  std::vector<std::array<double, 576>> stiffness;
};
double size_of(const std::vector<double>& v) { return std::sqrt(dot(v, v)); }
}  // namespace

Result solve(const Input& in, State* state) {
  validate(in);
  const VolumeMesh& m = *in.mesh;
  const size_t n = m.nodes.size(), dofs = 3 * n;
  std::shared_ptr<const System> system = state ? state->system : nullptr;
  if (system) {  // still the one for these supports?
    std::vector<int> held;
    for (auto& f : in.fixed) held.push_back(3 * f.node + f.direction);
    std::sort(held.begin(), held.end());
    if (system->A.rows != dofs) refuse("the state belongs to another mesh");
    if (held != system->held || (in.plastic && system->rock.rows == 0)) system = nullptr;
  }
  if (!system) system = build(in);
  if (state) state->system = system;
  const auto& points = system->points;
  const auto& contacts = system->contacts;
  const auto& links = system->links;
  const auto& jumps = system->jumps;
  const auto& group_of_cell = system->group_of_cell;
  const std::vector<double> constant = links.constants(in);
  std::vector<Vec3> jump0(contacts.size());  // from the movements that are given
  std::vector<FaultPoint> law;
  std::vector<Before> old(contacts.size());
  for (size_t k = 0; k < contacts.size(); ++k) {
    for (auto& [i, w] : contacts[k].jump.weight) jump0[k] += Vec3{constant[3 * S(i)], constant[3 * S(i) + 1], constant[3 * S(i) + 2]} * w;
    law.push_back(in.fault_nodes.empty() ? in.fault(contacts[k].jump.fault, contacts[k].x) : in.fault_nodes.at(k));
    if (law[k].bonded != contacts[k].law.bonded) refuse("a fault changes between bonded and frictional during a run");
    if (state && !state->slip.empty()) old[k] = {state->slip.at(k), state->dilated.at(k), state->opened.at(k) != 0};
  }

  // loads
  std::vector<double> right(dofs, 0.0), part(3 * m.cell_nodes.size());
  parallel_for(m.cells(), 256, [&](size_t a, size_t b) {
    for (size_t c = a; c < b; ++c) {
      bool moved = false;  // by movements that are given
      const int* id = &m.cell_nodes[m.start[c]];
      const size_t w = 3 * (m.start[c + 1] - m.start[c]);
      if (group_of_cell[c] >= 0)
        for (size_t p = 0; p < w; ++p) moved = moved || constant[3 * S(id[p / 3]) + p % 3] != 0;
      if (!moved && in.density.empty() && in.expansion.empty()) {  // pressure alone
        double p = 0;
        if (!in.biot.empty()) {
          if (!in.cell_pressure_change.empty()) p = in.cell_pressure_change[c];
          else if (!in.pressure_change.empty())
            for (size_t i = m.start[c]; i < m.start[c + 1]; ++i) p += system->share[i] / system->volume[c] * in.pressure_change[S(m.cell_nodes[i])];
          p *= in.biot[c];
        }
        for (size_t i = m.start[c]; i < m.start[c + 1]; ++i)
          for (size_t d = 0; d < 3; ++d) part[3 * i + d] = p * at(system->push[i], d);
        continue;
      }
      const Cell e = moved ? cell_matrix(in, c) : cell_load(in, c);
      for (size_t p = 0; p < w; ++p) {
        double f = e.f[p];
        if (moved)
          for (size_t q = 0; q < w; ++q) f -= e.K[p * w + q] * constant[3 * S(id[q / 3]) + q % 3];
        part[3 * m.start[c] + p] = f;
      }
    }
  });
  for (size_t q = 0; q < m.cell_nodes.size(); ++q)
    for (size_t a = 0; a < 3; ++a) links.each(3 * S(m.cell_nodes[q]) + a, [&](int r, double w) { right[S(r)] += w * part[3 * q + a]; });
  std::vector<double> outside(dofs, 0.0);  // loads on the nodes themselves
  if (!in.force.empty()) outside = in.force;
  if (in.wall_traction)
    for (auto& p : points) {
      const Vec3 t = in.wall_traction(p.fault, p.position, p.normal) * p.weight;
      for (size_t k = 0; k < 4; ++k)
        for (size_t a = 0; a < 3; ++a) {
          if (p.node0[k] >= 0) outside[3 * S(p.node0[k]) + a] += p.n0[k] * at(t, a);
          if (p.node1[k] >= 0) outside[3 * S(p.node1[k]) + a] -= p.n1[k] * at(t, a);
        }
    }
  for (size_t d = 0; d < dofs; ++d)
    if (outside[d] != 0) links.each(d, [&](int x, double w) { right[S(x)] += w * outside[d]; });
  for (auto& g : in.tied) links.each(3 * S(g.nodes[0]) + S(g.direction), [&](int x, double w) { right[S(x)] += w * g.force; });

  Result r;
  std::vector<double> x(dofs, 0.0);
  std::vector<Carried> now(contacts.size());
  auto jump = [&](size_t k) {
    double v[3] = {0, 0, 0};
    for (size_t a = 0; a < 3; ++a)
      for (auto& [i, w] : jumps[k][a].x) v[a] += w * x[S(i)];
    return jump0[k] + Vec3{v[0], v[1], v[2]};
  };
  auto fault_forces = [&](std::vector<double>& to, double f) {
    for (size_t k = 0; k < contacts.size(); ++k)
      for (size_t a = 0; a < 3; ++a)
        for (auto& [i, w] : jumps[k][a].x) to[S(i)] += f * w * contacts[k].jump.area * at(now[k].change, a);
  };
  auto look = [&] {
    for (size_t k = 0; k < contacts.size(); ++k) now[k] = carried(law[k], old[k], jump(k), contacts[k].jump.normal);
  };
  // friction that weakens with slip: slip starts in a patch, which must span several cells (Uenishi and Rice 2003:
  // 1.158 G / (1 - nu) over the loss of strength per metre of slip)
  for (size_t k = 0; k < contacts.size(); ++k) {
    const FaultPoint& f = law[k];
    if (f.bonded || !(f.weakening_slip > 0) || !(f.friction > f.friction_after)) continue;
    double soft = 1e300;
    for (int face : {system->beside[k].first, system->beside[k].second}) {
      const Elastic& e = in.rock[S(m.walls[S(face)].cell)];
      soft = std::min(soft, e.young / (2 * (1 + e.poisson)) / (1 - e.poisson));
    }
    const double normal = std::max(f.normal0, f.normal0 - (f.pressure - f.pressure0)), patch = normal > 0 ? 1.158 * soft * f.weakening_slip / ((f.friction - f.friction_after) * normal) : 1e300;
    if (const double size = std::sqrt(contacts[k].jump.area); patch < 3 * size)
      refuse("friction that weakens with slip needs finer cells on fault " + std::to_string(contacts[k].jump.fault) + " near (" + fmt_fixed(contacts[k].x.x, 0) + ", " + fmt_fixed(contacts[k].x.y, 0) + ", " + fmt_fixed(contacts[k].x.z, 0) +
             "): slip starts in a patch of " + fmt_fixed(patch, 1) + " m, which must span three cells, and the cells there measure " + fmt_fixed(size, 1) + " m");
  }
  auto failed = [&](const std::string& why) { throw Error(ErrorCode::Build, "mechanics: " + why); };
  // plastic rock: where each step starts from
  Yielding y;
  std::vector<double> u_before;
  if (in.plastic) {
    if (in.plastic->strength.size() != m.cells() || !in.plastic->before) refuse("plastic rock needs its strength for every cell and the stress before the change");
    const Plasticity& p = *in.plastic;
    for (size_t have : {p.softening.size(), p.compacting.size(), p.creep.size()})
      if (have != 0 && have != m.cells()) refuse("a rock law is needed for every cell, or for none");
    for (size_t c = 0; c < m.cells(); ++c) {
      const bool strong = p.strength[c].ucs > 0 || p.strength[c].friction_angle > 0, compacts = !p.compacting.empty() && p.compacting[c].slope > 0, creeps = !p.creep.empty() && p.creep[c].rate > 0;
      if (strong + compacts + creeps == 0) continue;
      if (strong + compacts + creeps > 1) refuse("cell " + std::to_string(c) + " has more than one rock law");
      if (layered(in, c)) refuse("cell " + std::to_string(c) + ": layered rock is elastic; it cannot yield, compact or creep");
      y.cells.push_back(c);
    }
    y.force.resize(y.cells.size());
    y.stiffness.resize(y.cells.size());
    y.yields.assign(m.cells(), 0);
    y.soft.assign(m.cells(), 0);
    y.start.resize(8 * m.cells());
    parallel_for(y.cells.size(), 256, [&](size_t a, size_t b) {
      for (size_t k = a; k < b; ++k) {
        const size_t c = y.cells[k];
        const fem::CellShape s = fem::cell_shape(m, c);
        for (size_t q = 0; q < s.points; ++q) {
          Vec3 p;
          for (size_t i = 0; i < s.n; ++i) p += m.nodes[S(m.cell_nodes[m.start[c] + i])] * s.point[q].n[i];
          y.start[8 * c + q] = in.plastic->before(c, p);
        }
      }
    });
    if (state && !state->stress.empty()) {
      y.stress = state->stress;
      y.plastic = state->plastic_strain;
      y.pressure = state->yield_pressure;
      u_before = state->displacement;
    } else {
      if (!p.compacting.empty()) {
        y.pressure.assign(8 * m.cells(), 0.0);
        for (size_t c : y.cells)
          for (size_t q = 0; q < 8 && p.compacting[c].slope > 0; ++q) {
            y.pressure[8 * c + q] = fem::cam_clay_start(p.compacting[c], y.start[8 * c + q]);
            if (q < fem::cell_shape(m, c).points && !(y.pressure[8 * c + q] > 0)) refuse("compacting rock in cell " + std::to_string(c) + " needs a yield pressure above 0, and an effective stress before the change that presses");
          }
      }
      y.stress = y.start;
      y.plastic.assign(8 * m.cells(), 0.0);
      u_before.assign(dofs, 0.0);
    }
  }
  // rounding of the whole stress, from which that of the change follows, leaves this much force without balance
  double rounding = 0;
  for (size_t c : y.cells) {
    double most = 0;
    for (double v : y.start[8 * c]) most = std::max(most, std::fabs(v));
    for (size_t i = m.start[c]; i < m.start[c + 1]; ++i) rounding += most * most * dot(system->push[i], system->push[i]);
  }
  rounding = 1e-13 * std::sqrt(rounding);
  const std::vector<fem::Stress6> stress_before = y.stress;
  const std::vector<double> plastic_before = y.plastic, pressure_before = y.pressure;
  auto movement = [&] {
    std::vector<double> u(dofs);
    for (size_t d = 0; d < dofs; ++d) {
      u[d] = constant[d];
      links.each(d, [&](int k, double w) { u[d] += w * x[S(k)]; });
    }
    return u;
  };
  // Stress at the end of the step for the movement u. The deficit against the elastic stress is summed up from the first
  // step on: internal force less that of the elastic rock = integral of B^T (stress - start - C strain).
  auto yielding = [&](bool stiffness) {
    const std::vector<double> u = movement();
    std::vector<double> step(dofs);
    for (size_t d = 0; d < dofs; ++d) step[d] = u[d] - u_before[d];
    parallel_for(y.cells.size(), 64, [&](size_t a, size_t b) {
      for (size_t k = a; k < b; ++k) {
        const size_t c = y.cells[k];
        const fem::CellShape s = fem::cell_shape(m, c);
        fem::MohrCoulomb rock = in.plastic->strength[c];
        rock.young = in.rock[c].young;
        rock.poisson = in.rock[c].poisson;
        const auto [bulk, shear] = moduli(in.rock[c]);
        const double lame = bulk - 2 * shear / 3;
        auto& F = y.force[k];
        auto& K = y.stiffness[k];
        F.fill(0);
        bool any = false, at_strength = false;
        const size_t w = 3 * s.n;
        const fem::Softening* softer = !in.plastic->softening.empty() && in.plastic->softening[c].strain > 0 ? &in.plastic->softening[c] : nullptr;
        const fem::CamClay* clay = !in.plastic->compacting.empty() && in.plastic->compacting[c].slope > 0 ? &in.plastic->compacting[c] : nullptr;
        const fem::Creep* creep = !in.plastic->creep.empty() && in.plastic->creep[c].rate > 0 ? &in.plastic->creep[c] : nullptr;
        // the skeleton carries C strain; what counts for strength is total stress plus pressure
        const double shift = cell_pressure(in, c, s) - push(in, c, s);
        auto shifted = [](fem::Stress6 v, double by) { v[0] += by; v[1] += by; v[2] += by; return v; };
        for (size_t q = 0; q < s.points; ++q) {
          const size_t at_point = 8 * c + q;
          const auto e = strain_at(m, c, s, s.point[q], step), all = strain_at(m, c, s, s.point[q], u);
          fem::Matrix6 C;
          bool plastic = false;
          const fem::Stress6 from = shifted(stress_before[at_point], shift);
          fem::Matrix6* const tangent = stiffness ? &C : nullptr;
          fem::Stress6 to;
          if (creep) {
            to = fem::creep_step(*creep, rock.young, rock.poisson, from, e, in.time_step, tangent);
            plastic = in.time_step > 0;
          } else if (clay) {
            y.pressure[at_point] = pressure_before[at_point];
            to = fem::cam_clay_step(*clay, rock.young, rock.poisson, from, e, y.pressure[at_point], tangent, &plastic);
          } else if (softer) {
            double strain = plastic_before[at_point];
            to = fem::softening_step(rock, *softer, from, e, strain, tangent, &plastic);
          } else {
            to = fem::mohr_coulomb_step(rock, from, e, tangent, &plastic);
          }
          at_strength = at_strength || (plastic && !creep);
          y.stress[at_point] = shifted(to, -shift);
          const fem::Stress6& start = y.start[at_point];
          const double volume = all[0] + all[1] + all[2], volume_step = e[0] + e[1] + e[2];
          fem::Stress6 less, flow;
          double largest = 0;
          for (size_t i = 0; i < 6; ++i) {
            const double elastic = i < 3 ? lame * volume + 2 * shear * all[i] : shear * all[i], elastic_step = i < 3 ? lame * volume_step + 2 * shear * e[i] : shear * e[i];
            less[i] = y.stress[at_point][i] - start[i] - elastic;
            flow[i] = stress_before[at_point][i] + elastic_step - y.stress[at_point][i];  // C times the plastic strain of the step
            largest = std::max(largest, std::fabs(less[i]));
          }
          // equivalent plastic shear strain: sqrt(2/3 e : e) of its deviator
          const double p = (flow[0] + flow[1] + flow[2]) / 3;
          double sum = 0;
          for (size_t i = 0; i < 6; ++i) { const double d = (flow[i] - (i < 3 ? p : 0)) / (2 * shear); sum += (i < 3 ? 1 : 2) * d * d; }
          y.plastic[at_point] = plastic_before[at_point] + (plastic ? std::sqrt(2.0 / 3 * sum) : 0);
          if (plastic) {
            if (!any && stiffness) K.fill(0);
            any = true;
          }
          if (largest == 0 && !plastic) continue;
          const auto B = strain_rows(s, s.point[q]);
          for (size_t j = 0; j < w; ++j)
            for (size_t i = 0; i < 6; ++i) F[j] += s.point[q].weight * B[i][j] * less[i];
          if (!plastic || !stiffness) continue;
          for (size_t i = 0; i < 6; ++i)
            for (size_t l = 0; l < 6; ++l) C[i][l] -= i < 3 && l < 3 ? lame + (i == l ? 2 * shear : 0) : i == l ? shear : 0;
          double CB[6][24];
          for (size_t i = 0; i < 6; ++i)
            for (size_t j = 0; j < w; ++j) {
              double v = 0;
              for (size_t l = 0; l < 6; ++l) v += C[i][l] * B[l][j];
              CB[i][j] = v * s.point[q].weight;
            }
          for (size_t i = 0; i < w; ++i)
            for (size_t j = 0; j < w; ++j) {
              double v = 0;
              for (size_t l = 0; l < 6; ++l) v += B[l][i] * CB[l][j];
              K[i * w + j] += v;
            }
        }
        y.soft[c] = any;
        y.yields[c] = at_strength;
      }
    });
  };
  if (!system->friction && !in.plastic) {
    look();  // of the movements that are given
    fault_forces(right, -1);
    for (size_t d = 0; d < dofs; ++d)
      if (links.gone[d]) right[d] = 0;
    LinearReport report;
    report.converged = true;
    if (size_of(right) > 0) {
      if (state && state->unknown.size() == dofs) x = state->unknown;  // where the last load step ended
      report = solve_cg(system->A, right, x, in.linear, system->M.get());
    }
    if (state) state->unknown = x;
    r.converged = report.converged;
    r.newton_iterations = 1;
    r.linear_iterations = report.iterations;
    r.residual = report.residual;
    if (!r.converged) failed("the equations did not converge in " + std::to_string(report.iterations) + " iterations (residual " + fmt_shortest(report.residual) + ")");
    look();
  } else {
    // Newton: the rock is linear, the faults stick, slide or open. Starts from the last movement.
    for (size_t d = 0; d < dofs; ++d)
      if (links.gone[d]) right[d] = 0;
    if (state && state->unknown.size() == dofs) x = state->unknown;
    CsrMatrix A;
    std::unique_ptr<Preconditioner> M;
    std::vector<double> rest, step, forces(dofs);
    double last = 1e300, damped = 1;
    std::vector<FaultStatus> status;
    std::ptrdiff_t yielding_before = -1;
    for (int it = 0; it < in.newton_iterations; ++it) {
      look();
      multiply(system->rock, x, rest);
      std::fill(forces.begin(), forces.end(), 0.0);
      fault_forces(forces, 1);
      if (in.plastic) {
        yielding(true);
        for (size_t k = 0; k < y.cells.size(); ++k) {
          const size_t c = y.cells[k];
          for (size_t i = m.start[c]; i < m.start[c + 1]; ++i)
            for (size_t a = 0; a < 3; ++a) links.each(3 * S(m.cell_nodes[i]) + a, [&](int d, double w) { forces[S(d)] += w * y.force[k][3 * (i - m.start[c]) + a]; });
        }
      }
      const double scale = size_of(right) + size_of(rest) + size_of(forces) + rounding / in.newton_tolerance;
      for (size_t d = 0; d < dofs; ++d) rest[d] = links.gone[d] ? 0 : right[d] - rest[d] - forces[d];
      const double left = size_of(rest);
      r.residual = scale > 0 ? left / scale : 0;
      if (left <= in.newton_tolerance * scale) { r.converged = true; break; }
      ++r.newton_iterations;
      bool plain = true, settled = !status.empty() || (contacts.empty() && it > 0);
      const auto weak = in.plastic ? std::count(y.soft.begin(), y.soft.end(), 1) : 0;
      settled = settled && status.size() == contacts.size() && weak == yielding_before;
      yielding_before = weak;
      for (size_t k = 0; k < contacts.size(); ++k) {
        plain = plain && now[k].status == FaultStatus::Stick;
        settled = settled && now[k].status == status[k];
      }
      status.clear();
      for (auto& c : now) status.push_back(c.status);
      // while nodes still change between sticking, sliding and open, a rough step is enough
      LinearOptions inner = in.linear;
      inner.tolerance = settled ? std::max(in.linear.tolerance, 0.1 * in.newton_tolerance * scale / left) : 1e-3;
      step.assign(dofs, 0.0);
      LinearReport report;
      auto soften = [&](CsrMatrix& to) {
        for (size_t k = 0; k < y.cells.size(); ++k) {
          const size_t c = y.cells[k], w = 3 * (m.start[c + 1] - m.start[c]);
          if (!y.soft[c]) continue;
          const int* id = &m.cell_nodes[m.start[c]];
          if (group_of_cell[c] < 0) {
            for (size_t i = 0; i < w / 3; ++i)
              for (size_t j = 0; j < w / 3; ++j) add_block(to, id[i], id[j], &y.stiffness[k][3 * i * w + 3 * j], w);
            continue;
          }
          Condensed t;
          for (size_t p = 0; p < w; ++p) t.add_row(links, 3 * S(id[p / 3]) + p % 3);
          t.apply(to, [&](size_t p, size_t q) { return y.stiffness[k][p * w + q]; });
        }
      };
      if (plain && weak == 0) {
        report = solve_cg(system->A, rest, step, inner, system->M.get());
      } else if (plain) {  // the multigrid of the elastic rock still serves
        A = system->A;
        soften(A);
        report = solve_bicgstab(A, rest, step, inner, system->M.get());
      } else {
        A = system->rock;
        for (size_t k = 0; k < contacts.size(); ++k) add_contact(A, jumps[k], [&](size_t a, size_t b) { return contacts[k].jump.area * now[k].smooth[a][b]; });
        std::vector<Sliding::Turn> turn;
        for (size_t k = 0; k < contacts.size(); ++k)
          if (now[k].status == FaultStatus::Slip && links.jump_at[S(contacts[k].jump.node)] == static_cast<int>(k)) turn.push_back({S(contacts[k].jump.node), now[k].along, contacts[k].jump.normal});
        M = std::make_unique<Sliding>(preconditioner(in, A, links, contacts, true), std::move(turn));
        A = system->rock;
        for (size_t k = 0; k < contacts.size(); ++k) add_contact(A, jumps[k], [&](size_t a, size_t b) { return contacts[k].jump.area * now[k].tangent[a][b]; });
        soften(A);
        report = solve_bicgstab(A, rest, step, inner, M.get());
      }
      r.linear_iterations += report.iterations;
      if (!report.converged && !(report.residual < 1e-2)) break;
      damped = left > 2 * last ? std::max(0.125, 0.5 * damped) : it > 12 && left > 0.5 * last ? 0.5 : std::min(1.0, 2 * damped);  // two states in turn, or too far: go part of the way
      last = left;
      for (size_t d = 0; d < dofs; ++d) x[d] += damped * step[d];
    }
    if (state && r.converged && in.plastic) {
      state->stress = y.stress;
      state->plastic_strain = y.plastic;
      state->yield_pressure = y.pressure;
    }
    if (state && r.converged) {
      state->unknown = x;
      state->slip.resize(contacts.size());
      state->dilated.resize(contacts.size());
      state->opened.resize(contacts.size());
      for (size_t k = 0; k < contacts.size(); ++k) {
        state->slip[k] = now[k].slip;
        state->dilated[k] = now[k].dilated;
        state->opened[k] = old[k].opened || now[k].status == FaultStatus::Open;
      }
    }
  }
  std::vector<double> u(dofs, 0.0);
  for (size_t d = 0; d < dofs; ++d) {
    u[d] = constant[d];
    links.each(d, [&](int k, double w) { u[d] += w * x[S(k)]; });
  }

  if (!in.biot.empty()) {
    std::vector<double> strain(m.cells());
    parallel_for(m.cells(), 1024, [&](size_t a, size_t b) {
      for (size_t c = a; c < b; ++c) {
        strain[c] = 0;
        for (size_t i = m.start[c]; i < m.start[c + 1]; ++i)
          for (size_t d = 0; d < 3; ++d) strain[c] += at(system->push[i], d) * u[3 * S(m.cell_nodes[i]) + d];
        strain[c] *= in.biot[c] / system->volume[c];
      }
    });
    r.opened.assign(n, 0.0);
    for (size_t c = 0; c < m.cells(); ++c)
      for (size_t i = m.start[c]; i < m.start[c + 1]; ++i) r.opened[S(m.cell_nodes[i])] += strain[c] * system->share[i];
  }
  r.stress.resize(in.brief ? 0 : m.cells());
  r.strain.resize(r.stress.size());
  parallel_for(r.stress.size(), 1024, [&](size_t a, size_t b) {
    for (size_t c = a; c < b; ++c) std::tie(r.strain[c], r.stress[c]) = cell_response(in, c, u);
  });
  if (in.plastic && !in.brief) {  // where rock yields, the stress is not the elastic one
    r.plastic_strain.assign(m.cells(), 0.0);
    r.yields = y.yields;
    if (!y.pressure.empty()) r.compaction.assign(m.cells(), 0.0);
    parallel_for(y.cells.size(), 256, [&](size_t a, size_t b) {
      for (size_t k = a; k < b; ++k) {
        const size_t c = y.cells[k];
        const fem::CellShape s = fem::cell_shape(m, c);
        const double p = push(in, c, s);
        r.stress[c] = {-p, -p, -p, 0, 0, 0};
        for (size_t q = 0; q < s.points; ++q) {
          const fem::Stress6& start = y.start[8 * c + q];
          const double w = s.point[q].weight / s.volume;
          for (size_t i = 0; i < 6; ++i) r.stress[c][i] += w * (y.stress[8 * c + q][i] - start[i]);
          r.plastic_strain[c] += w * y.plastic[8 * c + q];
          if (!y.pressure.empty() && y.pressure[8 * c + q] > 0) r.compaction[c] += w * in.plastic->compacting[c].compressibility * det_log(y.pressure[8 * c + q] / fem::cam_clay_start(in.plastic->compacting[c], y.start[8 * c + q]));
        }
      }
    });
  }
  // what the supports carry: the forces of the rock on its nodes less all other loads
  r.reaction.assign(dofs, 0.0);
  std::vector<double> inner(m.cells() ? 3 * m.cell_nodes.size() : 0, 0.0);
  parallel_for(r.stress.size(), 256, [&](size_t a, size_t b) {
    for (size_t c = a; c < b; ++c) {
      bool any = false;
      for (size_t q = m.start[c]; q < m.start[c + 1]; ++q)
        for (size_t d = 0; d < 3; ++d) any = any || links.held[3 * S(m.cell_nodes[q]) + d];
      if (!any) continue;
      const Cell e = cell_matrix(in, c);
      const size_t w = 3 * e.n;
      for (size_t p = 0; p < w; ++p) {
        double f = -e.f[p];
        for (size_t q = 0; q < w; ++q) f += e.K[p * w + q] * u[3 * S(m.cell_nodes[m.start[c] + q / 3]) + q % 3];
        inner[3 * m.start[c] + p] = f;
      }
    }
  });
  if (!in.brief)
    for (size_t k = 0; k < y.cells.size(); ++k)
      for (size_t p = 0; p < 3 * (m.start[y.cells[k] + 1] - m.start[y.cells[k]]); ++p) inner[3 * m.start[y.cells[k]] + p] += y.force[k][p];
  for (size_t q = 0; q < m.cell_nodes.size(); ++q)
    for (size_t a = 0; a < 3; ++a) {
      const size_t d = 3 * S(m.cell_nodes[q]) + a;
      if (links.held[d]) r.reaction[d] += inner[3 * q + a];
    }
  for (size_t d = 0; d < dofs; ++d)
    if (links.held[d]) r.reaction[d] -= outside[d];

  for (size_t k = 0; k < contacts.size(); ++k) {
    const Contact& c = contacts[k];
    const Carried& q = now[k];
    for (auto& [i, w] : c.jump.weight)
      for (size_t a = 0; a < 3; ++a)
        if (links.held[3 * S(i) + a]) r.reaction[3 * S(i) + a] += w * c.jump.area * at(q.change, a);
    FaultNodeResult f;
    f.fault = c.jump.fault;
    f.x = c.x;
    f.area = c.jump.area;
    f.normal = q.normal;
    Vec3 shear = q.shear;
    if (in.wall_traction) {
      const Vec3 t = in.wall_traction(c.jump.fault, c.x, c.jump.normal);
      f.normal -= dot(t, c.jump.normal);
      shear += t - c.jump.normal * dot(t, c.jump.normal);
    }
    f.shear = norm(shear);
    f.traction = shear;
    f.plane = c.jump.normal;
    f.slip = q.slip;
    f.opening = dot(jump(k), c.jump.normal);
    f.strength = q.strength;
    f.status = q.status;
    r.faults.push_back(f);
  }
  if (state && (r.converged || !in.plastic)) state->displacement = u;
  r.displacement = std::move(u);
  return r;
}
double creep_time(const Input& in, const State& state) {
  if (!in.plastic || in.plastic->creep.empty() || state.stress.empty()) return 1e300;
  double t = 1e300;
  for (size_t c = 0; c < in.mesh->cells(); ++c)
    if (in.plastic->creep[c].rate > 0)
      for (size_t q = 0; q < fem::cell_shape(*in.mesh, c).points; ++q) t = std::min(t, fem::creep_time(in.plastic->creep[c], in.rock[c].young, in.rock[c].poisson, state.stress[8 * c + q]));
  return t;
}
std::vector<double> opened_pores(const VolumeMesh& m, const std::vector<double>& biot, const std::vector<double>& displacement) {
  std::vector<double> part(m.cell_nodes.size(), 0.0), r(m.nodes.size(), 0.0);
  parallel_for(m.cells(), 256, [&](size_t a, size_t b) {
    for (size_t c = a; c < b; ++c) {
      const fem::CellShape s = fem::cell_shape(m, c);
      double strain = 0;
      for (size_t i = 0; i < s.n; ++i)
        for (size_t d = 0; d < 3; ++d) strain += at(s.mean[i], d) * displacement[3 * S(m.cell_nodes[m.start[c] + i]) + d];
      for (size_t q = 0; q < s.points; ++q)
        for (size_t i = 0; i < s.n; ++i) part[m.start[c] + i] += biot[c] * strain * s.point[q].weight * s.point[q].n[i];
    }
  });
  for (size_t q = 0; q < part.size(); ++q) r[S(m.cell_nodes[q])] += part[q];
  return r;
}
std::vector<double> to_nodes(const VolumeMesh& m, const std::vector<double>& per_cell) {
  std::vector<double> r(m.nodes.size(), 0.0);
  for (size_t c = 0; c < m.cells(); ++c) {
    const fem::CellShape s = fem::cell_shape(m, c);
    for (size_t q = 0; q < s.points; ++q)
      for (size_t i = 0; i < s.n; ++i) r[S(m.cell_nodes[m.start[c] + i])] += per_cell[c] * s.point[q].weight * s.point[q].n[i];
  }
  return r;
}
CsrMatrix stabilisation(const VolumeMesh& m, const std::vector<Elastic>& rock, double s) {
  Triplets t;
  for (size_t c = 0; c < m.cells(); ++c) {
    // tetrahedra have one integration point, where the shape functions equal their mean: the exact integral instead
    const auto points = m.type[c] == CellType::Tetrahedron ? size_t{0} : size_t{1};
    const fem::CellShape q = fem::cell_shape(m, c);
    const double f = s / (2 * moduli(rock[c]).shear);
    std::array<double, 8> mean{};
    for (size_t k = 0; k < q.points; ++k)
      for (size_t i = 0; i < q.n; ++i) mean[i] += q.point[k].weight * q.point[k].n[i] / q.volume;
    for (size_t i = 0; i < q.n; ++i)
      for (size_t j = 0; j < q.n; ++j) {
        double v = 0;
        if (points)
          for (size_t k = 0; k < q.points; ++k) v += q.point[k].weight * (q.point[k].n[i] - mean[i]) * (q.point[k].n[j] - mean[j]);
        else v = q.volume * ((i == j ? 0.1 : 0.05) - 1.0 / 16);
        t.add(m.cell_nodes[m.start[c] + i], m.cell_nodes[m.start[c] + j], f * v);
      }
  }
  return csr_from_triplets(m.nodes.size(), m.nodes.size(), t);
}

CoupledState coupled_step(const CoupledInput& in, const CoupledState& s, double dt, CoupledReport* report) {
  if (!in.mechanics.mesh || in.mechanics.mesh != in.flow.mesh) refuse("coupling needs one mesh for pressure and mechanics");
  if (!(dt > 0)) refuse("coupling needs a time step above 0");
  if (!in.flow.wells.empty()) refuse("a coupled step has no wells; use flow::Input::exchange for them");
  const VolumeMesh& m = *in.mechanics.mesh;
  const size_t n = m.nodes.size(), dofs = 3 * n;
  if (s.pressure.size() != n || s.displacement.size() != dofs) refuse("the state of a coupled step does not fit the mesh");
  if (in.mechanics.biot.size() != m.cells()) refuse("coupling needs a Biot coefficient for every cell");
  const flow::Equation e = flow::equation(in.flow);
  std::vector<double> loose = in.relaxation;
  if (loose.empty())
    for (size_t c = 0; c < m.cells(); ++c) loose.push_back(in.mechanics.biot[c] * in.mechanics.biot[c] / moduli(in.mechanics.rock[c]).bulk);
  const std::vector<double> relax = to_nodes(m, loose), before = opened_pores(m, in.mechanics.biot, s.displacement);
  const CsrMatrix damp = stabilisation(m, in.mechanics.rock, in.stabilisation);

  // storage, damping and conductance times dt, plus the relaxation, between the free nodes
  Triplets t;
  for (size_t r = 0; r < n; ++r) {
    for (size_t k = e.H.start[r]; k < e.H.start[r + 1]; ++k) t.add(static_cast<int>(r), e.H.col[k], S(e.H.col[k]) == r && e.fixed[r] ? 1.0 : dt * e.H.val[k]);
    if (e.fixed[r]) continue;
    t.add(static_cast<int>(r), static_cast<int>(r), e.storage[r] + relax[r]);
    for (size_t k = damp.start[r]; k < damp.start[r + 1]; ++k)
      if (!e.fixed[S(damp.col[k])] && damp.val[k] != 0) t.add(static_cast<int>(r), damp.col[k], damp.val[k]);
  }
  const CsrMatrix A = csr_from_triplets(n, n, t);
  MultigridOptions mg;
  mg.ties = &e.ties;
  mg.strength = 0.25;
  const auto M = n > 2000 ? multigrid_preconditioner(A, mg) : diagonal_preconditioner(A);
  LinearOptions tight = in.flow.linear;

  State history = s.mechanics, latest;
  Input rock = in.mechanics;
  auto answer = [&](const std::vector<double>& p) {
    rock.pressure_change = p;
    latest = history;
    Result r = solve(rock, &latest);
    history.system = latest.system;
    if (!r.converged) throw Error(ErrorCode::Build, "mechanics: the faults did not settle within a coupled step");
    return r.displacement;
  };
  // what is left of the volume balance: rest = dt load - (storage + damping) (p - old) - dt H p - (opened - opened before)
  auto rest = [&](const std::vector<double>& p, const std::vector<double>& opened) {
    std::vector<double> d(n), Hp, Td, r(n, 0.0);
    for (size_t i = 0; i < n; ++i) d[i] = p[i] - s.pressure[i];
    std::vector<double> free = p;
    for (size_t i = 0; i < n; ++i)
      if (e.fixed[i]) free[i] = 0;
    multiply(e.H, free, Hp);
    multiply(damp, d, Td);
    for (size_t i = 0; i < n; ++i)
      if (!e.fixed[i]) r[i] = dt * e.load[i] - e.storage[i] * d[i] - Td[i] - dt * Hp[i] - (opened[i] - before[i]);
    return r;
  };
  CoupledState now;
  now.pressure = s.pressure;
  for (size_t i = 0; i < n; ++i)
    if (e.fixed[i]) now.pressure[i] = e.value[i];
  CoupledReport rep;
  std::vector<double> u = answer(now.pressure);
  std::vector<double> r = rest(now.pressure, opened_pores(m, in.mechanics.biot, u));
  if (!in.monolithic) {
    while (rep.iterations < in.max_iterations) {
      ++rep.iterations;
      std::vector<double> step(n, 0.0);
      if (!solve_cg(A, r, step, tight, M.get()).converged) break;
      double most = 0, size = 0;
      for (size_t i = 0; i < n; ++i) {
        now.pressure[i] += step[i];
        most = std::max(most, std::fabs(step[i]));
        size = std::max(size, std::fabs(now.pressure[i]));
      }
      u = answer(now.pressure);
      if (most <= in.tolerance * size) { rep.converged = true; break; }
      r = rest(now.pressure, opened_pores(m, in.mechanics.biot, u));
    }
  } else {
    // One system. With the displacements eliminated its matrix for the pressure is symmetric and positive: conjugate
    // gradients, every product with one solution of the rock, and one fixed-stress step as preconditioner.
    if (in.mechanics.overlaps && std::any_of(in.mechanics.fault_nodes.begin(), in.mechanics.fault_nodes.end(), [](const FaultPoint& f) { return !f.bonded; })) refuse("faults that slide need fixed-stress iterations");
    Input linear = in.mechanics;  // the answer to pressure alone
    linear.force.clear();
    linear.density.clear();
    linear.expansion.clear();
    linear.temperature_change.clear();
    linear.wall_traction = nullptr;
    for (auto& f : linear.fixed) f.value = 0;
    for (auto& g : linear.tied) g.force = 0;
    State same;
    same.system = history.system;
    auto times = [&](const std::vector<double>& p) {
      linear.pressure_change = p;
      const auto o = opened_pores(m, in.mechanics.biot, solve(linear, &same).displacement);
      std::vector<double> Hp, Tp, q(n, 0.0);
      multiply(e.H, p, Hp);
      multiply(damp, p, Tp);
      for (size_t i = 0; i < n; ++i)
        if (!e.fixed[i]) q[i] = e.storage[i] * p[i] + Tp[i] + dt * Hp[i] + o[i];
      return q;
    };
    const double size = std::sqrt(dot(r, r));
    std::vector<double> z(n, 0.0), p;
    rep.converged = size == 0;
    double rz = 0;
    for (; !rep.converged && rep.iterations < in.max_iterations;) {
      ++rep.iterations;
      std::fill(z.begin(), z.end(), 0.0);
      if (!solve_cg(A, r, z, tight, M.get()).converged) break;
      const double next = dot(r, z);
      if (p.empty()) p = z;
      else for (size_t i = 0; i < n; ++i) p[i] = z[i] + next / rz * p[i];
      rz = next;
      const auto q = times(p);
      const double a = rz / dot(p, q);
      for (size_t i = 0; i < n; ++i) { now.pressure[i] += a * p[i]; r[i] -= a * q[i]; }
      rep.converged = std::sqrt(dot(r, r)) <= 1e-3 * in.tolerance * size;
    }
    u = answer(now.pressure);
  }
  if (!rep.converged && !report) throw Error(ErrorCode::Build, "coupling: pressure and rock did not agree after " + std::to_string(rep.iterations) + " iterations");
  if (report) *report = rep;
  now.displacement = std::move(u);
  now.mechanics = std::move(latest);
  return now;
}

}  // namespace stratonix::geomech
