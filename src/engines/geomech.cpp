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
#include "stratonix/engines/walls.hpp"

namespace stratonix::geomech {
namespace {
using std::size_t;
size_t S(int i) { return static_cast<size_t>(i); }
[[noreturn]] void todo(const char* f, const char* part) {
  throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part " + part + " (STX-TN-19)");
}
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
/// Pressure and temperature push on a cell like this isotropic stress (Pa).
double push(const Input& in, size_t c, const fem::CellShape& s) {
  double p = 0;
  if (!in.biot.empty()) {
    if (!in.cell_pressure_change.empty()) {
      p = in.biot[c] * in.cell_pressure_change[c];
    } else if (!in.pressure_change.empty()) {
      double mean = 0;
      for (size_t q = 0; q < s.points; ++q)
        for (size_t i = 0; i < s.n; ++i) mean += s.point[q].weight * s.point[q].n[i] * in.pressure_change[S(in.mesh->cell_nodes[in.mesh->start[c] + i])];
      p = in.biot[c] * mean / s.volume;
    }
  }
  if (!in.expansion.empty()) p += 3 * moduli(in.rock[c]).bulk * in.expansion[c] * in.temperature_change[c];
  return p;
}
void load(const Input& in, size_t c, const fem::CellShape& s, Cell& r) {
  const double p = push(in, c, s), weight = in.density.empty() ? 0 : in.density[c] * in.gravity;
  for (size_t i = 0; i < s.n; ++i) {
    for (size_t a = 0; a < 3; ++a) r.f[3 * i + a] += p * s.volume * at(s.mean[i], a);
    if (weight != 0)
      for (size_t q = 0; q < s.points; ++q) r.f[3 * i + 2] -= weight * s.point[q].weight * s.point[q].n[i];
  }
}
Cell cell_matrix(const Input& in, size_t c) {
  const fem::CellShape s = fem::cell_shape(*in.mesh, c);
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
  size(in.force.size(), 3 * n, "the outside force");
  for (size_t k = 0; k < c; ++k)
    if (!(in.rock[k].young > 0) || !(in.rock[k].poisson > -1) || !(in.rock[k].poisson < 0.5)) refuse("cell " + std::to_string(k) + " needs a Young's modulus above 0 and a Poisson's ratio between -1 and 0.5");
  for (auto& f : in.fixed)
    if (f.node < 0 || S(f.node) >= n || f.direction < 0 || f.direction > 2) refuse("a fixed movement names no node of the mesh");
  for (auto& g : in.tied)
    if (g.nodes.empty() || g.direction < 0 || g.direction > 2) refuse("nodes that move together are missing");
  if (in.overlaps && !in.overlaps->empty() && !in.fault) refuse("a mesh with open faults needs their properties");
}

/// How the movements of the nodes follow from the unknowns: u = sum of factor * unknown + constant. Most follow
/// directly (u = x); the others are listed.
struct Links {
  struct Row { std::vector<std::pair<int, double>> x; double constant = 0; };
  std::vector<int> special;               // per degree of freedom: its row, or -1
  std::vector<Row> row;
  std::vector<char> gone;                 // degrees of freedom that are no unknown
  std::vector<char> held;                 // movements that are given
  std::vector<int> jump_at;               // per node: the contact whose jump takes its place, or -1
  std::vector<int> moves_with;            // per node: the node on the other wall that a closed fault ties it to most, or itself
  bool plain(int node) const { return special[3 * S(node)] < 0 && special[3 * S(node) + 1] < 0 && special[3 * S(node) + 2] < 0; }
  double constant(size_t d) const { return special[d] < 0 ? 0.0 : row[S(special[d])].constant; }
  template <class F> void each(size_t d, F f) const {
    if (special[d] < 0) f(static_cast<int>(d), 1.0);
    else
      for (auto& [c, w] : row[S(special[d])].x) f(c, w);
  }
};
/// One jump across a fault as unknowns.
struct JumpRow { std::vector<std::pair<int, double>> x; double constant = 0; };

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
    r.constant += w * l.constant(d);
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
    add(d, {{}, f.value});
    l.gone[d] = l.held[d] = 1;
  }
  std::vector<char> tied(dofs, 0);
  for (auto& g : in.tied)
    for (int v : g.nodes) {
      const size_t d = 3 * S(v) + S(g.direction);
      if (l.held[d]) refuse("a node is both held and tied to others");
      tied[d] = 1;
      if (v == g.nodes[0]) continue;
      add(d, {{{3 * g.nodes[0] + g.direction, 1.0}}, 0});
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
        std::map<int, double> sum;
        Links::Row r;
        for (auto& [b, wb] : w) {
          if (b == v) continue;
          const size_t e = 3 * S(b) + a;
          r.constant += wb / -own * l.constant(e);
          l.each(e, [&, f = wb / -own](int x, double c) { sum[x] += f * c; });
        }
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
      r.constant = -j.constant / own;
      for (auto& [x, c] : j.x) r.x.push_back({x, x == d ? 1 / own : -c / own});
      for (int q : used[d]) {
        Links::Row& other = l.row[S(q)];
        double f = 0;
        std::map<int, double> sum;
        for (auto& [x, c] : other.x) (x == d ? f : sum[x]) += c;
        if (f == 0) continue;
        other.constant += f * r.constant;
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
std::unique_ptr<Preconditioner> preconditioner(const Input& in, const CsrMatrix& A, const Links& l) {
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
        if (i == j || as[S(a)] == as[S(b)]) continue;
        const Vec3 d = m.nodes[S(a)] - m.nodes[S(b)];
        e.add(as[S(a)], as[S(b)], v / dot(d, d));
      }
  }
  const CsrMatrix ties = csr_from_triplets(n, n, e);
  MultigridOptions mg;
  mg.block = 3;
  mg.ties = &ties;
  mg.smoothing = 3;
  return multigrid_preconditioner(A, mg, rigid_modes(m, hold));
}
}  // namespace

/// What stays the same while only the loads change.
struct System {
  std::vector<fem::WallPoint> points;
  std::vector<Contact> contacts;
  Links links;
  std::vector<std::array<JumpRow, 3>> jumps;
  std::vector<int> group_of_cell;  // -1 where all movements of a cell's nodes are unknowns
  CsrMatrix A;
  std::unique_ptr<Preconditioner> M;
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
      if (!c.law.bonded) todo("friction on faults", "GM-7");
      if (!(c.law.normal_stiffness > 0) || !(c.law.shear_stiffness > 0)) refuse("a fault needs normal and shear stiffnesses above 0");
      c.jump = std::move(j);
      y.contacts.push_back(std::move(c));
    }
  }

  y.links = make_links(in, y.contacts);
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
  for (size_t k = 0; k < contacts.size(); ++k) {
    Condensed t;
    for (size_t a = 0; a < 3; ++a) t.row.push_back(jumps[k][a].x);
    t.apply(A, [&](size_t a, size_t b) { return contacts[k].stiffness(a, b); });
  }
  for (size_t d = 0; d < dofs; ++d)
    if (links.gone[d]) add_entry(A, static_cast<int>(d), static_cast<int>(d), 1);
  y.M = preconditioner(in, A, links);
  return system;
}
}  // namespace

Result solve(const Input& in, State* state) {
  validate(in);
  const VolumeMesh& m = *in.mesh;
  const size_t n = m.nodes.size(), dofs = 3 * n;
  const std::shared_ptr<const System> system = state && state->system ? state->system : build(in);
  if (state) state->system = system;
  if (system->A.rows != dofs) refuse("the state belongs to another mesh");
  const auto& [points, contacts, links, jumps, group_of_cell, A, M] = *system;

  // loads
  std::vector<double> right(dofs, 0.0), part(3 * m.cell_nodes.size());
  parallel_for(m.cells(), 256, [&](size_t a, size_t b) {
    for (size_t c = a; c < b; ++c) {
      bool moved = false;  // by movements that are given
      const int* id = &m.cell_nodes[m.start[c]];
      const size_t w = 3 * (m.start[c + 1] - m.start[c]);
      if (group_of_cell[c] >= 0)
        for (size_t p = 0; p < w; ++p) moved = moved || links.constant(3 * S(id[p / 3]) + p % 3) != 0;
      const Cell e = moved ? cell_matrix(in, c) : cell_load(in, c);
      for (size_t p = 0; p < w; ++p) {
        double f = e.f[p];
        if (moved)
          for (size_t q = 0; q < w; ++q) f -= e.K[p * w + q] * links.constant(3 * S(id[q / 3]) + q % 3);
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
  for (size_t k = 0; k < contacts.size(); ++k) {
    const Contact& c = contacts[k];
    for (size_t a = 0; a < 3; ++a)
      for (size_t b = 0; b < 3; ++b)
        if (jumps[k][b].constant != 0)
          for (auto& [r, wr] : jumps[k][a].x) right[S(r)] -= wr * c.stiffness(a, b) * jumps[k][b].constant;
  }
  for (size_t d = 0; d < dofs; ++d)
    if (links.gone[d]) right[d] = 0;

  Result r;
  std::vector<double> x(dofs, 0.0);
  const LinearReport report = solve_cg(A, right, x, in.linear, M.get());
  r.converged = report.converged;
  r.newton_iterations = 1;
  r.linear_iterations = report.iterations;
  r.residual = report.residual;
  if (!r.converged) throw Error(ErrorCode::Build, "mechanics: the equations did not converge in " + std::to_string(report.iterations) + " iterations (residual " + fmt_shortest(report.residual) + ")");
  std::vector<double> u(dofs, 0.0);
  for (size_t d = 0; d < dofs; ++d) {
    u[d] = links.constant(d);
    links.each(d, [&](int k, double w) { u[d] += w * x[S(k)]; });
  }

  r.stress.resize(m.cells());
  r.strain.resize(m.cells());
  parallel_for(m.cells(), 1024, [&](size_t a, size_t b) {
    for (size_t c = a; c < b; ++c) std::tie(r.strain[c], r.stress[c]) = cell_response(in, c, u);
  });
  // what the supports carry: the forces of the rock on its nodes less all other loads
  r.reaction.assign(dofs, 0.0);
  std::vector<double> inner(m.cells() ? 3 * m.cell_nodes.size() : 0, 0.0);
  parallel_for(m.cells(), 256, [&](size_t a, size_t b) {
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
  for (size_t q = 0; q < m.cell_nodes.size(); ++q)
    for (size_t a = 0; a < 3; ++a) {
      const size_t d = 3 * S(m.cell_nodes[q]) + a;
      if (links.held[d]) r.reaction[d] += inner[3 * q + a];
    }
  for (size_t d = 0; d < dofs; ++d)
    if (links.held[d]) r.reaction[d] -= outside[d];

  for (size_t k = 0; k < contacts.size(); ++k) {
    const Contact& c = contacts[k];
    const FaultPoint law = in.fault(c.jump.fault, c.x);
    double v[3];
    for (size_t a = 0; a < 3; ++a) {
      v[a] = jumps[k][a].constant;
      for (auto& [i, w] : jumps[k][a].x) v[a] += w * x[S(i)];
    }
    const Vec3 jump{v[0], v[1], v[2]};
    const double open = dot(jump, c.jump.normal);
    const Vec3 along = jump - c.jump.normal * open, spring = c.jump.normal * (c.law.normal_stiffness * open) + along * c.law.shear_stiffness;
    for (auto& [i, w] : c.jump.weight)
      for (size_t a = 0; a < 3; ++a)
        if (links.held[3 * S(i) + a]) r.reaction[3 * S(i) + a] += w * c.jump.area * at(spring, a);
    Vec3 t = spring;
    if (in.wall_traction) t += in.wall_traction(c.jump.fault, c.x, c.jump.normal);
    FaultNodeResult f;
    f.fault = c.jump.fault;
    f.x = c.x;
    f.area = c.jump.area;
    f.normal = law.normal0 - dot(t, c.jump.normal) - (law.pressure - law.pressure0);
    f.shear = norm(law.shear0 + t - c.jump.normal * dot(t, c.jump.normal));
    f.slip = along;
    f.opening = open;
    r.faults.push_back(f);
  }
  if (state) state->displacement = u;
  r.displacement = std::move(u);
  return r;
}
CoupledState coupled_step(const CoupledInput&, const CoupledState&, double, CoupledReport*) { todo("geomech::coupled_step", "GM-8"); }

}  // namespace stratonix::geomech
