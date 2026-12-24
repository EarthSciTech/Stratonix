// The stress before a pressure change (STX-TN-19 section 7.1). The field given is taken at the integration points, not
// as one value per cell: a stress that grows evenly with depth is then in balance on any mesh, to rounding.
#include "stratonix/engines/stressstate.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/engines/walls.hpp"

namespace stratonix::geomech {
namespace {
using std::size_t;
size_t S(int i) { return static_cast<size_t>(i); }
[[noreturn]] void refuse(const std::string& w) { throw Error(ErrorCode::InvalidArgument, "mechanics: " + w); }
bool upright(const fem::OuterFace& f) { return std::fabs(f.normal.z) < 0.1; }
std::vector<double> weight_force(const VolumeMesh& m, const std::vector<double>& density, double gravity) {
  std::vector<double> f(3 * m.nodes.size(), 0.0);
  for (size_t c = 0; c < m.cells(); ++c) {
    const auto s = fem::cell_shape(m, c);
    for (size_t q = 0; q < s.points; ++q)
      for (size_t i = 0; i < s.n; ++i) f[3 * S(m.cell_nodes[m.start[c] + i]) + 2] -= density[c] * gravity * s.point[q].weight * s.point[q].n[i];
  }
  return f;
}
void add(std::vector<double>& a, const std::vector<double>& b, double f = 1) {
  for (size_t i = 0; i < a.size(); ++i) a[i] += f * b[i];
}
/// What the field presses on the top, along the normal; its traction on the sides when asked for.
std::vector<double> outside(const StartInput& in, const std::vector<fem::OuterFace>& faces, bool sides) {
  std::vector<fem::OuterFace> on;
  for (auto& f : faces)
    if (f.normal.z >= 0.1 || (sides && upright(f))) on.push_back(f);
  return fem::surface_force(*in.mesh, on, [&](const fem::OuterFace& f, const Vec3& x) {
    const auto s = in.field(S(f.cell), x);
    return upright(f) ? fem::traction(s, f.normal) : f.normal * s[2];
  });
}
/// Traction of the field through the faults, averaged at the nodes of wall 0 as the jumps are; mean of the two sides.
std::vector<Start::Traction> field_on_faults(const StartInput& in) {
  struct Sum { double area = 0; Vec3 force, normal; };
  std::map<std::pair<int, int>, Sum> at;
  const VolumeMesh& m = *in.mesh;
  for (auto& p : fem::wall_points(m, *in.overlaps)) {
    auto side = [&](int face) { return fem::traction(in.field(S(m.walls[S(face)].cell), p.position), p.normal); };
    const Vec3 t = (side(p.face0) + side(p.face1)) * 0.5;
    for (size_t a = 0; a < 4; ++a) {
      if (p.node0[a] < 0) continue;
      Sum& s = at[{p.fault, p.node0[a]}];
      const double w = p.weight * p.n0[a];
      s.area += w;
      s.force += t * w;
      s.normal += p.normal * w;
    }
  }
  std::vector<Start::Traction> r;
  for (auto& [key, s] : at) {
    if (!(s.area > 0)) continue;  // as in fem::facing_nodes
    const Vec3 t = s.force / s.area, n = normalized(s.normal);
    r.push_back({-dot(t, n), t - n * dot(t, n)});
  }
  return r;
}
void add_springs(std::vector<Start::Traction>& t, const Result& s, double f = 1) {
  t.resize(s.faults.size());
  for (size_t k = 0; k < t.size(); ++k) {
    t[k].normal += f * s.faults[k].normal;
    t[k].shear += s.faults[k].traction * f;
  }
}
Input base_input(const StartInput& in) {
  if (!in.mesh || !in.field) refuse("the start needs a mesh and a stress field");
  if (in.density.size() != in.mesh->cells()) refuse("the density is needed for every cell");
  Input q;
  q.mesh = in.mesh;
  q.overlaps = in.overlaps;
  q.rock = in.rock;
  q.layered = in.layered;
  q.fault = in.fault;
  q.linear = in.linear;
  // salt: the same bulk modulus and hardly any shear stiffness, so that its stresses stay (nearly) equal
  if (!in.equal_stress.empty())
    for (size_t c = 0; c < q.rock.size(); ++c)
      if (in.equal_stress[c]) {
        const double bulk = q.rock[c].young / (3 * (1 - 2 * q.rock[c].poisson));
        q.rock[c] = {3 * bulk * (1 - 2 * 0.495), 0.495};
        if (!q.layered.empty()) q.layered[c] = {};
      }
  return q;
}
}  // namespace

std::vector<Vec3> layering(const VolumeMesh& m, const std::vector<char>& wanted) {
  std::vector<Vec3> r(m.cells(), Vec3{0, 0, 1});
  auto up = [](const Vec3& n) { return n.z < 0 ? n * -1.0 : n; };
  auto normal = [&](const std::vector<int>& k) {
    Vec3 n;
    for (size_t q = 1; q + 1 < k.size(); ++q) n += cross(m.nodes[S(k[q])] - m.nodes[S(k[0])], m.nodes[S(k[q + 1])] - m.nodes[S(k[0])]);
    return up(n);
  };
  std::vector<size_t> rest;
  for (size_t c = 0; c < m.cells(); ++c) {
    if (!wanted[c]) continue;
    const size_t half = m.type[c] == CellType::Hexahedron ? 4 : m.type[c] == CellType::Prism ? 3 : 0;
    if (half) {
      const auto* id = &m.cell_nodes[m.start[c]];
      const Vec3 low = normalized(normal({id, id + half})), high = normalized(normal({id + half, id + 2 * half}));
      if (low.z > 0.5 && high.z > 0.5) { r[c] = normalized(low + high); continue; }
    }
    rest.push_back(c);
  }
  if (rest.empty()) return r;
  struct Patch { Vec3 middle, normal; };
  std::vector<Patch> between;
  const auto f = all_cell_faces(m);
  for (size_t i = 1; i < f.size(); ++i) {
    if (f[i].key != f[i - 1].key || m.cell_unit[S(f[i].cell)] == m.cell_unit[S(f[i - 1].cell)]) continue;
    std::vector<int> k;
    for (int l : cell_faces(m.type[S(f[i].cell)])[S(f[i].face)]) k.push_back(m.cell_nodes[m.start[S(f[i].cell)] + S(l)]);
    Patch p;
    for (int n : k) p.middle += m.nodes[S(n)] / static_cast<double>(k.size());
    p.normal = normalized(normal(k));
    between.push_back(p);
  }
  parallel_for(rest.size(), 64, [&](size_t a, size_t b) {
    for (size_t q = a; q < b; ++q) {
      const size_t c = rest[q];
      Vec3 mid;
      for (size_t k = m.start[c]; k < m.start[c + 1]; ++k) mid += m.nodes[S(m.cell_nodes[k])] / static_cast<double>(m.start[c + 1] - m.start[c]);
      double best = 1e300;
      for (auto& p : between) {
        const Vec3 d = p.middle - mid;
        if (const double far = dot(d, d); far < best) { best = far; r[c] = p.normal; }
      }
    }
  });
  return r;
}

std::vector<FixedDof> supports(const VolumeMesh& m, const std::vector<fem::OuterFace>& faces, bool base_vertical_only) {
  std::set<std::pair<int, int>> on;
  for (auto& f : faces)
    for (int n : f.node) {
      if (n < 0) continue;
      if (upright(f)) {
        if (std::fabs(f.normal.y) > 0.001) on.insert({n, 1});
        if (std::fabs(f.normal.x) > 0.001) on.insert({n, 0});
      } else if (f.normal.z < 0) {
        on.insert({n, 2});
        if (!base_vertical_only) { on.insert({n, 0}); on.insert({n, 1}); }
      }
    }
  if (on.empty()) refuse("the mesh has no sides and no base to hold");
  (void)m;
  std::vector<FixedDof> r;
  for (auto& [n, d] : on) r.push_back({n, d, 0.0});
  return r;
}

Start balance(const StartInput& in, const std::vector<FixedDof>& fixed, State* state) {
  Input q = base_input(in);
  const VolumeMesh& m = *in.mesh;
  const auto weight = weight_force(m, in.density, in.gravity);
  q.fixed = fixed;
  q.force = weight;
  add(q.force, outside(in, fem::outer_faces(m), true));
  add(q.force, fem::internal_force(m, in.field), -1);
  if (in.overlaps && !in.overlaps->empty()) add(q.force, fem::wall_force(m, *in.overlaps, in.field), -1);
  Start r;
  std::vector<char> held(q.force.size(), 0);
  for (auto& f : fixed) held[3 * S(f.node) + S(f.direction)] = 1;
  double most = 0;
  for (double w : weight) most = std::max(most, std::fabs(w));
  for (size_t d = 0; d < held.size(); ++d)
    if (!held[d]) r.before = std::max(r.before, std::fabs(q.force[d]) / most);
  const Result s = solve(q, state);
  r.change = s.stress;
  r.after = s.residual;
  r.iterations = s.linear_iterations;
  r.converged = s.converged;
  for (double u : s.displacement) r.moved = std::max(r.moved, std::fabs(u));
  if (in.overlaps && !in.overlaps->empty()) {
    r.faults = field_on_faults(in);
    if (r.faults.size() != s.faults.size()) refuse("the fault nodes of the start do not fit");
    add_springs(r.faults, s);
  }
  return r;
}

Start gravity_and_strain(const StartInput& in) {
  Input q = base_input(in);
  const VolumeMesh& m = *in.mesh;
  if (in.fit.empty()) refuse("there are no cells to fit the sideways strain in");
  const auto faces = fem::outer_faces(m);
  q.fixed = supports(m, faces, true);
  q.force = weight_force(m, in.density, in.gravity);
  add(q.force, outside(in, faces, false));
  q.biot = in.biot;
  if (!in.equal_stress.empty() && !q.biot.empty())
    for (size_t c = 0; c < q.biot.size(); ++c)
      if (in.equal_stress[c]) q.biot[c] = 0;
  q.cell_pressure_change = in.cell_pressure;
  Start r;
  Result s = solve(q);
  r.change = s.stress;
  r.after = s.residual;
  r.iterations = s.linear_iterations;
  r.converged = s.converged;
  for (double u : s.displacement) r.moved = std::max(r.moved, std::fabs(u));
  add_springs(r.faults, s);
  // the answer to a unit strain in each direction: the sides follow it, the base slides, the top is free
  q.force.clear();
  q.biot.clear();
  q.cell_pressure_change.clear();
  std::set<int> side;
  for (auto& f : faces)
    if (upright(f))
      for (int n : f.node)
        if (n >= 0) side.insert(n);
  Vec3 mid;
  for (int n : side) mid += m.nodes[S(n)] / static_cast<double>(side.size());
  std::vector<FixedDof> keep;
  for (auto& f : q.fixed)
    if (f.direction == 2) keep.push_back(f);
  std::array<std::vector<fem::Stress6>, 3> answer;
  std::array<Result, 3> part;
  for (size_t k = 0; k < 3; ++k) {
    q.fixed = keep;
    for (int n : side) {
      const Vec3 x = m.nodes[S(n)] - mid;
      const double e = 1e-3;
      q.fixed.push_back({n, 0, k == 0 ? e * x.x : k == 2 ? 0.5 * e * x.y : 0});
      q.fixed.push_back({n, 1, k == 1 ? e * x.y : k == 2 ? 0.5 * e * x.x : 0});
    }
    s = solve(q);
    answer[k] = s.stress;
    part[k].faults = s.faults;
    r.iterations += s.linear_iterations;
    r.converged = r.converged && s.converged;
    r.after = std::max(r.after, s.residual);
  }
  // least squares on xx, yy and xy
  const auto want = fem::cell_means(m, in.field);
  double A[3][4] = {};
  for (auto& [cell, w] : in.fit)
    for (size_t c : {size_t{0}, size_t{1}, size_t{3}})
      for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) A[i][j] += w * answer[i][S(cell)][c] * answer[j][S(cell)][c];
        A[i][3] += w * answer[i][S(cell)][c] * (want[S(cell)][c] - r.change[S(cell)][c]);
      }
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = i + 1; j < 3; ++j) {
      const double f = A[j][i] / A[i][i];
      for (size_t k = i; k < 4; ++k) A[j][k] -= f * A[i][k];
    }
  double e[3];
  for (size_t i = 3; i-- > 0;) {
    e[i] = A[i][3];
    for (size_t j = i + 1; j < 3; ++j) e[i] -= A[i][j] * e[j];
    e[i] /= A[i][i];
    r.strain[i] = e[i] * 1e-3;
  }
  for (size_t k = 0; k < 3; ++k) add_springs(r.faults, part[k], e[k]);
  for (size_t c = 0; c < m.cells(); ++c)
    for (size_t k = 0; k < 6; ++k) r.change[c][k] += e[0] * answer[0][c][k] + e[1] * answer[1][c][k] + e[2] * answer[2][c][k] - want[c][k];
  return r;
}

void weaken_cells(const VolumeMesh& m, const std::vector<Overlap>& overlaps, int fault, double normal_stiffness, double shear_stiffness, std::vector<Elastic>& rock) {
  if (!(normal_stiffness > 0) || !(shear_stiffness > 0)) refuse("weak cells need normal and shear stiffnesses above 0");
  // per wall face: the volume behind it over its area, and the mean of the same on the other wall
  std::vector<double> depth(m.walls.size(), 0), other(m.walls.size(), 0), area(m.walls.size(), 0);
  std::map<int, double> on;  // per cell: its area on the fault
  for (auto& o : overlaps) {
    if (o.fault != fault) continue;
    double a = 0;
    for (size_t k = 1; k + 1 < o.polygon.size(); ++k)
      a += 0.5 * ((o.polygon[k][0] - o.polygon[0][0]) * (o.polygon[k + 1][1] - o.polygon[0][1]) - (o.polygon[k][1] - o.polygon[0][1]) * (o.polygon[k + 1][0] - o.polygon[0][0]));
    a *= o.area_factor;
    for (int f : {o.face0, o.face1}) {
      area[S(f)] += a;
      on[m.walls[S(f)].cell] += a;
    }
  }
  for (size_t f = 0; f < m.walls.size(); ++f)
    if (area[f] > 0) depth[f] = cell_volume(m, S(m.walls[f].cell)) / on[m.walls[f].cell];
  for (auto& o : overlaps) {
    if (o.fault != fault) continue;
    double a = 0;
    for (size_t k = 1; k + 1 < o.polygon.size(); ++k)
      a += 0.5 * ((o.polygon[k][0] - o.polygon[0][0]) * (o.polygon[k + 1][1] - o.polygon[0][1]) - (o.polygon[k][1] - o.polygon[0][1]) * (o.polygon[k + 1][0] - o.polygon[0][0]));
    a *= o.area_factor;
    other[S(o.face0)] += a / area[S(o.face0)] * depth[S(o.face1)];
    other[S(o.face1)] += a / area[S(o.face1)] * depth[S(o.face0)];
  }
  std::map<int, double> band;  // per cell: thickness of the band there, both sides
  for (size_t f = 0; f < m.walls.size(); ++f)
    if (area[f] > 0) band[m.walls[f].cell] += (depth[f] + other[f]) * area[f] / on[m.walls[f].cell];
  for (auto& [c, h] : band) {
    Elastic& e = rock[S(c)];
    const double shear = e.young / (2 * (1 + e.poisson)), press = e.young * (1 - e.poisson) / ((1 + e.poisson) * (1 - 2 * e.poisson));
    const double g = 1 / (1 / shear + 1 / (shear_stiffness * h)), p = 1 / (1 / press + 1 / (normal_stiffness * h));
    if (!(p > 1.34 * g)) refuse("weak cells: the normal stiffness is too low against the shear stiffness for an elastic band");
    e.poisson = (p - 2 * g) / (2 * (p - g));
    e.young = 2 * g * (1 + e.poisson);
  }
}

VolumeMesh move_sides_outward(const VolumeMesh& m, const std::vector<fem::OuterFace>& faces, double factor, int rings) {
  if (!(factor > 1) || rings < 1) refuse("sides move outward by a factor above 1");
  std::vector<const fem::OuterFace*> side;
  std::set<int> on;
  for (auto& f : faces)
    if (upright(f)) {
      side.push_back(&f);
      for (int n : f.node)
        if (n >= 0) on.insert(n);
    }
  for (auto& w : m.walls)
    for (int n : w.node)
      if (n >= 0 && on.count(n)) return {};
  double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
  for (int n : on) {
    const Vec3& p = m.nodes[S(n)];
    lo[0] = std::min(lo[0], p.x); hi[0] = std::max(hi[0], p.x);
    lo[1] = std::min(lo[1], p.y); hi[1] = std::max(hi[1], p.y);
  }
  const double cx = 0.5 * (lo[0] + hi[0]), cy = 0.5 * (lo[1] + hi[1]);
  VolumeMesh r = m;
  std::map<int, int> last;
  for (int n : on) last[n] = n;
  for (int k = 1; k <= rings; ++k) {  // each ring twice as wide as the one before
    const double f = 1 + (factor - 1) * (std::ldexp(1.0, k) - 1) / (std::ldexp(1.0, rings) - 1);
    std::map<int, int> next;
    for (int n : on) {
      next[n] = static_cast<int>(r.nodes.size());
      const Vec3& p = m.nodes[S(n)];
      r.nodes.push_back({cx + f * (p.x - cx), cy + f * (p.y - cy), p.z});
    }
    for (auto* s : side) {
      const auto& n = s->node;  // counter-clockwise seen from outside
      const int unit = m.cell_unit[S(s->cell)];
      if (n[3] < 0) r.add_cell(CellType::Prism, {last[n[0]], last[n[1]], last[n[2]], next[n[0]], next[n[1]], next[n[2]]}, unit);
      else r.add_cell(CellType::Hexahedron, {last[n[0]], last[n[1]], last[n[2]], last[n[3]], next[n[0]], next[n[1]], next[n[2]], next[n[3]]}, unit);
      if (!(cell_volume(r, r.cells() - 1) > 0)) throw Error(ErrorCode::Internal, "a side cannot be moved outward: a new cell is folded");
    }
    last = std::move(next);
  }
  return r;
}

std::vector<CellSpan> cells_along(const VolumeMesh& m, const std::vector<Vec3>& line, double step) {
  std::vector<CellSpan> r;
  if (line.size() < 2 || !(step > 0)) return r;
  Vec3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
  auto grow = [](Vec3& a, Vec3& b, const Vec3& p) {
    a = {std::min(a.x, p.x), std::min(a.y, p.y), std::min(a.z, p.z)};
    b = {std::max(b.x, p.x), std::max(b.y, p.y), std::max(b.z, p.z)};
  };
  for (auto& p : line) grow(lo, hi, p);
  struct Near { int cell; Vec3 lo, hi; std::vector<std::pair<Vec3, Vec3>> face; };  // point and outward normal of every face
  std::vector<Near> near;
  for (size_t c = 0; c < m.cells(); ++c) {
    Near q{static_cast<int>(c), {1e300, 1e300, 1e300}, {-1e300, -1e300, -1e300}, {}};
    for (size_t k = m.start[c]; k < m.start[c + 1]; ++k) grow(q.lo, q.hi, m.nodes[S(m.cell_nodes[k])]);
    if (q.lo.x > hi.x || q.hi.x < lo.x || q.lo.y > hi.y || q.hi.y < lo.y || q.lo.z > hi.z || q.hi.z < lo.z) continue;
    for (auto& f : cell_faces(m.type[c])) {
      auto at = [&](size_t k) { return m.nodes[S(m.cell_nodes[m.start[c] + S(f[k])])]; };
      Vec3 mid, normal;
      for (size_t k = 0; k < f.size(); ++k) mid += at(k) / static_cast<double>(f.size());
      for (size_t k = 1; k + 1 < f.size(); ++k) normal += cross(at(k) - at(0), at(k + 1) - at(0));
      q.face.push_back({mid, normalized(normal)});
    }
    near.push_back(std::move(q));
  }
  for (size_t i = 0; i + 1 < line.size(); ++i) {
    const int parts = std::max(1, static_cast<int>(std::ceil(norm(line[i + 1] - line[i]) / step)));
    for (int k = 0; k < parts; ++k) {
      const Vec3 p = line[i] + (line[i + 1] - line[i]) * ((k + 0.5) / parts);
      int cell = -1;
      double best = -0.5;  // m outside at most
      for (auto& q : near) {
        if (p.x < q.lo.x - 1 || p.x > q.hi.x + 1 || p.y < q.lo.y - 1 || p.y > q.hi.y + 1 || p.z < q.lo.z - 1 || p.z > q.hi.z + 1) continue;
        double in = 1e300;
        for (auto& [x, n] : q.face) in = std::min(in, dot(x - p, n));
        if (in > best) { best = in; cell = q.cell; }
      }
      if (cell < 0) continue;
      if (r.empty() || r.back().cell != cell) r.push_back({cell, p.z, p.z});
      r.back().base = p.z;
    }
  }
  return r;
}

}  // namespace stratonix::geomech
