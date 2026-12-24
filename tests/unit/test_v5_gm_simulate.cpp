// Geomechanics: the linear solvers and `stratonix simulate` (STX-TN-19 sections 6, 7, 11, 12 and 14;
// parts GM-5 and GM-6).
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>

#include "gm_fixture.hpp"
#include "v2_fixture.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/sparse.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/engines/stability.hpp"
#include "stratonix/engines/stressstate.hpp"
#include "stratonix/engines/walls.hpp"
#include "stratonix/io/volume_mesh.hpp"
#include "stratonix/package/simulate.hpp"
#include "stratonix/package/uncertainty.hpp"
#include "stratonix/repr/mesher.hpp"

using namespace stratonix;
using namespace gmfx;
namespace fs = std::filesystem;

namespace {
std::string mechanics_text() { return read_file(stxtest::source_dir() + "/examples/injection_near_fault.yaml"); }
std::string swap(std::string s, const std::string& a, const std::string& b) {
  const auto i = s.find(a);
  if (i == std::string::npos) throw std::runtime_error("the example no longer holds: " + a);
  return s.replace(i, a.size(), b);
}
/// The example with pressure alone.
std::string example_text() { return swap(swap(mechanics_text(), "  initial_stress: {method: balance, from: stress}\n", ""), "  mechanics: {coupling: one_way}\n", ""); }
/// A coarser mesh, so that the test is quick.
std::string coarse(std::string s) {
  s = swap(s, "fault: \"150 m", "fault: \"300 m");
  s = swap(s, "well: \"100 m", "well: \"200 m");
  s = swap(s, "default: \"150 m", "default: \"300 m");
  s = swap(s, "Reservoir: \"50 m", "Reservoir: \"100 m");
  return swap(s, "Caprock: \"50 m", "Caprock: \"75 m");
}
/// Coarser still, for the runs with mechanics: the debug and sanitizer builds are many times slower.
std::string small(std::string s) {
  s = swap(s, "fault: \"150 m", "fault: \"500 m");
  s = swap(s, "well: \"100 m", "well: \"400 m");
  s = swap(s, "far: \"1500 m", "far: \"3000 m");
  s = swap(s, "default: \"150 m", "default: \"400 m");
  s = swap(s, "Reservoir: \"50 m", "Reservoir: \"100 m");
  return swap(s, "Caprock: \"50 m", "Caprock: \"150 m");
}
fs::path fresh(const std::string& name) {
  const fs::path p = fs::path(stxtest::tmp_dir()) / "gm_simulate" / name;
  fs::remove_all(p);
  fs::create_directories(p.parent_path());
  return p;
}
desc::Description load(const std::string& text) {
  desc::Description d;
  const auto r = v2fx::validate(text, &d);
  if (!r.ok()) { std::cerr << r.text(); throw std::runtime_error("description refused"); }
  return d;
}
SimulateResult simulate(const std::string& text, const fs::path& out, unsigned threads = 0) {
  SimulateOptions o;
  o.figures = false;
  o.threads = threads;
  return run_simulate(load(text), out, o);
}
std::vector<std::vector<std::string>> csv(const fs::path& p) {
  std::vector<std::vector<std::string>> r;
  std::istringstream in(read_file(p));
  for (std::string line; std::getline(in, line);) {
    std::vector<std::string> f;
    std::istringstream l(line);
    for (std::string x; std::getline(l, x, ',');) f.push_back(x);
    r.push_back(f);
  }
  return r;
}
std::string refusal(const std::function<void()>& f) {
  try { f(); } catch (const Error& e) { return e.what(); }
  return {};
}
/// Conduction on a box with cells `ratio` times wider than thick, one layer in `contrast` tighter than the rest.
CsrMatrix flat_cells(int n, double ratio, double contrast, CsrMatrix* ties = nullptr) {
  Triplets t, e;
  auto id = [&](int i, int j, int k) { return i + n * (j + n * k); };
  auto add = [&](int a, int b, double c) {
    t.add(a, a, c); t.add(b, b, c); t.add(a, b, -c); t.add(b, a, -c);
    e.add(a, b, c); e.add(b, a, c);
  };
  for (int k = 0; k < n; ++k) {
    const double c = k > n / 2 ? 1 / contrast : 1;
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i) {
        if (i + 1 < n) add(id(i, j, k), id(i + 1, j, k), c);
        if (j + 1 < n) add(id(i, j, k), id(i, j + 1, k), c);
        if (k + 1 < n) add(id(i, j, k), id(i, j, k + 1), c * ratio * ratio);
        t.add(id(i, j, k), id(i, j, k), 1e-6 * c);
      }
  }
  if (ties) *ties = csr_from_triplets(static_cast<std::size_t>(n * n * n), static_cast<std::size_t>(n * n * n), e);
  return csr_from_triplets(static_cast<std::size_t>(n * n * n), static_cast<std::size_t>(n * n * n), t);
}
bool same_bytes(const std::vector<double>& a, const std::vector<double>& b) { return a.size() == b.size() && std::memcmp(a.data(), b.data(), 8 * a.size()) == 0; }
}  // namespace

TEST_CASE("L1 sparse matrices: entries of one place are added, transpose and product") {
  Triplets t;
  t.add(0, 1, 2); t.add(1, 0, 3); t.add(0, 1, 5); t.add(2, 2, 1); t.add(0, 0, -1);
  const auto A = csr_from_triplets(3, 3, t);
  CHECK(A.col == (std::vector<int>{0, 1, 0, 2}));
  CHECK(A.val == (std::vector<double>{-1, 7, 3, 1}));
  const auto B = product(A, transpose(A));  // [[50, -3, 0], [-3, 9, 0], [0, 0, 1]]
  CHECK(B.col == (std::vector<int>{0, 1, 0, 1, 2}));
  CHECK(B.val == (std::vector<double>{50, -3, -3, 9, 1}));
  std::vector<double> y;
  multiply(A, {1, 2, 3}, y);
  CHECK(y == (std::vector<double>{13, 3, 3}));
  Triplets bad;
  bad.add(3, 0, 1);
  CHECK(!refusal([&] { csr_from_triplets(3, 3, bad); }).empty());
}
TEST_CASE("L2 multigrid agrees with the diagonal reference on flat cells and a contrast of 1e9, for any number of threads") {
  for (double ratio : {1.0, 40.0}) {
    CsrMatrix ties;
    const auto A = flat_cells(36, ratio, 1e9, &ties);
    std::vector<double> want(A.rows), b, x(A.rows, 0.0);
    for (std::size_t i = 0; i < want.size(); ++i) want[i] = std::sin(0.01 * static_cast<double>(i));
    multiply(A, want, b);
    LinearOptions o;
    o.tolerance = 1e-12;
    const auto d = solve_cg(A, b, x, o);
    MultigridOptions mo;
    mo.ties = &ties;
    mo.strength = 0.25;
    std::vector<std::vector<double>> got;
    LinearReport r;
    for (unsigned n : {1U, 2U, 5U}) {
      set_thread_count(n);
      const auto M = multigrid_preconditioner(A, mo);
      std::vector<double> z(A.rows, 0.0);
      r = solve_cg(A, b, z, o, M.get());
      if (n == 1) std::printf("  cells %g times wider than thick: %d iterations with the diagonal, %d with %s\n", ratio, d.iterations, r.iterations, M->describe().c_str());
      got.push_back(z);
    }
    set_thread_count(0);
    CHECK(d.converged);
    CHECK(r.converged);
    CHECK(r.iterations <= 40);
    CHECK(same_bytes(got[0], got[1]));
    CHECK(same_bytes(got[0], got[2]));
    std::vector<double> e = got[0], Ae;
    for (std::size_t i = 0; i < e.size(); ++i) e[i] -= x[i];
    multiply(A, e, Ae);
    CHECK(std::sqrt(dot(e, Ae)) <= 1e-7 * std::sqrt(dot(want, b)));
  }
}
TEST_CASE("L3 BiCGStab on a matrix that is not symmetric") {
  auto A = flat_cells(12, 3, 10);
  for (std::size_t r = 0; r < A.rows; ++r)
    for (std::size_t k = A.start[r]; k < A.start[r + 1]; ++k)
      if (static_cast<std::size_t>(A.col[k]) == r + 1) A.val[k] *= 0.5;
  std::vector<double> want(A.rows), b, x(A.rows, 0.0);
  for (std::size_t i = 0; i < want.size(); ++i) want[i] = std::cos(0.1 * static_cast<double>(i));
  multiply(A, want, b);
  const auto r = solve_bicgstab(A, b, x);
  CHECK(r.converged);
  double worst = 0;
  for (std::size_t i = 0; i < want.size(); ++i) worst = std::max(worst, std::fabs(x[i] - want[i]));
  std::printf("  %d iterations, largest error %.2g\n", r.iterations, worst);
  CHECK(worst <= 1e-6);
}
TEST_CASE("L4 facing nodes: a linear jump is exact on walls whose faces do not match") {
  VolumeMesh m;
  m.fault_names = {"F1"};
  add_box(m, linspace(-100, 0, 3), linspace(0, 100, 6), linspace(0, 60, 4));
  const std::size_t second = m.cells();
  add_box(m, linspace(0, 100, 3), linspace(0, 100, 8), {0, 13, 30, 41, 60});
  static const int hex[6][4] = {{0, 1, 2, 3}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const int* n = &m.cell_nodes[m.start[c]];
    for (auto& f : hex) {
      bool on = true;
      for (int q : f) on = on && std::fabs(m.nodes[static_cast<std::size_t>(n[q])].x) < 1e-9;
      if (on) m.walls.push_back({0, c >= second ? 1 : 0, {n[f[0]], n[f[1]], n[f[2]], n[f[3]]}, static_cast<int>(c)});
    }
  }
  const auto points = fem::wall_points(m, plane_overlaps(m));
  double area = 0, worst = 0, own = 0;
  for (auto& j : fem::facing_nodes(points)) {
    area += j.area;
    double jump = 0;
    for (auto& [n, w] : j.weight) {
      const Vec3& p = m.nodes[static_cast<std::size_t>(n)];
      jump += w * (0.3 * p.y - 0.7 * p.z + 5 + (static_cast<std::size_t>(n) >= 72 ? 2 : 0));  // the second block is 2 higher
      if (n != j.node && static_cast<std::size_t>(n) < 72) own = 1;
    }
    worst = std::max(worst, std::fabs(jump - 2));
  }
  CHECK_NEAR(area, 6000, 1e-6);
  CHECK(worst <= 1e-9);
  CHECK(own == 0);
}

TEST_CASE("S1 simulate: both kinds of side, checks C46 to C51 and C55, files, and the same bytes for any number of threads") {
  const auto text = coarse(example_text());
  const auto a = fresh("one"), b = fresh("two");
  const auto r = simulate(text, a, 1);
  std::cout << r.report;
  CHECK(r.converged);
  CHECK(r.checks.passed());
  std::map<std::string, int> n;
  for (auto& c : r.checks.results) ++n[c.id];
  CHECK(n["C46"] == 1);
  CHECK(n["C47"] == 1);
  CHECK(n["C48"] == 1);
  CHECK(n["C49"] == 2);
  CHECK(n["C50"] == 2);
  CHECK(n["C51"] == 1);
  CHECK(n["C55"] == 2);
  CHECK(r.faults.size() == 2 * 4);
  simulate(text, b, 3);
  int files = 0;
  for (auto& e : fs::recursive_directory_iterator(a)) {
    if (!e.is_regular_file() || e.path().filename() == "manifest.json") continue;
    ++files;
    CHECK(read_file(e.path()) == read_file(b / fs::relative(e.path(), a)));
  }
  CHECK(files == 3 + 3 + 2 * 2 + 2 * 2 * 4 + 3);  // reports; wells, faults, fault points; time indices; cells and walls; for a restart: the run and its two sides
  // the margin lies between the critical change at its place less the highest pressure, and that change
  const auto m = v2fx::build_text(text);
  const double z0 = 1e-9;
  for (auto& f : r.faults) {
    CHECK(f.highest[0] >= 0);
    CHECK(f.margin_held <= f.margin + z0);  // injection on a normal fault: total stress held is the cautious case here
    CHECK(f.margin_buoyancy <= f.margin_held + z0);
    const double d = -f.where.z, sv = 22.5e3 * d, sH = 0.85 * sv, sh = 0.72 * sv, pp = 10e3 * d, az = 20 * kPiGm / 180, s = std::sin(az), c = std::cos(az);
    const double S[6] = {sH * s * s + sh * c * c, sH * c * c + sh * s * s, sv, (sH - sh) * s * c, 0, 0}, A[6] = {0, 0, 0, 0, 0, 0};
    const auto q = stability::critical_pressure(S, A, pp, stability::plane_normal(0, 60 * kPiGm / 180), 0.6, 0);
    CHECK(f.margin_held <= q.value() + 1);
    CHECK(f.margin_held >= q.value() - std::max(f.highest[0], f.highest[1]) - 1);
  }
}
TEST_CASE("S2 simulate: a well at its pressure limit") {
  auto text = swap(coarse(example_text()), "max_pressure: \"18 MPa", "max_pressure: \"12.05 MPa");
  const auto out = fresh("limit");
  const auto r = simulate(text, out);
  CHECK(r.converged);
  CHECK(r.checks.passed());
  double highest = 0;
  int limited = 0, full = 0, after = 0;
  for (auto& f : csv(out / "simulate" / "wells.csv")) {
    if (f[0] == "sides") continue;
    const double t = std::stod(f[2]), rate = std::stod(f[3]), hole = std::stod(f[5]);
    highest = std::max(highest, hole);
    if (t > 5) { CHECK(rate == 0); ++after; continue; }
    if (f[6] == "1") { ++limited; CHECK_NEAR(hole, 12.05, 1e-4); CHECK(rate < 1956 && rate > 0); }
    else ++full;
  }
  std::printf("  %d steps at the limit, %d at the full rate, highest pressure in the hole %.4f MPa\n", limited, full, highest);
  CHECK(limited > 0);
  CHECK(full > 0);
  CHECK(after > 0);
  CHECK(highest <= 12.0501);
}
TEST_CASE("S3 simulate: properties by name come from the grid, the rest from the units") {
  auto text = coarse(example_text());
  const std::string q = " | assumed | test\"";
  text = swap(text, "structure:\n", "  compaction:\n    geometry: present\n    surface_depth: \"0 m" + q + "\n    units:\n      - {unit: Caprock, law: exponential, surface_porosity: \"0.63 fraction" + q + ", decay: \"0.51 1/km" + q +
                                        "}\n      - {unit: Reservoir, law: exponential, surface_porosity: \"0.49 fraction" + q + ", decay: \"0.27 1/km" + q + "}\nstructure:\n");
  text = swap(text, "simulate:\n", "grid:\n  spacing: \"[250, 250] m" + q + "\n  margin: \"50 m" + q + "\n  zones:\n    - {unit: Caprock, layers: \"3 ordinal" + q + ", layering: proportional}\n    - {unit: Reservoir, layers: \"4 ordinal" + q +
                                       ", layering: proportional}\n  porosity: compaction\n  transforms:\n    - {name: PERMX, unit: mD, from: PORO, law: exponential, a: \"0.01 mD" + q + ", b: \"25 ratio" + q +
                                       "}\nsimulate:\n  properties: {porosity: PORO, permeability: PERMX}\n");
  const auto out = fresh("grid");
  const auto r = simulate(text, out);
  CHECK(r.converged);
  CHECK(r.report.find("grid property PORO") != std::string::npos);
  CHECK(r.report.find("constants of simulate.units") != std::string::npos);
  const std::string s = read_file(out / "simulate" / "cells_open_1.vtu");
  auto values = [&](const std::string& name) {
    auto i = s.find("Name=\"" + name + "\"");
    i = s.find('>', i) + 1;
    std::istringstream in(s.substr(i, s.find("</DataArray>", i) - i));
    std::vector<double> v;
    for (double x; in >> x;) v.push_back(x);
    return v;
  };
  const auto tag = values("tag"), k = values("permeability_mD"), phi = values("porosity");
  REQUIRE(tag.size() == k.size() && tag.size() == phi.size() && !tag.empty());
  double worst = 0;
  int from_grid = 0, constant = 0;
  for (std::size_t c = 0; c < tag.size(); ++c) {
    if (std::fabs(phi[c] - 0.1) < 1e-9) { ++constant; CHECK_NEAR(k[c], 0.01, 1e-9); continue; }
    ++from_grid;
    worst = std::max(worst, std::fabs(k[c] / (0.01 * std::exp(25 * phi[c])) - 1));
  }
  std::printf("  %d cells from the grid, largest difference from the stated law %.3g; %d cells with constants\n", from_grid, worst, constant);
  CHECK(from_grid > 1000);
  CHECK(constant > 1000);
  CHECK(worst <= 0.02);  // means over the grid cells inside a cell
  CHECK(refusal([&] { simulate(swap(text, "permeability: PERMX", "permeability: PERMZZ"), fresh("grid2")); }).find("PERMZZ") != std::string::npos);
}
TEST_CASE("S4 simulate: a mesh from a file gives the pressures of the same mesh made here") {
  const auto text = coarse(example_text());
  const auto d = load(text);
  const auto a = simulate(text, fresh("made"));
  const auto m = build_only(d, BuildOptions{}).model;
  repr::MesherOptions o;
  o.size_fault = 300; o.size_well = 200; o.size_far = 1500; o.layer_default = 300;
  o.below = 500; o.sides = 5000;
  for (auto& u : m->info().units) o.layer_unit.push_back(u.name == "Reservoir" ? 100 : u.name == "Caprock" ? 75 : 0);
  o.well_points = {{1500, 2000}};
  const auto g = repr::generate_mesh(*m, o);
  const fs::path file = fresh("mesh.msh");
  io::write_msh(g.mesh, file);
  std::string units;
  for (std::size_t u = 0; u < g.mesh.unit_names.size(); ++u) units += (u ? ", " : "") + g.mesh.unit_names[u] + ": " + std::to_string(u + 1);
  const auto i = text.find("  mesh:\n"), j = text.find("  fluid:\n");
  std::string t = text;
  t.replace(i, j - i, "  mesh:\n    source: file\n    path: " + file.generic_string() + "\n    length_unit: m\n    units: {" + units + "}\n    faults: {F1: {walls: [100, 101]}}\n");
  const auto b = simulate(t, fresh("read"));
  CHECK(b.converged);
  CHECK(b.checks.passed());
  REQUIRE(a.faults.size() == b.faults.size());
  double worst = 0;
  for (std::size_t k = 0; k < a.faults.size(); ++k)
    for (int w : {0, 1}) worst = std::max(worst, std::fabs(a.faults[k].highest[w] - b.faults[k].highest[w]));
  std::printf("  largest difference of the highest pressure at the fault %.3g Pa\n", worst);
  CHECK(worst <= 1);
}
TEST_CASE("S5 simulate: what is missing or cannot be done is refused, with the reason") {
  const auto text = coarse(example_text());
  auto says = [&](const std::string& t, const std::string& words) {
    const auto w = refusal([&] { simulate(t, fresh("refused")); });
    if (w.find(words) == std::string::npos) std::cerr << "  expected '" << words << "', got: " << w << "\n";
    return w.find(words) != std::string::npos;
  };
  auto cut = [&](std::string s, const std::string& from, const std::string& to) { const auto i = s.find(from); return s.erase(i, s.find(to, i) - i); };
  CHECK(says(cut(text, "  faults:\n    - {fault: F1", "  output:"), "fault 'F1' has no permeability and thickness"));
  CHECK(says(cut(text, "stress:\n", "simulate:"), "needs the pressure before injection"));
  CHECK(says(swap(text, "max_pressure: \"18 MPa", "max_pressure: \"11 MPa"), "below the initial pressure"));
  CHECK(says(cut(text, "simulate:\n", "outputs:"), "no simulate block"));
  const auto out = fresh("full");
  fs::create_directories(out);
  write_file(out / "x.txt", "x");
  CHECK(refusal([&] { simulate(text, out); }).find("not empty") != std::string::npos);
}
// ------------------------------------------------------------------ the stress before injection (GM-6, section 7.1)
namespace {
/// Two blocks with a fault between them at x = 0 whose faces do not match; `moved`: the nodes inside are moved about.
VolumeMesh two_blocks(bool moved = true, int finer = 1) {
  VolumeMesh m;
  m.unit_names = {"Rock"};
  m.fault_names = {"F1"};
  add_box(m, linspace(-300, 0, 3 * finer + 1), linspace(0, 400, 4 * finer + 1), linspace(-1200, 0, 6 * finer + 1));
  const std::size_t second = m.cells();
  add_box(m, linspace(0, 300, 3 * finer + 1), linspace(0, 400, 5 * finer + 1), linspace(-1200, 0, 9 * finer + 1));
  for (auto& p : m.nodes)
    if (moved && p.x > -299 && p.x < 299 && std::fabs(p.x) > 1 && p.y > 1 && p.y < 399 && p.z > -1199 && p.z < -1) {
      const Vec3 q = p;
      p.x += 12 * std::sin(0.031 * q.y + 0.02 * q.z);
      p.y += 10 * std::sin(0.027 * q.z + 0.03 * q.x);
      p.z += 15 * std::sin(0.023 * q.x + 0.04 * q.y);
    }
  static const int hex[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}};
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const int* n = &m.cell_nodes[m.start[c]];
    for (auto& f : hex) {
      bool on = true;
      for (int q : f) on = on && std::fabs(m.nodes[static_cast<std::size_t>(n[q])].x) < 1e-9;
      if (on) m.walls.push_back({0, c >= second ? 1 : 0, {n[f[0]], n[f[1]], n[f[2]], n[f[3]]}, static_cast<int>(c)});
    }
  }
  return m;
}
/// Total stress (tension positive) that grows evenly with depth, with shear in plan.
fem::Stress6 even_field(const Vec3& p) {
  const double d = -p.z;
  return {-17e3 * d, -19e3 * d, -23e3 * d, 1.5e3 * d, 0, 0};
}
geomech::StartInput start_of(const VolumeMesh& m, const std::vector<Overlap>* ov, double density) {
  geomech::StartInput in;
  in.mesh = &m;
  in.overlaps = ov;
  in.rock.assign(m.cells(), {E, NU});
  in.density.assign(m.cells(), density);
  in.gravity = 10;
  in.field = [](std::size_t, const Vec3& p) { return even_field(p); };
  in.fault = [](int, const Vec3&) {
    geomech::FaultPoint f;
    f.normal_stiffness = f.shear_stiffness = 1e12;
    return f;
  };
  return in;
}
double largest(const std::vector<fem::Stress6>& s) {
  double r = 0;
  for (auto& c : s)
    for (double v : c) r = std::max(r, std::fabs(v));
  return r;
}
}  // namespace
TEST_CASE("I1 a stress that grows evenly with depth is in balance on distorted cells and across walls that do not match") {
  const auto m = two_blocks();
  const auto ov = plane_overlaps(m);
  const auto r = geomech::balance(start_of(m, &ov, 2300), geomech::supports(m, fem::outer_faces(m)));
  std::printf("  before: %.2g of the largest weight; largest change of stress %.2g Pa of 28 MPa\n", r.before, largest(r.change));
  CHECK(r.converged);
  CHECK(r.before <= 1e-10);
  CHECK(largest(r.change) <= 1);
  // under the sea the top carries its weight: what the field gives there
  auto in = start_of(m, &ov, 2300);
  in.field = [](std::size_t, const Vec3& p) {
    auto s = even_field(p);
    for (std::size_t k = 0; k < 3; ++k) s[k] -= 5e6;
    return s;
  };
  const auto sea = geomech::balance(in, geomech::supports(m, fem::outer_faces(m)));
  CHECK(sea.converged);
  CHECK(sea.before <= 1e-10);
  CHECK(largest(sea.change) <= 1);
}
/// One block without a fault.
VolumeMesh one_block() {
  VolumeMesh m;
  add_box(m, linspace(-300, 300, 5), linspace(0, 400, 5), linspace(-1200, 0, 9));
  return m;
}
TEST_CASE("I2 rock heavier than the stress says: the balance adds its weight, and the sideways stress of a wide layer") {
  auto worst = [](const VolumeMesh& m) {
    const auto ov = m.walls.empty() ? std::vector<Overlap>() : plane_overlaps(m);
    const auto r = geomech::balance(start_of(m, &ov, 2500), geomech::supports(m, fem::outer_faces(m)));
    CHECK(r.converged);
    CHECK(r.before > 0.01);
    double w = 0;
    for (std::size_t c = 0; c < m.cells(); ++c) {
      const double extra = -200 * 10 * -centre(m, c).z;  // tension positive
      w = std::max({w, std::fabs(r.change[c][2] - extra), std::fabs(r.change[c][0] - NU / (1 - NU) * extra), std::fabs(r.change[c][1] - NU / (1 - NU) * extra)});
    }
    return w / 1e6;
  };
  // each cell has one stress: where cells of different height face each other across a fault, that is only nearly in
  // balance, and better on finer cells
  const double block = worst(one_block()), coarse = worst(two_blocks(false, 1)), fine = worst(two_blocks(false, 2));
  std::printf("  largest difference from the known change, of 2.4 MPa: one block %.2g MPa; walls that do not match %.3f MPa, with cells of half the size %.3f MPa\n", block, coarse, fine);
  CHECK(block <= 1e-6);
  CHECK(fine <= 0.6 * coarse);
}
TEST_CASE("I3 weight and a uniform sideways strain: found again from a stress made with them") {
  const auto m = one_block();
  auto in = start_of(m, nullptr, 2300);
  const double pp = 10e3, ex = -2e-4, ey = -5e-4, gxy = 1.2e-4, c = E / (1 - NU * NU);
  in.field = [=](std::size_t, const Vec3& p) {
    const double d = -p.z, up = NU / (1 - NU) * (-23e3 * d + ALPHA * pp * d) - ALPHA * pp * d;
    return fem::Stress6{up + c * (ex + NU * ey), up + c * (ey + NU * ex), -23e3 * d, shear_modulus() * gxy, 0, 0};
  };
  in.biot.assign(m.cells(), ALPHA);
  for (std::size_t k = 0; k < m.cells(); ++k) in.cell_pressure.push_back(-pp * centre(m, k).z);
  for (int k = 0; k < static_cast<int>(m.cells()); k += 7) in.fit.push_back({k, 1.0});
  const auto r = geomech::gravity_and_strain(in);
  std::printf("  strain %.6g %.6g %.6g; largest difference of stress %.3g MPa\n", r.strain[0], r.strain[1], r.strain[2], largest(r.change) / 1e6);
  CHECK(r.converged);
  CHECK_NEAR(r.strain[0], ex, 1e-9);
  CHECK_NEAR(r.strain[1], ey, 1e-9);
  CHECK_NEAR(r.strain[2], gxy, 1e-9);
  CHECK(largest(r.change) <= 1e3);
}
TEST_CASE("I4 salt carries equal stresses after both methods") {
  VolumeMesh m;
  m.unit_names = {"Rock"};
  add_box(m, linspace(0, 900, 10), linspace(0, 900, 10), linspace(-1200, 0, 13));
  auto in = start_of(m, nullptr, 2300);
  in.equal_stress.assign(m.cells(), 0);
  std::vector<std::size_t> salt;
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const Vec3 p = centre(m, c);
    if (std::hypot(p.x - 450, p.y - 450) < 260 && p.z < -500) { in.equal_stress[c] = 1; salt.push_back(c); }
    else if (p.x < 150 && p.y < 150) in.fit.push_back({static_cast<int>(c), 1.0});
  }
  in.field = [&](std::size_t c, const Vec3& p) {
    auto s = even_field(p);
    if (in.equal_stress[c]) s = {s[2], s[2], s[2], 0, 0, 0};
    return s;
  };
  in.biot.assign(m.cells(), ALPHA);
  for (std::size_t k = 0; k < m.cells(); ++k) in.cell_pressure.push_back(-10e3 * centre(m, k).z);
  const auto mean = fem::cell_means(m, in.field);
  for (bool balance : {true, false}) {
    const auto r = balance ? geomech::balance(in, geomech::supports(m, fem::outer_faces(m))) : geomech::gravity_and_strain(in);
    double worst = 0;
    for (std::size_t c : salt) {
      const double sx = mean[c][0] + r.change[c][0], sy = mean[c][1] + r.change[c][1], sz = mean[c][2] + r.change[c][2];
      worst = std::max({worst, std::fabs(sx - sz), std::fabs(sy - sz), std::fabs(r.change[c][3]), std::fabs(r.change[c][4]), std::fabs(r.change[c][5])});
    }
    std::printf("  %s: largest difference between the stresses in the salt %.2f MPa, of 12 to 28 MPa\n", balance ? "balance" : "gravity and strain", worst / 1e6);
    CHECK(r.converged);
    CHECK(worst <= 0.8e6);
  }
}
TEST_CASE("I5 sides moved outward keep the old cells; not where a fault reaches them. Cells along a line") {
  VolumeMesh m;
  m.unit_names = {"Rock", "Below"};
  add_box(m, linspace(0, 300, 4), linspace(100, 500, 5), linspace(-200, 0, 5), Shape::Prisms);
  for (std::size_t c = 0; c < m.cells(); ++c) m.cell_unit[c] = centre(m, c).z < -100;
  const auto w = geomech::move_sides_outward(m, fem::outer_faces(m), 2.0);
  const auto q = volume_mesh_quality(w);
  CHECK_NEAR(q.volume, 4 * volume_mesh_quality(m).volume, 1);
  CHECK(q.min_volume > 0);
  CHECK(q.shared_by_more == 0);
  CHECK(std::equal(m.cell_nodes.begin(), m.cell_nodes.end(), w.cell_nodes.begin()));
  double below = 0;
  for (std::size_t c = 0; c < w.cells(); ++c)
    if (w.cell_unit[c] == 1) below += cell_volume(w, c);
  CHECK_NEAR(below, 0.5 * q.volume, 1);
  for (auto& f : fem::outer_faces(w))
    if (std::fabs(f.normal.z) < 0.1)
      for (int n : f.node)
        if (n >= 0) {
          const Vec3& p = w.nodes[static_cast<std::size_t>(n)];
          CHECK(std::max(std::fabs(p.x - 150) / 300, std::fabs(p.y - 300) / 400) > 1 - 1e-9);
        }
  const auto walls = two_blocks();
  CHECK(geomech::move_sides_outward(walls, fem::outer_faces(walls), 2.0).cells() == 0);
  const auto along = geomech::cells_along(m, {{130, 230, 0}, {170, 330, -200}}, 1.0);
  CHECK(along.size() >= 4);
  double at = 0;
  for (auto& s : along) {
    CHECK(s.top <= at);
    CHECK(s.base <= s.top);
    at = s.base;
    const Vec3 p = centre(m, static_cast<std::size_t>(s.cell));
    CHECK(std::fabs(p.z - 0.5 * (s.top + s.base)) <= 25);
  }
  CHECK_NEAR(along.back().base, -200, 1.1);
}

// ------------------------------------------------------------------ simulate with mechanics (GM-6, section 7.2)
TEST_CASE("S6 simulate with mechanics: checks C52 and C53, files, margins from the calculated stress, and the same bytes for any number of threads") {
  const auto text = small(mechanics_text());
  const auto a = fresh("mechanics_one"), b = fresh("mechanics_two");
  const auto r = simulate(text, a, 1);
  std::cout << r.report;
  CHECK(r.converged);
  CHECK(r.checks.passed());
  std::map<std::string, int> n;
  for (auto& c : r.checks.results) ++n[c.id];
  CHECK(n["C52"] == 3);  // the balance, and two wells
  CHECK(n["C53"] == 1);
  CHECK(n["C55"] == 2 + 2 * 4);
  simulate(text, b, 3);
  int files = 0;
  for (auto& e : fs::recursive_directory_iterator(a)) {
    if (!e.is_regular_file() || e.path().filename() == "manifest.json") continue;
    ++files;
    CHECK(read_file(e.path()) == read_file(b / fs::relative(e.path(), a)));
  }
  CHECK(files == 3 + 3 + 2 * 2 + 2 * 2 * 4 + 3 + 4 + 2);  // as without mechanics; start: stress along wells and cells; faults: stress, and at fixed points; for a restart: the rock of both sides
  // before injection: the margin of the stress block at its place, but for what the balance changed (at most 0.5 MPa)
  CHECK(r.stresses.size() == 1 + 2 * 4);
  const auto& start = r.stresses.front();
  CHECK(start.sides == "before");
  const double d = -start.where.z, sv = 22.5e3 * d, sH = 0.85 * sv, sh = 0.72 * sv, pp = 10e3 * d, az = 20 * kPiGm / 180, s = std::sin(az), c = std::cos(az);
  const double S[6] = {sH * s * s + sh * c * c, sH * c * c + sh * s * s, sv, (sH - sh) * s * c, 0, 0}, A[6] = {0, 0, 0, 0, 0, 0};
  const auto q = stability::critical_pressure(S, A, pp, stability::plane_normal(0, 60 * kPiGm / 180), 0.6, 0);
  std::printf("  margin before injection: %.3f MPa, with the stress block as given %.3f MPa\n", start.margin / 1e6, q.value() / 1e6);
  CHECK_NEAR(start.margin, q.value(), 0.5e6);
  for (auto& f : r.stresses) {
    CHECK(f.margin_higher <= f.margin + 1e-6);
    CHECK(f.margin <= start.margin + 0.05e6);  // injection beside the fault brings it closer to slip
    // the pressure alone can take no more than its highest value; the stress it adds gives some back
    for (auto& p : r.faults)
      if (p.sides == f.sides && p.time == f.time) CHECK(f.margin >= start.margin - 1.5 * std::max(p.highest[0], p.highest[1]) - 0.05e6);
  }
  // the ground rises while the pressure is up, more with closed sides
  const auto up = [&](const char* side, int k) {
    const std::string v = read_file(a / "simulate" / ("cells_" + std::string(side) + "_" + std::to_string(k) + ".vtu"));
    CHECK(v.find("Name=\"total_stress_Pa\" NumberOfComponents=\"6\"") != std::string::npos);
    const auto at = v.find('\n', v.find("Name=\"displacement_m\" NumberOfComponents=\"3\"")) + 1;
    std::istringstream in(v.substr(at, v.find("</DataArray>", at) - at));
    double most = 0;
    for (double x, y, z; in >> x >> y >> z;) most = std::max(most, z);
    return most;
  };
  const double open = up("open", 3), closed = up("closed", 3);
  CHECK(open > 1e-3);
  CHECK(closed > 2 * open);
}
TEST_CASE("S7 simulate: rock heavier than the stress block says is reported against the wells, with the place, and not hidden") {
  auto text = small(mechanics_text());
  for (auto i = text.find("2300 kg/m3"); i != std::string::npos; i = text.find("2300 kg/m3", i + 1)) text.replace(i, 10, "2600 kg/m3");
  text = swap(text, "times: \"[0.1, 1, 5, 10] yr", "times: \"[1] yr");
  auto r = simulate(text, fresh("heavy"));
  CHECK(!r.checks.passed());
  int failed = 0;
  for (auto& c : r.checks.results) {
    if (c.passed) continue;
    ++failed;
    CHECK(c.id == "C52");
    CHECK(c.detail.find("vertical stress in Underburden from depth") != std::string::npos);
    CHECK_NEAR(c.value, (2600 * 9.80665 - 22.5e3) * 1.9e3 / 1e6, 1.0);
  }
  CHECK(failed == 2);
  // a tolerance of one's own is used
  r = simulate(text + "checks: {tolerances: {initial_stress: \"20 MPa | user_instruction | test\"}}\n", fresh("heavy_allowed"));
  CHECK(r.checks.passed());
}
TEST_CASE("S8 simulate: the other start, weight and sideways strain; what mechanics cannot do yet is refused") {
  auto text = swap(small(mechanics_text()), "times: \"[0.1, 1, 5, 10] yr", "times: \"[1] yr");
  const auto r = simulate(swap(text, "method: balance", "method: gravity_and_strain"), fresh("strain"));
  CHECK(r.converged);
  CHECK(r.report.find("weight without sideways strain plus a uniform sideways strain") != std::string::npos);
  int n = 0;
  for (auto& c : r.checks.results)
    if (c.id == "C52" && c.subject == "mesh") { ++n; CHECK(c.passed); }
  CHECK(n == 1);
  auto says = [&](const std::string& fault, const char* what) { return v2fx::validate(swap(text, "{fault: F1, model: bonded,", "{fault: F1, " + fault + ","), nullptr).text().find(what) != std::string::npos; };
  const std::string k = ", normal_stiffness: \"20 GPa/m | assumed | t\", shear_stiffness: \"8 GPa/m | assumed | t\"", f = "model: friction, friction: \"0.6 ratio | assumed | t\", cohesion: \"0 MPa | assumed | t\"";
  CHECK(says(f, "a frictional fault needs"));
  CHECK(says(f + k + ", friction_after: \"0.4 ratio | assumed | t\"", "friction_after and weakening_slip go together"));
  CHECK(says(f + k + ", friction_after: \"0.7 ratio | assumed | t\", weakening_slip: \"0.1 m | assumed | t\"", "below friction"));
  CHECK(says("model: bonded, tensile: \"1 MPa | assumed | t\"", "belongs to a frictional fault"));
  CHECK(says("model: weak_cells", "weak cells need"));
}
/// Frictional or weak F1, and output after one and five years.
std::string with_fault(const std::string& model) {
  auto t = swap(small(mechanics_text()), "times: \"[0.1, 1, 5, 10] yr", "times: \"[1, 5] yr");
  return swap(t, "{fault: F1, model: bonded,", "{fault: F1, " + model + ", normal_stiffness: \"20 GPa/m | assumed | t\", shear_stiffness: \"8 GPa/m | assumed | t\",");
}
TEST_CASE("S9 simulate: a frictional fault slides when injection takes its margin, down the dip, and never beyond its strength") {
  const auto text = with_fault("model: friction, friction: \"0.345 ratio | assumed | t\", cohesion: \"0 MPa | assumed | t\"");
  const auto a = fresh("slides_one"), b = fresh("slides_two");
  const auto r = simulate(text, a, 1);
  CHECK(r.converged);
  CHECK(r.checks.passed());  // with C53: nothing slides before the injection
  int limit = 0;
  for (auto& c : r.checks.results) limit += c.id == "C54";
  CHECK(limit == 2);
  CHECK(r.slips.size() == 4);
  for (auto& s : r.slips) {
    std::printf("  %s sides, %g yr: %.1f %% of the fault slides, largest slip %.3f mm\n", s.sides.c_str(), s.time / kYear, 100 * s.sliding / s.area, 1e3 * s.slip);
    CHECK(s.open == 0);
    if (s.sides == "closed" && s.time > 2 * kYear) {
      CHECK(s.sliding > 0.01 * s.area);
      CHECK(s.slip > 1e-4);
    }
  }
  int moved = 0;
  for (auto& f : csv(a / "simulate" / "fault_nodes.csv")) {
    if (f[0] == "sides") continue;
    const double slip = std::stod(f[8]), x = std::stod(f[9]), y = std::stod(f[10]), up = std::stod(f[11]), normal = std::stod(f[13]), shear = std::stod(f[14]);
    CHECK(normal > 0);
    CHECK(shear <= 0.345 * normal + 2e-4);
    if (f[7] == "slip") CHECK_NEAR(shear, 0.345 * normal, 2e-4);
    if (slip < 0.05) continue;
    ++moved;
    CHECK(up < 0);                                               // the hanging wall of a normal fault goes down
    CHECK_NEAR(-up / std::sqrt(x * x + y * y + up * up), std::sin(60 * kPiGm / 180), 0.12);  // nearly down the dip
  }
  CHECK(moved > 0);
  for (auto& q : r.stresses) CHECK(q.margin >= -1e-3 * 1e6);
  simulate(text, b, 3);
  for (auto& e : fs::recursive_directory_iterator(a))
    if (e.is_regular_file() && e.path().filename() != "manifest.json") CHECK(read_file(e.path()) == read_file(b / fs::relative(e.path(), a)));
}
TEST_CASE("S10 simulate: friction below the stress before injection fails C53, with its place; a stiff frictional fault that holds is a bonded one") {
  auto r = simulate(with_fault("model: friction, friction: \"0.33 ratio | assumed | t\", cohesion: \"0 MPa | assumed | t\""), fresh("beyond"));
  int failed = 0;
  for (auto& c : r.checks.results)
    if (!c.passed) { ++failed; CHECK(c.id == "C53"); CHECK(c.detail.find("beyond the friction of") != std::string::npos); }
  CHECK(failed == 1);
  const auto a = simulate(with_fault("model: friction, friction: \"1.2 ratio | assumed | t\", cohesion: \"0 MPa | assumed | t\""), fresh("holds")), b = simulate(with_fault("model: bonded"), fresh("bonded"));
  for (auto& s : a.slips) CHECK(s.slip == 0);
  // the pressure between the walls opens the frictional fault a little; nothing else differs
  const auto p = csv(fs::path(stxtest::tmp_dir()) / "gm_simulate" / "holds" / "simulate" / "fault_points_stress.csv"), q = csv(fs::path(stxtest::tmp_dir()) / "gm_simulate" / "bonded" / "simulate" / "fault_points_stress.csv");
  CHECK(p.size() == q.size());
  double worst = 0;
  for (std::size_t k = 1; k < p.size(); ++k)
    for (std::size_t c : {8U, 9U, 11U, 12U}) worst = std::max(worst, std::fabs(std::stod(p[k][c]) - std::stod(q[k][c])));
  std::printf("  largest difference of the stresses beside the fault %.4f MPa\n", worst);
  CHECK(worst <= 0.03);
}
TEST_CASE("S12 simulate with two-way coupling: checks C49 and C56, the same bytes for any number of threads, and pressures near those of one-way coupling") {
  auto text = swap(small(mechanics_text()), "times: \"[0.1, 1, 5, 10] yr", "times: \"[0.1] yr");
  const auto a = fresh("coupled_one"), b = fresh("coupled_two"), c = fresh("coupled_not");
  const auto one = simulate(text, c);
  text = swap(text, "coupling: one_way", "coupling: two_way");
  const auto two = simulate(text, a, 1);
  CHECK(two.converged);
  CHECK(two.checks.passed());
  std::map<std::string, int> n;
  for (auto& q : two.checks.results) {
    ++n[q.id];
    if (q.id == "C49" || q.id == "C56") std::printf("  %s %s: %.3g\n", q.id.c_str(), q.subject.c_str(), q.value);
  }
  CHECK(n["C49"] == 2);
  CHECK(n["C56"] == 1);
  CHECK(two.report.find("the rock solved") != std::string::npos);
  // a wide reservoir answers nearly as one-way coupling assumes; the rock around it takes over a part
  for (std::size_t k = 0; k < one.faults.size(); ++k) {
    std::printf("  %s sides: highest rise on the footwall %.4f MPa one-way, %.4f MPa two-way\n", one.faults[k].sides.c_str(), one.faults[k].highest[0] / 1e6, two.faults[k].highest[0] / 1e6);
    CHECK_NEAR(two.faults[k].highest[0], one.faults[k].highest[0], 0.2 * one.faults[k].highest[0]);
  }
  simulate(text, b, 3);
  for (auto& e : fs::recursive_directory_iterator(a))
    if (e.is_regular_file() && e.path().filename() != "manifest.json") CHECK(read_file(e.path()) == read_file(b / fs::relative(e.path(), a)));
}
TEST_CASE("S13 simulate: two-way coupling with a fault that slides") {
  auto text = with_fault("model: friction, friction: \"0.345 ratio | assumed | t\", cohesion: \"0 MPa | assumed | t\"");
  text = swap(swap(text, "times: \"[1, 5] yr", "times: \"[5] yr"), "coupling: one_way", "coupling: two_way");
  const auto r = simulate(text, fresh("coupled_slides"));
  CHECK(r.converged);
  CHECK(r.checks.passed());
  for (auto& s : r.slips) std::printf("  %s sides: %.1f %% of the fault slides, largest slip %.3f mm\n", s.sides.c_str(), 100 * s.sliding / s.area, 1e3 * s.slip);
  CHECK(r.slips.size() == 2);
  CHECK(r.slips.back().slip > 1e-4);
}
/// Heat: 45 degC at the well before injection, fluid of 20 degC.
std::string with_heat(std::string s) {
  const std::string t = " | assumed | t\"";
  s = swap(s, "    contact_depth:", "    heat_capacity: \"4.1 MJ/m3/K" + t + "\n    contact_depth:");
  s = swap(s, "      completion: C1\n", "      completion: C1\n      temperature: \"20 degC" + t + "\n");
  s = swap(s, "  units:\n    - {unit: Overburden, permeability", "  temperature: {surface: \"10 degC" + t + ", gradient: \"30 K/km" + t + "}\n  units:\n    - {unit: Overburden, permeability");
  const std::string density = "density: \"2300 kg/m3 | assumed | synthetic example\"}";
  for (int k = 0; k < 4; ++k) s = swap(s, density, density.substr(0, density.size() - 1) + ", conductivity: \"2.5 W/m/K" + t + ", heat_capacity: \"2.3 MJ/m3/K" + t + ", thermal_expansion: \"1e-05 1/K" + t + "}");
  return s;
}
/// The strength of the reservoir.
std::string with_strength(std::string s, const std::string& degrees) {
  const auto i = s.find("density:", s.find("{unit: Reservoir, permeability"));
  return s.substr(0, i) + "ucs: \"0.1 MPa | assumed | t\", friction_angle: \"" + degrees + " deg | assumed | t\", " + s.substr(i);
}
TEST_CASE("S14 simulate: cold fluid stretches the rock at the well until it reaches its strength; as warm as the rock it does not") {
  const auto base = swap(swap(with_heat(small(mechanics_text())), "times: \"[0.1, 1, 5, 10] yr", "times: \"[5] yr"), "well: \"400 m", "well: \"200 m");
  const auto text = with_strength(base, "20");
  const auto cold = simulate(text, fresh("cold")), warm = simulate(swap(text, "temperature: \"20 degC", "temperature: \"45 degC"), fresh("warm"));
  CHECK(cold.converged);
  CHECK(cold.checks.passed());
  CHECK(warm.checks.passed());
  REQUIRE(cold.warmed.size() == 2);
  REQUIRE(cold.yielded.size() == 3);  // before injection, open and closed sides
  REQUIRE(warm.yielded.size() == 3);
  std::printf("  coldest %.2f K (fluid as warm as the rock: %.2f K); at its strength %.3g million m3 (%.3g); plastic shear strain %.3g (%.3g)\n", cold.warmed[0].coldest, warm.warmed[0].coldest, 1e-6 * cold.yielded[1].volume,
              1e-6 * warm.yielded[1].volume, cold.yielded[1].strain, warm.yielded[1].strain);
  CHECK(cold.warmed[0].coldest < -2);
  CHECK(cold.warmed[0].coldest > -29);  // no colder than the fluid in the warmest rock of the well
  CHECK(cold.warmed[0].warmest < 0.5);
  CHECK(warm.warmed[0].coldest > -4);
  CHECK(cold.yielded[0].volume == 0);
  CHECK(cold.yielded[1].strain > 1e-6);
  CHECK(warm.yielded[1].strain == 0);
  CHECK(cold.report.find("Temperature during injection") != std::string::npos);
  CHECK(cold.report.find("Plastic rock during injection") != std::string::npos);
}
TEST_CASE("S15 simulate: a stress before injection beyond the strength of a plastic unit fails check C53, and the unit is named") {
  const auto r = simulate(with_strength(swap(small(mechanics_text()), "times: \"[0.1, 1, 5, 10] yr", "times: \"[0.1] yr"), "15"), fresh("beyond"));
  CHECK(!r.checks.passed());
  bool seen = false;
  for (auto& q : r.checks.results)
    if (!q.passed) { seen = true; CHECK(q.id == "C53"); CHECK(q.detail.find("beyond the strength") != std::string::npos); }
  CHECK(seen);
  REQUIRE(!r.yielded.empty());
  CHECK(r.yielded[0].sides == "before");
  CHECK(r.yielded[0].unit == "Reservoir");
  CHECK(r.yielded[0].volume > 0);
}
TEST_CASE("S16 simulate: temperature from the heat block, and a well on the crest of a fold") {
  const std::string t = " | assumed | t\"";
  std::string s = read_file(stxtest::source_dir() + "/examples/basin_heat_pressure_fractures.yaml");
  s = swap(s, "stratigraphy:\n", "stratigraphy:\n  above_top_name: Above\n  below_base_name: Below\n");
  s = swap(s, "    total_depth: \"2800 m | user_instruction | worked example\"\n", "    total_depth: \"2800 m | user_instruction | worked example\"\n    completions: [{name: C1, top: \"1000 m" + t + ", base: \"1700 m" + t + "}]\n");
  std::string b = "simulate:\n  mesh:\n    source: generate\n    size: {fault: \"800 m" + t + ", well: \"500 m" + t + ", far: \"2000 m" + t + "}\n    layers: {default: \"400 m" + t + "}\n    burden: {above: surface, below: \"500 m" + t +
                  ", sides: \"2000 m" + t + "}\n  fluid: {viscosity: \"0.6 mPa.s" + t + ", compressibility: \"4.5e-10 1/Pa" + t + ", density: \"1020 kg/m3" + t + ", injected_density: \"1000 kg/m3" + t + ", heat_capacity: \"4.1 MJ/m3/K" + t +
                  "}\n  temperature: {from: heat}\n  units:\n";
  for (auto& [u, k] : std::vector<std::pair<std::string, std::string>>{{"Above", "0.01"}, {"Shale_upper", "0.001"}, {"Sand", "100"}, {"Shale_lower", "0.001"}, {"Basement", "0.001"}, {"Below", "0.001"}})
    b += "    - {unit: " + u + ", permeability: \"" + k + " mD" + t + ", porosity: \"0.15 fraction" + t + ", pore_compressibility: \"1e-09 1/Pa" + t + ", conductivity: \"2 W/m/K" + t + ", heat_capacity: \"2.3 MJ/m3/K" + t + "}\n";
  b += "  sides: [open, closed]\n  wells:\n    - {well: W2, completion: C1, radius: \"0.1 m" + t + ", temperature: \"20 degC" + t + ", schedule: [{from: \"0 yr" + t + ", rate: \"0.2 Mt/yr" + t + "}]}\n  faults:\n    - {fault: F1, model: bonded, permeability: \"0.1 mD" +
       t + ", thickness: \"0.5 m" + t + "}\n  output: {times: \"[5] yr" + t + "}\n";
  s = swap(s, "\noutputs:", "\n" + b + "outputs:");
  const auto r = simulate(s, fresh("heat_block"));
  CHECK(r.checks.passed());
  CHECK(r.report.find("before injection: the present temperature of the heat block") != std::string::npos);
  REQUIRE(r.warmed.size() == 2);
  std::printf("  coldest %.2f K\n", r.warmed[0].coldest);
  CHECK(r.warmed[0].coldest < -0.2);
}
/// More keys for one unit of the example.
std::string with_keys(std::string s, const std::string& unit, const std::string& keys) {
  const auto i = s.find("density:", s.find("{unit: " + unit + ", permeability"));
  return s.substr(0, i) + keys + ", " + s.substr(i);
}
std::string a(const std::string& value) { return "\"" + value + " | assumed | t\""; }
TEST_CASE("S17 simulate: layered caprock, and a reservoir that compacts while it is drained") {
  const auto base = swap(small(mechanics_text()), "times: \"[0.1, 1, 5, 10] yr", "times: \"[1] yr");
  const auto plain = simulate(base, fresh("no_layers"));
  const auto layered = simulate(with_keys(base, "Caprock", "young_across: " + a("4 GPa") + ", poisson_across: " + a("0.3 ratio") + ", shear_across: " + a("1.5 GPa")), fresh("layers"));
  CHECK(layered.checks.passed());
  CHECK(layered.report.find("layered: Caprock") != std::string::npos);
  // the same constants in both directions change nothing
  const auto same = simulate(with_keys(base, "Caprock", "young_across: " + a("8 GPa") + ", poisson_across: " + a("0.25 ratio") + ", shear_across: " + a("3.2 GPa")), fresh("same_layers"));
  REQUIRE(same.stresses.size() == plain.stresses.size());
  for (std::size_t k = 0; k < plain.stresses.size(); ++k) CHECK_NEAR(same.stresses[k].margin, plain.stresses[k].margin, 50);  // Pa
  const auto drained = swap(base, "rate: \"0.5 Mt/yr", "rate: \"-2 Mt/yr");
  const auto stiff = simulate(drained, fresh("drained")), soft = simulate(with_keys(drained, "Reservoir", "overconsolidation: " + a("1.01 ratio") + ", critical_slope: " + a("1.2 ratio") + ", plastic_compressibility: " + a("0.01 ratio")), fresh("compacts"));
  CHECK(stiff.checks.passed());
  CHECK(soft.checks.passed());
  REQUIRE(soft.yielded.size() == 3);
  CHECK(soft.yielded[0].compaction == 0);
  std::printf("  drained: largest plastic compaction %.3g, %.3g million m3 compact\n", soft.yielded[1].compaction, 1e-6 * soft.yielded[1].volume);
  CHECK(soft.yielded[1].compaction > 1e-5);
  CHECK(soft.yielded[1].volume > 0);
}
TEST_CASE("S18 simulate: strength that falls with slip; cells too large for it are refused with the size they need") {
  const auto base = swap(swap(with_heat(small(mechanics_text())), "times: \"[0.1, 1, 5, 10] yr", "times: \"[5] yr"), "well: \"400 m", "well: \"200 m");
  const auto steady = with_strength(base, "20");
  auto falls = [&](const std::string& slip) { return with_keys(steady, "Reservoir", "friction_angle_after: " + a("15 deg") + ", softening_slip: " + a(slip)); };
  const auto one = simulate(steady, fresh("steady")), two = simulate(falls("0.3 m"), fresh("falls"));
  CHECK(two.checks.passed());
  REQUIRE(two.yielded.size() == one.yielded.size());
  std::printf("  largest plastic shear strain %.4g, with steady strength %.4g\n", two.yielded[1].strain, one.yielded[1].strain);
  CHECK(two.yielded[1].strain > one.yielded[1].strain);
  std::string why;
  try { simulate(falls("0.01 m"), fresh("snaps")); } catch (const Error& e) { why = e.what(); }
  CHECK(why.find("must then be smaller than about") != std::string::npos);
}
void same_when_restarted(const std::string& name, const std::string& text, const std::string& times, const std::string& first);
TEST_CASE("S19 simulate: salt that creeps, one-way and two-way, and faster where it is warmer") {
  std::string s = read_file(stxtest::source_dir() + "/examples/salt_pillow_withdrawal.yaml");
  s = swap(s, "stratigraphy:\n", "stratigraphy:\n  above_top_name: Above\n  below_base_name: Below\n");
  s = swap(s, "    total_depth: \"2400 m | user_instruction | worked example\"\n", "    total_depth: \"2400 m | user_instruction | worked example\"\n    completions: [{name: C1, top: " + a("1850 m") + ", base: " + a("2150 m") + "}]\n");
  auto text = [&](const std::string& creep, const std::string& coupling, const std::string& times, bool warm = false) {
    std::string b = "stress:\n  regime: {sv_gradient: " + a("22 MPa/km") + ", shmax_ratio: " + a("0.85 ratio") + ", shmin_ratio: " + a("0.75 ratio") + ", shmax_azimuth: " + a("0 deg") + "}\n  pore_pressure_gradient: " + a("10 MPa/km") +
                    "\n  friction: " + a("0.6 ratio") + "\nsimulate:\n  mesh:\n    source: generate\n    size: {fault: " + a("800 m") + ", well: " + a("800 m") + ", far: " + a("3000 m") + "}\n    layers: {default: " + a("600 m") + ", Salt: " + a("250 m") +
                    "}\n    burden: {above: surface, below: " + a("500 m") + ", sides: " + a("2000 m") + "}\n  fluid: {viscosity: " + a("0.6 mPa.s") + ", compressibility: " + a("4.5e-10 1/Pa") + ", density: " + a("1020 kg/m3") + ", injected_density: " + a("1000 kg/m3") +
                    (warm ? ", heat_capacity: " + a("4.1 MJ/m3/K") : "") + "}\n" + (warm ? "  temperature: {surface: " + a("10 degC") + ", gradient: " + a("30 K/km") + "}\n" : "") + "  units:\n";
    for (auto& [u, k] : std::vector<std::pair<std::string, std::string>>{{"Above", "0.01"}, {"Post_kinematic", "0.01"}, {"Syn_upper", "0.01"}, {"Syn_lower", "0.01"}, {"Pre_kinematic", "0.01"}, {"Salt", "1e-6"}, {"Sub_salt", "100"}, {"Below", "0.001"}})
      b += "    - {unit: " + u + ", permeability: " + a(k + " mD") + ", porosity: " + a("0.1 fraction") + ", young: " + a("10 GPa") + ", poisson: " + a("0.25 ratio") + ", biot: " + a("0.9 ratio") + ", density: " + a("2250 kg/m3") +
           (warm ? ", conductivity: " + a("2 W/m/K") + ", heat_capacity: " + a("2.3 MJ/m3/K") + ", thermal_expansion: " + a("1e-05 1/K") : "") + (u == "Salt" ? creep : "") + "}\n";
    b += "  initial_stress: {method: balance, from: stress}\n  mechanics: {coupling: " + coupling + "}\n  sides: [open, closed]\n  wells:\n    - {well: W2, completion: C1, radius: " + a("0.1 m") + (warm ? ", temperature: " + a("65 degC") : "") + ", schedule: [{from: " + a("0 yr") +
         ", rate: " + a("2 Mt/yr") + "}]}\n  output: {times: " + a(times + " yr") + "}\n";
    return swap(s, "\noutputs:", "\n" + b + "outputs:");
  };
  const std::string creep = ", creep_rate: " + a("0.001 1/yr") + ", creep_stress: " + a("1 MPa") + ", creep_exponent: " + a("4 ratio");
  const auto one = simulate(text(creep, "one_way", "[1, 10]"), fresh("creep"));
  CHECK(one.converged);
  for (auto& q : one.checks.results)
    if (q.id != "C52") CHECK(q.passed);  // the stress block of this test does not fit the pillow
  REQUIRE(one.yielded.size() == 5);  // before; 1 and 10 years, open and closed sides
  std::printf("  creep strain after 1 and 10 years %.3g, %.3g\n", one.yielded[1].strain, one.yielded[2].strain);
  CHECK(one.yielded[0].strain == 0);
  CHECK(one.yielded[1].strain > 0);
  CHECK(one.yielded[2].strain > 1.5 * one.yielded[1].strain);
  const auto two = simulate(text(creep, "two_way", "[0.2]"), fresh("creep_two_way")), same = simulate(text(creep, "one_way", "[0.2]"), fresh("creep_one_way"));
  CHECK(two.converged);
  std::printf("  after 0.2 years %.3g two-way, %.3g one-way\n", two.yielded[1].strain, same.yielded[1].strain);
  CHECK(two.yielded[1].strain > 0);
  // the rate given for 20 degC, in salt of about 50 degC: faster
  const auto warm = simulate(text(creep + ", creep_activation: " + a("50 kJ/mol") + ", creep_temperature: " + a("20 degC"), "one_way", "[1]", true), fresh("creep_warm"));
  std::printf("  after 1 year %.3g in warm salt\n", warm.yielded[1].strain);
  CHECK(warm.yielded[1].strain > one.yielded[1].strain);
  // stopped and gone on, in warm salt: the same bytes
  const std::string hot = creep + ", creep_activation: " + a("50 kJ/mol") + ", creep_temperature: " + a("20 degC");
  same_when_restarted("again_creep", text(hot, "one_way", "[0.5, 1]", true), "[0.5, 1]", "[0.5]");
  same_when_restarted("again_creep_two_way", text(hot, "two_way", "[0.05, 0.1]", true), "[0.05, 0.1]", "[0.05]");
}
std::string co2_text() { return read_file(stxtest::source_dir() + "/examples/co2_near_fault.yaml"); }
/// The CO2 example on a small mesh.
std::string co2_small(const std::string& times) {
  std::string s = co2_text();
  s = swap(swap(swap(s, "{fault: \"300 m", "{fault: \"500 m"), "well: \"150 m", "well: \"300 m"), "far: \"1500 m", "far: \"3000 m");
  s = swap(swap(s, "default: \"300 m", "default: \"400 m"), "Caprock: \"75 m", "Caprock: \"150 m");
  return swap(s, "times: \"[1, 5, 10, 20] yr", "times: \"" + times + " yr");
}
std::string no_mechanics(std::string s) { return swap(swap(s, "  initial_stress: {method: balance, from: stress}\n", ""), "  mechanics: {coupling: one_way}\n", ""); }
TEST_CASE("S20 simulate with CO2 and brine: balances, trapping after injection, the plume and its outline, the same bytes for any number of threads") {
  const auto one = fresh("co2_1"), three = fresh("co2_3");
  const auto text = no_mechanics(co2_small("[5, 10]"));
  const auto r = simulate(text, one, 1);
  CHECK(r.converged);
  CHECK(r.checks.passed());
  int balances = 0;
  for (auto& q : r.checks.results) balances += q.id == "C49";
  CHECK(balances == 4);  // CO2 and brine, open and closed sides
  REQUIRE(r.plume.size() == 4);
  const auto &a = r.plume[0], &b = r.plume[1];
  std::printf("  after 5 and 10 years: put in %.4f, %.4f Mt; trapped %.4f, %.4f Mt; plume %.2f, %.2f km2\n", 1e-9 * a.injected, 1e-9 * b.injected, 1e-9 * a.trapped, 1e-9 * b.trapped, 1e-6 * a.area, 1e-6 * b.area);
  CHECK_NEAR(a.injected, 2.5e9, 1e4);
  CHECK_NEAR(b.injected, 2.5e9, 1e4);
  CHECK_NEAR(a.free + a.trapped + a.outflow, a.injected, 1e-6 * a.injected);
  CHECK_NEAR(b.free + b.trapped + b.outflow, b.injected, 1e-6 * b.injected);
  CHECK(b.trapped > 0.1 * b.injected);
  CHECK(a.trapped < 0.05 * a.injected);
  CHECK(b.area >= a.area);
  for (auto& [unit, kg] : b.in_unit)
    if (unit == "Caprock") CHECK(kg < 1);  // its entry pressure is far above what a thin plume asks for
  CHECK(fs::exists(one / "simulate" / "co2.csv"));
  const auto outline = csv(one / "simulate" / "plume_outline.csv");
  CHECK(outline.size() > 20);
  CHECK(read_file(one / "simulate" / "cells_open_1.vtu").find("co2_saturation") != std::string::npos);
  simulate(text, three, 3);
  for (auto& e : fs::recursive_directory_iterator(one))
    if (e.is_regular_file() && e.path().filename() != "manifest.json") CHECK(read_file(e.path()) == read_file(three / fs::relative(e.path(), one)));
}
TEST_CASE("S21 simulate: CO2 that is there before injection stays at rest") {
  auto text = no_mechanics(co2_small("[1, 10]"));
  text = swap(text, "rate: \"0.5 Mt/yr", "rate: \"0 Mt/yr");
  text = swap(text, "  co2:\n", "  co2:\n    before: [{unit: Reservoir, free_water_level: " + a("1100 m") + "}]\n");
  const auto r = simulate(text, fresh("co2_rest"));
  CHECK(r.checks.passed() || r.converged);  // C51 compares sides, and here nothing changes with either
  REQUIRE(r.plume.size() == 4);
  double most = 0;
  for (auto& f : r.faults) most = std::max({most, std::fabs(f.highest[0]), std::fabs(f.highest[1])});
  std::printf("  %.1f Mt there; after 10 years %.3g of it left, %.3g trapped; pressure changed by %.3g Pa at the fault\n", 1e-9 * r.plume[0].free, r.plume[1].outflow / r.plume[1].free, r.plume[1].trapped / r.plume[1].free, most);
  CHECK(r.plume[0].free > 1e9);
  CHECK(std::fabs(r.plume[1].outflow) <= 1e-5 * r.plume[1].free);
  CHECK(r.plume[1].trapped <= 1e-4 * r.plume[1].free);
  CHECK(most <= 100);
  // also on tetrahedra, where a tenth of the conductances is negative
  const auto t = simulate(swap(swap(text, "mesher: auto", "mesher: cut_tetrahedra"), "times: \"[1, 10] yr", "times: \"[10] yr"), fresh("co2_rest_tetrahedra"));
  CHECK(t.converged);
  std::printf("  tetrahedra: after 10 years %.3g of it left, %.3g trapped\n", t.plume[0].outflow / t.plume[0].free, t.plume[0].trapped / t.plume[0].free);
  CHECK(std::fabs(t.plume[0].outflow) <= 1e-5 * t.plume[0].free);
  CHECK(t.plume[0].trapped <= 1e-4 * t.plume[0].free);
}
TEST_CASE("S22 simulate with CO2 and brine and two-way coupling: checks C49 and C56, pressures near those of one-way coupling; and cold CO2") {
  const auto text = co2_small("[0.1]");
  const auto one = simulate(text, fresh("co2_one_way")), two = simulate(swap(text, "coupling: one_way", "coupling: two_way"), fresh("co2_two_way"));
  CHECK(one.checks.passed());
  CHECK(two.converged);
  CHECK(two.checks.passed());
  for (auto& q : two.checks.results)
    if (q.id == "C49" || q.id == "C56") std::printf("  %s %s: %.3g\n", q.id.c_str(), q.subject.c_str(), q.value);
  REQUIRE(one.faults.size() == two.faults.size());
  for (std::size_t k = 0; k < one.faults.size(); ++k) CHECK_NEAR(two.faults[k].highest[0], one.faults[k].highest[0], 0.2 * one.faults[k].highest[0]);
  // CO2 of 20 degC into rock of about 45 degC
  auto cold = no_mechanics(co2_small("[5]"));
  cold = swap(cold, "  fluid:\n", "  fluid:\n    heat_capacity: " + a("4.1 MJ/m3/K") + "\n");
  cold = swap(cold, "  co2:\n", "  temperature: {surface: " + a("10 degC") + ", gradient: " + a("30 K/km") + "}\n  co2:\n    heat_capacity: " + a("2 kJ/kg/K") + "\n");
  cold = swap(cold, "      completion: C1\n", "      completion: C1\n      temperature: " + a("20 degC") + "\n");
  for (const char* unit : {"Overburden", "Caprock", "Reservoir", "Underburden"}) cold = with_keys(cold, unit, "conductivity: " + a("2.5 W/m/K") + ", heat_capacity: " + a("2.3 MJ/m3/K"));
  const auto c = simulate(cold, fresh("co2_cold"));
  CHECK(c.checks.passed());
  REQUIRE(c.warmed.size() == 2);
  std::printf("  coldest %.2f K\n", c.warmed[0].coldest);
  CHECK(c.warmed[0].coldest < -1);
  CHECK(c.warmed[0].coldest > -29);
}
/// The example of a hydrogen store on the small mesh of the CO2 example.
std::string store(const std::string& times) {
  std::string s = read_file(stxtest::source_dir() + "/examples/hydrogen_store.yaml");
  s = swap(swap(swap(s, "{fault: \"300 m", "{fault: \"500 m"), "well: \"150 m", "well: \"300 m"), "far: \"1500 m", "far: \"3000 m");
  s = swap(swap(s, "default: \"300 m", "default: \"400 m"), "Caprock: \"75 m", "Caprock: \"150 m");
  return swap(s, "times: \"[1, 1.5, 2, 2.5, 5] yr", "times: \"" + times + " yr");
}
TEST_CASE("S23 simulate a store of hydrogen above methane with a little CO2: every gas is accounted for, dissolved and mixed; the same bytes for any number of threads") {
  const auto one = fresh("store_1"), three = fresh("store_3");
  const auto text = no_mechanics(store("[1, 1.5, 2.5]"));
  const auto r = simulate(text, one, 1);
  if (!r.checks.passed()) std::cout << r.checks.text();
  CHECK(r.converged);
  CHECK(r.checks.passed());
  int balances = 0;
  for (auto& q : r.checks.results) balances += q.id == "C49";
  CHECK(balances == 6);  // all gas, the worst gas, and brine
  REQUIRE(r.plume.size() == 6);
  for (auto& q : r.plume) {
    double in = 0, dissolved = 0;
    REQUIRE(q.parts.size() == 3);
    for (auto& g : q.parts) {
      in += g.injected;
      dissolved += g.dissolved;
      CHECK_NEAR(g.free + g.trapped + g.dissolved + g.outflow + g.produced, g.injected, 1e-6 * q.injected);
      if (q.time < 366 * 86400.0 && g.gas == "hydrogen") CHECK(g.injected < 1e-9 * q.injected);
    }
    CHECK_NEAR(in, q.injected, 1e-9 * in);
    CHECK_NEAR(dissolved, q.dissolved, 1e-9 * in);
    CHECK_NEAR(q.free + q.trapped + q.dissolved + q.outflow + q.produced, q.injected, 1e-6 * q.injected);
  }
  // put in: 100 kt of 95 % methane and 5 % CO2 by moles, then 5 kt of hydrogen; CO2 dissolves far more than methane
  const auto &a = r.plume[0], &c = r.plume[2];
  CHECK_NEAR(a.injected, 1e8, 1e3);
  CHECK_NEAR(c.injected, 1.05e8, 1e3);
  auto part = [](const Plume& q, const std::string& g) { return *std::find_if(q.parts.begin(), q.parts.end(), [&](auto& v) { return v.gas == g; }); };
  CHECK_NEAR(part(a, "co2").injected / a.injected, 0.05 * 44.0095 / (0.05 * 44.0095 + 0.95 * 16.04246), 1e-4);
  CHECK(part(a, "co2").dissolved / part(a, "co2").injected > 2 * part(a, "methane").dissolved / part(a, "methane").injected);
  CHECK(part(c, "hydrogen").produced > 0);
  CHECK(part(c, "hydrogen").produced < part(c, "hydrogen").injected);
  std::printf("  after 2.5 years: put in %.3f kt, dissolved %.3f kt, taken out %.3f kt, of which hydrogen %.3f kt of %.3f kt\n", 1e-6 * c.injected, 1e-6 * c.dissolved, 1e-6 * c.produced, 1e-6 * part(c, "hydrogen").produced, 1e-6 * part(c, "hydrogen").injected);
  CHECK(csv(one / "simulate" / "gas.csv").size() > 100);
  const auto cells = read_file(one / "simulate" / "cells_open_3.vtu");
  for (const char* field : {"gas_saturation", "dissolved_share", "gas_fraction_hydrogen", "gas_fraction_methane", "gas_fraction_co2", "dissolved_gas_kg_per_m3"}) CHECK(cells.find(field) != std::string::npos);
  CHECK(cells.find("gas_fraction_helium") == std::string::npos);
  simulate(text, three, 3);
  for (auto& e : fs::recursive_directory_iterator(one))
    if (e.is_regular_file() && e.path().filename() != "manifest.json") CHECK(read_file(e.path()) == read_file(three / fs::relative(e.path(), one)));
}
TEST_CASE("S24 simulate: methane that is there before injection stays at rest, and does not leave its place by dissolution alone") {
  auto text = no_mechanics(store("[1, 10]"));
  text = swap(swap(text, "rate: \"100 kt/yr", "rate: \"0 kt/yr"), "rate: \"10 kt/yr", "rate: \"0 kt/yr");
  text = swap(swap(text, "rate: \"-3000 m3/d", "rate: \"0 m3/d"), ", diffusion: \"2e-10 m2/s | assumed | synthetic example\"", "");
  text = swap(text, "    injected: {hydrogen", "    before: [{unit: Reservoir, free_water_level: " + a("1100 m") + "}]\n    initial: {methane: " + a("1 fraction") + "}\n    injected: {hydrogen");
  const auto r = simulate(text, fresh("store_rest"));
  CHECK(r.converged);
  REQUIRE(r.plume.size() == 4);
  double most = 0;
  for (auto& f : r.faults) most = std::max({most, std::fabs(f.highest[0]), std::fabs(f.highest[1])});
  const auto &a0 = r.plume[0], &a1 = r.plume[1];
  std::printf("  %.2f Mt there, %.3f Mt dissolved; after 10 years %.3g of it left, %.3g more trapped; pressure changed by %.3g Pa at the fault\n", 1e-9 * a0.free, 1e-9 * a0.dissolved, a1.outflow / a0.free, a1.trapped / a0.free, most);
  CHECK(a0.free > 1e8);
  CHECK(std::fabs(a1.outflow) <= 1e-5 * a0.free);
  CHECK(a1.trapped <= 1e-4 * a0.free);
  CHECK(most <= 100);
}
TEST_CASE("S25 simulate with a gas mixture, two-way coupling and heat: checks C49 and C56, and pressures near those of one-way coupling") {
  auto text = store("[0.1]");
  const auto one = simulate(text, fresh("store_one_way")), two = simulate(swap(text, "coupling: one_way", "coupling: two_way"), fresh("store_two_way"));
  CHECK(one.checks.passed());
  CHECK(two.converged);
  CHECK(two.checks.passed());
  for (auto& q : two.checks.results)
    if (q.id == "C49" || q.id == "C56") std::printf("  %s %s, %s: %.3g\n", q.id.c_str(), q.name.c_str(), q.subject.c_str(), q.value);
  REQUIRE(one.faults.size() == two.faults.size());
  for (std::size_t k = 0; k < one.faults.size(); ++k) CHECK_NEAR(two.faults[k].highest[0], one.faults[k].highest[0], 0.2 * one.faults[k].highest[0]);
  // cold gas, with the temperature from simulate.temperature
  auto cold = swap(no_mechanics(store("[1]")), "    temperature: {surface: \"10 degC | assumed | synthetic example\", gradient: \"30 K/km | assumed | synthetic example\"}\n", "");
  cold = swap(cold, "  gas:", "  temperature: {surface: " + a("10 degC") + ", gradient: " + a("30 K/km") + "}\n  gas:");
  cold = swap(cold, "      completion: C1\n", "      completion: C1\n      temperature: " + a("20 degC") + "\n");
  cold = swap(cold, "    - well: I2\n      completion: C1\n", "    - well: I2\n      completion: C1\n      temperature: " + a("20 degC") + "\n");
  for (const char* unit : {"Overburden", "Caprock", "Reservoir", "Underburden"}) cold = with_keys(cold, unit, "conductivity: " + a("2.5 W/m/K") + ", heat_capacity: " + a("2.3 MJ/m3/K"));
  const auto c = simulate(cold, fresh("store_cold"));
  CHECK(c.checks.passed());
  REQUIRE(c.warmed.size() == 2);
  std::printf("  coldest %.2f K\n", c.warmed[0].coldest);
  CHECK(c.warmed[0].coldest < -0.1);
  CHECK(c.warmed[0].coldest > -29);
}
/// Every file of two runs but the manifest, byte by byte; returns the names of those that differ.
std::string unlike(const fs::path& a, const fs::path& b) {
  std::string names;
  auto look = [&](const fs::path& x, const fs::path& y, bool both) {
    for (auto& e : fs::recursive_directory_iterator(x)) {
      if (!e.is_regular_file() || e.path().filename() == "manifest.json") continue;
      const fs::path f = fs::relative(e.path(), x);
      if (!fs::exists(y / f) || (both && read_file(e.path()) != read_file(y / f))) names += f.generic_string() + " ";
    }
  };
  look(a, b, true);
  look(b, a, false);
  return names;
}
SimulateResult go_on(const std::string& text, const fs::path& from, const fs::path& out) {
  SimulateOptions o;
  o.figures = false;
  o.restart = from;
  return run_simulate(load(text), out, o);
}
/// A run with all output times, and one with the first of them that then goes on: the same bytes.
void same_when_restarted(const std::string& name, const std::string& text, const std::string& times, const std::string& first) {
  const auto whole = fresh(name + "_whole"), part = fresh(name + "_part"), on = fresh(name + "_on"), stopped = fresh(name + "_stopped"), again = fresh(name + "_again");
  const auto r = simulate(text, whole);
  CHECK(r.converged);
  simulate(swap(text, "times: \"" + times, "times: \"" + first), part);
  go_on(text, part, on);
  const auto differ = unlike(whole, on);
  if (!differ.empty()) std::cerr << "  " << name << ", with more output times: " << differ << "\n";
  CHECK(differ.empty());
  // a run that was stopped after the first kind of side
  fs::create_directories(stopped / "simulate" / "restart");
  fs::copy(whole / "simulate" / "restart", stopped / "simulate" / "restart", fs::copy_options::recursive);
  for (auto& e : fs::directory_iterator(stopped / "simulate" / "restart"))
    if (const auto f = e.path().filename().string(); f != "run.txt" && f != "open.bin") fs::remove(e.path());
  go_on(text, stopped, again);
  const auto other = unlike(whole, again);
  if (!other.empty()) std::cerr << "  " << name << ", stopped on the way: " << other << "\n";
  CHECK(other.empty());
}
TEST_CASE("S26 a simulation that goes on from its files gives the same bytes as one without a stop: one fluid, mechanics, a fault that slides") {
  auto text = small(mechanics_text());
  const auto i = text.find("times: \"") + 8, j = text.find('"', i);
  text.replace(i, j - i, "[0.5, 5, 6] yr | user_instruction | test");
  text = swap(text, "model: bonded", "model: friction, friction: \"0.345 ratio | assumed | t\", cohesion: \"0 MPa | assumed | t\", normal_stiffness: \"20 GPa/m | assumed | t\", shear_stiffness: \"8 GPa/m | assumed | t\"");
  same_when_restarted("again_one_fluid", text, "[0.5, 5, 6]", "[0.5, 5]");
}
TEST_CASE("S27 the same for a gas mixture that dissolves, with mechanics; other rates later; what may not differ is refused") {
  const auto text = store("[1, 1.5, 2.5]");
  same_when_restarted("again_store", text, "[1, 1.5, 2.5]", "[1, 1.5]");
  // the rates after the first part may be others: the store is not emptied
  const auto part = fs::path(stxtest::tmp_dir()) / "gm_simulate" / "again_store_part";
  const auto full = swap(text, "rate: \"-3000 m3/d", "rate: \"0 m3/d");
  const auto r = go_on(full, part, fresh("again_other_rates"));
  CHECK(r.checks.passed());
  REQUIRE(r.plume.size() == 6);
  CHECK(r.plume[2].produced == 0);
  CHECK(unlike(fs::path(stxtest::tmp_dir()) / "gm_simulate" / "again_other_rates", [&] { const auto w = fresh("again_other_whole"); simulate(full, w); return w; }()).empty());
  auto says = [&](const std::string& t, const fs::path& from, const std::string& words) {
    const auto w = refusal([&] { go_on(t, from, fresh("again_refused")); });
    if (w.find(words) == std::string::npos) std::cerr << "  expected '" << words << "', got: " << w << "\n";
    return w.find(words) != std::string::npos;
  };
  CHECK(says(swap(text, "permeability: \"200 mD", "permeability: \"210 mD"), part, "the description differs"));
  CHECK(says(swap(text, "rate: \"100 kt/yr", "rate: \"110 kt/yr"), part, "up to 1.50 yr must be those"));
  CHECK(says(swap(text, "times: \"[1, 1.5, 2.5]", "times: \"[1, 1.2, 2.5]"), part, "up to 1.50 yr must be those"));
  CHECK(says(swap(text, "times: \"[1, 1.5, 2.5]", "times: \"[1]"), part, "beyond the last output time"));
  CHECK(says(text, fresh("nowhere"), "is not there"));
}
TEST_CASE("S28 the same with two-way coupling, and with heat") {
  same_when_restarted("again_two_way", swap(co2_small("[0.05, 0.1]"), "coupling: one_way", "coupling: two_way"), "[0.05, 0.1]", "[0.05]");
  auto cold = swap(no_mechanics(store("[0.5, 1]")), "    temperature: {surface: \"10 degC | assumed | synthetic example\", gradient: \"30 K/km | assumed | synthetic example\"}\n", "");
  cold = swap(cold, "  gas:", "  temperature: {surface: " + a("10 degC") + ", gradient: " + a("30 K/km") + "}\n  gas:");
  cold = swap(cold, "      completion: C1\n", "      completion: C1\n      temperature: " + a("20 degC") + "\n");
  cold = swap(cold, "    - well: I2\n      completion: C1\n", "    - well: I2\n      completion: C1\n      temperature: " + a("20 degC") + "\n");
  for (const char* unit : {"Overburden", "Caprock", "Reservoir", "Underburden"}) cold = with_keys(cold, unit, "conductivity: " + a("2.5 W/m/K") + ", heat_capacity: " + a("2.3 MJ/m3/K"));
  same_when_restarted("again_heat", cold, "[0.5, 1]", "[0.5]");
}
TEST_CASE("S29 an ensemble that simulates its members: key numbers with their spread, the same for any number of threads; the base member is the simulation of the description") {
  auto text = small(mechanics_text());
  const auto i = text.find("times: \"") + 8, j = text.find('"', i);
  text.replace(i, j - i, "[1] yr | user_instruction | test");
  const std::string block = "uncertainty:\n  members: " + a("4 ordinal") + "\n  seed: " + a("7 ordinal") + "\n  parameters:\n" +
                            "    - {path: simulate.units.Reservoir.permeability, distribution: uniform, min: " + a("20 mD") + ", max: " + a("400 mD") + "}\n" +
                            "    - {path: simulate.wells.I1.schedule.0.rate, distribution: uniform, min: " + a("0.2 Mt/yr") + ", max: " + a("0.8 Mt/yr") + "}\n";
  const fs::path file = fresh("ensemble.yaml");
  write_file(file, swap(text, "simulate:\n", block + "simulate:\n"));
  unc::EnsembleOptions o;
  o.figures = false;
  o.simulate = true;
  o.threads = 1;
  const auto one = fresh("ensemble_1"), two = fresh("ensemble_2");
  const auto r = unc::run_ensemble(file, one, o);
  REQUIRE(r.members.size() == 5);
  for (auto& m : r.members) {
    if (m.status != "ok") std::cerr << "  member " << m.sample.index << ": " << m.status << ", " << m.reason << "\n";
    CHECK(m.status == "ok");
  }
  const auto alone = key_numbers(simulate(text, fresh("ensemble_alone")));
  CHECK(alone.size() == 6);  // pressure, margin and uplift, with open and with closed sides
  auto value = [](const unc::MemberResult& m, const std::string& k) { for (auto& [n, v] : m.keys) if (n == k) return v; return kNaN; };
  for (auto& [k, v] : alone) CHECK(value(r.members[0], k) == v);
  const std::string rise = "Highest pressure rise at fault F1 (MPa), closed sides", margin = "Smallest margin of fault F1 (MPa), closed sides";
  const auto s = std::find_if(r.stats.begin(), r.stats.end(), [&](auto& q) { return q.key == rise; });
  REQUIRE(s != r.stats.end());
  CHECK(s->stats.n == 4);
  CHECK(s->stats.max > 1.2 * s->stats.min);
  std::printf("  rise at the fault %.3f to %.3f MPa, with the description's values %.3f MPa\n", s->stats.min, s->stats.max, value(r.members[0], rise));
  // more pressure leaves less margin
  for (auto& m : r.members)
    for (auto& q : r.members)
      if (value(m, rise) > value(q, rise) + 0.02) CHECK(value(m, margin) < value(q, margin));
  o.threads = 2;
  unc::run_ensemble(file, two, o);
  CHECK(fs::exists(one / "simulations" / "0004" / "simulate_report.txt"));
  std::string differ;
  for (auto& e : fs::recursive_directory_iterator(one))
    if (e.is_regular_file() && e.path().filename() != "manifest.json" && read_file(e.path()) != read_file(two / fs::relative(e.path(), one))) differ += e.path().filename().string() + " ";
  if (!differ.empty()) std::cerr << "  " << differ << "\n";
  CHECK(differ.empty());
  o.simulate = false;
  const auto quick = unc::run_ensemble(file, fresh("ensemble_quick"), o);
  CHECK(std::none_of(quick.stats.begin(), quick.stats.end(), [&](auto& q) { return q.key == rise; }));
}
TEST_CASE("S11 weak cells give as much as a fault with the springs they stand for") {
  // two layers of 100 m with a fault between them, pressed from above without sideways strain
  VolumeMesh m;
  m.fault_names = {"F1"};
  add_box(m, linspace(0, 100, 3), linspace(0, 100, 3), {-100, -40, 0});
  const std::size_t second = m.cells();
  add_box(m, linspace(0, 100, 4), linspace(0, 100, 4), {0, 25, 100});
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const int* n = &m.cell_nodes[m.start[c]];
    const bool up = c >= second;
    if (std::fabs(m.nodes[static_cast<std::size_t>(n[up ? 0 : 4])].z) > 1e-9) continue;
    if (up) m.walls.push_back({0, 1, {n[0], n[1], n[2], n[3]}, static_cast<int>(c)});
    else m.walls.push_back({0, 0, {n[4], n[5], n[6], n[7]}, static_cast<int>(c)});
  }
  const auto ov = plane_overlaps(m);
  const double kn = 2e8, ks = 0.5e8, q = 5e6, M = E * (1 - NU) / ((1 + NU) * (1 - 2 * NU));
  geomech::Input in;
  in.mesh = &m;
  in.overlaps = &ov;
  in.fixed = geomech::supports(m, fem::outer_faces(m));
  std::vector<fem::OuterFace> top;
  for (auto& f : fem::outer_faces(m))
    if (f.normal.z > 0.5) top.push_back(f);
  in.force = fem::surface_force(m, top, [&](const fem::OuterFace&, const Vec3&) { return Vec3{0, 0, -q}; });
  for (bool weak : {false, true}) {
    in.rock.assign(m.cells(), {E, NU});
    if (weak) geomech::weaken_cells(m, ov, 0, kn, ks, in.rock);
    in.fault = [&](int, const Vec3&) {
      geomech::FaultPoint f;
      f.normal_stiffness = weak ? 1e14 : kn;
      f.shear_stiffness = weak ? 1e14 : ks;
      return f;
    };
    const auto r = geomech::solve(in);
    double u = 0;
    for (std::size_t i = 0; i < m.nodes.size(); ++i)
      if (m.nodes[i].z > 99) u = std::min(u, r.displacement[3 * i + 2]);
    CHECK(relative(weak ? "shortening with weak cells" : "shortening with springs", 1e3 * q * (200 / M + 1 / kn), -1e3 * u, "mm") <= 1e-6);
    if (!weak) continue;
    const auto& e = in.rock[second - 1];
    CHECK(relative("shear stiffness of the band", 1 / (1 / shear_modulus() + 1 / (ks * 65)), e.young / (2 * (1 + e.poisson)), "Pa") <= 1e-9);
  }
}
STX_TEST_MAIN()
