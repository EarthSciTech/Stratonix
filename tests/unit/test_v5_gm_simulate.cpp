// Geomechanics: the linear solvers and `stratonix simulate` (STX-TN-19 sections 6, 11, 12 and 14; part GM-5).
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
#include "stratonix/engines/walls.hpp"
#include "stratonix/io/volume_mesh.hpp"
#include "stratonix/package/simulate.hpp"
#include "stratonix/repr/mesher.hpp"

using namespace stratonix;
using namespace gmfx;
namespace fs = std::filesystem;

namespace {
std::string example_text() { return read_file(stxtest::source_dir() + "/examples/injection_near_fault.yaml"); }
std::string swap(std::string s, const std::string& a, const std::string& b) {
  const auto i = s.find(a);
  if (i == std::string::npos) throw std::runtime_error("the example no longer holds: " + a);
  return s.replace(i, a.size(), b);
}
/// A coarser mesh, so that the test is quick.
std::string coarse(std::string s) {
  s = swap(s, "fault: \"150 m", "fault: \"300 m");
  s = swap(s, "well: \"100 m", "well: \"200 m");
  s = swap(s, "default: \"150 m", "default: \"300 m");
  s = swap(s, "Reservoir: \"50 m", "Reservoir: \"100 m");
  return swap(s, "Caprock: \"50 m", "Caprock: \"75 m");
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
  CHECK(files == 3 + 3 + 2 * 2 + 2 * 2 * 4);  // reports; wells, faults, fault points; time indices; cells and walls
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
STX_TEST_MAIN()
