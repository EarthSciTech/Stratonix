// Stratonix against GEOS, an open simulator of flow, mechanics and faults (STX-TN-20 section 9.2). GEOS is a test tool only: its results
// for the problems of tests/geos/geos_cases.py are kept as tables in tests/data/geos, so that these tests need no GEOS.
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>

#include "gm_fixture.hpp"
#include "stratonix/engines/fluidprops.hpp"

using namespace stratonix;
using namespace gmfx;

namespace {
struct Table {
  std::vector<std::string> names;
  std::vector<std::vector<double>> rows;
  explicit Table(const std::string& file) {
    std::ifstream f(std::string(STX_TEST_DATA_DIR) + "/geos/" + file);
    if (!f) throw std::runtime_error("no " + file);
    std::string line, cell;
    std::getline(f, line);
    for (std::stringstream s(line); std::getline(s, cell, ';');) names.push_back(cell);
    while (std::getline(f, line)) {
      rows.emplace_back();
      for (std::stringstream s(line); std::getline(s, cell, ';');) rows.back().push_back(std::stod(cell));
    }
  }
  std::size_t column(const std::string& n) const {
    for (std::size_t k = 0; k < names.size(); ++k)
      if (names[k] == n) return k;
    throw std::runtime_error("no column " + n);
  }
};
/// The largest difference seen, as a share.
struct Worst {
  const char* what;
  double value = 0, at = 0;
  void add(double geos, double ours, double where) {
    const double e = std::fabs(ours / geos - 1);
    if (e > value) { value = e; at = where; }
  }
  double show(const char* unit) const { std::printf("  %s: off by at most %.2f %%, at %.4g %s\n", what, 100 * value, at, unit); return value; }
};
/// Slope of ours against GEOS (least squares through zero) and what is left, over the largest value of GEOS.
struct Match { double slope = 0, left = 0, largest = 0; };
Match match(const std::vector<std::pair<double, double>>& pairs) {
  double ab = 0, aa = 0;
  Match m;
  for (auto& [a, b] : pairs) { ab += a * b; aa += a * a; m.largest = std::max(m.largest, std::fabs(a)); }
  m.slope = ab / aa;
  for (auto& [a, b] : pairs) m.left = std::max(m.left, std::fabs(b - a) / m.largest);
  return m;
}
constexpr double kT = 323.15, kSalt = 1.0;
}  // namespace

TEST_CASE("G1 CO2, brine and dissolution against GEOS (Span and Wagner, Fenghour, Phillips, Duan and Sun)") {
  const Table t("pvt_co2.csv");
  Worst gas{"density of CO2"}, thick{"viscosity of CO2"}, brine{"density of brine with CO2"}, water{"viscosity of brine"}, held{"CO2 in the brine"};
  const std::size_t P = t.column("pressure"), dg = t.column("phase mass density,gas"), dw = t.column("phase mass density,water"), vg = t.column("phase viscosity,gas"), vw = t.column("phase viscosity,water"),
                    xc = t.column("phase composition,water,co2"), xw = t.column("phase composition,water,water");
  for (auto& r : t.rows) {
    const double p = r[P];
    const auto g = fluidprops::gas({1, 0, 0, 0}, p, kT);
    const auto w = fluidprops::brine(p, kT, kSalt);
    const auto b = fluidprops::dissolve({1, 0, 0, 0}, p, kT, kSalt);
    gas.add(r[dg], g.density, p / 1e6);
    thick.add(r[vg], g.viscosity, p / 1e6);
    water.add(r[vw], w.viscosity, p / 1e6);
    brine.add(r[dw], fluidprops::density_with_gas(w.density, kSalt, b.dissolved, kT), p / 1e6);
    // GEOS counts the brine in moles of 18 g, salt and all; ours is per kg of water
    held.add(r[xc] / r[xw] / 18.01528e-3 * (1 + kSalt * 58.4428e-3), b.dissolved[0], p / 1e6);
  }
  CHECK(gas.show("MPa") <= 0.02);
  CHECK(thick.show("MPa") <= 0.03);
  CHECK(brine.show("MPa") <= 0.01);
  CHECK(water.show("MPa") <= 0.05);
  CHECK(held.show("MPa") <= 0.06);
}

TEST_CASE("G2 a mixture of methane, hydrogen and CO2 over brine against the equation of Soreide and Whitson in GEOS") {
  const Table t("pvt_mix.csv");
  const char* names[3] = {"CH4", "H2", "CO2"};
  const int ours[3] = {fluidprops::kMethane, fluidprops::kHydrogen, fluidprops::kCarbonDioxide};
  Worst held[3] = {{"methane in the brine"}, {"hydrogen in the brine"}, {"CO2 in the brine"}}, gas{"density of the gas"};
  for (auto& r : t.rows) {
    const double p = r[t.column("pressure")];
    fluidprops::Amounts y{};
    double dry = 0;
    for (int k = 0; k < 3; ++k) dry += y[static_cast<std::size_t>(ours[k])] = r[t.column(std::string("phase composition,gas,") + names[k])];
    for (double& v : y) v /= dry;
    const auto b = fluidprops::dissolve(y, p, kT, kSalt);
    const double water = r[t.column("phase composition,oil,H2O")] * 18.01528e-3;
    for (int k = 0; k < 3; ++k) held[k].add(r[t.column(std::string("phase composition,oil,") + names[k])] / water, b.dissolved[static_cast<std::size_t>(ours[k])], p / 1e6);
    gas.add(r[t.column("phase mass density,gas")], fluidprops::gas(y, p, kT).density, p / 1e6);
  }
  CHECK(held[0].show("MPa") <= 0.15);
  CHECK(held[1].show("MPa") <= 0.15);
  // Two differences are of the methods, not of the programs; the bounds only keep watch over them.
  // - A little CO2 under much pressure of other gases: we hold more. Measurements with methane lie between the two (test P8, STX-TN-20 section 9.2).
  // - The equation of Peng and Robinson misses the volume of dense gas; ours is GERG-2008, checked against NIST (test P1).
  CHECK(held[2].show("MPa") <= 0.40);
  CHECK(gas.show("MPa") <= 0.07);
}

TEST_CASE("G3 rock around a reservoir whose pressure rises, against GEOS on the same mesh") {
  // half of the lines, mirrored: as in geos_cases.py
  std::vector<double> x = {0, 250, 500, 700, 850, 950, 1000, 1050, 1150, 1300, 1500, 1800, 2300, 3200, 5000, 8000};
  for (std::size_t k = 1, n = x.size(); k < n; ++k) x.push_back(-x[k]);
  std::sort(x.begin(), x.end());
  VolumeMesh m;
  add_box(m, x, x, {-3000, -2300, -1800, -1500, -1300, -1200, -1150, -1100, -1075, -1050, -1025, -1000, -950, -900, -800, -600, -400, -200, 0});
  geomech::Input in;
  in.mesh = &m;
  in.rock.assign(m.cells(), {E, NU});
  in.biot.assign(m.cells(), ALPHA);
  std::map<std::array<long, 3>, std::size_t> node, cell;
  auto key = [](double a, double b, double c) { return std::array<long, 3>{std::lround(10 * a), std::lround(10 * b), std::lround(10 * c)}; };
  for (std::size_t i = 0; i < m.nodes.size(); ++i) node[key(m.nodes[i].x, m.nodes[i].y, m.nodes[i].z)] = i;
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const Vec3 p = centre(m, c);
    cell[key(p.x, p.y, p.z)] = c;
    in.cell_pressure_change.push_back(std::fabs(p.x) < 1000 && std::fabs(p.y) < 1000 && std::fabs(p.z + 1050) < 50 ? 5e6 : 0.0);
  }
  in.fixed = rollers(m);
  const auto r = geomech::solve(in);
  REQUIRE(r.converged);
  const char* what[3] = {"movement along x", "movement along y", "movement upwards"};
  const Table u("rock_movement.csv"), s("rock_stress.csv");
  CHECK(u.rows.size() > 300);
  CHECK(s.rows.size() > 200);
  for (std::size_t d : {std::size_t{0}, std::size_t{2}}) {  // on the plane of symmetry nothing moves along y
    std::vector<std::pair<double, double>> pairs;
    for (auto& q : u.rows) pairs.push_back({q[3 + d], r.displacement[3 * node.at(key(q[0], q[1], q[2])) + d]});
    const Match k = match(pairs);
    std::printf("  %s: largest %.4f m in GEOS; ours over it %.4f; largest difference %.2f %% of the largest\n", what[d], k.largest, k.slope, 100 * k.left);
    CHECK(std::fabs(k.slope - 1) <= 0.01);
    CHECK(k.left <= 0.02);
  }
  const char* names[4] = {"stress along x", "stress along y", "stress upwards", "shear stress xz"};
  const std::size_t theirs[4] = {3, 4, 5, 7}, mine[4] = {0, 1, 2, 4};
  for (std::size_t d = 0; d < 4; ++d) {
    std::vector<std::pair<double, double>> pairs;
    for (auto& q : s.rows) {
      const std::size_t c = cell.at(key(q[0], q[1], q[2]));
      // GEOS writes the effective stress
      pairs.push_back({q[theirs[d]], r.stress[c][mine[d]] + (d < 3 ? ALPHA * in.cell_pressure_change[c] : 0)});
    }
    const Match k = match(pairs);
    std::printf("  %s: largest %.4f MPa in GEOS; ours over it %.4f; largest difference %.2f %% of the largest\n", names[d], k.largest / 1e6, k.slope, 100 * k.left);
    CHECK(std::fabs(k.slope - 1) <= 0.02);
    CHECK(k.left <= 0.05);
  }
}

TEST_CASE("G4 a fault patch that slides, against the contact solver of GEOS on the same mesh") {
  // 100 m of a horizontal fault: effective normal stress 7 MPa, shear stress 5 MPa, friction 0.6 (as T4.2)
  VolumeMesh m;
  m.fault_names = {"F1"};
  const auto xs = merged({linspace(-60, 60, 61), graded(60, 1500, 28, 6), negated(graded(60, 1500, 28, 6))});
  const auto up = graded(0, 1500, 34, 2);
  auto down = negated(up);
  std::reverse(down.begin(), down.end());
  auto on = [](const Vec3& p) { return std::fabs(p.z) < 1e-9; };
  add_box(m, xs, {0, 2}, down);
  tag_wall(m, 0, 0, on);
  const std::size_t c0 = m.cells();
  add_box(m, xs, {0, 2}, up);
  tag_wall(m, 1, c0, on);
  const auto ov = plane_overlaps(m);
  geomech::Input in;
  in.mesh = &m;
  in.overlaps = &ov;
  in.rock.assign(m.cells(), {E, NU});
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const auto& p = m.nodes[i];
    const int n = static_cast<int>(i);
    in.fixed.push_back({n, 1, 0});
    if (std::fabs(std::fabs(p.x) - 1500) < 1e-6 || std::fabs(std::fabs(p.z) - 1500) < 1e-6) {
      in.fixed.push_back({n, 0, 0});
      in.fixed.push_back({n, 2, 0});
    }
  }
  in.fault = [](int, const Vec3& x) {
    geomech::FaultPoint f;
    f.normal_stiffness = f.shear_stiffness = 5e13;
    f.bonded = false;
    f.friction = std::fabs(x.x) < 50 ? 0.6 : 1e3;
    f.normal0 = 7e6;
    f.shear0 = {5e6, 0, 0};
    return f;
  };
  const auto r = geomech::solve(in);
  REQUIRE(r.converged);
  std::map<long, std::pair<double, double>> at;  // slip by position, over the thickness
  for (auto& f : r.faults) { auto& q = at[std::lround(f.x.x * 100)]; q.first += std::fabs(f.slip.x) * f.area; q.second += f.area; }
  const Table t("patch.csv");
  CHECK(t.rows.size() == 50);
  std::vector<std::pair<double, double>> slip, inner, shear;
  for (auto& q : t.rows) {
    double here = 0;
    for (auto& [x, v] : at) here += v.first / v.second * std::max(0.0, 1 - std::fabs(static_cast<double>(x) / 100 - q[0]) / 2);  // between the nodes, 2 m apart
    slip.push_back({std::hypot(q[2], q[3]), here});
    if (std::fabs(q[0]) < 40) inner.push_back(slip.back());
    CHECK(std::fabs(std::hypot(q[5], q[6]) / (0.6 * std::fabs(q[4])) - 1) < 0.01);  // in GEOS it slides all along
  }
  const Match all = match(slip), k = match(inner);
  std::printf("  slip: largest %.3f mm in GEOS; ours over it %.4f; largest difference %.2f %% of the largest within 40 m, %.2f %% anywhere\n", 1e3 * all.largest, k.slope, 100 * k.left, 100 * all.left);
  CHECK(std::fabs(k.slope - 1) <= 0.03);
  CHECK(k.left <= 0.04);
}
STX_TEST_MAIN()
