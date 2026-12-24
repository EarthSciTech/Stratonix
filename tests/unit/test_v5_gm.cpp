// Geomechanics: equations with known answers (STX-TN-19 section 10.1, tests T1.1 to T5.7) and the
// description block. Written first (part GM-0); each part of section 13 makes its tests pass. The
// tolerances are those of the note and are never loosened.
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <random>

#include "gm_fixture.hpp"
#include "v2_fixture.hpp"
#include "stratonix/engines/stability.hpp"
#include "stratonix/package/uncertainty.hpp"

using namespace stratonix;
using namespace gmfx;
namespace fs = std::filesystem;

namespace {

constexpr double MPa = 1e6;
double rad(double deg) { return deg * kPiGm / 180.0; }

/// Horizontal principal stresses with SHmax along `azimuth` (deg), vertical sv; xx, yy, zz, xy, xz, yz.
std::array<double, 6> tensor(double sH, double sh, double sv, double azimuth) {
  const double s = std::sin(rad(azimuth)), c = std::cos(rad(azimuth));
  return {sH * s * s + sh * c * c, sH * c * c + sh * s * s, sv, (sH - sh) * s * c, 0, 0};
}
/// |tau| - C - mu (sigma_n - p) at a pressure change q with stress path A, computed independently of the library.
double excess(const std::array<double, 6>& S, const std::array<double, 6>& A, double pp, const Vec3& n, double mu, double C, double q) {
  double s[6];
  for (int k = 0; k < 6; ++k) s[k] = S[static_cast<std::size_t>(k)] + q * A[static_cast<std::size_t>(k)];
  const Vec3 t{s[0] * n.x + s[3] * n.y + s[4] * n.z, s[3] * n.x + s[1] * n.y + s[5] * n.z, s[4] * n.x + s[5] * n.y + s[2] * n.z};
  const double sn = dot(t, n);
  return norm(t - n * sn) - C - mu * (sn - pp - q);
}
double root(const std::function<double(double)>& f, double a, double b) {
  double fa = f(a);
  for (int i = 0; i < 200; ++i) {
    const double m = 0.5 * (a + b), fm = f(m);
    if ((fm < 0) == (fa < 0)) { a = m; fa = fm; } else b = m;
  }
  return 0.5 * (a + b);
}

/// Exponential integral E1 (series below 1, continued fraction above).
double e1(double x) {
  if (x < 1) {
    double s = -0.57721566490153286061 - std::log(x), t = -1;
    for (int k = 1; k < 60; ++k) { t *= -x / k; s += t / k; }
    return s;
  }
  double b = x + 1, c = 1e300, d = 1 / b, h = d;
  for (int i = 1; i < 500; ++i) {
    const double a = -1.0 * i * i;
    b += 2;
    d = 1 / (a * d + b);
    c = b + a / c;
    h *= c * d;
  }
  return h * std::exp(-x);
}

/// A 20-degree sector around a well in a 70 m reservoir (tests T2.2, T2.3, T2.5).
struct Sector {
  static constexpr double H = 70.0;
  double angle = rad(20), k = K_RES * kMilliDarcy, S = PHI * (CW + CPP), q = 1e9 / kYear / 700.0;  ///< 1 Mt/yr at 700 kg/m3
  VolumeMesh m;
  flow::Input in;
  explicit Sector(Shape shape) {
    std::vector<double> r(121);
    for (int i = 0; i < 121; ++i) r[static_cast<std::size_t>(i)] = std::pow(60000.0, i / 120.0);
    const double a = angle;
    add_box(m, r, linspace(0, a, 5), {0, H}, shape, [](const Vec3& p) { return Vec3{p.x * std::cos(p.y), p.x * std::sin(p.y), p.z}; });
    in.mesh = &m;
    in.permeability.assign(m.cells(), iso(k));
    in.storage.assign(m.cells(), S);
    in.viscosity = VISC;
    in.first_step = 10;
    in.growth = 1.08;
    flow::Well w;
    w.name = "W";
    w.nodes = nodes_where(m, [](const Vec3& p) { return std::hypot(p.x, p.y) < 1.0001; });
    double sum = 0;
    for (int n : w.nodes) {
      const auto& p = m.nodes[static_cast<std::size_t>(n)];
      const double t = std::atan2(p.y, p.x);
      w.share.push_back(t < 1e-9 || t > a - 1e-9 ? 0.5 : 1.0);
      sum += w.share.back();
    }
    for (double& s : w.share) s /= sum;
    w.schedule = {{0, q * angle / (2 * kPiGm), 0}};
    in.wells = {w};
  }
  double theis(double r, double t) const { return q * VISC / (4 * kPiGm * k * H) * e1(r * r * VISC * S / (4 * k * t)); }
  int node_near(double r) const {
    int best = 0;
    double d = 1e300;
    for (std::size_t i = 0; i < m.nodes.size(); ++i)
      if (const double e = std::fabs(std::hypot(m.nodes[i].x, m.nodes[i].y) - r); e < d) { d = e; best = static_cast<int>(i); }
    return best;
  }
  double radius(int n) const { return std::hypot(m.nodes[static_cast<std::size_t>(n)].x, m.nodes[static_cast<std::size_t>(n)].y); }
};

/// Square reservoir block, 400 m wide and 10 m thick, with a well in the middle (tests T2.6, T2.7).
struct WellBlock {
  static constexpr double L = 200.0, H = 10.0;
  double lam = K_RES * kMilliDarcy / VISC;
  VolumeMesh m;
  flow::Input in;
  WellBlock(double dx, Shape shape) {
    const auto g = linspace(-L, L, static_cast<int>(std::lround(2 * L / dx)) + 1);
    add_box(m, g, g, {0, H}, shape);
    in.mesh = &m;
    in.permeability.assign(m.cells(), iso(K_RES * kMilliDarcy));
    in.storage.assign(m.cells(), PHI * (CW + CPP));
    in.viscosity = VISC;
    flow::Well w;
    w.name = "W";
    w.nodes = nodes_where(m, [](const Vec3& p) { return std::hypot(p.x, p.y) < 1e-9; });
    w.share.assign(w.nodes.size(), 1.0 / static_cast<double>(w.nodes.size()));
    w.radius = 0.1;
    in.wells = {w};
  }
};

/// Two blocks that meet on the plane x = 0 of a fault dipping `dip` towards +x; spacing may differ on the two walls.
void tag_wall(VolumeMesh& m, int wall, std::size_t first_cell, const std::function<bool(const Vec3&)>& on) {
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

/// Mandel's series: pressure / undrained pressure factor (Cheng and Detournay 1988).
double mandel(double tt, double xa, double nu, double nuu) {
  const double k = (1 - nu) / (nuu - nu);
  double s = 0;
  for (int i = 0; i < 60; ++i) {
    const double b = root([&](double z) { return std::sin(z) - k * z * std::cos(z); }, i * kPiGm + (i == 0 ? 1e-6 : 1e-9), (i + 0.5) * kPiGm - 1e-9);
    s += std::sin(b) / (b - std::sin(b) * std::cos(b)) * (std::cos(b * xa) - std::cos(b)) * std::exp(-b * b * tt);
  }
  return 2 * s;
}
/// Mandel's problem: a strip of half width 100 m between rigid plates.
struct Mandel {
  static constexpr double a = 100.0, F = 1e8;
  double k = 1e-15, G = shear_modulus(), K = bulk_modulus();
  double invM = PHI * CW + (ALPHA - PHI) * (1 - ALPHA) / K, Ku = K + ALPHA * ALPHA / invM;
  double nuu = (3 * Ku - 2 * G) / (2 * (3 * Ku + G)), B = ALPHA / invM / Ku, lam = k / VISC;
  double cv = lam / (invM + ALPHA * ALPHA / (K + 4 * G / 3)), p0 = B * (1 + nuu) / 3 * F / a, tm = a * a / cv;
  VolumeMesh m;
  geomech::CoupledInput in;
  std::vector<int> centre, side;
  Mandel() {
    add_box(m, linspace(0, a, 41), {0, 5}, linspace(0, 20, 5));
    centre = nodes_where(m, [](const Vec3& p) { return p.x < 1e-9; });
    side = nodes_where(m, [](const Vec3& p) { return p.x > a - 1e-9; });
    in.mechanics.mesh = in.flow.mesh = &m;
    in.mechanics.rock.assign(m.cells(), {E, NU});
    in.mechanics.biot.assign(m.cells(), ALPHA);
    for (int n : centre) in.mechanics.fixed.push_back({n, 0, 0});
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      in.mechanics.fixed.push_back({static_cast<int>(i), 1, 0});
      if (m.nodes[i].z < 1e-9) in.mechanics.fixed.push_back({static_cast<int>(i), 2, 0});
    }
    in.mechanics.tied = {{nodes_where(m, [](const Vec3& p) { return p.z > 20 - 1e-9; }), 2, -F * 5.0}};
    in.flow.permeability.assign(m.cells(), iso(k));
    in.flow.storage.assign(m.cells(), invM);
    in.flow.viscosity = VISC;
    in.monolithic = true;
  }
  geomech::CoupledState start() const { return {std::vector<double>(3 * m.nodes.size(), 0.0), std::vector<double>(m.nodes.size(), 0.0)}; }
  geomech::CoupledState undrained() { return geomech::coupled_step(in, start(), 1e-6); }
  void drain() {
    for (int n : side) in.flow.fixed.push_back({n, 0.0});
  }
  double mean(const std::vector<double>& p, const std::vector<int>& at) const {
    double s = 0;
    for (int n : at) s += p[static_cast<std::size_t>(n)];
    return s / static_cast<double>(at.size());
  }
};

/// The frictional patch of T4.1 and T4.2: a 100 m patch in a horizontal fault of a large block, plane strain.
/// `lower_dx` is the spacing of the lower wall inside the fine zone (the upper one is 2 m).
struct Patch {
  static constexpr double a = 50.0, sn0 = 20e6, tau0 = 5e6, p0 = 8e6;
  VolumeMesh m;
  std::vector<Overlap> ov;
  geomech::Input in;
  explicit Patch(double lower_dx) {
    m.fault_names = {"F1"};
    auto xs = [&](double dx) {
      return merged({linspace(-60, 60, static_cast<int>(std::lround(120 / dx)) + 1), graded(60, 1500, 28, 6), negated(graded(60, 1500, 28, 6))});
    };
    const auto up = graded(0, 1500, 34, 2);
    auto down = negated(up);
    std::reverse(down.begin(), down.end());
    auto on = [](const Vec3& p) { return std::fabs(p.z) < 1e-9; };
    add_box(m, xs(lower_dx), {0, 2}, down);
    tag_wall(m, 0, 0, on);
    const std::size_t c0 = m.cells();
    add_box(m, xs(2.0), {0, 2}, up);
    tag_wall(m, 1, c0, on);
    ov = plane_overlaps(m);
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
  }
  geomech::Result run(double dp) {
    in.fault = [dp](int, const Vec3& x) {
      geomech::FaultPoint f;
      const bool inside = std::fabs(x.x) < a;
      f.normal_stiffness = f.shear_stiffness = 5e13;
      f.bonded = false;
      f.friction = inside ? 0.6 : 1e3;
      f.normal0 = sn0 - p0;
      f.shear0 = {tau0, 0, 0};
      f.pressure0 = p0;
      f.pressure = inside ? p0 + dp : p0;
      return f;
    };
    return geomech::solve(in);
  }
};

}  // namespace

// ------------------------------------------------------------------ description block (GM-0)
/// Text with one piece replaced.
std::string swap(std::string s, const std::string& a, const std::string& b) { return s.replace(s.find(a), a.size(), b); }
TEST_CASE("D1 stress.faults and stress.pressure_change: accepted, and refused where they are wrong (rule F53)") {
  using namespace v2fx;
  const std::string fault = planar_fault("F1", "1", "[5000, 5000] m", "1300 m", "0 deg", "60 deg", "100000 m", "max: " + q("100 m"), "dip_slip");
  auto text = [&](const std::string& extra) {
    return model_yaml(fault, "", {1000, 1200, 1400, 1600},
                      "stress:\n  tensor_gradient: " + q("[15, 15, 22, 0, 0, 0] MPa/km") + "\n  pore_pressure_gradient: " + q("10 MPa/km") + "\n" + extra);
  };
  auto refused = [&](const std::string& extra, const std::string& rule) {
    auto r = validate(text(extra));
    const bool ok = !r.ok() && r.text().find(rule) != std::string::npos;
    if (!ok) std::cerr << "  expected " << rule << " for:\n" << extra << r.text();
    return ok;
  };
  const std::string change = "  pressure_change: {delta: " + q("5 MPa") + ", stress_path: " + q("0.6 ratio") + "}\n";
  desc::Description d;
  CHECK(validate(text("  faults: [{fault: F1, friction: " + q("0.55 ratio") + ", cohesion: " + q("0.5 MPa") + "}]\n" + change), &d).ok());
  REQUIRE(d.stress.faults.size() == 1);
  CHECK_NEAR(d.stress.faults[0].cohesion.si(), 0.5e6, 1e-6);
  CHECK(d.stress.pressure_change.present);
  CHECK(refused("  faults: [{fault: F9, friction: " + q("0.55 ratio") + "}]\n", "F53"));
  CHECK(refused("  faults: [{fault: F1, friction: " + q("5 ratio") + "}]\n", "F53"));
  CHECK(refused(change, "F53"));  // no friction anywhere
  CHECK(refused("  friction: " + q("0.6 ratio") + "\n  pressure_change: {delta: " + q("5 MPa") + ", stress_path: " + q("1.4 ratio") + "}\n", "F53"));
  CHECK(refused("  friction: " + q("0.6 ratio") + "\n  pressure_change: {delta: " + q("0 MPa") + ", stress_path: " + q("0.5 ratio") + "}\n", "F53"));
}

TEST_CASE("D2 simulate block: the note's form is accepted; missing rock properties name the unit and the property (rules F54 to F58)") {
  using namespace v2fx;
  const std::string fault = planar_fault("F1", "1", "[5000, 5000] m", "1300 m", "0 deg", "60 deg", "100000 m", "max: " + q("100 m"), "dip_slip");
  const std::string mesh = "  mesh:\n    source: generate\n    mesher: auto\n    size: {fault: " + q("50 m") + ", well: " + q("50 m") + ", far: " + q("1000 m") +
                           "}\n    layers: {default: " + q("25 m") + ", U2: " + q("10 m") + "}\n    burden: {above: surface, below: " + q("3000 m") + ", sides: " + q("20000 m") + "}\n";
  const std::string fluid = "  fluid: {viscosity: " + q("0.6 mPa.s") + ", compressibility: " + q("4.5e-10 1/Pa") + ", injected_density: " + q("700 kg/m3") + "}\n";
  auto rock = [&](const std::string& u, bool porosity = true) {
    return "    - {unit: " + u + ", permeability: " + q("1 mD") + (porosity ? ", porosity: " + q("0.2 fraction") : "") + ", young: " + q("10 GPa") + ", poisson: " +
           q("0.25 ratio") + ", biot: " + q("0.9 ratio") + ", density: " + q("2300 kg/m3") + "}\n";
  };
  const std::string units = "  units:\n" + rock("U1") + rock("U2") + rock("U3") + rock("Over") + rock("Under");
  const std::string wells = "  sides: [open, closed]\n  wells:\n    - well: I1\n      completion: C1\n      radius: " + q("0.1 m") + "\n      schedule:\n        - {from: " + q("0 yr") +
                            ", rate: " + q("1 Mt/yr") + ", max_pressure: " + q("30 MPa") + "}\n        - {from: " + q("10 yr") + ", rate: " + q("0 Mt/yr") + "}\n";
  const std::string mech = "  initial_stress: {method: balance, from: stress}\n  mechanics: {coupling: one_way}\n  faults:\n    - {fault: F1, model: friction, friction: " + q("0.6 ratio") +
                           ", cohesion: " + q("0 MPa") + ", normal_stiffness: " + q("20 GPa/m") + ", shear_stiffness: " + q("8 GPa/m") + ", pressure: mean}\n";
  const std::string output = "  output: {times: " + q("[0.1, 1, 10] yr") + ", fault_points: " + q("500 m") + "}\n";
  auto text = [&](const std::string& body) {
    std::string s = model_yaml(fault, "", {1000, 1200, 1400, 1600},
                               "stress:\n  tensor_gradient: " + q("[15, 15, 22, 0, 0, 0] MPa/km") + "\n  pore_pressure_gradient: " + q("10 MPa/km") + "\nsimulate:\n" + body);
    const std::string w = "stratigraphy:\n";
    s.insert(s.find(w), "  - {name: I1, role: planned, head: " + q("[3000, 5000] m") + ", completions: [{name: C1, top: " + q("1210 m") + ", base: " + q("1390 m") + "}]}\n");
    s.insert(s.find(w) + w.size(), "  above_top_name: Over\n  below_base_name: Under\n");
    return s;
  };
  auto refused = [&](const std::string& body, const std::string& rule, const std::string& words = "") {
    auto r = validate(text(body));
    const bool ok = !r.ok() && r.text().find(rule) != std::string::npos && r.text().find(words) != std::string::npos;
    if (!ok) std::cerr << "  expected " << rule << " '" << words << "'; report:\n" << r.text();
    return ok;
  };
  desc::Description d;
  auto r = validate(text(mesh + fluid + units + wells + mech + output), &d);
  if (!r.ok()) std::cerr << r.text();
  REQUIRE(r.ok());
  CHECK(d.simulate.present);
  CHECK_NEAR(d.simulate.wells.at(0).schedule.at(0).rate.si(), 1e9 / kYear, 1e-9);
  CHECK_NEAR(d.simulate.times.si(2), 10 * kYear, 1e-3);
  CHECK_NEAR(d.simulate.faults.at(0).normal_stiffness.si(), 20e9, 1);
  CHECK(refused(mesh + fluid + "  units:\n" + rock("U1") + rock("U2", false) + rock("U3") + rock("Over") + rock("Under") + wells + mech + output, "F55", "unit 'U2' has no porosity"));
  CHECK(refused(mesh + fluid + "  units:\n" + rock("U1") + rock("U2") + rock("U3") + rock("Over") + wells + mech + output, "F55", "unit 'Under' has no permeability"));
  // plastic rock (section 9.2) and heat (section 9.3)
  auto more = [&](const std::string& u, const std::string& extra) { const auto l = rock(u); return l.substr(0, l.size() - 2) + ", " + extra + "}\n"; };
  auto with = [&](const std::string& extra) { return "  units:\n" + rock("U1") + more("U2", extra) + rock("U3") + rock("Over") + rock("Under"); };
  CHECK(validate(text(mesh + fluid + with("ucs: " + q("5 MPa") + ", friction_angle: " + q("30 deg") + ", dilation_angle: " + q("5 deg") + ", tensile: " + q("1 MPa")) + wells + mech + output)).ok());
  CHECK(refused(mesh + fluid + with("ucs: " + q("5 MPa")) + wells + mech + output, "F55", "units[1]: ucs and friction_angle go together"));
  CHECK(refused(mesh + fluid + with("ucs: " + q("5 MPa") + ", friction_angle: " + q("30 deg") + ", dilation_angle: " + q("40 deg")) + wells + mech + output, "F55", "units[1].dilation_angle"));
  CHECK(refused(mesh + fluid + with("ucs: " + q("5 MPa") + ", friction_angle: " + q("30 deg")) + wells + output, "F55"));
  // the optional rock laws
  const std::string clay = "critical_slope: " + q("1.2 ratio") + ", plastic_compressibility: " + q("0.01 ratio"), across = "young_across: " + q("5 GPa") + ", poisson_across: " + q("0.3 ratio") + ", shear_across: " + q("2 GPa");
  const std::string strong = "ucs: " + q("5 MPa") + ", friction_angle: " + q("30 deg");
  for (const std::string& extra : {strong + ", ucs_after: " + q("1 MPa") + ", softening_slip: " + q("0.1 m"), clay + ", overconsolidation: " + q("1.2 ratio"), clay + ", yield_pressure: " + q("30 MPa"), across})
    CHECK(validate(text(mesh + fluid + with(extra) + wells + mech + output)).ok());
  CHECK(refused(mesh + fluid + with(strong + ", softening_slip: " + q("0.1 m")) + wells + mech + output, "F55", "strength that falls needs"));
  CHECK(refused(mesh + fluid + with(strong + ", ucs_after: " + q("9 MPa") + ", softening_slip: " + q("0.1 m")) + wells + mech + output, "F55", "from 0 to ucs"));
  CHECK(refused(mesh + fluid + with(clay) + wells + mech + output, "F55", "yield_pressure or overconsolidation"));
  CHECK(refused(mesh + fluid + with(clay + ", overconsolidation: " + q("0.9 ratio")) + wells + mech + output, "F55", "at least 1"));
  CHECK(refused(mesh + fluid + with("young_across: " + q("5 GPa")) + wells + mech + output, "F55", "go together"));
  CHECK(refused(mesh + fluid + with(across + ", " + strong) + wells + mech + output, "F55", "one of them"));
  CHECK(refused(mesh + fluid + with(across) + wells + output, "F55", "needs mechanics"));
  CHECK(refused(mesh + fluid + with("creep_rate: " + q("1e-12 1/s") + ", creep_stress: " + q("10 MPa") + ", creep_exponent: " + q("5 ratio")) + wells + mech + output, "F55", "salt block"));
  std::string hot = "  units:\n";
  for (const char* u : {"U1", "U2", "U3", "Over", "Under"}) hot += more(u, "conductivity: " + q("2 W/m/K") + ", heat_capacity: " + q("2.3 MJ/m3/K") + ", thermal_expansion: " + q("1e-05 1/K"));
  const std::string fluid_hot = fluid.substr(0, fluid.size() - 2) + ", heat_capacity: " + q("4.1 MJ/m3/K") + "}\n";
  const std::string start = "  temperature: {surface: " + q("10 degC") + ", gradient: " + q("30 K/km") + "}\n";
  auto wells_hot = wells;
  wells_hot.insert(wells_hot.find("      radius:"), "      temperature: " + q("20 degC") + "\n");
  desc::Description h;
  r = validate(text(mesh + fluid_hot + start + hot + wells_hot + mech + output), &h);
  if (!r.ok()) std::cerr << r.text();
  REQUIRE(r.ok());
  CHECK_NEAR(h.simulate.temperature_gradient.si(), 0.03, 1e-12);
  CHECK_NEAR(h.simulate.fluid_heat_capacity.si(), 4.1e6, 1e-3);
  CHECK(refused(mesh + fluid + start + hot + wells_hot + mech + output, "F55", "heat capacity of the fluid"));
  CHECK(refused(mesh + fluid_hot + start + units + wells_hot + mech + output, "F55", "unit 'U1' has no conductivity"));
  CHECK(refused(mesh + fluid_hot + start + hot + wells + mech + output, "F56", "temperature of its fluid"));
  CHECK(refused(mesh + fluid_hot + "  temperature: {from: heat}\n" + hot + wells_hot + mech + output, "F55", "no heat block"));
  CHECK(refused(mesh + fluid_hot + "  temperature: {surface: " + q("10 degC") + "}\n" + hot + wells_hot + mech + output, "F55", "surface and gradient"));
  CHECK(refused(mesh + fluid + hot + wells + mech + output, "F55", "only with simulate.temperature"));
  // CO2 and brine (section 9.4)
  const std::string sand = "curves: {residual_water: " + q("0.2 fraction") + ", residual_co2: " + q("0.25 fraction") + ", water_exponent: " + q("4 ratio") + ", co2_exponent: " + q("2 ratio") + ", co2_end_point: " + q("0.5 ratio") + ", entry_pressure: " + q("0.005 MPa") +
                           ", pore_index: " + q("2 ratio") + "}", tight = "curves: {like: U2, entry_pressure: " + q("1 MPa") + "}";
  const std::string brine = "  fluid: {viscosity: " + q("0.6 mPa.s") + ", compressibility: " + q("4.5e-10 1/Pa") + ", density: " + q("1020 kg/m3") + "}\n", co2 = "  co2: {density: " + q("700 kg/m3") + ", viscosity: " + q("0.05 mPa.s") + "}\n";
  auto two = [&](const std::string& u2, const std::string& others) {
    std::string t = "  units:\n";
    for (const char* u : {"U1", "U2", "U3", "Over", "Under"}) t += more(u, std::string(u) == "U2" ? u2 : others);
    return t;
  };
  std::string sealed = mech;
  sealed.insert(sealed.find("model: friction"), tight + ", ");
  desc::Description e;
  r = validate(text(mesh + brine + co2 + two(sand, tight) + wells + sealed + output), &e);
  if (!r.ok()) std::cerr << r.text();
  REQUIRE(r.ok());
  CHECK(e.simulate.co2.present);
  CHECK_NEAR(e.simulate.faults.at(0).curves.entry_pressure.si(), 1e6, 1e-3);
  const std::string saturations = q("[0, 0.4, 0.8] fraction"), table = "curves: {table: {co2_saturation: " + saturations + ", water_permeability: " + q("[1, 0.2, 0] ratio") + ", co2_permeability: " + q("[0, 0.1, 0.5] ratio") + ", capillary_pressure: " + q("[5, 10, 100] kPa") + "}}";
  CHECK(validate(text(mesh + brine + co2 + two(table, sand) + wells + sealed + output)).ok());
  CHECK(refused(mesh + brine + co2 + two(swap(table, "[1, 0.2, 0] ratio", "[1, 0.2, 0.3] ratio"), sand) + wells + sealed + output, "F55", "does not rise"));
  CHECK(refused(mesh + brine + co2 + two(sand, tight) + wells + mech + output, "F55", "the fault needs its relative permeabilities"));
  CHECK(refused(mesh + brine + co2 + two(sand, "biot: " + q("0.9 ratio")).substr(0, 0) + units + wells + sealed + output, "F55", "the unit needs its relative permeabilities"));
  CHECK(refused(mesh + fluid + co2 + two(sand, tight) + wells + sealed + output, "F55", "the brine needs its density"));
  CHECK(refused(mesh + brine + two(sand, tight) + wells + sealed + output, "F55", "only with simulate.co2"));
  CHECK(refused(mesh + brine + "  co2: {density: " + q("[600, 700] kg/m3") + ", viscosity: " + q("[0.05, 0.06] mPa.s") + "}\n" + two(sand, tight) + wells + sealed + output, "F55", "as many pressures"));
  CHECK(refused(mesh + brine + co2 + two(swap(sand, ", pore_index: " + q("2 ratio"), ""), tight) + wells + sealed + output, "F55", "pore_index (Brooks-Corey) or van_genuchten"));
  CHECK(refused(mesh + brine + co2 + two(sand, "curves: {like: U9, entry_pressure: " + q("1 MPa") + "}") + wells + sealed + output, "F55", "names no other unit"));
  // any gas (STX-TN-20)
  const std::string start_gas = ", temperature: {surface: " + q("10 degC") + ", gradient: " + q("30 K/km") + "}", salt = "salinity: " + q("0.1 fraction"), hydrogen = "injected: {hydrogen: " + q("0.9 fraction") + ", methane: " + q("0.1 fraction") + "}";
  auto gas = [&](const std::string& in) { return "  gas: {" + in + "}\n"; };
  const std::string sand_gas = swap(swap(swap(sand, "residual_co2", "residual_gas"), "co2_exponent", "gas_exponent"), "co2_end_point", "gas_end_point");
  desc::Description f;
  r = validate(text(mesh + gas(hydrogen + ", " + salt + start_gas) + two(sand_gas + ", diffusion: " + q("2e-10 m2/s"), tight) + wells + sealed + output), &f);
  if (!r.ok()) std::cerr << r.text();
  REQUIRE(r.ok());
  CHECK(f.simulate.gas.present);
  CHECK(f.simulate.gas.dissolves);
  CHECK(f.simulate.gas.injected.size() == 2);
  CHECK_NEAR(f.simulate.units.at(1).curves.residual_co2.si(), 0.25, 1e-15);
  const auto rocks = two(sand, tight);
  CHECK(refused(mesh + gas(hydrogen + ", " + salt + start_gas) + brine + rocks + wells + sealed + output, "F55", "leave fluid out"));
  CHECK(refused(mesh + co2 + gas(hydrogen + ", " + salt + start_gas) + rocks + wells + sealed + output, "F55", "gas or co2, not both"));
  CHECK(refused(mesh + gas(hydrogen + ", " + salt) + rocks + wells + sealed + output, "F55", "need the temperature"));
  CHECK(refused(mesh + gas(swap(hydrogen, "0.1 fraction", "0.2 fraction") + ", " + salt + start_gas) + rocks + wells + sealed + output, "F55", "add up to 1.1"));
  CHECK(refused(mesh + gas(hydrogen + ", salinity: " + q("0.3 fraction") + start_gas) + rocks + wells + sealed + output, "F55", "0.259"));
  CHECK(refused(mesh + gas(salt + start_gas) + rocks + wells + sealed + output, "F55", "what does this well put in"));
  CHECK(refused(mesh + gas(hydrogen + ", " + salt + start_gas + ", before: [{unit: U2, free_water_level: " + q("1100 m") + "}]") + rocks + wells + sealed + output, "F55", "needs its composition"));
  CHECK(refused(mesh + rocks + wells + sealed + output, "F55", "the brine needs its viscosity"));
  CHECK(validate(text(mesh + gas(hydrogen + ", " + salt + start_gas + ", saturation_change: " + q("0.05 fraction")) + rocks + wells + sealed + output)).ok());
  CHECK(refused(mesh + gas(hydrogen + ", " + salt + start_gas + ", saturation_change: " + q("0.9 fraction")) + rocks + wells + sealed + output, "F55", "0.001 to 0.5"));
  CHECK(refused(mesh + brine + co2 + two(sand + ", diffusion: " + q("2e-10 m2/s"), tight) + wells + sealed + output, "F55", "goes with simulate.gas"));
  CHECK(refused("  mesh: {source: file, path: a.msh, length_unit: m, units: {U1: 1, U9: 2}}\n" + fluid + units + wells + output, "F54", "unknown unit 'U9'"));
  CHECK(refused("  mesh: {source: generate}\n" + fluid + units + output, "F54"));
  CHECK(refused(mesh + fluid + units + "  sides: [open]\n" + output, "F56"));
  CHECK(refused(mesh + fluid + units + "  faults: [{fault: F1, model: friction, friction: " + q("0.6 ratio") + "}]\n" + output, "F57"));
  CHECK(refused(mesh + fluid + units + "  output: {times: " + q("[1, 0.5] yr") + "}\n", "F58"));
}

// ------------------------------------------------------------------ T1 fault stability (GM-1)
TEST_CASE("T1.1 normal and shear stress and slip tendency on a fault, strike 090, dip 60") {
  const double sv = 45 * MPa, sh = 34 * MPa, pp = 20 * MPa, sH = pp + 0.9 * (sv - pp), d = rad(60);
  const auto S = tensor(sH, sh, sv, 90);
  const auto r = stability::plane_stress(S.data(), pp, stability::plane_normal(rad(90), d));
  const double sn = sv * std::cos(d) * std::cos(d) + sh * std::sin(d) * std::sin(d), tau = (sv - sh) * std::sin(d) * std::cos(d);
  CHECK_NEAR(sn / MPa, 36.75, 1e-9);
  CHECK(relative("normal stress", sn, r.sigma_n, "Pa") <= 1e-9);
  CHECK(relative("shear stress", tau, r.tau, "Pa") <= 1e-9);
  CHECK(relative("slip tendency", tau / (sn - pp), r.ts, "") <= 1e-12);
}
TEST_CASE("T1.2 critical pressure rise, total stress held") {
  const double sv = 45 * MPa, sh = 34 * MPa, pp = 20 * MPa, sH = pp + 0.9 * (sv - pp), d = rad(60);
  const auto S = tensor(sH, sh, sv, 90);
  const double A[6] = {0, 0, 0, 0, 0, 0};
  const auto r = stability::critical_pressure(S.data(), A, pp, stability::plane_normal(rad(90), d), 0.6, 0);
  const double sn = sv * std::cos(d) * std::cos(d) + sh * std::sin(d) * std::sin(d), tau = (sv - sh) * std::sin(d) * std::cos(d);
  CHECK(relative("critical pressure rise", sn - pp - tau / 0.6, r.slip, "Pa") <= 1e-9);
  CHECK(relative("table value", 8.81143 * MPa, r.slip, "Pa") <= 1e-6);
  CHECK(relative("pressure rise to opening", sn - pp, r.opening, "Pa") <= 1e-9);
  CHECK(r.first == stability::First::Slip);
}
TEST_CASE("T1.3 critical pressure rise with stress path gamma 0.6") {
  const double sv = 45 * MPa, sh = 34 * MPa, pp = 20 * MPa, sH = pp + 0.9 * (sv - pp), g = 0.9 * 0.5 / 0.75;
  const auto S = tensor(sH, sh, sv, 90);
  const std::array<double, 6> A{g, g, 0, 0, 0, 0};
  const Vec3 n{0, -std::sin(rad(60)), std::cos(rad(60))};
  const auto r = stability::critical_pressure(S.data(), A.data(), pp, stability::plane_normal(rad(90), rad(60)), 0.6, 0);
  const double ref = root([&](double q) { return excess(S, A, pp, n, 0.6, 0, q); }, 0, 60 * MPa);
  CHECK(relative("critical pressure rise", ref, r.slip, "Pa") <= 1e-9);
  CHECK(relative("table value", 25.1152 * MPa, r.slip, "Pa") <= 5e-6);
}
TEST_CASE("T1.4 exact solution against a scan with bisection on 4000 random states, injection and depletion") {
  std::mt19937_64 rng(1);
  auto u = [&](double a, double b) { return a + (b - a) * static_cast<double>(rng() >> 11) * 0x1.0p-53; };
  for (int dir : {1, -1}) {
    double worst = 0;
    int found = 0, differ = 0;
    for (int k = 0; k < 4000; ++k) {
      const double s3 = u(15, 30), a1 = u(0, 12), a2 = u(0, 12), p = u(8, 0.7 * s3), az = u(0, 180);
      const auto S = tensor((s3 + std::max(a1, a2)) * MPa, s3 * MPa, (s3 + u(0, 12)) * MPa, az);
      const Vec3 n = stability::plane_normal(rad(u(0, 360)), rad(u(5, 90)));
      const double mu = u(0.2, 0.9), c = u(0, 2) * MPa, g = u(0, 1);
      const std::array<double, 6> A{g, g, 0, 0, 0, 0};
      auto f = [&](double q) { return excess(S, A, p * MPa, n, mu, c, dir * q); };
      const double got = std::fabs(stability::critical_pressure(S.data(), A.data(), p * MPa, n, mu, c, dir).slip);
      double ref = std::numeric_limits<double>::infinity();
      if (f(0) >= 0) ref = 0;
      for (int i = 1; i <= 1600 && std::isinf(ref); ++i)
        if (f(i * 0.05 * MPa) >= 0) ref = root(f, (i - 1) * 0.05 * MPa, i * 0.05 * MPa);
      if (std::isinf(ref)) { differ += !(got >= 79.9 * MPa); continue; }
      ++found;
      worst = std::max(worst, std::fabs(got - ref) / MPa);
    }
    std::printf("  %s: %d states reach slip within 80 MPa, largest difference %.3g MPa, %d states differ\n", dir > 0 ? "injection" : "depletion", found, worst, differ);
    CHECK(found > (dir > 0 ? 1000 : 400));  // the comparison covers enough states (depletion reaches slip less often)
    CHECK(worst <= 1e-6);
    CHECK(differ == 0);
  }
}

namespace {
/// One planar fault (strike 000, dip 60 east) in a flat model with a regime of stress gradients.
std::string stability_text(const std::string& stress_extra, const std::string& friction = "0.6", const std::string& extra = "") {
  using namespace v2fx;
  std::string fault = planar_fault("F1", "1", "[5000, 5000] m", "1300 m", "0 deg", "60 deg", "100000 m", "max: " + q("100 m"), "dip_slip");
  const std::string free = "upper_tip: {rule: free}";  // the fault stops at 900 m: at the surface every stress is zero
  fault.replace(fault.find(free), free.size(), "upper_tip: {rule: depth, depth: " + q("900 m") + "}");
  return model_yaml(fault, "", {1000, 1200, 1400, 1600},
                    "stress:\n  regime: {sv_gradient: " + q("22.5 MPa/km") + ", shmax_ratio: " + q("0.85 ratio") + ", shmin_ratio: " + q("0.72 ratio") + ", shmax_azimuth: " +
                        q("20 deg") + "}\n  pore_pressure_gradient: " + q("10 MPa/km") + "\n  friction: " + q(friction + " ratio") + "\n" + stress_extra + extra);
}
std::string change(double mpa, double path) {
  return "  pressure_change: {delta: " + v2fx::q(fmt_fixed(mpa, 2) + " MPa") + ", stress_path: " + v2fx::q(fmt_fixed(path, 2) + " ratio") + "}\n";
}
}  // namespace
TEST_CASE("T1.5 fault stability in a model: injection and depletion, strength per fault, check C45") {
  using namespace v2fx;
  const Vec3 n{std::sin(rad(60)), 0, std::cos(rad(60))};
  const double z = 1300, sv = 22.5e3 * z, sH = 0.85 * sv, sh = 0.72 * sv, pp = 10e3 * z;
  const auto S = tensor(sH, sh, sv, 20);
  int reached = 0;
  for (auto [delta, path] : {std::pair{5.0, 0.6}, {-8.0, 0.6}, {-8.0, 0.98}}) {
    desc::Description d;
    auto m = build_text(stability_text(change(delta, path)), &d);
    const auto p = repr::fault_rock_at(*m, 0, {5000, 5000, -z}, fault_rock_input(d, *m), stress_input(d, *m));
    const double dir = delta < 0 ? -1 : 1;
    const std::array<double, 6> A{path, path, 0, 0, 0, 0};
    const double lim = delta < 0 ? pp : 100 * MPa;
    auto reach = [&](const std::array<double, 6>& a) {
      auto f = [&](double x) { return excess(S, a, pp, n, 0.6, 0, dir * x); };
      for (int i = 1; i <= 4000; ++i)
        if (f(lim * i / 4000) >= 0) return dir * root(f, lim * (i - 1) / 4000, lim * i / 4000);
      return kNaN;
    };
    const double want = reach(A);
    std::printf("  change %+.0f MPa, path %.2f: slip at %.4f MPa, opening at %.4f MPa, first %d, margin %.4f MPa, total stress held %.4f MPa\n", delta, path, p.dp_slip / MPa, p.dp_open / MPa,
                p.first, p.margin / MPa, p.dp_held / MPa);
    if (std::isfinite(want)) {
      ++reached;
      CHECK(relative("slip along the path", want, p.dp_slip, "Pa") <= 1e-9);
      CHECK_NEAR(p.margin, std::fabs(p.dp_first) - std::fabs(delta) * MPa, 1e-3);
      CHECK(p.first == 1);
    } else {
      CHECK(p.first == 0);
      CHECK(p.missing.find("never reached") != std::string::npos);
    }
    if (delta > 0) CHECK(relative("total stress held", p.dp, p.dp_held, "Pa") <= 1e-9);
    const auto r = checks_for(*m, d);
    const auto* c = find_check(r, "C45", "F1");
    REQUIRE(c != nullptr);
    std::printf("  C45: %s\n", c->detail.c_str());
    CHECK(c->passed);
  }
  CHECK(reached == 2);  // injection, and depletion with the steep path; the gentle one never slips
  // the entry of a fault replaces the model's friction and cohesion
  desc::Description d;
  auto m = build_text(stability_text("  faults: [{fault: F1, friction: " + q("0.3 ratio") + ", cohesion: " + q("1 MPa") + "}]\n"), &d);
  const auto p = repr::fault_rock_at(*m, 0, {5000, 5000, -z}, fault_rock_input(d, *m), stress_input(d, *m));
  CHECK_NEAR(p.dp, p.sigma_n - pp - (p.tau - 1e6) / 0.3, 1e-3);
  CHECK(find_check(checks_for(*m, d), "C45") == nullptr);
}
TEST_CASE("T1.6 a sweep of SHmax and friction reports the range and the worst case of every fault") {
  using namespace v2fx;
  const std::string key = "Stability F1: smallest change to slip or opening, along the stress path";
  const fs::path dir = fs::path(stxtest::tmp_dir()) / "gm_sweep";
  fs::remove_all(dir);
  fs::create_directories(dir);
  const std::string text = stability_text(change(5, 0.6), "0.6",
      "uncertainty:\n  members: " + q("24 ordinal") + "\n  seed: " + q("20261223 ordinal") + "\n  parameters:\n    - {path: stress.regime.shmax_azimuth, distribution: uniform, min: " +
      q("0 deg") + ", max: " + q("180 deg") + "}\n    - {path: stress.friction, distribution: uniform, min: " + q("0.5 ratio") + ", max: " + q("0.7 ratio") + "}\n");
  std::ofstream(dir / "model.yaml") << text;
  unc::EnsembleOptions o;
  o.figures = false;
  const auto r = unc::run_ensemble(dir / "model.yaml", dir / "out", o);
  const unc::KeyStats* s = nullptr;
  for (auto& k : r.stats)
    if (k.key == key) s = &k;
  REQUIRE(s != nullptr);
  double lo = 1e300, hi = -1e300;
  for (auto& m : r.members)
    for (auto& [k, v] : m.keys)
      if (k == key) { lo = std::min(lo, v); hi = std::max(hi, v); }
  std::printf("  smallest change to slip over the sweep: %.2f to %.2f MPa\n", lo, hi);
  CHECK(lo > 0);
  CHECK(hi > lo + 0.5);
}

// ------------------------------------------------------------------ T2 pressure (GM-5)
TEST_CASE("T2.1 one-dimensional drainage: pressure at the sealed base") {
  for (Shape shape : {Shape::Hexahedra, Shape::Prisms, Shape::Tetrahedra}) {
    const double h = 10, D = 1e-6;
    VolumeMesh m;
    add_box(m, {0, 1}, {0, 1}, linspace(0, h, 41), shape);
    flow::Input in;
    in.mesh = &m;
    in.permeability.assign(m.cells(), iso(D));
    in.storage.assign(m.cells(), 1.0);
    in.viscosity = 1;
    in.initial.assign(m.nodes.size(), 1.0);
    for (int n : nodes_where(m, [&](const Vec3& p) { return p.z > h - 1e-9; })) in.fixed.push_back({n, 0.0});
    in.end = 0.2 * h * h / D;
    in.first_step = in.longest_step = in.end / 400;
    const auto r = flow::run(in);
    double s = 0;
    for (int k = 0; k < 50; ++k) s += 4 / kPiGm / (2 * k + 1) * (k % 2 ? -1 : 1) * std::exp(-std::pow((2 * k + 1) * kPiGm / 2, 2) * 0.2);
    CHECK_NEAR(s, 0.772312, 1e-6);
    CHECK(r.converged);
    CHECK(relative(shape_name(shape), s, r.pressure.at(0), "p/p0") <= 0.005);
  }
}
TEST_CASE("T2.2 T2.3 injection of 1 Mt/yr for 30 days: Theis solution and mass balance") {
  for (Shape shape : {Shape::Hexahedra, Shape::Prisms, Shape::Tetrahedra}) {
    std::printf("  %s\n", shape_name(shape));
    Sector s(shape);
    s.in.end = 30 * kDay;
    const auto r = flow::run(s.in);
    CHECK(r.converged);
    for (double at : {100.0, 2000.0}) {
      const int n = s.node_near(at);
      CHECK(relative("pressure rise", s.theis(s.radius(n), s.in.end), r.pressure.at(static_cast<std::size_t>(n)), "Pa") <= 0.02);
    }
    CHECK(relative("stored against injected volume", r.injected, r.stored + r.outflow, "m3") <= 1e-6);
    CHECK(relative("injected volume", s.q * s.angle / (2 * kPiGm) * s.in.end, r.injected, "m3") <= 1e-9);
    CHECK(*std::min_element(r.pressure.begin(), r.pressure.end()) >= 0);
  }
}
TEST_CASE("T2.4 share of a pressure drop taken by the fault rock") {
  VolumeMesh m;
  m.fault_names = {"F1"};
  auto on = [](const Vec3& p) { return std::fabs(p.x - 500) < 1e-9; };
  add_box(m, linspace(0, 500, 11), {0, 1}, {0, 1});
  tag_wall(m, 0, 0, on);
  const std::size_t c0 = m.cells();
  add_box(m, linspace(500, 1000, 11), {0, 1}, {0, 1});
  tag_wall(m, 1, c0, on);
  const auto ov = plane_overlaps(m);
  flow::Input in;
  in.mesh = &m;
  in.overlaps = &ov;
  in.permeability.assign(m.cells(), iso(K_RES * kMilliDarcy));
  in.storage.assign(m.cells(), PHI * (CW + CPP));
  in.viscosity = VISC;
  in.faults = {{KF * kMilliDarcy, TF}};
  for (int n : nodes_where(m, [](const Vec3& p) { return p.x < 1e-9; })) in.fixed.push_back({n, 1e6});
  for (int n : nodes_where(m, [](const Vec3& p) { return p.x > 1000 - 1e-9; })) in.fixed.push_back({n, 0.0});
  const auto r = flow::run(in);
  double wall[2] = {0, 0};
  int count[2] = {0, 0};
  for (auto& w : m.walls)
    for (int n : w.node) { wall[w.wall] += r.pressure.at(static_cast<std::size_t>(n)); ++count[w.wall]; }
  const double rf = TF / KF, rr = 1000 / K_RES;
  CHECK(relative("share of the drop", rf / (rf + rr), (wall[0] / count[0] - wall[1] / count[1]) / 1e6, "") <= 1e-6);
}
TEST_CASE("T2.5 pressure 20 days after shut-in") {
  for (Shape shape : {Shape::Hexahedra, Shape::Prisms, Shape::Tetrahedra}) {
    Sector s(shape);
    s.in.end = 30 * kDay;
    s.in.wells[0].schedule.push_back({10 * kDay, 0, 0});
    const auto r = flow::run(s.in);
    const int n = s.node_near(100);
    const double rn = s.radius(n);
    CHECK(relative(shape_name(shape), s.theis(rn, 30 * kDay) - s.theis(rn, 20 * kDay), r.pressure.at(static_cast<std::size_t>(n)), "Pa") <= 0.03);
  }
}
TEST_CASE("T2.6 equivalent radius of a well from the mesh around it") {
  // the infinite-lattice solutions of the two schemes: bilinear hexahedra, and prisms cut from squares (the five-point scheme)
  for (double dx : {20.0, 10.0}) {
    WellBlock h(dx, Shape::Hexahedra), p(dx, Shape::Prisms);
    CHECK(relative("hexahedra, radius / cell size", 0.1145482794, flow::equivalent_radius(h.in, 0) / dx, "") <= 0.01);
    CHECK(relative("prisms, radius / cell size", std::exp(-0.57721566490153286061) / std::sqrt(8.0), flow::equivalent_radius(p.in, 0) / dx, "") <= 0.01);
  }
}
TEST_CASE("T2.7 rate of a well held at its pressure limit") {
  WellBlock b(10.0, Shape::Hexahedra);
  const double limit = 2e6, rate = 2 * kPiGm * b.lam * WellBlock::H * limit / std::log(WellBlock::L / b.in.wells[0].radius);
  CHECK_NEAR(rate * kDay, 704.875, 1e-3);
  // zero pressure on the circle r = L: the outer nodes carry the logarithmic field of the known rate
  for (int n : nodes_where(b.m, [](const Vec3& p) { return std::max(std::fabs(p.x), std::fabs(p.y)) > WellBlock::L - 1e-9; })) {
    const auto& p = b.m.nodes[static_cast<std::size_t>(n)];
    b.in.fixed.push_back({n, rate * std::log(WellBlock::L / std::hypot(p.x, p.y)) / (2 * kPiGm * b.lam * WellBlock::H)});
  }
  b.in.wells[0].schedule = {{0, 1.0, limit}};  // the target of 1 m3/s cannot be met
  const auto r = flow::run(b.in);
  REQUIRE(!r.wells.empty() && !r.wells[0].rate.empty());
  CHECK(r.wells[0].on_limit.back());
  CHECK(relative("rate at the limit", rate * kDay, r.wells[0].rate.back() * kDay, "m3/d") <= 1e-6);
  CHECK(relative("bottom-hole pressure", limit, r.wells[0].bottom_hole.back(), "Pa") <= 1e-9);
}

// ------------------------------------------------------------------ T3 mechanics (GM-6)
TEST_CASE("T3.1 patch test on distorted cells") {
  const double A[3][3] = {{1.0e-3, .3e-3, -.2e-3}, {.1e-3, -.7e-3, .4e-3}, {.25e-3, .15e-3, .5e-3}};
  for (Shape shape : {Shape::Hexahedra, Shape::Prisms, Shape::Tetrahedra}) {
    std::mt19937_64 rng(3);
    auto u = [&] { return -0.2 + 0.4 * static_cast<double>(rng() >> 11) * 0x1.0p-53; };
    VolumeMesh m;
    add_box(m, linspace(0, 3, 4), linspace(0, 3, 4), linspace(0, 3, 4), shape);
    geomech::Input in;
    std::vector<double> ue;
    double top = 0;
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      auto& p = m.nodes[i];
      const bool inside = std::min({p.x, p.y, p.z}) > .01 && std::max({p.x, p.y, p.z}) < 2.99;
      if (inside) p = p + Vec3{u(), u(), u()};
      for (int d = 0; d < 3; ++d) {
        ue.push_back(A[d][0] * p.x + A[d][1] * p.y + A[d][2] * p.z);
        top = std::max(top, std::fabs(ue.back()));
        if (!inside) in.fixed.push_back({static_cast<int>(i), d, ue.back()});
      }
    }
    in.mesh = &m;
    in.rock.assign(m.cells(), {E, NU});
    in.linear.tolerance = 1e-14;
    const auto r = geomech::solve(in);
    double worst = 0;
    for (std::size_t i = 0; i < ue.size(); ++i) worst = std::max(worst, std::fabs(r.displacement.at(i) - ue[i]));
    std::printf("  %s: largest error / largest displacement %.3g\n", shape_name(shape), worst / top);
    CHECK(worst / top <= 1e-10);
  }
}
TEST_CASE("T3.2 stress from gravity in a column") {
  for (Shape shape : {Shape::Hexahedra, Shape::Prisms}) {
    const double rho = 2300, H = 1000;
    VolumeMesh m;
    add_box(m, {0, 100}, {0, 100}, linspace(0, H, 21), shape);
    geomech::Input in;
    in.mesh = &m;
    in.rock.assign(m.cells(), {E, NU});
    in.density.assign(m.cells(), rho);
    in.gravity = kG;
    in.fixed = rollers(m);
    const auto r = geomech::solve(in);
    const double zc = centre(m, 0).z;
    CHECK_NEAR(rho * kG * (H - zc) / MPa, 21.9989, 1e-4);
    CHECK(relative("vertical stress, bottom cell", rho * kG * (H - zc), -r.stress.at(0)[2], "Pa") <= 1e-3);
    CHECK(relative("horizontal / vertical stress", NU / (1 - NU), r.stress.at(0)[0] / r.stress.at(0)[2], "") <= 1e-6);
  }
}
TEST_CASE("T3.3 pressure rise in a wide flat reservoir: stress path and uplift") {
  for (Shape shape : {Shape::Hexahedra, Shape::Prisms, Shape::Tetrahedra}) {
    const double dp = 1e6, h = 50;
    VolumeMesh m;
    add_box(m, {0, 100}, {0, 100}, linspace(0, h, 5), shape);
    geomech::Input in;
    in.mesh = &m;
    in.rock.assign(m.cells(), {E, NU});
    in.biot.assign(m.cells(), ALPHA);
    in.pressure_change.assign(m.nodes.size(), dp);
    in.fixed = rollers(m);
    in.linear.tolerance = 1e-13;
    const auto r = geomech::solve(in);
    CHECK(relative("horizontal stress rise / pressure rise", ALPHA * (1 - 2 * NU) / (1 - NU), -r.stress.at(0)[0] / dp, "") <= 1e-8);
    double up = 0;
    for (std::size_t i = 2; i < r.displacement.size(); i += 3) up = std::max(up, r.displacement[i]);
    const double M = E * (1 - NU) / ((1 + NU) * (1 - 2 * NU));
    CHECK(relative("uplift", ALPHA * dp * h / M * 1e3, up * 1e3, "mm") <= 1e-8);
  }
}
TEST_CASE("T3.4 reservoir offset by a fault: shear on the fault (Jansen et al. 2019)") {
  const double a = 100, b = 200, nu = .15, G = 6.5e9, al = .9, p = 20e6;
  const auto zz = merged({linspace(-300, 300, 121), graded(300, 6000, 36, 12), negated(graded(300, 6000, 36, 12))});
  const auto xx = merged({linspace(-100, 100, 41), graded(100, 9000, 45, 8), negated(graded(100, 9000, 45, 8))});
  VolumeMesh m;
  add_box(m, xx, {0, 5}, zz);
  geomech::Input in;
  in.mesh = &m;
  in.rock.assign(m.cells(), {2 * G * (1 + nu), nu});
  in.biot.assign(m.cells(), al);
  double xmax = 0, zmax = 0;
  for (auto& q : m.nodes) { xmax = std::max(xmax, q.x); zmax = std::max(zmax, q.z); }
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const Vec3 q = centre(m, c);
    const bool res = (q.x < 0 && q.z > -b && q.z < a) || (q.x > 0 && q.z > -a && q.z < b);
    in.cell_pressure_change.push_back(res ? p : 0.0);
  }
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const auto& q = m.nodes[i];
    in.fixed.push_back({static_cast<int>(i), 1, 0});
    if (std::fabs(std::fabs(q.x) - xmax) < 1e-6) in.fixed.push_back({static_cast<int>(i), 0, 0});
    if (std::fabs(std::fabs(q.z) - zmax) < 1e-6) in.fixed.push_back({static_cast<int>(i), 2, 0});
  }
  const auto r = geomech::solve(in);
  const double Cs = (1 - 2 * nu) * al * p / (2 * kPiGm * (1 - nu));
  CHECK(relative("stress scale C", 2.36e6, Cs, "Pa") <= 0.005);
  std::vector<std::array<double, 3>> v;  // height, reference, computed
  double sign = 0;
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const Vec3 q = centre(m, c);
    if (std::fabs(q.x - 2.5) > .1 || std::fabs(q.z) > 298) continue;
    auto l = [&](double e) { return 6.25 + (q.z - e) * (q.z - e); };
    const double an = Cs / 2 * std::log(l(a) * l(-a) / (l(b) * l(-b)));
    v.push_back({q.z, an, r.stress.at(c)[4]});  // xz
    sign += an * v.back()[2];
  }
  REQUIRE(v.size() > 100);
  double worst = 0, big = 0, mid_ref = 0, mid = 0, near = 1e300;
  for (auto& q : v) {
    q[2] *= sign < 0 ? -1 : 1;
    if (std::fabs(std::fabs(q[0]) - a) > 15 && std::fabs(std::fabs(q[0]) - b) > 15) { worst = std::max(worst, std::fabs(q[2] - q[1])); big = std::max(big, std::fabs(q[1])); }
    if (std::fabs(q[0] - 2.5) < near) { near = std::fabs(q[0] - 2.5); mid_ref = q[1]; mid = q[2]; }
  }
  std::printf("  shear on the fault: largest difference / largest value more than 15 m from a corner %.3g\n", worst / big);
  CHECK(worst / big <= 0.03);
  CHECK(relative("shear at mid-reservoir", mid_ref, mid, "Pa") <= 0.02);
}

// ------------------------------------------------------------------ T4 frictional faults (GM-7); T4.4 to T4.7 are Stratonix's own
static void frictional_patch(double lower_dx) {
  Patch c(lower_dx);
  auto r = c.run(0);
  double most = 0;
  for (auto& f : r.faults) most = std::max(most, norm(f.slip));
  std::printf("  slip before the pressure rise: %.3g m\n", most);
  CHECK(r.converged);
  CHECK(most <= 1e-9);
  r = c.run(5e6);
  CHECK(r.converged);
  const double drop = Patch::tau0 - 0.6 * (Patch::sn0 - Patch::p0 - 5e6), G = shear_modulus();
  auto exact = [&](double x) { return 2 * (1 - NU) * drop / G * std::sqrt(std::max(Patch::a * Patch::a - x * x, 0.0)); };
  double s = 0, ref = 0, tau = 0, sn = 0, w = 0, worst = 0;
  for (auto& f : r.faults) {
    const double slip = std::fabs(f.slip.x);
    if (std::fabs(f.x.x) < 40) worst = std::max(worst, std::fabs(slip - exact(f.x.x)));
    if (std::fabs(f.x.x) > 3) continue;
    s += slip * f.area; ref += exact(f.x.x) * f.area; tau += f.shear * f.area; sn += f.normal * f.area; w += f.area;
    CHECK(f.status == geomech::FaultStatus::Slip);
  }
  REQUIRE(w > 0);
  CHECK_NEAR(exact(0) * 1e3, 15.0, 0.001);
  CHECK(relative("slip at the centre", ref / w * 1e3, s / w * 1e3, "mm") <= 0.03);
  std::printf("  slip profile: largest error within 0.8 of the half length / centre slip %.3g\n", worst / exact(0));
  CHECK(worst / exact(0) <= 0.04);
  CHECK(relative("shear traction on the patch", 4.2e6, tau / w, "Pa") <= 0.01);
  CHECK(relative("effective normal traction", 7e6, sn / w, "Pa") <= 0.01);
}
TEST_CASE("T4.1 T4.2 frictional patch, matching walls") { frictional_patch(2.0); }
TEST_CASE("T4.1n T4.2n frictional patch, walls that do not match") { frictional_patch(2.5); }

static void sliding_block(int lower_cells, double stiffness = 1e13) {
  const double dip = rad(60), mu = .6, C = 1e6, s3 = 10e6, pf = 4e6;
  auto plane = [&](double x) { return 1.0 + x * std::tan(dip); };
  VolumeMesh m;
  m.fault_names = {"F1"};
  auto on = [&](const Vec3& p) { return std::fabs(p.z - plane(p.x)) < 1e-9; };
  add_box(m, linspace(0, 1, lower_cells + 1), {0, .25, .5}, linspace(0, 1, 5), Shape::Hexahedra, [&](const Vec3& p) { return Vec3{p.x, p.y, p.z * plane(p.x)}; });
  tag_wall(m, 0, 0, on);
  const std::size_t c0 = m.cells();
  add_box(m, linspace(0, 1, 5), {0, .25, .5}, linspace(0, 1, 5), Shape::Hexahedra, [&](const Vec3& p) { return Vec3{p.x, p.y, plane(p.x) + p.z * (4 - plane(p.x))}; });
  tag_wall(m, 1, c0, on);
  const auto ov = plane_overlaps(m);
  geomech::Input in;
  in.mesh = &m;
  in.overlaps = &ov;
  in.rock.assign(m.cells(), {E, NU});
  in.force.assign(3 * m.nodes.size(), 0.0);
  static const int faces[2][4] = {{0, 3, 7, 4}, {1, 2, 6, 5}};
  for (std::size_t c = 0; c < m.cells(); ++c)  // side pressure on x = 0 and x = 1 (trapezia of equal width)
    for (int side = 0; side < 2; ++side) {
      const int* n = &m.cell_nodes[m.start[c]];
      const Vec3 p[4] = {m.nodes[static_cast<std::size_t>(n[faces[side][0]])], m.nodes[static_cast<std::size_t>(n[faces[side][1]])],
                         m.nodes[static_cast<std::size_t>(n[faces[side][2]])], m.nodes[static_cast<std::size_t>(n[faces[side][3]])]};
      if (std::fabs(p[0].x - side) > 1e-9 || std::fabs(p[1].x - side) > 1e-9) continue;
      const double area = norm(p[1] - p[0]) * 0.5 * (norm(p[3] - p[0]) + norm(p[2] - p[1]));
      for (int q : faces[side]) in.force[static_cast<std::size_t>(3 * n[q])] += (side == 0 ? 1 : -1) * s3 * area / 4;
    }
  in.fault = [=](int, const Vec3&) {
    geomech::FaultPoint f;
    f.normal_stiffness = f.shear_stiffness = stiffness;
    f.bonded = false;
    f.friction = mu;
    f.cohesion = C;
    f.pressure = pf;
    return f;
  };
  std::vector<int> top;
  std::vector<geomech::FixedDof> supports;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const auto& p = m.nodes[i];
    const int n = static_cast<int>(i);
    supports.push_back({n, 1, 0});
    if (p.z < 1e-9) supports.push_back({n, 2, 0});
    if (p.z < 1e-9 && p.x < 1e-9) supports.push_back({n, 0, 0});
    if (p.z > 4 - 1e-9) top.push_back(n);
  }
  geomech::State state;
  std::vector<double> axial;
  for (int k = 0; k < 24; ++k) {
    in.fixed = supports;
    for (int n : top) in.fixed.push_back({n, 2, -(0.0005 + (0.02 - 0.0005) * k / 23) * std::max(1.0, 4e10 / stiffness)});  // soft faults close first
    const auto r = geomech::solve(in, &state);
    CHECK(r.converged);
    double f = 0;
    for (int n : top) f += r.reaction.at(static_cast<std::size_t>(3 * n + 2));
    axial.push_back(-f / .5);
  }
  const double sb = std::sin(dip), cb = std::cos(dip);
  const double s1 = (C + mu * (s3 * sb * sb - pf) + s3 * sb * cb) / (sb * cb - mu * cb * cb);
  CHECK_NEAR(s1 / MPa, 26.2537, 1e-4);
  CHECK(relative("axial stress while sliding", s1, axial.back(), "Pa") <= 0.01);
  std::printf("  change over the last ten steps: %.3g MPa\n", std::fabs(axial.back() - axial[axial.size() - 10]) / MPa);
  CHECK(std::fabs(axial.back() - axial[axial.size() - 10]) / MPa <= 0.01);
}
TEST_CASE("T4.3 block sliding on a 60 degree plane, matching walls") { sliding_block(4); }
TEST_CASE("T4.3n block sliding on a 60 degree plane, walls that do not match") { sliding_block(3); }

/// Two cubes of 1 m, one on the other, with a horizontal fault between them; every node is moved: the lower ones not at
/// all, the upper ones by `move`. The fault then has the same jump everywhere, and the springs take all of it.
struct ShearBox {
  VolumeMesh m;
  std::vector<Overlap> ov;
  geomech::Input in;
  geomech::State state;
  geomech::FaultPoint law;
  ShearBox() {
    m.fault_names = {"F1"};
    auto on = [](const Vec3& p) { return std::fabs(p.z) < 1e-9; };
    add_box(m, linspace(0, 1, 3), linspace(0, 1, 3), {-1, 0});
    tag_wall(m, 0, 0, on);
    const std::size_t c0 = m.cells();
    add_box(m, linspace(0, 1, 4), linspace(0, 1, 4), {0, 1});
    tag_wall(m, 1, c0, on);
    ov = plane_overlaps(m);
    in.mesh = &m;
    in.overlaps = &ov;
    in.rock.assign(m.cells(), {E * 1e5, NU});  // the rock hardly gives
    law.bonded = false;
    law.normal_stiffness = law.shear_stiffness = 1e10;
    law.friction = 0.6;
    law.normal0 = 10e6;
    in.fault = [this](int, const Vec3&) { return law; };
  }
  geomech::FaultNodeResult move(const Vec3& u) {
    in.fixed.clear();
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      const bool up = m.nodes[i].z > 1 - 1e-9;
      if (!up && m.nodes[i].z > -1 + 1e-9) continue;
      for (int d = 0; d < 3; ++d) in.fixed.push_back({static_cast<int>(i), d, up ? (d == 0 ? u.x : d == 1 ? u.y : u.z) : 0.0});
    }
    const auto r = geomech::solve(in, &state);
    CHECK(r.converged);
    geomech::FaultNodeResult mean = r.faults.front();  // over the fault
    mean.normal = mean.shear = mean.opening = 0;
    mean.slip = {};
    double area = 0;
    for (auto& f : r.faults) {
      CHECK(f.status == mean.status);
      CHECK(f.shear <= f.strength * (1 + 1e-9) + 1e-3);
      area += f.area;
      mean.normal += f.normal * f.area; mean.shear += f.shear * f.area; mean.opening += f.opening * f.area; mean.slip += f.slip * f.area;
    }
    CHECK_NEAR(area, 1, 1e-9);
    return mean;
  }
};
TEST_CASE("T4.3s block sliding on a 60 degree plane, stiffnesses from 0.1 to 500 GPa/m") {
  for (double k : {1e8, 1e9, 1e10, 1e11, 5e11}) sliding_block(3, k);
}
TEST_CASE("T4.4 a fault that opens: tension up to its limit, none after, and it closes again with its slip kept") {
  ShearBox b;
  b.law.tensile = 1e6;
  b.law.cohesion = 1e6;
  auto r = b.move({0, 0, 1.05e-3});  // 10.5 MPa less than at the start
  CHECK(r.status == geomech::FaultStatus::Stick);
  CHECK_NEAR(r.normal, -0.5e6, 0.001e6);
  r = b.move({3e-3, 0, 1.2e-3});
  CHECK(r.status == geomech::FaultStatus::Open);
  CHECK(r.normal == 0);
  CHECK(r.shear == 0);
  CHECK_NEAR(r.opening, 1.2e-3, 1e-6);
  r = b.move({3e-3, 0, 1.05e-3});  // it has lost its tensile strength
  CHECK(r.status == geomech::FaultStatus::Open);
  r = b.move({3e-3, 0, 0});
  CHECK(r.status == geomech::FaultStatus::Stick);
  CHECK_NEAR(r.normal, 10e6, 0.02e6);
  CHECK_NEAR(r.slip.x, 3e-3, 1e-6);
}
TEST_CASE("T4.5 dilation: the walls part by the tangent of its angle times the slip") {
  ShearBox b;
  b.law.dilation = rad(5);
  // held at the same height: the normal stress grows until friction balances. Known answer from equation 16 with the
  // opening tan(psi) times the slip: ks (u - s) = mu (sn0 + kn tan(psi) s)
  const double u = 4e-3, kn = 1e10, t = std::tan(rad(5)), s = (kn * u - 0.6 * 10e6) / (kn + 0.6 * kn * t);
  auto r = b.move({0.5 * u, 0, 0});
  r = b.move({u, 0, 0});
  CHECK(r.status == geomech::FaultStatus::Slip);
  CHECK(relative("slip", s * 1e3, norm(r.slip) * 1e3, "mm") <= 1e-4);
  CHECK(relative("normal stress", 10e6 + kn * t * s, r.normal, "Pa") <= 1e-4);
  // raised by what the slip opens: the normal stress stays
  b.state = {};
  const double free = u - 0.6 * 10e6 / kn;
  r = b.move({u, 0, free * t});
  CHECK(relative("normal stress when free to rise", 10e6, r.normal, "Pa") <= 1e-4);
}
TEST_CASE("T4.6 friction that weakens with slip, and the cells it needs") {
  ShearBox b;
  b.law.friction_after = 0.4;
  b.law.weakening_slip = 5e-3;
  for (double u : {1e-3, 2e-3, 4e-3, 6e-3, 9e-3}) {
    const auto r = b.move({0, u, 0});
    const double s = norm(r.slip), mu = std::max(0.4, 0.6 - 0.2 * s / 5e-3);
    CHECK(r.status == geomech::FaultStatus::Slip);
    CHECK(relative("shear / normal stress", mu, r.shear / r.normal, "") <= 1e-6);
    CHECK_NEAR(s, u - mu * 10e6 / 1e10, 1e-5);
  }
  b.state = {};
  for (auto& e : b.in.rock) e.young = 1e8;  // the patch in which slip starts is now smaller than the cells
  std::string why;
  try { b.move({0, 1e-3, 0}); } catch (const std::exception& e) { why = e.what(); }
  CHECK(why.find("needs finer cells") != std::string::npos);
}
TEST_CASE("T4.7 a fault patch with more pressure than the rock presses on it opens and loses its shear stress") {
  Patch c(2.0);
  const auto r = c.run(14e6);  // 22 MPa in the fault, 20 MPa on it
  CHECK(r.converged);
  const double G = shear_modulus();
  auto shape = [&](double x) { return 2 * (1 - NU) / G * std::sqrt(std::max(Patch::a * Patch::a - x * x, 0.0)); };
  double open = 0, slip = 0, ref = 0, area = 0;
  for (auto& f : r.faults) {
    if (std::fabs(f.x.x) > 3) continue;
    CHECK(f.status == geomech::FaultStatus::Open);
    open += f.opening * f.area; slip += std::fabs(f.slip.x) * f.area; ref += shape(f.x.x) * f.area; area += f.area;
  }
  REQUIRE(area > 0);
  CHECK(relative("opening at the centre", 2e6 * ref / area * 1e3, open / area * 1e3, "mm") <= 0.03);
  CHECK(relative("slip at the centre", Patch::tau0 * ref / area * 1e3, slip / area * 1e3, "mm") <= 0.03);
}

// ------------------------------------------------------------------ T5 full physics (GM-8, GM-9)
TEST_CASE("T5.1 undrained pressure under a rigid load") {
  Mandel c;
  const auto s = c.undrained();
  CHECK_NEAR(c.p0 / MPa, 0.27881, 1e-5);
  double mean = 0;
  for (double p : s.pressure) mean += p / static_cast<double>(s.pressure.size());
  CHECK(relative("undrained pressure", c.p0, mean, "Pa") <= 1e-3);
}
TEST_CASE("T5.2 drainage of the strip: Mandel's solution and the Mandel-Cryer effect") {
  Mandel c;
  auto s = c.undrained();
  c.drain();
  double t = 0, dt = 2e-4 * c.tm;
  bool above = false;
  for (double target : {0.01, 0.1, 0.5}) {
    while (t < target * c.tm * (1 - 1e-9)) {
      const double d = std::min(dt, target * c.tm - t);
      s = geomech::coupled_step(c.in, s, d);
      t += d;
      dt = std::min(dt * 1.03, 5e-3 * c.tm);
    }
    const double got = c.mean(s.pressure, c.centre);
    CHECK(relative("centre pressure", c.p0 * mandel(target, 0, NU, c.nuu), got, "Pa") <= 0.01);
    if (target < 0.05) above = got > c.p0;
  }
  CHECK(above);
}
TEST_CASE("T5.3 fixed-stress iterations against the monolithic step") {
  Mandel c;
  const auto s = c.undrained();
  c.drain();
  const double dt = 0.02 * c.tm;
  const auto ref = geomech::coupled_step(c.in, s, dt);
  double top = 0;
  for (double p : ref.pressure) top = std::max(top, std::fabs(p));
  c.in.monolithic = false;
  for (double L : {ALPHA * ALPHA / c.K, ALPHA * ALPHA / (2 * c.K), ALPHA * ALPHA / (c.K + 4 * c.G / 3)}) {
    c.in.relaxation.assign(c.m.cells(), L);
    geomech::CoupledReport rep;
    const auto g = geomech::coupled_step(c.in, s, dt, &rep);
    double worst = 0;
    for (std::size_t i = 0; i < g.pressure.size(); ++i) worst = std::max(worst, std::fabs(g.pressure[i] - ref.pressure[i]));
    std::printf("  relaxation %.4g 1/Pa: %d iterations, difference %.3g\n", L, rep.iterations, worst / top);
    CHECK(rep.converged);
    CHECK(worst / top <= 1e-6);
  }
}
TEST_CASE("T5.4 the stabilisation term damps the pressure oscillation of undrained rock") {
  VolumeMesh m;
  add_box(m, linspace(0, 1, 9), {0, .125}, linspace(0, 1, 9));
  geomech::CoupledInput in;
  in.mechanics.mesh = in.flow.mesh = &m;
  in.mechanics.rock.assign(m.cells(), {E, NU});
  in.mechanics.biot.assign(m.cells(), 1.0);
  in.mechanics.force.assign(3 * m.nodes.size(), 0.0);
  in.flow.permeability.assign(m.cells(), iso(1e-21));
  in.flow.storage.assign(m.cells(), 0.0);
  in.flow.viscosity = VISC;
  in.monolithic = true;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const auto& p = m.nodes[i];
    const int n = static_cast<int>(i);
    if (p.x < 1e-9 || p.x > 1 - 1e-9) in.mechanics.fixed.push_back({n, 0, 0});
    in.mechanics.fixed.push_back({n, 1, 0});
    if (p.z < 1e-9) in.mechanics.fixed.push_back({n, 2, 0});
    if (p.z > 1 - 1e-9) {
      in.flow.fixed.push_back({n, 0.0});
      if (p.x <= .5 + 1e-9) in.mechanics.force[3 * i + 2] = -1e6 * .125 * .125 / 2;
    }
  }
  double rms[2] = {0, 0};
  for (int k = 0; k < 2; ++k) {
    in.stabilisation = k;
    const auto s = geomech::coupled_step(in, {std::vector<double>(3 * m.nodes.size(), 0.0), std::vector<double>(m.nodes.size(), 0.0)}, 1.0);
    std::size_t count = 0;
    for (std::size_t c = 0; c < m.cells(); ++c) {
      double mean = 0;
      for (std::size_t q = m.start[c]; q < m.start[c + 1]; ++q) mean += s.pressure[static_cast<std::size_t>(m.cell_nodes[q])] / 8;
      for (std::size_t q = m.start[c]; q < m.start[c + 1]; ++q, ++count) rms[k] += std::pow(s.pressure[static_cast<std::size_t>(m.cell_nodes[q])] - mean, 2);
    }
    rms[k] = std::sqrt(rms[k] / static_cast<double>(count));
  }
  std::printf("  rms variation within a cell: %.4g Pa without, %.4g Pa with the term (ratio %.3g)\n", rms[0], rms[1], rms[0] / rms[1]);
  CHECK(rms[0] / rms[1] >= 3);
}
TEST_CASE("T5.5 triaxial strength of Mohr-Coulomb rock at 10 MPa confinement") {
  const double phi = rad(30), Co = 8e6, s3 = 10e6, nphi = (1 + std::sin(phi)) / (1 - std::sin(phi)), ucs = 2 * Co * std::cos(phi) / (1 - std::sin(phi));
  const fem::MohrCoulomb rock{E, NU, ucs, phi, 0, 1e6};
  fem::Stress6 s{-s3, -s3, -s3, 0, 0, 0};
  for (int k = 0; k < 400; ++k) {  // axial (z) shortening at constant lateral stress: the lateral strain is found by the secant method
    auto lateral = [&](double e) { return fem::mohr_coulomb_step(rock, s, {e, e, -5e-5, 0, 0, 0}); };
    double e0 = 0, e1_ = NU * 5e-5, f0 = lateral(e0)[0] + s3, f1 = lateral(e1_)[0] + s3;
    for (int i = 0; i < 100 && std::fabs(f1) > 1e-3 && f1 != f0; ++i) {
      const double e2 = e1_ - f1 * (e1_ - e0) / (f1 - f0);
      e0 = e1_; f0 = f1; e1_ = e2; f1 = lateral(e1_)[0] + s3;
    }
    s = lateral(e1_);
  }
  CHECK_NEAR((ucs + nphi * s3) / MPa, 57.7128, 1e-4);
  CHECK(relative("axial stress at failure", ucs + nphi * s3, -s[2], "Pa") <= 1e-3);
  CHECK(relative("confinement held", s3, -s[0], "Pa") <= 1e-6);
}
TEST_CASE("T5.5b plastic rock: any strain step ends on or inside the yield surface, edges and tips too, and the tangent is right") {
  std::uint64_t seed = 12345;
  auto next = [&] {  // uniform in (-1, 1)
    seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17;
    return static_cast<double>(seed >> 11) * 0x1.0p-52 - 1;
  };
  int yielded = 0, edges = 0, tips = 0;
  double out_by = 0, off = 0, turned = 0;
  for (int k = 0; k < 20000; ++k) {
    const fem::MohrCoulomb rock{E, NU, k % 5 == 0 ? 0.0 : 10e6, rad(k % 7 == 0 ? 0 : 30), rad(k % 3 == 0 ? 0 : 10), 2e6};
    const double p = -20e6 * std::fabs(next());
    fem::Stress6 s{p, p, p, 0, 0, 0}, e;
    for (double& v : e) v = 3e-3 * next();
    if (k % 4 == 0) e[1] = e[2], e[3] = e[4] = e[5] = 0;  // two equal stresses
    if (k % 11 == 0) e = {4e-3, 4e-3, 4e-3, 0, 0, 0};     // pulled apart in all directions
    fem::Matrix6 C;
    bool plastic = false;
    const auto r = fem::mohr_coulomb_step(rock, s, e, &C, &plastic);
    out_by = std::max(out_by, fem::mohr_coulomb_excess(rock, r));
    if (!plastic) continue;
    ++yielded;
    edges += k % 4 == 0;
    tips += k % 11 == 0;
    // a second step without strain changes nothing
    const auto again = fem::mohr_coulomb_step(rock, r, {0, 0, 0, 0, 0, 0});
    for (std::size_t i = 0; i < 6; ++i) turned = std::max(turned, std::fabs(again[i] - r[i]));
    if (k % 4 == 0 || k % 11 == 0) continue;
    // the tangent against small differences; not across a corner of the surface, where it jumps
    double worst = 0;
    bool smooth = true;
    for (std::size_t j = 0; j < 6; ++j) {
      auto up = e, down = e;
      up[j] += 1e-9;
      down[j] -= 1e-9;
      fem::Matrix6 Cu, Cd;
      const auto a = fem::mohr_coulomb_step(rock, s, up, &Cu), b = fem::mohr_coulomb_step(rock, s, down, &Cd);
      for (std::size_t i = 0; i < 6; ++i) {
        smooth = smooth && std::fabs(Cu[i][j] - Cd[i][j]) <= 1e-3 * E;
        worst = std::max(worst, std::fabs((a[i] - b[i]) / 2e-9 - C[i][j]) / E);
      }
    }
    if (smooth) off = std::max(off, worst);
  }
  std::printf("  %d of 20000 steps yield (%d near edges, %d at tips); beyond the surface by at most %.3g Pa; a second step moves it by %.3g Pa; tangent off by %.3g of E\n", yielded, edges, tips, out_by, turned, off);
  CHECK(yielded > 5000);
  CHECK(edges > 100);
  CHECK(tips > 100);
  CHECK(out_by <= 0.1);
  CHECK(turned <= 0.1);
  CHECK(off <= 1e-3);
}
TEST_CASE("T5.5c a block of plastic rock carries its triaxial strength, on distorted cells") {
  VolumeMesh m;
  add_box(m, linspace(0, 1, 4), linspace(0, 1, 4), linspace(0, 1, 4), Shape::Hexahedra, [](const Vec3& p) {
    const double b = 16 * p.x * (1 - p.x) * p.y * (1 - p.y) * p.z * (1 - p.z) * 4;
    return Vec3{p.x + 0.05 * b, p.y - 0.04 * b, p.z + 0.06 * b};
  });
  const double N = 3, ucs = 10e6, s3 = 10e6;
  geomech::Plasticity plastic;
  plastic.strength.assign(m.cells(), {0, 0, ucs, rad(30), rad(10), 1e6});
  plastic.before = [&](std::size_t, const Vec3&) { return fem::Stress6{-s3, -s3, -s3, 0, 0, 0}; };
  geomech::Input in;
  in.mesh = &m;
  in.rock.assign(m.cells(), {E, NU});
  in.plastic = &plastic;
  geomech::State state;
  double top = 0;
  for (double e : {0.001, 0.003, 0.006, 0.01}) {
    in.fixed.clear();
    std::vector<int> loaded;
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      const Vec3& p = m.nodes[i];
      const int n = static_cast<int>(i);
      if (p.x < 1e-9) in.fixed.push_back({n, 0, 0});
      if (p.y < 1e-9) in.fixed.push_back({n, 1, 0});
      if (p.z < 1e-9) in.fixed.push_back({n, 2, 0});
      if (p.z > 1 - 1e-9) { in.fixed.push_back({n, 2, -e}); loaded.push_back(n); }
    }
    const auto r = geomech::solve(in, &state);
    CHECK(r.converged);
    std::printf("  shortening %.1f %%: %d Newton steps, %d iterations\n", 100 * e, r.newton_iterations, r.linear_iterations);
    top = 0;
    for (int n : loaded) top -= r.reaction[3 * static_cast<std::size_t>(n) + 2];
    for (std::size_t c = 0; c < m.cells(); ++c) CHECK(std::fabs(r.stress[c][0]) <= 1);  // the sides stay free
  }
  CHECK(relative("axial stress at failure", N * s3 + ucs, s3 + top, "Pa") <= 1e-6);
}
/// Largest difference of a tangent from small differences of the stress, over Young's modulus.
template <class F> double tangent_error(F step, const fem::Stress6& e, double h = 1e-9) {
  fem::Matrix6 C, other;
  step(e, C);
  double worst = 0;
  for (std::size_t j = 0; j < 6; ++j) {
    auto up = e, down = e;
    up[j] += h;
    down[j] -= h;
    const fem::Stress6 a = step(up, other), b = step(down, other);
    for (std::size_t i = 0; i < 6; ++i) worst = std::max(worst, std::fabs((a[i] - b[i]) / (2 * h) - C[i][j]) / E);
  }
  return worst;
}
TEST_CASE("T5.5f strength that falls with strain: the force over the slip does not depend on the size of the cells") {
  // a column of cubes sheared at its top; one cell can yield. Known: shear stress = peak - (peak - rest) slip / slip0,
  // and movement of the top = stress x height / G + slip
  const double height = 10, peak = 4e6, rest = 1e6, slip0 = 0.02;
  const fem::MohrCoulomb rock{0, 0, 2 * peak, 0, 0, 100e6};  // without friction: bears half its UCS in shear
  for (int n : {5, 10, 20}) {
    const double h = height / n;
    VolumeMesh m;
    add_box(m, {0, h}, {0, h}, linspace(0, height, n + 1));
    geomech::Plasticity plastic;
    plastic.strength.assign(m.cells(), {});
    plastic.softening.assign(m.cells(), {});
    plastic.strength[2] = rock;
    plastic.softening[2] = {2 * rest, 0, fem::softening_strain(slip0, h)};
    auto full = rock;
    full.young = E;
    full.poisson = NU;
    CHECK(h < fem::softening_cell_limit(full, plastic.softening[2], slip0, 0));
    plastic.before = [&](std::size_t, const Vec3&) { return fem::Stress6{-20e6, -20e6, -20e6, 0, 0, 0}; };
    geomech::Input in;
    in.mesh = &m;
    in.rock.assign(m.cells(), {E, NU});
    in.plastic = &plastic;
    geomech::State state;
    double worst = 0;
    for (double slip : {0.0, 0.004, 0.01, 0.016, 0.03}) {
      const double tau = slip < slip0 ? peak - (peak - rest) * slip / slip0 : rest, move = tau * height / shear_modulus() + slip;
      in.fixed.clear();
      for (std::size_t i = 0; i < m.nodes.size(); ++i) {
        const int k = static_cast<int>(i);
        const double z = m.nodes[i].z;
        in.fixed.push_back({k, 1, 0});
        in.fixed.push_back({k, 2, 0});
        if (z < 1e-9) in.fixed.push_back({k, 0, 0});
        if (z > height - 1e-9) in.fixed.push_back({k, 0, move});
      }
      const auto r = geomech::solve(in, &state);
      CHECK(r.converged);
      for (std::size_t c = 0; c < m.cells(); ++c) worst = std::max(worst, std::fabs(r.stress[c][4] / tau - 1));
    }
    std::printf("  %d cells of %.1f m: shear stress off by at most %.3g of it\n", n, h, worst);
    CHECK(worst <= 1e-3);
  }
  // the tangent
  auto full = rock;
  full.young = E; full.poisson = NU; full.ucs = 10e6; full.friction_angle = rad(30); full.dilation_angle = rad(8);
  const fem::Softening s{4e6, rad(22), 4e-3};
  const double off = tangent_error([&](const fem::Stress6& e, fem::Matrix6& C) { double so_far = 5e-4; return fem::softening_step(full, s, {-10e6, -8e6, -25e6, 1e6, 2e6, 0}, e, so_far, &C); }, {8e-4, 3e-4, -9e-4, 2e-4, 5e-4, -3e-4});
  std::printf("  tangent off by %.3g of E\n", off);
  CHECK(off <= 1e-3);
}
TEST_CASE("T5.5g rock that compacts: loss of volume under equal stress, and strength in a drained triaxial test (Cam-Clay)") {
  const fem::CamClay clay{1.2, 20e6, 0.02, 0};
  CHECK_NEAR(fem::cam_clay_start({1.2, 0, 0.02, 1.5}, {-20e6, -20e6, -20e6, 0, 0, 0}), 30e6, 1);
  const double K = E / (3 * (1 - 2 * NU)), G = shear_modulus();
  // equal stress on all sides beyond the yield pressure: compaction c ln(p / p0)
  double yield = clay.yield_pressure;
  fem::Stress6 s{-10e6, -10e6, -10e6, 0, 0, 0};
  double volume = 0;
  while (-s[0] < 60e6) { s = fem::cam_clay_step(clay, E, NU, s, {-1e-4, -1e-4, -1e-4, 0, 0, 0}, yield); volume += 3e-4; }
  const double p = -(s[0] + s[1] + s[2]) / 3;
  CHECK(relative("compaction at equal stress", (p - 10e6) / K + clay.compressibility * std::log(p / clay.yield_pressure), volume, "-") <= 1e-9);
  // the sides held at 20 MPa while the rock is shortened: ends where q = slope x p, that is q = 3 slope 20 MPa / (3 - slope)
  s = {-20e6, -20e6, -20e6, 0, 0, 0};
  yield = clay.yield_pressure;
  double side = 0;
  for (int k = 0; k < 4000; ++k) {
    fem::Stress6 now;
    double after = yield;
    for (int it = 0; it < 60; ++it) {  // the sideways strain that keeps the side stress
      fem::Matrix6 C;
      after = yield;
      now = fem::cam_clay_step(clay, E, NU, s, {side, side, -1e-4, 0, 0, 0}, after, &C);
      const double miss = now[0] + 20e6;
      if (std::fabs(miss) < 1e-3) break;
      side -= miss / (C[0][0] + C[0][1]);
    }
    s = now;
    yield = after;
    CHECK(std::fabs(s[0] + 20e6) < 1);
  }
  CHECK(relative("size of the shear stress at failure", 3 * clay.slope * 20e6 / (3 - clay.slope), s[0] - s[2], "Pa") <= 1e-3);
  CHECK(std::fabs(fem::cam_clay_excess(clay, s, yield)) <= 1e-6);
  // tangents: compacting, and swelling on the other side of the top of the ellipse
  for (const fem::Stress6& from : {fem::Stress6{-15e6, -14e6, -24e6, 1e6, 0, 2e6}, fem::Stress6{-3e6, -4e6, -9e6, 1e6, 0, 1e6}}) {
    bool yields = false;
    double y = clay.yield_pressure;
    const fem::Stress6 e{2e-4, 1e-4, -9e-4, 1e-4, -2e-4, 3e-4};
    fem::cam_clay_step(clay, E, NU, from, e, y, nullptr, &yields);
    CHECK(yields);
    const double off = tangent_error([&](const fem::Stress6& x, fem::Matrix6& C) { double z = clay.yield_pressure; return fem::cam_clay_step(clay, E, NU, from, x, z, &C); }, e);
    std::printf("  yield pressure %.2f -> %.2f MPa; tangent off by %.3g of E\n", clay.yield_pressure / 1e6, y / 1e6, off);
    CHECK(off <= 1e-4);
  }
  (void)G;
  // a block, pressed from above without sideways strain by falling pressure: as the single point
  VolumeMesh m;
  add_box(m, linspace(0, 1, 3), linspace(0, 1, 3), linspace(0, 1, 3));
  geomech::Plasticity plastic;
  plastic.strength.assign(m.cells(), {});
  plastic.compacting.assign(m.cells(), clay);
  plastic.before = [&](std::size_t, const Vec3&) { return fem::Stress6{-12e6, -12e6, -18e6, 0, 0, 0}; };
  geomech::Input in;
  in.mesh = &m;
  in.rock.assign(m.cells(), {E, NU});
  in.biot.assign(m.cells(), 1.0);
  in.plastic = &plastic;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const Vec3& q = m.nodes[i];
    const int n = static_cast<int>(i);
    if (q.x < 1e-9 || q.x > 1 - 1e-9) in.fixed.push_back({n, 0, 0});
    if (q.y < 1e-9 || q.y > 1 - 1e-9) in.fixed.push_back({n, 1, 0});
    if (q.z < 1e-9) in.fixed.push_back({n, 2, 0});
  }
  geomech::State state;
  geomech::Result r;
  s = {-12e6, -12e6, -18e6, 0, 0, 0};
  yield = clay.yield_pressure;
  double down = 0;
  for (double drop : {5e6, 10e6, 15e6}) {
    in.cell_pressure_change.assign(m.cells(), -drop);
    r = geomech::solve(in, &state);
    CHECK(r.converged);
    double e = 0, after = yield;
    fem::Stress6 now;
    for (int it = 0; it < 100; ++it) {
      fem::Matrix6 C;
      after = yield;
      now = fem::cam_clay_step(clay, E, NU, s, {0, 0, e, 0, 0, 0}, after, &C);
      const double miss = now[2] + 18e6 + drop;
      if (std::fabs(miss) < 1e-3) break;
      e -= miss / C[2][2];
    }
    s = now;
    yield = after;
    down += e;
  }
  double top = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) top = std::min(top, r.displacement[3 * i + 2]);
  CHECK(relative("compaction of a block by depletion", 1e3 * down, 1e3 * top, "mm") <= 1e-6);
  CHECK(relative("plastic part of it", clay.compressibility * std::log(yield / clay.yield_pressure), r.compaction[0], "-") <= 1e-6);
}
TEST_CASE("T5.5h salt that creeps: shear stress at held strain, and shortening under a held load") {
  const fem::Creep salt{1e-10, 10e6, 5};
  const double G = shear_modulus(), q0 = 12e6, year = 3.15576e7;
  // strain held: q^(1 - n) = q0^(1 - n) + (n - 1) 3 G rate t / stress^n
  const double t = 5 * year;
  auto known = [&](double time) { return salt.stress * std::pow(std::pow(q0 / salt.stress, 1 - salt.exponent) + (salt.exponent - 1) * 3 * G * salt.rate * time / salt.stress, 1 / (1 - salt.exponent)); };
  double error[2];
  for (int fine : {0, 1}) {
    fem::Stress6 s{-30e6 + q0 / 3, -30e6 + q0 / 3, -30e6 - 2 * q0 / 3, 0, 0, 0};
    double now = 0;
    int steps = 0;
    while (now < t) {
      const double dt = std::min(t - now, (fine ? 0.05 : 0.2) * std::max(fem::creep_time(salt, E, NU, s), now));
      s = fem::creep_step(salt, E, NU, s, {0, 0, 0, 0, 0, 0}, dt);
      now += dt;
      ++steps;
    }
    const double q = s[0] - s[2];
    std::printf("  shear stress after 5 years: known %.6f, got %.6f MPa in %d steps\n", known(t) / 1e6, q / 1e6, steps);
    error[fine] = std::fabs(q / known(t) - 1);
    CHECK_NEAR(s[0] + s[1] + s[2], -90e6, 1);  // the mean stress stays
  }
  CHECK(error[0] <= 0.03);
  CHECK(error[1] <= 0.01);
  // a block under a load of 12 MPa from above, free at the sides: shortens at rate x (12 / 10)^5
  VolumeMesh m;
  add_box(m, linspace(0, 1, 3), linspace(0, 1, 3), linspace(0, 1, 3));
  geomech::Plasticity plastic;
  plastic.strength.assign(m.cells(), {});
  plastic.creep.assign(m.cells(), salt);
  plastic.before = [&](std::size_t, const Vec3&) { return fem::Stress6{0, 0, 0, 0, 0, 0}; };
  geomech::Input in;
  in.mesh = &m;
  in.rock.assign(m.cells(), {E, NU});
  in.plastic = &plastic;
  std::vector<fem::OuterFace> top;
  for (auto& f : fem::outer_faces(m))
    if (f.normal.z > 0.5) top.push_back(f);
  in.force = fem::surface_force(m, top, [&](const fem::OuterFace&, const Vec3&) { return Vec3{0, 0, -q0}; });
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const Vec3& p = m.nodes[i];
    const int n = static_cast<int>(i);
    if (p.x < 1e-9) in.fixed.push_back({n, 0, 0});
    if (p.y < 1e-9) in.fixed.push_back({n, 1, 0});
    if (p.z < 1e-9) in.fixed.push_back({n, 2, 0});
  }
  geomech::State state;
  geomech::Result r = geomech::solve(in, &state);  // the load, in no time
  CHECK(r.converged);
  for (int k = 0; k < 4; ++k) {
    in.time_step = year;
    r = geomech::solve(in, &state);
    CHECK(r.converged);
    CHECK(r.yields[0] == 0);
  }
  double down = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) down = std::max(down, -r.displacement[3 * i + 2]);
  CHECK(relative("shortening after 4 years", q0 / E + 4 * year * salt.rate * std::pow(1.2, 5), down, "-") <= 1e-6);
  const double off = tangent_error([&](const fem::Stress6& e, fem::Matrix6& C) { return fem::creep_step(salt, E, NU, {-15e6, -14e6, -24e6, 1e6, 0, 2e6}, e, year, &C); }, {2e-4, 1e-4, -9e-4, 1e-4, -2e-4, 3e-4});
  std::printf("  tangent off by %.3g of E\n", off);
  CHECK(off <= 1e-5);
}
TEST_CASE("T5.5i layered rock: stiffness of a sample cut at an angle to its layers, on distorted cells") {
  // known (from the compliances): 1 / E(b) = cos^4 b / Ea + sin^4 b / E + sin^2 b cos^2 b (1 / Ga - 2 nua / Ea), b from the
  // load to the normal of the layers
  const double Ea = 0.5 * E, nua = 0.2, Ga = 0.3 * E;
  for (double deg : {0.0, 30.0, 45.0, 90.0}) {
    const double b = rad(deg), s = std::sin(b), c = std::cos(b);
    VolumeMesh m;
    add_box(m, linspace(0, 1, 3), linspace(0, 1, 3), linspace(0, 1, 3), Shape::Hexahedra, [](const Vec3& p) {
      const double w = 64 * p.x * (1 - p.x) * p.y * (1 - p.y) * p.z * (1 - p.z);
      return Vec3{p.x + 0.08 * w, p.y - 0.06 * w, p.z + 0.07 * w};
    });
    geomech::Input in;
    in.mesh = &m;
    in.rock.assign(m.cells(), {E, NU});
    in.layered.assign(m.cells(), {Ea, nua, Ga, {s * std::cos(0.4), s * std::sin(0.4), c}});
    const double load = 10e6;
    in.force = fem::surface_force(m, fem::outer_faces(m), [&](const fem::OuterFace& f, const Vec3&) { return Vec3{0, 0, std::fabs(f.normal.z) > 0.5 ? -load * f.normal.z : 0}; });
    int a = 0, bx = 0, by = 0;  // three corners that only stop the block from moving as a whole
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      const Vec3& p = m.nodes[i];
      if (norm(p) < 1e-9) a = static_cast<int>(i);
      if (norm(p - Vec3{1, 0, 0}) < 1e-9) bx = static_cast<int>(i);
      if (norm(p - Vec3{0, 1, 0}) < 1e-9) by = static_cast<int>(i);
    }
    in.fixed = {{a, 0, 0}, {a, 1, 0}, {a, 2, 0}, {bx, 1, 0}, {bx, 2, 0}, {by, 2, 0}};
    const auto r = geomech::solve(in);
    const double known = load * (c * c * c * c / Ea + s * s * s * s / E + s * s * c * c * (1 / Ga - 2 * nua / Ea));
    std::printf("  layers at %.0f degrees:\n", deg);
    for (std::size_t k = 0; k < m.cells(); ++k) CHECK_NEAR(-r.strain[k][2], known, 1e-8 * known);
    CHECK(relative("shortening", 1e6 * known, -1e6 * r.strain[0][2], "1e-6") <= 1e-8);
    CHECK(relative("stress", -load, r.stress[0][2], "Pa") <= 1e-8);
    // heated without load it swells evenly, however stiff each direction is
    in.force.clear();
    in.expansion.assign(m.cells(), 1e-5);
    in.temperature_change.assign(m.cells(), 20);
    const auto hot = geomech::solve(in);
    for (std::size_t k = 0; k < 3; ++k) CHECK_NEAR(hot.strain[1][k], 2e-4, 1e-10);
    CHECK_NEAR(hot.stress[1][0], 0, 1);
  }
  // equal constants in both directions: the same as rock without layers
  const auto same = fem::layered_stiffness(E, NU, {E, NU, shear_modulus(), normalized(Vec3{1, 2, 3})});
  CHECK_NEAR(same[0][0], E * (1 - NU) / ((1 + NU) * (1 - 2 * NU)), 1e-3);
  CHECK_NEAR(same[0][3], 0, 1e-3);
  CHECK_NEAR(same[4][4], shear_modulus(), 1e-3);
  CHECK_NEAR(fem::layered_bulk(E, NU, {E, NU, shear_modulus(), {0, 0, 1}}), E / (3 * (1 - 2 * NU)), 1e-3);
  CHECK(fem::layered_error(E, 0.2, {0.2 * E, 0.6, 0.1 * E, {0, 0, 1}}).find("poisson_across") != std::string::npos);
}
TEST_CASE("T5.5e pressure brings rock to its strength by the total stress less the pressure, whatever Biot's coefficient") {
  VolumeMesh m;
  add_box(m, linspace(0, 1, 3), linspace(0, 1, 3), linspace(0, 1, 3));
  geomech::Plasticity plastic;
  plastic.strength.assign(m.cells(), {0, 0, 10e6, rad(30), 0, 0});
  plastic.before = [&](std::size_t, const Vec3&) { return fem::Stress6{-20e6, -20e6, -45e6, 0, 0, 0}; };  // fails when 45 - p = 3 (20 - p) + 10
  geomech::Input in;
  in.mesh = &m;
  in.rock.assign(m.cells(), {E, NU});
  in.biot.assign(m.cells(), 0.6);
  in.plastic = &plastic;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const Vec3& p = m.nodes[i];
    const int n = static_cast<int>(i);
    if (p.x < 1e-9) in.fixed.push_back({n, 0, 0});
    if (p.y < 1e-9) in.fixed.push_back({n, 1, 0});
    if (p.z < 1e-9) in.fixed.push_back({n, 2, 0});
  }
  in.cell_pressure_change.assign(m.cells(), 12.45e6);
  auto r = geomech::solve(in);
  CHECK(r.converged);
  for (char y : r.yields) CHECK(y == 0);
  in.cell_pressure_change.assign(m.cells(), 12.55e6);  // the load stays: nothing can carry it any more
  r = geomech::solve(in);
  CHECK(!r.converged);
}
TEST_CASE("T5.5d plastic zone around a circular opening, equal stress far away") {
  // known: radius a ((2 / (N + 1)) (p0 + S) / (pi + S))^(1 / (N - 1)) with S = UCS / (N - 1)
  const double a = 1, p0 = 20e6, pi = 1e6, ucs = 5e6, N = 3, far = 60;
  VolumeMesh m;
  add_box(m, graded(1, far, 60, 0.03), linspace(0, 1, 19), {0, 0.2}, Shape::Hexahedra, [](const Vec3& p) {
    const double t = p.y * kPiGm / 2;
    return Vec3{p.x * std::cos(t), p.x * std::sin(t), p.z};
  });
  geomech::Plasticity plastic;
  plastic.strength.assign(m.cells(), {0, 0, ucs, rad(30), 0, 0});
  plastic.before = [&](std::size_t, const Vec3&) { return fem::Stress6{-p0, -p0, -p0, 0, 0, 0}; };
  geomech::Input in;
  in.mesh = &m;
  in.rock.assign(m.cells(), {E, NU});
  in.plastic = &plastic;
  std::vector<fem::OuterFace> wall;
  for (auto& f : fem::outer_faces(m)) {
    const Vec3& p = m.nodes[static_cast<std::size_t>(f.node[0])];
    if (std::fabs(f.normal.z) < 0.5 && std::hypot(p.x, p.y) < 1.001 && std::fabs(std::hypot(m.nodes[static_cast<std::size_t>(f.node[2])].x, m.nodes[static_cast<std::size_t>(f.node[2])].y) - 1) < 1e-6) wall.push_back(f);
  }
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const Vec3& p = m.nodes[i];
    const int n = static_cast<int>(i);
    in.fixed.push_back({n, 2, 0});
    if (p.x < 1e-9) in.fixed.push_back({n, 0, 0});
    if (p.y < 1e-9) in.fixed.push_back({n, 1, 0});
  }
  geomech::State state;
  geomech::Result r;
  const auto open = fem::surface_force(m, wall, [&](const fem::OuterFace& f, const Vec3&) { return f.normal * (p0 - pi); });
  for (double part : {0.4, 0.6, 0.8, 0.9, 1.0}) {
    in.force = open;
    for (double& v : in.force) v *= part;
    r = geomech::solve(in, &state);
    CHECK(r.converged);
    std::printf("  %.0f %% of the support gone: %d Newton steps, %d iterations\n", 100 * part, r.newton_iterations, r.linear_iterations);
  }
  const double S = ucs / (N - 1), radius = a * std::pow(2 / (N + 1) * (p0 + S) / (pi + S), 1 / (N - 1));
  // the area that yields, as the radius of a circle
  double area = 0;
  for (std::size_t c = 0; c < m.cells(); ++c)
    if (r.plastic_strain[c] > 0) area += cell_volume(m, c) / 0.2;
  CHECK(relative("radius of the plastic zone", radius, std::sqrt(4 * area / kPiGm + 1), "m") <= 0.03);
  // hoop and radial stress in the zone: s_t + S = N (s_r + S), s_r + S = (pi + S) (r / a)^(N - 1)
  double worst = 0;
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const Vec3 q = centre(m, c);
    const double at = std::hypot(q.x, q.y), cs = q.x / at, sn = q.y / at;
    if (at > 0.9 * radius) continue;
    const double sx = p0 - r.stress[c][0], sy = p0 - r.stress[c][1], sxy = -r.stress[c][3], radial = sx * cs * cs + sy * sn * sn + 2 * sxy * sn * cs;
    worst = std::max(worst, std::fabs(radial - ((pi + S) * std::pow(at / a, N - 1) - S)) / p0);
  }
  std::printf("  radial stress in the plastic zone: largest difference over the stress far away %.3g\n", worst);
  CHECK(worst <= 0.02);
}
TEST_CASE("T5.6 horizontal stress change for 20 K cooling") {
  VolumeMesh m;
  add_box(m, {0, 1}, {0, 1}, {0, 1});
  geomech::Input in;
  in.mesh = &m;
  in.rock.assign(1, {E, NU});
  in.expansion.assign(1, 1e-5);
  in.temperature_change.assign(1, -20);
  in.fixed = rollers(m);
  in.linear.tolerance = 1e-14;
  const auto r = geomech::solve(in);
  CHECK(relative("horizontal stress change", E * 1e-5 * -20 / (1 - NU), -r.stress.at(0)[0], "Pa") <= 1e-9);
}
TEST_CASE("T5.6b heat carried by water along a column") {
  // Water of another temperature is fed in at x = 0, and the rock there conducts. Known (van Genuchten and Alves 1982, inflow
  // given): 1/2 erfc(a) + sqrt(v^2 t / pi D) exp(-a^2) - 1/2 (1 + v x / D + v^2 t / D) exp(v x / D) erfc(b), with
  // a, b = (x -+ v t) / 2 sqrt(D t)
  const double length = 200, q = 1e-6, rock = 2.5e6, water = 4.2e6, lambda = 2.5, v = q * water / rock, D = lambda / rock, end = 60 / v;
  double error[2] = {0, 0};
  for (int fine : {0, 1}) {
    const int cells = fine ? 800 : 200;
    VolumeMesh m;
    add_box(m, linspace(0, length, cells + 1), {0, 1}, {0, 1});
    flow::Input in;
    in.mesh = &m;
    in.permeability.assign(m.cells(), iso(1e-13));
    in.storage.assign(m.cells(), 1e-12);
    in.viscosity = VISC;
    flow::Well w;
    w.name = "inlet";
    w.nodes = nodes_where(m, [](const Vec3& p) { return p.x < 1e-9; });
    w.share.assign(4, 0.25);
    w.schedule = {{0, q, 0}};
    in.wells = {w};
    for (int k : nodes_where(m, [&](const Vec3& p) { return p.x > length - 1e-9; })) in.fixed.push_back({k, 0.0});
    in.end = end;
    in.output_times = {end};
    in.first_step = end / (fine ? 800 : 200);
    flow::Heat h;
    h.capacity.assign(m.cells(), rock);
    h.conductivity.assign(m.cells(), lambda);
    h.fluid_capacity = water;
    h.initial.assign(m.nodes.size(), 90.0);
    h.injected = {30.0};
    in.heat = &h;
    const auto r = flow::run(in);
    CHECK(r.converged);
    REQUIRE(r.warmer.size() == 1);
    CHECK(r.coldest >= -60 - 1e-6);
    CHECK(r.warmest <= 1e-6);
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      const double x = m.nodes[i].x, w2 = 2 * std::sqrt(D * end);
      const double lo = (x - v * end) / w2, hi = (x + v * end) / w2;
      const double known = -60 * (0.5 * std::erfc(lo) + std::sqrt(v * v * end / (kPiGm * D)) * std::exp(-lo * lo) - 0.5 * (1 + v * x / D + v * v * end / D) * std::exp(v * x / D) * std::erfc(hi));
      if (x < 0.9 * length) error[fine] = std::max(error[fine], std::fabs(r.warmer[0][i] - known) / 60);
    }
  }
  std::printf("  largest error of the temperature over the difference of 60 K: %.3g, with cells and steps a quarter of the size %.3g\n", error[0], error[1]);
  CHECK(error[1] <= 0.05);
  CHECK(error[1] <= 0.4 * error[0]);
}
TEST_CASE("T5.6c the steady temperature of the ground does not change without flow, and flow up a warm ground cools or warms it by the known amount") {
  // a column of 100 m with 3 K per 100 m; water moves up through it for a short time: change = -(C_w / C) q dT/dz t inside
  VolumeMesh m;
  add_box(m, {0, 1}, {0, 1}, linspace(-100, 0, 51));
  flow::Input in;
  in.mesh = &m;
  in.permeability.assign(m.cells(), iso(1e-13));
  in.storage.assign(m.cells(), 1e-13);
  in.viscosity = VISC;
  flow::Heat h;
  h.capacity.assign(m.cells(), 2.5e6);
  h.conductivity.assign(m.cells(), 1e-6);
  h.fluid_capacity = 4.2e6;
  for (auto& p : m.nodes) h.initial.push_back(10 - 0.03 * p.z);
  for (int moves : {0, 1}) {
    in.wells.clear();
    h.injected.clear();
    if (moves) {
      flow::Well w;
      w.name = "below";
      w.nodes = nodes_where(m, [](const Vec3& p) { return p.z < -100 + 1e-9; });
      w.share.assign(4, 0.25);
      w.schedule = {{0, 1e-7, 0}};
      in.wells = {w};
      h.injected = {13.0};
    }
    in.fixed.clear();
    for (int k : nodes_where(m, [](const Vec3& p) { return p.z > -1e-9; })) in.fixed.push_back({k, 0.0});
    in.end = 1e7;
    in.output_times = {1e7};
    in.first_step = 1e5;
    in.heat = &h;
    const auto r = flow::run(in);
    CHECK(r.converged);
    const double known = moves ? 4.2e6 / 2.5e6 * 1e-7 * 0.03 * 1e7 : 0;
    double worst = 0;
    for (std::size_t i = 0; i < m.nodes.size(); ++i)
      if (std::fabs(m.nodes[i].z + 50) < 30) worst = std::max(worst, std::fabs(r.warmer.at(0)[i] - known));
    std::printf("  %s: known change %.4f K, largest difference %.2g K\n", moves ? "with flow" : "without flow", known, worst);
    CHECK(worst <= 1e-3 * known + 1e-12);
  }
}
TEST_CASE("T5.7 CO2 front in one-dimensional displacement (Welge)") {
  const flow::Corey c{.2, .2, 3, 2, .4};
  const double mg = 5e-5;
  auto fg = [&](double S) {
    const double e = std::clamp((1 - S - c.residual_water) / (1 - c.residual_water), 0.0, 1.0), g = std::clamp(S / (1 - c.residual_water), 0.0, 1.0);
    const double lw = std::pow(e, c.exponent_water) / VISC, lg = c.end_gas * std::pow(g, c.exponent_gas) / mg;
    return lg / (lg + lw);
  };
  double best = 0, front = 0;
  for (int i = 1; i <= 400000; ++i) {
    const double S = i * (1 - c.residual_water) / 400000;
    if (fg(S) / S > best) { best = fg(S) / S; front = S; }
  }
  CHECK_NEAR(front, 0.30137, 1e-4);
  const int n = 2000;
  VolumeMesh m;
  add_box(m, linspace(0, 1, n + 1), {0, 1}, {0, 1});
  flow::TwoPhaseInput in;
  in.mesh = &m;
  in.permeability.assign(m.cells(), iso(K_RES * kMilliDarcy));
  in.porosity.assign(m.cells(), PHI);
  in.curves = {c};
  in.viscosity_water = VISC;
  in.viscosity_gas = mg;
  in.density_water = 1000;
  in.density_gas = 700;
  const double rate = 1e-6;  // m3/s through 1 m2
  for (int k : nodes_where(m, [](const Vec3& p) { return p.x < 1e-9; })) in.gas_injection.push_back({k, rate / 4});
  for (int k : nodes_where(m, [](const Vec3& p) { return p.x > 1 - 1e-9; })) in.fixed.push_back({k, 0.0});
  in.end = 0.4 / best * PHI / rate;  // the front has then moved 0.4 of the column
  in.longest_step = in.end / 800;    // it passes one cell in a step
  const auto r = flow::run_two_phase(in);
  double at = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i)
    if (r.gas_saturation.at(i) > front / 2) at = std::max(at, m.nodes[i].x);
  CHECK(relative("front position", 0.4, at, "of the column") <= 0.01);
  CHECK(relative("CO2 volume", r.injected, r.in_place + r.produced, "m3") <= 1e-9);
}

/// A sealed upright column of cells of one size, 10 m x 10 m, with its top at 0.
VolumeMesh column(double height, int n) {
  VolumeMesh m;
  add_box(m, {0, 10}, {0, 10}, linspace(-height, 0, n + 1));
  return m;
}
/// Brooks-Corey rock for CO2 and brine.
flow::Corey rock_curves(double entry, double trapped = 0) {
  flow::Corey c{.2, trapped, 4, 2, .5};
  c.entry_pressure = entry;
  c.pore_index = 2;
  return c;
}
flow::TwoPhaseInput upright(const VolumeMesh& m) {
  flow::TwoPhaseInput in;
  in.mesh = &m;
  in.permeability.assign(m.cells(), iso(100 * kMilliDarcy));
  in.porosity.assign(m.cells(), 0.2);
  in.viscosity_water = 6e-4;
  in.viscosity_gas = 5e-5;
  in.density_water = 1020;
  in.density_gas = 620;
  in.gravity = 9.81;
  in.storage.assign(m.cells(), 1e-10);
  for (auto& p : m.nodes) in.initial.push_back(20e6 - 1020 * 9.81 * p.z);
  return in;
}
TEST_CASE("T5.7b CO2 at rest under a seal: its saturation follows from height and capillary pressure") {
  const auto m = column(50, 50);
  auto in = upright(m);
  in.curves = {rock_curves(50e3)};
  in.curves[0].exponent_water = 3;
  // CO2 mixed evenly at the start; it rises and settles
  in.initial_gas.assign(m.nodes.size(), 0.1);
  in.end = 30000 * kYear;
  const auto r = flow::run_two_phase(in);
  CHECK(r.converged);
  std::printf("  %d steps, %d Newton steps; CO2 without account %.2g of it, brine %.2g\n", r.steps, r.newton_iterations, r.balance_gas, r.balance_water);
  CHECK(r.balance_gas <= 1e-9);
  // known: capillary pressure = (1020 - 620) g x height above some level; the level from one node
  auto pc = [&](double s) { return 50e3 / std::sqrt(1 - s / 0.8); };
  double level = 0, top = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i)
    if (std::fabs(m.nodes[i].z + 10) < 1e-6) level = -10 - pc(r.gas_saturation[i]) / (400 * 9.81);
  double worst = 0;
  int seen = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i) {
    const double z = m.nodes[i].z, want = 400 * 9.81 * (z - level);
    top = std::max(top, r.gas_saturation[i]);
    if (want < 1.1 * 50e3) { if (want < 0.8 * 50e3) CHECK(r.gas_saturation[i] < 0.02); continue; }
    const double known = 0.8 * (1 - std::pow(50e3 / want, 2));
    worst = std::max(worst, std::fabs(r.gas_saturation[i] - known));
    ++seen;
  }
  std::printf("  level %.2f m, saturation at the top %.3f, off by at most %.4f at %d nodes\n", level, top, worst, seen);
  CHECK(seen > 30);
  CHECK(worst <= 0.01);
}
TEST_CASE("T5.7c a tighter rock holds CO2 back up to its entry pressure") {
  // 20 m of sand under 20 m of a tighter rock. CO2 is fed in half way up the sand, whose brine can leave at the base; the
  // column in the sand then presses with up to 400 g x 20 m = 80 kPa
  const auto m = column(40, 40);
  for (bool strong : {true, false}) {
    auto in = upright(m);
    in.curves = {rock_curves(5e3), rock_curves(strong ? 200e3 : 20e3)};
    for (std::size_t c = 0; c < m.cells(); ++c) {
      in.rock.push_back(m.nodes[static_cast<std::size_t>(m.cell_nodes[m.start[c]])].z > -20.5 ? 1 : 0);
      if (in.rock.back()) in.permeability[c] = iso(1 * kMilliDarcy);
    }
    for (int k : nodes_where(m, [](const Vec3& p) { return std::fabs(p.z + 30) < 0.1; })) in.gas_injection.push_back({k, 250.0 / 4 / (100 * kYear)});  // 250 m3 in 100 years
    for (int k : nodes_where(m, [](const Vec3& p) { return p.z > -0.1 || p.z < -39.9; })) in.fixed.push_back({k, in.initial[static_cast<std::size_t>(k)]});
    in.end = 100 * kYear;
    const auto r = flow::run_two_phase(in);
    CHECK(r.converged);
    double above = 0, below = 0;
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      if (m.nodes[i].z > -19.5 && m.nodes[i].z < -0.5) above = std::max(above, r.gas_saturation[i]);
      if (m.nodes[i].z < -19.5) below = std::max(below, r.gas_saturation[i]);
    }
    std::printf("  entry pressure %.0f kPa: largest saturation below %.3f, above %.3g; without account %.2g\n", strong ? 200.0 : 20.0, below, above, r.balance_gas);
    CHECK(r.balance_gas <= 1e-9);
    CHECK(below > 0.3);
    if (strong) CHECK(above == 0);  // the column presses with less than 0.1 MPa
    else CHECK(above > 0.05);
  }
}
TEST_CASE("T5.7d trapping: brine that follows CO2 leaves the share behind that Land (1968) gives") {
  VolumeMesh m;
  add_box(m, linspace(0, 100, 51), {0, 10}, {0, 10});
  flow::TwoPhaseInput in;
  in.mesh = &m;
  in.permeability.assign(m.cells(), iso(100 * kMilliDarcy));
  in.porosity.assign(m.cells(), 0.2);
  in.curves = {{.2, .3, 3, 2, .5}};
  in.viscosity_water = 6e-4;
  in.viscosity_gas = 5e-5;
  in.density_water = 1020;
  in.density_gas = 620;
  in.initial_gas.assign(m.nodes.size(), 0.6);
  // brine pressed through from the left; what lies outside there holds brine alone
  for (int k : nodes_where(m, [](const Vec3& p) { return p.x < 1e-9; })) { in.fixed.push_back({k, 2e6}); in.initial_gas[static_cast<std::size_t>(k)] = 0; }
  for (int k : nodes_where(m, [](const Vec3& p) { return p.x > 100 - 1e-9; })) in.fixed.push_back({k, 0.0});
  in.end = 60 * kYear;
  const auto r = flow::run_two_phase(in);
  CHECK(r.converged);
  const double C = 1 / 0.3 - 1 / 0.8, known = 0.6 / (1 + C * 0.6);
  double middle = 0;
  for (std::size_t i = 0; i < m.nodes.size(); ++i)
    if (std::fabs(m.nodes[i].x - 20) < 1e-9) middle = r.gas_saturation[i];
  CHECK(relative("saturation left behind", known, middle, "-") <= 0.02);
}
TEST_CASE("T5.7e fault rock holds CO2 back up to its own entry pressure, and lets brine through") {
  VolumeMesh m;
  m.fault_names = {"F1"};
  add_box(m, linspace(0, 50, 11), {0, 10}, {0, 10});
  const std::size_t second = m.cells();
  add_box(m, linspace(50, 100, 11), {0, 5, 10}, {0, 5, 10});
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const int* n = &m.cell_nodes[m.start[c]];
    const bool right = c >= second;
    std::vector<int> face;
    for (int k = 0; k < 8; ++k)
      if (std::fabs(m.nodes[static_cast<std::size_t>(n[k])].x - 50) < 1e-9) face.push_back(n[k]);
    if (face.size() != 4) continue;
    // around the face
    std::sort(face.begin(), face.end(), [&](int a, int b) {
      const Vec3 &p = m.nodes[static_cast<std::size_t>(a)], &q = m.nodes[static_cast<std::size_t>(b)];
      return std::make_pair(p.z, p.y) < std::make_pair(q.z, q.y);
    });
    m.walls.push_back({0, right ? 1 : 0, {face[0], face[1], face[3], face[2]}, static_cast<int>(c)});
  }
  const auto ov = plane_overlaps(m);
  for (double entry : {3e6, 30e3}) {
    flow::TwoPhaseInput in;
    in.mesh = &m;
    in.overlaps = &ov;
    in.permeability.assign(m.cells(), iso(100 * kMilliDarcy));
    in.porosity.assign(m.cells(), 0.2);
    in.curves = {rock_curves(2e3)};
    in.fault_curves = {rock_curves(entry)};
    in.fault_rock = [](int, const Vec3&) { return flow::FaultRock{0.1 * kMilliDarcy, 0.5, 0}; };
    in.viscosity_water = 6e-4;
    in.viscosity_gas = 5e-5;
    in.density_water = 1020;
    in.density_gas = 620;
    // fed in between two open ends; only a few 0.1 MPa build up, so that one of the two faults must stay closed for ever
    for (int k : nodes_where(m, [](const Vec3& p) { return std::fabs(p.x - 25) < 1e-6; })) in.gas_injection.push_back({k, 6000.0 / 4 / kYear});
    for (int k : nodes_where(m, [](const Vec3& p) { return p.x < 1e-9 || p.x > 100 - 1e-9; })) in.fixed.push_back({k, 0.0});
    in.end = 10 * kYear;
    in.output_times = {in.end};
    const auto r = flow::run_two_phase(in);
    CHECK(r.converged);
    REQUIRE(r.at_times.size() == 1);
    double across = 0, before = 0;
    for (std::size_t i = 0; i < m.nodes.size(); ++i) {
      if (m.nodes[i].x > 50.1) across = std::max(across, r.gas_saturation[i]);
      if (m.nodes[i].x < 49.9) before = std::max(before, r.gas_saturation[i]);
    }
    std::printf("  entry pressure of the fault %.0f kPa: saturation before it %.3f, behind it %.3g; %.3g kg through the fault\n", entry / 1e3, before, across, r.at_times[0].through_fault[0]);
    CHECK(r.balance_gas <= 1e-9);
    if (entry > 1e6) { CHECK(across == 0); CHECK(r.at_times[0].through_fault[0] == 0); }
    else {
      CHECK(across > 0.01);
      double behind = 0;  // what went through is behind the fault, or left the block
      for (std::size_t c = second; c < m.cells(); ++c) behind += r.at_times[0].cell_free[c] + r.at_times[0].cell_trapped[c];
      CHECK(behind > 0);
      CHECK(behind <= r.at_times[0].through_fault[0] * (1 + 1e-6));
    }
  }
}
TEST_CASE("T5.7f two fluids that are alike give the pressure of one fluid, with a well, its limit, and a tighter layer") {
  VolumeMesh m;
  add_box(m, linspace(-1000, 1000, 21), linspace(-1000, 1000, 21), linspace(-40, 0, 5));
  std::vector<std::array<double, 3>> k;
  std::vector<double> storage, phi;
  for (std::size_t c = 0; c < m.cells(); ++c) {
    const bool tight = m.nodes[static_cast<std::size_t>(m.cell_nodes[m.start[c]])].z > -10.5;
    k.push_back({(tight ? 1 : 100) * kMilliDarcy, (tight ? 1 : 100) * kMilliDarcy, (tight ? 0.1 : 10) * kMilliDarcy});
    storage.push_back(1e-9);
    phi.push_back(0.2);
  }
  flow::Well w;
  w.name = "W";
  w.nodes = nodes_where(m, [](const Vec3& p) { return std::fabs(p.x) < 1e-6 && std::fabs(p.y) < 1e-6 && p.z < -9.9; });
  w.share.assign(w.nodes.size(), 1.0 / static_cast<double>(w.nodes.size()));
  w.radius = 0.1;
  const double cf = 4e-10, year = kYear;
  for (double limit : {0.0, 1.5e6}) {
    flow::Input one;
    one.mesh = &m;
    one.permeability = k;
    one.viscosity = 5e-4;
    one.at_corners = true;
    for (std::size_t c = 0; c < m.cells(); ++c) one.storage.push_back(storage[c] + phi[c] * cf);
    w.schedule = {{0, 0.01, limit}, {0.5 * year, 0, limit}};
    one.wells = {w};
    one.end = year;
    one.first_step = 3600;
    one.growth = 1.3;
    one.longest_step = year / 40;
    one.output_times = {0.5 * year, year};
    const auto a = flow::run(one);
    flow::TwoPhaseInput two;
    two.mesh = &m;
    two.permeability = k;
    two.porosity = phi;
    two.storage = storage;
    two.curves = {{0, 0, 1, 1, 1}};  // straight curves up to 1: the sum of the mobilities is always the same
    two.water = two.gas = {{0}, {1000}, {5e-4}, cf};
    w.schedule = {{0, 10, limit}, {0.5 * year, 0, limit}};  // kg/s
    two.wells = {w};
    two.end = year;
    two.first_step = 3600;
    two.longest_step = year / 40;
    two.output_times = {0.5 * year, year};
    const auto b = flow::run_two_phase(two);
    CHECK(b.converged);
    REQUIRE(b.at_times.size() == 2);
    for (std::size_t t = 0; t < 2; ++t) {
      double worst = 0, most = 0;
      for (std::size_t i = 0; i < m.nodes.size(); ++i) {
        worst = std::max(worst, std::fabs(b.at_times[t].change[i] - a.at_times[t][i]));
        most = std::max(most, std::fabs(a.at_times[t][i]));
      }
      std::printf("  limit %.1f MPa, after %.1f years: largest pressure %.4f MPa, difference %.3g of it; %.4g kg in, one fluid %.4g\n", limit / 1e6, t ? 1.0 : 0.5, most / 1e6, worst / most, b.at_times[t].injected, 1000 * a.injected);
      CHECK(worst <= 0.02 * most);
    }
    CHECK_NEAR(b.at_times[1].injected, 1000 * a.injected, 0.01 * 1000 * a.injected);
    CHECK(b.balance_gas <= 1e-9);
  }
}

STX_TEST_MAIN()
