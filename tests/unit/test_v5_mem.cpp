// Release 2026.5 tests (STX-TN-18 section 15): the one-dimensional mechanical earth model - each
// method against its published formula or closed form, the borehole stresses of inclined wells,
// the rules F51 and F52, and the synthetic example with known answers.
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "../stx_test.hpp"
#include "stratonix/desc/description.hpp"
#include "stratonix/engines/mem.hpp"
#include "stratonix/package/pipeline.hpp"
#include "stratonix/repr/faultrock.hpp"

using namespace stratonix;
namespace fs = std::filesystem;

namespace {
const double kPiD = 3.14159265358979323846;
const double MPa = 1e6;
bool near(double a, double b, double rel) { return std::fabs(a - b) <= rel * std::max(1.0, std::fabs(b)); }
std::string read(const fs::path& p) {
  std::ifstream f(p, std::ios::binary);
  std::stringstream ss;
  ss << f.rdbuf();
  return ss.str();
}
/// The vertical-well case of the closed forms: SH 60, Sh 45, Sv 70, Pp 30 MPa; UCS 30 MPa,
/// friction angle 30 deg (q = 3), T0 5 MPa, Poisson's ratio 0.25.
mem::Wall vertical_case() {
  mem::Wall w;
  w.sH = 60 * MPa; w.sh = 45 * MPa; w.sv = 70 * MPa; w.pp = 30 * MPa;
  w.shmax_azimuth = 0.3;  // any azimuth: a vertical well does not depend on it
  w.inclination = 0; w.azimuth = 0;
  w.poisson = 0.25; w.ucs = 30 * MPa; w.phi = 30 * kPiD / 180; w.t0 = 5 * MPa;
  return w;
}
}  // namespace

TEST_CASE("M1 overburden: slabs from the surface and a water column") {
  std::vector<double> tvd = {100, 150, 200, 300}, rho = {2000, 2000, 2500, 2500};
  const auto sv = mem::overburden(tvd, rho, 25, 0, 2000);
  CHECK(near(sv[0], 2000 * mem::kGravity * 75, 1e-12));
  CHECK(near(sv[1], 2000 * mem::kGravity * 125, 1e-12));
  CHECK(near(sv[2], sv[1] + 2250 * mem::kGravity * 50, 1e-12));  // trapezoid across the density step
  CHECK(near(sv[3], sv[2] + 2500 * mem::kGravity * 100, 1e-12));
  const auto off = mem::overburden({1100}, {2100}, 1000, 1030 * mem::kGravity * 975, 1900);
  CHECK(near(off[0], 1030 * mem::kGravity * 975 + 1900 * mem::kGravity * 100, 1e-12));
  CHECK(std::isnan(mem::overburden({10}, {2000}, 25, 0, 2000)[0]));  // above the surface
}

TEST_CASE("M2 pore pressure: Eaton forward and inverse, Bowers") {
  const double sv = 50 * MPa, ph = 20 * MPa;
  CHECK(near(mem::eaton(sv, ph, 1.0, 3), ph, 1e-12));
  for (double pp : {20e6, 26e6, 35e6, 44e6}) CHECK(near(mem::eaton(sv, ph, mem::eaton_ratio(sv, ph, pp, 3), 3), pp, 1e-12));
  CHECK(near(mem::eaton(sv, ph, 0.8, 1.2), sv - (sv - ph) * std::pow(0.8, 1.2), 1e-12));
  CHECK(near(mem::normal_slowness(190, 55, 0.0007, 0), 190, 1e-12));
  // Bowers: V = V0 + A s^B (ft/s, psi): s = 2000 psi with A 10, B 0.8 gives V - V0 = 10 * 2000^0.8 ft/s
  const double v = (5000 + 10 * std::pow(2000.0, 0.8)) * mem::kFoot;
  CHECK(near(mem::bowers(sv, v, 5000 * mem::kFoot, 10, 0.8), sv - 2000 * mem::kPsi, 1e-9));
  CHECK(near(mem::bowers(sv, 4000 * mem::kFoot, 5000 * mem::kFoot, 10, 0.8), sv, 1e-12));
}

TEST_CASE("M3 Gardner density and the Castagna mudrock line") {
  CHECK(near(mem::gardner_density(3000), 2294.256693926084, 1e-12));
  CHECK(near(mem::castagna_vs(3000), (3.0 - 1.36) / 1.16 * 1000, 1e-12));
  CHECK(std::isnan(mem::castagna_vs(1300)));
}

TEST_CASE("M4 dynamic moduli from velocities and the static conversions") {
  const auto d = mem::dynamic_moduli(2400, 3000, 1500);
  CHECK(d.valid);
  CHECK(near(d.shear, 5.4e9, 1e-12));
  CHECK(near(d.poisson, 1.0 / 3.0, 1e-12));
  CHECK(near(d.young, 14.4e9, 1e-12));
  CHECK(!mem::dynamic_moduli(2400, 3000, 2200).valid);  // Vp/Vs below sqrt(2)
  CHECK(near(mem::eissa_kazi(20e9), 0.74 * 20e9 - 0.82e9, 1e-12));
}

TEST_CASE("M5 strength correlations at 100 us/ft (Chang et al. 2006 forms)") {
  const double dt = 100 * mem::kUsPerFt;
  CHECK(near(mem::ucs_mcnally(dt) / MPa, 32.788466936751085, 1e-9));
  CHECK(near(mem::ucs_horsrud(dt) / MPa, 20.16761610185043, 1e-9));
  CHECK(near(mem::ucs_militzer_stoll(dt) / MPa, 18.629243910761694, 1e-9));
  CHECK(near(mem::ucs_bradford(10e9) / MPa, 43.369, 1e-9));
  CHECK(near(mem::friction_lal(3000) * 180 / kPiD, 30.0, 1e-9));
}

TEST_CASE("M6 poroelastic horizontal stresses (Thiercelin and Plumb 1994)") {
  const auto h0 = mem::poroelastic(50 * MPa, 20 * MPa, 20e9, 0.25, 1.0, 0, 0);
  CHECK(near(h0.sh, 30 * MPa, 1e-12));
  CHECK(near(h0.sH, 30 * MPa, 1e-12));
  const auto h = mem::poroelastic(50 * MPa, 20 * MPa, 20e9, 0.25, 1.0, 1e-4, 3e-4);
  const double c = 20e9 / (1 - 0.0625);
  CHECK(near(h.sh, 30 * MPa + c * 1.75e-4, 1e-12));
  CHECK(near(h.sH, 30 * MPa + c * 3.25e-4, 1e-12));
  CHECK(near(mem::frictional_limit(0.6), std::pow(std::sqrt(1.36) + 0.6, 2), 1e-12));
}

TEST_CASE("M7 the strain fit recovers stated strains; a singular set is refused") {
  const double eh = 1.5e-4, eH = 5e-4;
  std::vector<mem::StrainPoint> pts;
  for (auto [sv, pp, E, nu, shmax] : std::vector<std::tuple<double, double, double, double, bool>>{
           {30e6, 14e6, 9e9, 0.22, false}, {55e6, 28e6, 14e9, 0.32, false}, {55e6, 28e6, 14e9, 0.32, true}}) {
    const auto h = mem::poroelastic(sv, pp, E, nu, 1.0, eh, eH);
    mem::StrainPoint p;
    p.shmax = shmax;
    p.measured = shmax ? h.sH : h.sh;
    p.b = nu / (1 - nu) * (sv - pp) + pp;
    p.c = E / (1 - nu * nu);
    p.poisson = nu;
    pts.push_back(p);
  }
  const auto f = mem::fit_strains(pts, true, true, 0, 0);
  CHECK(f.ok);
  CHECK(near(f.e_h, eh, 1e-9));
  CHECK(near(f.e_H, eH, 1e-9));
  for (double r : f.residual) CHECK(std::fabs(r) < 1e-3);
  // one strain fitted, the other held
  const auto f1 = mem::fit_strains({pts[0], pts[1]}, true, false, 0, eH);
  CHECK(f1.ok && near(f1.e_h, eh, 1e-9) && f1.e_H == eH);
  // two Shmin points with the same Poisson's ratio cannot separate the strains
  auto p2 = pts[0];
  p2.measured += 1e6;
  CHECK(!mem::fit_strains({pts[0], p2}, true, true, 0, 0).ok);
}

TEST_CASE("M8 vertical well: collapse and breakdown against the closed forms") {
  const auto w = vertical_case();
  const double q = 3.0;
  const double pc = (3 * w.sH - w.sh - w.ucs + (q - 1) * w.pp) / (1 + q);  // 41.25 MPa
  const double pb = 3 * w.sh - w.sH - w.pp + w.t0;                         // 50 MPa
  CHECK(near(mem::breakdown_pressure(w), pb, 1e-6));
  CHECK(near(mem::collapse_pressure(w, mem::Criterion::MohrCoulomb, 0, pb), pc, 1e-6));
  // Mogi-Coulomb accounts for the intermediate stress: never more conservative
  CHECK(mem::collapse_pressure(w, mem::Criterion::MogiCoulomb, 0, pb) <= pc * (1 + 1e-9));
  // with sigma2 = sigma3 Mogi-Coulomb is Mohr-Coulomb
  const double s3 = 10 * MPa, at = w.ucs + q * s3;
  const double lo[3] = {at * (1 - 1e-6), s3, s3}, hi[3] = {at * (1 + 1e-6), s3, s3};
  CHECK(!mem::shear_fails(lo, w.ucs, w.phi, mem::Criterion::MohrCoulomb));
  CHECK(mem::shear_fails(hi, w.ucs, w.phi, mem::Criterion::MohrCoulomb));
  CHECK(!mem::shear_fails(lo, w.ucs, w.phi, mem::Criterion::MogiCoulomb));
  CHECK(mem::shear_fails(hi, w.ucs, w.phi, mem::Criterion::MogiCoulomb));
  // an allowed breakout width lowers the collapse pressure; the width is zero above collapse
  CHECK(mem::collapse_pressure(w, mem::Criterion::MohrCoulomb, 60 * kPiD / 180, pb) < pc);
  CHECK(mem::failed_width(w, pc * 1.02, mem::Criterion::MohrCoulomb) == 0);
  CHECK(mem::failed_width(w, pc * 0.9, mem::Criterion::MohrCoulomb) > 0);
}

TEST_CASE("M9 inclined wells: inclination 0 is the vertical well; horizontal wells along SH and Sh") {
  auto w = vertical_case();
  const double pb = mem::breakdown_pressure(w), pc = mem::collapse_pressure(w, mem::Criterion::MohrCoulomb, 0, pb);
  for (double az : {0.0, 1.0, 2.5}) {
    auto v = w;
    v.azimuth = az;
    CHECK(near(mem::breakdown_pressure(v), pb, 1e-6));
    CHECK(near(mem::collapse_pressure(v, mem::Criterion::MohrCoulomb, 0, pb), pc, 1e-6));
  }
  // horizontal along SHmax: transverse stresses Sv and Sh; breakdown 3 Sh - Sv - Pp + T0 = 40 MPa
  auto a = w;
  a.inclination = kPiD / 2;
  a.azimuth = w.shmax_azimuth;
  double s[6];
  mem::borehole_stresses(a, s);
  CHECK(near(s[0], w.sv, 1e-9));
  CHECK(near(s[1], w.sh, 1e-9));
  CHECK(near(s[2], w.sH, 1e-9));
  CHECK(std::fabs(s[3]) < 1e-3 && std::fabs(s[4]) < 1e-3 && std::fabs(s[5]) < 1e-3);
  CHECK(near(mem::breakdown_pressure(a), 3 * w.sh - w.sv - w.pp + w.t0, 1e-6));
  // horizontal along Shmin: transverse stresses Sv and SH; breakdown 3 SH - Sv - Pp + T0 = 85 MPa
  auto b = a;
  b.azimuth = w.shmax_azimuth + kPiD / 2;
  CHECK(near(mem::breakdown_pressure(b), 3 * w.sH - w.sv - w.pp + w.t0, 1e-6));
  // the rotation keeps the invariants of the stress tensor
  auto c = w;
  c.inclination = 0.7;
  c.azimuth = 2.0;
  mem::borehole_stresses(c, s);
  CHECK(near(s[0] + s[1] + s[2], w.sH + w.sh + w.sv, 1e-12));
}

TEST_CASE("M10 the 3D stress field from a MEM profile") {
  repr::StressInput s;
  s.present = true;
  s.azimuth = kPiD / 2;  // SHmax east
  s.prof_z = {0, 1000, 2000};
  s.prof_sv = {0, 22e6, 46e6};
  s.prof_sh = {0, 16e6, 33e6};
  s.prof_sH = {0, 19e6, 40e6};
  s.prof_pp = {0, 10e6, 20e6};
  s.prof_deep[0] = 24e3;
  s.prof_deep[1] = 17e3;
  s.prof_deep[2] = 21e3;
  s.prof_deep[3] = 10e3;
  double S6[6], pp;
  repr::stress_at(s, 0, 1500, S6, pp);
  CHECK(near(S6[2], 34e6, 1e-12));
  CHECK(near(S6[0], 29.5e6, 1e-9));  // xx east = SHmax
  CHECK(near(S6[1], 24.5e6, 1e-9));
  CHECK(std::fabs(S6[3]) < 1);
  CHECK(near(pp, 15e6, 1e-12));
  repr::stress_at(s, 0, 2500, S6, pp);
  CHECK(near(S6[2], 46e6 + 24e3 * 500, 1e-12));
  CHECK(near(pp, 20e6 + 10e3 * 500, 1e-12));
}

TEST_CASE("M11 rules F51 and F52") {
  const fs::path ex = fs::path(stxtest::source_dir()) / "examples";
  const std::string base = read(ex / "mem_synthetic.yaml");
  CHECK(desc::validate_description_text(base, ex, nullptr).ok());
  auto has = [&](const std::string& text, const std::string& rule) {
    const auto r = desc::validate_description_text(text, ex, nullptr);
    return !r.ok() && r.text().find(rule) != std::string::npos;
  };
  auto replace = [&](std::string s, const std::string& a, const std::string& b) {
    const auto k = s.find(a);
    CHECK(k != std::string::npos);
    if (k != std::string::npos) s.replace(k, a.size(), b);
    return s;
  };
  CHECK(has(replace(base, "mem:\n  well: W1", "mem:\n  well: W9"), "F51"));
  CHECK(has(replace(base, "  from_mem: profile\n", "  from_mem: profile\n  pore_pressure_gradient: \"10 MPa/km | assumed | test\"\n"), "F52"));
  CHECK(has(replace(base, "  from_mem: profile\n",
                    "  from_mem: profile\n  regime: {sv_gradient: \"22 MPa/km | assumed | t\", shmax_ratio: \"0.9 ratio | assumed | t\", "
                    "shmin_ratio: \"0.7 ratio | assumed | t\", shmax_azimuth: \"0 deg | assumed | t\"}\n"),
            "F52"));
  const auto k0 = base.find("    shmax:\n"), k1 = base.find("    mud_weight:\n");
  CHECK(k0 != std::string::npos && k1 > k0);
  CHECK(has(base.substr(0, k0) + base.substr(k1), "F51"));                       // fit strain_max without an SHmax estimate
  CHECK(has(replace(base, "kind: MDT}", "kind: LOT}"), "F51"));                     // a kind that is not a pressure test
  CHECK(has(replace(base, "    biot: \"1 ratio | assumed | worked example\"", "    biot: \"1.4 ratio | assumed | t\""), "F51"));  // Biot above 1
}

TEST_CASE("M12 the synthetic example: known answers, checks and the 3D link") {
  const fs::path ex = fs::path(stxtest::source_dir()) / "examples" / "mem_synthetic.yaml";
  const fs::path out = fs::path(stxtest::tmp_dir()) / "v5_mem_synthetic";
  fs::remove_all(out);
  BuildOptions opt;
  opt.figures = false;
  run_build(ex, out, opt);
  const std::string rep = read(out / "mem" / "mem_report.txt"), checks = read(out / "checks_report.txt");
  CHECK(rep.find("e_h 1.5000e-04 (fitted), e_H 5.0000e-04 (fitted)") != std::string::npos);
  CHECK(checks.find("PASS  C41") != std::string::npos);
  CHECK(checks.find("PASS  C42") != std::string::npos);
  CHECK(checks.find("PASS  C43") != std::string::npos);
  CHECK(checks.find("PASS  C20") != std::string::npos);
  CHECK(read(out / "summary_table.csv").find("Stress: from the 1D MEM (profile)") != std::string::npos);
  // overburden and pore pressure at 1402.5 m MD as written by tools/make_mem_example.py
  std::ifstream f(out / "mem" / "mem_W1.csv");
  std::string line;
  std::getline(f, line);
  bool seen = false;
  while (std::getline(f, line)) {
    if (line.rfind("1402.500,", 0) != 0) continue;
    std::vector<std::string> c;
    std::stringstream ss(line);
    std::string x;
    while (std::getline(ss, x, ',')) c.push_back(x);
    CHECK(near(std::stod(c[7]), 30.6078, 2e-5));   // Sv MPa
    CHECK(near(std::stod(c[9]), 13.9139, 2e-5));   // Pp MPa
    CHECK(near(std::stod(c[18]), 21.2702, 2e-5));  // Shmin MPa
    CHECK(near(std::stod(c[19]), 24.0503, 2e-5));  // SHmax MPa
    seen = true;
  }
  CHECK(seen);
}

STX_TEST_MAIN()
