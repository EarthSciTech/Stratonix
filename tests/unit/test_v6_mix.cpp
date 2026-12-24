// Gas that dissolves, single gases and mixtures, in the two-fluid solver (STX-TN-20 section 5): equations with known answers.
#include <cstdio>

#include "gm_fixture.hpp"
#include "stratonix/engines/fluidprops.hpp"

using namespace stratonix;
using namespace gmfx;
using fluidprops::Amounts;

namespace {
constexpr double kT = 330, kSalt = 1.0;
/// Cells in a row, one square metre across.
VolumeMesh row(double length, int n) {
  VolumeMesh m;
  add_box(m, linspace(0, length, n + 1), {0, 1}, {0, 1});
  return m;
}
struct Setup {
  VolumeMesh m;
  flow::GasMix mix;
  flow::TwoPhaseInput in;
  Setup(VolumeMesh mesh, double pressure, const flow::Corey& c) : m(std::move(mesh)) {
    mix.temperature.assign(m.nodes.size(), kT);
    mix.molality = kSalt;
    in.permeability.assign(m.cells(), iso(1000 * kMilliDarcy));
    in.porosity.assign(m.cells(), 0.2);
    in.curves = {c};
    in.initial.assign(m.nodes.size(), pressure);
  }
  flow::TwoPhaseResult run() { in.mesh = &m; in.mix = &mix; return flow::run_two_phase(in); }
};
flow::Well feed(const VolumeMesh& m, double at, double rate) {  // over the nodes at a distance
  flow::Well w;
  w.name = "W";
  w.nodes = nodes_where(m, [at](const Vec3& p) { return std::fabs(p.x - at) < 1e-9; });
  w.share.assign(w.nodes.size(), 1.0 / static_cast<double>(w.nodes.size()));
  w.schedule = {{0, rate, 0}};
  return w;
}
double worst_of(const std::vector<double>& v, double known) { double w = 0; for (double x : v) w = std::max(w, std::fabs(x - known)); return w; }
}  // namespace

TEST_CASE("D1 gas in a closed box dissolves until the brine holds all it can") {
  const double P = 1.5e7;
  for (int g = 0; g < fluidprops::kGases; ++g) {
    Setup s(row(10, 10), P, {.2, .3, 3, 2, 1e-12});  // the gas itself stays
    s.mix.initial[static_cast<std::size_t>(g)] = 1;
    s.in.initial_gas.assign(s.m.nodes.size(), 0.3);
    s.in.end = kYear;
    // brine without gas at the start: the gas nodes hold saturated brine already, so nothing changes
    auto r = s.run();
    CHECK(r.converged && worst_of(r.gas_saturation, 0.3) < 1e-9);
    // half of the box holds brine alone; gas goes over by diffusion until all of it is full
    s.mix.diffusion.assign(s.m.cells(), 1e-5);
    for (std::size_t i = 0; i < s.m.nodes.size(); ++i)
      if (s.m.nodes[i].x > 5 + 1e-9) s.in.initial_gas[i] = 0;
    s.in.end = 2000 * kYear;
    s.in.output_times = {s.in.end};
    s.in.storage.assign(s.m.cells(), 1e-9);
    r = s.run();
    CHECK(r.converged);
    const auto& q = r.at_times.back();
    std::printf("  %s: %d steps, %d Newton steps, share in the brine off by %.2g, without account %.2g; dissolved %.4g of %.4g kg\n", fluidprops::name(g), r.steps, r.newton_iterations, worst_of(q.dissolved_share, 1), r.balance_gas, q.dissolved, q.in_place);
    CHECK(worst_of(q.dissolved_share, 1) < 1e-3);
    CHECK(r.balance_gas < 1e-9);
    // what the far end holds, at its pressure, against the library
    std::size_t far = 0;
    for (std::size_t i = 0; i < s.m.nodes.size(); ++i)
      if (s.m.nodes[i].x > 10 - 1e-9) far = i;
    Amounts y{};
    y[static_cast<std::size_t>(g)] = 1;
    const auto want = fluidprops::dissolve(y, q.gas_pressure[far], kT, kSalt).dissolved[static_cast<std::size_t>(g)];
    const auto w = fluidprops::brine(q.water_pressure[far], kT, kSalt);
    double cell = q.cell_dissolved.back() / (1 * 0.2 * (1 + 1e-9 / 0.2 * (q.water_pressure[far] - P)));  // kg per m3 of pores of the last cell, brine alone
    const double kg = want * fluidprops::molar_mass(g) * (1 - fluidprops::salt_fraction(kSalt));   // per kg of brine
    const double dense = fluidprops::density_with_gas(w.density, kSalt, [&] { Amounts a{}; a[static_cast<std::size_t>(g)] = want; return a; }(), kT);
    CHECK_NEAR(cell / (dense * kg / (1 + kg)), 1, 2e-3);
  }
}

TEST_CASE("D2 front of a gas that dissolves (Welge construction from the point of the dissolved gas)") {
  const flow::Corey c{.2, .2, 3, 2, .4};
  const double P = 1.5e7;
  for (int g : {0, 1}) {
    Amounts y{};
    y[static_cast<std::size_t>(g)] = 1;
    const auto gas = fluidprops::gas(y, P, kT);
    const auto w = fluidprops::brine(P, kT, kSalt);
    const auto sat = fluidprops::dissolve(y, gas, P, kT, kSalt);
    const double kg = sat.dissolved[static_cast<std::size_t>(g)] * fluidprops::molar_mass(g) * (1 - fluidprops::salt_fraction(kSalt));
    const double C = fluidprops::density_with_gas(w.density, kSalt, sat.dissolved, kT) * kg / (1 + kg) / gas.density;  // gas in a volume of brine over that in the same volume of gas
    auto fraction = [&](double S) {
      const double e = std::clamp((1 - S - c.residual_water) / (1 - c.residual_water), 0.0, 1.0), k = std::clamp(S / (1 - c.residual_water), 0.0, 1.0);
      const double lw = std::pow(e, c.exponent_water) / w.viscosity, lg = c.end_gas * std::pow(k, c.exponent_gas) / gas.viscosity;
      return lg / (lg + lw);
    };
    double best = 0, front = 0;
    for (int i = 1; i <= 400000; ++i) {
      const double S = i * (1 - c.residual_water) / 400000, f = fraction(S), v = (f + (1 - f) * C) / (S + (1 - S) * C);
      if (v > best) { best = v; front = S; }
    }
    Setup s(row(1, 1000), P, c);
    const double flux = 1e-7;  // m3/s of gas through 1 m2
    s.in.wells = {feed(s.m, 0, flux * gas.density)};
    s.mix.injected = {y};
    for (int k : nodes_where(s.m, [](const Vec3& p) { return p.x > 1 - 1e-9; })) s.in.fixed.push_back({k, P});
    s.in.end = 0.5 / best * 0.2 / flux;
    s.in.longest_step = s.in.end / 500;
    const auto r = s.run();
    CHECK(r.converged);
    double at = 0;
    for (std::size_t i = 0; i < s.m.nodes.size(); ++i)
      if (r.gas_saturation[i] > front / 2) at = std::max(at, s.m.nodes[i].x);
    std::printf("  %s: dissolved gas %.4f of that in the gas; front saturation %.3f; %d steps, %d Newton steps, %d repeated\n", fluidprops::name(g), C, front, r.steps, r.newton_iterations, r.repeated);
    CHECK(relative("front position", 0.5, at, "of the row") <= 0.015);
    CHECK(r.balance_gas < 1e-9 && r.balance_water < 1e-9);
  }
}

TEST_CASE("D3 a mixture settles as the balance of every single gas asks") {
  // one closed cell column with gas everywhere and brine without gas in half of it, mixed by diffusion
  const double P = 2e7;
  Setup s(row(4, 4), P, {.2, .3, 3, 2, 1e-12});
  const Amounts y{0.5, 0.3, 0.15, 0.05};
  s.mix.initial = y;
  s.mix.diffusion.assign(s.m.cells(), 1e-4);
  s.in.initial_gas.assign(s.m.nodes.size(), 0.0);
  for (std::size_t i = 0; i < s.m.nodes.size(); ++i)
    if (s.m.nodes[i].x < 1.5) s.in.initial_gas[i] = 0.4;
  s.in.end = 1000 * kYear;
  s.in.output_times = {0, s.in.end};
  s.in.storage.assign(s.m.cells(), 1e-9);
  const auto r = s.run();
  CHECK(r.converged);
  const auto& q = r.at_times.back();
  std::printf("  %d steps, %d Newton steps, %d compositions; without account %.2g, of the worst gas %.2g\n", r.steps, r.newton_iterations, r.compositions, r.balance_gas, r.balance_parts);
  CHECK(r.balance_parts < 1e-4);  // the mole fractions are solved to 1e-4 at worst
  CHECK(worst_of(q.dissolved_share, 1) < 1e-3);
  // everywhere the same gas, and in the brine what the library says for that gas
  for (std::size_t i = 1; i < s.m.nodes.size(); ++i)
    for (std::size_t g = 0; g < 4; ++g) CHECK_NEAR(q.composition[i][g], q.composition[0][g], 1e-3);
  const auto want = fluidprops::dissolve(q.composition[0], q.gas_pressure[0], kT, kSalt);
  for (std::size_t g = 0; g < 4; ++g) {
    const double kg = want.dissolved[g] * fluidprops::molar_mass(static_cast<int>(g));
    const double co2 = want.dissolved[0] * fluidprops::molar_mass(0);
    CHECK_NEAR(q.part[g].dissolved / q.part[0].dissolved / (kg / co2), 1, 5e-3);
    CHECK_NEAR((q.part[g].free + q.part[g].trapped + q.part[g].dissolved), r.at_times[0].part[g].free + r.at_times[0].part[g].trapped + r.at_times[0].part[g].dissolved, 1e-4 * (q.part[g].free + q.part[g].trapped + q.part[g].dissolved));
  }
  CHECK(q.composition[0][0] < y[0]);  // CO2 dissolves best, so less of it is left in the gas
}

TEST_CASE("D4 hydrogen pushes methane: the front between the gases moves with the gas") {
  const double P = 1.5e7, S = 0.795;  // brine a little above its residual saturation: it hardly flows
  Setup s(row(100, 200), P, {.2, 0, 2, 1, 1});
  s.mix.initial = {0, 1, 0, 0};
  s.mix.dissolves = false;
  s.in.initial_gas.assign(s.m.nodes.size(), S);
  const Amounts h{0, 0, 1, 0};
  const auto gas = fluidprops::gas(h, P, kT);
  const double flux = 1e-6;
  s.in.wells = {feed(s.m, 0, flux * gas.density)};
  s.mix.injected = {h};
  for (int k : nodes_where(s.m, [](const Vec3& p) { return p.x > 100 - 1e-9; })) s.in.fixed.push_back({k, P});
  s.in.end = 50 * 0.2 * S / flux;
  s.in.longest_step = s.in.end / 200;
  s.in.output_times = {s.in.end};
  const auto r = s.run();
  CHECK(r.converged);
  const auto& q = r.at_times.back();
  // where half of the hydrogen front is: the amount that is there over that in a unit of length
  double length = 0;
  for (std::size_t c = 0; c < s.m.cells(); ++c) {
    double part = 0;
    for (std::size_t k = s.m.start[c]; k < s.m.start[c + 1]; ++k) part += q.composition[static_cast<std::size_t>(s.m.cell_nodes[k])][2] / 8;
    length += part * 0.5;
  }
  std::printf("  %d steps, %d Newton steps, %d compositions; without account %.2g\n", r.steps, r.newton_iterations, r.compositions, r.balance_parts);
  // both gases take the volume that they have in the mixture at the front, which is not quite that of the pure ones: 1 %
  CHECK(relative("length filled by hydrogen", 50, length, "m") <= 0.01);
  CHECK(r.balance_parts < 1e-4);
  CHECK(relative("hydrogen put in", flux * gas.density * s.in.end, q.part[2].injected, "kg") <= 1e-9);
}

TEST_CASE("D5 diffusion of dissolved gas follows the error function") {
  const double P = 1.5e7;
  Setup s(row(10, 200), P, {.2, 0, 3, 2, .5});
  s.mix.initial = {0, 0, 1, 0};
  s.mix.diffusion.assign(s.m.cells(), 0.2 * 1e-9);  // porosity times 1e-9 m2/s
  s.in.initial_gas.assign(s.m.nodes.size(), 0.0);
  for (int k : nodes_where(s.m, [](const Vec3& p) { return p.x < 1e-9; })) { s.in.initial_gas[static_cast<std::size_t>(k)] = 1e-5; s.in.fixed.push_back({k, P}); }
  s.in.storage.assign(s.m.cells(), 1e-9);
  s.in.end = 60 * kYear;
  s.in.longest_step = s.in.end / 200;
  s.in.output_times = {s.in.end};
  const auto r = s.run();
  CHECK(r.converged);
  const auto& q = r.at_times.back();
  double worst = 0;
  for (std::size_t i = 0; i < s.m.nodes.size(); ++i) worst = std::max(worst, std::fabs(q.dissolved_share[i] - std::erfc(s.m.nodes[i].x / (2 * std::sqrt(1e-9 * s.in.end)))));
  std::printf("  %d steps; share in the brine off by at most %.4f\n", r.steps, worst);
  CHECK(worst < 0.01);
}

TEST_CASE("D6 without dissolution the mixture and a table of the same properties agree") {
  const double P = 1.2e7;
  const flow::Corey c{.2, .2, 3, 2, .4};
  Setup s(row(100, 100), P, c);
  s.mix.dissolves = false;
  s.mix.injected = {{1, 0, 0, 0}};
  s.in.wells = {feed(s.m, 0, 1e-5)};
  for (int k : nodes_where(s.m, [](const Vec3& p) { return p.x > 100 - 1e-9; })) s.in.fixed.push_back({k, P});
  s.in.end = 5 * kYear;
  const auto a = s.run();
  flow::TwoPhaseInput t = s.in;
  t.mix = nullptr;
  for (double p = 1.0e7; p <= 2.5e7; p += 1e5) {
    const auto g = fluidprops::gas({1, 0, 0, 0}, p, kT);
    t.gas.pressure.push_back(p);
    t.gas.density.push_back(g.density);
    t.gas.viscosity.push_back(g.viscosity);
  }
  const auto w = fluidprops::brine(P, kT, kSalt);
  t.water = {{P}, {w.density}, {w.viscosity}, w.compressibility};
  const auto b = flow::run_two_phase(t);
  double worst = 0;
  for (std::size_t i = 0; i < s.m.nodes.size(); ++i) worst = std::max(worst, std::fabs(a.gas_saturation[i] - b.gas_saturation[i]));
  std::printf("  saturations differ by at most %.2g; %d and %d steps\n", worst, a.steps, b.steps);
  CHECK(a.converged && b.converged && worst < 1e-3);
}

STX_TEST_MAIN()
