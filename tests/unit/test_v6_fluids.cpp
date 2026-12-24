// Gases, brine and dissolution (STX-TN-20): against the reference programs of the equations, against each other, and
// against measurements. The tolerances against measurements are what the note reports as the agreement reached.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>

#include "../stx_test.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/engines/fluidprops.hpp"

using namespace stratonix;
using namespace stratonix::fluidprops;

namespace {
double off(double a, double b) { return std::fabs(a / b - 1); }
Amounts pure(int gas) { Amounts y{}; y[static_cast<std::size_t>(gas)] = 1; return y; }
}  // namespace

TEST_CASE("P1 gas mixtures agree with the GERG-2008 program of NIST") {
  struct Row { double T, P; Amounts y; double density, heat, enthalpy; };
  const Row rows[] = {
      {323.15, 1e+07, {1, 0, 0, 0}, 384.317031227, 5793.71258294, -122689.813685},
      {283.15, 6e+06, {1, 0, 0, 0}, 881.872502258, 2708.86220011, -284016.910933},  // liquid
      {353.15, 3e+07, {0, 1, 0, 0}, 166.73633771, 3270.44358859, -32986.4897124},
      {313.15, 2e+07, {0, 0, 1, 0}, 13.844117974, 14732.6448777, 322359.322606},
      {373.15, 5e+07, {0, 0, 0, 1}, 54.9260595426, 5191.45330753, 549184.503792},
      {333.15, 1.5e+07, {0.8, 0.2, 0, 0}, 368.331214843, 2781.57166947, -108330.196882},
      {318.15, 2.5e+07, {0, 0.4, 0.6, 0}, 65.7238218794, 4730.63066199, 27496.919237},
      {343.15, 3e+07, {0.3, 0.3, 0.3, 0.1}, 196.452749318, 2275.64940187, -4698.73921687}};
  for (auto& r : rows) {
    const GasState g = gas(r.y, r.P, r.T);
    CHECK(off(g.density, r.density) < 1e-9);
    CHECK(off(g.heat_capacity, r.heat) < 1e-9);
    CHECK(off(g.enthalpy, r.enthalpy) < 1e-8);
    // what a pressure step does to the density
    const double h = 1e3, slope = (gas(r.y, r.P + h, r.T).density - gas(r.y, r.P - h, r.T).density) / (2 * h * r.density);
    CHECK(off(g.compressibility, slope) < 1e-5);
  }
}

TEST_CASE("P2 fugacity follows from the volume, and mixtures keep the rule of Gibbs and Duhem") {
  // d ln(phi) / dP = V / RT - 1 / P for a pure gas; for a mixture the sum weighted by the mole fractions
  for (const Amounts& y : {pure(kCarbonDioxide), pure(kHelium), Amounts{0.5, 0.2, 0.2, 0.1}})
    for (double P : {2e6, 1.2e7, 4e7}) {
      const double T = 335, h = 1e3;
      const GasState a = gas(y, P - h, T), b = gas(y, P + h, T), c = gas(y, P, T);
      double slope = 0;
      for (std::size_t k = 0; k < kGases; ++k)
        if (y[k] > 0) slope += y[k] * (b.log_fugacity[k] - a.log_fugacity[k]) / (2 * h);
      CHECK(std::fabs(slope - (c.molar_volume / (8.314472 * T) - 1 / P)) < 1e-6 / P);
    }
  const double T = 330, P = 1.5e7, e = 1e-5;
  const Amounts y{0.6, 0.3, 0, 0.1};
  Amounts up = y, down = y;
  up[0] += e; up[1] -= e; down[0] -= e; down[1] += e;
  const GasState a = gas(down, P, T), b = gas(up, P, T);
  double sum = 0;
  for (std::size_t k = 0; k < kGases; ++k) sum += y[k] * (b.log_fugacity[k] - a.log_fugacity[k]) / (2 * e);
  CHECK(std::fabs(sum) < 1e-7);
}

TEST_CASE("P3 viscosity of pure gases and of hydrogen with methane") {
  struct Row { int gas; double T, P, viscosity, tolerance; };  // CoolProp 8.1; for CO2 another equation than here (Laesecke 2017)
  for (auto& r : {Row{0, 298.15, 1e5, 14.9145, 0.01}, Row{0, 323.15, 1e7, 27.7909, 0.025}, Row{0, 373.15, 4e7, 66.9362, 0.025}, Row{1, 298.15, 1e5, 11.076, 1e-3}, Row{1, 323.15, 1e7, 14.062, 1e-3}, Row{1, 373.15, 4e7, 24.4755, 1e-3},
                  Row{2, 298.15, 1e5, 8.90029, 1e-3}, Row{2, 323.15, 1e7, 9.50986, 1e-3}, Row{2, 373.15, 4e7, 11.0752, 1e-3}, Row{3, 298.15, 1e5, 19.8456, 1e-3}, Row{3, 323.15, 1e7, 21.2743, 1e-3}, Row{3, 373.15, 4e7, 24.0989, 1e-3}})
    CHECK(off(gas(pure(r.gas), r.P, r.T).viscosity, 1e-6 * r.viscosity) < r.tolerance);
  struct Blend { double hydrogen, T, P, viscosity; };  // measured: Owuna et al. (2024), Int. J. Thermophys.
  for (auto& r : {Blend{0.1, 298.37, 29.4, 22.01}, Blend{0.1, 298.37, 10.4, 13.45}, Blend{0.1, 323.73, 14.07, 15.13}, Blend{0.1997, 298.27, 20.9, 16.65}, Blend{0.1997, 323.33, 29.35, 19.29}, Blend{0.5019, 298.37, 30.38, 15.74}, Blend{0.5019, 323.53, 15.16, 13.69}, Blend{0.5019, 323.53, 1.75, 12.43}})
    CHECK(off(gas({0, 1 - r.hydrogen, r.hydrogen, 0}, r.P * 1e6, r.T).viscosity, 1e-6 * r.viscosity) < 0.05);
}

TEST_CASE("P4 water and brine") {
  struct Row { double T, P, density, viscosity, heat, compressibility; };  // IAPWS-95 and IAPWS 2008 by CoolProp 8.1
  for (auto& r : {Row{283.15, 1e6, 1000.132, 1305.09, 4191.76, 4.76945}, Row{323.15, 2e7, 996.5319, 550.644, 4138.02, 4.19323}, Row{373.15, 5e7, 980.2695, 294.796, 4115.64, 4.20369}, Row{423.15, 7e7, 951.9303, 199.355, 4132.28, 4.70953}}) {
    const BrineState w = brine(r.P, r.T, 0);
    CHECK(off(w.density, r.density) < 2e-4);
    CHECK(off(w.viscosity, 1e-6 * r.viscosity) < 5e-4);
    CHECK(off(w.heat_capacity, r.heat) < 2e-3);
    CHECK(off(w.compressibility, 1e-10 * r.compressibility) < 0.01);
  }
  // Rogers and Pitzer (1982): 1 and 2 mol/kg at 50 degC and 600 bar
  CHECK(off(brine(6e7, 323.15, 1).density, 1000 / 0.953151) < 2e-4);
  CHECK(off(brine(6e7, 323.15, 2).density, 1000 / 0.923312) < 5e-4);
  // salt makes brine heavier and thicker, and lowers its heat capacity and vapour pressure
  for (double m : {1., 3., 6.}) {
    const BrineState a = brine(2e7, 340, m - 1), b = brine(2e7, 340, m);
    CHECK(b.density > a.density && b.viscosity > a.viscosity && b.heat_capacity < a.heat_capacity && vapour_pressure(340, m) < vapour_pressure(340, m - 1));
  }
  CHECK(std::fabs(salt_molality(salt_fraction(2.5)) - 2.5) < 1e-12);
}

TEST_CASE("P5 dissolved gas against measurements and published tables") {
  auto held = [](int gas, double T, double MPa, double m) { return dissolve(pure(gas), MPa * 1e6, T, m).dissolved[static_cast<std::size_t>(gas)]; };
  struct Row { double T, P, m, amount; };
  // hydrogen, measured: Torin-Ollarves and Trusler (2021), mol/kg
  for (auto& r : {Row{323.15, 15.80, 0, .1121}, Row{323.15, 32.97, 0, .2264}, Row{423.15, 11.24, 0, .1139}, Row{423.15, 24.88, 0, .2525}, Row{323.15, 12.01, 2.5, .0611}, Row{323.15, 39.47, 2.5, .1900}, Row{373.15, 11.64, 2.5, .0638}, Row{373.15, 45.81, 2.5, .2365}, Row{423.15, 38.73, 2.5, .2541}})
    CHECK(off(held(kHydrogen, r.T, r.P, r.m), r.amount) < 0.045);
  // methane, measured: O'Sullivan and Smith (1970), mole fraction times 1000
  for (auto& r : {Row{324.65, 10.13, 0, 1.427}, Row{324.65, 20.26, 0, 2.279}, Row{324.65, 30.4, 0, 2.87}, Row{324.65, 60.79, 0, 4.09}, Row{375.65, 10.23, 0, 1.355}, Row{375.65, 30.6, 0, 2.87}, Row{375.65, 61.2, 0, 4.19}}) {
    const double n = held(kMethane, r.T, r.P, 0);
    CHECK(off(1000 * n / (n + 55.508), r.amount) < 0.05);
  }
  // CO2: the tables of Duan and Sun (2003), who take the pressure of pure water vapour off instead of the water in the gas
  for (auto& r : {Row{333.15, 5, 0, .6695}, Row{333.15, 10, 0, 1.0275}, Row{333.15, 30, 0, 1.3495}, Row{363.15, 10, 0, .8219}, Row{363.15, 50, 0, 1.4954}, Row{333.15, 10, 4, .5028}, Row{363.15, 30, 4, .6503}}) CHECK(off(held(kCarbonDioxide, r.T, r.P, r.m), r.amount) < 0.012);
  // helium, measured: Gardiner and Smith (1972), mole fraction times 1000
  for (auto& r : {Row{298.15, 20.26, 0, 1.323}, Row{318.15, 20.26, 0, 1.343}, Row{323.15, 10.13, 0, .692}, Row{323.15, 30.4, 0, 1.979}, Row{323.15, 50.66, 0, 3.236}}) {
    const double n = held(kHelium, r.T, r.P, 0);
    CHECK(off(1000 * n / (n + 55.508), r.amount) < 0.04);
  }
  // the four at low pressure: the constants of IAPWS G7-04 at 300 and 400 K (logarithm of GPa per mole fraction)
  const double at300[4] = {-1.7508, 1.4034, 1.9702, 2.6576}, at400[4] = {-0.5450, 1.7946, 1.8464, 2.1660};
  // (the newer measurements of hydrogen, which its equation follows, give 9 % more of it dissolved at 400 K)
  for (int k = 0; k < kGases; ++k)
    for (auto [T, v] : {std::pair{300., at300[k]}, std::pair{400., at400[k]}}) CHECK(std::fabs(std::log(henry(k, 3e5, T, 0) * 55.508 / 1e9) - v) < (k == kHydrogen ? 0.1 : 0.02));
}

TEST_CASE("P6 gases dissolve by their own share, and make the brine lighter or heavier") {
  const double T = 330, P = 2e7, m = 1.5;
  const Balance b = dissolve({0.7, 0.2, 0.08, 0.02}, P, T, m);
  double all = 0;
  for (double v : b.dissolved) { CHECK(v > 0); all += v; }
  CHECK(b.dissolved[0] > 0.9 * all);  // CO2 dissolves best by far
  CHECK(b.dissolved[0] < dissolve(pure(kCarbonDioxide), P, T, m).dissolved[0]);
  const double alone = brine(P, T, m).density;
  CHECK(density_with_gas(alone, m, {1, 0, 0, 0}, T) > alone + 5);      // CO2
  for (std::size_t k = 1; k < kGases; ++k) { Amounts n{}; n[k] = 0.1; CHECK(density_with_gas(alone, m, n, T) < alone); }
  CHECK(density_with_gas(alone, m, {}, T) == alone);
  // water in dense CO2: Spycher et al. (2003) at 50 degC and 10 MPa give 0.0041; in methane the chart of McKetta and Wehe 0.0012 at 37.8 degC and 6.9 MPa
  CHECK(off(dissolve(pure(kCarbonDioxide), 1e7, 323.15, 0).water, 0.0041) < 0.05);
  CHECK(off(dissolve(pure(kMethane), 6.895e6, 310.93, 0).water, 0.00124) < 0.05);
}

TEST_CASE("P8 CO2 and methane together over water, against measurements") {
  // both from the ThermoML archive of NIST. Kastanidis et al. (2018), J. Chem. Eng. Data 63, 1027: K, kPa, mole fractions of CO2 and methane in the water, of methane in the gas
  const double all[][5] = {
      {323.2, 10039, 0.01824, 0.000154, 0.0738}, {323.35, 9993, 0.00987, 0.000822, 0.5331}, {323.25, 10020, 0.01029, 0.00088, 0.5327},
      {323.25, 10016, 0.01078, 0.000907, 0.5237}, {323.55, 10020, 0.01287, 0.000725, 0.4123}, {323.55, 10010, 0.01353, 0.000721, 0.4153},
      {323.55, 10000, 0.01301, 0.00067, 0.4122}, {323.45, 10027, 0.01354, 0.000713, 0.4051}, {322.75, 10025, 0.0092, 0.000882, 0.5765},
      {322.95, 10011, 0.00974, 0.000972, 0.5739}, {323.05, 9985, 0.00942, 0.000897, 0.5718}, {323.3, 10021, 0.01845, 0.00018, 0.1121},
      {322.95, 9995, 0.00998, 0.000969, 0.5677}, {323.15, 10014, 0.0061, 0.00104, 0.71018}, {323.15, 10034, 0.00681, 0.00128, 0.707},
      {323.15, 10023, 0.0066, 0.001069, 0.70683}, {323.35, 10037, 0.00672, 0.00113, 0.70664}, {322.95, 10018, 0.00375, 0.001381, 0.82195},
      {322.85, 10008, 0.00372, 0.001261, 0.81908}, {322.95, 10020, 0.00384, 0.001262, 0.80892}, {322.95, 10026, 0.00394, 0.001254, 0.81404},
      {323.2, 9975, 0.0175, 0.00019, 0.1126}, {323.15, 10010, 0.01901, 0.000207, 0.0937}, {323.45, 9990, 0.0159, 0.000368, 0.231},
      {323.75, 10041, 0.01628, 0.000383, 0.236}, {323.15, 10025, 0.01605, 0.000385, 0.2443}, {323.3, 10015, 0.01612, 0.000388, 0.2506},
      {323.25, 10034, 0.00915, 0.000775, 0.541}};
  double carbon = 0, methane = 0, n = 0;
  for (auto& k : all) {
    const auto d = dissolve({1 - k[4], k[4], 0, 0}, 1e3 * k[1], k[0], 0).dissolved;
    const double moles = 1000 / 18.01528 + d[0] + d[1];
    carbon += off(d[0] / moles, k[2]); methane += off(d[1] / moles, k[3]); n += 1;
  }
  std::printf("  10 MPa, 50 degC: CO2 off by %.1f %% on average, methane by %.1f %%\n", 100 * carbon / n, 100 * methane / n);
  CHECK(carbon / n < 0.06);
  CHECK(methane / n < 0.10);
  // Qin et al. (2008), J. Chem. Eng. Data 53, 1246: K, kPa, CO2 and methane in the water. The gas was not analysed: here it is the one
  // that gives the two in the ratio measured, and what is compared is how much of both there is
  const double high[][4] = {
      {324.0, 30800, 0.01446, 0.00123}, {324.2, 49900, 0.00982, 0.00219}, {324.3, 30400, 0.00822, 0.00189}, {324.6, 50300, 0.0181, 0.00153},
      {324.8, 30600, 0.01891, 0.00069}, {324.8, 49300, 0.02241, 0.00097}, {374.8, 10500, 0.00669, 0.00075}, {375.2, 40300, 0.01321, 0.00164},
      {375.3, 30500, 0.01245, 0.00126}, {375.4, 20200, 0.00872, 0.00129}, {375.4, 30200, 0.00968, 0.0017}, {375.5, 40200, 0.01806, 0.00095},
      {375.5, 49900, 0.01935, 0.0011}, {375.6, 20600, 0.01508, 0.00058}, {375.6, 20700, 0.01073, 0.00106}, {375.6, 30400, 0.01664, 0.00079},
      {375.6, 40200, 0.01033, 0.00205}, {375.7, 50600, 0.01096, 0.00238}, {375.8, 11000, 0.00866, 0.00057}, {375.9, 10700, 0.01115, 0.00035},
      {376.2, 49800, 0.01423, 0.00188}};
  double sum = 0, worst = 0;
  n = 0;
  for (auto& q : high) {
    double lo = 0, hi = 1;
    Amounts d{};
    for (int k = 0; k < 60; ++k) {
      const double y = 0.5 * (lo + hi);
      d = dissolve({y, 1 - y, 0, 0}, 1e3 * q[1], q[0], 0).dissolved;
      (d[0] / d[1] > q[2] / q[3] ? hi : lo) = y;
    }
    const double e = off(d[0] / (1000 / 18.01528 + d[0] + d[1]), q[2]);
    sum += e; worst = std::max(worst, e); n += 1;
  }
  std::printf("  10 to 51 MPa, 51 to 103 degC: both off by %.1f %% on average, by at most %.1f %%\n", 100 * sum / n, 100 * worst);
  CHECK(sum / n < 0.08);
  CHECK(worst < 0.21);
}

TEST_CASE("P7 states outside the range are refused") {
  auto refused = [](auto f) { try { f(); } catch (const Error&) { return true; } return false; };
  CHECK(refused([] { gas(pure(0), 8e7, 320); }));
  CHECK(refused([] { gas(pure(0), 1e7, 430); }));
  CHECK(refused([] { brine(1e7, 320, 7); }));
  CHECK(refused([] { gas({0.5, 0.4, 0, 0}, 1e7, 320); }));
  CHECK(refused([] { gas({1.5, -0.5, 0, 0}, 1e7, 320); }));
  CHECK(gas_named("helium") == kHelium && gas_named("argon") == -1);
}

STX_TEST_MAIN()
