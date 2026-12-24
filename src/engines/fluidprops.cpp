// Gases, brine and dissolution (STX-TN-20). Sources, by function:
//   gas mixtures        GERG-2008: Kunz and Wagner (2012), J. Chem. Eng. Data 57, 3032; coefficients as published by NIST with AGA 8 Part 2
//   viscosity           CO2: Fenghour et al. (1998); methane: Sotiriadou et al. (2025); hydrogen: Muzny et al. (2013); helium: Arp et al. (1998);
//                       mixtures: Wilke (1950) at low pressure, and the rest by corresponding states
//   water               IAPWS-IF97 region 1; viscosity: IAPWS 2008
//   brine               density: Spivey, McCain and North (2004); heat: Driesner (2007); viscosity: Mao and Duan (2009); vapour pressure: Haas (1976)
//   dissolution         CO2: Duan and Sun (2003); methane: Duan and Mao (2006); hydrogen: Torin-Ollarves and Trusler (2021);
//                       helium: IAPWS G7-04, with pressure and salt from Gardiner and Smith (1972)
#include "stratonix/engines/fluidprops.hpp"

#include <algorithm>
#include <cmath>

#include "stratonix/core/detmath.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"

namespace stratonix::fluidprops {
namespace {
constexpr double kR = 8.314472;  // of GERG-2008, J/(mol K)
constexpr double kZero = 273.15, kSalt = 0.0584428, kWater = 0.01801528;  // K; kg/mol
constexpr int kParts = 5;        // the four gases, then water
/// det_exp without its divisions, for the many terms of the equation of state.
inline double quick(double x) {
  constexpr double ln2 = 0.693147180559945309417232121458, back = 1 / ln2;
  if (x < -700.0 || x > 700.0) return det_exp(x);
  const double k = std::floor(x * back + 0.5), r = x - k * ln2;
  constexpr double c[14] = {1.0, 1.0, 1.0 / 2, 1.0 / 6, 1.0 / 24, 1.0 / 120, 1.0 / 720, 1.0 / 5040, 1.0 / 40320, 1.0 / 362880, 1.0 / 3628800, 1.0 / 39916800, 1.0 / 479001600, 1.0 / 6227020800.0};
  double p = c[13];
  for (int n = 12; n >= 0; --n) p = c[n] + r * p;
  return std::ldexp(p, static_cast<int>(k));
}
double power(double x, double n) { return det_exp(n * det_log(x)); }

struct Term { double n; int d; double t; int c; };                       // n delta^d tau^t exp(-delta^c), the last where c > 0
struct Ideal { double rest; std::array<double, 4> n, theta; double enthalpy; };  // heat capacity over R, less 1 for rest; hyperbolic terms
struct Pure { double mass, density, temperature; int plain; std::vector<Term> terms; Ideal ideal; };  // g/mol; mol/l and K, critical
struct Joint { double n; int d; double t, c, e, g; };                    // n delta^d tau^t exp(c delta^2 + e delta + g)
const Pure kPure[5] = {
    {44.0095, 10.624978698, 304.1282, 4, {  // carbon dioxide
        {0.52646564804653, 1, 0, 0}, {-1.4995725042592, 1, 1.25, 0}, {0.27329786733782, 2, 1.625, 0}, {0.12949500022786, 3, 0.375, 0},
        {0.15404088341841, 3, 0.375, 1}, {-0.58186950946814, 3, 1.375, 1}, {-0.18022494838296, 4, 1.125, 1}, {-0.095389904072812, 5, 1.375, 1},
        {-0.0080486819317679, 6, 0.125, 1}, {-0.03554775127309, 6, 1.625, 1}, {-0.28079014882405, 1, 3.75, 2}, {-0.082435890081677, 4, 3.5, 2},
        {0.010832427979006, 1, 7.5, 3}, {-0.0067073993161097, 1, 8, 3}, {-0.0046827907600524, 3, 6, 3}, {-0.028359911832177, 3, 16, 3},
        {0.019500174744098, 4, 11, 3}, {-0.21609137507166, 5, 24, 5}, {0.43772794926972, 5, 26, 5}, {-0.22130790113593, 5, 28, 5},
        {0.015190189957331, 5, 24, 6}, {-0.0153809489533, 5, 26, 6}},
     {2.50003142595224, {2.0445293441604, -1.06044484657595, 2.03366929452646, 0.0139300636648966}, {919.306, 865.07, 483.553, 341.109}, -4902.19255796365}},
    {16.04246, 10.139342719, 190.564, 6, {  // methane
        {0.57335704239162, 1, 0.125, 0}, {-1.676068752373, 1, 1.125, 0}, {0.23405291834916, 2, 0.375, 0}, {-0.21947376343441, 2, 1.125, 0},
        {0.016369201404128, 4, 0.625, 0}, {0.01500440638928, 4, 1.5, 0}, {0.098990489492918, 1, 0.625, 1}, {0.58382770929055, 1, 2.625, 1},
        {-0.7478686756039, 1, 2.75, 1}, {0.30033302857974, 2, 2.125, 1}, {0.20985543806568, 3, 2, 1}, {-0.018590151133061, 6, 1.75, 1},
        {-0.15782558339049, 2, 4.5, 2}, {0.12716735220791, 3, 4.75, 2}, {-0.032019743894346, 3, 5, 2}, {-0.068049729364536, 4, 4, 2},
        {0.024291412853736, 4, 4.5, 2}, {0.0051440451639444, 2, 7.5, 3}, {-0.019084949733532, 3, 14, 3}, {0.0055229677241291, 4, 11.5, 3},
        {-0.0044197392976085, 5, 26, 6}, {0.040061416708429, 6, 28, 6}, {-0.033752085907575, 6, 30, 6}, {-0.0025127658213357, 7, 16, 6}},
     {3.00089371505491, {0.763153487858279, 0.00460002102358394, 8.74435996455337, -4.4692304258286}, {820.659, 178.41, 1062.82, 1090.53}, -15999.7632714513}},
    {2.01588, 14.94, 33.19, 5, {  // hydrogen
        {5.3579928451252, 1, 0.5, 0}, {-6.2050252530595, 1, 0.625, 0}, {0.13830241327086, 2, 0.375, 0}, {-0.071397954896129, 2, 0.625, 0},
        {0.015474053959733, 4, 1.125, 0}, {-0.14976806405771, 1, 2.625, 1}, {-0.026368723988451, 5, 0, 1}, {0.056681303156066, 5, 0.25, 1},
        {-0.060063958030436, 5, 1.375, 1}, {-0.45043942027132, 1, 4, 2}, {0.424788402445, 1, 4.25, 2}, {-0.021997640827139, 2, 5, 3},
        {-0.01049952137453, 5, 8, 3}, {-0.0028955902866816, 1, 8, 5}},
     {1.47906675981349, {0.958064378664093, 0.454442076947279, 1.5603971315196, -1.37560628696567}, {228.734, 326.843, 1651.71, 1671.69}, -5836.96901019439}},
    {4.002602, 17.399, 5.1953, 4, {  // helium
        {-0.45579024006737, 1, 0, 0}, {1.2516390754925, 1, 0.125, 0}, {-1.5438231650621, 1, 0.75, 0}, {0.020467489707221, 4, 1, 0},
        {-0.34476212380781, 1, 0.75, 1}, {-0.020858459512787, 3, 2.625, 1}, {0.016227414711778, 5, 0.125, 1}, {-0.057471818200892, 5, 1.25, 1},
        {0.019462416430715, 5, 2, 1}, {-0.03329568012302, 2, 1, 2}, {-0.010863577372367, 1, 4.5, 3}, {-0.022173365245954, 2, 5, 3}},
     {1.5000068555165, {0, 0, 0, 0}, {0, 0, 0, 0}, -745.377043972245}},
    {18.01528, 17.87371609, 647.096, 7, {  // water
        {0.82728408749586, 1, 0.5, 0}, {-1.8602220416584, 1, 1.25, 0}, {-1.1199009613744, 1, 1.875, 0}, {0.15635753976056, 2, 0.125, 0},
        {0.87375844859025, 2, 1.5, 0}, {-0.36674403715731, 3, 1, 0}, {0.053987893432436, 4, 0.75, 0}, {1.0957690214499, 1, 1.5, 1},
        {0.053213037828563, 5, 0.625, 1}, {0.013050533930825, 5, 2.625, 1}, {-0.41079520434476, 1, 5, 2}, {0.1463744334412, 2, 4, 2},
        {-0.055726838623719, 4, 4.5, 2}, {-0.0112017741438, 4, 3, 3}, {-0.0066062758068099, 1, 4, 5}, {0.0046918522004538, 1, 6, 5}},
     {3.00393372894875, {0.0105900483999465, 0.987634513809175, 3.06905402656958, 0}, {268.795, 1141.41, 2507.37, 0}, -7766.76721199636}},
};
const std::vector<Joint> kMethaneCarbon = {
        {-0.10859387354942, 1, 2.6, 0, 0, 0}, {0.080228576727389, 2, 1.95, 0, 0, 0},
        {-0.0093303985115717, 3, 0, 0, 0, 0}, {0.040989274005848, 1, 3.95, -1, 0, 0.25},
        {-0.24338019772494, 2, 7.95, -0.5, -1.5, 0.875}, {0.23855347281124, 3, 8, 0, -3, 1.5}};
const std::vector<Joint> kMethaneHydrogen = {
        {-0.25157134971934, 1, 2, 0, 0, 0}, {-0.0062203841111983, 3, -1, 0, 0, 0},
        {0.088850315184396, 3, 1.75, 0, 0, 0}, {-0.035592212573239, 4, 1.4, 0, 0, 0}};

/// Pairs: 1 / (reducing) of volume (beta, gamma) and of temperature (beta, gamma), first gas first.
struct Pair { int a, b; double bv, gv, bt, gt; const std::vector<Joint>* joint; };
const Pair kPairs[10] = {
    {kMethane, kCarbonDioxide, 0.999518072, 1.002806594, 1.02262449, 0.975665369, &kMethaneCarbon},
    {kMethane, kHydrogen, 1, 1.018702573, 1, 1.352643115, &kMethaneHydrogen},
    {kMethane, 4, 1.012783169, 1.585018334, 1.063333913, 0.775810513, nullptr},
    {kMethane, kHelium, 1, 0.881405683, 1, 3.159776855, nullptr},
    {kCarbonDioxide, kHydrogen, 0.904142159, 1.15279255, 0.942320195, 1.782924792, nullptr},
    {kCarbonDioxide, 4, 0.949055959, 1.542328793, 0.997372205, 0.775453996, nullptr},
    {kCarbonDioxide, kHelium, 0.846647561, 0.864141549, 0.76837763, 3.207456948, nullptr},
    {kHydrogen, 4, 1, 1, 1, 1, nullptr},
    {kHydrogen, kHelium, 1, 1, 1, 1, nullptr},
    {4, kHelium, 1, 1, 1, 1, nullptr}};
using Parts = std::array<double, kParts>;

/// Reducing volume (l/mol) and temperature (K) of a mixture, with their changes by every mole fraction.
struct Reducing { double volume = 0, temperature = 0; Parts dv{}, dt{}; };
Reducing reducing(const Parts& x) {
  struct Made { double b, v, bt, t; };
  static const std::array<Made, 10> made = [] {
    std::array<Made, 10> r{};
    for (std::size_t k = 0; k < 10; ++k) {
      const Pair& p = kPairs[k];
      const double a = power(kPure[p.a].density, -1.0 / 3), b = power(kPure[p.b].density, -1.0 / 3), s = a + b;
      r[k] = {p.bv * p.bv, 2 * p.bv * p.gv * s * s * s / 8, p.bt * p.bt, 2 * p.bt * p.gt * std::sqrt(kPure[p.a].temperature * kPure[p.b].temperature)};
    }
    return r;
  }();
  Reducing r;
  for (std::size_t i = 0; i < kParts; ++i) {
    r.volume += x[i] * x[i] / kPure[i].density;
    r.temperature += x[i] * x[i] * kPure[i].temperature;
    r.dv[i] += 2 * x[i] / kPure[i].density;
    r.dt[i] += 2 * x[i] * kPure[i].temperature;
  }
  for (std::size_t k = 0; k < 10; ++k) {
    const std::size_t i = static_cast<std::size_t>(kPairs[k].a), j = static_cast<std::size_t>(kPairs[k].b);
    const double a = x[i], c = x[j];
    if (a + c == 0) continue;
    auto add = [&](double b, double f, double& sum, Parts& d) {  // f a c (a + c) / (b a + c)
      const double low = b * a + c, q = a * c * (a + c) / low;
      sum += f * q;
      d[i] += f * (c * (2 * a + c) - b * q) / low;
      d[j] += f * (a * (a + 2 * c) - q) / low;
    };
    add(made[k].b, made[k].v, r.volume, r.dv);
    add(made[k].bt, made[k].t, r.temperature, r.dt);
  }
  return r;
}

/// Residual Helmholtz energy over RT with delta d/ddelta, tau d/dtau and their products, and its change by every mole fraction.
struct Residual { double a = 0, d = 0, dd = 0, t = 0, tt = 0, dt = 0; Parts x{}; };
/// The powers of tau hold for one temperature and composition, so that a density can be sought fast.
class Mixture {
 public:
  Mixture(const Parts& x, double kelvin) : x_(x), r_(reducing(x)), kelvin_(kelvin) {
    const double lt = det_log(r_.temperature / kelvin);
    for (std::size_t i = 0; i < kParts; ++i)
      for (std::size_t k = 0; k < kPure[i].terms.size(); ++k) pure_[i][k] = kPure[i].terms[k].n * quick(kPure[i].terms[k].t * lt);
    for (std::size_t k = 0; k < 2; ++k)
      for (std::size_t q = 0; q < kPairs[k].joint->size(); ++q) { const Joint& f = (*kPairs[k].joint)[q]; joint_[k][q] = f.n * quick(f.g + f.t * lt); }
  }
  /// At a density (mol/l). `all`: also what trace parts would add.
  Residual at(double density, bool all) const {
    Residual r;
    const double delta = density * r_.volume;
    std::array<double, 8> up{1}, fade{};
    for (std::size_t k = 1; k < 8; ++k) { up[k] = up[k - 1] * delta; fade[k] = quick(-up[k]); }
    auto add = [&](double share, double v, double by, double by2, double t, double& of) {  // by: delta d/ddelta over the value
      of += v;
      v *= share;
      r.a += v;
      r.d += v * by;
      r.dd += v * by2;
      r.t += v * t;
      r.tt += v * t * (t - 1);
      r.dt += v * t * by;
    };
    for (std::size_t i = 0; i < kParts; ++i) {
      if (x_[i] == 0 && !all) continue;
      for (std::size_t k = 0; k < kPure[i].terms.size(); ++k) {
        const Term& q = kPure[i].terms[k];
        const std::size_t c = static_cast<std::size_t>(q.c);
        const double ex = c ? q.c * up[c] : 0, by = q.d - ex;
        add(x_[i], pure_[i][k] * up[static_cast<std::size_t>(q.d)] * (c ? fade[c] : 1), by, by * (by - 1) - q.c * ex, q.t, r.x[i]);
      }
    }
    for (std::size_t k = 0; k < 2; ++k) {
      const std::size_t i = static_cast<std::size_t>(kPairs[k].a), j = static_cast<std::size_t>(kPairs[k].b);
      if (x_[i] * x_[j] == 0 && !(all && x_[i] + x_[j] > 0)) continue;
      double sum = 0;
      for (std::size_t q = 0; q < kPairs[k].joint->size(); ++q) {
        const Joint& f = (*kPairs[k].joint)[q];
        const double s = f.c * delta * delta, e = f.e * delta, by = f.d + 2 * s + e;
        add(x_[i] * x_[j], joint_[k][q] * up[static_cast<std::size_t>(f.d)] * (s + e == 0 ? 1 : quick(s + e)), by, by * by - f.d + 2 * s, f.t, sum);
      }
      r.x[i] += x_[j] * sum;
      r.x[j] += x_[i] * sum;
    }
    return r;
  }
  double pressure(double density) const { return 1000 * density * kR * kelvin_ * (1 + at(density, false).d); }
  /// Density (mol/l) at a pressure from one nearby; 0 when there may be another state.
  double density_near(double pressure, double x) const {
    if (kelvin_ < 1.02 * r_.temperature) return 0;
    const double aim = pressure / (1000 * kR * kelvin_);
    for (int it = 0; it < 12; ++it) {
      const Residual q = at(x, false);
      const double slope = 1 + 2 * q.d + q.dd;
      if (!(slope > 0.05)) return 0;
      const double next = x - (x * (1 + q.d) - aim) / slope;
      if (!(next > 0.3 * x && next < 3 * x)) return 0;
      if (std::fabs(next - x) <= 1e-12 * x) return next;
      x = next;
    }
    return 0;
  }
  /// Density (mol/l) at a pressure: of the stable state, that of the lowest Gibbs energy.
  double density(double pressure) const {
    const double most = 3.4 / r_.volume, aim = pressure / (1000 * kR * kelvin_);  // mol/l of an ideal gas
    auto miss = [&](double rho, double& slope) {
      const Residual q = at(rho, false);
      slope = 1 + 2 * q.d + q.dd;
      return rho * (1 + q.d) - aim;
    };
    const int pieces = 68;
    double best = 0, lowest = 1e300, from = 0, slope = 1, low = -aim;
    for (int k = 1; k <= pieces; ++k) {
      const double to = most * k / pieces, high = miss(to, slope);
      if (low < 0 && high >= 0) {
        double a = from, b = to, x = a + (b - a) * (-low) / (high - low);
        for (int it = 0; it < 60; ++it) {
          const double f = miss(x, slope);
          (f < 0 ? a : b) = x;
          double next = x - f / slope;
          if (!(slope > 0) || next <= a || next >= b) next = 0.5 * (a + b);
          if (std::fabs(next - x) <= 1e-14 * x) { x = next; break; }
          x = next;
        }
        const Residual q = at(x, false);
        const double z = 1 + q.d, energy = q.a + z - 1 - det_log(z);
        if (energy < lowest) { lowest = energy; best = x; }
      }
      from = to;
      low = high;
    }
    if (best == 0) throw Error(ErrorCode::InvalidArgument, "fluid properties: no density found for the gas");
    return best;
  }
  /// Logarithm of the fugacity coefficients.
  Parts log_fugacity(const Residual& q) const {
    double mean = 0, v = 0, t = 0;
    for (std::size_t i = 0; i < kParts; ++i) { mean += x_[i] * q.x[i]; v += x_[i] * r_.dv[i]; t += x_[i] * r_.dt[i]; }
    Parts r{};
    const double lz = det_log(1 + q.d);
    for (std::size_t i = 0; i < kParts; ++i)
      r[i] = q.a + q.d * (1 + (r_.dv[i] - v) / r_.volume) + q.t * (r_.dt[i] - t) / r_.temperature + q.x[i] - mean - lz;
    return r;
  }

 private:
  Parts x_;
  Reducing r_;
  double kelvin_;
  std::array<std::array<double, 24>, kParts> pure_;  // no pure gas has more terms
  std::array<std::array<double, 6>, 2> joint_;
};

/// Viscosity of a gas at low pressure (Pa s).
double thin(int gas, double T) {
  if (gas == kCarbonDioxide) {
    constexpr double a[5] = {0.235156, -0.491266, 5.211155e-2, 5.347906e-2, -1.537102e-2};
    const double l = det_log(T / 251.196);
    return 1.00697e-6 * std::sqrt(T) / det_exp(a[0] + l * (a[1] + l * (a[2] + l * (a[3] + l * a[4]))));
  }
  if (gas == kMethane) {
    constexpr double a[8] = {0.873963, -0.117213, 0.000329256, 0.0265091, -0.00911659, -0.0016505, 0.00178886, -0.00033886};
    const double l = det_log(T / 298.15);
    double s = 0;
    for (int k = 7; k >= 0; --k) s = l * (a[k] + s);
    return 11.0631e-6 * det_exp(s);
  }
  if (gas == kHydrogen) {
    constexpr double a[5] = {0.20963, -0.455274, 0.143602, -0.0335325, 0.00276981};
    const double l = det_log(T / 30.41);
    return 2.1357e-8 * std::sqrt(2.01588 * T) / (0.297 * 0.297 * det_exp(a[0] + l * (a[1] + l * (a[2] + l * (a[3] + l * a[4])))));
  }
  return 1e-7 * 196 * power(T, 0.71938) * det_exp(12.451 / T - 295.67 / (T * T) - 4.1249);  // above 100 K
}
/// Second viscosity virial coefficient after Rainwater and Friend, without its unit.
double initial(double ratio) {
  constexpr double b[9] = {-19.572881, 219.73999, -1015.3226, 2471.01251, -3375.1717, 2491.6597, -787.26086, 14.085455, -0.34664158};
  constexpr double e[9] = {0, -0.25, -0.5, -0.75, -1, -1.25, -1.5, -2.5, -5.5};
  const double l = det_log(ratio);
  double s = 0;
  for (int k = 0; k < 9; ++k) s += b[k] * quick(e[k] * l);
  return s;
}
/// What pressure adds to the viscosity of a pure gas (Pa s), at a density (mol/l).
double thick(int gas, double T, double density) {
  if (density <= 0) return 0;
  const double kg = density * kPure[gas].mass;  // kg/m3
  if (gas == kCarbonDioxide) {
    const double t = T / 251.196, r2 = kg * kg, r6 = r2 * r2 * r2;
    return 1e-6 * (0.4071119e-2 * kg + 0.7198037e-4 * r2 + 0.2411697e-16 * r6 / (t * t * t) + r6 * r2 * (0.2971072e-22 - 0.1627888e-22 / t));
  }
  if (gas == kMethane) {
    const double t = T / 190.56, d = density / 10.139128;
    const double first = thin(gas, T) * initial(T / 112.2) * 0.041962409829714 * density;
    const double a = d * d * (0.293514 + 0.923 * d) / (t - d + 2.57);
    const double b = (0.513 + power(t, -1.48)) * d * (1.653650300856 + d * (4.2185350152 + d * (-2.84630784 + d * 0.77532)));
    return first + 1e-6 * std::sqrt(t) * power(d, 2.0 / 3) * (a + b);
  }
  if (gas == kHydrogen) {
    constexpr double b[7] = {-0.187, 2.4871, 3.7151, -11.0972, 9.0965, -3.8292, 0.5166};
    const double u = 30.41 / T, t = T / 33.145, d = kg * 0.011, d2 = d * d;
    double s = 0;
    for (int k = 6; k >= 0; --k) s = b[k] + u * s;
    return thin(gas, T) * 6.02214129e23 * 2.97e-10 * 2.97e-10 * 2.97e-10 * s * density * 1000 +
           6.43449673e-6 * d2 * det_exp(4.56334068e-2 * t + 2.32797868e-1 / t + 9.58326120e-1 * d2 / (1.27941189e-1 + t) + 3.63576595e-1 * d2 * d2 * d2);
  }
  const double x = det_log(std::min(T, 300.0)), g = kg / 1000;
  const double B = -47.5295259 / x + 87.6799309 + x * (-42.0741589 + x * (8.33128289 - 0.589252385 * x));
  const double C = 547.309267 / x - 904.870586 + x * (431.404928 + x * (-81.4504854 + 5.37008433 * x));
  const double D = -1684.39324 / x + 3331.08630 + x * (-1632.19172 + x * (308.804413 - 20.2936367 * x));
  const double zero = det_exp(-0.135311743 / x + 1.00347841 + x * (1.20654649 + x * (-0.149564551 + 0.012520841 * x)));
  return 1e-7 * zero * (det_exp(g * (B + g * (C + g * D))) - 1);
}
constexpr double kCritical[kGases] = {7.3773e6, 4.5992e6, 1.2964e6, 0.22746e6};  // Pa
double mixed_viscosity(const Amounts& y, double T, double density) {
  Amounts low{}, scale{};
  double critical = 0, mass = 0, t = 0, p = 0;
  for (std::size_t i = 0; i < kGases; ++i) {
    if (y[i] <= 0) continue;
    low[i] = thin(static_cast<int>(i), T);
    scale[i] = power(kPure[i].temperature, 1.0 / 6) / (std::sqrt(kPure[i].mass) * power(kCritical[i], 2.0 / 3));
    critical += y[i] / kPure[i].density;
    mass += y[i] * kPure[i].mass;
    t += y[i] * kPure[i].temperature;
    p += y[i] * kCritical[i];
  }
  double first = 0, rest = 0;
  for (std::size_t i = 0; i < kGases; ++i) {
    if (y[i] <= 0) continue;
    double s = 0;
    for (std::size_t j = 0; j < kGases; ++j) {
      if (y[j] <= 0) continue;
      const double m = kPure[i].mass / kPure[j].mass, q = 1 + std::sqrt(low[i] / low[j] / std::sqrt(m));
      s += y[j] * q * q / std::sqrt(8 * (1 + m));
    }
    first += y[i] * low[i] / s;
    rest += y[i] * scale[i] * thick(static_cast<int>(i), T, density * critical * kPure[i].density);
  }
  return first + rest * std::sqrt(mass) * power(p, 2.0 / 3) / power(t, 1.0 / 6);
}

/// Logarithm of the fugacity coefficient of a trace of water in a gas (Redlich and Kwong 1949): the numbers of CO2 are those of
/// Spycher et al. (2003), those of water with the other gases follow from measured second virial coefficients. GERG-2008,
/// which gives the volume, has too little about water in dense CO2.
double water_trace(const Amounts& y, double T, double pressure, double volume) {
  const Amounts own = {7.54e7 - 4.13e4 * T, 3.221e7, 1.45e6, 8.0e4};  // bar cm6 K^0.5 / mol2
  constexpr double with_water[kGases] = {7.89e7, 3.6e7, 1.3e7, 0}, b[kGases] = {27.8, 29.6, 18.4, 16.4}, bw = 18.18;  // the last: cm3/mol
  double root = 0, B = 0, cross = 0;
  for (std::size_t i = 0; i < kGases; ++i) { root += y[i] * std::sqrt(own[i]); B += y[i] * b[i]; cross += y[i] * with_water[i]; }
  const double A = root * root, V = 1e6 * volume, RT = 83.14472 * T, s = RT * std::sqrt(T), l = det_log((V + B) / V);
  return det_log(V / (V - B)) + bw / (V - B) - 2 * cross * l / (s * B) + A * bw / (s * B * B) * (l - B / (V + B)) - det_log(pressure * 1e-5 * V / RT);
}

/// Liquid water, IAPWS-IF97 region 1.
struct Water { double density, compressibility, enthalpy, heat_capacity; };
Water water(double pressure, double T) {
  constexpr double n[34] = {0.14632971213167, -0.84548187169114, -0.37563603672040e1, 0.33855169168385e1, -0.95791963387872, 0.15772038513228, -0.16616417199501e-1, 0.81214629983568e-3,
                            0.28319080123804e-3, -0.60706301565874e-3, -0.18990068218419e-1, -0.32529748770505e-1, -0.21841717175414e-1, -0.52838357969930e-4, -0.47184321073267e-3, -0.30001780793026e-3,
                            0.47661393906987e-4, -0.44141845330846e-5, -0.72694996297594e-15, -0.31679644845054e-4, -0.28270797985312e-5, -0.85205128120103e-9, -0.22425281908000e-5, -0.65171222895601e-6,
                            -0.14341729937924e-12, -0.40516996860117e-6, -0.12734301741641e-8, -0.17424871230634e-9, -0.68762131295531e-18, 0.14478307828521e-19, 0.26335781662795e-22, -0.11947622640071e-22,
                            0.18228094581404e-23, -0.93537087292458e-25};
  constexpr int I[34] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 4, 4, 4, 5, 8, 8, 21, 23, 29, 30, 31, 32};
  constexpr int J[34] = {-2, -1, 0, 1, 2, 3, 4, 5, -9, -7, -1, 0, 1, 3, -3, 0, 1, 3, 17, -4, 0, 6, -5, -2, 10, -8, -11, -6, -29, -31, -38, -39, -40, -41};
  constexpr double R = 461.526;
  const double p = pressure / 16.53e6, tau = 1386 / T, a = 7.1 - p, b = tau - 1.222;
  std::array<double, 33> up{1};
  for (std::size_t k = 1; k < 33; ++k) up[k] = up[k - 1] * a;
  std::array<double, 61> side{};  // powers of b from -42 to 18
  side[42] = 1;
  for (std::size_t k = 43; k < 61; ++k) side[k] = side[k - 1] * b;
  for (std::size_t k = 42; k-- > 0;) side[k] = side[k + 1] / b;
  double gp = 0, gpp = 0, gt = 0, gtt = 0;
  for (int k = 0; k < 34; ++k) {
    const std::size_t i = static_cast<std::size_t>(I[k]), j = static_cast<std::size_t>(J[k] + 42);
    if (I[k] > 0) gp -= n[k] * I[k] * up[i - 1] * side[j];
    if (I[k] > 1) gpp += n[k] * I[k] * (I[k] - 1) * up[i - 2] * side[j];
    if (J[k] != 0) gt += n[k] * up[i] * J[k] * side[j - 1];
    if (J[k] != 0 && J[k] != 1) gtt += n[k] * up[i] * J[k] * (J[k] - 1) * (J[k] == -41 ? side[0] / b : side[j - 2]);
  }
  return {16.53e6 / (R * T * gp), -gpp / gp / 16.53e6, R * 1386 * gt, -R * tau * tau * gtt};
}
double water_viscosity(double T, double density) {  // IAPWS 2008, without the part near the critical point
  constexpr double H[6][7] = {{0.520094, 0.222531, -0.281378, 0.161913, -0.0325372, 0, 0}, {0.0850895, 0.999115, -0.906851, 0.257399, 0, 0, 0}, {-1.08374, 1.88797, -0.772479, 0, 0, 0, 0},
                              {-0.289555, 1.26613, -0.489837, 0, 0.0698452, 0, -0.00435673}, {0, 0, -0.257040, 0, 0, 0.00872102, 0}, {0, 0.120573, 0, 0, 0, 0, -0.000593264}};
  const double t = T / 647.096, r = density / 322, u = 1 / t - 1;
  const double low = 100 * std::sqrt(t) / (1.67752 + (2.20462 + (0.6366564 - 0.241605 / t) / t) / t);
  double s = 0;
  for (int i = 5; i >= 0; --i) {
    double q = 0;
    for (int j = 6; j >= 0; --j) q = H[i][j] + (r - 1) * q;
    s = q + u * s;
  }
  return 1e-6 * low * det_exp(r * s);
}
double water_vapour(double T) {  // Wagner and Pruss (1993)
  const double u = 1 - T / 647.096, r = std::sqrt(u), u3 = u * u * u;
  return 22.064e6 * det_exp(647.096 / T * (-7.85951783 * u + 1.84408259 * u * r - 11.7866497 * u3 + 22.6807411 * u3 * r - 15.9618719 * u3 * u + 1.80122502 * u3 * u3 * u * r));
}
void check(double pressure, double T, double molality) {
  auto say = [](const std::string& w) { throw Error(ErrorCode::InvalidArgument, "fluid properties: " + w); };
  if (!(T >= kRange.coldest - 1e-9 && T <= kRange.warmest + 1e-9)) say("the equations hold from 0 to 150 degC, not at " + fmt_fixed(T - kZero, 3) + " degC");
  if (!(pressure >= kRange.lowest && pressure <= kRange.highest * (1 + 1e-12))) say("the equations hold from 0.01 to 70 MPa, not at " + fmt_fixed(pressure / 1e6, 3) + " MPa");
  if (!(molality >= 0 && molality <= kRange.saltiest + 1e-9)) say("the equations hold up to 6 mol of NaCl per kg of water, not at " + fmt_fixed(molality, 3));
}
}  // namespace

const char* name(int gas) {
  constexpr const char* names[kGases] = {"co2", "methane", "hydrogen", "helium"};
  return names[gas];
}
int gas_named(const std::string& n) {
  for (int k = 0; k < kGases; ++k)
    if (n == name(k)) return k;
  return -1;
}
double molar_mass(int gas) { return kPure[gas].mass / 1000; }
double molar_mass(const Amounts& y) {
  double m = 0;
  for (int k = 0; k < kGases; ++k) m += y[static_cast<std::size_t>(k)] * molar_mass(k);
  return m;
}

namespace {
GasState state(const Amounts& y, double pressure, double T, double volume, GasSlopes* slopes) {
  check(pressure, T, 0);
  double sum = 0;
  Parts x{};
  for (std::size_t i = 0; i < kGases; ++i) {
    if (!(y[i] >= 0)) throw Error(ErrorCode::InvalidArgument, "fluid properties: a mole fraction is negative");
    sum += x[i] = y[i];
  }
  if (!(std::fabs(sum - 1) < 1e-6)) throw Error(ErrorCode::InvalidArgument, "fluid properties: the mole fractions of a gas must add up to 1");
  const Mixture m(x, T);
  double rho = volume > 0 ? m.density_near(pressure, 0.001 / volume) : 0;  // mol/l
  if (rho == 0) rho = m.density(pressure);
  const Residual q = m.at(rho, true);
  GasState r;
  const double mass = molar_mass(y);
  r.molar_volume = 0.001 / rho;
  r.density = mass / r.molar_volume;
  const double stiff = 1 + 2 * q.d + q.dd;
  r.compressibility = r.molar_volume / (kR * T * stiff);
  double h = 1, cv = 0;
  for (std::size_t i = 0; i < kGases; ++i) {
    if (x[i] == 0) continue;
    const Ideal& f = kPure[i].ideal;
    double hyper = 0, square = 0;
    for (std::size_t k = 0; k < 4; ++k) {
      if (f.theta[k] == 0) continue;
      const double u = f.theta[k] / T, up = det_exp(u), down = 1 / up, sh = (up - down) / 2, ch = (up + down) / 2;
      const bool sine = k == 0 || k == 2;
      hyper += f.n[k] * u * (sine ? ch / sh : -sh / ch);
      square += f.n[k] * u * u / (sine ? sh * sh : ch * ch);
    }
    h += x[i] * (f.rest + f.enthalpy / T + hyper);
    cv += x[i] * (f.rest + square);
  }
  r.enthalpy = kR * T * (h + q.t + q.d) / mass;
  const double cross = 1 + q.d - q.dt;
  r.heat_capacity = kR * (cv - q.tt + cross * cross / stiff) / mass;
  r.viscosity = mixed_viscosity(y, T, rho);
  const Parts f = m.log_fugacity(q);
  for (std::size_t i = 0; i < kGases; ++i) r.log_fugacity[i] = f[i];
  if (slopes) {
    const double h = 1e-5, up = rho * r.compressibility;  // of the density by pressure
    const Parts g = m.log_fugacity(m.at(rho * (1 + h), true));
    slopes->density = r.density * r.compressibility;
    slopes->viscosity = (mixed_viscosity(y, T, rho * (1 + h)) - r.viscosity) / (rho * h) * up;
    for (std::size_t i = 0; i < kGases; ++i) slopes->log_fugacity[i] = (g[i] - f[i]) / (rho * h) * up;
  }
  r.log_fugacity_water = water_trace(y, T, pressure, r.molar_volume);
  return r;
}

}  // namespace
GasState gas(const Amounts& y, double pressure, double T) { return state(y, pressure, T, 0, nullptr); }
GasSlopes gas_slopes(const Amounts& y, double pressure, double T, double& volume) {
  GasSlopes r;
  r.at = state(y, pressure, T, volume, &r);
  volume = r.at.molar_volume;
  return r;
}

double salt_fraction(double molality) { return molality * kSalt / (1 + molality * kSalt); }
double salt_molality(double fraction) { return fraction / (kSalt * (1 - fraction)); }

double vapour_pressure(double T, double m) {
  const double a = 1 + m * (5.93582e-6 + m * (-5.19386e-5 + m * 1.23156e-5));
  const double b = m * (1.1542e-6 + m * (1.41254e-7 + m * (-1.92476e-8 + m * (-1.70717e-9 + m * 1.0539e-10))));
  return water_vapour(det_exp(det_log(T) / (a + b * T)));
}

BrineState brine(double pressure, double T, double m) {
  check(pressure, T, m);
  const double bar = pressure * 1e-5, C = T - kZero;
  const double x = (m * kWater) / (1 + m * kWater);  // mole fraction of the salt
  BrineState r;
  const double q11 = -32.1724 + 0.0621255 * bar, q21 = -1.69513 - 4.52781e-4 * bar - 6.04279e-8 * bar * bar, q22 = 0.0612567 + 1.88082e-5 * bar;
  const double q1 = 47.9048 - 9.36994e-3 * bar + 6.51059e-6 * bar * bar, q2 = 0.241022 + 3.45087e-5 * bar - 4.28356e-9 * bar * bar;
  const double q12 = -q11 - q1, q20 = 1 - q21 * std::sqrt(q22), q23 = q2 - q20 - q21 * std::sqrt(1 + q22), w = 1 - x;
  // the temperature at which water has the heat of the brine
  const double steep = q20 + q21 * std::sqrt(x + q22) + q23 * x, hot = q1 + q11 * w + q12 * w * w + steep * C + kZero;

  // density: straight in the pressure for one over the compressibility
  const double root = std::sqrt(m), t = C / 100;
  auto fit = [t](double a2, double a1, double a0, double b2, double b1) { return (a0 + t * (a1 + t * a2)) / (1 + t * (b1 + t * b2)); };
  const double at70 = fit(-0.127213, 0.645486, 1.03265, -0.070291, 0.639589) + m * m * fit(-0.00011149, 0.000175105, -0.00043766, 0, 0) + m * root * fit(-0.0008878, -0.0001388, -0.00296318, 0, 0.51103) +
                      m * fit(0.0021466, 0.012427, 0.042648, -0.081009, 0.525417) + root * fit(0.0002356, -0.0003636, -0.0002278, 0, 0);
  const double E = fit(4.221, -3.478, 6.221, 0.5182, -0.4405) + 0.1249 * m;
  const double F = fit(-11.403, 29.932, 27.952, 0.20684, 0.3768) + m * root * fit(-0.617, -0.747, -0.4339, 0, 10.26) + m * fit(0, 9.917, 5.1128, 0, 3.892) + root * fit(0.0365, -0.0369, 0, 0, 0);
  const double line = E * pressure / 70e6 + F;
  r.density = 1000 * at70 * det_exp(det_log(line / (E + F)) / E);
  r.compressibility = 1 / (70e6 * line);
  const Water warm = water(pressure, hot);
  r.enthalpy = warm.enthalpy;
  r.heat_capacity = steep * warm.heat_capacity;
  const double A = -0.21319213 + T * (0.13651589e-2 - 0.12191756e-5 * T), B = 0.69161945e-1 + T * (-0.27292263e-3 + 0.20852448e-6 * T), D = -0.25988855e-2 + 0.77989227e-5 * T;
  r.viscosity = water_viscosity(T, water(pressure, T).density) * det_exp(m * (A + m * (B + m * D)));
  return r;
}

double dissolved_volume(int gas, double T) {
  const double C = T - kZero;
  if (gas == kCarbonDioxide) return 1e-6 * (37.51 + C * (-9.585e-2 + C * (8.740e-4 - 5.044e-7 * C)));  // Garcia (2001)
  if (gas == kMethane) return 1e-6 * kR * T * (7.698589e-2 - 5.0253331e-5 * T - 30.092013 / T + 4.8468502e3 / (T * T));
  if (gas == kHydrogen) return 1e-6 * (19.615 + C / kZero * (-7.6400 + 33.425 * C / kZero));
  return 19.5e-6;  // helium: from the pressures of Gardiner and Smith (1972)
}

double density_with_gas(double density, double m, const Amounts& dissolved, double T) {
  double mass = 1 + m * kSalt, volume = mass / density;
  for (int k = 0; k < kGases; ++k) {
    const double n = dissolved[static_cast<std::size_t>(k)];
    if (n == 0) continue;
    mass += n * molar_mass(k);
    volume += n * dissolved_volume(k, T);
  }
  return mass / volume;
}

double henry(int gas, double pressure, double T, double m) {
  check(pressure, T, m);
  const double bar = pressure * 1e-5, C = T - kZero;
  if (gas == kCarbonDioxide) {
    const double far = 630 - T, lt = det_log(T);
    const double potential = 28.9447706 - 0.0354581768 * T - 4770.67077 / T + 1.02782768e-5 * T * T + 33.8126098 / far + bar * (9.04037140e-3 - 1.14934031e-3 * lt - 0.307405726 / T - 0.0907301486 / far + 9.32713393e-4 * bar / (far * far));
    const double two = -0.411370585 + 6.07632013e-4 * T + 97.5347708 / T + bar * (-0.0237622469 / T + 0.0170656236 / far) + 1.41335834e-5 * T * det_log(bar);
    const double three = 3.36389723e-4 - 1.98298980e-5 * T + bar * (2.12220830e-3 / T - 5.24873303e-3 / far);
    return 1e5 * det_exp(potential + m * (2 * two + m * three));
  }
  if (gas == kMethane) {
    const double M = pressure / 1e6;
    const double potential = 8.3143711 - 7.2772168e-4 * T + 2.1489858e3 / T - 1.4019672e-5 * T * T - 6.6743449e5 / (T * T) + M * (7.698589e-2 - 5.0253331e-5 * T - 30.092013 / T + 4.8468502e3 / (T * T));
    const double two = -0.80898 + 1.0827e-3 * T + 183.85 / T + 3.924e-4 * M - 1.97e-6 * M * M;
    return 1e5 * det_exp(potential + m * (2 * two - 3.89e-3 * m));
  }
  const double press = dissolved_volume(gas, T) * (pressure - water_vapour(T)) / (kR * T);
  if (gas == kHydrogen) {
    const double u = C / kZero;
    return 1e6 * det_exp(4.6449 + u * (3.3252 + u * (-10.901 + 8.0526 * u)) + m * (0.2898 + u * (-1.4330 + u * (3.9584 - 3.1666 * u))) + press);
  }
  const double t = T / 647.096, u = 1 - t;
  const double pure = water_vapour(T) * det_exp(-3.52839 / t + 7.12983 * power(u, 0.355) / t + 4.47770 * power(t, -0.41) * det_exp(u));
  return kWater * pure * det_exp(m * (0.137 + 0.049e-2 * C + 0.008e-4 * C * C) + press);
}

Balance dissolve(const Amounts& y, const GasState& s, double pressure, double T, double m) {
  Balance r;
  // water: what stands over the brine alone, pressed upon, in the gas as it is
  const double alone = vapour_pressure(T, m);
  if (alone < pressure) {
    const double volume = kWater / water(pressure, T).density;
    r.water = std::min(1.0, alone / pressure * det_exp(volume * (pressure - alone) / (kR * T) - s.log_fugacity_water));
  } else {
    r.water = 1;
  }
  for (std::size_t i = 0; i < kGases; ++i)
    if (y[i] > 0 && r.water < 1) r.dissolved[i] = y[i] * (1 - r.water) * pressure * det_exp(s.log_fugacity[i]) / henry(static_cast<int>(i), pressure, T, m);
  return r;
}
Balance dissolve(const Amounts& y, double pressure, double T, double m) { return dissolve(y, gas(y, pressure, T), pressure, T, m); }

}  // namespace stratonix::fluidprops
