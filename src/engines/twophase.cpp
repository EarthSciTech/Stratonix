// CO2 and brine as separate fluids (STX-TN-19 section 9.4). Every node has a control volume; the flow of each fluid between
// two nodes takes the mobility of the node it comes from, so that what leaves one volume enters the other. Unknowns per node:
// brine pressure, and CO2 saturation in the rock there with the lowest entry pressure. The saturation of the other rocks at
// the node follows from the same capillary pressure, so CO2 enters a tighter rock only above its entry pressure.
// With a GasMix (STX-TN-20 section 5) the gas also dissolves. At a node without gas the second unknown is then the share that
// the brine holds of what it could hold; gas appears where that share passes 1. The mole fractions of a mixture are solved
// after every solution of pressure and saturation, one gas after the other, until neither changes.
#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "stratonix/engines/flow.hpp"
#include "stratonix/core/detmath.hpp"
#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"
#include "stratonix/engines/walls.hpp"
#include "stratonix/engines/fem.hpp"

namespace stratonix::flow {
namespace {
using std::size_t;
size_t S(int i) { return static_cast<size_t>(i); }
[[noreturn]] void refuse(const std::string& w) { throw Error(ErrorCode::InvalidArgument, "two fluids: " + w); }

/// A value with its change by the brine pressure and the saturation of its node.
struct D {
  double v = 0, p = 0, s = 0;
  friend D operator+(const D& a, const D& b) { return {a.v + b.v, a.p + b.p, a.s + b.s}; }
  friend D operator-(const D& a, const D& b) { return {a.v - b.v, a.p - b.p, a.s - b.s}; }
  friend D operator*(const D& a, const D& b) { return {a.v * b.v, a.p * b.v + a.v * b.p, a.s * b.v + a.v * b.s}; }
  friend D operator*(double f, const D& a) { return {f * a.v, f * a.p, f * a.s}; }
  friend D operator/(const D& a, const D& b) { const double q = a.v / b.v; return {q, (a.p - q * b.p) / b.v, (a.s - q * b.s) / b.v}; }
};
/// A value and its slope.
struct Slope { double v = 0, d = 0; };
D chain(const Slope& f, const D& x) { return {f.v, f.d * x.p, f.d * x.s}; }
double power(double x, double n) { return x <= 0 ? 0 : n == 2 ? x * x : n == 3 ? x * x * x : det_exp(n * det_log(x)); }

/// Straight lines between points; beyond them the last line goes on, or the value stays.
Slope along(const std::vector<double>& x, const std::vector<double>& y, double at, bool go_on) {
  if (x.size() < 2) return {y.empty() ? 0 : y[0], 0};
  size_t k = static_cast<size_t>(std::upper_bound(x.begin(), x.end(), at) - x.begin());
  if (!go_on && k == 0) return {y.front(), 0};
  if (!go_on && k == x.size()) return {y.back(), 0};
  k = std::clamp<size_t>(k, 1, x.size() - 1);
  const double d = (y[k] - y[k - 1]) / (x[k] - x[k - 1]);
  return {y[k - 1] + d * (at - x[k - 1]), d};
}

/// Relative permeability and capillary pressure of a rock.
class Curves {
 public:
  explicit Curves(const Corey& c) : c_(c) {
    const bool table = !c.gas.empty();
    if (table) {
      if (c.gas.size() < 2 || c.gas[0] != 0 || c.water_permeability.size() != c.gas.size() || c.gas_permeability.size() != c.gas.size() || (!c.capillary.empty() && c.capillary.size() != c.gas.size())) refuse("a table of rock curves needs the same number of entries for every column, from CO2 saturation 0");
      for (size_t k = 1; k < c.gas.size(); ++k)
        if (!(c.gas[k] > c.gas[k - 1]) || c.water_permeability[k] > c.water_permeability[k - 1] || c.gas_permeability[k] < c.gas_permeability[k - 1] || (!c.capillary.empty() && c.capillary[k] < c.capillary[k - 1])) refuse("in a table of rock curves CO2 saturation, its permeability and capillary pressure rise, and the permeability for water falls");
      most = c.gas.back();
      if (!(most < 1 + 1e-12)) refuse("a CO2 saturation in a table of rock curves is above 1");
    } else {
      if (!(c.residual_water >= 0 && c.residual_water < 1 && c.residual_gas >= 0 && c.exponent_water >= 1 && c.exponent_gas >= 1 && c.end_gas > 0)) refuse("rock curves need a residual water saturation from 0 to 1, exponents of at least 1 and an end point above 0");
      most = 1 - c.residual_water;
    }
    land_ = c.residual_gas > 0 && c.residual_gas < most ? 1 / c.residual_gas - 1 / most : 0;
    traps_ = c.residual_gas > 0;
    // capillary pressure as straight lines, so that it can be read both ways
    if (table) {
      if (!c.capillary.empty()) { s_ = c.gas; pc_ = c.capillary; }
    } else if (c.pore_index > 0 || c.van_genuchten > 0) {
      const int n = 400;
      for (int k = 0; k <= 2 * n; ++k) {  // e: share of the mobile water that is left
        // finer near no CO2, where van Genuchten is steep; then by equal factors, because a tall column of
        // CO2, or a seal, asks for capillary pressures far above the entry pressure
        const double u = static_cast<double>(k) / n, e = k <= n ? 1 - 0.8 * u * u : det_exp(det_log(0.2) + (u - 1) * (det_log(1e-11) - det_log(0.2)));
        s_.push_back(most * (1 - e));
        const double m = c.van_genuchten;
        pc_.push_back(c.pore_index > 0 ? c.entry_pressure * det_exp(-det_log(e) / c.pore_index) : k == 0 ? 0 : c.entry_pressure * det_exp((1 - m) * det_log(det_exp(-det_log(e) / m) - 1)));
        pc_.back() += 1e-3 / e - 1e-3;  // the last traces of water are held ever more strongly: 1 kPa at a millionth, 1 MPa at a billionth
      }
    }
    if (pc_.empty()) { flat_ = true; pc_ = {c.entry_pressure}; }
    else flat_ = pc_.front() == pc_.back();
  }
  double most = 1;                      ///< largest CO2 saturation
  double entry() const { return pc_.front(); }
  bool flat() const { return flat_; }
  Slope capillary(double s) const { return flat_ ? Slope{pc_[0], 0} : along(s_, pc_, s, true); }
  /// CO2 saturation at a capillary pressure.
  Slope saturation(double pc) const {
    if (flat_ || pc <= pc_.front()) return {0, 0};
    const Slope r = along(pc_, s_, pc, true);
    return r.v >= most ? Slope{most, 0} : r;
  }
  Slope water(double s) const {
    if (!c_.gas.empty()) return along(c_.gas, c_.water_permeability, s, false);
    const double e = 1 - s / most;
    if (e >= 1) return {1, e > 1 ? 0 : -c_.exponent_water / most};
    if (e <= 0) return {0, 0};
    return {power(e, c_.exponent_water), -c_.exponent_water * power(e, c_.exponent_water - 1) / most};
  }
  /// While the saturation is below the largest so far, part of the CO2 is trapped (Land 1968) and only the rest flows.
  Slope free(double s, double largest) const {
    if (s >= largest || !traps_) return {s, 1};
    if (land_ == 0) return {0, 0};
    const double x = s - largest / (1 + land_ * largest);
    if (x <= 0) return {0, 0};
    const double root = std::sqrt(x * x + 4 * x / land_);
    return {0.5 * (x + root), 0.5 * (1 + (x + 2 / land_) / root)};
  }
  Slope gas(double s, double largest) const {
    const Slope f = free(s, largest);
    if (f.v <= 0) return {0, 0};
    if (!c_.gas.empty()) { const Slope k = along(c_.gas, c_.gas_permeability, f.v, false); return {k.v, k.d * f.d}; }
    const double e = std::min(1.0, f.v / most);
    return {c_.end_gas * power(e, c_.exponent_gas), f.v >= most ? 0 : c_.end_gas * c_.exponent_gas * (c_.exponent_gas == 1 ? 1 : power(e, c_.exponent_gas - 1)) / most * f.d};
  }

 private:
  Corey c_;
  std::vector<double> s_, pc_;
  double land_ = 0;
  bool flat_ = false, traps_ = false;
};

struct Properties {
  Fluid f;
  Slope density(double p) const { return f.pressure.size() > 1 ? along(f.pressure, f.density, p, true) : Slope{f.density[0] * (1 + f.compressibility * (p - (f.pressure.empty() ? 0 : f.pressure[0]))), f.density[0] * f.compressibility}; }
  Slope viscosity(double p) const { return f.pressure.size() > 1 ? along(f.pressure, f.viscosity, p, false) : Slope{f.viscosity[0], 0}; }
};
Properties properties(const Fluid& f, double density, double viscosity, const char* name) {
  Properties r{f};
  if (f.density.empty()) { r.f.density = {density}; r.f.viscosity = {viscosity}; }
  const size_t n = r.f.density.size();
  if (r.f.viscosity.size() != n || (n > 1 && r.f.pressure.size() != n)) refuse(std::string("the table of ") + name + " needs pressure, density and viscosity for every entry");
  for (size_t k = 0; k < n; ++k)
    if (!(r.f.density[k] > 0 && r.f.viscosity[k] > 0) || (k > 0 && !(r.f.pressure[k] > r.f.pressure[k - 1]))) refuse(std::string("density and viscosity of ") + name + " must be above 0, and the pressures of a table must rise");
  return r;
}

using fluidprops::Amounts;
using fluidprops::kGases;
constexpr size_t kG = static_cast<size_t>(kGases);
double sum_of(const Amounts& y) { double t = 0; for (double v : y) t += v; return t; }

/// Gas at one node: density, viscosity, and mol of every gas that a kg of brine takes up per unit of its share of the gas.
struct Props { Slope density, viscosity; std::array<Slope, kG> holds{}; };
/// From fluidprops, or for one composition from a table by temperature (1 K) and pressure (0.1 MPa).
class GasAtNodes {
 public:
  GasAtNodes(const GasMix& m, bool table, const Amounts& y, double highest) : m_(m), table_(table) {
    if (!table) { near_.resize(m.temperature.size()); return; }
    double low = 1e300, high = 0;
    for (double t : m.temperature) { low = std::min(low, within(t)); high = std::max(high, within(t)); }
    first_ = std::floor(low);
    columns_ = static_cast<size_t>(std::ceil(high) - first_) + 2;
    rows_ = 2 + static_cast<size_t>(std::min(fluidprops::kRange.highest, highest) / kStep);
    data_.resize(columns_ * rows_);
    parallel_for(columns_, 1, [&](size_t from, size_t to) {
      for (size_t c = from; c < to; ++c) {
        double volume = 0;
        for (size_t k = 1; k < rows_; ++k) data_[c * rows_ + k] = made(within(first_ + static_cast<double>(c)), std::min(kStep * static_cast<double>(k), fluidprops::kRange.highest), y, volume);
      }
    });
  }
  static double within(double t) { return std::clamp(t, fluidprops::kRange.coldest, fluidprops::kRange.warmest); }
  Props at(size_t node, double pressure, const Amounts& y, double& volume) const {
    const double t = within(m_.temperature[node]), P = std::clamp(pressure, kStep, fluidprops::kRange.highest);
    if (!table_) {
      // between two pressures of the table that the node would have for its composition; they are kept until that changes
      const size_t k = std::clamp<size_t>(static_cast<size_t>(P / kStep), 1, static_cast<size_t>(fluidprops::kRange.highest / kStep) - 1);
      Near& c = near_[node];
      if (c.row != k || c.y != y) {
        if (c.y == y && c.row == k + 1) { c.high = c.low; c.low = made(t, kStep * static_cast<double>(k), y, volume); }
        else if (c.y == y && c.row + 1 == k && c.row > 0) { c.low = c.high; c.high = made(t, kStep * static_cast<double>(k + 1), y, volume); }
        else { c.low = made(t, kStep * static_cast<double>(k), y, volume); c.high = made(t, kStep * static_cast<double>(k + 1), y, volume); }
        c.row = k;
        c.y = y;
      }
      const double w = P / kStep - static_cast<double>(k);
      auto between = [&](const Slope& a, const Slope& b) { return Slope{a.v + w * (b.v - a.v), (b.v - a.v) / kStep}; };
      Props r{between(c.low.density, c.high.density), between(c.low.viscosity, c.high.viscosity), {}};
      for (size_t g = 0; g < kG; ++g) r.holds[g] = between(c.low.holds[g], c.high.holds[g]);
      return r;
    }
    const size_t c = std::min(columns_ - 2, static_cast<size_t>(t - first_)), k = std::clamp<size_t>(static_cast<size_t>(P / kStep), 1, rows_ - 2);
    const double u = t - first_ - static_cast<double>(c), w = P / kStep - static_cast<double>(k);
    const Props &a = data_[c * rows_ + k], &b = data_[c * rows_ + k + 1], &d = data_[(c + 1) * rows_ + k], &e = data_[(c + 1) * rows_ + k + 1];
    auto between = [&](double a0, double a1, double b0, double b1) {
      const double lo = (1 - u) * a0 + u * b0, hi = (1 - u) * a1 + u * b1;
      return Slope{lo + w * (hi - lo), (hi - lo) / kStep};
    };
    Props r;
    r.density = between(a.density.v, b.density.v, d.density.v, e.density.v);
    r.viscosity = between(a.viscosity.v, b.viscosity.v, d.viscosity.v, e.viscosity.v);
    for (size_t g = 0; g < kG; ++g) r.holds[g] = between(a.holds[g].v, b.holds[g].v, d.holds[g].v, e.holds[g].v);
    return r;
  }

  void forget() const { std::fill(near_.begin(), near_.end(), Near{}); }

 private:
  static constexpr double kStep = 1e5;
  Props made(double t, double P, const Amounts& y, double& volume) const {
    const fluidprops::GasSlopes q = fluidprops::gas_slopes(y, P, t, volume);
    Props r{{q.at.density, q.density}, {q.at.viscosity, q.viscosity}, {}};
    if (!m_.dissolves) return r;
    const double dry = 1 - fluidprops::dissolve(y, q.at, P, t, m_.molality).water, salt = 1 - fluidprops::salt_fraction(m_.molality), h = 1e-4 * P;
    if (!(dry > 0)) return r;
    for (int g = 0; g < kGases; ++g) {
      const size_t k = static_cast<size_t>(g);
      const double a = fluidprops::henry(g, P, t, m_.molality), b = fluidprops::henry(g, P - h, t, m_.molality), v = salt * dry * P * det_exp(q.at.log_fugacity[k]) / a;
      r.holds[k] = {v, v * (1 / P + q.log_fugacity[k] - (a - b) / (h * a))};
    }
    return r;
  }
  struct Near { size_t row = 0; Amounts y{}; Props low, high; };
  const GasMix& m_;
  mutable std::vector<Near> near_;  // per node; every node is asked by one thread at a time
  bool table_;
  double first_ = 0;
  size_t columns_ = 0, rows_ = 0;
  std::vector<Props> data_;
};

/// 2 x 2 blocks per pair of nodes, in compressed rows of single numbers.
struct Blocks {
  std::vector<size_t> start{0};  // per node
  std::vector<int> col;
  CsrMatrix A;
  double* row(size_t i, size_t k, int equation) { return &A.val[4 * start[i] + 2 * (static_cast<size_t>(equation) * (start[i + 1] - start[i]) + k - start[i])]; }
  const double* row(size_t i, size_t k, int equation) const { return &A.val[4 * start[i] + 2 * (static_cast<size_t>(equation) * (start[i + 1] - start[i]) + k - start[i])]; }
  size_t place(size_t i, int j) const {
    const auto a = col.begin() + static_cast<std::ptrdiff_t>(start[i]), b = col.begin() + static_cast<std::ptrdiff_t>(start[i + 1]);
    return static_cast<size_t>(std::lower_bound(a, b, j) - col.begin());
  }
};
/// Incomplete factors without fill, for the amounts of one gas: what flows only downstream is then nearly solved at once.
class Factors final : public Preconditioner {
 public:
  Factors(const CsrMatrix& A, const std::vector<size_t>& diagonal) : A_(A), diagonal_(diagonal), lu_(A.val) {
    std::vector<std::ptrdiff_t> at(A.rows, -1);
    for (size_t i = 0; i < A.rows; ++i) {
      for (size_t k = A.start[i]; k < A.start[i + 1]; ++k) at[S(A.col[k])] = static_cast<std::ptrdiff_t>(k);
      for (size_t k = A.start[i]; k < diagonal[i]; ++k) {
        if (lu_[k] == 0) continue;
        const size_t j = S(A.col[k]);
        lu_[k] *= lu_[diagonal[j]];  // which holds its inverse
        for (size_t q = diagonal[j] + 1; q < A.start[j + 1]; ++q)
          if (const std::ptrdiff_t to = at[S(A.col[q])]; to >= 0) lu_[static_cast<size_t>(to)] -= lu_[k] * lu_[q];
      }
      lu_[diagonal[i]] = 1 / lu_[diagonal[i]];
      for (size_t k = A.start[i]; k < A.start[i + 1]; ++k) at[S(A.col[k])] = -1;
    }
  }
  void apply(const std::vector<double>& r, std::vector<double>& z) const override {
    z = r;
    for (size_t i = 0; i < z.size(); ++i)
      for (size_t k = A_.start[i]; k < diagonal_[i]; ++k) z[i] -= lu_[k] * z[S(A_.col[k])];
    for (size_t i = z.size(); i-- > 0;) {
      for (size_t k = diagonal_[i] + 1; k < A_.start[i + 1]; ++k) z[i] -= lu_[k] * z[S(A_.col[k])];
      z[i] *= lu_[diagonal_[i]];
    }
  }

  std::string describe() const override { return "incomplete factors"; }

 private:
  const CsrMatrix& A_;
  const std::vector<size_t>& diagonal_;
  std::vector<double> lu_;
};
/// First the pressure, by multigrid, on the sum of the two balances from which the saturation of the node has been
/// taken out; then both unknowns, by incomplete factors (constrained pressure residual, Wallis 1983).
class PressureFirst final : public Preconditioner {
 public:
  /// `pressure`: the multigrid of an earlier matrix, or null; the one used is left there.
  PressureFirst(const Blocks& b, const CsrMatrix* ties, std::shared_ptr<const Preconditioner>& pressure) : b_(b) {
    const size_t n = b.start.size() - 1;
    weight_.resize(n);
    CsrMatrix P;
    P.rows = P.cols = n;
    P.start = b.start;
    P.col = b.col;
    P.val.resize(b.col.size());
    diagonal_.resize(n);
    for (size_t i = 0; i < n; ++i) {
      const size_t d = diagonal_[i] = b.place(i, static_cast<int>(i));
      const double w = b.row(i, d, 0)[1], g = b.row(i, d, 1)[1];
      weight_[i] = std::fabs(g - w) > 1e-12 * (std::fabs(g) + std::fabs(w)) && w <= 0 && g >= 0 ? std::array<double, 2>{g / (g - w), -w / (g - w)} : std::array<double, 2>{0.5, 0.5};
      for (size_t k = b.start[i]; k < b.start[i + 1]; ++k) P.val[k] = weight_[i][0] * b.row(i, k, 0)[0] + weight_[i][1] * b.row(i, k, 1)[0];
    }
    MultigridOptions o;
    o.ties = ties;
    o.strength = 0.25;
    if (!pressure) pressure = multigrid_preconditioner(P, o);
    pressure_ = pressure;
    // incomplete factors without fill, by 2 x 2 blocks
    lu_.resize(4 * b.col.size());
    for (size_t i = 0; i < n; ++i)
      for (size_t k = b.start[i]; k < b.start[i + 1]; ++k)
        for (int e : {0, 1})
          for (int u : {0, 1}) lu_[4 * k + S(2 * e + u)] = b.row(i, k, e)[u];
    std::vector<std::ptrdiff_t> at(n, -1);
    for (size_t i = 0; i < n; ++i) {
      for (size_t k = b.start[i]; k < b.start[i + 1]; ++k) at[S(b.col[k])] = static_cast<std::ptrdiff_t>(k);
      for (size_t k = b.start[i]; k < diagonal_[i]; ++k) {
        const size_t j = S(b.col[k]);
        double L[4];
        const double *a = &lu_[4 * k], *d = &lu_[4 * diagonal_[j]];  // the diagonal holds its inverse
        L[0] = a[0] * d[0] + a[1] * d[2]; L[1] = a[0] * d[1] + a[1] * d[3];
        L[2] = a[2] * d[0] + a[3] * d[2]; L[3] = a[2] * d[1] + a[3] * d[3];
        std::copy(L, L + 4, &lu_[4 * k]);
        for (size_t q = diagonal_[j] + 1; q < b.start[j + 1]; ++q) {
          const std::ptrdiff_t to = at[S(b.col[q])];
          if (to < 0) continue;
          const double* u = &lu_[4 * q];
          double* x = &lu_[4 * static_cast<size_t>(to)];
          x[0] -= L[0] * u[0] + L[1] * u[2]; x[1] -= L[0] * u[1] + L[1] * u[3];
          x[2] -= L[2] * u[0] + L[3] * u[2]; x[3] -= L[2] * u[1] + L[3] * u[3];
        }
      }
      double* d = &lu_[4 * diagonal_[i]];
      const double det = d[0] * d[3] - d[1] * d[2];
      if (det != 0) {
        const double x[4] = {d[3] / det, -d[1] / det, -d[2] / det, d[0] / det};
        std::copy(x, x + 4, d);
      }
      for (size_t k = b.start[i]; k < b.start[i + 1]; ++k) at[S(b.col[k])] = -1;
    }
  }
  void apply(const std::vector<double>& r, std::vector<double>& z) const override {
    const size_t n = weight_.size();
    std::vector<double> rp(n), zp;
    for (size_t i = 0; i < n; ++i) rp[i] = weight_[i][0] * r[2 * i] + weight_[i][1] * r[2 * i + 1];
    pressure_->apply(rp, zp);
    std::vector<double> first(2 * n, 0.0), left;
    for (size_t i = 0; i < n; ++i) first[2 * i] = zp[i];
    multiply(b_.A, first, left);
    for (size_t k = 0; k < 2 * n; ++k) left[k] = r[k] - left[k];
    for (size_t i = 0; i < n; ++i)
      for (size_t k = b_.start[i]; k < diagonal_[i]; ++k) {
        const size_t j = S(b_.col[k]);
        const double* L = &lu_[4 * k];
        left[2 * i] -= L[0] * left[2 * j] + L[1] * left[2 * j + 1];
        left[2 * i + 1] -= L[2] * left[2 * j] + L[3] * left[2 * j + 1];
      }
    for (size_t i = n; i-- > 0;) {
      for (size_t k = diagonal_[i] + 1; k < b_.start[i + 1]; ++k) {
        const size_t j = S(b_.col[k]);
        const double* U = &lu_[4 * k];
        left[2 * i] -= U[0] * left[2 * j] + U[1] * left[2 * j + 1];
        left[2 * i + 1] -= U[2] * left[2 * j] + U[3] * left[2 * j + 1];
      }
      const double *d = &lu_[4 * diagonal_[i]], a = left[2 * i], b = left[2 * i + 1];
      left[2 * i] = d[0] * a + d[1] * b;
      left[2 * i + 1] = d[2] * a + d[3] * b;
    }
    z.resize(2 * n);
    for (size_t k = 0; k < 2 * n; ++k) z[k] = first[k] + left[k];
  }
  std::string describe() const override { return "pressure by " + pressure_->describe() + ", then incomplete factors"; }

 private:
  const Blocks& b_;
  std::vector<std::array<double, 2>> weight_;
  std::vector<size_t> diagonal_;
  std::shared_ptr<const Preconditioner> pressure_;
  std::vector<double> lu_;
};
}  // namespace

double gas_saturation(const Corey& curves, double capillary_pressure) { return Curves(curves).saturation(capillary_pressure).v; }
double density(const Fluid& f, double pressure) { return properties(f, 0, 0, "a fluid").density(pressure).v; }

TwoPhaseResult run_two_phase(const TwoPhaseInput& in) {
  if (!in.mesh || in.mesh->cells() == 0) refuse("no mesh");
  const VolumeMesh& m = *in.mesh;
  const size_t cells = m.cells(), n = m.nodes.size();
  if (in.permeability.size() != cells || in.porosity.size() != cells) refuse("permeability and porosity are needed for every cell");
  if ((!in.storage.empty() && in.storage.size() != cells) || (!in.rock.empty() && in.rock.size() != cells)) refuse("storage and rock are needed for every cell, or for none");
  if ((!in.initial.empty() && in.initial.size() != n) || (!in.initial_gas.empty() && in.initial_gas.size() != n)) refuse("the state at the start is needed for every node");
  if (in.curves.empty()) refuse("no rock curves");
  if (!(in.end > 0)) refuse("the end lies at the start");
  if (in.exchange && (in.exchange->relaxation.size() != n || !in.exchange->opened)) refuse("two-way coupling needs its relaxation for every node and the answer of the rock");
  const GasMix* mix = in.mix;
  if (mix && (mix->temperature.size() != n || mix->injected.size() != in.wells.size() || (!mix->diffusion.empty() && mix->diffusion.size() != cells) || (!mix->initial_dissolved.empty() && mix->initial_dissolved.size() != n)))
    refuse("a gas mixture needs the temperature of every node and the composition of the gas of every well");
  const Fluid unused{{}, {1}, {1}, 0};
  const Properties water = mix ? Properties{unused} : properties(in.water, in.density_water, in.viscosity_water, "brine"), gas = mix ? Properties{unused} : properties(in.gas, in.density_gas, in.viscosity_gas, "CO2");

  // rocks: those of the cells, then the faults
  std::vector<Curves> curves;
  for (auto& c : in.curves) curves.emplace_back(c);
  const size_t rocks = curves.size();
  for (auto& c : in.fault_curves) curves.emplace_back(c);
  auto rock_of = [&](size_t c) { return in.rock.empty() ? 0 : S(in.rock[c]); };
  for (size_t c = 0; c < cells; ++c)
    if (rock_of(c) >= rocks) refuse("cell " + std::to_string(c) + " names no rock curves");

  // connections and control volumes
  Input flow;
  flow.mesh = in.mesh;
  flow.overlaps = in.overlaps;
  flow.permeability = in.permeability;
  flow.across = in.across;
  flow.viscosity = 1;
  flow.fault_rock = in.fault_rock;
  flow.wells = in.wells;
  flow.at_corners = true;
  std::vector<int> cell_rock;
  for (size_t c = 0; c < cells; ++c) cell_rock.push_back(static_cast<int>(rock_of(c)));
  const std::vector<Link> link = links(flow, cell_rock);
  struct Piece { size_t rock; double pores = 0, storage = 0, opens = 0; };  // of a control volume; also the faults at the node, without volume
  std::vector<std::vector<Piece>> piece(n);
  auto slot = [&](int node, size_t rock) {
    auto& v = piece[S(node)];
    for (size_t k = 0; k < v.size(); ++k)
      if (v[k].rock == rock) return static_cast<int>(k);
    v.push_back({rock});
    return static_cast<int>(v.size()) - 1;
  };
  std::vector<double> part(m.cell_nodes.size(), 0.0);  // volume of every cell that belongs to its nodes
  for (size_t c = 0; c < cells; ++c) {
    const fem::CellShape s = fem::cell_shape(m, c);
    for (size_t i = 0; i < s.n; ++i) {
      double v = 0;
      for (size_t q = 0; q < s.points; ++q) v += s.point[q].weight * s.point[q].n[i];
      part[m.start[c] + i] = v;
      const int node = m.cell_nodes[m.start[c] + i];
      Piece& p = piece[S(node)][S(slot(node, rock_of(c)))];
      p.pores += v * in.porosity[c];
      if (!in.storage.empty()) p.storage += v * in.storage[c];
      p.opens += v * (in.opens.empty() ? in.porosity[c] : in.opens[c]);
    }
  }
  std::vector<size_t> main(n, 0);  // per node: the piece with the lowest entry pressure (the larger one, if two are equal)
  for (size_t i = 0; i < n; ++i) {
    if (piece[i].empty()) refuse("node " + std::to_string(i) + " belongs to no cell");
    for (size_t k = 1; k < piece[i].size(); ++k) {
      const double a = curves[piece[i][k].rock].entry(), b = curves[piece[i][main[i]].rock].entry();
      if (a < b || (a == b && piece[i][k].pores > piece[i][main[i]].pores)) main[i] = k;
    }
  }
  double wrong = 0, right_way = 0;
  for (auto& l : link) (l.value < 0 ? wrong : right_way) += std::fabs(l.value);
  std::vector<std::array<int, 2>> at_ends;
  for (auto& l : link) {
    const size_t rock = l.rock >= 0 ? S(l.rock) : rocks + S(-1 - l.rock);
    if (rock >= curves.size()) refuse("fault " + std::to_string(-1 - l.rock) + " needs the curves of its rock, with an entry pressure");
    at_ends.push_back({slot(l.a, rock), slot(l.b, rock)});
  }

  // the matrix
  Blocks b;
  {
    std::vector<std::vector<int>> beside(n);
    for (auto& l : link) { beside[S(l.a)].push_back(l.b); beside[S(l.b)].push_back(l.a); }
    for (size_t i = 0; i < n; ++i) {
      beside[i].push_back(static_cast<int>(i));
      std::sort(beside[i].begin(), beside[i].end());
      beside[i].erase(std::unique(beside[i].begin(), beside[i].end()), beside[i].end());
      b.col.insert(b.col.end(), beside[i].begin(), beside[i].end());
      b.start.push_back(b.col.size());
    }
    b.A.rows = b.A.cols = 2 * n;
    b.A.start = {0};
    for (size_t i = 0; i < n; ++i)
      for (int e = 0; e < 2; ++e) {
        for (size_t k = b.start[i]; k < b.start[i + 1]; ++k) { b.A.col.push_back(2 * b.col[k]); b.A.col.push_back(2 * b.col[k] + 1); }
        b.A.start.push_back(b.A.col.size());
      }
    b.A.val.assign(b.A.col.size(), 0.0);
  }
  std::vector<size_t> diagonal(n);
  for (size_t i = 0; i < n; ++i) diagonal[i] = b.place(i, static_cast<int>(i));
  std::vector<std::array<size_t, 2>> off;  // per connection: a's row at b, b's row at a
  for (auto& l : link) off.push_back({b.place(S(l.a), l.b), b.place(S(l.b), l.a)});
  CsrMatrix ties;
  {
    Triplets t;
    for (auto& l : link) {
      if (!(l.value > 0)) continue;
      const Vec3 d = m.nodes[S(l.a)] - m.nodes[S(l.b)];
      const double v = l.through ? l.value : l.value / std::max(dot(d, d), 1e-300);
      t.add(l.a, l.b, v);
      t.add(l.b, l.a, v);
    }
    ties = csr_from_triplets(n, n, t);
  }

  // the state at the start
  std::vector<double> p0 = in.initial.empty() ? std::vector<double>(n, 0.0) : in.initial, s0 = in.initial_gas.empty() ? std::vector<double>(n, 0.0) : in.initial_gas;
  std::vector<char> fixed(n, 0);
  for (auto& [i, v] : in.fixed) { (void)v; fixed.at(S(i)) = 1; }
  for (size_t i = 0; i < n; ++i)
    if (!(s0[i] >= 0) || s0[i] > curves[piece[i][main[i]].rock].most + 1e-12) refuse("the CO2 saturation at the start of node " + std::to_string(i) + " is not possible in its rock");
  std::vector<double> p = p0, s = s0, largest = s0;

  // with a GasMix: the gases in the model, their mole fractions at every node, and the brine there
  std::vector<char> gassy(n, 1);   // whether s is the saturation; else the share that the brine holds
  std::vector<Amounts> share(n);   // of the gas, or of what would leave the brine first
  std::vector<size_t> kinds;
  struct Brine { double density = 0, compressibility = 0, viscosity = 0, pressure = 0; };
  std::vector<Brine> brine_at(mix ? n : 0);
  std::vector<double> volume_near(mix ? n : 0, 0.0);
  std::vector<Amounts> each_volume(mix ? n : 0);
  std::unique_ptr<GasAtNodes> gas_at;
  bool several = false;
  double unit_mass = 1;            // kg/mol, by which the amounts of a mixture are counted: equal amounts then take nearly equal room
  if (mix) {
    Amounts first = mix->initial, any{};
    for (size_t w = 0; w < in.wells.size(); ++w) {
      const bool feeds = std::any_of(in.wells[w].schedule.begin(), in.wells[w].schedule.end(), [](auto& q) { return q.rate > 0; });
      if (!feeds) continue;
      if (std::fabs(sum_of(mix->injected[w]) - 1) > 1e-6) refuse("the mole fractions of the gas of well " + in.wells[w].name + " do not add up to 1");
      if (sum_of(first) == 0) first = mix->injected[w];
      for (size_t g = 0; g < kG; ++g) { any[g] += mix->injected[w][g]; several = several || mix->injected[w][g] != first[g]; }
    }
    if (std::fabs(sum_of(first) - 1) > 1e-6) refuse("the mole fractions of the gas at the start do not add up to 1");
    int there = 0;
    for (size_t g = 0; g < kG; ++g)
      if (any[g] + first[g] > 0) { kinds.push_back(g); ++there; }
    several = several || (there > 1 && mix->dissolves);  // the gases dissolve by different shares
    unit_mass = fluidprops::molar_mass(first);
    if (several && !in.gas_injection.empty()) refuse("gas fed into nodes has no composition; use wells");
    std::fill(share.begin(), share.end(), first);
    double highest = 0;
    for (size_t i = 0; i < n; ++i) {
      const double P = std::clamp(p0[i], 1e5, fluidprops::kRange.highest), T = GasAtNodes::within(mix->temperature[i]);
      const auto q = fluidprops::brine(P, T, mix->molality);
      brine_at[i] = {q.density, q.compressibility, q.viscosity, P};
      for (int g = 0; g < kGases; ++g) each_volume[i][S(g)] = fluidprops::dissolved_volume(g, T);
      highest = std::max(highest, p0[i]);
      if (s0[i] == 0 && mix->dissolves) {
        gassy[i] = 0;
        if (!mix->initial_dissolved.empty()) s[i] = std::clamp(mix->initial_dissolved[i], 0.0, 1.0);
      }
    }
    gas_at = std::make_unique<GasAtNodes>(*mix, !several, first, 2.5 * highest + 10e6);
    largest = s0;
  }

  // what every node needs, for a state
  struct Here {
    D capillary, water_density, gas_density, mean;  // mean: pressure in the pores, by saturation
    D brine, ratio;                                 // kg of brine without gas per m3 of what flows as brine; gas dissolved per kg of it
    D amount;                                       // gas in a m3 of gas; amounts of gas are kg, or mol times one molar mass for a mixture
    double held = 0;                                // kg of gas dissolved per kg of brine
    Props props;
  };
  struct Phase { D saturation, water, gas; };                       // of a piece; mobility times density
  std::vector<size_t> first{0};
  for (size_t i = 0; i < n; ++i) first.push_back(first.back() + piece[i].size());
  std::vector<Here> here(n);
  std::vector<Phase> phase(first.back());
  auto saturations = [&](size_t i, double at, D& pc, auto each, bool moves = true) {  // of every piece, from that of the main one
    const Curves& c = curves[piece[i][main[i]].rock];
    const D x{at, 0, moves ? 1.0 : 0.0};
    pc = chain(c.capillary(std::max(at, 0.0)), x);
    for (size_t k = 0; k < piece[i].size(); ++k) {
      const Curves& q = curves[piece[i][k].rock];
      if (piece[i][k].rock == piece[i][main[i]].rock || (q.flat() && pc.v >= q.entry())) each(k, x);
      else each(k, at > 0 ? chain(q.saturation(pc.v), pc) : D{});
    }
  };
  auto look = [&](const std::vector<double>& p, const std::vector<double>& s, std::vector<Here>& here, std::vector<Phase>* phase) {
    parallel_for(n, 512, [&](size_t from, size_t to) {
      for (size_t i = from; i < to; ++i) {
        Here& h = here[i];
        const D pw{p[i], 1, 0};
        D old;  // capillary pressure at the largest saturation so far, for the trapped part of the other rocks
        std::vector<double> before(piece[i].size());
        saturations(i, largest[i], old, [&](size_t k, const D& v) { before[k] = v.v; });
        D volume{}, pores{};
        std::vector<D> sat(piece[i].size());
        saturations(i, gassy[i] ? s[i] : 0, h.capillary, [&](size_t k, const D& v) { sat[k] = v; }, gassy[i] != 0);
        const D pg = pw + h.capillary;
        if (!mix) {
          h.water_density = h.brine = chain(water.density(p[i]), pw);
          h.gas_density = h.amount = chain(gas.density(pg.v), pg);
        } else {
          const Brine& b = brine_at[i];
          h.props = gas_at->at(i, pg.v, share[i], volume_near[i]);
          h.gas_density = chain(h.props.density, pg);
          h.amount = (unit_mass / fluidprops::molar_mass(share[i])) * h.gas_density;
          D held{}, swell{}, kg{};  // amount, m3 and kg of gas per kg of brine, when it holds all it can
          for (size_t g : kinds) {
            const D n = share[i][g] * chain(h.props.holds[g], pg);
            held = held + unit_mass * n;
            kg = kg + fluidprops::molar_mass(static_cast<int>(g)) * n;
            swell = swell + each_volume[i][g] * n;
          }
          const D full = gassy[i] ? D{1, 0, 0} : D{s[i], 0, 1}, alone{b.density * (1 + b.compressibility * (p[i] - b.pressure)), b.density * b.compressibility, 0};
          h.ratio = full * held;
          h.brine = alone / (D{1, 0, 0} + full * swell * alone);
          h.water_density = h.brine * (D{1, 0, 0} + full * kg);
          h.held = full.v * kg.v;
        }
        for (size_t k = 0; k < piece[i].size(); ++k) { volume = volume + piece[i][k].pores * sat[k]; pores.v += piece[i][k].pores; }
        h.mean = pw + (1 / std::max(pores.v, 1e-300)) * (volume * h.capillary);
        if (!phase) continue;
        const D mw = mix ? D{brine_at[i].viscosity, 0, 0} : chain(water.viscosity(p[i]), pw), mg = mix ? chain(h.props.viscosity, pg) : chain(gas.viscosity(pg.v), pg), kw = h.brine / mw, kg = h.amount / mg;
        for (size_t k = 0; k < piece[i].size(); ++k) {
          Phase& q = (*phase)[first[i] + k];
          const Curves& c = curves[piece[i][k].rock];
          q.saturation = sat[k];
          q.water = chain(c.water(sat[k].v), sat[k]) * kw;
          q.gas = chain(c.gas(sat[k].v, before[k]), sat[k]) * kg;
        }
      }
    });
  };
  look(p, s, here, &phase);
  std::vector<double> mean0(n), density0(n), gas_density0(n);
  for (size_t i = 0; i < n; ++i) { mean0[i] = here[i].mean.v; density0[i] = here[i].water_density.v; gas_density0[i] = here[i].amount.v; }
  for (auto& [i, v] : in.fixed) p[S(i)] = v;  // held away from the start, or at it

  // two-way coupling: volume that the rock has opened at every node, and what the present step expects of it
  std::vector<double> opened(n, 0.0), expected_at(n, 0.0), opening(n, 0.0);
  auto mass = [&](size_t i, const Here& h, const std::vector<Phase>& phase, D& w, D& g) {
    w = g = {};
    double opens = 0;
    for (auto& q : piece[i]) opens += q.opens;
    const D rise = h.mean - D{mean0[i], 0, 0};
    D extra{};
    if (in.exchange) extra = D{opened[i] + opening[i], 0, 0} + in.exchange->relaxation[i] * (h.mean - D{expected_at[i], 0, 0});
    for (size_t k = 0; k < piece[i].size(); ++k) {
      const Piece& q = piece[i][k];
      if (!(q.pores > 0)) continue;
      const D volume = D{q.pores, 0, 0} + q.storage * rise + (q.opens / std::max(opens, 1e-300)) * extra, sat = phase[first[i] + k].saturation;
      const D wet = volume * (D{1, 0, 0} - sat) * h.brine;
      g = g + volume * sat * h.amount + wet * h.ratio;
      w = w + wet;
    }
  };
  std::vector<double> pores(n, 0.0), old_water(n), old_gas(n);
  for (size_t i = 0; i < n; ++i) {
    for (auto& q : piece[i]) pores[i] += q.pores;
    expected_at[i] = mean0[i];
    D w, g;
    mass(i, here[i], phase, w, g);
    old_water[i] = w.v;
    old_gas[i] = g.v;
  }

  // diffusion of dissolved gas: conductances in m3/s
  struct Seep { size_t a, b, at_a, at_b; double value; };
  std::vector<Seep> seep;
  if (mix && !mix->diffusion.empty()) {
    Input q;
    q.mesh = in.mesh;
    q.overlaps = in.overlaps;
    q.viscosity = 1;
    q.at_corners = true;
    double mean = 0;
    for (double v : mix->diffusion) { q.permeability.push_back({v, v, v}); mean += v / static_cast<double>(cells); }
    if (in.fault_rock) q.fault_rock = [&, mean](int f, const Vec3& at) { return FaultRock{mean, in.fault_rock(f, at).thickness, 0}; };
    if (mean > 0)
      for (auto& l : links(q, std::vector<int>(cells, 0)))
        if (l.value > 0) seep.push_back({S(l.a), S(l.b), b.place(S(l.a), l.b), b.place(S(l.b), l.a), l.value});
  }

  // wells
  std::vector<std::vector<double>> index;
  std::vector<char> on_limit(in.wells.size(), 0);
  TwoPhaseResult r;
  r.wells.resize(in.wells.size());
  r.backward = wrong / std::max(right_way + wrong, 1e-300);
  for (size_t w = 0; w < in.wells.size(); ++w) index.push_back(well_index(flow, w, &r.wells[w].equivalent_radius));
  auto period = [&](size_t w, double t) {
    WellPeriod q;
    for (auto& k : in.wells[w].schedule)
      if (k.from <= t + 1e-9 * std::max(1.0, t)) q = k;
    return q;
  };
  std::vector<double> steady(n, 0.0);  // kg/s of CO2
  for (auto& [i, v] : in.gas_injection) steady.at(S(i)) += v * gas_density0[S(i)];

  std::unique_ptr<HeatCarrier> heat;
  if (in.heat) {
    if (in.heat->injected.size() != in.wells.size() || !(in.heat->gas_capacity > 0)) refuse("heat needs the heat capacity of CO2 and the temperature of the fluid of every well");
    Input q;
    q.mesh = in.mesh;
    q.overlaps = in.overlaps;
    q.fault_rock = in.fault_rock;
    q.heat = in.heat;
    heat = std::make_unique<HeatCarrier>(q, fixed);
  }

  // A few conductances of poor cells are negative: they correct the others where one fluid flows, but between nodes of very
  // different mobility they would push a fluid against its potential. They count only while both ends, and all nodes
  // around them, hold brine alone at the start of a step.
  std::vector<char> brine_only(n, 1);

  // balances: rest = new - old - dt (what comes in); per connection a -> b
  std::vector<double> rest(2 * n), in_water(n), in_gas(n), crossed(link.size()), crossed_water(link.size()), carried(link.size());  // carried: gas dissolved in the brine
  std::vector<double> wet(n);  // kg/s per conductance of diffusion: brine at the node
  std::vector<std::vector<double>> fed, out_gas, out_water;  // kg/s: gas into every node of every well; gas and brine out of it
  for (auto& w : in.wells) { fed.emplace_back(w.nodes.size(), 0.0); out_gas.push_back(fed.back()); out_water.push_back(fed.back()); }
  std::vector<double> bore(in.wells.size(), kNaN), given(in.wells.size(), 0.0);
  std::vector<double> taken(in.wells.size(), 0.0);  // kg/s of CO2 out of producers
  std::vector<double> counted(in.wells.size(), 1.0);  // amount of a kg of the gas of a well
  if (mix)
    for (size_t w = 0; w < in.wells.size(); ++w)
      if (sum_of(mix->injected[w]) > 0) counted[w] = unit_mass / fluidprops::molar_mass(mix->injected[w]);
  auto balance = [&](double t, double dt, bool matrix) {
    if (matrix) std::fill(b.A.val.begin(), b.A.val.end(), 0.0);
    std::fill(in_water.begin(), in_water.end(), 0.0);
    in_gas = steady;
    for (auto* f : {&fed, &out_gas, &out_water})
      for (auto& v : *f) std::fill(v.begin(), v.end(), 0.0);
    for (size_t k = 0; k < link.size(); ++k) {
      const Link& l = link[k];
      crossed[k] = crossed_water[k] = carried[k] = 0;
      if (l.value < 0 && !(brine_only[S(l.a)] && brine_only[S(l.b)])) continue;
      const size_t a = S(l.a), c = S(l.b);
      const Here &A = here[a], &C = here[c];
      const Phase &pa = phase[first[a] + S(at_ends[k][0])], &pc = phase[first[c] + S(at_ends[k][1])];
      const double fall = 0.5 * in.gravity * (m.nodes[a].z - m.nodes[c].z);
      for (int e = 0; e < 2; ++e) {
        // potential of a less that of c, and its change with the unknowns of both
        double drive, da[2], dc[2];
        if (e == 0) {
          drive = (p[a] - p0[a]) - (p[c] - p0[c]) + fall * (A.water_density.v + C.water_density.v - density0[a] - density0[c]);
          da[0] = 1 + fall * A.water_density.p; da[1] = fall * A.water_density.s;
          dc[0] = -1 + fall * C.water_density.p; dc[1] = fall * C.water_density.s;
        } else {
          drive = p[a] + A.capillary.v - p[c] - C.capillary.v + fall * (A.gas_density.v + C.gas_density.v);
          da[0] = 1 + fall * A.gas_density.p; da[1] = A.capillary.s + fall * A.gas_density.s;
          dc[0] = -1 + fall * C.gas_density.p; dc[1] = -C.capillary.s + fall * C.gas_density.s;
        }
        const bool from_a = l.value * drive >= 0;
        const D& mob = e == 0 ? (from_a ? pa.water : pc.water) : (from_a ? pa.gas : pc.gas);
        if (mob.v == 0 && mob.p == 0 && mob.s == 0) continue;
        const double q = l.value * mob.v * drive;
        (e == 0 ? in_water : in_gas)[a] -= q;
        (e == 0 ? in_water : in_gas)[c] += q;
        (e == 0 ? crossed_water : crossed)[k] = q;
        const D& ratio = from_a ? A.ratio : C.ratio;
        const bool carries = e == 0 && mix && (ratio.v != 0 || ratio.s != 0);
        if (carries) {
          in_gas[a] -= q * ratio.v;
          in_gas[c] += q * ratio.v;
          carried[k] = q * ratio.v;
        }
        if (!matrix) continue;
        double qa[2], qc[2];
        for (int u = 0; u < 2; ++u) {
          qa[u] = l.value * mob.v * da[u];
          qc[u] = l.value * mob.v * dc[u];
        }
        double* up = from_a ? qa : qc;
        up[0] += l.value * drive * mob.p;
        up[1] += l.value * drive * mob.s;
        if (carries) {
          double ga[2] = {qa[0] * ratio.v, qa[1] * ratio.v}, gc[2] = {qc[0] * ratio.v, qc[1] * ratio.v};
          (from_a ? ga : gc)[0] += q * ratio.p;
          (from_a ? ga : gc)[1] += q * ratio.s;
          for (int u = 0; u < 2; ++u) {
            b.row(a, diagonal[a], 1)[u] += dt * ga[u];
            b.row(a, off[k][0], 1)[u] += dt * gc[u];
            b.row(c, diagonal[c], 1)[u] -= dt * gc[u];
            b.row(c, off[k][1], 1)[u] -= dt * ga[u];
          }
        }
        for (int u = 0; u < 2; ++u) {
          b.row(a, diagonal[a], e)[u] += dt * qa[u];
          b.row(a, off[k][0], e)[u] += dt * qc[u];
          b.row(c, diagonal[c], e)[u] -= dt * qc[u];
          b.row(c, off[k][1], e)[u] -= dt * qa[u];
        }
      }
    }
    if (!seep.empty()) {
      for (size_t i = 0; i < n; ++i) {
        double full = 0, water_in = 0;
        for (size_t k = 0; k < piece[i].size(); ++k) { full += piece[i][k].pores; water_in += piece[i][k].pores * (1 - phase[first[i] + k].saturation.v); }
        wet[i] = here[i].brine.v * water_in / std::max(full, 1e-300);
      }
      for (const Seep& l : seep) {
        const double w = 0.5 * (wet[l.a] + wet[l.b]) * l.value;
        const D &ra = here[l.a].ratio, &rb = here[l.b].ratio;
        in_gas[l.a] -= w * (ra.v - rb.v);
        in_gas[l.b] += w * (ra.v - rb.v);
        if (!matrix) continue;
        b.row(l.a, diagonal[l.a], 1)[0] += dt * w * ra.p; b.row(l.a, diagonal[l.a], 1)[1] += dt * w * ra.s;
        b.row(l.a, l.at_a, 1)[0] -= dt * w * rb.p; b.row(l.a, l.at_a, 1)[1] -= dt * w * rb.s;
        b.row(l.b, diagonal[l.b], 1)[0] += dt * w * rb.p; b.row(l.b, diagonal[l.b], 1)[1] += dt * w * rb.s;
        b.row(l.b, l.at_b, 1)[0] -= dt * w * ra.p; b.row(l.b, l.at_b, 1)[1] -= dt * w * ra.s;
      }
    }
    for (size_t w = 0; w < in.wells.size(); ++w) {
      const Well& W = in.wells[w];
      WellPeriod q = period(w, t);
      if (q.rate > 0) q.rate *= counted[w];
      given[w] = 0;
      taken[w] = 0;
      bore[w] = kNaN;
      auto at_well = [&](size_t i) -> const Phase& { return phase[first[S(W.nodes[i])] + main[S(W.nodes[i])]]; };
      if (q.rate < 0) {  // takes what flows there
        for (size_t i = 0; i < W.nodes.size(); ++i) {
          const size_t k = S(W.nodes[i]);
          const Phase& f = at_well(i);
          const D lw = f.water / here[k].brine, lg = f.gas / here[k].amount, part = lg / (lw + lg), volume{-q.rate * W.share[i], 0, 0};
          const D v = volume * (D{1, 0, 0} - part) * here[k].brine, g = volume * part * here[k].amount + v * here[k].ratio;
          out_gas[w][i] = (volume * part * here[k].amount).v;
          out_water[w][i] = v.v;
          in_gas[k] -= g.v;
          in_water[k] -= v.v;
          given[w] -= volume.v;
          taken[w] += g.v;
          if (matrix) {
            b.row(k, diagonal[k], 0)[0] += dt * v.p; b.row(k, diagonal[k], 0)[1] += dt * v.s;
            b.row(k, diagonal[k], 1)[0] += dt * g.p; b.row(k, diagonal[k], 1)[1] += dt * g.s;
          }
        }
        continue;
      }
      if (index[w].empty()) {
        for (size_t i = 0; i < W.nodes.size(); ++i) in_gas[S(W.nodes[i])] += fed[w][i] = q.rate * W.share[i];
        given[w] = q.rate;
        continue;
      }
      // rise of the pressure in the hole over the first one, from the mobility of both fluids at the nodes
      double conductance = 0, sum = 0;
      std::vector<double> c(W.nodes.size());
      for (size_t i = 0; i < W.nodes.size(); ++i) {
        const size_t k = S(W.nodes[i]);
        const Phase& f = at_well(i);
        c[i] = index[w][i] * (f.water.v / here[k].brine.v + f.gas.v / here[k].amount.v) * here[k].amount.v;
        conductance += c[i];
        sum += c[i] * (p[k] - p0[k]);
      }
      bore[w] = (q.rate + sum) / conductance;
      if (on_limit[w] && q.max_pressure > 0 && q.rate > 0) {
        bore[w] = q.max_pressure;
        for (size_t i = 0; i < W.nodes.size(); ++i) {
          const size_t k = S(W.nodes[i]);
          const double flow = std::max(0.0, c[i] * (q.max_pressure - (p[k] - p0[k])));
          in_gas[k] += fed[w][i] = flow;
          given[w] += flow;
          if (matrix && flow > 0) b.row(k, diagonal[k], 1)[0] += dt * c[i];
        }
      } else {
        for (size_t i = 0; i < W.nodes.size(); ++i) in_gas[S(W.nodes[i])] += fed[w][i] = q.rate * W.share[i];
        given[w] = q.rate;
      }
    }
    for (size_t i = 0; i < n; ++i) {
      if (fixed[i]) {
        rest[2 * i] = rest[2 * i + 1] = 0;
        if (matrix)
          for (size_t k = b.start[i]; k < b.start[i + 1]; ++k)
            for (int e : {0, 1})
              for (int u : {0, 1}) b.row(i, k, e)[u] = k == diagonal[i] && e == u ? 1 : 0;
        continue;
      }
      D w, g;
      mass(i, here[i], phase, w, g);
      const double fw = 1 / density0[i], fg = 1 / gas_density0[i];  // both balances as volumes
      rest[2 * i] = fw * (w.v - old_water[i] - dt * in_water[i]);
      rest[2 * i + 1] = fg * (g.v - old_gas[i] - dt * in_gas[i]);
      if (!matrix) continue;
      b.row(i, diagonal[i], 0)[0] += w.p; b.row(i, diagonal[i], 0)[1] += w.s;
      b.row(i, diagonal[i], 1)[0] += g.p; b.row(i, diagonal[i], 1)[1] += g.s;
      for (size_t k = b.start[i]; k < b.start[i + 1]; ++k)
        for (int u : {0, 1}) { b.row(i, k, 0)[u] *= fw; b.row(i, k, 1)[u] *= fg; }
    }
  };

  std::shared_ptr<const Preconditioner> pressure;
  int usual = 0;
  double moved = 0;  // kg of CO2 put in or taken out so far, to measure the balance by
  // one step: false when Newton does not settle
  auto solve_step = [&](double t, double dt) {
    double unsettled = 1e300, highest = 0;  // largest change of a pressure in the last iteration; largest rise
    for (int it = 0; it < 14; ++it) {
      look(p, s, here, &phase);
      balance(t, dt, true);
      double worst = 0, sum_gas = 0, sum_water = 0, all = 0;
      for (size_t i = 0; i < n; ++i) {
        if (fixed[i]) continue;
        worst = std::max({worst, std::fabs(rest[2 * i]) / pores[i], std::fabs(rest[2 * i + 1]) / pores[i]});
        sum_water += rest[2 * i];
        sum_gas += rest[2 * i + 1];
      }
      for (size_t w = 0; w < in.wells.size(); ++w) all += dt * std::fabs(given[w]);
      for (double v : steady) all += dt * v;
      // every volume to a millionth of its pores, and the sum to much less of what has moved
      // and no pressure still changes: where hardly any water is left, a trace of it stands for much capillary pressure
      if (it > 0 && worst <= 1e-6 && unsettled <= (mix ? 0.1 + 1e-7 * highest : 10 + 1e-5 * highest) && std::fabs(sum_gas) * gas_density0[0] <= 1e-10 * (moved + all) + 1e-14 * pores[0] * gas_density0[0]) return true;
      // no pressure changes any more (1e-4 Pa: a pressure of 10 MPa is not solved closer): in very permeable rock its last digits stand for a flow above that sum. What is left goes
      // into the next step
      if (it > (mix ? 2 : 5) && worst <= 1e-6 && unsettled <= 1e-4 + 1e-8 * highest) return true;
      if (!(worst < 1e6)) return false;
      const bool fresh = !pressure;
      const PressureFirst M(b, &ties, pressure);
      LinearOptions o;
      o.tolerance = 1e-6;
      o.max_iterations = 400;
      std::vector<double> step(2 * n, 0.0), right(2 * n);
      for (size_t k = 0; k < 2 * n; ++k) right[k] = -rest[k];
      if (dot(right, right) == 0) return true;
      const LinearReport report = solve_bicgstab(b.A, right, step, o, &M);
      ++r.newton_iterations;
      r.linear_iterations += report.iterations;
      if (fresh) usual = report.iterations;
      if (!report.converged || report.iterations > usual + usual / 2 + 2) pressure = nullptr;  // made anew next time
      if (!report.converged && !(report.residual < 1e-2)) return false;
      unsettled = highest = 0;
      for (size_t i = 0; i < n; ++i) {
        if (fixed[i]) continue;
        const double most = curves[piece[i][main[i]].rock].most;
        p[i] += step[2 * i];
        if (mix) {
          // gas appears where the brine would hold more than it can, and is gone where less than none is left; the
          // amount beyond goes over into the other unknown
          const double as_gas = here[i].amount.v > 0 ? here[i].ratio.v / (gassy[i] ? 1 : std::max(s[i], 1e-300)) * here[i].brine.v / here[i].amount.v : 0;
          if (!gassy[i]) {
            const double x = s[i] + std::clamp(step[2 * i + 1], -1.0, 1.0);
            const double held = s[i] > 0 ? as_gas : here[i].ratio.s * here[i].brine.v / std::max(here[i].amount.v, 1e-300);
            unsettled = std::max(unsettled, std::fabs(step[2 * i]));
            highest = std::max(highest, std::fabs(p[i] - p0[i]));
            if (x <= 1) { s[i] = std::max(x, 0.0); continue; }
            gassy[i] = 1;
            s[i] = std::clamp((x - 1) * held, 1e-9, 0.05);
            unsettled = 1e300;
            continue;
          }
          const double x = s[i] + step[2 * i + 1];
          if (x < 0 && s[i] < 0.02 && mix->dissolves) {
            gassy[i] = 0;
            s[i] = as_gas > 0 ? std::clamp(1 + x / as_gas, 0.0, 1.0) : 0;
            unsettled = 1e300;
            continue;
          }
        }
        // near the residual water, where capillary pressure is steep, by factors of what is left
        s[i] = std::clamp(s[i] + std::clamp(step[2 * i + 1], -0.25, std::min(0.25, 0.9 * (most - s[i]))), 0.0, most);
        unsettled = std::max({unsettled, std::fabs(step[2 * i]), std::fabs(step[2 * i + 1] * here[i].capillary.s)});
        highest = std::max(highest, std::fabs(p[i] - p0[i]));
      }
      (void)sum_water;
    }
    return false;
  };

  // the single gases (mol): what every node holds, and what comes in in this step
  std::vector<Amounts> holds(several ? n : 0), comes(several ? n : 0);
  std::vector<double> gas_room(n), brine_mass(n);  // mol of gas as a phase; kg of brine without gas
  auto rooms = [&](size_t i) {
    D w, g;
    mass(i, here[i], phase, w, g);
    brine_mass[i] = w.v;
    gas_room[i] = std::max(0.0, g.v - w.v * here[i].ratio.v) / unit_mass;
  };
  /// mol per unit of the share of gas g that a node holds
  auto takes = [&](size_t i, size_t g) { return gas_room[i] + brine_mass[i] * here[i].props.holds[g].v; };
  auto full_share = [&](size_t i) { return gassy[i] ? 1.0 : s[i]; };
  Amounts put_in{}, let_out{}, taken_out{}, first_parts{};  // kg so far
  if (several)
    for (size_t i = 0; i < n; ++i) {
      rooms(i);
      for (size_t g : kinds) {
        holds[i][g] = takes(i, g) * full_share(i) * share[i][g];
        if (!fixed[i]) first_parts[g] += holds[i][g] * fluidprops::molar_mass(static_cast<int>(g));
      }
    }
  /// The mole fractions that follow from the flow just solved: every gas goes with the gas and the brine it is in, from where
  /// they come (upwind, implicit). Returns the largest change; `x`: per node and gas, its share of a gas that would be in balance.
  std::vector<Amounts> x(several ? n : 0);
  auto spread = [&](double t, double dt) {
    double worst = 0;
    CsrMatrix A;
    A.rows = A.cols = n;
    A.start = b.start;
    A.col = b.col;
    std::vector<double> right(n), v(n);
    for (size_t i = 0; i < n; ++i) rooms(i);
    for (size_t g : kinds) {
      A.val.assign(b.col.size(), 0.0);
      auto held = [&](size_t i) { return here[i].props.holds[g].v; };
      for (size_t i = 0; i < n; ++i) {
        v[i] = x[i][g] = full_share(i) * share[i][g];
        A.val[diagonal[i]] = takes(i, g);
        right[i] = holds[i][g];
        comes[i][g] = 0;
      }
      auto moves = [&](size_t from, size_t at, double rate) {  // rate: mol/s per unit of the share where it comes from; at: its place in the row it goes to
        A.val[diagonal[from]] += dt * rate;
        A.val[at] -= dt * rate;
      };
      for (size_t k = 0; k < link.size(); ++k) {
        const size_t a = S(link[k].a), c = S(link[k].b);
        if (crossed[k] > 0) moves(a, off[k][1], crossed[k] / unit_mass);
        if (crossed[k] < 0) moves(c, off[k][0], -crossed[k] / unit_mass);
        if (crossed_water[k] > 0) moves(a, off[k][1], crossed_water[k] * held(a));
        if (crossed_water[k] < 0) moves(c, off[k][0], -crossed_water[k] * held(c));
      }
      for (const Seep& l : seep) {
        const double w = 0.5 * (wet[l.a] + wet[l.b]) * l.value;
        moves(l.a, l.at_b, w * held(l.a));
        moves(l.b, l.at_a, w * held(l.b));
      }
      for (size_t w = 0; w < in.wells.size(); ++w)
        for (size_t q = 0; q < in.wells[w].nodes.size(); ++q) {
          const size_t i = S(in.wells[w].nodes[q]);
          if (fed[w][q] > 0) right[i] += dt * fed[w][q] / unit_mass * mix->injected[w][g];
          A.val[diagonal[i]] += dt * (out_gas[w][q] / unit_mass + out_water[w][q] * held(i));
        }
      for (size_t i = 0; i < n; ++i)
        if (fixed[i]) {
          for (size_t k = b.start[i]; k < b.start[i + 1]; ++k) A.val[k] = k == diagonal[i] ? 1 : 0;
          right[i] = v[i];
        }
      double most = 0;
      for (double q : right) most = std::max(most, std::fabs(q));
      if (most == 0) { for (size_t i = 0; i < n; ++i) x[i][g] = 0; continue; }
      // rows by their own size, so that nodes with little gas count too
      for (size_t i = 0; i < n; ++i) {
        const double f = 1 / A.val[diagonal[i]];
        right[i] *= f;
        for (size_t k = b.start[i]; k < b.start[i + 1]; ++k) A.val[k] *= f;
      }
      LinearOptions o;
      o.tolerance = 1e-13;
      o.max_iterations = 2000;
      const Factors D(A, diagonal);
      const LinearReport report = solve_bicgstab(A, right, v, o, &D);
      if (!report.converged && !(report.residual < 1e-10)) return -1.0;
      for (size_t i = 0; i < n; ++i) x[i][g] = std::max(0.0, v[i]);
    }
    ++r.compositions;
    for (size_t i = 0; i < n; ++i) {
      if (fixed[i]) continue;
      const double all = sum_of(x[i]);
      if (!(all > 1e-12)) continue;
      worst = std::max(worst, std::fabs(all - full_share(i)));  // the total of the gases, too
      for (size_t g : kinds) worst = std::max(worst, std::fabs(x[i][g] / all - share[i][g]) * std::min(1.0, all));
    }
    (void)t;
    return worst;
  };
  int solves = 0;  // of pressure and saturation in this step
  auto solve_fluids = [&](double t, double dt) {
    for (int it = 0; it < 25; ++it) {
      ++solves;
      if (!solve_step(t, dt)) return false;
      if (!several) return true;
      const double worst = spread(t, dt);
      if (worst < 0) return false;
      // where traces of gas come and go in the last digits, two answers take turns; both are right to this. What a node holds of
      // every gas is booked from the flow, so nothing is lost by it
      const bool settled = worst <= (it < 4 ? 1e-8 : it < 8 ? 1e-5 : 1e-4);
      for (size_t i = 0; i < n; ++i) {
        const double all = sum_of(x[i]);
        if (fixed[i] || !(all > 1e-12)) continue;
        for (size_t g : kinds) share[i][g] += (settled || it < 4 ? 1.0 : 2.0 / it) * (x[i][g] / all - share[i][g]);  // settled: what is booked, so that a gas of a small share is right to its own size
      }
      if (settled) return true;
    }
    return false;
  };

  std::set<double> stops{in.end}, changes;
  for (double t : in.output_times)
    if (t > 0 && t <= in.end) stops.insert(t);
  for (auto& w : in.wells)
    for (auto& q : w.schedule)
      if (q.from > 0 && q.from < in.end) { stops.insert(q.from); changes.insert(q.from); }
  std::vector<double> times = in.output_times;
  std::sort(times.begin(), times.end());
  size_t written = 0;
  double t = 0;
  const double shortest = in.first_step > 0 ? in.first_step : in.end / 1000;
  double dt = shortest, injected = 0, outflow = 0, produced = 0, water_moved = 0;
  std::vector<double> through(in.fault_curves.size(), 0.0);
  double first_gas = 0, first_water = 0;
  for (size_t i = 0; i < n; ++i)
    if (!fixed[i]) { first_gas += old_gas[i]; first_water += old_water[i]; }
  if (several) first_gas = sum_of(first_parts);
  double water_out = 0;
  int cautious = 0;  // steps to go before growing fast again
  int asked_again = 0;
  r.converged = true;
  std::vector<double> change(n);
  auto snapshot = [&] {
    TwoPhaseState q;
    q.time = t;
    q.water_pressure = p;
    look(p, s, here, &phase);
    for (size_t i = 0; i < n; ++i) q.gas_saturation.push_back(gassy[i] ? s[i] : 0);
    if (mix) {
      q.composition = share;
      q.cell_dissolved.assign(cells, 0.0);
      for (size_t i = 0; i < n; ++i) q.dissolved_share.push_back(mix->dissolves ? full_share(i) : 0);
      for (size_t g : kinds) {
        auto& u = q.part[g];
        u.injected = several ? put_in[g] : share[0][g] > 0 ? injected * share[0][g] * fluidprops::molar_mass(static_cast<int>(g)) / fluidprops::molar_mass(share[0]) : 0;
        u.outflow = several ? let_out[g] : injected == 0 && outflow == 0 ? 0 : outflow * share[0][g] * fluidprops::molar_mass(static_cast<int>(g)) / fluidprops::molar_mass(share[0]);
        u.produced = several ? taken_out[g] : produced * share[0][g] * fluidprops::molar_mass(static_cast<int>(g)) / fluidprops::molar_mass(share[0]);
      }
    }
    for (size_t i = 0; i < n; ++i) { q.gas_pressure.push_back(p[i] + here[i].capillary.v); q.change.push_back(here[i].mean.v - mean0[i]); }
    q.cell_gas.assign(cells, 0.0);
    q.cell_free.assign(cells, 0.0);
    q.cell_trapped.assign(cells, 0.0);
    std::vector<double> before(first.back(), 0.0);
    for (size_t i = 0; i < n; ++i) {
      D pc;
      saturations(i, largest[i], pc, [&](size_t k, const D& v) { before[first[i] + k] = v.v; });
    }
    for (size_t c = 0; c < cells; ++c) {
      double all = 0;
      for (size_t k = m.start[c]; k < m.start[c + 1]; ++k) {
        const size_t i = S(m.cell_nodes[k]);
        size_t at = 0;
        while (piece[i][at].rock != rock_of(c)) ++at;
        const double sat = phase[first[i] + at].saturation.v, free = std::min(sat, curves[rock_of(c)].free(sat, before[first[i] + at]).v);
        const double pore = part[k] * (in.porosity[c] + (in.storage.empty() ? 0 : in.storage[c] * (here[i].mean.v - mean0[i]))) * (1 + (in.exchange ? opened[i] / pores[i] : 0));
        q.cell_gas[c] += part[k] * sat;
        all += part[k];
        if (fixed[i]) continue;
        const double can_move = pore * free * here[i].gas_density.v, stays = pore * (sat - free) * here[i].gas_density.v;
        q.cell_free[c] += can_move;
        q.cell_trapped[c] += stays;
        if (!mix) continue;
        const double brine_there = pore * (1 - sat) * here[i].brine.v, heavy = fluidprops::molar_mass(share[i]);
        q.cell_dissolved[c] += brine_there * here[i].held;
        for (size_t g : kinds) {
          const double M = fluidprops::molar_mass(static_cast<int>(g)), part = share[i][g] * M / heavy;
          q.part[g].free += can_move * part;
          q.part[g].trapped += stays * part;
          q.part[g].dissolved += brine_there * here[i].props.holds[g].v * full_share(i) * share[i][g] * M;
        }
      }
      q.cell_gas[c] /= all;
      q.in_place += q.cell_free[c] + q.cell_trapped[c] + (mix ? q.cell_dissolved[c] : 0);
      if (mix) q.dissolved += q.cell_dissolved[c];
      q.trapped += q.cell_trapped[c];
    }
    q.injected = injected;
    q.outflow = outflow;
    q.produced = produced;
    q.through_fault = through;
    if (heat) q.warmer = heat->warmer;
    return q;
  };
  double changed_at = -1;  // the last change of a schedule after which the steps started small again
  // everything the next step depends on. What only makes it faster, the preconditioner and the gas near the last pressure of a node,
  // is made anew at every output time, because its last digits would differ
  auto keep_state = [&](Archive& a) {
    std::vector<size_t> gases = kinds;
    double unit = unit_mass;
    keep_all(a, gases, unit);
    if (gases != kinds || unit != unit_mass) throw Error(ErrorCode::InvalidArgument, "restart: with other gases, or another gas put in first, the run has to start again");
    keep_all(a, r, t, dt, changed_at, cautious, asked_again, p, s, largest, gassy, share, holds, old_water, old_gas, opened, on_limit);
    keep_all(a, injected, outflow, produced, water_moved, water_out, moved, through, first_gas, first_water, put_in, let_out, taken_out, first_parts);
    if (heat) keep_all(a, heat->warmer, heat->coldest, heat->warmest);
    if (in.checkpoint->with) in.checkpoint->with(a);
  };
  auto forget = [&] {
    pressure = nullptr;
    usual = 0;
    std::fill(volume_near.begin(), volume_near.end(), 0.0);
    if (gas_at) gas_at->forget();
  };
  if (in.checkpoint && !in.checkpoint->from.empty()) {
    Archive a(in.checkpoint->from);
    keep_state(a);
    if (!a.finished() || p.size() != n || r.wells.size() != in.wells.size()) throw Error(ErrorCode::InvalidArgument, "restart: the file belongs to another run");
    r.converged = true;
    written = r.at_times.size();
    forget();
  }
  while (t < in.end * (1 - 1e-12)) {
    if (changes.count(t) && changed_at != t) { changed_at = t; dt = shortest; }
    if (in.longest_step > 0) dt = std::min(dt, in.longest_step);
    const double stop = *stops.upper_bound(t * (1 + 1e-12));
    if (!in.steps.empty() && r.repeated == asked_again)
      if (const auto next = std::upper_bound(in.steps.begin(), in.steps.end(), t * (1 + 1e-12)); next != in.steps.end()) dt = *next - t;
    asked_again = r.repeated;
    double d = std::min(dt, stop - t);
    if (stop - t - d < 1e-3 * d) d = stop - t;
    const bool lands = d == stop - t;
    const std::vector<double> p_old = p, s_old = s;
    const std::vector<char> gassy_old = gassy;
    const std::vector<Amounts> share_old = share;
    auto again = [&] { p = p_old; s = s_old; gassy = gassy_old; share = share_old; std::fill(opening.begin(), opening.end(), 0.0); ++r.repeated; };
    for (size_t i = 0; i < n; ++i) brine_only[i] = !(gassy[i] && s[i] >= 1e-6);  // not 0: rounding leaves traces
    const std::vector<char> alone = brine_only;
    for (auto& l : link)  // and nothing but brine around
      if (alone[S(l.a)] != alone[S(l.b)]) brine_only[S(l.a)] = brine_only[S(l.b)] = 0;
    if (in.exchange && in.exchange->begin) in.exchange->begin(d);
    const int newton_before = r.newton_iterations;
    solves = 0;
    bool done = false;
    int rounds = 1;  // solutions of the fluids in this step
    if (!in.exchange) {
      done = solve_fluids(t, d);
    } else {
      // the rock answers the last pressure, and the pressure the pores it opened, until both agree
      look(p, s, here, &phase);
      for (size_t i = 0; i < n; ++i) expected_at[i] = here[i].mean.v;
      std::vector<std::vector<double>> moved_by, missed_by;  // changes of what was expected, and of what was missed
      std::vector<double> last_x, last_f;
      for (int k = 0; k < in.exchange->max_iterations; ++k) {
        if (!solve_fluids(t, d)) break;
        rounds = k + 1;
        double most = 0, largest_change = 0;
        for (size_t i = 0; i < n; ++i) {
          change[i] = here[i].mean.v - mean0[i];
          most = std::max(most, std::fabs(here[i].mean.v - expected_at[i]));
          largest_change = std::max(largest_change, std::fabs(change[i]));
        }
        if (k > 0 && most <= in.exchange->tolerance * std::max(largest_change, 1.0)) { done = true; break; }
        // the next pressure to ask the rock for, from the last few answers (Anderson 1965)
        std::vector<double> x(n), f(n);
        for (size_t i = 0; i < n; ++i) { x[i] = expected_at[i]; f[i] = here[i].mean.v - expected_at[i]; }
        if (k > 0) {
          std::vector<double> dx(n), df(n);
          for (size_t i = 0; i < n; ++i) { dx[i] = x[i] - last_x[i]; df[i] = f[i] - last_f[i]; }
          moved_by.push_back(std::move(dx));
          missed_by.push_back(std::move(df));
          if (moved_by.size() > 5) { moved_by.erase(moved_by.begin()); missed_by.erase(missed_by.begin()); }
        }
        last_x = x;
        last_f = f;
        const size_t q = moved_by.size();
        std::vector<double> next(n);
        for (size_t i = 0; i < n; ++i) next[i] = x[i] + f[i];
        if (k > 0 && q > 0) {  // least squares by orthogonal directions
          std::vector<std::vector<double>> v = missed_by, w = moved_by;
          for (size_t a = 0; a < q; ++a) {
            const double whole = dot(v[a], v[a]);
            for (size_t c = 0; c < a; ++c) {
              const double size = dot(v[c], v[c]);
              if (!(size > 0)) continue;
              const double g = dot(v[a], v[c]) / size;
              for (size_t i = 0; i < n; ++i) { v[a][i] -= g * v[c][i]; w[a][i] -= g * w[c][i]; }
            }
            if (!(dot(v[a], v[a]) > 1e-20 * whole)) std::fill(v[a].begin(), v[a].end(), 0.0);
          }
          for (size_t a = 0; a < q; ++a) {
            const double size = dot(v[a], v[a]);
            if (!(size > 0)) continue;
            const double g = dot(f, v[a]) / size;
            for (size_t i = 0; i < n; ++i) next[i] -= g * (w[a][i] + v[a][i]);
          }
        }
        for (size_t i = 0; i < n; ++i) change[i] = fixed[i] ? 0 : next[i] - mean0[i];
        const auto o = in.exchange->opened(change);
        ++r.exchanges;
        r.most_exchanges = std::max(r.most_exchanges, k + 1);
        if (o.empty()) break;
        for (size_t i = 0; i < n; ++i) { opening[i] = o[i]; expected_at[i] = mean0[i] + change[i]; }
      }
    }
    // a well turns to its limit, or back to its rate, and the step is solved again
    if (done) {
      bool turned = false;
      for (size_t w = 0; w < in.wells.size(); ++w) {
        const WellPeriod q = period(w, t);
        if (index[w].empty() || !(q.max_pressure > 0) || !(q.rate > 0)) { on_limit[w] = 0; continue; }
        if (!on_limit[w] && bore[w] > q.max_pressure * (1 + 1e-9)) { on_limit[w] = 1; turned = true; }
        else if (on_limit[w] && given[w] / counted[w] > q.rate * (1 + 1e-9)) { on_limit[w] = 0; turned = true; }
      }
      if (turned) {
        again();
        if (r.repeated > 200 + 5 * r.steps) { r.converged = false; break; }
        continue;
      }
    }
    if (!done) {
      again();
      dt = 0.4 * d;
      cautious = 12;
      if (dt < 1e-7 * shortest || dt < 1e-13 * in.end) { r.converged = false; break; }
      continue;
    }
    if (heat) {
      HeatCarrier::Flow f{{}, std::vector<double>(n, 0.0), std::vector<double>(n, 0.0)};
      for (size_t k = 0; k < link.size(); ++k)
        for (const double q : {crossed_water[k] * in.heat->fluid_capacity / density0[0], crossed[k] * in.heat->gas_capacity}) {
          if (q > 0) f.inflow.add(link[k].b, link[k].a, q);
          if (q < 0) f.inflow.add(link[k].a, link[k].b, -q);
        }
      for (size_t w = 0; w < in.wells.size(); ++w)
        for (size_t i = 0; i < in.wells[w].nodes.size(); ++i) {
          const size_t k = S(in.wells[w].nodes[i]);
          const double q = fed[w][i] * in.heat->gas_capacity;
          f.well[k] += q;
          f.source[k] += q * (in.heat->injected[w] - in.heat->initial[k]);
        }
      if (!heat->step(f, d)) { r.converged = false; break; }
      r.coldest = heat->coldest;
      r.warmest = heat->warmest;
    }
    ++r.steps;
    r.step_ends.push_back(lands ? stop : t + d);
    // what came in is booked, not what the volumes hold: what is left of the step goes into the next one
    double most = 0;
    for (size_t i = 0; i < n; ++i) {
      if (fixed[i]) {
        outflow += d * in_gas[i];
        water_out += d * in_water[i];
        continue;
      }
      old_gas[i] += d * in_gas[i];
      old_water[i] += d * in_water[i];
      water_moved += std::fabs(d * in_water[i]);
      most = std::max(most, std::fabs((gassy[i] ? s[i] : 0) - (gassy_old[i] ? s_old[i] : 0)));
      if (several && gassy[i] && gassy_old[i])
        for (size_t g : kinds) most = std::max(most, 0.5 * std::fabs(share[i][g] - share_old[i][g]));
      if (gassy[i]) largest[i] = std::max(largest[i], s[i]);
      opened[i] += opening[i];
      opening[i] = 0;
    }
    if (several) {
      // every gas by the same flows, from the shares just solved; the sum of the gases stands for all from here on
      for (size_t g : kinds) {
        const double M = fluidprops::molar_mass(static_cast<int>(g));
        std::vector<double> arrives(n, 0.0);
        auto moves = [&](size_t from, size_t to, double rate) { const double q = d * rate * x[from][g]; arrives[from] -= q; arrives[to] += q; };
        auto held = [&](size_t i) { return here[i].props.holds[g].v; };
        for (size_t k = 0; k < link.size(); ++k) {
          const size_t a = S(link[k].a), c = S(link[k].b);
          const double before = arrives[c];
          if (crossed[k] > 0) moves(a, c, crossed[k] / unit_mass);
          if (crossed[k] < 0) moves(c, a, -crossed[k] / unit_mass);
          if (crossed_water[k] > 0) moves(a, c, crossed_water[k] * held(a));
          if (crossed_water[k] < 0) moves(c, a, -crossed_water[k] * held(c));
          if (link[k].through) through[S(-1 - link[k].rock)] += M * (arrives[c] - before);
        }
        for (const Seep& l : seep) {
          const double w = 0.5 * (wet[l.a] + wet[l.b]) * l.value;
          moves(l.a, l.b, w * held(l.a));
          moves(l.b, l.a, w * held(l.b));
        }
        for (size_t w = 0; w < in.wells.size(); ++w)
          for (size_t q = 0; q < in.wells[w].nodes.size(); ++q) {
            const size_t i = S(in.wells[w].nodes[q]);
            const double into = d * fed[w][q] / unit_mass * mix->injected[w][g], out = d * (out_gas[w][q] / unit_mass + out_water[w][q] * held(i)) * x[i][g];
            arrives[i] += into - out;
            put_in[g] += into * M;
            taken_out[g] += out * M;
          }
        for (size_t i = 0; i < n; ++i) {
          if (fixed[i]) let_out[g] += arrives[i] * M;
          else holds[i][g] += arrives[i];
        }
      }
      for (size_t i = 0; i < n; ++i) {
        if (fixed[i]) continue;
        old_gas[i] = 0;
        for (size_t g : kinds) old_gas[i] += holds[i][g] * unit_mass;
      }
    }
    for (double v : steady) injected += d * v;
    for (size_t w = 0; w < in.wells.size(); ++w) {
      if (given[w] > 0) injected += d * given[w] / counted[w];
      produced += d * taken[w];
      for (double v : out_water[w]) water_out += d * v;
    }
    if (several) { outflow = produced = 0; for (size_t g : kinds) { outflow += let_out[g]; produced += taken_out[g]; } }
    moved = injected + produced + first_gas;
    for (size_t k = 0; k < link.size(); ++k)
      if (link[k].through && !several) through[S(-1 - link[k].rock)] += d * (crossed[k] + carried[k]);
    t = lands ? stop : t + d;
    if (in.exchange && in.exchange->accept) in.exchange->accept(t, heat ? heat->warmer : std::vector<double>());
    for (size_t w = 0; w < in.wells.size(); ++w) {
      r.wells[w].time.push_back(t);
      r.wells[w].rate.push_back(given[w] > 0 ? given[w] / counted[w] : given[w]);
      r.wells[w].bottom_hole.push_back(bore[w]);
      r.wells[w].on_limit.push_back(on_limit[w] != 0);
    }
    const size_t written_before = written;
    while (written < times.size() && times[written] <= t * (1 + 1e-12)) { r.at_times.push_back(snapshot()); ++written; }
    const int newton = (r.newton_iterations - newton_before) / std::max(1, several ? solves : rounds);
    dt = std::max(d, lands ? dt : d) * std::clamp(in.change / std::max(most, 1e-12), 0.5, newton > 7 ? 0.8 : cautious > 0 ? 1.05 : 1.5);
    if (cautious > 0) --cautious;
    if (in.checkpoint && written > written_before) {
      forget();
      if (in.checkpoint->save) {
        Archive a;
        keep_state(a);
        in.checkpoint->save(t, a.bytes());
      }
    }
  }
  look(p, s, here, &phase);
  if (mix)
    for (size_t i = 0; i < n; ++i)
      if (const double P = p[i] + here[i].capillary.v; gassy[i] && s[i] > 1e-6 && (P > fluidprops::kRange.highest || P < 1e5 || mix->temperature[i] > fluidprops::kRange.warmest || mix->temperature[i] < fluidprops::kRange.coldest)) ++r.beyond;
  double parts_now = 0;
  if (several)
    for (size_t g : kinds) {
      const double M = fluidprops::molar_mass(static_cast<int>(g));
      double now = 0;
      for (size_t i = 0; i < n; ++i)
        if (!fixed[i]) { rooms(i); now += takes(i, g) * full_share(i) * share[i][g] * M; }
      parts_now += now;
      r.balance_parts = std::max(r.balance_parts, std::fabs(now - first_parts[g] - put_in[g] + taken_out[g] + let_out[g]) / std::max(put_in[g] + taken_out[g] + first_parts[g], 1e-300));
    }
  double gas_now = 0, water_now = 0;
  for (size_t i = 0; i < n; ++i) {
    if (fixed[i]) continue;
    expected_at[i] = here[i].mean.v;
    D w, g;
    mass(i, here[i], phase, w, g);
    gas_now += g.v;
    water_now += w.v;
  }
  if (several) gas_now = parts_now;
  r.balance_gas = std::fabs(gas_now - first_gas - injected + produced + outflow) / std::max(moved, 1e-300);
  r.balance_water = std::fabs(water_now - first_water + water_out) / std::max(first_water, 1e-300);
  const double unit = gas_density0[0];
  r.injected = injected / unit;
  r.in_place = (gas_now - first_gas) / unit;
  r.produced = (produced + outflow) / unit;
  r.pressure = p;
  for (size_t i = 0; i < n; ++i) r.gas_saturation.push_back(gassy[i] ? s[i] : 0);
  return r;
}

}  // namespace stratonix::flow
