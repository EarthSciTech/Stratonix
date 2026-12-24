#include "stratonix/engines/rocklaw.hpp"

#include <algorithm>
#include <cmath>

#include "stratonix/core/detmath.hpp"

namespace stratonix::fem {
namespace {
constexpr std::size_t kSix = 6;
double contract(const Stress6& a, const Stress6& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + 2 * (a[3] * b[3] + a[4] * b[4] + a[5] * b[5]); }
struct Split { double p, q; Stress6 s; };  // mean (compression positive), size of the shear stress, deviator
Split split(const Stress6& t) {
  Split r;
  r.p = -(t[0] + t[1] + t[2]) / 3;
  r.s = t;
  for (std::size_t k = 0; k < 3; ++k) r.s[k] += r.p;
  r.q = std::sqrt(1.5 * contract(r.s, r.s));
  return r;
}
struct Stiff { double bulk, shear; };
Stiff stiff(double young, double poisson) { return {young / (3 * (1 - 2 * poisson)), young / (2 * (1 + poisson))}; }
Stress6 elastic(const Stiff& c, const Stress6& stress, const Stress6& e) {
  const double L = c.bulk - 2 * c.shear / 3, v = e[0] + e[1] + e[2];
  Stress6 r = stress;
  for (std::size_t k = 0; k < kSix; ++k) r[k] += k < 3 ? L * v + 2 * c.shear * e[k] : c.shear * e[k];
  return r;
}
/// Stress change for a strain change when p and q follow their elastic trials: dp = pp dp' + pq dq', dq = qp dp' + qq dq'.
Matrix6 round_tangent(const Stiff& c, const Split& trial, double q, double pp, double pq, double qp, double qq) {
  Matrix6 C{};
  const double keep = trial.q > 0 ? q / trial.q : 1;
  for (std::size_t i = 0; i < kSix; ++i) {
    const double si = trial.q > 0 ? trial.s[i] / trial.q : 0;
    for (std::size_t j = 0; j < kSix; ++j) {
      const double sj = trial.q > 0 ? trial.s[j] / trial.q : 0;
      const double dptr = j < 3 ? -c.bulk : 0, dqtr = 3 * c.shear * sj;
      double v = keep * (i == j ? (i < 3 ? 2 * c.shear : c.shear) : 0) - (i < 3 && j < 3 ? keep * 2 * c.shear / 3 : 0);
      v += si * (qp * dptr + (qq - keep) * dqtr);
      if (i < 3) v -= pp * dptr + pq * dqtr;
      C[i][j] = v;
    }
  }
  return C;
}
MohrCoulomb softened(const MohrCoulomb& r, const Softening& s, double strain) {
  const double f = s.strain > 0 ? std::clamp(strain / s.strain, 0.0, 1.0) : 1;
  MohrCoulomb now = r;
  now.ucs += f * (s.ucs_after - r.ucs);
  now.friction_angle += f * (s.friction_after - r.friction_angle);
  now.dilation_angle = std::min(r.dilation_angle, now.friction_angle);
  return now;
}
}  // namespace

double softening_strain(double slip, double cell_size) { return slip / (cell_size * std::sqrt(3.0)); }  // sheared by slip / size

double softening_cell_limit(const MohrCoulomb& r, const Softening& s, double slip, double smallest_stress) {
  // At constant strain the elastic stress lost to flow must outrun the loss of strength.
  const double G = r.young / (2 * (1 + r.poisson)), L = r.young * r.poisson / ((1 + r.poisson) * (1 - 2 * r.poisson));
  auto slope = [](double angle) { return (1 + std::sin(angle)) / (1 - std::sin(angle)); };
  const double N = slope(r.friction_angle), D = slope(r.dilation_angle), least = std::max(0.0, smallest_stress);
  const double drop = (r.ucs - s.ucs_after) + (N - slope(s.friction_after)) * least;  // of the largest stress it bears
  if (!(drop > 0)) return 1e300;
  const double stiffness = L * (1 - N) * (1 - D) + 2 * G * (1 + N * D);            // a . C r, with a = (1, 0, -N), r = (1, 0, -D)
  const double mean = (1 - D) / 3, shear = std::sqrt(2.0 / 3 * ((1 - mean) * (1 - mean) + mean * mean + (D + mean) * (D + mean)));
  return slip * stiffness / (std::sqrt(3.0) * drop * shear);
}

Stress6 softening_step(const MohrCoulomb& r, const Softening& s, const Stress6& stress, const Stress6& strain_step, double& strain, Matrix6* tangent, bool* yields) {
  const Stiff c = stiff(r.young, r.poisson);
  const Stress6 trial = elastic(c, stress, strain_step);
  Stress6 flow{}, now;  // deviator of the plastic strain of the step (tensor components)
  auto step = [&](double at, Matrix6* C, bool* y) {
    now = mohr_coulomb_step(softened(r, s, at), stress, strain_step, C, y);
    const double p = ((trial[0] - now[0]) + (trial[1] - now[1]) + (trial[2] - now[2])) / 3;
    for (std::size_t k = 0; k < kSix; ++k) flow[k] = (trial[k] - now[k] - (k < 3 ? p : 0)) / (2 * c.shear);
    return std::sqrt(2.0 / 3 * contract(flow, flow));
  };
  const double before = strain;
  bool plastic = false;
  double more = step(before, tangent, &plastic);
  if (yields) *yields = plastic;
  if (!plastic) return now;
  // the strain at the end sets the strength, and the strength the strain
  double a = before + more, b = before + step(s.strain, nullptr, nullptr);  // too little; enough
  if (before >= s.strain) b = a;
  double x = b;
  if (b > a) {
    double fa = before + step(a, nullptr, nullptr) - a, fb = before + step(b, nullptr, nullptr) - b;  // >= 0, <= 0
    if (fa <= 0) b = a;
    for (int k = 0; k < 100 && fa > 0 && b - a > 1e-14 * std::max(b, 1e-12); ++k) {
      x = fb < 0 && k % 3 != 2 ? a + (b - a) * fa / (fa - fb) : 0.5 * (a + b);
      const double f = before + step(x, nullptr, nullptr) - x;
      if (f >= 0) { a = x; fa = f; }
      if (f <= 0) { b = x; fb = f; }
    }
    x = 0.5 * (a + b);
  }
  more = step(x, tangent, nullptr);
  strain = before + more;
  if (tangent && x < s.strain && more > 0) {
    const Stress6 end = now, d = flow;
    const double h = 1e-4 * s.strain;
    step(std::max(0.0, x - h), nullptr, nullptr);
    const Stress6 low = now;
    const double from = std::max(0.0, x - h), to = std::min(s.strain, x + h);
    step(to, nullptr, nullptr);
    Stress6 weaker, less;  // change of stress and of plastic strain with the strain so far
    for (std::size_t k = 0; k < kSix; ++k) weaker[k] = (now[k] - low[k]) / (to - from);
    const double p = (weaker[0] + weaker[1] + weaker[2]) / 3;
    for (std::size_t k = 0; k < kSix; ++k) less[k] = -(weaker[k] - (k < 3 ? p : 0)) / (2 * c.shear);
    const double slope = 1 - 2.0 / 3 * contract(d, less) / more;
    if (slope > 1e-3) {
      // the strain so far grows with the strain step: d more = 2/3 d : (change - C^-1 C_ep change) / more
      std::array<double, 6> grows{};
      const Matrix6 C = *tangent;
      for (std::size_t j = 0; j < kSix; ++j) {
        Stress6 q{};  // plastic strain for a unit of strain j, times 2 G; only its deviator counts
        for (std::size_t i = 0; i < kSix; ++i) q[i] = (i == j ? (i < 3 ? 2 * c.shear : c.shear) : 0) - C[i][j];
        grows[j] = 2.0 / 3 * contract(d, q) / (2 * c.shear * more) / slope;
      }
      for (std::size_t i = 0; i < kSix; ++i)
        for (std::size_t j = 0; j < kSix; ++j) (*tangent)[i][j] += weaker[i] * grows[j];
    }
    now = end;
  }
  return now;
}

double cam_clay_start(const CamClay& r, const Stress6& stress) {
  if (!(r.overconsolidation > 0)) return r.yield_pressure;
  const Split t = split(stress);
  return t.p > 0 ? r.overconsolidation * (t.p + t.q * t.q / (r.slope * r.slope * t.p)) : 0;
}
double cam_clay_excess(const CamClay& r, const Stress6& stress, double yield_pressure) {
  const Split t = split(stress);
  return (t.q * t.q / (r.slope * r.slope) + t.p * (t.p - yield_pressure)) / std::max(yield_pressure, 1.0);
}

Stress6 cam_clay_step(const CamClay& r, double young, double poisson, const Stress6& stress, const Stress6& strain_step, double& yield_pressure, Matrix6* tangent, bool* yields) {
  const Stiff c = stiff(young, poisson);
  const Stress6 trial = elastic(c, stress, strain_step);
  const Split t = split(trial);
  const double before = yield_pressure, M2 = r.slope * r.slope, small = 1e-13 * std::max(before, 1.0);
  if (yields) *yields = false;
  if (tangent) *tangent = round_tangent(c, t, t.q, 1, 0, 0, 1);
  if (cam_clay_excess(r, trial, before) <= small) return trial;
  if (yields) *yields = true;
  double p = t.p, q = t.q, top = before;
  // for a given amount of flow: the yield pressure that fits the compaction it causes, then how far outside that is
  auto outside = [&](double flow) {
    const double soft = 1 + 2 * c.bulk * flow;
    auto grown = [&](double y) { return before * det_exp(std::clamp(flow * (2 * t.p - y) / (soft * r.compressibility), -50.0, 50.0)); };
    double lo = 0, hi = std::max({before, 2 * t.p, 1.0});  // grown(y) falls with y, and flows without change of volume at 2 p
    double y = top;
    for (int k = 0; k < 200; ++k) {
      const double g = grown(y), f = y - g;
      if (f > 0) hi = std::min(hi, y); else lo = std::max(lo, y);
      double next = y - f / (1 + g * flow / (soft * r.compressibility));
      if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
      const bool done = std::fabs(next - y) <= 1e-15 * std::max(next, 1.0);
      y = next;
      if (done) break;
    }
    top = y;
    p = (t.p + c.bulk * flow * y) / soft;
    q = t.q / (1 + 6 * c.shear * flow / M2);
    return q * q / M2 + p * (p - y);
  };
  double lo = 0, hi = 1 / c.bulk, f_lo = outside(0), f_hi = outside(hi);
  for (int k = 0; k < 200 && f_hi > 0; ++k) { lo = hi; f_lo = f_hi; hi *= 4; f_hi = outside(hi); }
  double flow = hi;
  for (int k = 0; k < 300 && hi - lo > 4e-16 * hi; ++k) {
    flow = f_lo > f_hi && k % 3 != 2 ? lo + (hi - lo) * f_lo / (f_lo - f_hi) : 0.5 * (lo + hi);
    const double f = outside(flow);
    if (f == 0) break;
    if (f > 0) { lo = flow; f_lo = f; } else { hi = flow; f_hi = f; }
  }
  outside(flow);
  yield_pressure = top;
  Stress6 now = t.s;
  for (std::size_t k = 0; k < kSix; ++k) now[k] = (t.q > 0 ? now[k] * (q / t.q) : 0) - (k < 3 ? p : 0);
  if (tangent) {
    // p - p' + K flow (2 p - y) = 0;  y - y0 exp(flow (2 p - y) / c) = 0;  q^2 / M^2 + p (p - y) = 0
    const double D = 2 * p - top, less = 1 + 6 * c.shear * flow / M2;
    double A[3][5] = {{1 + 2 * c.bulk * flow, -c.bulk * flow, c.bulk * D, 1, 0},
                      {-2 * top * flow / r.compressibility, 1 + top * flow / r.compressibility, -top * D / r.compressibility, 0, 0},
                      {D, -p, -2 * q * q / M2 * (6 * c.shear / M2) / less, 0, -2 * q / M2 / less}};
    const double size[3] = {1, 1, 1 / c.bulk};  // flow is a compressibility, the others are stresses
    for (auto& row : A)
      for (int k = 0; k < 3; ++k) row[k] *= size[k];
    bool solved = true;
    for (int k = 0; k < 3 && solved; ++k) {
      int best = k;
      for (int i = k + 1; i < 3; ++i)
        if (std::fabs(A[i][k]) > std::fabs(A[best][k])) best = i;
      if (best != k) std::swap_ranges(A[k], A[k] + 5, A[best]);
      solved = std::fabs(A[k][k]) > 1e-300;
      for (int i = 0; i < 3 && solved; ++i) {
        if (i == k) continue;
        const double g = A[i][k] / A[k][k];
        for (int j = k; j < 5; ++j) A[i][j] -= g * A[k][j];
      }
    }
    if (solved) {
      const double pp = A[0][3] / A[0][0], pq = A[0][4] / A[0][0], fp = A[2][3] / A[2][2] * size[2], fq = A[2][4] / A[2][2] * size[2];
      const double turn = -q * (6 * c.shear / M2) / less;  // dq / d flow
      *tangent = round_tangent(c, t, q, pp, pq, turn * fp, 1 / less + turn * fq);
    }
  }
  return now;
}

Stress6 creep_step(const Creep& r, double young, double poisson, const Stress6& stress, const Stress6& strain_step, double time_step, Matrix6* tangent) {
  const Stiff c = stiff(young, poisson);
  const Stress6 trial = elastic(c, stress, strain_step);
  const Split t = split(trial);
  // q + 3 G dt rate (q / stress)^n = q': solved for x = q / q', which lies between 0 and 1
  const double a = t.q > 0 && r.rate > 0 ? 3 * c.shear * time_step * r.rate / t.q : 0, z = t.q / r.stress;
  auto power = [&](double x) { return x > 0 ? det_exp(r.exponent * det_log(x * z)) : 0; };
  double x = 1, lo = 0, hi = 1, slope = 1;
  if (a > 0)
    for (int k = 0; k < 200; ++k) {
      const double w = a * power(x), f = x + w - 1;
      slope = 1 + (x > 0 ? r.exponent * w / x : 0);
      if (f > 0) hi = x; else lo = x;
      double next = x - f / slope;
      if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
      const bool done = std::fabs(next - x) <= 1e-16;
      x = next;
      if (done) break;
    }
  if (tangent) *tangent = round_tangent(c, t, x * t.q, 1, 0, 0, 1 / slope);
  Stress6 now = t.s;
  for (std::size_t k = 0; k < kSix; ++k) now[k] = x * now[k] - (k < 3 ? t.p : 0);
  return now;
}
double creep_time(const Creep& r, double young, double poisson, const Stress6& stress) {
  const double q = split(stress).q, G = stiff(young, poisson).shear;
  if (!(r.rate > 0) || !(q > 0)) return 1e300;
  return q / (3 * G * r.exponent * r.rate * det_exp(r.exponent * det_log(q / r.stress)));
}

std::string layered_error(double young, double poisson, const Layered& l) {
  if (!(young > 0 && l.young_across > 0 && l.shear_across > 0)) return "all stiffnesses must be above 0";
  if (!(poisson > -1 && poisson < 1)) return "Poisson's ratio along the layers lies between -1 and 1";
  if (!(1 - poisson - 2 * young / l.young_across * l.poisson_across * l.poisson_across > 0)) return "poisson_across is too large for these stiffnesses: the rock would give work away";
  return {};
}
Matrix6 layered_stiffness(double young, double poisson, const Layered& l) {
  // in its own axes, the third across the layers (Lekhnitskii): from the inverse of the compliances
  const double ratio = young / l.young_across, nu = l.poisson_across, d = 1 - poisson - 2 * ratio * nu * nu;
  Matrix6 own{};
  const double same = young * (1 - ratio * nu * nu) / ((1 + poisson) * d), other = young * (poisson + ratio * nu * nu) / ((1 + poisson) * d), both = young * nu / d;
  own[0][0] = own[1][1] = same;
  own[0][1] = own[1][0] = other;
  own[0][2] = own[2][0] = own[1][2] = own[2][1] = both;
  own[2][2] = l.young_across * (1 - poisson) / d;
  own[3][3] = young / (2 * (1 + poisson));
  own[4][4] = own[5][5] = l.shear_across;
  const Vec3 n = normalized(l.normal), other_axis = std::fabs(n.x) < 0.9 ? Vec3{1, 0, 0} : Vec3{0, 1, 0}, a = normalized(cross(n, other_axis)), b = cross(n, a);
  const Vec3 Q[3] = {a, b, n};
  static const int at[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
  auto part = [](const Vec3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; };
  // strain in its own axes from the strain in the model's (both with engineering shear)
  double T[6][6];
  for (int k = 0; k < 6; ++k)
    for (int g = 0; g < 6; ++g) {
      const int u = at[k][0], v = at[k][1], i = at[g][0], j = at[g][1];
      const double one = part(Q[u], i) * part(Q[v], j), two = part(Q[u], j) * part(Q[v], i);
      T[k][g] = k < 3 ? one : g < 3 ? 2 * one : one + two;
    }
  Matrix6 C{};
  for (std::size_t g = 0; g < kSix; ++g)
    for (std::size_t h = 0; h < kSix; ++h)
      for (std::size_t k = 0; k < kSix; ++k)
        for (std::size_t m = 0; m < kSix; ++m) C[g][h] += T[k][g] * own[k][m] * T[m][h];
  return C;
}
double layered_bulk(double young, double poisson, const Layered& l) {
  return 1 / (2 * (1 - poisson) / young + (1 - 4 * l.poisson_across) / l.young_across);
}

}  // namespace stratonix::fem
