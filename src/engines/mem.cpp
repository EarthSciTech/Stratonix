// Release 2026.5 (STX-TN-18): the one-dimensional mechanical earth model in plain values.
#include "stratonix/engines/mem.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace stratonix::mem {

namespace {
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kPiM = 3.14159265358979323846;
}  // namespace

std::vector<double> overburden(const std::vector<double>& tvd, const std::vector<double>& rho, double z_surface, double sv_surface, double fill_density) {
  std::vector<double> sv(tvd.size(), kNan);
  double prev_z = z_surface, prev_s = sv_surface, prev_r = fill_density;
  bool first = true;
  for (std::size_t i = 0; i < tvd.size(); ++i) {
    const double z = tvd[i];
    if (!std::isfinite(z) || z < z_surface) continue;
    if (first) {
      // the fill from the surface to the first sample
      prev_s = sv_surface + fill_density * kGravity * (z - z_surface);
      prev_z = z;
      prev_r = rho[i];
      sv[i] = prev_s;
      first = false;
      continue;
    }
    prev_s += 0.5 * (prev_r + rho[i]) * kGravity * (z - prev_z);
    prev_z = z;
    prev_r = rho[i];
    sv[i] = prev_s;
  }
  return sv;
}

double gardner_density(double vp) { return vp > 0 ? 310.0 * std::pow(vp, 0.25) : kNan; }

double eaton(double sv, double ph, double ratio, double n) {
  if (!(ratio > 0)) return kNan;
  return sv - (sv - ph) * std::pow(ratio, n);
}
double eaton_ratio(double sv, double ph, double pp, double n) {
  if (!(sv > ph) || !(pp < sv)) return kNan;
  return std::pow((sv - pp) / (sv - ph), 1.0 / n);
}
double normal_slowness(double dt0, double dtm, double c, double d) { return dtm + (dt0 - dtm) * std::exp(-c * d); }

double bowers(double sv, double vp, double v0, double a, double b) {
  const double v_fts = vp / kFoot, v0_fts = v0 / kFoot;
  if (!(v_fts > v0_fts)) return sv;
  if (!(a > 0) || !(b > 0)) return kNan;
  const double s_psi = std::pow((v_fts - v0_fts) / a, 1.0 / b);
  return sv - s_psi * kPsi;
}

Dynamic dynamic_moduli(double rho, double vp, double vs) {
  Dynamic d;
  if (!(rho > 0) || !(vp > 0) || !(vs > 0) || vp * vp < 2 * vs * vs) return d;
  d.shear = rho * vs * vs;
  d.poisson = (vp * vp - 2 * vs * vs) / (2 * (vp * vp - vs * vs));
  d.young = 2 * d.shear * (1 + d.poisson);
  d.valid = true;
  return d;
}
double castagna_vs(double vp) {
  const double vs = (vp / 1000.0 - 1.36) / 1.16 * 1000.0;
  return vs > 0 ? vs : kNan;
}
double eissa_kazi(double young_dynamic) { return 0.74 * young_dynamic - 0.82e9; }

double ucs_mcnally(double dt) { return 1200.0 * std::exp(-0.036 * dt / kUsPerFt) * 1e6; }
double ucs_horsrud(double dt) { return 0.77 * std::pow(304.8 / (dt / kUsPerFt), 2.93) * 1e6; }
double ucs_militzer_stoll(double dt) { return std::pow(7682.0 / (dt / kUsPerFt), 1.82) / 145.0 * 1e6; }
double ucs_bradford(double young_static) { return (2.28 + 4.1089 * young_static / 1e9) * 1e6; }
double friction_lal(double vp) {
  const double v = vp / 1000.0;
  if (!(v > 1)) return kNan;
  return std::asin((v - 1) / (v + 1));
}

Horizontal poroelastic(double sv, double pp, double young, double poisson, double biot, double e_h, double e_H) {
  Horizontal h;
  const double base = poisson / (1 - poisson) * (sv - biot * pp) + biot * pp, c = young / (1 - poisson * poisson);
  h.sh = base + c * (e_h + poisson * e_H);
  h.sH = base + c * (e_H + poisson * e_h);
  return h;
}
double frictional_limit(double mu) {
  const double r = std::sqrt(mu * mu + 1) + mu;
  return r * r;
}

StrainFit fit_strains(const std::vector<StrainPoint>& pts, bool fit_h, bool fit_H, double e_h, double e_H) {
  StrainFit f;
  f.e_h = e_h;
  f.e_H = e_H;
  auto coef = [](const StrainPoint& p, double& ch, double& cH) {
    ch = p.c * (p.shmax ? p.poisson : 1.0);
    cH = p.c * (p.shmax ? 1.0 : p.poisson);
  };
  if (fit_h || fit_H) {
    // normal equations over the fitted unknowns; the fixed strain moves to the right side
    double a11 = 0, a12 = 0, a22 = 0, r1 = 0, r2 = 0;
    for (auto& p : pts) {
      double ch, cH;
      coef(p, ch, cH);
      double rhs = p.measured - p.b - (fit_h ? 0 : ch * e_h) - (fit_H ? 0 : cH * e_H);
      a11 += ch * ch;
      a12 += ch * cH;
      a22 += cH * cH;
      r1 += ch * rhs;
      r2 += cH * rhs;
    }
    if (fit_h && fit_H) {
      const double det = a11 * a22 - a12 * a12, tr = a11 + a22;
      const double disc = std::sqrt(std::max(0.0, 0.25 * tr * tr - det));
      const double l1 = 0.5 * tr + disc, l2 = 0.5 * tr - disc;
      if (!(l2 > 1e-12 * l1) || !(l1 > 0)) {
        f.why = "the calibration points do not separate the two strains (singular normal equations)";
        return f;
      }
      f.condition = l1 / l2;
      f.e_h = (a22 * r1 - a12 * r2) / det;
      f.e_H = (a11 * r2 - a12 * r1) / det;
    } else if (fit_h) {
      if (!(a11 > 0)) { f.why = "no point constrains the minimum strain"; return f; }
      f.condition = 1;
      f.e_h = r1 / a11;
    } else {
      if (!(a22 > 0)) { f.why = "no point constrains the maximum strain"; return f; }
      f.condition = 1;
      f.e_H = r2 / a22;
    }
  }
  for (auto& p : pts) {
    double ch, cH;
    coef(p, ch, cH);
    f.residual.push_back(p.measured - (p.b + ch * f.e_h + cH * f.e_H));
  }
  f.ok = true;
  return f;
}

void borehole_stresses(const Wall& w, double s[6]) {
  // principal (SH, Sh, Sv) to geographic (north, east, down)
  const double ca = std::cos(w.shmax_azimuth), sa = std::sin(w.shmax_azimuth);
  double g[3][3] = {{w.sH * ca * ca + w.sh * sa * sa, (w.sH - w.sh) * ca * sa, 0}, {0, w.sH * sa * sa + w.sh * ca * ca, 0}, {0, 0, w.sv}};
  g[1][0] = g[0][1];
  // geographic to borehole (Peška and Zoback 1995)
  const double cd = std::cos(w.azimuth), sd = std::sin(w.azimuth), cp = std::cos(w.inclination), sp = std::sin(w.inclination);
  const double R[3][3] = {{-cd * cp, -sd * cp, sp}, {sd, -cd, 0}, {cd * sp, sd * sp, cp}};
  double b[3][3] = {};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double v = 0;
      for (int k = 0; k < 3; ++k)
        for (int l = 0; l < 3; ++l) v += R[i][k] * g[k][l] * R[j][l];
      b[i][j] = v;
    }
  s[0] = b[0][0];
  s[1] = b[1][1];
  s[2] = b[2][2];
  s[3] = b[0][1];
  s[4] = b[0][2];
  s[5] = b[1][2];
}

void wall_principal(const Wall& w, const double s[6], double pw, double theta, double p[3]) {
  const double c2 = std::cos(2 * theta), s2 = std::sin(2 * theta);
  const double stt = s[0] + s[1] - 2 * (s[0] - s[1]) * c2 - 4 * s[3] * s2 - pw - w.pp;
  const double szz = s[2] - 2 * w.poisson * (s[0] - s[1]) * c2 - 4 * w.poisson * s[3] * s2 - w.pp;
  const double ttz = 2 * (s[5] * std::cos(theta) - s[4] * std::sin(theta));
  const double srr = pw - w.pp;
  const double m = 0.5 * (stt + szz), r = std::sqrt(0.25 * (stt - szz) * (stt - szz) + ttz * ttz);
  double a = m + r, b = m - r, c = srr;
  if (a < b) std::swap(a, b);
  if (b < c) std::swap(b, c);
  if (a < b) std::swap(a, b);
  p[0] = a;
  p[1] = b;
  p[2] = c;
}

void wall_tensor(const Wall& w, const double s[6], double pw, double theta, double t[6]) {
  const double c = std::cos(theta), sn = std::sin(theta), c2 = std::cos(2 * theta), s2 = std::sin(2 * theta);
  const double stt = s[0] + s[1] - 2 * (s[0] - s[1]) * c2 - 4 * s[3] * s2 - pw - w.pp;
  const double szz = s[2] - 2 * w.poisson * (s[0] - s[1]) * c2 - 4 * w.poisson * s[3] * s2 - w.pp;
  const double ttz = 2 * (s[5] * c - s[4] * sn);
  const double srr = pw - w.pp;
  // cylindrical (r, theta, z) to the borehole frame (x, y, z)
  double b[3][3] = {};
  const double er[3] = {c, sn, 0}, et[3] = {-sn, c, 0}, ez[3] = {0, 0, 1};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      b[i][j] = srr * er[i] * er[j] + stt * et[i] * et[j] + szz * ez[i] * ez[j] + ttz * (et[i] * ez[j] + ez[i] * et[j]);
  // borehole to geographic: g = R^T b R (R as in borehole_stresses)
  const double cd = std::cos(w.azimuth), sd = std::sin(w.azimuth), cp = std::cos(w.inclination), sp = std::sin(w.inclination);
  const double R[3][3] = {{-cd * cp, -sd * cp, sp}, {sd, -cd, 0}, {cd * sp, sd * sp, cp}};
  double g[3][3] = {};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      double v = 0;
      for (int k = 0; k < 3; ++k)
        for (int l = 0; l < 3; ++l) v += R[k][i] * b[k][l] * R[l][j];
      g[i][j] = v;
    }
  t[0] = g[0][0];
  t[1] = g[1][1];
  t[2] = g[2][2];
  t[3] = g[0][1];
  t[4] = g[0][2];
  t[5] = g[1][2];
}

double wall_tangential_min(const Wall& w, const double s[6], double pw, double theta) {
  const double c2 = std::cos(2 * theta), s2 = std::sin(2 * theta);
  const double stt = s[0] + s[1] - 2 * (s[0] - s[1]) * c2 - 4 * s[3] * s2 - pw - w.pp;
  const double szz = s[2] - 2 * w.poisson * (s[0] - s[1]) * c2 - 4 * w.poisson * s[3] * s2 - w.pp;
  const double ttz = 2 * (s[5] * std::cos(theta) - s[4] * std::sin(theta));
  return 0.5 * (stt + szz) - std::sqrt(0.25 * (stt - szz) * (stt - szz) + ttz * ttz);
}

double shear_index(const double p[3], double ucs, double phi, Criterion c) {
  if (c == Criterion::MohrCoulomb) {
    const double t = std::tan(0.25 * kPiM + 0.5 * phi);
    return p[0] - (ucs + t * t * p[2]);
  }
  const double so = std::sin(phi), co = std::cos(phi);
  const double coh = ucs * (1 - so) / (2 * co);
  if (c == Criterion::ModifiedLade) {
    // Ewy (1999): (I1'')^3 / I3'' = 27 + eta, eta = 4 tan^2(phi) (9 - 7 sin phi) / (1 - sin phi),
    // with every effective principal stress shifted by S1 = c / tan(phi)
    const double tp = std::tan(phi);
    const double s1 = tp > 0 ? coh / tp : 0;
    const double eta = 4 * tp * tp * (9 - 7 * so) / (1 - so);
    const double a = p[0] + s1, b = p[1] + s1, d = p[2] + s1;
    if (!(d > 0)) return std::max(1.0, -d) + (a + b);  // tension past -S1: fails
    return (a + b + d) - std::cbrt((27 + eta) * a * b * d);
  }
  const double toct = std::sqrt((p[0] - p[1]) * (p[0] - p[1]) + (p[1] - p[2]) * (p[1] - p[2]) + (p[2] - p[0]) * (p[2] - p[0])) / 3.0;
  const double sm2 = 0.5 * (p[0] + p[2]);
  const double k = 2.0 * std::sqrt(2.0) / 3.0;
  return toct - (k * coh * co + k * so * sm2);
}

void plane_normal(double dip, double dip_azimuth, double n[3]) {
  n[0] = std::sin(dip) * std::cos(dip_azimuth);
  n[1] = std::sin(dip) * std::sin(dip_azimuth);
  n[2] = std::cos(dip);
}

double plane_slip_index(const double t[6], const double n[3], double cohesion, double friction) {
  const double T[3] = {t[0] * n[0] + t[3] * n[1] + t[4] * n[2], t[3] * n[0] + t[1] * n[1] + t[5] * n[2], t[4] * n[0] + t[5] * n[1] + t[2] * n[2]};
  const double sn = T[0] * n[0] + T[1] * n[1] + T[2] * n[2];
  const double tau2 = std::max(0.0, T[0] * T[0] + T[1] * T[1] + T[2] * T[2] - sn * sn);
  return std::sqrt(tau2) - (cohesion + friction * sn);
}

namespace {
constexpr int kTheta = 360;  // samples over [0, pi): the wall stresses repeat every pi
double theta_at(int k) { return kPiM * static_cast<double>(k) / kTheta; }
/// Maximum over theta of f, sampled then refined by golden section around the best sample.
template <class F>
double max_over_theta(F f) {
  int best = 0;
  double bv = -1e300;
  for (int k = 0; k < kTheta; ++k) {
    const double v = f(theta_at(k));
    if (v > bv) { bv = v; best = k; }
  }
  const double h = kPiM / kTheta;
  double a = theta_at(best) - h, b = theta_at(best) + h;
  const double gr = 0.5 * (std::sqrt(5.0) - 1);
  double x1 = b - gr * (b - a), x2 = a + gr * (b - a), f1 = f(x1), f2 = f(x2);
  for (int it = 0; it < 40; ++it) {
    if (f1 < f2) { a = x1; x1 = x2; f1 = f2; x2 = a + gr * (b - a); f2 = f(x2); }
    else { b = x2; x2 = x1; f2 = f1; x1 = b - gr * (b - a); f1 = f(x1); }
  }
  return std::max({bv, f1, f2});
}
}  // namespace

bool shear_fails(const double p[3], double ucs, double phi, Criterion c) { return shear_index(p, ucs, phi, c) > 0; }

namespace {
/// Shear failure index of the breakout mode at theta: the radial stress (the mud pressure) is the
/// smallest principal stress. Modes with the radial stress larger than a tangential stress belong
/// to mud pressures above the window (fracturing) and are not breakouts.
double breakout_index(const Wall& w, const double s[6], double pw, double theta, Criterion c) {
  double p[3];
  wall_principal(w, s, pw, theta, p);
  if (pw - w.pp > wall_tangential_min(w, s, pw, theta) + 1e-9 * std::fabs(w.sv)) return -1e300;
  double v = shear_index(p, w.ucs, w.phi, c);
  if (w.plane.present) {
    double t[6];
    wall_tensor(w, s, pw, theta, t);
    v = std::max(v, plane_slip_index(t, w.plane.normal, w.plane.cohesion, w.plane.friction));
  }
  return v;
}
}  // namespace

double failed_width(const Wall& w, double pw, Criterion c) {
  double s[6];
  borehole_stresses(w, s);
  std::vector<double> f(kTheta);
  for (int k = 0; k < kTheta; ++k) f[static_cast<std::size_t>(k)] = std::max(-1e30, breakout_index(w, s, pw, theta_at(k), c));
  const double h = kPiM / kTheta;
  double width = 0;
  for (int k = 0; k < kTheta; ++k) {
    const double a = f[static_cast<std::size_t>(k)], b = f[static_cast<std::size_t>((k + 1) % kTheta)];
    if (a > 0 && b > 0) width += h;
    else if (a > 0 || b > 0) width += h * std::max(a, b) / (std::fabs(a) + std::fabs(b));
  }
  return width;
}

double collapse_pressure(const Wall& w, Criterion c, double allowed, double upper) {
  double s[6];
  borehole_stresses(w, s);
  auto ok = [&](double pw) {
    if (allowed > 0) return failed_width(w, pw, c) <= allowed;
    const double mx = max_over_theta([&](double th) { return breakout_index(w, s, pw, th, c); });
    return mx <= 0;
  };
  if (!(upper > 0)) return kNan;
  if (ok(0)) return 0;
  if (!ok(upper)) return upper;
  double lo = 0, hi = upper;
  for (int it = 0; it < 80 && hi - lo > 1e-9 * upper; ++it) {
    const double mid = 0.5 * (lo + hi);
    (ok(mid) ? hi : lo) = mid;
  }
  return hi;
}

double breakdown_pressure(const Wall& w) {
  double s[6];
  borehole_stresses(w, s);
  auto g = [&](double pw) {
    // smallest effective principal stress in the plane of the wall (theta, z) plus T0; negative:
    // tensile failure (the radial stress is the mud pressure and does not open a fracture)
    return -max_over_theta([&](double th) { return -wall_tangential_min(w, s, pw, th); }) + w.t0;
  };
  if (g(0) <= 0) return 0;
  double hi = std::max({w.sH, w.sh, w.sv, 1.0});
  int n = 0;
  while (g(hi) > 0 && n++ < 60) hi *= 2;
  if (g(hi) > 0) return kNan;
  double lo = 0;
  for (int it = 0; it < 100 && hi - lo > 1e-10 * hi; ++it) {
    const double mid = 0.5 * (lo + hi);
    (g(mid) > 0 ? lo : hi) = mid;
  }
  return hi;
}

}  // namespace stratonix::mem
