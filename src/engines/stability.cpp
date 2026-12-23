// Fault stability with a stress path (STX-TN-19 section 4).
#include "stratonix/engines/stability.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "stratonix/core/linalg.hpp"
#include "stratonix/core/util.hpp"

namespace stratonix::stability {
namespace {
/// Normal part and in-plane part of the traction S n.
void split(const double S[6], const Vec3& n, double& normal, Vec3& shear) {
  const Vec3 t{S[0] * n.x + S[3] * n.y + S[4] * n.z, S[3] * n.x + S[1] * n.y + S[5] * n.z, S[4] * n.x + S[5] * n.y + S[2] * n.z};
  normal = dot(t, n);
  shear = t - n * normal;
}
}  // namespace

Vec3 plane_normal(double strike, double dip) {
  return {std::cos(strike) * std::sin(dip), -std::sin(strike) * std::sin(dip), std::cos(dip)};
}

PlaneStress plane_stress(const double S[6], double pp, const Vec3& n) {
  PlaneStress r;
  Vec3 v;
  split(S, n, r.sigma_n, v);
  r.tau = norm(v);
  const double full[9] = {S[0], S[3], S[4], S[3], S[1], S[5], S[4], S[5], S[2]};
  double ev[3], vec[9];
  symmetric_eigen3(full, ev, vec);  // ascending
  r.ts = r.sigma_n - pp > 0 ? r.tau / (r.sigma_n - pp) : kNaN;
  r.td = ev[2] > ev[0] ? (ev[2] - r.sigma_n) / (ev[2] - ev[0]) : kNaN;
  return r;
}

CriticalPressure critical_pressure(const double S[6], const double A[6], double pp, const Vec3& n, double friction, double cohesion, int direction) {
  const double inf = std::numeric_limits<double>::infinity(), sign = direction < 0 ? -1.0 : 1.0;
  CriticalPressure out;
  double s0, s1;
  Vec3 v0, v1;
  split(S, n, s0, v0);
  split(A, n, s1, v1);
  v1 = v1 * sign;
  // strength C + mu (sigma_n - p) = r0 + r1 q, effective normal stress e0 + e1 q, for a change sign * q with q >= 0
  const double e0 = s0 - pp, e1 = sign * (s1 - 1), r0 = cohesion + friction * e0, r1 = friction * e1;
  // opening
  double open = inf;
  if (e0 <= 0) open = 0;
  else if (e1 < 0) open = -e0 / e1;
  // slip: |v0 + q v1|^2 = (r0 + r1 q)^2 with r0 + r1 q >= 0 (equation 5)
  double slip = inf;
  if (norm(v0) >= r0) {
    slip = 0;
  } else {
    const double a = dot(v1, v1) - r1 * r1, b = 2 * (dot(v0, v1) - r0 * r1), c = dot(v0, v0) - r0 * r0;  // c < 0 here
    const double scale = std::max(norm(v0), std::fabs(r0));
    auto take = [&](double q) {
      if (q >= 0 && r0 + r1 * q >= -1e-9 * scale) slip = std::min(slip, q);
    };
    // a has no unit, b is a stress: the quadratic term is negligible when it cannot matter at any q of the size of the stresses
    if (std::fabs(a) * scale <= 1e-14 * std::fabs(b)) {
      if (b != 0) take(-c / b);
    } else {
      const double disc = b * b - 4 * a * c;
      if (disc >= 0) {
        const double q = -0.5 * (b + std::copysign(std::sqrt(disc), b));
        take(q / a);
        if (q != 0) take(c / q);
      }
    }
  }
  out.slip = std::isinf(slip) ? sign * inf : sign * slip + 0.0;
  out.opening = std::isinf(open) ? sign * inf : sign * open + 0.0;
  if (std::isinf(slip) && std::isinf(open)) out.first = First::None;
  else out.first = slip <= open ? First::Slip : First::Opening;
  return out;
}

}  // namespace stratonix::stability
