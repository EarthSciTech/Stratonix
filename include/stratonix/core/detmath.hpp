/// @file detmath.hpp
/// @brief exp and log from + - x / only, so that results are the same bytes on every platform (the
/// functions of the standard library differ in the last digits).
#pragma once
#include <cmath>
#include <limits>

namespace stratonix {

/// exp(x) by range reduction x = k ln2 + r, |r| <= ln2/2, and a degree-13 Taylor polynomial in
/// Horner form (relative error below 1e-15); 2^k by exact scaling.
inline double det_exp(double x) {
  constexpr double ln2 = 0.693147180559945309417232121458;
  if (x < -745.0) return 0.0;
  if (x > 709.0) return std::numeric_limits<double>::infinity();
  const double kf = std::floor(x / ln2 + 0.5);
  const double r = x - kf * ln2;
  double p = 1.0;
  for (int n = 13; n >= 1; --n) p = 1.0 + p * r / n;
  return std::ldexp(p, static_cast<int>(kf));
}
/// log(x) for x > 0: x = m 2^e with m in [sqrt(1/2), sqrt(2)), log m = 2 atanh(s), s = (m-1)/(m+1),
/// series to s^31 (|s| < 0.172: error below 1e-16).
inline double det_log(double x) {
  constexpr double ln2 = 0.693147180559945309417232121458;
  if (!(x > 0)) return -std::numeric_limits<double>::infinity();
  int e = 0;
  double m = std::frexp(x, &e);  // m in [0.5, 1)
  if (m < 0.70710678118654752440) { m *= 2.0; --e; }
  const double s = (m - 1.0) / (m + 1.0), s2 = s * s;
  double t = 0.0;
  for (int k = 31; k >= 1; k -= 2) t = 1.0 / k + s2 * t;
  return 2.0 * s * t + e * ln2;
}

}  // namespace stratonix
