/// @file stability.hpp
/// @brief Fault stability with a stress path (STX-TN-19 section 4). Plain values in SI units;
/// compression and pressure positive; stresses as xx, yy, zz, xy, xz, yz (east, north, up).
#pragma once
#include "stratonix/core/geometry.hpp"

namespace stratonix::stability {

/// Upward unit normal of a plane with strike (dip to the right of strike) and dip, in rad.
Vec3 plane_normal(double strike, double dip);

/// Normal and shear stress on a plane, and the slip and dilation tendencies (equation 3).
struct PlaneStress { double sigma_n = 0, tau = 0, ts = 0, td = 0; };
PlaneStress plane_stress(const double S[6], double pp, const Vec3& n);

enum class First { None, Slip, Opening };
/// Pressure changes, signed: at or above zero for injection, at or below zero for depletion.
/// Infinite when the state is never reached.
struct CriticalPressure {
  double slip = 0;     ///< smallest change at which |tau| = C + mu (sigma_n - p); zero when the plane already slips
  double opening = 0;  ///< smallest change at which sigma_n - p = 0; zero when the plane is already open
  First first = First::None;
  double value() const { return first == First::Slip ? slip : opening; }
};
/// Exact answer of equation 5 for total stress S + q A and pressure pp + q. `direction` +1
/// searches q >= 0 (injection), -1 searches q <= 0 (depletion).
CriticalPressure critical_pressure(const double S[6], const double A[6], double pp, const Vec3& n, double friction, double cohesion, int direction = 1);

}  // namespace stratonix::stability
