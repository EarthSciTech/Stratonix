/// @file mem.hpp
/// @brief Release 2026.5 (STX-TN-18): the one-dimensional mechanical earth model - overburden,
/// pore pressure, elastic properties, rock strength, horizontal stresses, the fit of the tectonic
/// strains, and the stresses and failure at the borehole wall. Plain values in SI units (Pa, m,
/// kg/m3, s/m, rad); no description types.
#pragma once
#include <string>
#include <vector>

namespace stratonix::mem {

constexpr double kGravity = 9.80665;          ///< m/s2
constexpr double kPsi = 6894.757293168;       ///< Pa per psi
constexpr double kFoot = 0.3048;              ///< m per ft
constexpr double kUsPerFt = 1e-6 / 0.3048;    ///< s/m per us/ft

// ---- overburden and pore pressure (STX-TN-18 sections 2, 3) ----------------------------------
/// Vertical stress at each TVD (ascending, m below the datum) from densities (kg/m3, finite)
/// by the trapezoidal rule from the surface at TVD `z_surface`, where it is `sv_surface`; above
/// the first sample the column has `fill_density`.
std::vector<double> overburden(const std::vector<double>& tvd, const std::vector<double>& rho, double z_surface, double sv_surface, double fill_density);
/// Gardner et al. (1974): rho = 0.31 V^0.25 (g/cm3, V in m/s); returns kg/m3.
double gardner_density(double vp);
/// Eaton (1975): Pp = Sv - (Sv - Ph) ratio^n; ratio = dt_n/dt (sonic) or R/R_n (resistivity).
double eaton(double sv, double ph, double ratio, double n);
/// The ratio Eaton needs for a stated Pp (inverse, for tests and synthetic logs).
double eaton_ratio(double sv, double ph, double pp, double n);
/// Normal-compaction slowness dt_m + (dt_0 - dt_m) exp(-c d), d below the surface (m).
double normal_slowness(double dt0, double dtm, double c, double d);
/// Bowers (1995): V = V0 + A s^B with V in ft/s and s in psi; returns Pp (Pa) = Sv - s.
/// V at or below V0 gives Pp = Sv (no effective stress).
double bowers(double sv, double vp, double v0, double a, double b);

// ---- elastic properties (section 4) ----------------------------------------------------------
struct Dynamic { double young = 0, poisson = 0, shear = 0; bool valid = false; };
/// Dynamic moduli from density (kg/m3) and velocities (m/s); invalid when Vp/Vs < sqrt(2).
Dynamic dynamic_moduli(double rho, double vp, double vs);
/// Castagna et al. (1985) mudrock line: Vp = 1.16 Vs + 1.36 (km/s); returns Vs (m/s).
double castagna_vs(double vp);
/// Eissa and Kazi (1988): E_s = 0.74 E_d - 0.82 GPa (Pa in, Pa out).
double eissa_kazi(double young_dynamic);

// ---- strength (section 5); slowness dt in s/m, UCS and moduli in Pa -------------------------
double ucs_mcnally(double dt);          ///< McNally (1987), sandstone
double ucs_horsrud(double dt);          ///< Horsrud (2001), shale
double ucs_militzer_stoll(double dt);   ///< Militzer and Stoll (1973), limestone and dolomite
double ucs_bradford(double young_static);  ///< Bradford et al. (1998), sandstone
double friction_lal(double vp);         ///< Lal (1999), shale; rad

// ---- horizontal stresses (section 7) ---------------------------------------------------------
struct Horizontal { double sh = 0, sH = 0; };
/// Thiercelin and Plumb (1994): poroelastic horizontal stresses with tectonic strains.
Horizontal poroelastic(double sv, double pp, double young, double poisson, double biot, double e_h, double e_H);
/// Largest effective-stress ratio in frictional equilibrium: (sqrt(mu^2+1) + mu)^2.
double frictional_limit(double mu);

/// One calibration point of the strain fit: measured stress, and B and C of section 8 at it.
struct StrainPoint { bool shmax = false; double measured = 0, b = 0, c = 0, poisson = 0; };
struct StrainFit {
  bool ok = false;
  double e_h = 0, e_H = 0;
  double condition = 0;             ///< of the normal equations (1 for a single unknown)
  std::vector<double> residual;     ///< measured - computed, per point (Pa)
  std::string why;                  ///< when not ok
};
/// Least squares for the strains that are fitted (`fit_h`, `fit_H`); the others keep `e_h`, `e_H`.
StrainFit fit_strains(const std::vector<StrainPoint>& pts, bool fit_h, bool fit_H, double e_h, double e_H);

// ---- borehole wall (section 9) ---------------------------------------------------------------
/// Intact-rock shear criteria: Mohr-Coulomb, Mogi-Coulomb (Al-Ajmi and Zimmerman 2005) and Modified
/// Lade (Ewy 1999), all from the UCS and the friction angle.
enum class Criterion { MohrCoulomb, MogiCoulomb, ModifiedLade };
/// A plane of weakness (bedding, foliation; Jaeger 1960): unit normal in (north, east, down),
/// cohesion (Pa) and friction coefficient.
struct WeakPlane {
  bool present = false;
  double normal[3] = {0, 0, 1};
  double cohesion = 0, friction = 0.6;
};
/// Unit normal (north, east, down) of a plane with this dip and dip direction (rad).
void plane_normal(double dip, double dip_azimuth, double n[3]);
struct Wall {
  double sH = 0, sh = 0, sv = 0, pp = 0;  ///< far field (Pa)
  double shmax_azimuth = 0;               ///< rad from north (clockwise)
  double inclination = 0, azimuth = 0;    ///< of the hole, rad (azimuth from north)
  double poisson = 0.25, ucs = 0, phi = 0, t0 = 0;
  WeakPlane plane;                        ///< checked with the intact rock when present
};
/// Far-field stresses in the borehole frame (Peška and Zoback 1995): s11, s22, s33, s12, s13, s23.
void borehole_stresses(const Wall& w, double s[6]);
/// Effective principal stresses in the wall at angle theta (rad from the borehole x axis), Pw in Pa:
/// p[0] >= p[1] >= p[2].
void wall_principal(const Wall& w, const double s[6], double pw, double theta, double p[3]);
/// Smaller effective principal stress in the plane of the wall (theta, z) - the one that opens a
/// tensile fracture.
double wall_tangential_min(const Wall& w, const double s[6], double pw, double theta);
/// True when the effective principal stresses fail in shear.
bool shear_fails(const double p[3], double ucs, double phi, Criterion c);
/// Shear failure index in stress units (Pa): positive when the effective principal stresses
/// p[0] >= p[1] >= p[2] fail. Modified Lade: I1'' - cbrt((27 + eta) I3'') with the stresses shifted
/// by S1 = c / tan(phi) (Ewy 1999); any shifted stress at or below zero fails.
double shear_index(const double p[3], double ucs, double phi, Criterion c);
/// Effective stress tensor of the wall at theta in (north, east, down): xx, yy, zz, xy, xz, yz.
void wall_tensor(const Wall& w, const double s[6], double pw, double theta, double t[6]);
/// Slip index (Pa) of a plane with unit normal n under the effective stress tensor t (as from
/// wall_tensor): |tau| - (cohesion + friction sigma_n); positive when the plane slips.
double plane_slip_index(const double t[6], const double n[3], double cohesion, double friction);
/// Width (rad, 0 to pi) of the arc of the wall failing in shear at mud pressure pw, in the breakout
/// mode (the radial stress is the smallest principal stress).
double failed_width(const Wall& w, double pw, Criterion c);
/// Lowest mud pressure with a failed arc no wider than `allowed` (rad), searched in [0, upper].
/// Returns 0 when the wall is intact at zero pressure and `upper` when the arc stays too wide.
double collapse_pressure(const Wall& w, Criterion c, double allowed, double upper);
/// Lowest mud pressure at which the smallest effective principal stress in the wall reaches -T0.
double breakdown_pressure(const Wall& w);

}  // namespace stratonix::mem
