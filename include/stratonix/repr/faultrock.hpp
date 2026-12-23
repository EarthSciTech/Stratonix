// Faults as rock and the stress field (stage 2F, STX-TN-10): juxtaposition, shale gouge ratio,
// clay smear potential, fault-zone thickness, seal capacity, stress, slip and dilation tendency,
// and horizon curvature with fracture trends. Inputs are plain values (no description types).
#pragma once
#include <array>
#include <string>
#include <vector>

#include "stratonix/core/grid.hpp"
#include "stratonix/model/model.hpp"

namespace stratonix::repr {

struct FaultRockInput {
  std::vector<double> unit_clay;  ///< clay fraction per model unit (NaN: not given)
  double shale_threshold = kNaN;  ///< clay fraction of a shale bed for clay smear
  double thickness_ratio = kNaN;  ///< fault-zone thickness / displacement
  bool seal = false;              ///< sgr_power calibration given
  double seal_a = kNaN, seal_c = kNaN;
};
struct StressInput {
  bool present = false;
  double g[6] = {0, 0, 0, 0, 0, 0};  ///< total stress per metre of depth (Pa/m): xx, yy, zz, xy, xz, yz (east, north, up)
  double pp = 0;                     ///< pore pressure per metre of depth (Pa/m)
  double friction = kNaN, cohesion = 0;
  /// geomechanics step 1 (STX-TN-19 section 4): friction and cohesion of single model faults (NaN or
  /// a short list: the values above), and a pressure change with the stress path dSh/dp = dSH/dp.
  std::vector<double> fault_friction, fault_cohesion;
  bool change = false;
  double delta = 0;        ///< Pa; above zero injection, below zero depletion
  double stress_path = 0;
  /// stage 4B (STX-TN-15 section 5.3, I-033): mechanical stratigraphy. Per model unit (E Pa, nu,
  /// Biot alpha; NaN = the regime ratios), the horizontal stresses follow the uniaxial-strain
  /// relation plus the tectonic strains e_h, e_H (e_H along `azimuth`, rad) (Thiercelin and Plumb 1994).
  bool lateral = false;
  std::vector<std::array<double, 3>> unit_mech;
  double e_h = 0, e_H = 0, azimuth = 0;
  /// release 2026.5 (STX-TN-18 section 10): the stress profile of a 1D MEM in depth below the
  /// model datum (ascending, m; Pa); when not empty it gives Sv, Sh, SH and Pp at every depth, with
  /// SHmax along `azimuth`, and the deep gradients below the deepest sample.
  std::vector<double> prof_z, prof_sv, prof_sh, prof_sH, prof_pp;
  double prof_deep[4] = {0, 0, 0, 0};
};
/// Stress tensor (Pa; xx, yy, zz, xy, xz, yz) and pore pressure at depth z (m) in a model unit.
void stress_at(const StressInput& s, int unit, double z, double S6[6], double& pp);
/// Attributes at one point of a fault surface. Missing values are NaN, with the reasons in `missing`.
struct FaultRockPoint {
  int fw_unit = -1, hw_unit = -1;
  double d_fw = kNaN, d_hw = kNaN, separation = kNaN;  ///< stratigraphic positions (m below the top horizon)
  double sgr = kNaN, csp = kNaN, thickness = kNaN, seal_bar = kNaN;
  double sigma_n = kNaN, tau = kNaN, ts = kNaN, td = kNaN, dp = kNaN;  ///< Pa; tendencies dimensionless
  double ts_max = kNaN;
  /// geomechanics step 1, with a pressure change (signed like it; NaN when never reached): change to
  /// slip and to opening along the stress path, which comes first (0 neither, 1 slip, 2 opening),
  /// what is left of the first one after the change (negative: exceeded), and the change to slip or
  /// opening with total stress held.
  double dp_slip = kNaN, dp_open = kNaN, dp_first = kNaN, margin = kNaN, dp_held = kNaN;
  int first = 0;
  int fw_unit_col = -1, hw_unit_col = -1;  ///< units at d_fw, d_hw in the restored columns (C19)
  bool near_horizon = false;               ///< within 0.5 m of a horizon on either side (C19 skips)
  bool valid = true;                       ///< false for lattice nodes outside the tip line or the domain
  std::string missing;
};
/// Friction and cohesion that apply to a model fault.
double fault_friction(const StressInput& s, int fault);
double fault_cohesion(const StressInput& s, int fault);
FaultRockPoint fault_rock_at(const Model& m, int fault, const Vec3& p, const FaultRockInput& in, const StressInput& s);

struct FaultSurface;
/// Attributes at every lattice node of a fault surface (invalid outside `max_extent` or the domain).
std::vector<FaultRockPoint> fault_rock_surface(const Model& m, const FaultSurface& fs, const FaultRockInput& in, const StressInput& s,
                                               double max_extent = 1.0);

/// Curvature attributes of a horizon (Roberts 2001), 1/m, and the fracture-trend azimuth (deg;
/// NaN where the curvature is below `fracture_threshold`).
struct CurvatureGrids {
  Grid2D mean, gaussian, kmax, kmin, most_pos, most_neg, dip, strike, trend;
};
CurvatureGrids curvature(const Model& m, int horizon, const GridSpec& g, double fracture_threshold);

}  // namespace stratonix::repr
