/// @file mem.hpp
/// @brief Release 2026.5 (STX-TN-18): the one-dimensional mechanical earth model of a build -
/// read from the well's logs, calibrated, with the mud-weight window, the check results (C41 to
/// C43), the panels, the files and the stress profile that drives the 3D stress field.
#pragma once
#include <map>
#include <string>
#include <vector>

#include "stratonix/checks/checks.hpp"
#include "stratonix/desc/description.hpp"
#include "stratonix/figures/figures.hpp"

namespace stratonix {

struct MemBuild {
  bool present = false;
  struct Sample {
    double md = 0, tvd = 0, depth = 0;       ///< m (depth below the model datum)
    double inclination = 0, azimuth = 0;     ///< rad
    int unit = -1;                           ///< model unit
    double rho = kNaN;                       ///< density used (kg/m3)
    int rho_from = 0;                        ///< 0 log, 1 fill above the log, 2 interpolated, 3 Gardner, 4 below the log
    double dtc = kNaN, dts = kNaN, res = kNaN, gr = kNaN, cal = kNaN;  ///< s/m, s/m, ohm.m, API, m
    double sv = kNaN, ph = kNaN, pp = kNaN;
    double e_dyn = kNaN, nu_dyn = kNaN, e_sta = kNaN, nu = kNaN, biot = kNaN;
    double ucs = kNaN, phi = kNaN, t0 = kNaN;
    double sh = kNaN, sH = kNaN;
    double collapse = kNaN, breakdown = kNaN;  ///< Pa
    /// after mem.pressure_change (inside its interval): pressure, stresses and window (Pa)
    bool changed = false;
    double pp2 = kNaN, sh2 = kNaN, sH2 = kNaN, collapse2 = kNaN, breakdown2 = kNaN;
    std::vector<double> ts0, ts1, slip;        ///< per fracture set: slip tendency before, after; least change to slip (Pa)
    std::string missing;                       ///< why a value is missing
  };
  std::string well;
  std::vector<Sample> samples;
  double e_h = 0, e_H = 0;                   ///< the tectonic strains used
  CheckContext::MemResults results;
  fig::MemPanel panel;
  bool polar = false;
  fig::PolarPanel polar_panel;
  desc::MemProfileData profile;              ///< for stress.from_mem
  std::string report;                        ///< mem_report.txt
  std::map<std::string, std::string> files;  ///< relative path -> content
  std::vector<MemBuild> more;                ///< the further wells of a multi-well MEM (mem.wells)
};
/// Runs the MEM of the description's `mem` block on the built model (for the units along the
/// well; with mem.wells, every well, the tectonic strains fitted jointly, the first well's result
/// returned with the others in `more`). Throws a validation error (rule F51) for a curve that is missing or has a unit the MEM
/// cannot use, or a unit along the well with no strength or elastic method.
MemBuild mem_build(const desc::Description& d, const Model& m);

}  // namespace stratonix
