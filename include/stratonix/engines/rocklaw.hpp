/// @file rocklaw.hpp
/// @brief Optional rock behaviour (STX-TN-19 section 9.2), switched on per rock unit: strength that falls with
/// plastic strain, compacting rock, creeping salt, and stiffness that differs along and across the layering.
/// Tension positive; stress components xx, yy, zz, xy, xz, yz; shear strains are engineering strains.
#pragma once
#include <string>

#include "stratonix/engines/fem.hpp"

namespace stratonix::fem {

/// Mohr-Coulomb rock whose strength falls evenly to `ucs_after` and `friction_after` while the equivalent plastic
/// shear strain grows to `strain`. All of that strain gathers in one cell, so `strain` must follow the cell size:
/// see `softening_strain`.
struct Softening { double ucs_after = 0, friction_after = 0, strain = 0; };
/// Equivalent plastic shear strain of a cell of this size (m) that holds a shear band with this slip (m).
double softening_strain(double slip, double cell_size);
/// The largest cell (m) in which rock softens evenly; in larger ones it would snap (at this smallest principal stress,
/// compression positive).
double softening_cell_limit(const MohrCoulomb& r, const Softening& s, double slip, double smallest_stress);
/// As mohr_coulomb_step, with the strength at the end of the step. `strain`: equivalent plastic shear strain so far.
Stress6 softening_step(const MohrCoulomb& r, const Softening& s, const Stress6& stress, const Stress6& strain_step, double& strain, Matrix6* tangent = nullptr, bool* yields = nullptr);

/// Rock that compacts (modified Cam-Clay): yields where q^2 / slope^2 + p (p - yield) = 0, with p the mean effective
/// stress and q the size of the shear stress. The yield pressure grows by the factor exp(compaction / compressibility).
struct CamClay {
  double slope = 0;             ///< q / p at which it flows without change of volume; 0: the cell is no such rock
  double yield_pressure = 0;    ///< mean effective stress at which it starts to compact, before the change (Pa)
  double compressibility = 0;   ///< plastic compaction per unit of ln(yield pressure): (lambda - kappa) / (1 + e0)
  double overconsolidation = 0; ///< above 0: the yield pressure is this many times that on which the stress before the change lies
};
/// The yield pressure before the change, where this is the effective stress then (Pa).
double cam_clay_start(const CamClay& r, const Stress6& stress);
/// `yield_pressure`: at the start of the step, and at its end. Elastic part: constant stiffness.
Stress6 cam_clay_step(const CamClay& r, double young, double poisson, const Stress6& stress, const Stress6& strain_step, double& yield_pressure, Matrix6* tangent = nullptr, bool* yields = nullptr);
/// q^2 / slope^2 + p (p - yield), as a stress (Pa): above zero, the stress is outside.
double cam_clay_excess(const CamClay& r, const Stress6& stress, double yield_pressure);

/// Rock that creeps by a power law: the strain rate under a shear stress q is rate (q / stress)^exponent.
struct Creep { double rate = 0, stress = 1, exponent = 1; };  ///< 1/s (0: it does not creep), Pa, -
Stress6 creep_step(const Creep& r, double young, double poisson, const Stress6& stress, const Stress6& strain_step, double time_step, Matrix6* tangent = nullptr);
/// Time (s) in which creep at this stress takes away a share of about 1 / exponent of it, if the strain is held.
double creep_time(const Creep& r, double young, double poisson, const Stress6& stress);

/// Stiffness across the layering; `young` and `poisson` of the rock then hold along it. poisson_across: narrowing along
/// the layers per shortening across them, under a load across.
struct Layered { double young_across = 0, poisson_across = 0, shear_across = 0; Vec3 normal{0, 0, 1}; };  ///< young_across 0: not layered
/// Why these constants belong to no real rock, or nothing.
std::string layered_error(double young, double poisson, const Layered& l);
/// Stress from strain, in the axes of the model.
Matrix6 layered_stiffness(double young, double poisson, const Layered& l);
/// Mean stress over change of volume under equal stress on all sides (Pa).
double layered_bulk(double young, double poisson, const Layered& l);

}  // namespace stratonix::fem
