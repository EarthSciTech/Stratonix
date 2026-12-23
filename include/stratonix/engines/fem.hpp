/// @file fem.hpp
/// @brief Finite elements shared by pressure and mechanics (STX-TN-19 sections 6.1 and 7). Inside
/// the elements tension is positive; stress components xx, yy, zz, xy, xz, yz.
#pragma once
#include <array>
#include <vector>

#include "stratonix/core/volume_mesh.hpp"

namespace stratonix::fem {

using Stress6 = std::array<double, 6>;

/// The one place where signs change: compression positive (files, reports, StressInput) to tension
/// positive (elements), and back.
inline Stress6 flip_sign(const Stress6& s) { return {-s[0], -s[1], -s[2], -s[3], -s[4], -s[5]}; }

/// Nodal forces (3 per node) that a stress per cell exerts: the integral of B^T sigma.
std::vector<double> internal_force(const VolumeMesh& m, const std::vector<Stress6>& cell_stress);
/// Nodal forces that a uniform stress exerts through the fault walls, on both sides.
std::vector<double> wall_force(const VolumeMesh& m, const std::vector<Overlap>& ov, const Stress6& s);

/// Mohr-Coulomb rock with a tensile cut-off and a separate dilation angle (equation 20).
struct MohrCoulomb { double young = 0, poisson = 0, ucs = 0, friction_angle = 0, dilation_angle = 0, tensile = 0; };
/// Stress after a strain step (engineering shear strains), returned to the yield surface.
Stress6 mohr_coulomb_step(const MohrCoulomb& r, const Stress6& stress, const Stress6& strain_step);

}  // namespace stratonix::fem
