/// @file fem.hpp
/// @brief Finite elements shared by pressure and mechanics (STX-TN-19 sections 6.1 and 7). Inside
/// the elements tension is positive; stress components xx, yy, zz, xy, xz, yz.
#pragma once
#include <array>
#include <functional>
#include <vector>

#include "stratonix/core/volume_mesh.hpp"

namespace stratonix::fem {

using Stress6 = std::array<double, 6>;

/// The one place where signs change: compression positive (files, reports, StressInput) to tension
/// positive (elements), and back.
inline Stress6 flip_sign(const Stress6& s) { return {-s[0], -s[1], -s[2], -s[3], -s[4], -s[5]}; }

/// One integration point of a cell: shape values and their gradients (1/m) by node.
struct CellPoint { double weight = 0; std::array<double, 8> n{}; std::array<Vec3, 8> g{}; };
/// A cell ready for integration. `mean` holds the gradients averaged over the cell: used for the change of volume
/// (Hughes 1980, B-bar), they keep nearly incompressible rock from locking.
struct CellShape {
  std::size_t n = 0, points = 0;         ///< nodes, integration points
  double volume = 0;
  std::array<CellPoint, 8> point{};
  std::array<Vec3, 8> mean{};
};
CellShape cell_shape(const VolumeMesh& m, std::size_t cell);
/// Traction of a stress on a plane with unit normal n.
Vec3 traction(const Stress6& s, const Vec3& n);

/// Nodal forces (3 per node) that a stress per cell exerts: the integral of B^T sigma.
std::vector<double> internal_force(const VolumeMesh& m, const std::vector<Stress6>& cell_stress);
/// A stress known at every place: of the rock of one cell, at a point (tension positive, Pa).
using StressField = std::function<Stress6(std::size_t cell, const Vec3& x)>;
/// The same for a stress that varies inside the cells, at their integration points: exact for a linear change.
std::vector<double> internal_force(const VolumeMesh& m, const StressField& stress);
/// The mean of a field over every cell.
std::vector<Stress6> cell_means(const VolumeMesh& m, const StressField& stress);
/// A face on the outside of the mesh: corners in order (the last is -1 for a triangle), its cell, and the normal outward.
struct OuterFace { std::array<int, 4> node{-1, -1, -1, -1}; int cell = 0; Vec3 normal; };
std::vector<OuterFace> outer_faces(const VolumeMesh& m);  ///< without the fault walls
/// Nodal forces of a traction (Pa) on faces.
std::vector<double> surface_force(const VolumeMesh& m, const std::vector<OuterFace>& faces, const std::function<Vec3(const OuterFace&, const Vec3& x)>& traction);
/// Nodal forces that a uniform stress exerts through the fault walls, on both sides.
std::vector<double> wall_force(const VolumeMesh& m, const std::vector<Overlap>& ov, const Stress6& s);
/// Nodal forces that a field exerts through the fault walls: the mean of what it gives on the two sides.
std::vector<double> wall_force(const VolumeMesh& m, const std::vector<Overlap>& ov, const StressField& stress);

/// Mohr-Coulomb rock with a tensile cut-off and a separate dilation angle (equation 20).
struct MohrCoulomb { double young = 0, poisson = 0, ucs = 0, friction_angle = 0, dilation_angle = 0, tensile = 0; };
using Matrix6 = std::array<std::array<double, 6>, 6>;
/// Effective stress after a strain step (engineering shear strains), returned to the yield surface. Edges and tip, where
/// two or three stresses are equal, are met exactly. `tangent`: its change with the strain step. `yields`: whether it did.
Stress6 mohr_coulomb_step(const MohrCoulomb& r, const Stress6& stress, const Stress6& strain_step, Matrix6* tangent = nullptr, bool* yields = nullptr);
/// Largest principal stress less what the rock bears (above zero: beyond its strength), or tension beyond its limit (Pa).
double mohr_coulomb_excess(const MohrCoulomb& r, const Stress6& stress);

}  // namespace stratonix::fem
