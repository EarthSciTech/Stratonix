/// @file stressstate.hpp
/// @brief The stress before a pressure change, in balance with weight and boundaries (STX-TN-19
/// section 7.1), the supports of a block of rock, and a mesh with its sides moved outward.
#pragma once
#include <array>
#include <functional>
#include <vector>

#include "stratonix/engines/geomech.hpp"

namespace stratonix::geomech {

/// No movement across the upright sides; the base fixed, or held in the vertical only. A side that runs neither
/// north-south nor east-west is held in both horizontal directions.
std::vector<FixedDof> supports(const VolumeMesh& m, const std::vector<fem::OuterFace>& faces, bool base_vertical_only = false);

/// Across the layers, upward, in the wanted cells: from the bottom and top of prisms and hexahedra that lie in layers,
/// elsewhere from the nearest boundary between two units (vertical where there is none).
std::vector<Vec3> layering(const VolumeMesh& m, const std::vector<char>& wanted);

struct StartInput {
  const VolumeMesh* mesh = nullptr;
  const std::vector<Overlap>* overlaps = nullptr;
  std::vector<Elastic> rock;                ///< per cell
  std::vector<fem::Layered> layered;        ///< per cell, or empty
  std::vector<double> density;              ///< per cell (kg/m3)
  double gravity = 9.80665;
  fem::StressField field;                   ///< total stress to start from (tension positive, Pa)
  std::function<FaultPoint(int fault, const Vec3& x)> fault;
  LinearOptions linear;
  std::vector<char> equal_stress;           ///< per cell (may be empty): salt, which carries (nearly) equal stresses while the balance is found
  /// for gravity_and_strain only
  std::vector<double> biot, cell_pressure;  ///< per cell; pressure before the change (Pa)
  std::vector<std::pair<int, double>> fit;  ///< cells the horizontal stresses are fitted in, with weights
};
/// The balanced stress of a cell at a point is the field there plus `change`, which is constant over the cell.
struct Start {
  std::vector<fem::Stress6> change;         ///< per cell (tension positive, Pa)
  double before = 0;                        ///< largest force without balance at a node of the field, over the largest nodal weight
  double after = 0;                         ///< forces left without balance over the forces applied
  double moved = 0;                         ///< largest elastic movement that restored the balance (m)
  std::array<double, 3> strain{};           ///< gravity_and_strain: xx, yy, and the engineering shear xy (extension positive)
  int iterations = 0;
  bool converged = false;
  /// What every fault carries, by fault node (in the order of Result::faults): total normal stress (compression
  /// positive, Pa) and shear traction on the footwall by the hanging wall (Pa).
  struct Traction { double normal = 0; Vec3 shear; };
  std::vector<Traction> faults;
};
/// Equation 13. The top carries the field's vertical stress there (the sea, or rock left out), the sides its shear
/// traction. `state` keeps the equations for later calls of `solve` with the same rock and supports (not with salt).
Start balance(const StartInput& in, const std::vector<FixedDof>& fixed, State* state = nullptr);
/// The other method: weight without sideways strain, plus a uniform sideways strain that fits the horizontal
/// stresses of the field in the cells `fit`.
Start gravity_and_strain(const StartInput& in);

/// A fault as a band of weak cells: the cells that touch it on both sides get stiffnesses that give as much as a fault
/// with these springs (Pa/m) would. They cannot show slip.
void weaken_cells(const VolumeMesh& m, const std::vector<Overlap>& overlaps, int fault, double normal_stiffness, double shear_stiffness, std::vector<Elastic>& rock);

/// The mesh with the upright sides moved outward from the middle by `factor`, by rings of new cells behind the old
/// ones; the old cells keep their numbers. Empty when a fault reaches a side.
VolumeMesh move_sides_outward(const VolumeMesh& m, const std::vector<fem::OuterFace>& faces, double factor, int rings = 3);

/// The cells along a line, from its start to its end, with the first and last elevation in each.
struct CellSpan { int cell = -1; double top = 0, base = 0; };
std::vector<CellSpan> cells_along(const VolumeMesh& m, const std::vector<Vec3>& line, double step);

}  // namespace stratonix::geomech
