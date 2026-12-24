/// @file geomech.hpp
/// @brief Three-dimensional mechanics on the volume mesh (STX-TN-19 sections 7 to 9): the change
/// from a balanced start, faults that are bonded or frictional, and coupling with pressure.
/// Inside: tension positive. Fault results: compression positive.
#pragma once
#include <array>
#include <functional>
#include <memory>
#include <vector>

#include "stratonix/engines/fem.hpp"
#include "stratonix/engines/flow.hpp"

namespace stratonix::geomech {

struct Elastic { double young = 0, poisson = 0; };
struct FixedDof { int node = 0, direction = 0; double value = 0; };  ///< direction 0 x, 1 y, 2 z; m
/// Nodes that move together in one direction and carry one force (N), as under a rigid plate.
struct TiedDofs { std::vector<int> nodes; int direction = 2; double force = 0; };

/// A fault at one point. Bonded faults keep their two walls together with the stiffnesses.
struct FaultPoint {
  double normal_stiffness = 0, shear_stiffness = 0;  ///< Pa/m
  double friction = 0, cohesion = 0;                 ///< Pa
  double tensile = 0;                                ///< effective tension it bears before it opens (Pa), at most cohesion / friction; once open, both are gone
  double dilation = 0;                               ///< rad: opens by its tangent times the slip
  double friction_after = 0, weakening_slip = 0;     ///< friction falls evenly to this value over this slip (m; 0: it stays)
  bool bonded = true;
  double normal0 = 0;       ///< effective normal stress at the start (compression positive, Pa)
  Vec3 shear0;              ///< shear traction at the start, on the footwall by the hanging wall (Pa)
  double pressure0 = 0, pressure = 0;  ///< in the fault: at the start and now (Pa)
};

struct Input {
  const VolumeMesh* mesh = nullptr;
  const std::vector<Overlap>* overlaps = nullptr;
  std::vector<Elastic> rock;                ///< per cell
  std::vector<double> biot;                 ///< per cell (empty: no pressure load)
  std::vector<double> pressure_change;      ///< per node (Pa), or empty
  std::vector<double> cell_pressure_change; ///< per cell (Pa), instead of per node
  std::vector<double> expansion, temperature_change;  ///< per cell: 1/K, K (empty: none)
  std::vector<double> density;              ///< per cell (kg/m3): adds gravity when given
  double gravity = 9.81;
  std::vector<double> force;                ///< 3 per node (N): change of the outside loads (empty: none)
  std::vector<FixedDof> fixed;
  std::vector<TiedDofs> tied;
  std::function<FaultPoint(int fault, const Vec3& x)> fault;  ///< faults of the mesh (needed with overlaps)
  std::vector<FaultPoint> fault_nodes;      ///< the same for every fault node, in the order of Result::faults; goes before `fault`, but for the stiffnesses
  /// Extra traction through the walls, on the footwall by the hanging wall (tension positive, Pa); may be empty.
  std::function<Vec3(int fault, const Vec3& x, const Vec3& normal)> wall_traction;
  double newton_tolerance = 1e-9;           ///< forces left without balance over the forces acting
  int newton_iterations = 40;
  LinearOptions linear;
};
enum class FaultStatus { Stick, Slip, Open };
struct FaultNodeResult {
  int fault = 0;
  Vec3 x;
  double area = 0;                       ///< m2
  double normal = 0, shear = 0;          ///< effective normal stress and size of the shear traction (Pa)
  double strength = kNaN;                ///< shear stress the fault can bear now (Pa; frictional faults)
  Vec3 slip;                             ///< of the hanging wall against the footwall (m)
  double opening = 0;                    ///< m
  FaultStatus status = FaultStatus::Stick;
  Vec3 traction, plane;                  ///< shear traction on the footwall by the hanging wall (Pa); unit normal from footwall to hanging wall
};
struct System;
/// Carried from one load step to the next. While `system` is kept, only loads, pressures and the distances of given
/// movements may change between the calls: the mesh and the stiffnesses stay as they were in the first one.
/// Per fault node: the slip so far, the opening it caused, and whether the fault has opened there.
struct State {
  std::vector<double> displacement;
  std::vector<Vec3> slip;
  std::vector<double> dilated;
  std::vector<char> opened;
  std::vector<double> unknown;           ///< where the next step starts from
  std::shared_ptr<const System> system;
};
struct Result {
  std::vector<double> displacement;      ///< 3 per node (m)
  std::vector<fem::Stress6> stress;      ///< change of total stress, cell averages (tension positive, Pa)
  std::vector<fem::Stress6> strain;      ///< cell averages, extension positive; the last three are engineering shear strains
  std::vector<double> reaction;          ///< 3 per node (N): force of the supports on the rock
  std::vector<FaultNodeResult> faults;
  int newton_iterations = 0, linear_iterations = 0;
  double residual = 0;                   ///< forces left without balance over the forces applied
  bool converged = false;
};
Result solve(const Input& in, State* state = nullptr);

/// Two-way coupling (section 9.1): one implicit step of pressure and mechanics together.
struct CoupledInput {
  Input mechanics;                       ///< pressure loads come from the coupling
  flow::Input flow;                      ///< storage is 1/M of equation 17
  bool monolithic = false;               ///< true: one system; false: fixed-stress iterations
  std::vector<double> relaxation;        ///< per cell, 1/Pa: alpha^2/K of equation 18 (empty: this value)
  double stabilisation = 0;              ///< s of equation 19
  double tolerance = 1e-8;
  int max_iterations = 200;
};
struct CoupledState { std::vector<double> displacement, pressure; };
struct CoupledReport { int iterations = 0; bool converged = false; };
CoupledState coupled_step(const CoupledInput& in, const CoupledState& s, double dt, CoupledReport* report = nullptr);

}  // namespace stratonix::geomech
