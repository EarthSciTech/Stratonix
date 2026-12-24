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
#include "stratonix/engines/rocklaw.hpp"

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

/// Rock that does more than stretch (section 9.2). Cells whose friction angle and UCS are both zero, and that neither
/// compact nor creep, stay elastic. A cell has one of the three laws.
struct Plasticity {
  std::vector<fem::MohrCoulomb> strength;   ///< per cell; Young's modulus and Poisson's ratio come from `rock`
  /// Total stress plus pressure before the change (tension positive, Pa). Strength depends on that sum (Terzaghi), also
  /// where Biot's coefficient is below 1.
  fem::StressField before;
  std::vector<fem::Softening> softening;    ///< per cell, or empty: strength that falls with plastic strain (strain 0: it does not)
  std::vector<fem::CamClay> compacting;     ///< per cell, or empty
  std::vector<fem::Creep> creep;            ///< per cell, or empty; needs Input::time_step
};
struct Input {
  const VolumeMesh* mesh = nullptr;
  const std::vector<Overlap>* overlaps = nullptr;
  std::vector<Elastic> rock;                ///< per cell
  std::vector<fem::Layered> layered;        ///< per cell, or empty: stiffness across the layers; `rock` then holds along them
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
  const Plasticity* plastic = nullptr;
  double time_step = 0;                     ///< s since the state given: for rock that creeps
  double newton_tolerance = 1e-9;           ///< forces left without balance over the forces acting
  int newton_iterations = 40;
  bool brief = false;                       ///< no stress, strain and reactions: within two-way coupling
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
inline void keep(Archive& a, FaultNodeResult& f) { keep_all(a, f.fault, f.x, f.area, f.normal, f.shear, f.strength, f.slip, f.opening, f.status, f.traction, f.plane); }
struct System;
/// Carried from one load step to the next. While `system` is kept, only loads, pressures and the distances of given
/// movements may change between the calls: the mesh and the stiffnesses stay as they were in the first one.
/// Per fault node: the slip so far, the opening it caused, and whether the fault has opened there.
struct State {
  std::vector<double> displacement;
  std::vector<Vec3> slip;
  std::vector<double> dilated;
  std::vector<char> opened;
  /// Plastic rock, by integration point (8 per cell): effective stress and plastic shear strain so far.
  std::vector<fem::Stress6> stress;
  std::vector<double> plastic_strain;
  std::vector<double> yield_pressure;    ///< compacting rock, by integration point
  std::vector<double> unknown;           ///< where the next step starts from
  std::shared_ptr<const System> system;
};
inline void keep(Archive& a, State& s) {  // without the system, which follows from the input
  keep_all(a, s.displacement, s.slip, s.dilated, s.opened, s.stress, s.plastic_strain, s.yield_pressure, s.unknown);
}
struct Result {
  std::vector<double> displacement;      ///< 3 per node (m)
  std::vector<fem::Stress6> stress;      ///< change of total stress, cell averages (tension positive, Pa)
  std::vector<fem::Stress6> strain;      ///< cell averages, extension positive; the last three are engineering shear strains
  std::vector<double> plastic_strain;    ///< equivalent plastic shear strain so far, cell averages (plastic rock only)
  std::vector<char> yields;              ///< per cell: at its strength, or compacting, now (plastic rock only)
  std::vector<double> compaction;        ///< plastic loss of volume so far, cell averages (compacting rock only)
  std::vector<double> reaction;          ///< 3 per node (N): force of the supports on the rock
  std::vector<FaultNodeResult> faults;
  std::vector<double> opened;            ///< per node (m3): as opened_pores, when Biot's coefficient is given
  int newton_iterations = 0, linear_iterations = 0;
  double residual = 0;                   ///< forces left without balance over the forces applied
  bool converged = false;
};
inline void keep(Archive& a, Result& r) {
  keep_all(a, r.displacement, r.stress, r.strain, r.plastic_strain, r.yields, r.compaction, r.reaction, r.faults, r.opened, r.newton_iterations, r.linear_iterations, r.residual, r.converged);
}
/// Shortest time (s) in which creep takes a share of about 1 / exponent off the shear stress of some cell, if its strain
/// were held; 1e300 without creep. `state` empty: at the start.
double creep_time(const Input& in, const State& state);
Result solve(const Input& in, State* state = nullptr);

/// The parts of two-way coupling (section 9.1), per node. Volume that the pores open where the rock is strained (m3):
/// Biot's coefficient times the change of volume of every cell, shared by its shape functions.
std::vector<double> opened_pores(const VolumeMesh& m, const std::vector<double>& biot, const std::vector<double>& displacement);
/// A value per cell times the volume that belongs to each node.
std::vector<double> to_nodes(const VolumeMesh& m, const std::vector<double>& per_cell);
/// Equation 19: damps false pressure oscillations in rock that hardly drains (White and Borja 2008).
CsrMatrix stabilisation(const VolumeMesh& m, const std::vector<Elastic>& rock, double s);

/// One implicit step of pressure and mechanics together.
struct CoupledInput {
  Input mechanics;                       ///< pressure loads come from the coupling
  flow::Input flow;                      ///< storage is 1/M of equation 17
  bool monolithic = false;               ///< true: solved as one system; false: fixed-stress iterations, one after the other
  std::vector<double> relaxation;        ///< per cell, 1/Pa: alpha^2/K of equation 18 (empty: this value)
  double stabilisation = 0;              ///< s of equation 19
  double tolerance = 1e-8;
  int max_iterations = 200;
};
struct CoupledState { std::vector<double> displacement, pressure; State mechanics; };
struct CoupledReport { int iterations = 0; bool converged = false; };
CoupledState coupled_step(const CoupledInput& in, const CoupledState& s, double dt, CoupledReport* report = nullptr);

}  // namespace stratonix::geomech
