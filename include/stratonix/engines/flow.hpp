/// @file flow.hpp
/// @brief Finite-element pressure solver (STX-TN-19 section 6): the pressure rise above the
/// initial state, wells with rate and pressure control, and flow across faults.
#pragma once
#include <array>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "stratonix/core/sparse.hpp"
#include "stratonix/core/volume_mesh.hpp"

namespace stratonix::flow {

struct WellPeriod { double from = 0, rate = 0, max_pressure = 0; };  ///< s; m3/s at reservoir conditions; Pa above the initial pressure (0: no limit)
struct Well {
  std::string name;
  std::vector<int> nodes;
  std::vector<double> share;     ///< share of the rate per node (sum 1): permeability times height
  double radius = 0, skin = 0;   ///< m (0: no bottom-hole pressure)
  std::vector<WellPeriod> schedule;
};
struct FaultRock { double permeability = 0, thickness = 0, along = 0; };  ///< m2, m; equation 10. `along`: permeability along the fault (m2; 0: no flow along it)

/// Two-way coupling (STX-TN-19 section 9.1): how the rock answers to pressure within a time step. The step is solved
/// again and again with the pores opened by the last pressure, plus `relaxation` times the change (equation 18).
struct Exchange {
  std::vector<double> relaxation;  ///< per node, m3/Pa
  std::function<void(double time_step)> begin;  ///< a time step of this length (s) starts from the state accepted last; may be empty
  /// Volume the pores have opened since the start of the step, for a pressure at its end (m3 per node); empty: no answer found.
  std::function<std::vector<double>(const std::vector<double>& pressure)> opened;
  /// The step ends with the pressure `opened` was asked for last; `warmer`: change of temperature then (empty without heat).
  std::function<void(double time, const std::vector<double>& warmer)> accept;
  double tolerance = 1e-4;         ///< largest change of a pressure between two solutions over the largest pressure change; what is left of the volume goes into the next step
  int max_iterations = 60;
};
/// Heat that moves with the fluid and through the rock (section 9.3). The temperature before injection is steady; the
/// change is solved, from the flow at the end of every time step. Pressure does not depend on temperature.
struct Heat {
  std::vector<double> capacity;      ///< per cell, rock with its fluid, J/(m3 K)
  std::vector<double> conductivity;  ///< per cell, W/(m K)
  double fluid_capacity = 0;         ///< J/(m3 K)
  std::vector<double> initial;       ///< per node, degC
  std::vector<double> injected;      ///< per well: temperature of the fluid that enters the rock, degC
};
struct Input {
  const VolumeMesh* mesh = nullptr;
  const std::vector<Overlap>* overlaps = nullptr;  ///< joins the fault walls; null when there are none
  std::vector<std::array<double, 3>> permeability; ///< per cell, m2: x, y, z
  std::vector<double> storage;                     ///< per cell, 1/Pa: S of equation 6
  double viscosity = 0;                            ///< Pa s
  std::vector<FaultRock> faults;                   ///< per fault of the mesh
  std::function<FaultRock(int, const Vec3&)> fault_rock;  ///< when set, by position on the fault instead
  std::vector<std::pair<int, double>> fixed;       ///< node, pressure rise (Pa)
  std::vector<Well> wells;
  std::vector<double> initial;                     ///< pressure rise per node at the start (empty: zero)
  double end = 0;                                  ///< s; zero: the steady state
  double first_step = 0, growth = 1, longest_step = 0;  ///< s; steps restart after every change of a schedule
  std::vector<double> output_times;
  LinearOptions linear;
  bool limit = true;                               ///< false undershoots are removed (without two-way coupling)
  std::vector<int> restrained;                     ///< nodes whose false couplings are taken out in every step (Result::restrained of a run without two-way coupling)
  const Heat* heat = nullptr;
  const Exchange* exchange = nullptr;              ///< two-way coupling; `storage` is then 1/M of equation 17
};
struct WellResult { std::vector<double> time, rate, bottom_hole; std::vector<bool> on_limit; double equivalent_radius = 0; };
struct Result {
  std::vector<double> pressure;                 ///< at the end, per node (Pa)
  std::vector<std::vector<double>> at_times;    ///< per output time
  std::vector<std::vector<double>> warmer;      ///< change of temperature per output time and node (K; with heat only)
  double coldest = 0, warmest = 0;              ///< changes of temperature at any time (K)
  std::vector<WellResult> wells;
  double injected = 0, stored = 0, outflow = 0; ///< m3
  double lowest = 0;                            ///< smallest pressure rise at any node after any step (Pa)
  double highest = 0;                           ///< largest one
  int steps = 0, iterations = 0;                ///< time steps; iterations of the linear solver in all of them
  int limited = 0;                              ///< time steps in which false undershoots were removed (not with two-way coupling, where pressures fall truly)
  std::vector<int> restrained;                  ///< nodes of fault walls where that was needed
  int exchanges = 0, most_exchanges = 0;        ///< solutions of the rock, in all and in one step
  std::string solver;                           ///< what the linear solver used
  bool converged = false;
};
Result run(const Input& in);

/// The pressure equation without time and wells: conductance with the rows and columns of fixed nodes taken out, storage
/// on the diagonal.
struct Equation {
  CsrMatrix ties;                  ///< conductance over squared distance between nodes, for the multigrid
  CsrMatrix H;
  std::vector<double> storage;     ///< per node, m3/Pa
  std::vector<double> load;        ///< from the fixed values
  std::vector<char> fixed;
  std::vector<double> value;       ///< of fixed nodes
  std::vector<std::vector<std::pair<int, double>>> row;  ///< full rows of the fixed nodes, for the outflow
  std::vector<std::size_t> diagonal;
};
Equation equation(const Input& in);

/// Equivalent radius of a well's nodes in this mesh, by a local solve (m).
double equivalent_radius(const Input& in, std::size_t well);

/// Two incompressible fluids (step 5.4, first form): node-centred control volumes, upstream mobility.
struct Corey { double residual_water = 0, residual_gas = 0, exponent_water = 1, exponent_gas = 1, end_gas = 1; };
struct TwoPhaseInput {
  const VolumeMesh* mesh = nullptr;
  std::vector<std::array<double, 3>> permeability;
  std::vector<double> porosity;                 ///< per cell
  std::vector<Corey> curves;                    ///< per unit
  double viscosity_water = 0, viscosity_gas = 0, density_water = 0, density_gas = 0, gravity = 0;
  std::vector<std::pair<int, double>> gas_injection;  ///< node, m3/s
  std::vector<std::pair<int, double>> fixed;          ///< node, pressure
  double end = 0;
};
struct TwoPhaseResult { std::vector<double> pressure, gas_saturation; double injected = 0, in_place = 0, produced = 0; };
TwoPhaseResult run_two_phase(const TwoPhaseInput& in);

}  // namespace stratonix::flow
