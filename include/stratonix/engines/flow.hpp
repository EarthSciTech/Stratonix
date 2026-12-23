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
};
struct WellResult { std::vector<double> time, rate, bottom_hole; std::vector<bool> on_limit; double equivalent_radius = 0; };
struct Result {
  std::vector<double> pressure;                 ///< at the end, per node (Pa)
  std::vector<std::vector<double>> at_times;    ///< per output time
  std::vector<WellResult> wells;
  double injected = 0, stored = 0, outflow = 0; ///< m3
  double lowest = 0;                            ///< smallest pressure rise at any node after any step (Pa)
  double highest = 0;                           ///< largest one
  int steps = 0, iterations = 0;                ///< time steps; iterations of the linear solver in all of them
  int limited = 0;                              ///< time steps in which false undershoots were removed
  std::string solver;                           ///< what the linear solver used
  bool converged = false;
};
Result run(const Input& in);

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
