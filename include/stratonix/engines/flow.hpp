/// @file flow.hpp
/// @brief Finite-element pressure solver (STX-TN-19 section 6): the pressure rise above the
/// initial state, wells with rate and pressure control, and flow across faults.
#pragma once
#include <array>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "stratonix/core/archive.hpp"
#include "stratonix/core/sparse.hpp"
#include "stratonix/core/volume_mesh.hpp"
#include "stratonix/engines/fluidprops.hpp"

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
/// A run that can be stopped and go on (STX-TN-20 section 10): its whole state at every output time. From there on it takes the same steps,
/// to the last digit, whether it goes on or starts again from the bytes; later output times and schedules may then differ.
struct Checkpoint {
  std::string from;                                     ///< the bytes of an earlier run (empty: from the start)
  std::function<void(double time, const std::string& bytes)> save;
  std::function<void(Archive&)> with;                   ///< what the other side of an Exchange has to remember; may be empty
};
/// Heat that moves with the fluid and through the rock (section 9.3). The temperature before injection is steady; the
/// change is solved, from the flow at the end of every time step. Pressure does not depend on temperature.
struct Heat {
  std::vector<double> capacity;      ///< per cell, rock with its fluid, J/(m3 K)
  std::vector<double> conductivity;  ///< per cell, W/(m K)
  double fluid_capacity = 0;         ///< J/(m3 K)
  std::vector<double> initial;       ///< per node, degC
  std::vector<double> injected;      ///< per well: temperature of the fluid that enters the rock, degC
  double gas_capacity = 0;           ///< J/(kg K): of CO2 (two fluids only)
};
struct Input {
  const VolumeMesh* mesh = nullptr;
  const std::vector<Overlap>* overlaps = nullptr;  ///< joins the fault walls; null when there are none
  std::vector<std::array<double, 3>> permeability; ///< per cell, m2: x, y, z
  std::vector<Vec3> across;                        ///< per cell, or empty: across the layers; permeability is then along (x) and across (z) them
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
  bool at_corners = false;                         ///< conductances taken at the corners of the cells alone, as for two fluids: joins nodes along edges only
  const Heat* heat = nullptr;
  const Exchange* exchange = nullptr;              ///< two-way coupling; `storage` is then 1/M of equation 17
  const Checkpoint* checkpoint = nullptr;
};
struct WellResult { std::vector<double> time, rate, bottom_hole; std::vector<bool> on_limit; double equivalent_radius = 0; };
inline void keep(Archive& a, WellResult& w) { keep_all(a, w.time, w.rate, w.bottom_hole, w.on_limit, w.equivalent_radius); }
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
inline void keep(Archive& a, Result& r) {
  keep_all(a, r.pressure, r.at_times, r.warmer, r.coldest, r.warmest, r.wells, r.injected, r.stored, r.outflow, r.lowest, r.highest, r.steps, r.iterations, r.limited, r.restrained, r.exchanges, r.most_exchanges, r.solver, r.converged);
}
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
/// Carries heat through the rock and with whatever flows, one time step after the other (implicit).
class HeatCarrier {
 public:
  /// Takes mesh, overlaps, faults and heat from `in`. fixed: per node, 1 where the temperature stays.
  HeatCarrier(const Input& in, std::vector<char> fixed);
  /// Capacity of what flows (W/K): into the row's node from the column's; into a node from wells; and that times its
  /// temperature less the one of the node before the change (W).
  struct Flow { Triplets inflow; std::vector<double> well, source; };
  bool step(const Flow& f, double dt);
  std::vector<double> warmer;        ///< per node: change of temperature so far (K)
  double coldest = 0, warmest = 0;   ///< at any time

 private:
  Equation conduction_;
  std::vector<double> initial_;
  std::vector<char> fixed_;
};

/// Equivalent radius of a well's nodes in this mesh, by a local solve (m).
double equivalent_radius(const Input& in, std::size_t well);

/// Conductance (m3) between two nodes through one kind of rock, or across or along a fault: flow from a to b is
/// value / viscosity times the fall of the potential. `rock`: as given for the cell, or -1 - fault.
struct Link { int a = 0, b = 0, rock = 0; double value = 0; bool through = false; };  ///< through: across a fault
std::vector<Link> links(const Input& in, const std::vector<int>& rock_of_cell);
/// Conductance between the bore hole and every node of a well (m3, to be divided by the viscosity); empty without a radius.
std::vector<double> well_index(const Input& in, std::size_t well, double* equivalent_radius = nullptr);

/// Relative permeability and capillary pressure of one rock (step 5.4). Corey curves: water ((1 - S - residual_water) /
/// (1 - residual_water))^exponent_water, CO2 end_gas (S / (1 - residual_water))^exponent_gas while S grows. When it falls,
/// CO2 is trapped after Land (1968); residual_gas is the most that stays. Capillary pressure: none, Brooks-Corey
/// (entry_pressure, pore_index), or van Genuchten (entry_pressure is 1 / alpha, van_genuchten is m); or all from a table.
struct Corey {
  double residual_water = 0, residual_gas = 0, exponent_water = 1, exponent_gas = 1, end_gas = 1;
  double entry_pressure = 0, pore_index = 0, van_genuchten = 0;  ///< Pa, -, -
  std::vector<double> gas, water_permeability, gas_permeability, capillary;  ///< table by CO2 saturation, from 0; Pa
};
/// Density and viscosity: one entry with a compressibility, or a table by pressure.
struct Fluid { std::vector<double> pressure, density, viscosity; double compressibility = 0; };  ///< Pa, kg/m3, Pa s, 1/Pa
/// Gases by their composition, with the properties of fluidprops.hpp, and gas that dissolves in the brine (STX-TN-20 section 5).
struct GasMix {
  std::vector<double> temperature;              ///< per node, K; steady
  double molality = 0;                          ///< mol of NaCl per kg of water
  bool dissolves = true;
  std::vector<fluidprops::Amounts> injected;    ///< per well: mole fractions
  fluidprops::Amounts initial{};                ///< mole fractions of the gas there at the start (none: that of the first well)
  std::vector<double> initial_dissolved;        ///< per node without gas at the start: share of what the brine could hold (empty: none)
  std::vector<double> diffusion;                ///< per cell, m2/s: of dissolved gas through the brine of the rock, porosity included (empty: none)
};
/// CO2 and brine as separate fluids (section 9.4): node-centred control volumes, upstream mobility, all unknowns together.
struct TwoPhaseInput {
  const VolumeMesh* mesh = nullptr;
  const std::vector<Overlap>* overlaps = nullptr;
  std::vector<std::array<double, 3>> permeability;
  std::vector<Vec3> across;                     ///< as Input::across
  std::vector<double> porosity;                 ///< per cell
  std::vector<double> storage;                  ///< per cell, 1/Pa: growth of the pores with pressure, without the fluids (empty: none)
  std::vector<int> rock;                        ///< per cell: its curves (empty: the first)
  std::vector<Corey> curves;                    ///< per rock
  std::function<FaultRock(int, const Vec3&)> fault_rock;
  std::vector<Corey> fault_curves;              ///< per fault: its rock has an entry pressure of its own
  double viscosity_water = 0, viscosity_gas = 0, density_water = 0, density_gas = 0;  ///< constants, where `water` and `gas` are empty
  Fluid water, gas;
  double gravity = 0;
  std::vector<double> initial;                  ///< brine pressure per node (Pa; empty: 0). It is taken as steady while there is brine alone
  std::vector<double> initial_gas;              ///< CO2 saturation per node (empty: none)
  std::vector<std::pair<int, double>> gas_injection;  ///< node, m3/s of CO2 at the start
  std::vector<Well> wells;                      ///< rate above 0: kg/s of CO2; below 0: m3/s taken out, of what flows there; max_pressure above the initial one
  std::vector<std::pair<int, double>> fixed;    ///< node, brine pressure: outside there is as much of the model's first state as it takes
  double end = 0, first_step = 0, longest_step = 0;  ///< s; first_step 0: end / 1000
  std::vector<double> steps;                    ///< the ends of the steps, to repeat those of another run (empty: chosen)
  double change = 0.2;                          ///< steps are chosen so that no saturation changes much more than this
  std::vector<double> output_times;
  const Exchange* exchange = nullptr;           ///< two-way coupling, by the change of the pressure that the pores feel
  std::vector<double> opens;                    ///< per cell, 1/Pa: how the volume the rock opens at a node is divided between the rocks there (empty: by their pores)
  const Heat* heat = nullptr;
  const Checkpoint* checkpoint = nullptr;
  const GasMix* mix = nullptr;                  ///< then `water`, `gas`, the densities and viscosities above are not used, and rates above 0 are kg/s of the well's gas
};
/// The state at one time. Saturations of a node hold in the rock there with the lowest entry pressure.
struct TwoPhaseState {
  double time = 0;
  std::vector<double> water_pressure, gas_pressure, gas_saturation;  ///< per node
  std::vector<double> change;                   ///< per node: change of the mean pressure in the pores, by saturation (Pa)
  std::vector<double> warmer;                   ///< per node: change of temperature (K; with heat only)
  std::vector<double> cell_gas, cell_free, cell_trapped;  ///< per cell: saturation; kg that can move, and that is trapped
  double injected = 0, in_place = 0, trapped = 0, outflow = 0, produced = 0;  ///< kg of CO2 so far
  std::vector<double> through_fault;            ///< kg of CO2 so far, from footwall to hanging wall
  // with a GasMix; in_place then includes what is dissolved
  double dissolved = 0;                         ///< kg
  std::vector<double> cell_dissolved;           ///< per cell, kg
  std::vector<double> dissolved_share;          ///< per node: gas in the brine over what it could hold
  std::vector<fluidprops::Amounts> composition; ///< per node: mole fractions of the gas, or of the gas that would leave the brine first
  struct Part { double injected = 0, free = 0, trapped = 0, dissolved = 0, outflow = 0, produced = 0; };  ///< kg
  std::array<Part, fluidprops::kGases> part{};  ///< per gas
};
inline void keep(Archive& a, TwoPhaseState::Part& p) { keep_all(a, p.injected, p.free, p.trapped, p.dissolved, p.outflow, p.produced); }
inline void keep(Archive& a, TwoPhaseState& s) {
  keep_all(a, s.time, s.water_pressure, s.gas_pressure, s.gas_saturation, s.change, s.warmer, s.cell_gas, s.cell_free, s.cell_trapped, s.injected, s.in_place, s.trapped, s.outflow, s.produced, s.through_fault,
           s.dissolved, s.cell_dissolved, s.dissolved_share, s.composition, s.part);
}
struct TwoPhaseResult {
  std::vector<double> pressure, gas_saturation; ///< at the end: of the brine; per node
  double injected = 0, in_place = 0, produced = 0;  ///< m3 of CO2 at the density of the start; produced: wells and outflow
  std::vector<TwoPhaseState> at_times;
  std::vector<double> step_ends;                ///< s
  std::vector<WellResult> wells;                ///< rate as given
  double backward = 0;                          ///< share of the conductances that is negative, which poor cells cause; they are left out where there is CO2
  double balance_gas = 0, balance_water = 0;    ///< kg without account over kg that moved
  double balance_parts = 0;                     ///< the same for the worst single gas of a mixture
  int beyond = 0;                               ///< nodes with gas at a pressure or temperature beyond the range of the equations
  int compositions = 0;                         ///< solutions for the composition
  double coldest = 0, warmest = 0;              ///< changes of temperature at any time (K)
  int steps = 0, repeated = 0, newton_iterations = 0, linear_iterations = 0;
  int exchanges = 0, most_exchanges = 0;        ///< solutions of the rock, in all and in one step
  bool converged = false;
};
inline void keep(Archive& a, TwoPhaseResult& r) {
  keep_all(a, r.pressure, r.gas_saturation, r.injected, r.in_place, r.produced, r.at_times, r.step_ends, r.wells, r.backward, r.balance_gas, r.balance_water, r.balance_parts, r.beyond, r.compositions, r.coldest, r.warmest,
           r.steps, r.repeated, r.newton_iterations, r.linear_iterations, r.exchanges, r.most_exchanges, r.converged);
}
TwoPhaseResult run_two_phase(const TwoPhaseInput& in);
/// CO2 saturation of a rock at a capillary pressure (Pa).
double gas_saturation(const Corey& curves, double capillary_pressure);
/// Density (kg/m3) at a pressure (Pa).
double density(const Fluid& f, double pressure);

}  // namespace stratonix::flow
