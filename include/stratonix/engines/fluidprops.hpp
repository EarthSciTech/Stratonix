/// @file fluidprops.hpp
/// @brief Properties of gases, their mixtures and brine, and how the gases dissolve in it (STX-TN-20). Every function is
/// built on a published equation; the sources and how well each agrees with measurements are in the note.
#pragma once
#include <array>
#include <string>
#include <vector>

namespace stratonix::fluidprops {

enum Gas { kCarbonDioxide, kMethane, kHydrogen, kHelium };
inline constexpr int kGases = 4;
using Amounts = std::array<double, kGases>;  ///< one number per gas

const char* name(int gas);        ///< co2, methane, hydrogen, helium
int gas_named(const std::string& name);  ///< -1 when there is none
double molar_mass(int gas);       ///< kg/mol
double molar_mass(const Amounts& mole_fractions);

/// Where the equations hold: 0 to 150 degC, 0.01 to 70 MPa, 0 to 6 mol of NaCl per kg of water. Beyond that every function throws.
struct Range { double coldest = 273.15, warmest = 423.15, lowest = 1e4, highest = 70e6, saltiest = 6; };
inline constexpr Range kRange;

/// A gas mixture without water (GERG-2008: Kunz and Wagner 2012). Where a liquid and a gas are possible, the stable one.
struct GasState {
  double density = 0;             ///< kg/m3
  double molar_volume = 0;        ///< m3/mol
  double compressibility = 0;     ///< 1/Pa
  double viscosity = 0;           ///< Pa s
  double heat_capacity = 0;       ///< J/(kg K), at constant pressure
  double enthalpy = 0;            ///< J/kg, from the ideal gas at 25 degC
  Amounts log_fugacity{};         ///< logarithm of the fugacity coefficient, per gas
  double log_fugacity_water = 0;  ///< of a trace of water in it
};
GasState gas(const Amounts& mole_fractions, double pressure, double kelvin);
/// A state with its slopes by pressure, for a solver. `volume`: molar volume of a state nearby (0: none); the new one is left there.
struct GasSlopes { GasState at; double density = 0, viscosity = 0; Amounts log_fugacity{}; };
GasSlopes gas_slopes(const Amounts& mole_fractions, double pressure, double kelvin, double& volume);

struct BrineState {
  double density = 0;             ///< kg/m3
  double compressibility = 0;     ///< 1/Pa
  double viscosity = 0;           ///< Pa s
  double heat_capacity = 0;       ///< J/(kg K)
  double enthalpy = 0;            ///< J/kg, from water at its triple point
};
/// Water with NaCl (mol per kg of water), without dissolved gas.
BrineState brine(double pressure, double kelvin, double molality);
/// Pressure of water vapour over brine (Pa).
double vapour_pressure(double kelvin, double molality);
/// kg of NaCl per kg of brine, and back.
double salt_fraction(double molality);
double salt_molality(double fraction);

/// Volume that a dissolved gas takes in brine (m3/mol).
double dissolved_volume(int gas, double kelvin);
/// Density of brine that holds gases (mol of each per kg of water).
double density_with_gas(double brine_density, double molality, const Amounts& dissolved, double kelvin);

/// Balance between a gas mixture and brine at one pressure and temperature.
struct Balance {
  Amounts dissolved{};            ///< mol of every gas per kg of water, when the brine can take no more
  double water = 0;               ///< mole fraction of water in the gas
};
/// mole_fractions: of the gas without its water.
Balance dissolve(const Amounts& mole_fractions, double pressure, double kelvin, double molality);
/// As above, for a gas whose state is known.
Balance dissolve(const Amounts& mole_fractions, const GasState& state, double pressure, double kelvin, double molality);
/// Fugacity of a gas over its amount in brine (Pa kg/mol).
double henry(int gas, double pressure, double kelvin, double molality);

}  // namespace stratonix::fluidprops
