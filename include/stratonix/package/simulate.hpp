/// @file simulate.hpp
/// @brief `stratonix simulate` (STX-TN-19): mesh, properties, schedule, coupling, restart and outputs.
#pragma once
#include <filesystem>
#include <string>

#include "stratonix/checks/checks.hpp"
#include "stratonix/desc/description.hpp"

namespace stratonix {

struct SimulateOptions {
  std::filesystem::path restart;  ///< folder of an earlier run to continue (empty: from the start)
  bool figures = true;
  unsigned threads = 0;           ///< 0: all cores
};
/// One fault at one output time with one kind of side; pressures and margins in Pa, NaN when not available.
struct FaultPressure {
  std::string sides, fault;                      ///< open | closed
  double time = 0;                               ///< s
  double highest[2] = {kNaN, kNaN};              ///< largest pressure rise on the footwall and on the hanging wall
  double jump = kNaN;                            ///< largest difference between the walls
  double margin = kNaN, margin_held = kNaN;      ///< smallest change left to slip or opening: along the stress path of equation 11, and with total stress held
  double margin_buoyancy = kNaN;                 ///< the smaller of the two with the CO2 column of equation 12 added (assumed)
  Vec3 where;                                    ///< place of the smallest margin
};
struct SimulateResult {
  bool converged = false;
  std::string report;                            ///< simulate_report.txt
  CheckReport checks;                            ///< C46 to C51 and C55
  std::vector<FaultPressure> faults;
};
/// Run the description's `simulate` block into a new or empty folder: with open and with closed sides.
SimulateResult run_simulate(const desc::Description& d, const std::filesystem::path& out, const SimulateOptions& o = {});

}  // namespace stratonix
