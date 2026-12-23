/// @file simulate.hpp
/// @brief `stratonix simulate` (STX-TN-19): mesh, properties, schedule, coupling, restart and outputs.
#pragma once
#include <filesystem>
#include <string>

#include "stratonix/desc/description.hpp"

namespace stratonix {

struct SimulateOptions {
  std::filesystem::path restart;  ///< folder of an earlier run to continue (empty: from the start)
  bool figures = true;
  unsigned threads = 0;           ///< 0: all cores
};
struct SimulateResult { bool converged = false; std::string report; };
/// Run the description's `simulate` block into a new or empty folder.
SimulateResult run_simulate(const desc::Description& d, const std::filesystem::path& out, const SimulateOptions& o = {});

}  // namespace stratonix
