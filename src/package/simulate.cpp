// `stratonix simulate` (STX-TN-19).
#include "stratonix/package/simulate.hpp"

#include "stratonix/core/error.hpp"

namespace stratonix {

SimulateResult run_simulate(const desc::Description&, const std::filesystem::path&, const SimulateOptions&) {
  throw Error(ErrorCode::NotImplemented, "simulate: not implemented until part GM-5 (STX-TN-19)");
}

}  // namespace stratonix
