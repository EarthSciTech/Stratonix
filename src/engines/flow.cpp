// Finite-element pressure solver (STX-TN-19 section 6).
#include "stratonix/engines/flow.hpp"

#include "stratonix/core/error.hpp"

namespace stratonix::flow {
namespace {
[[noreturn]] void todo(const char* f, const char* part) {
  throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part " + part + " (STX-TN-19)");
}
}  // namespace

Result run(const Input&) { todo("flow::run", "GM-5"); }
double equivalent_radius(const Input&, std::size_t) { todo("flow::equivalent_radius", "GM-5"); }
TwoPhaseResult run_two_phase(const TwoPhaseInput&) { todo("flow::run_two_phase", "GM-9"); }

}  // namespace stratonix::flow
