// Three-dimensional mechanics (STX-TN-19 sections 7 to 9).
#include "stratonix/engines/geomech.hpp"

#include "stratonix/core/error.hpp"

namespace stratonix::geomech {
namespace {
[[noreturn]] void todo(const char* f, const char* part) {
  throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part " + part + " (STX-TN-19)");
}
}  // namespace

Result solve(const Input&, State*) { todo("geomech::solve", "GM-6"); }
CoupledState coupled_step(const CoupledInput&, const CoupledState&, double, CoupledReport*) { todo("geomech::coupled_step", "GM-8"); }

}  // namespace stratonix::geomech
