// Finite elements shared by pressure and mechanics (STX-TN-19 sections 6.1 and 7).
#include "stratonix/engines/fem.hpp"

#include "stratonix/core/error.hpp"

namespace stratonix::fem {
namespace {
[[noreturn]] void todo(const char* f, const char* part) {
  throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part " + part + " (STX-TN-19)");
}
}  // namespace

std::vector<double> internal_force(const VolumeMesh&, const std::vector<Stress6>&) { todo("internal_force", "GM-6"); }
std::vector<double> wall_force(const VolumeMesh&, const std::vector<Overlap>&, const Stress6&) { todo("wall_force", "GM-6"); }
Stress6 mohr_coulomb_step(const MohrCoulomb&, const Stress6&, const Stress6&) { todo("mohr_coulomb_step", "GM-9"); }

}  // namespace stratonix::fem
