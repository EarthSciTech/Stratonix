// Fault stability with a stress path (STX-TN-19 section 4).
#include "stratonix/engines/stability.hpp"

#include "stratonix/core/error.hpp"

namespace stratonix::stability {
namespace {
[[noreturn]] void todo(const char* f) { throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part GM-1 (STX-TN-19)"); }
}  // namespace

Vec3 plane_normal(double, double) { todo("plane_normal"); }
PlaneStress plane_stress(const double*, double, const Vec3&) { todo("plane_stress"); }
CriticalPressure critical_pressure(const double*, const double*, double, const Vec3&, double, double, int) { todo("critical_pressure"); }

}  // namespace stratonix::stability
