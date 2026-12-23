// Sparse matrices and iterative solvers (STX-TN-19 section 12).
#include "stratonix/core/sparse.hpp"

#include "stratonix/core/error.hpp"

namespace stratonix {
namespace {
[[noreturn]] void todo(const char* f) { throw Error(ErrorCode::NotImplemented, std::string(f) + ": not implemented until part GM-5 (STX-TN-19)"); }
}  // namespace

CsrMatrix csr_from_triplets(std::size_t, std::size_t, const Triplets&) { todo("csr_from_triplets"); }
void multiply(const CsrMatrix&, const std::vector<double>&, std::vector<double>&) { todo("multiply"); }
LinearReport solve_cg(const CsrMatrix&, const std::vector<double>&, std::vector<double>&, const LinearOptions&) { todo("solve_cg"); }
LinearReport solve_bicgstab(const CsrMatrix&, const std::vector<double>&, std::vector<double>&, const LinearOptions&) { todo("solve_bicgstab"); }

}  // namespace stratonix
