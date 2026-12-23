/// @file sparse.hpp
/// @brief Compressed-row matrices and iterative solvers for the finite elements (STX-TN-19
/// section 12). Results do not depend on the number of threads: dot products are summed per fixed
/// chunk and the chunk sums are added in order.
#pragma once
#include <cstddef>
#include <vector>

namespace stratonix {

/// Square or rectangular matrix in compressed-row form; columns ascending within a row.
struct CsrMatrix {
  std::size_t rows = 0, cols = 0;
  std::vector<std::size_t> start{0};
  std::vector<int> col;
  std::vector<double> val;
};

/// Entries in any order; entries of the same place are added in the order given.
struct Triplets {
  std::vector<int> row, col;
  std::vector<double> val;
  void add(int r, int c, double v) { row.push_back(r); col.push_back(c); val.push_back(v); }
};
CsrMatrix csr_from_triplets(std::size_t rows, std::size_t cols, const Triplets& t);
/// y = A x.
void multiply(const CsrMatrix& A, const std::vector<double>& x, std::vector<double>& y);

struct LinearOptions {
  double tolerance = 1e-12;  ///< residual norm / right-hand-side norm
  int max_iterations = 20000;
};
struct LinearReport {
  bool converged = false;
  int iterations = 0;
  double residual = 0;  ///< final residual norm / right-hand-side norm
};
/// Reference solvers with a diagonal preconditioner, single-threaded: conjugate gradients for a
/// symmetric positive definite matrix, BiCGStab for a non-symmetric one. x holds the start vector.
LinearReport solve_cg(const CsrMatrix& A, const std::vector<double>& b, std::vector<double>& x, const LinearOptions& o = {});
LinearReport solve_bicgstab(const CsrMatrix& A, const std::vector<double>& b, std::vector<double>& x, const LinearOptions& o = {});

}  // namespace stratonix
