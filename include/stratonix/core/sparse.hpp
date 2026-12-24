/// @file sparse.hpp
/// @brief Compressed-row matrices and iterative solvers for the finite elements (STX-TN-19
/// section 12). Results do not depend on the number of threads: dot products are summed per fixed
/// chunk and the chunk sums are added in order.
#pragma once
#include <cstddef>
#include <memory>
#include <string>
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
CsrMatrix transpose(const CsrMatrix& A);
CsrMatrix product(const CsrMatrix& A, const CsrMatrix& B);
double dot(const std::vector<double>& a, const std::vector<double>& b);

struct LinearOptions {
  double tolerance = 1e-12;  ///< residual norm / right-hand-side norm
  int max_iterations = 20000;
};
struct LinearReport {
  bool converged = false;
  int iterations = 0;
  double residual = 0;  ///< final residual norm / right-hand-side norm
};

/// z is an approximate solution of A z = r.
class Preconditioner {
 public:
  virtual ~Preconditioner() = default;
  virtual void apply(const std::vector<double>& r, std::vector<double>& z) const = 0;
  virtual std::string describe() const = 0;
};
/// Divides by the diagonal: the reference.
std::unique_ptr<Preconditioner> diagonal_preconditioner(const CsrMatrix& A);

struct MultigridOptions {
  /// How strongly two nodes are tied, node by node (symmetric, not negative; for example conductance over squared
  /// distance). Cells much wider than thick need it: their matrix entries do not show the direction of the strong
  /// tie. Null: the sizes of the matrix entries.
  const CsrMatrix* ties = nullptr;
  int block = 1;                     ///< unknowns per node
  double strength = 0.08;            ///< neighbours count as coupled above this share of the diagonals (halved per level) or of the strongest tie
  double shrink = 0.4;               ///< with several unknowns per node: where the next level would be larger than this share, groups are joined until it is below 0.3 of it
  int smoothing = 2;                 ///< degree of the Chebyshev polynomial before and after each correction
  std::size_t coarsest = 300;        ///< unknowns solved directly
};
/// Smoothed-aggregation multigrid (Vanek, Mandel and Brezina 1996) for symmetric positive definite
/// matrices. `modes` holds what the operator leaves (nearly) untouched, rows x count, row by row: a constant
/// for pressure (empty: this), the six movements of a rigid body for mechanics. Works on fixed chunks only.
std::unique_ptr<Preconditioner> multigrid_preconditioner(const CsrMatrix& A, const MultigridOptions& o = {}, const std::vector<double>& modes = {});

/// Conjugate gradients for a symmetric positive definite matrix, BiCGStab for a non-symmetric one. x holds the
/// start vector. Without a preconditioner the diagonal is used. Also ends, as converged, when the residual is
/// no larger than the rounding error in computing it.
LinearReport solve_cg(const CsrMatrix& A, const std::vector<double>& b, std::vector<double>& x, const LinearOptions& o = {}, const Preconditioner* M = nullptr);
LinearReport solve_bicgstab(const CsrMatrix& A, const std::vector<double>& b, std::vector<double>& x, const LinearOptions& o = {}, const Preconditioner* M = nullptr);

}  // namespace stratonix
