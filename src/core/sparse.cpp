// Sparse matrices and iterative solvers (STX-TN-19 section 12).
#include "stratonix/core/sparse.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>

#include "stratonix/core/error.hpp"
#include "stratonix/core/util.hpp"

namespace stratonix {
namespace {
using std::size_t;
constexpr size_t kChunk = 4096, kSmall = 40000, kMany = 400000;  // rows; entries of a matrix worth more than one thread

/// Fixed chunks; small work is not worth a thread. The chunks are the same either way.
void run(size_t n, const std::function<void(size_t, size_t)>& f) {
  if (n >= kSmall) { parallel_for(n, kChunk, f); return; }
  for (size_t a = 0; a < n; a += kChunk) f(a, std::min(n, a + kChunk));
}
}  // namespace

double dot(const std::vector<double>& a, const std::vector<double>& b) {
  const size_t n = a.size();
  std::vector<double> part((n + kChunk - 1) / kChunk, 0.0);
  run(n, [&](size_t i, size_t e) {
    double s = 0;
    for (size_t k = i; k < e; ++k) s += a[k] * b[k];
    part[i / kChunk] = s;
  });
  double s = 0;
  for (double p : part) s += p;
  return s;
}

CsrMatrix csr_from_triplets(size_t rows, size_t cols, const Triplets& t) {
  CsrMatrix A;
  A.rows = rows;
  A.cols = cols;
  // counting sort by row keeps the order given; then by column within each row
  std::vector<size_t> count(rows + 1, 0);
  for (int r : t.row) {
    if (r < 0 || static_cast<size_t>(r) >= rows) throw Error(ErrorCode::InvalidArgument, "matrix entry outside the matrix");
    ++count[static_cast<size_t>(r) + 1];
  }
  for (int c : t.col)
    if (c < 0 || static_cast<size_t>(c) >= cols) throw Error(ErrorCode::InvalidArgument, "matrix entry outside the matrix");
  for (size_t r = 0; r < rows; ++r) count[r + 1] += count[r];
  std::vector<size_t> at(count.begin(), count.end() - 1), order(t.row.size());
  for (size_t k = 0; k < t.row.size(); ++k) order[at[static_cast<size_t>(t.row[k])]++] = k;
  run(rows, [&](size_t a, size_t b) {
    for (size_t r = a; r < b; ++r)
      std::stable_sort(order.begin() + static_cast<std::ptrdiff_t>(count[r]), order.begin() + static_cast<std::ptrdiff_t>(count[r + 1]), [&](size_t i, size_t j) { return t.col[i] < t.col[j]; });
  });
  A.start.assign(rows + 1, 0);
  A.col.reserve(order.size() / 4);
  A.val.reserve(order.size() / 4);
  for (size_t r = 0; r < rows; ++r) {
    for (size_t k = count[r]; k < count[r + 1]; ++k) {
      const int c = t.col[order[k]];
      if (A.col.size() > A.start[r] && A.col.back() == c) A.val.back() += t.val[order[k]];
      else {
        A.col.push_back(c);
        A.val.push_back(t.val[order[k]]);
      }
    }
    A.start[r + 1] = A.col.size();
  }
  return A;
}

void multiply(const CsrMatrix& A, const std::vector<double>& x, std::vector<double>& y) {
  y.resize(A.rows);
  const double *val = A.val.data(), *from = x.data();
  const int* col = A.col.data();
  auto rows = [&](size_t a, size_t b) {
    for (size_t r = a; r < b; ++r) {
      // four sums side by side: one long chain of additions would keep the processor waiting. The order is fixed.
      size_t k = A.start[r];
      const size_t e = A.start[r + 1];
      double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
      for (; k + 4 <= e; k += 4) {
        s0 += val[k] * from[col[k]];
        s1 += val[k + 1] * from[col[k + 1]];
        s2 += val[k + 2] * from[col[k + 2]];
        s3 += val[k + 3] * from[col[k + 3]];
      }
      for (; k < e; ++k) s0 += val[k] * from[col[k]];
      y[r] = (s0 + s1) + (s2 + s3);
    }
  };
  if (A.val.size() >= kMany) parallel_for(A.rows, kChunk, rows);
  else rows(0, A.rows);
}

CsrMatrix transpose(const CsrMatrix& A) {
  CsrMatrix T;
  T.rows = A.cols;
  T.cols = A.rows;
  T.start.assign(T.rows + 1, 0);
  T.col.resize(A.col.size());
  T.val.resize(A.val.size());
  for (int c : A.col) ++T.start[static_cast<size_t>(c) + 1];
  for (size_t r = 0; r < T.rows; ++r) T.start[r + 1] += T.start[r];
  std::vector<size_t> at(T.start.begin(), T.start.end() - 1);
  for (size_t r = 0; r < A.rows; ++r)
    for (size_t k = A.start[r]; k < A.start[r + 1]; ++k) {
      const size_t p = at[static_cast<size_t>(A.col[k])]++;
      T.col[p] = static_cast<int>(r);
      T.val[p] = A.val[k];
    }
  return T;
}

CsrMatrix product(const CsrMatrix& A, const CsrMatrix& B) {
  CsrMatrix C;
  C.rows = A.rows;
  C.cols = B.cols;
  struct Part { std::vector<size_t> length; std::vector<int> col; std::vector<double> val; };
  const size_t chunk = 1024;
  std::vector<Part> part((A.rows + chunk - 1) / chunk);
  parallel_for(A.rows, chunk, [&](size_t a, size_t b) {
    Part& p = part[a / chunk];
    std::vector<int> where(B.cols, -1), cols;
    std::vector<double> sum;
    for (size_t r = a; r < b; ++r) {
      cols.clear();
      sum.clear();
      for (size_t k = A.start[r]; k < A.start[r + 1]; ++k) {
        const size_t m = static_cast<size_t>(A.col[k]);
        for (size_t j = B.start[m]; j < B.start[m + 1]; ++j) {
          int& w = where[static_cast<size_t>(B.col[j])];
          if (w < 0) {
            w = static_cast<int>(cols.size());
            cols.push_back(B.col[j]);
            sum.push_back(0);
          }
          sum[static_cast<size_t>(w)] += A.val[k] * B.val[j];
        }
      }
      std::vector<int> sorted = cols;
      std::sort(sorted.begin(), sorted.end());
      for (int c : sorted) {
        p.col.push_back(c);
        p.val.push_back(sum[static_cast<size_t>(where[static_cast<size_t>(c)])]);
      }
      for (int c : cols) where[static_cast<size_t>(c)] = -1;
      p.length.push_back(cols.size());
    }
  });
  C.start.reserve(C.rows + 1);
  for (auto& p : part) {
    for (size_t l : p.length) C.start.push_back(C.start.back() + l);
    C.col.insert(C.col.end(), p.col.begin(), p.col.end());
    C.val.insert(C.val.end(), p.val.begin(), p.val.end());
  }
  return C;
}

// ---- preconditioners -----------------------------------------------------------------------------------
namespace {
std::vector<double> inverse_diagonal(const CsrMatrix& A) {
  std::vector<double> d(A.rows, 1.0);
  for (size_t r = 0; r < A.rows; ++r)
    for (size_t k = A.start[r]; k < A.start[r + 1]; ++k)
      if (static_cast<size_t>(A.col[k]) == r && A.val[k] != 0) d[r] = 1.0 / A.val[k];
  return d;
}
class Diagonal final : public Preconditioner {
 public:
  explicit Diagonal(const CsrMatrix& A) : d_(inverse_diagonal(A)) {}
  void apply(const std::vector<double>& r, std::vector<double>& z) const override {
    z.resize(r.size());
    run(r.size(), [&](size_t a, size_t b) {
      for (size_t i = a; i < b; ++i) z[i] = d_[i] * r[i];
    });
  }
  std::string describe() const override { return "diagonal"; }

 private:
  std::vector<double> d_;
};

/// A matrix in full blocks with short numbers, for the preconditioner alone: a third of the memory, which is what limits
/// the speed. Rounding does no harm there, and it is the same everywhere.
struct Blocks {
  size_t high = 1, wide = 1, rows = 0;  // size of a block; rows of blocks
  std::vector<size_t> start{0};
  std::vector<int> col;
  std::vector<float> val;
  Blocks() = default;
  Blocks(const CsrMatrix& A, size_t h, size_t w) : high(h), wide(w), rows(A.rows / h) {
    const size_t columns = A.cols / w;
    std::vector<int> seen(columns, -1), here;
    for (size_t r = 0; r < rows; ++r) {
      here.clear();
      for (size_t i = r * h; i < (r + 1) * h; ++i)
        for (size_t k = A.start[i]; k < A.start[i + 1]; ++k) {
          const size_t c = static_cast<size_t>(A.col[k]) / w;
          if (seen[c] != static_cast<int>(r)) { seen[c] = static_cast<int>(r); here.push_back(static_cast<int>(c)); }
        }
      std::sort(here.begin(), here.end());
      const size_t first = col.size();
      col.insert(col.end(), here.begin(), here.end());
      start.push_back(col.size());
      val.resize(col.size() * h * w, 0.0F);
      for (size_t i = 0; i < h; ++i)
        for (size_t k = A.start[r * h + i]; k < A.start[r * h + i + 1]; ++k) {
          const size_t c = static_cast<size_t>(A.col[k]);
          const size_t b = first + static_cast<size_t>(std::lower_bound(here.begin(), here.end(), static_cast<int>(c / w)) - here.begin());
          val[(b * h + i) * w + c % w] = static_cast<float>(A.val[k]);
        }
    }
  }
  template <size_t H, size_t W> void rows_of(size_t a, size_t b, const double* x, double* y) const {
    for (size_t r = a; r < b; ++r) {
      double sum[H] = {};
      const float* v = &val[start[r] * H * W];
      for (size_t k = start[r]; k < start[r + 1]; ++k, v += H * W) {
        const double* from = x + W * static_cast<size_t>(col[k]);
        for (size_t j = 0; j < W; ++j)
          for (size_t i = 0; i < H; ++i) sum[i] += static_cast<double>(v[i * W + j]) * from[j];
      }
      for (size_t i = 0; i < H; ++i) y[r * H + i] = sum[i];
    }
  }
  void multiply(const std::vector<double>& x, std::vector<double>& y) const {
    y.resize(rows * high);
    auto part = [&](size_t a, size_t b) {
      if (high == 3 && wide == 3) return rows_of<3, 3>(a, b, x.data(), y.data());
      if (high == 6 && wide == 6) return rows_of<6, 6>(a, b, x.data(), y.data());
      if (high == 3 && wide == 6) return rows_of<3, 6>(a, b, x.data(), y.data());
      if (high == 6 && wide == 3) return rows_of<6, 3>(a, b, x.data(), y.data());
      for (size_t r = a; r < b; ++r)
        for (size_t i = 0; i < high; ++i) {
          double sum = 0;
          for (size_t k = start[r]; k < start[r + 1]; ++k)
            for (size_t j = 0; j < wide; ++j) sum += static_cast<double>(val[(k * high + i) * wide + j]) * x[static_cast<size_t>(col[k]) * wide + j];
          y[r * high + i] = sum;
        }
    };
    if (val.size() >= kMany) parallel_for(rows, 1024, part);
    else if (rows > 0) part(0, rows);
  }
};

/// Smoothed aggregation. Level 0 is the matrix given.
class Multigrid final : public Preconditioner {
 public:
  Multigrid(const CsrMatrix& A, const MultigridOptions& o, std::vector<double> modes) : o_(o) {
    size_t block = static_cast<size_t>(std::max(1, o.block));
    if (modes.empty()) {
      if (block != 1) throw Error(ErrorCode::InvalidArgument, "multigrid with several unknowns per node needs the modes");
      modes.assign(A.rows, 1.0);
    }
    const size_t count = modes.size() / A.rows;
    levels_.emplace_back();
    levels_[0].A = A;
    Ties ties;
    if (o.ties) {
      if (o.ties->rows * block != A.rows) throw Error(ErrorCode::InvalidArgument, "multigrid: ties are needed for every node");
      ties.N = *o.ties;
      ties.given = true;
    }
    double theta = o.strength;
    while (levels_.back().A.rows > o.coarsest && levels_.size() < 20) {
      Level& f = levels_.back();
      prepare(f);
      ties.measure(f.A, block, theta);
      auto group = aggregate(ties);
      size_t groups = group.empty() ? 0 : static_cast<size_t>(*std::max_element(group.begin(), group.end()) + 1);
      // thin columns of cells make small groups: with several unknowns per node the next level would hardly be smaller,
      // and very full. Such groups are joined.
      bool joined = false;
      const double share = static_cast<double>(count) / static_cast<double>(f.A.rows);
      while (count > 1 && share * static_cast<double>(groups) > (joined ? 0.3 : 1.0) * o.shrink) {
        joined = true;
        Ties t;
        t.N = between(ties.N, group, groups);
        t.given = true;
        t.measure(f.A, 1, ties.given ? theta : theta * theta);
        auto larger = aggregate(t);
        int next = *std::max_element(larger.begin(), larger.end()) + 1;
        for (int& g : larger)
          if (g < 0) g = next++;  // on its own
        if (static_cast<size_t>(next) == groups) break;
        for (int& g : group)
          if (g >= 0) g = larger[static_cast<size_t>(g)];
        groups = static_cast<size_t>(next);
      }
      if (groups == 0 || groups * count >= f.A.rows * 9 / 10) break;
      std::vector<double> coarse;
      const CsrMatrix T = tentative(group, groups, block, count, modes, coarse);
      f.P = smooth(f, T, block, ties, modes);
      f.R = transpose(f.P);
      Level c;
      c.A = product(f.R, product(f.A, f.P));
      levels_.push_back(std::move(c));
      modes = std::move(coarse);
      block = count;
      if (ties.given) ties.N = between(ties.N, group, groups);
      else theta *= 0.5;
    }
    if (levels_.back().Dinv.empty()) prepare(levels_.back());
    factor();
    work_.resize(levels_.size());
    text_ = text();
    if (count > 1) {  // short numbers in blocks from here on
      auto shorten = [](CsrMatrix& M, Blocks& B, size_t h, size_t w) {
        if (M.val.empty()) return;
        B = Blocks(M, h, w);
        M.start = {};
        M.col = {};
        M.val = {};
      };
      for (size_t l = 0; l < levels_.size(); ++l) {
        const size_t b = l == 0 ? static_cast<size_t>(std::max(1, o.block)) : count;
        shorten(levels_[l].A, levels_[l].Ab, b, b);
        shorten(levels_[l].P, levels_[l].Pb, b, count);
        shorten(levels_[l].R, levels_[l].Rb, count, b);
      }
    }
  }
  void apply(const std::vector<double>& r, std::vector<double>& z) const override {
    z.assign(r.size(), 0.0);
    cycle(0, r, z);
  }
  std::string describe() const override { return text_; }

 private:
  std::string text() const {
    std::string s = "multigrid, " + std::to_string(levels_.size()) + " levels:";
    double entries = 0;
    for (auto& l : levels_) {
      s += " " + std::to_string(l.A.rows);
      entries += static_cast<double>(l.A.col.size());
    }
    return s + "; entries " + fmt_fixed(entries / static_cast<double>(std::max<size_t>(1, levels_[0].A.col.size())), 2) + " times the matrix";
  }
  std::string text_;
  struct Level {
    CsrMatrix A, P, R;
    Blocks Ab, Pb, Rb;  // the same, with several unknowns per node; then A, P and R are empty
    std::vector<double> Dinv;
    double rho = 0;
  };
  void times(const CsrMatrix& M, const Blocks& B, const std::vector<double>& x, std::vector<double>& y) const {
    if (B.rows) B.multiply(x, y);
    else multiply(M, x, y);
  }
  struct Work { std::vector<double> r, z, d, b, t; };
  std::vector<Level> levels_;
  std::vector<double> L_;       // Cholesky factor of the coarsest matrix, full rows
  std::vector<char> null_;      // rows of it without a pivot
  MultigridOptions o_;
  mutable std::vector<Work> work_;

  static void prepare(Level& l) {
    l.Dinv = inverse_diagonal(l.A);
    // largest eigenvalue of D^-1 A by the power method from a fixed start
    const size_t n = l.A.rows;
    std::vector<double> v(n), w;
    unsigned long long s = 88172645463325252ULL;
    for (double& x : v) {
      s ^= s << 13; s ^= s >> 7; s ^= s << 17;
      x = static_cast<double>(s >> 12) * 0x1.0p-52 - 0.5;
    }
    double rho = 1;
    for (int it = 0; it < 15; ++it) {
      multiply(l.A, v, w);
      for (size_t i = 0; i < n; ++i) w[i] *= l.Dinv[i];
      rho = std::sqrt(dot(w, w) / std::max(dot(v, v), 1e-300));
      const double q = 1 / std::max(std::sqrt(dot(w, w)), 1e-300);
      for (size_t i = 0; i < n; ++i) v[i] = w[i] * q;
    }
    l.rho = 1.15 * rho;
  }
  /// Squared norms of the blocks: node by node, as a matrix.
  static CsrMatrix nodes(const CsrMatrix& A, size_t block) {
    CsrMatrix N;
    N.rows = N.cols = A.rows / block;
    std::vector<double> sum(N.cols, 0);
    std::vector<int> cols;
    std::vector<char> seen(N.cols, 0);
    for (size_t r = 0; r < N.rows; ++r) {
      cols.clear();
      for (size_t i = r * block; i < (r + 1) * block; ++i)
        for (size_t k = A.start[i]; k < A.start[i + 1]; ++k) {
          const size_t c = static_cast<size_t>(A.col[k]) / block;
          if (!seen[c]) { seen[c] = 1; cols.push_back(static_cast<int>(c)); }
          sum[c] += A.val[k] * A.val[k];
        }
      std::sort(cols.begin(), cols.end());
      for (int c : cols) {
        N.col.push_back(c);
        N.val.push_back(sum[static_cast<size_t>(c)]);
        sum[static_cast<size_t>(c)] = 0;
        seen[static_cast<size_t>(c)] = 0;
      }
      N.start.push_back(N.col.size());
    }
    return N;
  }
  /// Which nodes are strongly tied.
  struct Ties {
    CsrMatrix N;            // squared sizes of the entries, or the ties given
    std::vector<double> d;  // of every node: the diagonal of N, or its strongest tie
    double limit = 0;
    bool given = false;
    void measure(const CsrMatrix& A, size_t block, double theta) {
      if (!given) N = nodes(A, block);
      d.assign(N.rows, 0);
      for (size_t r = 0; r < N.rows; ++r)
        for (size_t k = N.start[r]; k < N.start[r + 1]; ++k) {
          const bool own = static_cast<size_t>(N.col[k]) == r;
          if (given ? !own : own) d[r] = std::max(d[r], N.val[k]);
        }
      limit = given ? theta * theta : theta * theta * theta * theta;
    }
    bool strong(size_t r, size_t c, double v) const { return v > 0 && v * v > limit * d[r] * d[c]; }
  };
  /// Ties between the groups: the sums of those between their members.
  static CsrMatrix between(const CsrMatrix& N, const std::vector<int>& g, size_t groups) {
    Triplets t;
    for (size_t r = 0; r < N.rows; ++r)
      for (size_t k = N.start[r]; k < N.start[r + 1]; ++k) {
        const int a = g[r], b = g[static_cast<size_t>(N.col[k])];
        if (a >= 0 && b >= 0 && a != b) t.add(a, b, N.val[k]);
      }
    return csr_from_triplets(groups, groups, t);
  }
  /// Group of every node; -1 for nodes without a coupled neighbour (their row is solved by the smoother).
  static std::vector<int> aggregate(const Ties& ties) {
    const CsrMatrix& N = ties.N;
    const auto& d = ties.d;
    std::vector<int> g(N.rows, -2);
    int next = 0;
    auto each = [&](size_t r, auto&& f) {
      for (size_t k = N.start[r]; k < N.start[r + 1]; ++k) {
        const size_t c = static_cast<size_t>(N.col[k]);
        if (c != r && ties.strong(r, c, N.val[k])) f(c, N.val[k]);
      }
    };
    for (size_t r = 0; r < N.rows; ++r) {  // a node whose neighbours are all free starts a group with them
      if (g[r] != -2) continue;
      bool any = false, free = true;
      each(r, [&](size_t c, double) { any = true; free = free && g[c] == -2; });
      if (!any) { g[r] = -1; continue; }
      if (!free) continue;
      g[r] = next;
      each(r, [&](size_t c, double) { g[c] = next; });
      ++next;
    }
    const auto first = g;
    for (size_t r = 0; r < N.rows; ++r) {  // the others join the group they are coupled to most
      if (g[r] != -2) continue;
      double best = -1;
      each(r, [&](size_t c, double v) {
        if (first[c] >= 0 && v / d[c] > best) { best = v / d[c]; g[r] = first[c]; }
      });
    }
    for (size_t r = 0; r < N.rows; ++r) {  // what is left forms groups of its own
      if (g[r] != -2) continue;
      g[r] = next;
      each(r, [&](size_t c, double) { if (g[c] == -2) g[c] = next; });
      ++next;
    }
    return g;
  }
  /// The modes cut to every group and made orthonormal; `coarse`: what they are on the coarse level.
  static CsrMatrix tentative(const std::vector<int>& g, size_t groups, size_t block, size_t count, const std::vector<double>& modes, std::vector<double>& coarse) {
    CsrMatrix T;
    T.rows = g.size() * block;
    T.cols = groups * count;
    coarse.assign(T.cols * count, 0.0);
    std::vector<std::vector<int>> member(groups);
    for (size_t v = 0; v < g.size(); ++v)
      if (g[v] >= 0) member[static_cast<size_t>(g[v])].push_back(static_cast<int>(v));
    std::vector<double> q(T.rows * count, 0.0);
    parallel_for(groups, 256, [&](size_t a, size_t b) {
      for (size_t k = a; k < b; ++k) {
        for (size_t c = 0; c < count; ++c) {  // Gram-Schmidt, twice
          auto at = [&](int v, size_t i, size_t m) -> double& { return q[(static_cast<size_t>(v) * block + i) * count + m]; };
          double size0 = 0;
          for (int v : member[k])
            for (size_t i = 0; i < block; ++i) {
              at(v, i, c) = modes[(static_cast<size_t>(v) * block + i) * count + c];
              size0 += at(v, i, c) * at(v, i, c);
            }
          for (int pass = 0; pass < 2; ++pass)
            for (size_t m = 0; m < c; ++m) {
              double s = 0;
              for (int v : member[k])
                for (size_t i = 0; i < block; ++i) s += at(v, i, m) * at(v, i, c);
              coarse[(k * count + m) * count + c] += s;
              for (int v : member[k])
                for (size_t i = 0; i < block; ++i) at(v, i, c) -= s * at(v, i, m);
            }
          double size = 0;
          for (int v : member[k])
            for (size_t i = 0; i < block; ++i) size += at(v, i, c) * at(v, i, c);
          const bool keep = size > 1e-20 * size0 && size > 0;  // a small group may not carry all modes
          coarse[(k * count + c) * count + c] = keep ? std::sqrt(size) : 0.0;
          for (int v : member[k])
            for (size_t i = 0; i < block; ++i) at(v, i, c) = keep ? at(v, i, c) / std::sqrt(size) : 0.0;
        }
      }
    });
    for (size_t v = 0; v < g.size(); ++v)
      for (size_t i = 0; i < block; ++i) {
        if (g[v] >= 0)
          for (size_t c = 0; c < count; ++c) {
            T.col.push_back(static_cast<int>(static_cast<size_t>(g[v]) * count + c));
            T.val.push_back(q[(v * block + i) * count + c]);
          }
        T.start.push_back(T.col.size());
      }
    return T;
  }
  /// (I - w D^-1 F) T, where F is the matrix without its weak couplings (moved to the diagonal).
  static CsrMatrix smooth(const Level& l, const CsrMatrix& T, size_t block, const Ties& ties, const std::vector<double>& mode) {
    const CsrMatrix& A = l.A;
    const CsrMatrix& N = ties.N;
    CsrMatrix F;
    F.rows = F.cols = A.rows;
    std::vector<double> diag(A.rows, 0);
    for (size_t r = 0; r < A.rows; ++r) {
      const size_t nr = r / block;
      // a row whose diagonal would nearly vanish keeps its weak couplings: the mode has to stay untouched
      for (bool filter : {block == 1, false}) {
        double lumped = 0;
        size_t own = static_cast<size_t>(-1), k2 = N.start[nr];
        F.col.resize(F.start.back());
        F.val.resize(F.start.back());
        for (size_t k = A.start[r]; k < A.start[r + 1]; ++k) {
          const size_t nc = static_cast<size_t>(A.col[k]) / block;
          while (k2 < N.start[nr + 1] && static_cast<size_t>(N.col[k2]) < nc) ++k2;
          const bool same = nc == nr, known = k2 < N.start[nr + 1] && static_cast<size_t>(N.col[k2]) == nc;
          if (filter && !same && mode[r] != 0 && !(known && ties.strong(nr, nc, N.val[k2]))) {
            lumped += A.val[k] * mode[static_cast<size_t>(A.col[k])] / mode[r];
            continue;
          }
          if (static_cast<size_t>(A.col[k]) == r) own = F.col.size();
          F.col.push_back(A.col[k]);
          F.val.push_back(A.val[k]);
        }
        if (own == static_cast<size_t>(-1)) break;
        if (filter && F.val[own] + lumped < 0.3 * F.val[own]) continue;
        F.val[own] += lumped;
        diag[r] = F.val[own];
        break;
      }
      F.start.push_back(F.col.size());
    }
    // the largest eigenvalue of D^-1 F is below its largest row sum
    double rho = 0;
    for (size_t r = 0; r < F.rows; ++r) {
      double s = 0;
      for (size_t k = F.start[r]; k < F.start[r + 1]; ++k) s += std::fabs(F.val[k]);
      if (diag[r] > 0) rho = std::max(rho, s / diag[r]);
    }
    rho = std::min(std::max(rho, 1e-300), std::max(l.rho, 1.0) * 1.5);
    const double w = 4.0 / 3.0 / rho;
    for (size_t r = 0; r < F.rows; ++r)
      for (size_t k = F.start[r]; k < F.start[r + 1]; ++k) {
        F.val[k] = diag[r] > 0 ? -w * F.val[k] / diag[r] : 0.0;
        if (static_cast<size_t>(F.col[k]) == r) F.val[k] += 1.0;
      }
    return product(F, T);
  }
  void factor() {
    const CsrMatrix& A = levels_.back().A;
    const size_t n = A.rows;
    if (n > 3000) return;  // coarsening stopped early: the smoother has to do
    L_.assign(n * n, 0.0);
    null_.assign(n, 0);
    for (size_t r = 0; r < n; ++r)
      for (size_t k = A.start[r]; k < A.start[r + 1]; ++k) L_[r * n + static_cast<size_t>(A.col[k])] = A.val[k];
    for (size_t j = 0; j < n; ++j) {
      const double before = L_[j * n + j];
      double s = before;
      for (size_t k = 0; k < j; ++k) s -= L_[j * n + k] * L_[j * n + k];
      if (!(s > 1e-13 * std::fabs(before))) { null_[j] = 1; s = 1; for (size_t k = 0; k < j; ++k) L_[j * n + k] = 0; }
      const double p = std::sqrt(s);
      L_[j * n + j] = p;
      for (size_t i = j + 1; i < n; ++i) {
        if (null_[j]) { L_[i * n + j] = 0; continue; }
        double t = L_[i * n + j];
        for (size_t k = 0; k < j; ++k) t -= L_[i * n + k] * L_[j * n + k];
        L_[i * n + j] = t / p;
      }
    }
  }
  void direct(const std::vector<double>& b, std::vector<double>& x) const {
    const size_t n = b.size();
    x = b;
    for (size_t i = 0; i < n; ++i) {
      if (null_[i]) x[i] = 0;
      for (size_t k = 0; k < i; ++k) x[i] -= L_[i * n + k] * x[k];
      x[i] = null_[i] ? 0 : x[i] / L_[i * n + i];
    }
    for (size_t i = n; i-- > 0;) {
      for (size_t k = i + 1; k < n; ++k) x[i] -= L_[k * n + i] * x[k];
      x[i] = null_[i] ? 0 : x[i] / L_[i * n + i];
    }
  }
  /// Chebyshev polynomial of D^-1 A on [rho / 8, rho]; symmetric, so the cycle stays symmetric.
  void smoother(size_t l, const std::vector<double>& b, std::vector<double>& x, bool zero) const {
    const Level& L = levels_[l];
    Work& w = work_[l];
    const size_t n = b.size();
    const double hi = L.rho, lo = hi / 8, theta = 0.5 * (hi + lo), delta = 0.5 * (hi - lo), sigma = theta / delta;
    double rho = 1 / sigma;
    w.d.resize(n);
    if (zero) w.r = b;
    else {
      times(L.A, L.Ab, x, w.t);
      w.r.resize(n);
      run(n, [&](size_t a, size_t e) { for (size_t i = a; i < e; ++i) w.r[i] = b[i] - w.t[i]; });
    }
    run(n, [&](size_t a, size_t e) { for (size_t i = a; i < e; ++i) w.d[i] = L.Dinv[i] * w.r[i] / theta; });
    for (int k = 0; k < o_.smoothing; ++k) {
      run(n, [&](size_t a, size_t e) { for (size_t i = a; i < e; ++i) x[i] += w.d[i]; });
      if (k + 1 == o_.smoothing) break;
      times(L.A, L.Ab, w.d, w.t);
      const double next = 1 / (2 * sigma - rho), c1 = next * rho, c2 = 2 * next / delta;
      run(n, [&](size_t a, size_t e) {
        for (size_t i = a; i < e; ++i) {
          w.r[i] -= w.t[i];
          w.d[i] = c1 * w.d[i] + c2 * L.Dinv[i] * w.r[i];
        }
      });
      rho = next;
    }
  }
  void cycle(size_t l, const std::vector<double>& b, std::vector<double>& x) const {
    if (l + 1 == levels_.size()) {
      if (!L_.empty()) direct(b, x);
      else { smoother(l, b, x, true); smoother(l, b, x, false); }
      return;
    }
    const Level& L = levels_[l];
    smoother(l, b, x, true);
    Work& w = work_[l];
    times(L.A, L.Ab, x, w.t);
    run(b.size(), [&](size_t a, size_t e) { for (size_t i = a; i < e; ++i) w.t[i] = b[i] - w.t[i]; });
    times(L.R, L.Rb, w.t, w.b);
    w.z.assign(L.R.rows, 0.0);
    std::vector<double> rhs = w.b, z = w.z;
    cycle(l + 1, rhs, z);
    times(L.P, L.Pb, z, w.t);
    run(b.size(), [&](size_t a, size_t e) { for (size_t i = a; i < e; ++i) x[i] += w.t[i]; });
    smoother(l, b, x, false);
  }
};
}  // namespace

std::unique_ptr<Preconditioner> diagonal_preconditioner(const CsrMatrix& A) { return std::make_unique<Diagonal>(A); }
std::unique_ptr<Preconditioner> multigrid_preconditioner(const CsrMatrix& A, const MultigridOptions& o, const std::vector<double>& modes) {
  return std::make_unique<Multigrid>(A, o, modes);
}

// ---- solvers -----------------------------------------------------------------------------------------------
namespace {
/// Size of the rounding error in b - A x, as a share of `scale`: a residual below it carries no information.
double rounding(const CsrMatrix& A, const std::vector<double>& b, const std::vector<double>& x, double scale) {
  std::vector<double> e(A.rows);
  run(A.rows, [&](size_t a, size_t end) {
    for (size_t r = a; r < end; ++r) {
      double s = std::fabs(b[r]);
      for (size_t k = A.start[r]; k < A.start[r + 1]; ++k) s += std::fabs(A.val[k] * x[static_cast<size_t>(A.col[k])]);
      e[r] = s;
    }
  });
  return 4 * 0x1.0p-52 * std::sqrt(dot(e, e)) / scale;
}
}  // namespace

LinearReport solve_cg(const CsrMatrix& A, const std::vector<double>& b, std::vector<double>& x, const LinearOptions& o, const Preconditioner* M) {
  if (A.rows != A.cols || b.size() != A.rows) throw Error(ErrorCode::InvalidArgument, "conjugate gradients: the sizes do not fit");
  const size_t n = A.rows;
  x.resize(n, 0.0);
  std::unique_ptr<Preconditioner> own;
  if (!M) { own = diagonal_preconditioner(A); M = own.get(); }
  LinearReport rep;
  const double size = std::sqrt(dot(b, b));
  std::vector<double> r(n), z, p, q;
  multiply(A, x, q);
  for (size_t i = 0; i < n; ++i) r[i] = b[i] - q[i];
  const double scale = size > 0 ? size : 1;
  rep.residual = std::sqrt(dot(r, r)) / scale;
  if (rep.residual <= o.tolerance || rep.residual <= rounding(A, b, x, scale)) { rep.converged = true; return rep; }
  M->apply(r, z);
  p = z;
  double rz = dot(r, z);
  for (int it = 1; it <= o.max_iterations; ++it) {
    multiply(A, p, q);
    const double pq = dot(p, q);
    if (!(pq > 0) || !std::isfinite(pq)) break;
    const double a = rz / pq;
    run(n, [&](size_t i0, size_t e) { for (size_t i = i0; i < e; ++i) { x[i] += a * p[i]; r[i] -= a * q[i]; } });
    rep.iterations = it;
    rep.residual = std::sqrt(dot(r, r)) / scale;
    if (rep.residual <= o.tolerance) {
      // the residual carried along drifts from the true one: check, and go on from it if needed
      multiply(A, x, q);
      for (size_t i = 0; i < n; ++i) r[i] = b[i] - q[i];
      const double real = std::sqrt(dot(r, r)) / scale;
      rep.residual = real;
      if (real <= 1.5 * o.tolerance || real <= rounding(A, b, x, scale)) { rep.converged = true; return rep; }
      M->apply(r, z);
      p = z;
      rz = dot(r, z);
      continue;
    }
    M->apply(r, z);
    const double next = dot(r, z), beta = next / rz;
    rz = next;
    run(n, [&](size_t i0, size_t e) { for (size_t i = i0; i < e; ++i) p[i] = z[i] + beta * p[i]; });
  }
  return rep;
}

LinearReport solve_bicgstab(const CsrMatrix& A, const std::vector<double>& b, std::vector<double>& x, const LinearOptions& o, const Preconditioner* M) {
  if (A.rows != A.cols || b.size() != A.rows) throw Error(ErrorCode::InvalidArgument, "BiCGStab: the sizes do not fit");
  const size_t n = A.rows;
  x.resize(n, 0.0);
  std::unique_ptr<Preconditioner> own;
  if (!M) { own = diagonal_preconditioner(A); M = own.get(); }
  LinearReport rep;
  const double size = std::sqrt(dot(b, b)), scale = size > 0 ? size : 1;
  std::vector<double> r(n), r0, p(n, 0.0), v(n, 0.0), s(n), t, y, z;
  multiply(A, x, t);
  for (size_t i = 0; i < n; ++i) r[i] = b[i] - t[i];
  r0 = r;
  double rho = 1, alpha = 1, omega = 1;
  rep.residual = std::sqrt(dot(r, r)) / scale;
  if (rep.residual <= o.tolerance || rep.residual <= rounding(A, b, x, scale)) { rep.converged = true; return rep; }
  for (int it = 1; it <= o.max_iterations; ++it) {
    const double next = dot(r0, r);
    if (std::fabs(next) < 1e-300 || !std::isfinite(next)) {  // start again from where we are
      if (!std::isfinite(next)) break;
      r0 = r;
      std::fill(p.begin(), p.end(), 0.0);
      std::fill(v.begin(), v.end(), 0.0);
      rho = alpha = omega = 1;
      continue;
    }
    const double beta = next / rho * alpha / omega;
    rho = next;
    for (size_t i = 0; i < n; ++i) p[i] = r[i] + beta * (p[i] - omega * v[i]);
    M->apply(p, y);
    multiply(A, y, v);
    alpha = rho / dot(r0, v);
    for (size_t i = 0; i < n; ++i) s[i] = r[i] - alpha * v[i];
    M->apply(s, z);
    multiply(A, z, t);
    const double tt = dot(t, t);
    omega = tt > 0 ? dot(t, s) / tt : 0;
    for (size_t i = 0; i < n; ++i) {
      x[i] += alpha * y[i] + omega * z[i];
      r[i] = s[i] - omega * t[i];
    }
    rep.iterations = it;
    rep.residual = std::sqrt(dot(r, r)) / scale;
    if (!std::isfinite(rep.residual)) break;
    if (rep.residual <= o.tolerance) {
      multiply(A, x, t);
      for (size_t i = 0; i < n; ++i) r[i] = b[i] - t[i];
      rep.residual = std::sqrt(dot(r, r)) / scale;
      if (rep.residual <= 1.5 * o.tolerance || rep.residual <= rounding(A, b, x, scale)) { rep.converged = true; return rep; }
      r0 = r;  // the residual carried along has drifted: start again from here
      std::fill(p.begin(), p.end(), 0.0);
      std::fill(v.begin(), v.end(), 0.0);
      rho = alpha = omega = 1;
      continue;
    }
    if (omega == 0) break;
  }
  return rep;
}

}  // namespace stratonix
