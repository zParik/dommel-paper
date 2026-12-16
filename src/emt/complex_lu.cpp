#include "emt/complex_lu.hpp"

#include "dommel/errors.hpp"

#include "util/index.hpp"
#include "util/simd_clones.hpp"
#include <Eigen/SparseCore>
#include <Eigen/SparseLU>

#ifdef DOMMEL_HAS_KLU
#include <klu.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace dommel::emt::detail {

using cd = std::complex<double>;

namespace {

/// Without KLU: the complex system A x = b as the real one of twice its
/// order, unknowns interleaved (Re x_j at 2j, Im x_j at 2j+1), each entry
/// a + jb of A becoming the block [a -b; b a].
/// Eigen's real SparseLU then pivots on |real| and divides
/// reals, so no complex magnitude or quotient from the C library or from
/// Eigen's complex kernels enters the factors.
class EigenComplexLu final : public ComplexLu {
 public:
  explicit EigenComplexLu(const CscPattern& p) : ComplexLu(p) {
    const int n2 = 2 * p.n;
    const auto nnz = static_cast<Eigen::Index>(4 * p.row_idx.size());
    a_.resize(n2, n2);
    a_.makeCompressed();
    a_.resizeNonZeros(nnz);
    int* outer = a_.outerIndexPtr();
    int* inner = a_.innerIndexPtr();
    for (std::size_t j = 0; j < util::uz(p.n); ++j) {
      const int begin = p.col_ptr[j];
      const int count = p.col_ptr[j + 1] - begin;
      outer[2 * j] = 4 * begin;
      outer[(2 * j) + 1] = (4 * begin) + (2 * count);
      for (int k = 0; k < count; ++k) {
        const int row = p.row_idx[util::uz(begin + k)];
        for (const int col_start : {outer[2 * j], outer[(2 * j) + 1]}) {
          inner[col_start + (2 * k)] = 2 * row;
          inner[col_start + (2 * k) + 1] = (2 * row) + 1;
        }
      }
    }
    outer[2 * util::uz(p.n)] = static_cast<int>(nnz);
    std::fill_n(a_.valuePtr(), nnz, 0.0);
    lu_.analyzePattern(a_);
    work_.resize(n2);
  }
  bool factor(const CscPattern& p, std::span<const cd> values, bool /*fresh*/) override {
    check_pattern(p, values);
    double* v = a_.valuePtr();
    for (std::size_t j = 0; j < util::uz(p.n); ++j) {
      const std::size_t begin = util::uz(p.col_ptr[j]);
      const std::size_t count = util::uz(p.col_ptr[j + 1]) - begin;
      const std::size_t re_col = 4 * begin;
      const std::size_t im_col = re_col + (2 * count);
      for (std::size_t k = 0; k < count; ++k) {
        const cd y = values[begin + k];
        v[re_col + (2 * k)] = y.real();
        v[re_col + (2 * k) + 1] = y.imag();
        v[im_col + (2 * k)] = -y.imag();
        v[im_col + (2 * k) + 1] = y.real();
      }
    }
    lu_.factorize(a_);
    return lu_.info() == Eigen::Success;
  }
  bool multipliers_bounded() override {
    // SparseLU pivots afresh at every factorisation; nothing is kept.
    return true;
  }
  void solve(std::span<cd> b, std::size_t nrhs) override {
    const std::size_t n = util::uz(a_.rows() / 2);
    for (std::size_t k = 0; k < nrhs; ++k) {
      const std::span<cd> col = b.subspan(k * n, n);
      for (std::size_t i = 0; i < n; ++i) {
        work_(static_cast<Eigen::Index>(2 * i)) = col[i].real();
        work_(static_cast<Eigen::Index>((2 * i) + 1)) = col[i].imag();
      }
      work_ = lu_.solve(work_).eval();
      for (std::size_t i = 0; i < n; ++i) {
        col[i] = {work_(static_cast<Eigen::Index>(2 * i)),
                  work_(static_cast<Eigen::Index>((2 * i) + 1))};
      }
    }
  }
  void solve_transposed(std::span<cd> b) override {
    // The embedding E(A) of the 2n x 2n system has E(A)^T = E(A^H), so A^T y = b
    // is A^H conj(y) = conj(b): one real transposed solve on conj(b), then
    // the conjugate of the result.
    const std::size_t n = util::uz(a_.rows() / 2);
    for (std::size_t i = 0; i < n; ++i) {
      work_(static_cast<Eigen::Index>(2 * i)) = b[i].real();
      work_(static_cast<Eigen::Index>((2 * i) + 1)) = -b[i].imag();
    }
    work_ = lu_.transpose().solve(work_).eval();
    for (std::size_t i = 0; i < n; ++i) {
      b[i] = {work_(static_cast<Eigen::Index>(2 * i)),
              -work_(static_cast<Eigen::Index>((2 * i) + 1))};
    }
  }
  ScaledComplex determinant() override {
    // SparseLU's scaling and permutation conventions are not read.
    throw NetlistError(
        "refine sizing: the loop network's determinant needs the KLU backend; the Eigen "
        "backend's factor conventions are not established");
  }

 private:
  Eigen::SparseMatrix<double, Eigen::ColMajor, int> a_;
  Eigen::VectorXd work_;
  Eigen::SparseLU<Eigen::SparseMatrix<double, Eigen::ColMajor, int>, Eigen::COLAMDOrdering<int>>
      lu_;
};

#ifdef DOMMEL_HAS_KLU
// The blocked solve's kernels. They are free functions, not members: a
// member function with target_clones crashes Clang's debug-info emission
// (clang 23.1.5, CGDebugInfo::CreateCXXMemberFunction), and a kernel over a
// view of the factors reads as well as one over the object.

/// The extracted factors of one KLU factorisation (klu_z_extract): L with
/// its unit diagonal first in each column, U with its diagonal last, the
/// off-diagonal blocks F, the row permutation Pnum, the column permutation
/// Q, the row scales Rs and the block boundaries.
struct ExtractedFactors {
  std::span<const int> lp, li, up, ui, fp, fi, pnum, q, blocks;
  std::span<const double> lx, lz, ux, uz, fx, fz, rs;
};

using Row = std::array<double, 2 * kSolveBlock>;  // one unknown's block, (re, im) pairs

// The three row helpers are declared inline so that GCC fuses them into each
// clone of the sweep: as plain functions at -O2 divide_row stayed a scalar
// out-of-line call and the sweep ran 2.5 times slower.

inline Row row_of(const double* w, std::size_t k) {
  Row r;
  std::copy_n(w + (2 * k * kSolveBlock), r.size(), r.begin());
  return r;
}

/// row -= (ar + i ai) xk over the block: klu_version.h's MULT_SUB,
/// expression for expression. xk is a copy, so the row is the only store.
inline void multiply_subtract_row(double* row, const Row& xk, double ar, double ai) {
  for (std::size_t c = 0; c < kSolveBlock; ++c) {
    const double br = xk[2 * c];
    const double bi = xk[(2 * c) + 1];
    row[2 * c] -= (ar * br) - (ai * bi);
    row[(2 * c) + 1] -= (ai * br) + (ar * bi);
  }
}

/// row /= (br + i bi) over the block: klu_version.h's DIV (Smith's
/// algorithm, ACM 116), expression for expression.
inline void divide_row(double* row, double br, double bi) {
  if (std::fabs(br) >= std::fabs(bi)) {
    const double r = bi / br;
    const double den = br + (r * bi);
    for (std::size_t c = 0; c < kSolveBlock; ++c) {
      const double ar = row[2 * c];
      const double ai = row[(2 * c) + 1];
      row[2 * c] = (ar + (ai * r)) / den;
      row[(2 * c) + 1] = (ai - (ar * r)) / den;
    }
  } else {
    const double r = br / bi;
    const double den = (r * br) + bi;
    for (std::size_t c = 0; c < kSolveBlock; ++c) {
      const double ar = row[2 * c];
      const double ai = row[(2 * c) + 1];
      row[2 * c] = ((ar * r) + ai) / den;
      row[(2 * c) + 1] = ((ai * r) - ar) / den;
    }
  }
}

/// X = (L U + Off)^-1 X on the work set, block by block from the last.
DOMMEL_SIMD_CLONES void sweep_block(const ExtractedFactors& f, std::span<cd> work) {
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast): std::complex's
  // layout is the (re, im) pair of doubles the kernels address.
  double* w = reinterpret_cast<double*>(work.data());
  for (std::size_t block = f.blocks.size() - 1; block-- > 0;) {
    const std::size_t k1 = util::uz(f.blocks[block]);
    const std::size_t k2 = util::uz(f.blocks[block + 1]);
    if (k2 - k1 == 1) {
      // A singleton block: the extracted U holds its diagonal alone.
      const std::size_t p = util::uz(f.up[k1]);
      divide_row(w + (2 * k1 * kSolveBlock), f.ux[p], f.uz[p]);
    } else {
      for (std::size_t k = k1; k < k2; ++k) {
        // The extracted L's first entry of a column is its unit diagonal.
        const Row xk = row_of(w, k);
        for (std::size_t p = util::uz(f.lp[k]) + 1; p < util::uz(f.lp[k + 1]); ++p) {
          multiply_subtract_row(w + (2 * util::uz(f.li[p]) * kSolveBlock), xk, f.lx[p], f.lz[p]);
        }
      }
      for (std::size_t k = k2; k-- > k1;) {
        // The extracted U's last entry of a column is its diagonal.
        const std::size_t diag = util::uz(f.up[k + 1]) - 1;
        divide_row(w + (2 * k * kSolveBlock), f.ux[diag], f.uz[diag]);
        const Row xk = row_of(w, k);
        for (std::size_t p = util::uz(f.up[k]); p < diag; ++p) {
          multiply_subtract_row(w + (2 * util::uz(f.ui[p]) * kSolveBlock), xk, f.ux[p], f.uz[p]);
        }
      }
    }
    if (block > 0) {
      for (std::size_t k = k1; k < k2; ++k) {
        const Row xk = row_of(w, k);
        for (std::size_t p = util::uz(f.fp[k]); p < util::uz(f.fp[k + 1]); ++p) {
          multiply_subtract_row(w + (2 * util::uz(f.fi[p]) * kSolveBlock), xk, f.fx[p], f.fz[p]);
        }
      }
    }
  }
}

/// solve_block's loops over the extracted factors, cloned for AVX2
/// (util/simd_clones.hpp).
DOMMEL_SIMD_CLONES void solve_block_kernel(const ExtractedFactors& f, std::span<cd> block,
                                           std::size_t nr, std::span<cd> work) {
  const std::size_t n = f.pnum.size();
  // NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast): std::complex's
  // layout is the (re, im) pair of doubles the kernels address. The kernels
  // call no std::complex member: Clang at -O0 leaves such a call in a
  // target_clones body unresolved at link time (clang 23.1.5).
  double* b = reinterpret_cast<double*>(block.data());
  double* w = reinterpret_cast<double*>(work.data());
  // NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast)
  // X = P (R^-1 B): row k of the work is row Pnum[k] of B over Rs[k]; the
  // columns past nr are zero, so the sweep stays finite on them.
  for (std::size_t k = 0; k < n; ++k) {
    const double* src = b + (2 * util::uz(f.pnum[k]) * kSolveBlock);
    double* dst = w + (2 * k * kSolveBlock);
    const double rs = f.rs[k];
    for (std::size_t c = 0; c < 2 * nr; ++c) {
      dst[c] = src[c] / rs;
    }
    std::fill(dst + (2 * nr), dst + (2 * kSolveBlock), 0.0);
  }
  sweep_block(f, work);
  // B = Q X.
  for (std::size_t k = 0; k < n; ++k) {
    std::copy_n(w + (2 * k * kSolveBlock), 2 * nr, b + (2 * util::uz(f.q[k]) * kSolveBlock));
  }
}

class KluComplexLu final : public ComplexLu {
 public:
  explicit KluComplexLu(const CscPattern& p) : ComplexLu(p), n_(p.n) {
    klu_defaults(&common_);
    symbolic_ = klu_analyze(n_, pattern().col_ptr.data(), pattern().row_idx.data(), &common_);
    if (symbolic_ == nullptr) {
      throw SolverError("complex LU: klu_analyze failed on its pattern");
    }
  }
  ~KluComplexLu() override {
    if (numeric_ != nullptr) {
      klu_z_free_numeric(&numeric_, &common_);
    }
    klu_free_symbolic(&symbolic_, &common_);
  }
  KluComplexLu(const KluComplexLu&) = delete;
  KluComplexLu& operator=(const KluComplexLu&) = delete;
  KluComplexLu(KluComplexLu&&) = delete;
  KluComplexLu& operator=(KluComplexLu&&) = delete;

  bool factor(const CscPattern& p, std::span<const cd> values, bool fresh) override {
    check_pattern(p, values);
    // KLU's complex routines take interleaved (re, im) doubles, which is
    // std::complex<double>'s layout; Ax is an input it does not modify.
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast,cppcoreguidelines-pro-type-const-cast)
    auto* ax = const_cast<double*>(reinterpret_cast<const double*>(values.data()));
    int* ap = pattern().col_ptr.data();
    int* ai = pattern().row_idx.data();
    if (numeric_ != nullptr && !fresh) {
      // Pnum and Q kept, so the parity odd_ stands.
      extracted_ = false;
      return klu_z_refactor(ap, ai, ax, symbolic_, numeric_, &common_) != 0 &&
             common_.status == KLU_OK;
    }
    if (numeric_ != nullptr) {
      klu_z_free_numeric(&numeric_, &common_);
    }
    numeric_ = klu_z_factor(ap, ai, ax, symbolic_, &common_);
    if (numeric_ == nullptr || common_.status != KLU_OK) {
      return false;
    }
    const std::size_t n = util::uz(n_);
    odd_ = odd_permutation({numeric_->Pnum, n}) != odd_permutation({symbolic_->Q, n});
    // The factors' patterns are fixed until the next fresh factorisation:
    // the buffers of extract().
    lp_.resize(n + 1);
    li_.resize(util::uz(numeric_->lnz));
    lx_.resize(li_.size());
    lz_.resize(li_.size());
    up_.resize(n + 1);
    ui_.resize(util::uz(numeric_->unz));
    ux_.resize(ui_.size());
    uz_.resize(ui_.size());
    fp_.resize(n + 1);
    fi_.resize(util::uz(symbolic_->nzoff));
    fx_.resize(fi_.size());
    fz_.resize(fi_.size());
    pnum_.resize(n);
    q_.resize(n);
    rs_.resize(n);
    blocks_.resize(util::uz(symbolic_->nblocks) + 1);
    extracted_ = false;
    return true;
  }
  void prepare_solves() override {
    if (numeric_ == nullptr) {
      throw Error("loop network: prepare_solves() before a factorisation");
    }
    extract();
  }
  bool multipliers_bounded() override {
    if (numeric_ == nullptr) {
      throw Error("loop network: multipliers_bounded() before a factorisation");
    }
    extract();
    // |l|^2 <= tol^-2, KLU's own pivot tolerance; a NaN fails.
    const double bound = 1.0 / (common_.tol * common_.tol);
    for (std::size_t k = 0; k < lx_.size(); ++k) {
      if (!((lx_[k] * lx_[k]) + (lz_[k] * lz_[k]) <= bound)) {
        return false;
      }
    }
    return true;
  }
  void solve(std::span<cd> b, std::size_t nrhs) override {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
    klu_z_solve(symbolic_, numeric_, n_, static_cast<int>(nrhs),
                reinterpret_cast<double*>(b.data()), &common_);
  }
  void solve_block(std::span<cd> block, std::size_t nr, std::span<cd> work) override {
    // KLU's own solve, X = Q (U^-1 (L^-1
    // (P (R^-1 B)))) block by block of the block triangular form, on the
    // kSolveBlock columns of a row at once, so each factor entry is read
    // once per block. Every arithmetic expression below is klu_z_solve's
    // for that entry (klu_version.h: SCALE_DIV_ASSIGN, MULT_SUB, DIV;
    // klu_solve.c, klu.c), in the same order per column, so the result
    // equals solve()'s bit for bit.
    // Reads the factors only: prepare_solves() extracted them.
    if (!extracted_) {
      throw Error("loop network: solve_block() before prepare_solves()");
    }
    const std::size_t n = util::uz(n_);
    if (block.size() != n * kSolveBlock || work.size() != block.size() || nr > kSolveBlock) {
      throw Error("loop network: solve_block() needs n x kSolveBlock entries and as much work");
    }
    solve_block_kernel(factors(), block, nr, work);
  }
  void solve_transposed(std::span<cd> b) override {
    // conj_solve 0: A^T y = b, not A^H.
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
    klu_z_tsolve(symbolic_, numeric_, n_, 1, reinterpret_cast<double*>(b.data()), 0, &common_);
  }
  ScaledComplex determinant() override {
    // det A = sgn(Pnum) sgn(Q) prod Rs prod Udiag.
    if (numeric_ == nullptr) {
      throw Error("loop network: determinant() before a factorisation");
    }
    // KLU's complex Udiag is n interleaved (re, im) pairs, std::complex's layout.
    const std::size_t n = util::uz(n_);
    const std::span<const cd> udiag(static_cast<const cd*>(numeric_->Udiag), n);
    // Rs is absent when KLU does not scale (Common.scale <= 0): a product of 1.
    const std::span<const double> rs(numeric_->Rs, numeric_->Rs != nullptr ? n : 0);
    ScaledComplex det = scaled(cd{1.0, 0.0});
    for (std::size_t k = 0; k < n; ++k) {
      det = det * udiag[k];
    }
    for (const double s : rs) {
      det = det * cd{s, 0.0};
    }
    return odd_ ? det * cd{-1.0, 0.0} : det;
  }

 private:
  /// Whether `perm` has odd parity: (n - cycles) odd. Uses seen_, sized at
  /// construction, so it does not allocate.
  bool odd_permutation(std::span<const int> perm) {
    std::ranges::fill(seen_, 0);
    std::size_t cycles = 0;
    for (std::size_t k = 0; k < perm.size(); ++k) {
      if (seen_[k] != 0) {
        continue;
      }
      ++cycles;
      // Bounded: each pass marks one new index of the cycle.
      for (std::size_t j = k; seen_[j] == 0; j = util::uz(perm[j])) {
        seen_[j] = 1;
      }
    }
    return ((perm.size() - cycles) % 2) != 0;
  }

  /// The factors of the last factorisation into the buffers factor() sized,
  /// once per factorisation (klu_z_extract: L with its unit diagonal first
  /// in each column, U with its diagonal last, the off-diagonal blocks F,
  /// Pnum, Q, Rs and the block boundaries R).
  void extract() {
    if (extracted_) {
      return;
    }
    if (klu_z_extract(numeric_, symbolic_, lp_.data(), li_.data(), lx_.data(), lz_.data(),
                      up_.data(), ui_.data(), ux_.data(), uz_.data(), fp_.data(), fi_.data(),
                      fx_.data(), fz_.data(), pnum_.data(), q_.data(), rs_.data(), blocks_.data(),
                      &common_) == 0) {
      throw SolverError("loop network: klu_z_extract failed on a factorisation");
    }
    extracted_ = true;
  }
  ExtractedFactors factors() const {
    return {.lp = lp_,
            .li = li_,
            .up = up_,
            .ui = ui_,
            .fp = fp_,
            .fi = fi_,
            .pnum = pnum_,
            .q = q_,
            .blocks = blocks_,
            .lx = lx_,
            .lz = lz_,
            .ux = ux_,
            .uz = uz_,
            .fx = fx_,
            .fz = fz_,
            .rs = rs_};
  }

  int n_;
  std::vector<char> seen_ = std::vector<char>(util::uz(n_), 0);
  std::vector<int> lp_, li_, up_, ui_, fp_, fi_, pnum_, q_, blocks_;
  std::vector<double> lx_, lz_, ux_, uz_, fx_, fz_, rs_;
  bool extracted_ = false;  // the buffers hold the last factorisation
  bool odd_ = false;        // sgn(Pnum) sgn(Q) = -1 for the kept pivots
  klu_common common_{};
  klu_symbolic* symbolic_ = nullptr;
  klu_numeric* numeric_ = nullptr;
};
#endif

}  // namespace

void ComplexLu::solve_block(std::span<cd> block, std::size_t nr, std::span<cd> work) {
  const std::size_t n = util::uz(pattern_.n);
  if (block.size() != n * kSolveBlock || work.size() != block.size() || nr > kSolveBlock) {
    throw Error("loop network: solve_block() needs n x kSolveBlock entries and as much work");
  }
  const std::span<cd> column = work.first(n);
  for (std::size_t c = 0; c < nr; ++c) {
    for (std::size_t i = 0; i < n; ++i) {
      column[i] = block[(i * kSolveBlock) + c];
    }
    solve(column, 1);
    for (std::size_t i = 0; i < n; ++i) {
      block[(i * kSolveBlock) + c] = column[i];
    }
  }
}

void ComplexLu::check_pattern(const CscPattern& p, std::span<const cd> values) const {
  if (!(p.n == pattern_.n && p.col_ptr == pattern_.col_ptr && p.row_idx == pattern_.row_idx)) {
    // Derivation, a stale pattern.
    throw Error(
        "loop network: a factorisation on a pattern other than the one its symbolic analysis "
        "was made on");
  }
  if (values.size() != pattern_.row_idx.size()) {
    throw Error("loop network: a factorisation needs one value per entry of its pattern");
  }
}

std::unique_ptr<ComplexLu> make_complex_lu(const CscPattern& p, bool klu) {
#ifdef DOMMEL_HAS_KLU
  if (klu) {
    return std::make_unique<KluComplexLu>(p);
  }
#else
  (void)klu;
#endif
  return std::make_unique<EigenComplexLu>(p);
}

}  // namespace dommel::emt::detail
