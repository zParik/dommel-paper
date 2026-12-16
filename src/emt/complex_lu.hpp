#pragma once

// The complex sparse LU the loop network factorises at each z (KLU's
// complex routines, or Eigen's real SparseLU on the real embedding without
// KLU), and the determinant of its last factorisation.

#include "emt/csc_pattern.hpp"
#include "emt/scaled_complex.hpp"

#include <complex>
#include <cstddef>
#include <memory>
#include <span>
#include <utility>

namespace dommel::emt::detail {

/// The columns of one solve_block() call. Eight complex entries are
/// two cache lines per row; a block of 2802 unknowns (WECC 240-bus) is
/// 350 KiB, and with the solver's permuted copy and the factors it stays
/// within a 2 MiB second-level cache.
inline constexpr std::size_t kSolveBlock = 8;

class ComplexLu {
 public:
  explicit ComplexLu(CscPattern p) : pattern_(std::move(p)) {}
  virtual ~ComplexLu() = default;
  ComplexLu(const ComplexLu&) = delete;
  ComplexLu& operator=(const ComplexLu&) = delete;
  ComplexLu(ComplexLu&&) = delete;
  ComplexLu& operator=(ComplexLu&&) = delete;
  /// Factorises `values` laid out on pattern `p`; `fresh` asks for new
  /// pivots (allocates), otherwise the kept sequence is reused when one
  /// exists. False when a pivot is zero. An Error when `p` is not
  /// the pattern the symbolic analysis was made on, or `values` is not one
  /// per entry of it (a stale pattern).
  virtual bool factor(const CscPattern& p, std::span<const std::complex<double>> values,
                      bool fresh) = 0;
  /// Whether every multiplier of the last factorisation satisfies
  /// |l_ik| <= 1 / tol, the bound a fresh factorisation's threshold
  /// pivoting keeps. Does not allocate.
  [[nodiscard]] virtual bool multipliers_bounded() = 0;
  /// Solves for `nrhs` columns of length n stored one after another.
  virtual void solve(std::span<std::complex<double>> b, std::size_t nrhs) = 0;
  /// Readies the last factorisation for solve_block() calls: after it,
  /// solve_block() reads the factors only. Allocates nothing.
  virtual void prepare_solves() {}
  /// Solves the first `nr` columns of a block in place with the last
  /// factorisation: n rows of kSolveBlock entries, entry (i, c) at
  /// block[i * kSolveBlock + c], the columns past nr left as they are, with
  /// `work` of the block's size as scratch. Bit for bit what solve() gives
  /// on each column alone: the row
  /// layout lets one sweep of the factors serve every column of the block,
  /// and a block is sized to stay in the second-level cache. Allocates
  /// nothing.
  virtual void solve_block(std::span<std::complex<double>> block, std::size_t nr,
                           std::span<std::complex<double>> work);
  /// Solves A^T y = b (the transpose, not the conjugate transpose) for one
  /// column of length n with the last factorisation.
  /// Does not allocate with KLU.
  virtual void solve_transposed(std::span<std::complex<double>> b) = 0;
  /// The determinant of the last factorised matrix.
  [[nodiscard]] virtual ScaledComplex determinant() = 0;

 protected:
  /// `p` must be the analysed pattern and `values` one per entry.
  void check_pattern(const CscPattern& p, std::span<const std::complex<double>> values) const;
  /// The analysed pattern (KLU takes it through non-const pointers).
  CscPattern& pattern() {
    return pattern_;
  }

 private:
  CscPattern pattern_;
};

/// KLU's complex LU on pattern `p` when `klu` (and the build has KLU),
/// otherwise Eigen's real SparseLU on the complex matrix's real embedding.
/// Allocates; call at
/// prepare().
[[nodiscard]] std::unique_ptr<ComplexLu> make_complex_lu(const CscPattern& p, bool klu);

}  // namespace dommel::emt::detail
