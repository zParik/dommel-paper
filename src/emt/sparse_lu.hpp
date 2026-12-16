#pragma once

#include "dommel/emt/backend.hpp"

#include "emt/csc_pattern.hpp"

#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::emt::detail {

/// Sparse LU factorisation of a square matrix with a fixed nonzero pattern,
/// refactored on switch events. solve() runs every step and should not
/// allocate: KLU's does not; Eigen's SparseLU::solve allocates internally,
/// and so does Eigen's SparseLU::factorize on a refactorisation (a
/// documented limitation of the Eigen fallback).
class SparseLu {
 public:
  SparseLu() = default;
  SparseLu(const SparseLu&) = delete;
  SparseLu& operator=(const SparseLu&) = delete;
  SparseLu(SparseLu&&) = delete;
  SparseLu& operator=(SparseLu&&) = delete;
  virtual ~SparseLu() = default;

  /// Symbolic analysis of the fixed sparsity pattern `p`. Called once.
  virtual void analyse(const CscPattern& p) = 0;
  /// Numeric factorisation with `values` aligned to the pattern from the last
  /// analyse(). Throws `dommel::SolverError` if the matrix is singular. KLU
  /// chooses its pivot sequence on the first call after analyse() (which
  /// allocates) and keeps it on every later call (which does not): a later
  /// matrix whose pivot in that sequence is exactly 0 is a SolverError
  /// naming the column, even when the matrix is nonsingular.
  virtual void factor(std::span<const double> values) = 0;
  /// Solves in place: `rhs_inout` holds b on input, x on output.
  virtual void solve(std::span<double> rhs_inout) = 0;
  /// Solves A^T x = b in place with the factors of the last factor(), the
  /// same contract as solve(): KLU's klu_tsolve, allocation-free; Eigen's
  /// transposed view, which allocates as its solve() does. The EMT engine
  /// never calls it; the RMS solver's condition estimate does.
  virtual void solve_transposed(std::span<double> rhs_inout) = 0;

  [[nodiscard]] virtual std::string_view name() const = 0;
  /// Index of the column whose pivot failed in the last factor(), or -1.
  [[nodiscard]] virtual int failed_column() const = 0;
  /// Whether the last factor() failed on the pivot sequence kept from the
  /// first factorisation (a pivot of it became exactly 0, failed_column()
  /// its column, and the matrix may be nonsingular; or KLU reported another
  /// status, failed_column() -1, unreachable on valid input), rather than in
  /// a factorisation that chose its pivots (a singular matrix). Always false
  /// for Eigen, which chooses every time.
  [[nodiscard]] virtual bool kept_sequence_failed() const = 0;
  /// Holds `count` (>= 1) pivot sequences from now on, slot 0 the one
  /// factor() has used since analyse() (kept); the others start unchosen.
  /// A refinement window's step set gets its own slot, because a sequence
  /// chosen on the matrix at h is not accurate for the matrix at h / r.
  /// Allocates; call it before the run.
  /// SolverError for count 0.
  virtual void keep_sequences(std::size_t count) = 0;
  /// Makes slot `slot` the one factor() and solve() use; call factor() before
  /// the next solve(). The first factor() on a slot chooses its pivots (and
  /// allocates); later ones keep them. SolverError for a slot past the
  /// count. Eigen chooses its pivots on every factor(), so its slots only
  /// check the index.
  virtual void use_sequence(std::size_t slot) = 0;
  /// From now on every factor() that keeps an earlier pivot sequence
  /// checks the refactorisation: it solves A x = 1 (every entry 1) on the
  /// new factors and throws a SolverError, kept_sequence_failed() true and
  /// failed_column() -1, when the normwise backward error
  /// ||1 - A x||_inf / (||A||_inf ||x||_inf + 1) exceeds
  /// `units_per_unknown` n u, n the matrix order and u the unit roundoff.
  /// Allocates its buffers here or at
  /// analyse(), never in factor(). The EMT engine sets it; the RMS engine
  /// does not. Eigen chooses its pivots on every
  /// factor(), so it keeps no sequence and ignores the bound. SolverError
  /// for a bound that is not positive and finite.
  virtual void bound_kept_backward_error(double units_per_unknown) = 0;
  /// Refactors the active slot, whose sequence was chosen already, with
  /// `values` and says whether the kept sequence holds for them: no zero
  /// pivot and a backward error within the bound of
  /// bound_kept_backward_error(). It does
  /// not throw on a sequence that fails; factor() the slot again before a
  /// solve(). For prepare(): it chooses which matrices need a sequence of
  /// their own. SolverError for an unchosen slot or no bound set. Eigen
  /// keeps no sequence: always true.
  [[nodiscard]] virtual bool kept_sequence_holds(std::span<const double> values) = 0;
};

/// What the engines say when kept_sequence_failed(): for a zero pivot at
/// `column` (>= 0) the kept sequence's cause, else `what`, the backend's
/// own text; never a claim of singularity.
[[nodiscard]] std::string kept_sequence_cause(int column, std::string_view what);

/// The public enum, aliased so internal code can keep saying detail::Backend.
using Backend = dommel::emt::Backend;

/// Auto -> Klu if DOMMEL_HAS_KLU else Eigen; Klu without KLU -> SolverError.
/// `pivot_threshold`, in (0, 1]: a column's diagonal is its pivot when its
/// magnitude is at least that fraction of the column's largest candidate,
/// else the largest is (KLU's Common.tol, which compares row-scaled values;
/// Eigen's SparseLU::setPivotThreshold). Unset, each library's own default
/// (KLU 0.001, Eigen 1.0), which the EMT engine keeps; the RMS engine sets
/// 1.0. SolverError outside (0, 1].
/// `klu_replay` false makes the KLU backend's solve() call klu_solve itself
/// instead of replaying it on a fixed schedule (KluFixedSolve);
/// the solution has the same bits either way,
/// so it exists to measure the replay. SolverError when it is false
/// and the backend resolves to Eigen.
[[nodiscard]] std::unique_ptr<SparseLu> make_sparse_lu(
    Backend b, std::optional<double> pivot_threshold = std::nullopt, bool klu_replay = true);
[[nodiscard]] bool klu_available();

}  // namespace dommel::emt::detail
