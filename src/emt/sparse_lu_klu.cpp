#include "emt/sparse_lu_klu.hpp"

#include "dommel/errors.hpp"

#include "emt/klu_fixed_solve.hpp"
#include <klu.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

namespace dommel::emt::detail {

namespace {

// KLU's C API takes int32_t index arrays; CscPattern stores plain int. On
// every platform Dommel supports these are the same type, so the pattern's
// vectors can be handed to KLU directly with no conversion or copy.
static_assert(std::is_same_v<int, std::int32_t>,
              "KLU backend assumes int and int32_t are the same type");

struct SymbolicDeleter {
  klu_common* common = nullptr;
  void operator()(klu_symbolic* symbolic) const noexcept {
    if (symbolic != nullptr) {
      klu_free_symbolic(&symbolic, common);
    }
  }
};

struct NumericDeleter {
  klu_common* common = nullptr;
  void operator()(klu_numeric* numeric) const noexcept {
    if (numeric != nullptr) {
      klu_free_numeric(&numeric, common);
    }
  }
};

using SymbolicPtr = std::unique_ptr<klu_symbolic, SymbolicDeleter>;
using NumericPtr = std::unique_ptr<klu_numeric, NumericDeleter>;

class KluSparseLu final : public SparseLu {
 public:
  KluSparseLu(std::optional<double> pivot_threshold, bool replay) : replay_(replay) {
    klu_defaults(&common_);
    if (pivot_threshold) {
      common_.tol = *pivot_threshold;
    }
  }

  void analyse(const CscPattern& p) override {
    n_ = p.n;
    col_ptr_ = p.col_ptr;
    row_idx_ = p.row_idx;
    sequences_.clear();
    sequences_.resize(1);
    active_ = 0;
    size_check_buffers();
    symbolic_ = SymbolicPtr(klu_analyze(n_, col_ptr_.data(), row_idx_.data(), &common_),
                            SymbolicDeleter{&common_});
    if (!symbolic_) {
      throw dommel::SolverError("SparseLu(KLU): klu_analyze failed");
    }
    failed_column_ = -1;
  }

  void keep_sequences(std::size_t count) override {
    if (count == 0) {
      throw dommel::SolverError("SparseLu(KLU): keep_sequences needs at least one sequence");
    }
    sequences_.resize(count);
    active_ = 0;
  }

  void bound_kept_backward_error(double units_per_unknown) override {
    if (!(units_per_unknown > 0.0) || !std::isfinite(units_per_unknown)) {
      throw dommel::SolverError(
          "SparseLu(KLU): the kept sequence's backward-error bound must be positive and finite");
    }
    units_per_unknown_ = units_per_unknown;
    size_check_buffers();
  }

  void use_sequence(std::size_t slot) override {
    if (slot >= sequences_.size()) {
      throw dommel::SolverError("SparseLu(KLU): pivot sequence " + std::to_string(slot) +
                                " requested, " + std::to_string(sequences_.size()) + " kept");
    }
    active_ = slot;
  }

  void factor(std::span<const double> values) override {
    // klu_factor/klu_refactor are not const-correct: Ax is documented as an
    // input that is "not modified".
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
    auto* values_ptr = const_cast<double*>(values.data());

    kept_sequence_failed_ = false;
    Sequence& s = sequences_[active_];
    if (!s.numeric) {
      do_factor(s, values_ptr);
      return;
    }

    const int refactor_ok = klu_refactor(col_ptr_.data(), row_idx_.data(), values_ptr,
                                         symbolic_.get(), s.numeric.get(), &common_);
    if (refactor_ok == 0 || common_.status != KLU_OK) {
      refactor_failure();
    }
    if (replay_) {
      s.fixed.refresh(*s.numeric);
    }
    failed_column_ = -1;
    if (units_per_unknown_ > 0.0) {
      check_kept_sequence(values);
    }
  }

  void solve(std::span<double> rhs_inout) override {
    Sequence& s = sequences_[active_];
    if (replay_) {
      s.fixed.solve(rhs_inout);
      return;
    }
    if (klu_solve(symbolic_.get(), s.numeric.get(), n_, 1, rhs_inout.data(), &common_) == 0) {
      throw dommel::SolverError("SparseLu(KLU): klu_solve failed with KLU status " +
                                std::to_string(common_.status));
    }
  }

  void solve_transposed(std::span<double> rhs_inout) override {
    klu_tsolve(symbolic_.get(), sequences_[active_].numeric.get(), n_, 1, rhs_inout.data(),
               &common_);
  }

  [[nodiscard]] bool kept_sequence_holds(std::span<const double> values) override {
    Sequence& s = sequences_[active_];
    if (!s.numeric || units_per_unknown_ <= 0.0) {
      throw dommel::SolverError(
          "SparseLu(KLU): kept_sequence_holds needs a chosen sequence and a backward-error bound");
    }
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
    auto* values_ptr = const_cast<double*>(values.data());
    const int refactor_ok = klu_refactor(col_ptr_.data(), row_idx_.data(), values_ptr,
                                         symbolic_.get(), s.numeric.get(), &common_);
    if (refactor_ok == 0 || common_.status != KLU_OK) {
      if (common_.status != KLU_SINGULAR) {
        refactor_failure();
      }
      return false;
    }
    if (replay_) {
      s.fixed.refresh(*s.numeric);
    }
    return backward_error(values) <= backward_error_bound();
  }

  [[nodiscard]] std::string_view name() const override {
    return "klu";
  }
  [[nodiscard]] int failed_column() const override {
    return failed_column_;
  }
  [[nodiscard]] bool kept_sequence_failed() const override {
    return kept_sequence_failed_;
  }

 private:
  // One pivot sequence: the numeric object klu_factor chose it in (null until
  // the first factor() on the slot) and the solve replayed on it.
  struct Sequence {
    NumericPtr numeric;
    KluFixedSolve fixed;
  };

  void do_factor(Sequence& s, double* values_ptr) {
    NumericPtr numeric(
        klu_factor(col_ptr_.data(), row_idx_.data(), values_ptr, symbolic_.get(), &common_),
        NumericDeleter{&common_});
    if (!numeric || common_.status == KLU_SINGULAR) {
      failed_column_ = common_.singular_col;
      throw dommel::SolverError("SparseLu(KLU): matrix is singular at column " +
                                std::to_string(failed_column_));
    }
    if (replay_) {
      s.fixed.build(*symbolic_, *numeric, common_);
    }
    s.numeric = std::move(numeric);
    failed_column_ = -1;
  }

  // klu_refactor keeps the first factorisation's pivot sequence and fails
  // when one of its pivots is exactly 0 for the new values (KLU_SINGULAR)
  // although the matrix may be nonsingular. A new klu_factor would choose
  // another sequence but allocates a numeric object, on the step path of
  // both engines (the time loop allocates nothing), so the failure is reported instead.
  // Any other status
  // (KLU_INVALID: inconsistent pattern or values) is unreachable on valid
  // input; it is still a failure on the kept sequence, named by its KLU
  // status and not as a singular matrix.
  void size_check_buffers() {
    if (units_per_unknown_ > 0.0) {
      check_x_.assign(static_cast<std::size_t>(n_), 0.0);
      check_r_.assign(static_cast<std::size_t>(n_), 0.0);
      check_row_sum_.assign(static_cast<std::size_t>(n_), 0.0);
    }
  }

  // klu_refactor never compares a kept
  // pivot with the rest of its column, so the solve on the new factors is
  // checked against A x = 1 by its normwise backward error. O(nnz) and one
  // solve, on the buffers sized at analyse(); a factor() that keeps the
  // sequence runs at events and window changes only.
  void check_kept_sequence(std::span<const double> values) {
    const double beta = backward_error(values);
    const double bound = backward_error_bound();
    if (!(beta <= bound)) {
      kept_sequence_failed_ = true;
      failed_column_ = -1;
      throw dommel::SolverError(std::format(
          "SparseLu(KLU): the pivot sequence kept from an earlier factorisation solves these "
          "values with a backward error of {:.3e}, above the bound {:.3e} ({} n u, n = {})",
          beta, bound, units_per_unknown_, n_));
    }
  }

  // units n u, u = eps / 2 the unit roundoff of IEEE double.
  [[nodiscard]] double backward_error_bound() const {
    return units_per_unknown_ * static_cast<double>(n_) * std::numeric_limits<double>::epsilon() /
           2.0;
  }

  // ||1 - A x||_inf / (||A||_inf ||x||_inf + 1) for the solve of A x = 1 on
  // the active slot's factors. No allocation.
  [[nodiscard]] double backward_error(std::span<const double> values) {
    std::ranges::fill(check_x_, 1.0);
    solve(check_x_);
    std::ranges::fill(check_r_, 1.0);
    std::ranges::fill(check_row_sum_, 0.0);
    for (std::size_t j = 0; j + 1 < col_ptr_.size(); ++j) {
      const double xj = check_x_[j];
      for (auto k = static_cast<std::size_t>(col_ptr_[j]);
           k < static_cast<std::size_t>(col_ptr_[j + 1]); ++k) {
        const auto row = static_cast<std::size_t>(row_idx_[k]);
        check_r_[row] -= values[k] * xj;
        check_row_sum_[row] += std::abs(values[k]);
      }
    }
    const double r_inf = inf_norm(check_r_);
    return r_inf / ((std::ranges::max(check_row_sum_) * inf_norm(check_x_)) + 1.0);
  }

  [[nodiscard]] static double inf_norm(std::span<const double> v) {
    double m = 0.0;
    for (const double e : v) {
      m = std::max(m, std::abs(e));
    }
    return m;
  }

  [[noreturn]] void refactor_failure() {
    kept_sequence_failed_ = true;
    if (common_.status != KLU_SINGULAR) {
      failed_column_ = -1;
      throw dommel::SolverError("SparseLu(KLU): klu_refactor failed with KLU status " +
                                std::to_string(common_.status) +
                                " (not a zero pivot; unreachable on valid input)");
    }
    failed_column_ = common_.singular_col;
    throw dommel::SolverError(
        "SparseLu(KLU): zero pivot at column " + std::to_string(failed_column_) +
        " on refactorisation: the pivot sequence chosen at the first factorisation no longer "
        "holds for these values");
  }

  int n_ = 0;
  std::vector<int> col_ptr_;
  std::vector<int> row_idx_;
  klu_common common_{};
  SymbolicPtr symbolic_;
  // Declared after common_ and symbolic_: each numeric object is freed
  // through common_, so the sequences must be destroyed first.
  std::vector<Sequence> sequences_;
  std::size_t active_ = 0;
  int failed_column_ = -1;
  bool kept_sequence_failed_ = false;
  bool replay_ = true;
  double units_per_unknown_ = 0.0;  // 0: no check of a kept sequence
  std::vector<double> check_x_;
  std::vector<double> check_r_;
  std::vector<double> check_row_sum_;
};

}  // namespace

std::unique_ptr<SparseLu> make_klu_sparse_lu(std::optional<double> pivot_threshold, bool replay) {
  return std::make_unique<KluSparseLu>(pivot_threshold, replay);
}

}  // namespace dommel::emt::detail
