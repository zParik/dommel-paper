#include "emt/sparse_lu_eigen.hpp"

#include "dommel/errors.hpp"

#include <Eigen/SparseLU>

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <system_error>

namespace dommel::emt::detail {

namespace {

using EigenSparseMatrix = Eigen::SparseMatrix<double, Eigen::ColMajor, int>;

// Eigen's structural-singularity message ends with a 1-based column number,
// e.g. "THE MATRIX IS STRUCTURALLY SINGULAR ... ZERO COLUMN AT 3". Other
// failures (out-of-memory expanding working storage) carry no trailing
// number. Returns the 0-based column to match CscPattern's convention, or -1
// if the message has no parseable trailing number.
int parse_failed_column(const std::string& message) {
  std::size_t end = message.size();
  std::size_t begin = end;
  while (begin > 0 && std::isdigit(static_cast<unsigned char>(message.at(begin - 1))) != 0) {
    --begin;
  }
  if (begin == end) {
    return -1;
  }
  int one_based = 0;
  const auto result = std::from_chars(message.data() + begin, message.data() + end, one_based);
  if (result.ec != std::errc{} || one_based <= 0) {
    return -1;
  }
  return one_based - 1;
}

class EigenSparseLu final : public SparseLu {
 public:
  explicit EigenSparseLu(std::optional<double> pivot_threshold) {
    if (pivot_threshold) {
      lu_.setPivotThreshold(*pivot_threshold);
    }
  }

  void analyse(const CscPattern& p) override {
    const auto nnz = static_cast<Eigen::Index>(p.row_idx.size());
    matrix_.resize(p.n, p.n);
    matrix_.makeCompressed();
    matrix_.resizeNonZeros(nnz);
    std::ranges::copy(p.col_ptr, matrix_.outerIndexPtr());
    std::ranges::copy(p.row_idx, matrix_.innerIndexPtr());
    std::fill_n(matrix_.valuePtr(), nnz, 0.0);
    lu_.analyzePattern(matrix_);
    work_.resize(p.n);
    failed_column_ = -1;
  }

  void factor(std::span<const double> values) override {
    std::ranges::copy(values, matrix_.valuePtr());
    lu_.factorize(matrix_);
    if (lu_.info() != Eigen::Success) {
      const std::string message = lu_.lastErrorMessage();
      failed_column_ = original_column(parse_failed_column(message));
      // Eigen's message numbers the column after its fill-reducing column
      // ordering; say which original column (unknown) that is.
      throw dommel::SolverError("SparseLu(Eigen): factorization failed at column " +
                                std::to_string(failed_column_) + ": " + message +
                                " (Eigen numbers columns after its column ordering)");
    }
    failed_column_ = -1;
  }

  void solve(std::span<double> rhs_inout) override {
    Eigen::Map<Eigen::VectorXd> b(rhs_inout.data(), static_cast<Eigen::Index>(rhs_inout.size()));
    // lu_.solve(b) returns a lazy expression; evaluating it straight into the
    // preallocated work_ (rather than `Eigen::VectorXd x = lu_.solve(b)`)
    // avoids the allocation that assigning to a fresh VectorXd would cause.
    work_.noalias() = lu_.solve(b);
    b = work_;
  }

  void solve_transposed(std::span<double> rhs_inout) override {
    Eigen::Map<Eigen::VectorXd> b(rhs_inout.data(), static_cast<Eigen::Index>(rhs_inout.size()));
    work_.noalias() = lu_.transpose().solve(b);
    b = work_;
  }

  [[nodiscard]] std::string_view name() const override {
    return "eigen";
  }
  [[nodiscard]] int failed_column() const override {
    return failed_column_;
  }
  [[nodiscard]] bool kept_sequence_failed() const override {
    return false;
  }
  void keep_sequences(std::size_t count) override {
    if (count == 0) {
      throw dommel::SolverError("SparseLu(Eigen): keep_sequences needs at least one sequence");
    }
    sequences_ = count;
  }
  void bound_kept_backward_error(double units_per_unknown) override {
    if (!(units_per_unknown > 0.0) || !std::isfinite(units_per_unknown)) {
      throw dommel::SolverError(
          "SparseLu(Eigen): the kept sequence's backward-error bound must be positive and finite");
    }
  }
  void use_sequence(std::size_t slot) override {
    if (slot >= sequences_) {
      throw dommel::SolverError("SparseLu(Eigen): pivot sequence " + std::to_string(slot) +
                                " requested, " + std::to_string(sequences_) + " kept");
    }
  }
  [[nodiscard]] bool kept_sequence_holds(std::span<const double> /*values*/) override {
    return true;
  }

 private:
  // SparseLU factors the column-permuted matrix A P_c^T: column i of A is
  // column colsPermutation().indices()(i) there, and the column number in
  // its error message is in that permuted numbering. Maps it back to A's
  // column (the unknown index), or returns -1 if it is out of range.
  [[nodiscard]] int original_column(int permuted) const {
    if (permuted < 0) {
      return -1;
    }
    const auto& perm = lu_.colsPermutation().indices();
    for (Eigen::Index i = 0; i < perm.size(); ++i) {
      if (perm(i) == permuted) {
        return static_cast<int>(i);
      }
    }
    return perm.size() == 0 ? permuted : -1;
  }

  EigenSparseMatrix matrix_;
  Eigen::SparseLU<EigenSparseMatrix> lu_;
  Eigen::VectorXd work_;
  std::size_t sequences_ = 1;
  int failed_column_ = -1;
};

}  // namespace

std::unique_ptr<SparseLu> make_eigen_sparse_lu(std::optional<double> pivot_threshold) {
  return std::make_unique<EigenSparseLu>(pivot_threshold);
}

}  // namespace dommel::emt::detail
