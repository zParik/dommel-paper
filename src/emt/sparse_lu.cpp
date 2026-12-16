#include "emt/sparse_lu.hpp"

#include "dommel/errors.hpp"

#include "emt/sparse_lu_eigen.hpp"
#ifdef DOMMEL_HAS_KLU
#include "emt/sparse_lu_klu.hpp"
#endif

#include <string>
#include <string_view>

namespace dommel::emt::detail {

std::string kept_sequence_cause(int column, std::string_view what) {
  if (column < 0) {
    return std::string(what);
  }
  return "the pivot sequence chosen at prepare() no longer holds at column " +
         std::to_string(column) + "; a value became exactly zero at a kept pivot";
}

bool klu_available() {
#ifdef DOMMEL_HAS_KLU
  return true;
#else
  return false;
#endif
}

namespace {

/// The Eigen backend for `klu_replay`: the replay switch is KLU's, and an
/// Eigen run asked to turn it off is refused rather than run unchanged.
std::unique_ptr<SparseLu> make_eigen_unless_replay_off(std::optional<double> pivot_threshold,
                                                       bool klu_replay) {
  if (!klu_replay) {
    throw dommel::SolverError(
        "make_sparse_lu: turning the KLU solve replay off needs the KLU backend; this run "
        "solves with Eigen");
  }
  return make_eigen_sparse_lu(pivot_threshold);
}

}  // namespace

std::unique_ptr<SparseLu> make_sparse_lu(Backend b, std::optional<double> pivot_threshold,
                                         bool klu_replay) {
  if (pivot_threshold && !(*pivot_threshold > 0.0 && *pivot_threshold <= 1.0)) {
    throw dommel::SolverError("make_sparse_lu: the pivot threshold must be in (0, 1], got " +
                              std::to_string(*pivot_threshold));
  }
  switch (b) {
    case Backend::Eigen:
      return make_eigen_unless_replay_off(pivot_threshold, klu_replay);
// Klu and Auto share the same behaviour when KLU is available, so they
// fall through together; when it is not, each needs its own handling
// (Klu is an error, Auto falls back to Eigen). Written this way (rather
// than duplicating `return make_klu_sparse_lu(...);` in both cases) so the
// two case labels are never identical clones of each other.
#ifdef DOMMEL_HAS_KLU
    case Backend::Klu:
    case Backend::Auto:
      return make_klu_sparse_lu(pivot_threshold, klu_replay);
#else
    case Backend::Klu:
      throw dommel::SolverError(
          "make_sparse_lu: KLU backend requested but Dommel was built without KLU support "
          "(DOMMEL_WITH_KLU=OFF)");
    case Backend::Auto:
      return make_eigen_unless_replay_off(pivot_threshold, klu_replay);
#endif
  }
  throw dommel::SolverError("make_sparse_lu: unknown backend");
}

}  // namespace dommel::emt::detail
