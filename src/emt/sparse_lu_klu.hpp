#pragma once

#include "emt/sparse_lu.hpp"

#include <memory>
#include <optional>

namespace dommel::emt::detail {

/// SuiteSparse KLU-backed implementation. Only defined (in sparse_lu_klu.cpp)
/// when Dommel is built with DOMMEL_WITH_KLU; callers must guard with
/// #ifdef DOMMEL_HAS_KLU. The pivot threshold and `replay` as
/// make_sparse_lu's pivot_threshold (unset: KLU's default) and klu_replay.
[[nodiscard]] std::unique_ptr<SparseLu> make_klu_sparse_lu(std::optional<double> pivot_threshold,
                                                           bool replay);

}  // namespace dommel::emt::detail
