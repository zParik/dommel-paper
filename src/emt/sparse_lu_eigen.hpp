#pragma once

#include "emt/sparse_lu.hpp"

#include <memory>
#include <optional>

namespace dommel::emt::detail {

/// Eigen::SparseLU-backed implementation, always available; the pivot
/// threshold as make_sparse_lu's (unset: Eigen's default).
[[nodiscard]] std::unique_ptr<SparseLu> make_eigen_sparse_lu(std::optional<double> pivot_threshold);

}  // namespace dommel::emt::detail
