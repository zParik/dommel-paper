#pragma once

#include <cstdint>

namespace dommel::emt {

/// Sparse LU backend. Auto picks KLU when Dommel was built with it, else Eigen.
enum class Backend : std::uint8_t { Auto, Eigen, Klu };

}  // namespace dommel::emt
