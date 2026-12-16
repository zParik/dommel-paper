#pragma once

#include <string_view>

namespace dommel {

/// Library version, taken from `project(dommel VERSION ...)` in CMakeLists.txt.
[[nodiscard]] std::string_view version() noexcept;

}  // namespace dommel
