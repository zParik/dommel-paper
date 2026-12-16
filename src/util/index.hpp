#pragma once

// The two checked-by-construction index conversions: a signed index to a
// container position and a container size to a signed index (Eigen's Index
// is std::ptrdiff_t). Callers use them instead of a static_cast so a narrowing
// or a sign change shows up as a type error at the call.

#include <concepts>
#include <cstddef>
#include <type_traits>

namespace dommel::util {

/// The position `i` names. The caller guarantees `i` >= 0.
[[nodiscard]] constexpr std::size_t uz(std::ptrdiff_t i) noexcept {
  return static_cast<std::size_t>(i);
}

/// The signed index of the position `i`, for an unsigned `i` only.
template <std::unsigned_integral T>
[[nodiscard]] constexpr std::ptrdiff_t ix(T i) noexcept {
  return static_cast<std::ptrdiff_t>(i);
}

/// The position of the enumerator `e` in an array indexed by its enumeration.
template <class E>
  requires std::is_enum_v<E>
[[nodiscard]] constexpr std::size_t index_of(E e) noexcept {
  return static_cast<std::size_t>(e);
}

}  // namespace dommel::util
