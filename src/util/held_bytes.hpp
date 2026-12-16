#pragma once

// The bytes a std::vector's buffer holds, for the memory counts that check
// a model's buffers against their stated size.

#include <cstddef>
#include <vector>

namespace dommel::util {

/// v.capacity() * sizeof(T): what the buffer holds, not what it uses.
template <class T>
[[nodiscard]] std::size_t held_bytes(const std::vector<T>& v) {
  return v.capacity() * sizeof(T);
}

}  // namespace dommel::util
