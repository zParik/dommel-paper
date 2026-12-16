#pragma once

// Explicit little-endian byte order, independent of the host's.

#include <cstddef>
#include <cstdint>
#include <span>

namespace dommel::util {

inline void store_le64(std::span<std::byte, 8> out, std::uint64_t v) noexcept {
  for (std::size_t i = 0; i < 8; ++i) {
    out[i] = static_cast<std::byte>((v >> (8U * i)) & 0xFFU);
  }
}

[[nodiscard]] inline std::uint64_t load_le64(std::span<const std::byte, 8> in) noexcept {
  std::uint64_t v = 0;
  for (std::size_t i = 0; i < 8; ++i) {
    v |= std::to_integer<std::uint64_t>(in[i]) << (8U * i);
  }
  return v;
}

inline void store_le32(std::span<std::byte, 4> out, std::uint32_t v) noexcept {
  for (std::size_t i = 0; i < 4; ++i) {
    out[i] = static_cast<std::byte>((v >> (8U * i)) & 0xFFU);
  }
}

[[nodiscard]] inline std::uint32_t load_le32(std::span<const std::byte, 4> in) noexcept {
  std::uint32_t v = 0;
  for (std::size_t i = 0; i < 4; ++i) {
    v |= std::to_integer<std::uint32_t>(in[i]) << (8U * i);
  }
  return v;
}

}  // namespace dommel::util
