#pragma once

// SHA-256 of a byte span, from FIPS 180-4 (Secure Hash Standard, August
// 2015): section 4.1.2 (the functions Ch, Maj, Sigma0, Sigma1, sigma0,
// sigma1), section 4.2.2 (the constants K), section 5.1.1 (padding),
// section 5.3.3 (the initial hash value), section 6.2.2 (the computation).
// Pure: the digest depends on the bytes alone, nothing is allocated beyond
// the stack, and the result is the same on every platform (all arithmetic is
// on std::uint32_t, modulo 2^32). Used for the byte hashes of manifests
// and of file lists.

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>

namespace dommel::util {

inline constexpr std::size_t kSha256DigestBytes = 32;

using Sha256Digest = std::array<std::uint8_t, kSha256DigestBytes>;

/// The SHA-256 digest of `bytes`.
[[nodiscard]] Sha256Digest sha256(std::span<const std::byte> bytes) noexcept;

/// `digest` as 64 lowercase hexadecimal digits, the form `sha256sum` prints.
[[nodiscard]] std::string to_hex(const Sha256Digest& digest);

/// The SHA-256 of the bytes of `text`, as 64 lowercase hexadecimal digits.
[[nodiscard]] std::string sha256_hex(std::string_view text);

}  // namespace dommel::util
