#include "util/sha256.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>

namespace dommel::util {

namespace {

constexpr std::size_t kBlockBytes = 64;
constexpr std::size_t kWordBytes = 4;
// FIPS 180-4 section 6.2.2 step 1: the first 16 words of the schedule are the
// block's own.
constexpr std::size_t kBlockWords = kBlockBytes / kWordBytes;
constexpr std::size_t kScheduleWords = 64;
constexpr std::size_t kStateWords = 8;
constexpr std::size_t kLengthBytes = 8;

// FIPS 180-4 section 5.3.3: the first 32 bits of the fractional parts of the
// square roots of the first 8 primes.
constexpr std::array<std::uint32_t, kStateWords> kInitialState = {
    0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U, 0xa54ff53aU,
    0x510e527fU, 0x9b05688cU, 0x1f83d9abU, 0x5be0cd19U,
};

// FIPS 180-4 section 4.2.2: the first 32 bits of the fractional parts of the
// cube roots of the first 64 primes.
constexpr std::array<std::uint32_t, kScheduleWords> kRoundConstants = {
    0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U, 0x3956c25bU, 0x59f111f1U, 0x923f82a4U,
    0xab1c5ed5U, 0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U, 0x72be5d74U, 0x80deb1feU,
    0x9bdc06a7U, 0xc19bf174U, 0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU, 0x2de92c6fU,
    0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU, 0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U,
    0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U, 0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU,
    0x53380d13U, 0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U, 0xa2bfe8a1U, 0xa81a664bU,
    0xc24b8b70U, 0xc76c51a3U, 0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U, 0x19a4c116U,
    0x1e376c08U, 0x2748774cU, 0x34b0bcb5U, 0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
    0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U, 0x90befffaU, 0xa4506cebU, 0xbef9a3f7U,
    0xc67178f2U,
};

using State = std::array<std::uint32_t, kStateWords>;

// Section 4.1.2 (4.2 to 4.7); rotr is the circular right shift ROTR^n.
constexpr std::uint32_t rotr(std::uint32_t x, int n) noexcept {
  return std::rotr(x, n);
}
constexpr std::uint32_t ch(std::uint32_t x, std::uint32_t y, std::uint32_t z) noexcept {
  return (x & y) ^ (~x & z);
}
constexpr std::uint32_t maj(std::uint32_t x, std::uint32_t y, std::uint32_t z) noexcept {
  return (x & y) ^ (x & z) ^ (y & z);
}
constexpr std::uint32_t big_sigma0(std::uint32_t x) noexcept {
  return rotr(x, 2) ^ rotr(x, 13) ^ rotr(x, 22);
}
constexpr std::uint32_t big_sigma1(std::uint32_t x) noexcept {
  return rotr(x, 6) ^ rotr(x, 11) ^ rotr(x, 25);
}
constexpr std::uint32_t small_sigma0(std::uint32_t x) noexcept {
  return rotr(x, 7) ^ rotr(x, 18) ^ (x >> 3U);
}
constexpr std::uint32_t small_sigma1(std::uint32_t x) noexcept {
  return rotr(x, 17) ^ rotr(x, 19) ^ (x >> 10U);
}

std::uint32_t load_big_endian(const std::byte* p) noexcept {
  return (std::to_integer<std::uint32_t>(p[0]) << 24U) |
         (std::to_integer<std::uint32_t>(p[1]) << 16U) |
         (std::to_integer<std::uint32_t>(p[2]) << 8U) | std::to_integer<std::uint32_t>(p[3]);
}

// Section 6.2.2 steps 1 to 4 for one 64-byte block at `block`.
void process_block(State& state, const std::byte* block) noexcept {
  std::array<std::uint32_t, kScheduleWords> w{};
  for (std::size_t t = 0; t < kBlockWords; ++t) {
    w[t] = load_big_endian(block + kWordBytes * t);
  }
  for (std::size_t t = kBlockWords; t < kScheduleWords; ++t) {
    w[t] = small_sigma1(w[t - 2]) + w[t - 7] + small_sigma0(w[t - 15]) + w[t - 16];
  }
  State v = state;
  for (std::size_t t = 0; t < kScheduleWords; ++t) {
    const std::uint32_t t1 =
        v[7] + big_sigma1(v[4]) + ch(v[4], v[5], v[6]) + kRoundConstants[t] + w[t];
    const std::uint32_t t2 = big_sigma0(v[0]) + maj(v[0], v[1], v[2]);
    v[7] = v[6];
    v[6] = v[5];
    v[5] = v[4];
    v[4] = v[3] + t1;
    v[3] = v[2];
    v[2] = v[1];
    v[1] = v[0];
    v[0] = t1 + t2;
  }
  for (std::size_t i = 0; i < kStateWords; ++i) {
    state[i] += v[i];
  }
}

// Section 5.1.1: the message's tail (fewer than 64 bytes), a 1 bit, zeros,
// and the message length in bits as a 64-bit big-endian number, filling one
// or two blocks. `tail` has room for two blocks.
std::size_t pad_tail(std::array<std::byte, 2 * kBlockBytes>& tail, std::size_t tail_bytes,
                     std::uint64_t message_bytes) noexcept {
  tail[tail_bytes] = std::byte{0x80};
  const std::size_t blocks = tail_bytes + 1 + kLengthBytes <= kBlockBytes ? 1 : 2;
  const std::size_t end = blocks * kBlockBytes;
  std::fill(tail.begin() + static_cast<std::ptrdiff_t>(tail_bytes) + 1, tail.begin() + end,
            std::byte{0});
  const std::uint64_t bits = message_bytes * 8U;
  for (std::size_t i = 0; i < kLengthBytes; ++i) {
    tail[end - 1 - i] = static_cast<std::byte>((bits >> (8U * i)) & 0xffU);
  }
  return blocks;
}

}  // namespace

Sha256Digest sha256(std::span<const std::byte> bytes) noexcept {
  State state = kInitialState;
  const std::size_t full_blocks = bytes.size() / kBlockBytes;
  for (std::size_t b = 0; b < full_blocks; ++b) {
    process_block(state, bytes.data() + b * kBlockBytes);
  }
  const std::size_t tail_bytes = bytes.size() - full_blocks * kBlockBytes;
  std::array<std::byte, 2 * kBlockBytes> tail{};
  std::copy_n(bytes.data() + full_blocks * kBlockBytes, tail_bytes, tail.begin());
  const std::size_t tail_blocks = pad_tail(tail, tail_bytes, bytes.size());
  for (std::size_t b = 0; b < tail_blocks; ++b) {
    process_block(state, tail.data() + b * kBlockBytes);
  }
  Sha256Digest digest{};
  for (std::size_t i = 0; i < kStateWords; ++i) {
    for (std::size_t k = 0; k < kWordBytes; ++k) {
      digest[kWordBytes * i + k] = static_cast<std::uint8_t>((state[i] >> (24U - 8U * k)) & 0xffU);
    }
  }
  return digest;
}

std::string to_hex(const Sha256Digest& digest) {
  constexpr std::string_view kDigits = "0123456789abcdef";
  std::string hex;
  hex.reserve(2 * kSha256DigestBytes);
  for (const std::uint8_t byte : digest) {
    hex.push_back(kDigits[byte >> 4U]);
    hex.push_back(kDigits[byte & 0x0fU]);
  }
  return hex;
}

std::string sha256_hex(std::string_view text) {
  return to_hex(sha256(std::as_bytes(std::span(text.data(), text.size()))));
}

}  // namespace dommel::util
