#pragma once

// The shared-memory segment of ShmTransport (src/io/rt_shm.cpp), read by
// both ends of a link and by the transport tests, which forge segments of
// other versions and corrupt slots.
//
// The header prefix (magic, version, layout_bytes, ready) keeps its offsets
// in every version, so an attaching end can always tell a segment of
// another version from its own.
//
// Two processes use one Layout object through two mappings. The C++ memory
// model does not cover memory shared between processes; this code relies on
// two platform facts instead:
//  - Lifetime: the creator starts the Layout's lifetime with
//    std::construct_at on the fresh mapping (zero-filled by ftruncate) and
//    publishes it with ready (release). The attacher never constructs (that
//    would reset counters the creator may have advanced); it reads the
//    creator's object through its own mapping after ready (acquire).
//  - Address-freedom: the standard only recommends that lock-free atomics
//    be address-free ([atomics.lockfree], recommended practice). GCC and
//    Clang on Linux implement every always-lock-free atomic as instructions
//    on the object's bytes, with no per-address lock, so the counters work
//    through two mappings. The static_asserts below pin the lock-free
//    half; the transport tests map one segment twice in one process (two
//    addresses) and exchange through it, and the I/O-thread stress test
//    does so under contention.

#include "rt/frame.hpp"
#include "rt/spsc_ring.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace dommel::io::shm {

/// "DOMMELSH" read as a little-endian u64.
inline constexpr std::uint64_t kMagic = 0x48534C454D4D4F44ULL;
inline constexpr std::uint32_t kVersion = 1;
/// Slots per direction: a power of two (rt::SpscRing).
inline constexpr std::size_t kSlots = 256;

struct Slot {
  std::uint32_t bytes = 0;
  std::array<std::byte, rt::kMaxFrameBytes> data{};
};

struct Layout {
  std::uint64_t magic = 0;
  std::uint32_t version = 0;
  std::uint32_t layout_bytes = 0;  // sizeof(Layout): both ends must agree
  std::atomic<std::uint32_t> ready{0};
  rt::RingHeader to_controller;  // Dommel -> controller
  rt::RingHeader to_dommel;      // controller -> Dommel
  std::array<Slot, kSlots> to_controller_slots{};
  std::array<Slot, kSlots> to_dommel_slots{};
};

static_assert(std::atomic<std::uint32_t>::is_always_lock_free);
static_assert(std::is_trivially_copyable_v<Slot>);
// munmap ends the mapping without running a destructor.
static_assert(std::is_trivially_destructible_v<Layout>);
static_assert(sizeof(Layout) <= std::numeric_limits<std::uint32_t>::max());

}  // namespace dommel::io::shm
