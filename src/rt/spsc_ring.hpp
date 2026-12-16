#pragma once

// Lock-free single-producer single-consumer ring (spec option B): one
// thread pushes, one pops. The counters and slots can live in shared memory
// (src/io/rt_shm.cpp). The standard only recommends that lock-free atomics
// be address-free; that the counters work across two mappings rests on what
// GCC and Clang do on Linux, stated and tested in src/io/rt_shm_layout.hpp.
// try_push/try_pop never allocate, block or make a system call.

#include "dommel/errors.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <string>
#include <type_traits>
#include <vector>

namespace dommel::rt {

inline constexpr std::size_t kCacheLineBytes = 64;

/// The ring's counters, each on its own cache line: head = next slot to
/// read (consumer), tail = next slot to write (producer).
struct RingHeader {
  alignas(kCacheLineBytes) std::atomic<std::uint64_t> head{0};
  alignas(kCacheLineBytes) std::atomic<std::uint64_t> tail{0};
};
static_assert(std::atomic<std::uint64_t>::is_always_lock_free);

template <class T>
  requires std::is_trivially_copyable_v<T>
class SpscRing {
 public:
  /// A view of `slots` (a power of two, >= 2) and their `header`; Error
  /// otherwise.
  SpscRing(RingHeader& header, std::span<T> slots)
      : header_(&header), slots_(slots), mask_(slots.size() - 1) {
    if (slots.size() < 2 || (slots.size() & mask_) != 0) {
      throw Error("SpscRing: capacity must be a power of two >= 2, got " +
                  std::to_string(slots.size()));
    }
  }

  [[nodiscard]] bool try_push(const T& item) noexcept {
    const std::uint64_t tail = header_->tail.load(std::memory_order_relaxed);
    const std::uint64_t head = header_->head.load(std::memory_order_acquire);
    if (tail - head == slots_.size()) {
      return false;
    }
    slot(tail) = item;
    header_->tail.store(tail + 1, std::memory_order_release);
    return true;
  }

  [[nodiscard]] bool try_pop(T& item) noexcept {
    const std::uint64_t head = header_->head.load(std::memory_order_relaxed);
    const std::uint64_t tail = header_->tail.load(std::memory_order_acquire);
    if (head == tail) {
      return false;
    }
    item = slot(head);
    header_->head.store(head + 1, std::memory_order_release);
    return true;
  }

  [[nodiscard]] std::size_t capacity() const noexcept {
    return slots_.size();
  }

 private:
  // The index is masked into range, so the unchecked access is in bounds.
  [[nodiscard]] T& slot(std::uint64_t counter) noexcept {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
    return slots_[counter & mask_];
  }

  RingHeader* header_;
  std::span<T> slots_;
  std::size_t mask_;
};

/// A ring with its own storage, allocated at construction (in-process
/// links; the rings of a session are built before prepare()).
template <class T>
class OwnedRing {
 public:
  explicit OwnedRing(std::size_t capacity)
      : header_(std::make_unique<RingHeader>()), slots_(capacity), ring_(*header_, slots_) {}
  [[nodiscard]] SpscRing<T>& ring() noexcept {
    return ring_;
  }

 private:
  std::unique_ptr<RingHeader> header_;
  std::vector<T> slots_;
  SpscRing<T> ring_;
};

}  // namespace dommel::rt
