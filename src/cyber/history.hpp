#pragma once

// The accepted samples a delay or a replay reads.
// The bank pushes the tap's input x after each solve with an
// on-grid target n, for n = 0 (the initial row, at prepare()), 1, 2, ...,
// and never after a half step or a candidate: what a History holds is then
// the same whatever a solve's iterations did. A delay keeps the last
// `capacity` samples in a ring (the Bergeron line's rule,
// src/emt/circuit.hpp); a replay keeps the samples of its source window,
// first ... first + count - 1, and ignores the others. The buffer is sized
// by the factory, before the time loop; push() and at() never allocate.

#include "dommel/errors.hpp"

#include <cstddef>
#include <cstdint>
#include <format>
#include <vector>

namespace dommel::cyber {

class History {
 public:
  /// Holds nothing (the classes that read no history); at() throws.
  History() = default;

  /// A delay's ring of the last `capacity` (>= 1) samples. A read before
  /// sample 0 returns sample 0, the steady state the run starts from.
  [[nodiscard]] static History ring(std::size_t capacity) {
    return {capacity, 0, true};
  }

  /// A replay's source: samples first ... first + count - 1 (first >= 0,
  /// count >= 1).
  [[nodiscard]] static History record(std::int64_t first, std::size_t count) {
    return {count, first, false};
  }

  /// Sample `n` of the tap's input, the value accepted by the solve with
  /// target n. `Error` unless n is the next sample (0 first, then each once,
  /// in order): the bank writes accepted full-step samples only.
  void push(std::int64_t n, double x) {
    if (n != newest_ + 1) {
      throw Error(
          std::format("cyber::History: sample {} pushed after sample {}; samples are the accepted "
                      "full-step solves, each once and in order",
                      n, newest_));
    }
    newest_ = n;
    if (n == 0) {
      x0_ = x;
    }
    if (sliding_) {
      buf_[slot(n)] = x;
    } else if (n >= first_ && n - first_ < size()) {
      buf_[slot(n)] = x;
    }
  }

  /// Sample `i`: an accepted one (after the first push, i at most the newest),
  /// inside what the History keeps. `Error` naming the invariant otherwise: a
  /// read of a sample not yet accepted is a read of the current solve, which
  /// causality forbids, and a read before x_0 is
  /// pushed has no value to return.
  [[nodiscard]] double at(std::int64_t i) const {
    if (newest_ < 0) {
      throw Error(std::format(
          "cyber::History: read of sample {} before any sample was pushed (the newest is {}); "
          "the bank pushes x_0 in prepare(), before the first solve",
          i, newest_));
    }
    if (i > newest_) {
      throw Error(std::format(
          "cyber::History: read of sample {} with sample {} the newest accepted; a delay or "
          "a replay reads accepted samples only",
          i, newest_));
    }
    if (sliding_ && i < 0) {
      return x0_;
    }
    const bool kept = sliding_ ? i > newest_ - size() : i >= first_ && i - first_ < size();
    if (!kept) {
      throw Error(std::format(
          "cyber::History: sample {} is outside what the history keeps ({} {} samples, the "
          "newest {}); its size is fixed when the history is built",
          i, sliding_ ? "the last" : "from the source window's first sample on,", buf_.size(),
          newest_));
    }
    return buf_[slot(i)];
  }

  /// The number of samples the History keeps (its bytes are 8 per sample).
  [[nodiscard]] std::size_t capacity() const {
    return buf_.size();
  }

 private:
  History(std::size_t count, std::int64_t first, bool sliding)
      : buf_(count, 0.0), first_(first), sliding_(sliding) {
    if (count == 0 || first < 0) {
      throw Error(
          std::format("cyber::History: {} samples from sample {}; a history keeps at "
                      "least one sample from a sample at or after 0",
                      count, first));
    }
  }

  [[nodiscard]] std::int64_t size() const {
    return static_cast<std::int64_t>(buf_.size());
  }

  [[nodiscard]] std::size_t slot(std::int64_t i) const {
    return static_cast<std::size_t>(sliding_ ? i % size() : i - first_);
  }

  std::vector<double> buf_;
  std::int64_t first_ = 0;
  bool sliding_ = false;
  std::int64_t newest_ = -1;
  double x0_ = 0.0;
};

}  // namespace dommel::cyber
