#pragma once

// A ring of a fixed number of doubles: sized once, filled with one value,
// then each push makes its value the newest and drops the oldest. The one
// ring the delay line of the RoCoF quotient (stl::RocofQuotient)
// and the trapezoid means of the
// frequency and voltage transducers (protection::TrapezoidMean)
// hold. cyber::History, indexed
// and refusing out-of-order pushes, is a different structure.

#include "dommel/errors.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace dommel::util {

class Ring {
 public:
  /// `size` >= 1 slots, all 0, the newest at the last slot so that the
  /// oldest is slot 0 (allocates: prepare() only). Error for 0 slots.
  void reset(std::size_t size) {
    if (size == 0) {
      throw Error("Ring: a ring of 0 slots");
    }
    slots_.assign(size, 0.0);
    newest_ = size - 1;
  }
  /// Every slot set to `x`: the constant history before the first push.
  void fill(double x) {
    std::ranges::fill(slots_, x);
  }
  /// `x` becomes the newest value; the oldest leaves.
  void push(double x) {
    newest_ = next(newest_);
    slots_.at(newest_) = x;
  }
  [[nodiscard]] double newest() const {
    return slots_.at(newest_);
  }
  [[nodiscard]] double oldest() const {
    return slots_.at(next(newest_));
  }
  /// The value `age` places after the oldest (0 the oldest, size() - 1 the
  /// newest).
  [[nodiscard]] double from_oldest(std::size_t age) const {
    const std::size_t slot = next(newest_) + age;
    return slots_.at(slot < slots_.size() ? slot : slot - slots_.size());
  }
  [[nodiscard]] std::size_t size() const {
    return slots_.size();
  }

 private:
  [[nodiscard]] std::size_t next(std::size_t i) const {
    return i + 1 == slots_.size() ? 0 : i + 1;
  }

  std::vector<double> slots_;
  std::size_t newest_ = 0;
};

}  // namespace dommel::util
