#include "stl/operators.hpp"

#include "dommel/errors.hpp"

#include "emt/grid_time.hpp"
#include "util/finite_checks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>

namespace dommel::stl {

std::size_t duration_samples(double t_s, double h_s) {
  if (!util::is_nonnegative_finite(t_s) || !util::is_positive_finite(h_s)) {
    throw Error(
        std::format("duration_samples: needs T >= 0 and H > 0, both finite, got T = {} s, "
                    "H = {} s",
                    t_s, h_s));
  }
  // Below 2^52 every ratio rounds to its count exactly; at or above it the
  // casts below could leave std::size_t's range, which is undefined.
  if (!(t_s / h_s < emt::detail::kMaxWholeMultiple)) {
    throw Error(
        std::format("duration_samples: T / H = {} must lie below 2^52 = {}, got T = {} s, "
                    "H = {} s",
                    t_s / h_s, emt::detail::kMaxWholeMultiple, t_s, h_s));
  }
  if (!emt::detail::is_off_grid(t_s, h_s)) {
    return emt::detail::snap_step(t_s, h_s);
  }
  return static_cast<std::size_t>(std::ceil(t_s / h_s));
}

// Per-sample code below indexes with operator[]: every index is a ring slot
// below the size reset() fixed.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void ExtremumQueue::reset(Extremum kind, std::size_t window) {
  if (window < 2) {
    throw Error(
        std::format("ExtremumQueue: a window of {} sample(s) needs no queue (the operator "
                    "is the predicate itself)",
                    window));
  }
  kind_ = kind;
  window_ = window;
  ring_.assign(window, Entry{});
  clear();
}

void ExtremumQueue::clear() {
  head_ = 0;
  size_ = 0;
}

std::size_t ExtremumQueue::slot(std::size_t i) const {
  const std::size_t s = head_ + i;
  return s < window_ ? s : s - window_;
}

// Strictly: an equal back entry is older and stays, so the front is the
// earliest sample that attains the extremum.
bool ExtremumQueue::dominated_by(double back, double x) const {
  return kind_ == Extremum::Min ? back > x : back < x;
}

void ExtremumQueue::expire(std::size_t k) {
  // The front leaves when index < k - window + 1, written without the
  // subtraction so that k < window - 1 needs no special case.
  if (size_ != 0 && ring_[head_].index + window_ <= k) {
    head_ = slot(1);
    --size_;
  }
}

void ExtremumQueue::push(std::size_t k, double x) {
  while (size_ != 0 && dominated_by(ring_[slot(size_ - 1)].value, x)) {
    --size_;
  }
  if (size_ == window_) {
    // expire, then pop, then push.
    throw Error(std::format(
        "ExtremumQueue: a push at index {} would hold {} entries in a window of {} samples, which "
        "the size of the window excludes",
        k, size_ + 1, window_));
  }
  ring_[slot(size_)] = Entry{.index = k, .value = x};
  ++size_;
}

double ExtremumQueue::front() const {
  if (size_ == 0) {
    throw Error("ExtremumQueue::front: the queue is empty");
  }
  return ring_[head_].value;
}

std::size_t ExtremumQueue::front_index() const {
  if (size_ == 0) {
    throw Error("ExtremumQueue::front_index: the queue is empty");
  }
  return ring_[head_].index;
}

ExtremumQueue::Entry ExtremumQueue::at(std::size_t i) const {
  if (i >= size_) {
    throw Error(std::format("ExtremumQueue::at: entry {} of {}", i, size_));
  }
  return ring_[slot(i)];
}

void RunningExtremum::reset(Extremum kind) {
  kind_ = kind;
  present_ = false;
  value_ = 0.0;
  index_ = 0;
  sample_ = 0;
}

void RunningExtremum::add(std::size_t index, double x, std::size_t sample) {
  const bool better = kind_ == Extremum::Min ? x < value_ : x > value_;
  if (!present_ || better) {
    present_ = true;
    value_ = x;
    index_ = index;
    sample_ = sample;
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void RocofQuotient::reset(std::size_t n_r, double h_s) {
  if (n_r == 0) {
    throw Error("RocofQuotient: a quotient over 0 samples (T_r must hold at least one step)");
  }
  line_.reset(n_r + 1);
  span_s_ = static_cast<double>(n_r) * h_s;
  n_ = n_r;
  present_ = 0;
}

// Sample 0's fill stands for the history before t = 0, n + 1 present
// samples. After a skip at s, r_j reads f_{j-n} .. f_j, all present, from
// j = s + n + 1 on.
std::optional<double> RocofQuotient::sample(std::size_t j, double f) {
  if (j == 0) {
    line_.fill(f);
    present_ = n_ + 1;
  } else {
    line_.push(f);
    present_ = std::min(present_ + 1, n_ + 1);
  }
  if (present_ <= n_) {
    return std::nullopt;
  }
  return (f - line_.oldest()) / span_s_;
}

void RocofQuotient::skip() {
  present_ = 0;
}

}  // namespace dommel::stl
