#pragma once

// The streaming robustness operators:
// the count rule of a duration on the common grid; the single-sided
// extremum queue (a G over a window is its minimum, an F its maximum), in the
// order expire, pop, push, so a ring of the window's capacity never overflows;
// the running extremum an outer range keeps; the delay line of the RoCoF
// quotient. Every buffer is sized by reset() (prepare() only); nothing here
// allocates afterwards.

#include "util/ring.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace dommel::stl {

/// The samples n(T) of a duration `t_s` >= 0 on the grid `h_s`:
/// k = round(T / H) when |T - k H| <= max(1e-9 H, 4 ulp(T)), the engines'
/// off-grid tolerance (src/emt/grid_time.hpp), else ceil(T / H). A duration
/// is never shortened by the grid: n(T) H >= T up to the tolerance. `Error`
/// when T or H is not admissible, or when T / H is not below 2^52.
[[nodiscard]] std::size_t duration_samples(double t_s, double h_s);

/// Which extremum a queue or a running value keeps: Min for G, Max for F.
enum class Extremum : std::uint8_t { Min, Max };

/// The sliding-window extremum queue over the last `window` samples (window >=
/// 2; a window of one sample is the predicate itself and needs none).
/// Each entry is the pair (index, value), 16
/// B, so no input buffer is kept. Per sample k, in this order: expire(k) (step
/// 1: the front leaves when its index is below k - window + 1), then, for a
/// sample that is not masked, push(k, x) (step 2: pop the back entries x
/// strictly dominates, > x for Min, < x for Max; step 3: append). Invariant
/// after push: indices increasing, values monotone (equal values kept), all in
/// [k - window + 1, k]; so at most `window` entries, and the front is the
/// window's extremum at the earliest sample that attains it (the tie rule for
/// the binding sample). A
/// push past the capacity would break the invariant and throws Error naming it
/// (asserted, not handled).
class ExtremumQueue {
 public:
  struct Entry {
    std::size_t index = 0;
    double value = 0.0;
  };
  static constexpr std::size_t kEntryBytes = sizeof(Entry);

  /// The ring for `window` entries (allocates: prepare() only); empty.
  void reset(Extremum kind, std::size_t window);
  /// Empty, capacity kept (the start of a run).
  void clear();
  void expire(std::size_t k);
  void push(std::size_t k, double x);
  /// Sample k that is not masked, in the queue's order: expire(k), then
  /// push(k, x). Every caller goes through here, so the order is written
  /// once.
  void advance(std::size_t k, double x) {
    expire(k);
    push(k, x);
  }
  [[nodiscard]] bool empty() const {
    return size_ == 0;
  }
  [[nodiscard]] std::size_t size() const {
    return size_;
  }
  [[nodiscard]] std::size_t window() const {
    return window_;
  }
  /// The window's extremum (the front's value); the queue must not be empty.
  [[nodiscard]] double front() const;
  /// The earliest index in the window that attains front(); the queue must
  /// not be empty.
  [[nodiscard]] std::size_t front_index() const;
  /// Entry `i` counted from the front (the invariant's test).
  [[nodiscard]] Entry at(std::size_t i) const;

 private:
  [[nodiscard]] std::size_t slot(std::size_t i) const;
  [[nodiscard]] bool dominated_by(double back, double x) const;

  std::vector<Entry> ring_;
  std::size_t head_ = 0;
  std::size_t size_ = 0;
  std::size_t window_ = 0;
  Extremum kind_ = Extremum::Min;
};

/// The extremum of every value added, with the index of the first one that
/// attains it (a later equal value does not move it) and that value's sample
/// (the binding sample: where inside its window the value was attained): an
/// outer range's G (Min) or F (Max).
class RunningExtremum {
 public:
  void reset(Extremum kind);
  void add(std::size_t index, double x, std::size_t sample);
  [[nodiscard]] bool present() const {
    return present_;
  }
  [[nodiscard]] double value() const {
    return value_;
  }
  [[nodiscard]] std::size_t index() const {
    return index_;
  }
  [[nodiscard]] std::size_t sample() const {
    return sample_;
  }

 private:
  Extremum kind_ = Extremum::Min;
  bool present_ = false;
  double value_ = 0.0;
  std::size_t index_ = 0;
  std::size_t sample_ = 0;
};

/// The RoCoF quotient on a frequency
/// signal f sampled on the common grid: r_j = (f_j - f_{j-n}) / (n H), n =
/// n(T_r), on a delay line of n + 1 values filled at sample 0 with f_0, so r is
/// exactly 0 there.
/// A masked f (a tripped device's; a bus frequency's) is
/// skipped, and r_j is formed only while its window [j - n, j] holds no skipped
/// sample: the gap rule, here and nowhere else. The one definition the RoCoF
/// template (src/stl/monitor.cpp) and the inverter relay's RoCoF element
/// (src/protection/relay.cpp) evaluate.
class RocofQuotient {
 public:
  /// The delay line for `n_r` >= 1 samples of `h_s` (allocates: prepare()
  /// only).
  void reset(std::size_t n_r, double h_s);
  /// Sample j of a present f (consecutive from 0, skipped ones included):
  /// r_j, or none while [j - n, j] holds a skipped sample.
  std::optional<double> sample(std::size_t j, double f);
  /// A sample of f that is masked: it restarts the count of present
  /// samples, so no quotient forms until n + 1 present ones have refilled
  /// the whole line (which is why the line itself needs no placeholder).
  void skip();
  /// The bytes reset() sizes for `n_r`.
  [[nodiscard]] static std::size_t bytes(std::size_t n_r) {
    return (n_r + 1) * sizeof(double);
  }

 private:
  util::Ring line_;          // the last n + 1 values of f: after push(f_j), oldest() is f_{j-n}
  double span_s_ = 0.0;      // n H
  std::size_t n_ = 0;        // n
  std::size_t present_ = 0;  // present samples in a row, at most n + 1
};

}  // namespace dommel::stl
