#pragma once

// The monitors' fidelity trace: what
// the scoring verifier reads from one run of one level. At every judged instant
// (every `stride`-th sample of the monitor's grid, the record step s_0 of the
// coarsest level) it holds each monitor signal's value and presence, the
// one-cycle phasor (re, im) of each phase of every bus an envelope reads, and,
// over the samples since the previous judged instant, whether each signal was
// masked or present at some sample, whether each switch flag (an inverter's
// limiter, dip, block and hold flags) was on or off at some sample, and the
// flag's change word (where its first change in the row lies, its state at the
// row, a second change). The rows are sized by allocate(), after the bound
// kMaxFidelityBytes; sample() allocates nothing.

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string>
#include <vector>

namespace dommel::stl {

/// The bound on one run's fidelity trace [B]: 64 MiB, the monitors' own
/// kMaxMonitorBytes, refused before any row is sized, naming the need and
/// the limit. The verifier holds at most three levels' traces at once.
inline constexpr std::size_t kMaxFidelityBytes = std::size_t{64} << 20;

/// How the verifier forms the interval of a signal the tree reads:
/// Smooth, from the signal's own differences between levels (a
/// frequency mean, a bus frequency, the signed RoCoF quotient); EnvelopeMin
/// and EnvelopeMax, vt_fund_min and vt_fund_max of a bus from its phases'
/// phasors; Unsupported, a derived signal the verifier does not bound (the
/// damping template's centre-of-inertia deviation and margin).
enum class TraceRule : std::uint8_t { Smooth, EnvelopeMin, EnvelopeMax, Unsupported };

/// One monitor signal as the trace and the verifier see it: its rule, the
/// phase slot of its bus (envelope rules), the samples of the monitor's grid
/// its value reads (its transducer's window, plus a RoCoF quotient's), its
/// operand (a derived signal's, else kNone), its specification, whether a
/// tree predicate reads it, and its label.
struct TraceSignal {
  static constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
  TraceRule rule = TraceRule::Smooth;
  std::size_t phase_slot = kNone;
  std::size_t read_window = 0;
  std::size_t operand = kNone;
  std::size_t spec = kNone;
  bool predicate = false;
  std::string label = {};
};

/// The state bits of a signal or a flag at a row: present at the row (a
/// signal), and over the samples since the previous row, seen absent
/// (masked) or present (a signal), seen off or on (a flag).
inline constexpr std::uint8_t kPresentAtRow = 1;
inline constexpr std::uint8_t kSeenAbsent = 2;
inline constexpr std::uint8_t kSeenPresent = 4;
inline constexpr std::uint8_t kSeenOff = 2;
inline constexpr std::uint8_t kSeenOn = 4;

/// A flag's change word at a row: bits 0 to 13 the offset, in
/// samples after the previous row's sample (1 to the stride), of the first
/// sample whose flag value differs from the sample before it, 0 when no
/// sample of the row changes it; bit 14 the flag on at the row's own
/// sample; bit 15 a second change in the row. What locates a switch in time
/// on the run's own step, so that one physical switch is matched across
/// grids of different strides, which the seen bits cannot do.
inline constexpr std::uint16_t kChangeOffsetMask = 0x3FFF;
inline constexpr std::uint16_t kOnAtRow = 0x4000;
inline constexpr std::uint16_t kChangedAgain = 0x8000;
/// The largest stride a change word's offset holds.
inline constexpr std::size_t kMaxChangeStride = kChangeOffsetMask;

[[nodiscard]] constexpr std::size_t change_offset(std::uint16_t word) {
  return static_cast<std::size_t>(word & kChangeOffsetMask);
}
[[nodiscard]] constexpr bool on_at_row(std::uint16_t word) {
  return (word & kOnAtRow) != 0;
}
[[nodiscard]] constexpr bool changed_again(std::uint16_t word) {
  return (word & kChangedAgain) != 0;
}

/// The phasor parts of one bus at one row: re, im of phases a, b, c.
inline constexpr std::size_t kPhaseParts = 6;

/// What a trace records, fixed by the monitor's build: the stride, the
/// monitor's last sample n_H, the signals, the phase sources (one pointer
/// to kPhaseParts doubles per slot), the flag sources and the monitor's
/// first event sample (the earliest fault onset, clearing or perturbation
/// edge of the run, on the monitor's grid; n_H + 1 when none).
struct TraceLayout {
  std::size_t stride = 0;
  std::size_t last_sample = 0;
  std::vector<TraceSignal> signals = {};
  std::vector<const double*> phases = {};
  std::vector<std::string> phase_labels = {};
  std::vector<const double*> flags = {};
  std::vector<std::string> flag_labels = {};
  std::size_t first_event_sample = 0;
};

class FidelityTrace {
 public:
  /// Off: records nothing, holds nothing.
  FidelityTrace() = default;
  /// The layout of a run's trace; nothing sized yet. Error for a stride of
  /// 0 or above kMaxChangeStride, or a last sample that is not a multiple
  /// of the stride (the judged instants end on the run's last sample).
  explicit FidelityTrace(TraceLayout layout);

  [[nodiscard]] bool on() const {
    return layout_.stride != 0;
  }
  /// The rows (n_H / stride + 1) and their bytes, before allocate().
  [[nodiscard]] std::size_t rows() const;
  [[nodiscard]] std::size_t bytes() const;
  /// Sizes the rows (allocates), every value 0.
  void allocate();
  /// Sample j of the monitor's grid with the monitor's signal values and
  /// presence, in order from j = 0: a row at every j that is a multiple of
  /// the stride. Allocates nothing.
  void sample(std::size_t j, std::span<const double> value, std::span<const std::uint8_t> present);
  /// The same trace without its sources (the phases' and the flags' pointers
  /// nulled): what a run's record keeps after its simulator is gone.
  [[nodiscard]] FidelityTrace detached() const;

  [[nodiscard]] const TraceLayout& layout() const {
    return layout_;
  }
  [[nodiscard]] std::size_t signals() const {
    return layout_.signals.size();
  }
  [[nodiscard]] std::size_t phase_slots() const {
    return layout_.phases.size();
  }
  [[nodiscard]] std::size_t flags() const {
    return layout_.flags.size();
  }
  /// The first row at or after the first event: the rows before it are the
  /// pre-event window of the floor eps.
  [[nodiscard]] std::size_t first_event_row() const;
  /// The rows recorded so far (rows() once the run ended).
  [[nodiscard]] std::size_t recorded() const {
    return recorded_;
  }

  /// Every row's values and states, row-major, sized by allocate() and never
  /// moved after it: what a display thread reads below recorded().
  /// Null before allocate().
  [[nodiscard]] const double* value_data() const {
    return value_.empty() ? nullptr : value_.data();
  }
  [[nodiscard]] const std::uint8_t* state_data() const {
    return state_.empty() ? nullptr : state_.data();
  }

  [[nodiscard]] std::span<const double> values(std::size_t row) const;
  [[nodiscard]] std::span<const std::uint8_t> states(std::size_t row) const;
  [[nodiscard]] std::span<const double, kPhaseParts> phases(std::size_t row,
                                                            std::size_t slot) const;
  [[nodiscard]] std::span<const std::uint8_t> flag_states(std::size_t row) const;
  /// Each flag's change word at `row` (kChangeOffsetMask, kOnAtRow,
  /// kChangedAgain).
  [[nodiscard]] std::span<const std::uint16_t> flag_changes(std::size_t row) const;

 private:
  void check_row(std::size_t row) const;
  void note_flags(std::size_t j);

  TraceLayout layout_;
  std::vector<double> value_;
  std::vector<std::uint8_t> state_;
  std::vector<double> phase_;
  std::vector<std::uint8_t> flag_state_;
  std::vector<std::uint16_t> flag_change_;
  std::vector<std::uint8_t> pending_state_;
  std::vector<std::uint8_t> pending_flag_;
  std::vector<std::uint16_t> pending_change_;
  std::vector<std::uint8_t> last_on_;  // each flag at the previous sample
  std::size_t recorded_ = 0;
};

}  // namespace dommel::stl
