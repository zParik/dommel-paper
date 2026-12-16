#pragma once

// The injector maps, one implementation sampled by
// both engines: an Injector turns its parameters into snapped step indices
// once, at construction (the bank's prepare()), and from then on computes the
// tap of each solve from integers and accepted history only: the solve's target
// index in half steps P = 2p (n + 1 for the full step of step n, n + 1/2 for an
// event step's first half step, so P = 2n + 2 and 2n + 1), never a time double.
// Nothing here allocates after construction, calls a
// transcendental function or draws a random number. The taps themselves are
// installed by the engines' banks.

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"

#include "cyber/history.hpp"
#include "cyber/tap.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::cyber {

/// One history's samples at most: 2^22 doubles, 32 MiB, which hold
/// 174.8 s of delay at h = 1/24000 s.
inline constexpr std::size_t kMaxInjectorHistorySamples = std::size_t{1} << 22U;

/// The bytes of one run's injectors at most: their
/// histories plus the alternate chains of the parameter changes. A choice
/// from a 12 GiB memory cap on a batch: 12 runs at the limit hold
/// 1.5 GiB, an eighth of it.
inline constexpr std::size_t kMaxInjectorBankBytes = std::size_t{128} << 20U;

/// The injectors of one run at most: a choice that
/// holds one injector on every tap of the 39-bus case (ten machines with
/// four taps each, and ten chain taps per inverter for up to twenty
/// inverters) and bounds the prepare()-time overlap check at
/// 256 x 255 / 2 = 32640 pairs and each solve's loops at 256 injectors.
inline constexpr std::size_t kMaxInjectors = 256;

/// The fewest snapping steps a trapezoid window's edge spans:
/// at the common step H of a paired run the
/// edge's derivative then has its main lobe, 90.3 % of its energy, below
/// 1 / (4 H), the lower half of the RMS run's Nyquist band.
inline constexpr std::int64_t kMinRiseSteps = 4;

/// Whether class `c` takes a rise (`Params::rise_s`): the offsets of the
/// trapezoid window, bias, set-point and ramp,
/// and the parameter change, whose rise is for `pll.kp` and `pll.ki` alone
/// (validate() refuses it on any other field).
[[nodiscard]] constexpr bool takes_rise(Class c) {
  return c == Class::Bias || c == Class::SetPoint || c == Class::Ramp || c == Class::Parameter;
}

/// The fields a parameter change's rise may act on: the
/// PLL's gains, which the alternate PLL interpolates per solve.
[[nodiscard]] bool takes_gain_rise(std::string_view field);

/// The grid a run snaps its injectors' times on: a property of the run, not of the case
/// file.
struct Grid {
  double dt_s = 0.0;        ///< the run's own step Delta
  std::size_t n_steps = 0;  ///< the run's step count
  double snap_s = 0.0;      ///< G: the common step H in a paired run, else dt_s
  std::int64_t m = 1;       ///< G / dt_s, an integer: M at EMT in a paired run, else 1
};

/// The grid of a run of `n_steps` (>= 1) steps of `dt_s`. `common_dt_s` is
/// the common step H of a paired run (the harness's paired-run flag; both of
/// its runs pass the same H) and empty for a single-fidelity run, which snaps
/// on its own step whatever the case's [rms] table says. `NetlistError`: a
/// step that is not positive and finite, no steps, or in a paired run an H
/// that is not an integer multiple M >= 1 of dt_s (by the engines' off-grid
/// rule, src/emt/grid_time.hpp), naming both steps.
[[nodiscard]] Grid make_grid(double dt_s, std::size_t n_steps, std::optional<double> common_dt_s);

/// The common step H a caller hands a simulator (set_paired_run, or the
/// EMT engine's set_monitor_step), checked where it is set: `NetlistError`
/// beginning with `caller` and naming the value unless it is positive and
/// finite. The integer-M rule waits for prepare() (make_grid), which knows
/// the run's step.
[[nodiscard]] double checked_common_step(std::string_view caller, double common_dt_s);

/// `NetlistError` "<origin>: perturbation '<name>': <rule>" (no "<origin>: "
/// for a record without one): the one form of every refusal of an injector.
[[noreturn]] void refuse(const Params& p, std::string_view rule);

/// "<origin>: " of `p`, or nothing for a record without an origin: the
/// prefix refuse() and the bank-wide refusals naming `p` begin with.
[[nodiscard]] std::string origin_prefix(const Params& p);

/// The checks a record admits without a grid or a
/// device, in this order: a name and a device; the fields its class takes and
/// no other (Params' comment); finite numbers; t0_s >= 0, duration_s > 0, tau_s
/// >= 0, a source start >= 0 and length > 0; a replay's magnitude in [0, 1]; a
/// parameter change's 1 + m > 0 (every field).
/// Refused through refuse() with the values. Run for every injector, identity
/// or not: the checks come before the identity test.
/// The class against the signal's kind needs the device
/// (cyber/target.hpp).
void validate(const Params& p);

/// The one rule of a perturbation's name across a run: refused through
/// refuse() when a record of `earlier` has `p`'s name, naming that record's
/// origin when it has one. Bank::add and the case file's reader both call
/// it.
void check_name_unused(std::span<const Params> earlier, const Params& p);

class Injector {
 public:
  /// validate(p), then the grid's requirements:
  /// the onset snaps to a step before the run's last (M k_on <
  /// n_steps); a replay's source is at least one snapping step long and ends at
  /// or before the onset (s + l <= k_on, snapped); a delay is 0 or at least the
  /// snapping step; the history fits kMaxInjectorHistorySamples. `NetlistError`
  /// naming the injector, the rule and the values. The identity test comes
  /// after all of them.
  Injector(Params p, const Grid& g);

  [[nodiscard]] const Params& params() const {
    return p_;
  }

  /// The map is the identity (magnitude 0, -0.0 included; tau 0 for
  /// a delay) or the window snaps to no length. The bank then installs no
  /// tap, no breakpoint, no epoch bump and no alternate model, and the
  /// probe reads 0.0.
  [[nodiscard]] bool installs_nothing() const {
    return identity_;
  }

  /// Whether the solve with target `p2` (in half steps of the run's own
  /// step) lies in the window, M k_on < p <= M k_off: row k_on is the
  /// left limit, row k_off still carries the perturbation. False for an
  /// identity injector. A parameter change's alternate model steps exactly
  /// these solves.
  [[nodiscard]] bool active(std::int64_t p2) const {
    return !identity_ && p2 > p2_on_ && p2 <= p2_off_;
  }

  /// The tap of the solve with target `p2`: None outside the
  /// window and for a parameter change (whose effect is the model switch
  /// active() selects); Add m for bias and set-point; Add m phi for the
  /// ramp, phi = (p2 - P_on) / (P_off - P_on) from integers; with a rise,
  /// Add m w and Add m v, the trapezoid's weights from integers;
  /// Replace with
  /// the delayed sample for a delay; Replace or Blend with the source sample
  /// for a replay. `h` is this injector's History (make_history),
  /// holding the samples accepted before the solve.
  [[nodiscard]] Tap tap_at(std::int64_t p2, const History& h) const;

  /// The weight of a parameter change for the solve with target `p2`: 0 outside
  /// the window, 1 inside it for the rectangle, and the trapezoid's w
  /// with a rise, from integers.
  [[nodiscard]] double parameter_weight(std::int64_t p2) const {
    if (!active(p2)) {
      return 0.0;
    }
    return k_rise_ > 0 ? offset_weight(p2) : 1.0;
  }

  /// The right limit t_k^+ of grid step k, `p2` = 2k:
  /// whether it lies in the window, M k_on
  /// <= k < M k_off, so the onset's right limit is in and the end's out. A
  /// trapezoid window's edges are in neither (its map is continuous
  /// and 0 there).
  [[nodiscard]] bool active_right(std::int64_t p2) const {
    if (identity_ || p2 < p2_on_ || p2 >= p2_off_) {
      return false;
    }
    return k_rise_ == 0 || p2 > p2_on_;
  }
  /// The tap at the right limit of `p2` = 2k: tap_at's value for
  /// the window of active_right(), the limit from above of the map that
  /// tap_at samples. A delay reads its full-step sample x(t_k - tau); a
  /// replay the source sample its window would start from at t_k (the
  /// source's first sample at the onset and at every wrap). Equal to
  /// tap_at(p2) wherever the map does not jump at t_k.
  [[nodiscard]] Tap tap_right(std::int64_t p2, const History& h) const;
  /// parameter_weight() at the right limit of `p2` = 2k: active_right()'s
  /// window.
  [[nodiscard]] double parameter_weight_right(std::int64_t p2) const {
    if (!active_right(p2)) {
      return 0.0;
    }
    return k_rise_ > 0 ? offset_weight(p2) : 1.0;
  }

  /// The `inj(<name>)` probe for the solve with
  /// target `p2`, whose tap is `t` and whose signal before the tap is `x`: 0.0
  /// outside the window and for an identity injector; the tap's own value for
  /// bias, set-point and ramp; m for a parameter change; apply(t, x) - x for a
  /// delay and a replay.
  [[nodiscard]] double probe(std::int64_t p2, const Tap& t, double x) const;

  /// The samples make_history() allocates: 0 for the classes without
  /// history; a delay's ceil(tau / Delta) + 2 capped at n_steps + 1; a
  /// replay's M l + 1.
  [[nodiscard]] std::size_t history_samples() const {
    return history_samples_;
  }
  /// The bytes of that history, 8 per sample.
  [[nodiscard]] std::size_t history_bytes() const {
    return history_samples_ * sizeof(double);
  }

  /// This injector's History, sized by history_samples(). Allocates: call
  /// it in prepare(), never in the time loop.
  [[nodiscard]] History make_history() const;

  /// Appends the event steps, in the run's own
  /// step indices below n_steps: the onset M k_on (not for a ramp), the end M
  /// k_off, and for a replay each wrap M (k_on + i l), i >= 1, inside the
  /// window. Nothing for an identity injector, and nothing for a trapezoid
  /// window, whose map makes no jump.
  void append_breakpoints(std::vector<std::size_t>& out) const;

  /// The snapped window in steps of the snapping grid, for reports.
  [[nodiscard]] std::int64_t k_on() const {
    return k_on_;
  }
  [[nodiscard]] std::int64_t k_off() const {
    return k_off_;
  }
  /// The trapezoid's edge in steps of the snapping grid; 0 for the
  /// rectangle (no rise given).
  [[nodiscard]] std::int64_t k_rise() const {
    return k_rise_;
  }
  /// Whether t0 or t0 + D lies off the snapping grid (reported, not refused).
  [[nodiscard]] bool onset_off_grid() const {
    return onset_off_grid_;
  }
  [[nodiscard]] bool end_off_grid() const {
    return end_off_grid_;
  }
  /// Whether the window runs past the run's end (the tap acts through the
  /// last solve; reported).
  [[nodiscard]] bool cut_at_end() const {
    return m_ * k_off_ > n_steps_;
  }

 private:
  /// A read of the history at a fixed distance back: samples lo and lo + 1
  /// with lo = floor(P / 2) - back, weighted (1 - f) and f; f = 0 reads one
  /// sample with no arithmetic.
  struct Read {
    std::int64_t back = 0;
    double f = 0.0;
    double one_minus_f = 1.0;
  };

  [[nodiscard]] std::int64_t snap_index(double t_s, std::string_view what, const Grid& g) const;
  void snap_window(const Grid& g);
  void snap_rise(const Grid& g);
  [[nodiscard]] double offset_weight(std::int64_t p2) const;
  void snap_replay(const Grid& g);
  void snap_delay(const Grid& g);
  void set_delay_reads(std::int64_t q, double w);
  [[nodiscard]] double read(const Read& r, std::int64_t p2, const History& h) const;
  [[nodiscard]] double replay_sample(std::int64_t p2, const History& h) const;
  [[nodiscard]] Tap replay_tap(std::int64_t p2, const History& h) const;
  [[nodiscard]] Tap replay_blend(double x_rep) const;
  [[nodiscard]] Tap offset_tap(std::int64_t p2) const;

  Params p_;
  std::int64_t m_ = 1;
  std::int64_t n_steps_ = 0;
  std::int64_t k_on_ = 0;
  std::int64_t k_off_ = 0;
  std::int64_t p2_on_ = 0;
  std::int64_t p2_off_ = 0;
  std::int64_t k_rise_ = 0;   // the trapezoid's edge, snapping steps; 0 the rectangle
  std::int64_t p2_rise_ = 0;  // the same in half steps of the run
  bool onset_off_grid_ = false;
  bool end_off_grid_ = false;
  bool identity_ = false;
  std::int64_t src_first_ = 0;  // the replay's first source sample, run steps
  std::int64_t src_len_ = 0;    // the replay's source length, run steps
  std::int64_t l_ = 0;          // the replay's source length, snapping steps
  double one_minus_m_ = 1.0;
  Read even_;  // the delay's read at a full-step target
  Read odd_;   // the delay's read at a half-step target
  std::size_t history_samples_ = 0;
};

/// The event steps of all `injectors`, sorted and without repeats: the list
/// a bank adds to its engine's event steps.
[[nodiscard]] std::vector<std::size_t> breakpoint_steps(std::span<const Injector> injectors);

/// `NetlistError` naming both
/// injectors when two signal injectors on one signal of one device, or two
/// parameter changes on one device, have snapped windows that overlap
/// (windows that touch do not). Identity injectors take part: they are
/// validated like any other.
void check_overlaps(std::span<const Injector> injectors);

/// `NetlistError`, before any history is allocated, when
/// the histories of `injectors` (8 B per sample) and the alternate chains
/// of their parameter changes (`alternate_bytes`, one size per injector in
/// the same order, as its device store reports it) need more than
/// kMaxInjectorBankBytes. The message names the need, its two parts, the
/// injector count and the limit, and begins with the origin of the
/// injector at which the running total in that order first passes the
/// limit, which it names: the record a case would drop first. `Error` when
/// the two spans differ in length.
void check_bank_bytes(std::span<const Injector> injectors,
                      std::span<const std::size_t> alternate_bytes);

}  // namespace dommel::cyber
