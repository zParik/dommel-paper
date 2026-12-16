#pragma once

// The voltage and frequency transducers:
// the quantities the STL monitors (src/stl/) and the relays read, on
// the common grid of a paired run. One definition of each, which both engines
// call:
//  - the six-cycle frequency of a machine's rotor angle or an inverter's PLL
//    angle on the common grid (or the EMT engine's own step), f_meas, the
//    angle form, at both fidelities
//    (FrequencyMeans);
//  - at EMT, the trailing one-cycle fundamental phasor of each phase of a bus
//    in its bounded form, with vt_fund_min, vt_fund_max and the positive
//    sequence vt_fund
//    (EmtVoltageTransducers over CyclePhasors);
//  - at RMS, the trailing one-cycle trapezoid mean of |V|
// (RmsVoltageTransducers);
//  - at both, a bus's frequency f_bus on the engine's own step:
// the angle increments of its
//    one-cycle positive-sequence phasor (each engine's own, from the two
//    classes above) summed over six cycles (BusFrequencies).
// Every ring is sized in prepare() from the case and filled there with the
// run's own history before t = 0,
// so every row is defined from row 0. Nothing allocates after
// prepare(), and no libm function runs on the step path: the rotation table is
// built in prepare() from compare::fundamental_rotation, the rotation the
// offline fundamental phasor evaluates per sample.

#include "util/ring.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::protection {

/// The bound on the rings and tables of every transducer set of one
/// simulator together [B] (each simulator holds two: its voltage
/// transducers and its frequency means), checked by check_transducer_bytes
/// in prepare() before any of them is sized (one bound for all of a simulator's sets).
/// A paired run holds two simulators,
/// each with its own bound, so up to twice this. 64 MiB holds the
/// 39-bus case's every bus at N = 400 (39 x 3 x 401 x 8 B = 0.4 MB) more than
/// a hundred times over; a step that makes N large (2^24 samples per cycle,
/// h = 0.99 ns at 60 Hz, needs 400 MB of rings for one bus) is refused, not
/// swapped.
inline constexpr std::size_t kMaxTransducerBytes = std::size_t{64} << 20;

/// What one transducer set's rings and tables need, worked out before any
/// is sized: `what` names the set and its sizes (the channel count, the
/// samples per ring and the bytes per channel) for the refusal.
struct TransducerNeed {
  std::string what;
  double bytes = 0.0;  // in double, so that a product of two large counts cannot wrap
};

/// `NetlistError` when the needs of a run's transducer sets add up to more
/// than kMaxTransducerBytes, naming the total, the limit and the largest
/// contributor with its sizes.
void check_transducer_bytes(std::span<const TransducerNeed> needs);

/// The window of the frequency mean in cycles of f0: T_f = 6 T,
/// the
/// upper end of "three to six cycles" (PRC-024-3 Attachment 1, footnote 9)
/// and of "typically 3-6 cycles" (PRC-029-1 Attachment 2, Table 3, note 2).
inline constexpr std::size_t kFrequencyWindowCycles = 6;

/// N = T / step_s, T = 1 / f0_hz: the samples of one cycle at `step_s`,
/// accepted when T lies on the step grid by the engines' off-grid rule
/// (|T - k step| <= max(1e-9 step, 4 ulp(T)) for k = round(T / step),
/// src/emt/grid_time.hpp) with k >= 1.
/// `NetlistError` otherwise, naming `who`, the step, f0 and T / step; and
/// for an f0 or a step that is not positive and finite.
[[nodiscard]] std::size_t samples_per_cycle(double f0_hz, double step_s, std::string_view who);

/// n_f = kFrequencyWindowCycles N: the samples of the frequency window at
/// `step_s`, N = samples_per_cycle(f0_hz, step_s, who) (and its refusals).
[[nodiscard]] std::size_t frequency_window_samples(double f0_hz, double step_s,
                                                   std::string_view who);

/// The fewest samples a cycle of non-integer N may hold: N >= 8 keeps the
/// image's step angle x = 4 pi / N at or below pi / 2, so the end correction's
/// divisor sin x is at least 2x / pi (an
/// N near 4 puts the image at the Nyquist frequency, where sin x vanishes); 8
/// is the design's choice above that limit.
inline constexpr std::size_t kMinFractionalCycleSamples = 8;

/// The longest rotation table a cycle of non-integer N may need, in
/// samples: the P = k N of the fewest whole cycles k T on the step grid.
/// 2^16 entries (1 MiB) hold every step of
/// the form d x 1e-6 s, d a positive integer, at 60 Hz (f0 h = 6 d / 10^5,
/// so P divides 50000) and at 50 Hz (f0 h = d / 20000); a step whose
/// rotation does not repeat within it is refused.
inline constexpr std::size_t kMaxRotationTable = std::size_t{1} << 16;

/// One cycle T = 1 / f0 on the grid of step h.
/// N = T / h = K + theta. When T is on the grid by the
/// off-grid rule (samples_per_cycle's), theta = 0, K = N and the window is
/// the whole-cycle one; otherwise 0 < theta < 1
/// and the window is the fractional one, with
/// the end weights in units of 2 / N.
struct CycleWindow {
  bool whole_cycle = true;     // theta = 0: N is an integer by the off-grid rule
  std::size_t whole = 0;       // K = floor(N)
  double fraction = 0.0;       // theta = (P - k K) / k
  std::size_t read_steps = 0;  // the oldest sample's age: K, or K + 1 when theta > 0
  std::size_t period = 0;      // P, the rotation table's length: N, or k N
  double scale = 0.0;          // 2 / N, formed as compare::two_over_period_hz(f0) h
  // a_{K-1}, a_K, a_{K+1}, theta > 0 only
  std::array<double, 3> end = {1.0, 0.5, 0.0};
  // N / max_m a_m: the largest per-sample weight is 2 / weight_steps
  double weight_steps = 0.0;
  // (2 / N) (theta + 2 (|p| + |q|)), the ring gain the window adds to the
  // event-refine bound;
  // 0 when theta = 0
  double gain_extra = 0.0;
};

/// The window of one cycle of f0_hz at step_s: the integer case
/// when samples_per_cycle accepts the step, else theta > 0 with K >=
/// kMinFractionalCycleSamples and a rotation table of at most
/// kMaxRotationTable entries. `NetlistError` naming `who`, N and the limit
/// otherwise, and for an f0 or a step that is not positive and finite.
[[nodiscard]] CycleWindow cycle_window(double f0_hz, double step_s, std::string_view who);

/// M = common_dt_s / dt_s, the run's steps per common-grid step, accepted
/// when common_dt_s is on the run's step grid by the same rule, M >= 1.
/// `NetlistError` otherwise, naming `who` and both steps.
[[nodiscard]] std::size_t common_stride(double dt_s, double common_dt_s, std::string_view who);

/// The common grid of a run of `n_steps` steps of `dt_s` that ends at
/// `t_end_s`, read on the common step `h_s`: M = common_stride(dt_s, h_s,
/// who) and n_H = step_count(t_end_s, h_s), with n_steps = M n_H required,
/// so that both fidelities read the same common-grid samples j = 0 .. n_H.
/// `NetlistError` beginning with `who`
/// otherwise, naming the counts. The one rule the specifications and the
/// relays share.
struct CommonGrid {
  std::size_t stride = 1;
  std::size_t n_h = 0;
};
[[nodiscard]] CommonGrid common_grid(std::size_t n_steps, double dt_s, double h_s, double t_end_s,
                                     std::string_view who);

/// The rotation table W_r = e^{-j w0 r h}, r = 0 .. n - 1,
/// each entry
/// compare::fundamental_rotation(f0_hz, r h). Allocates: prepare() only.
[[nodiscard]] std::vector<std::complex<double>> rotation_table(double f0_hz, double step_s,
                                                               std::size_t n);

/// How a TrapezoidMean sums its window: Direct, the plain
/// trapezoid rule: the interior summed at
/// each value(), the same double whenever the ring holds the same doubles;
/// Running, the bounded running-sum form for the long windows of an engine's
/// own step.
enum class Summation : std::uint8_t { Direct, Running };

/// The trailing trapezoid mean of a scalar sampled on a uniform grid over
/// `intervals` intervals, scale x [ sum of the interior samples + (oldest +
/// newest) / 2 ], on a ring of intervals + 1 samples.
/// Direct: the interior is summed at each value() in index order from the
/// oldest sample to the newest, the half end terms added after, then the
/// product by `scale`; no running sum, so the value is the same double
/// whenever the ring holds the same doubles (the frequency mean's
/// bit-equality across fidelities). Running: S, the sum
/// of the newest `intervals` samples, is updated by each push and
/// recomputed from the ring in index order at the fill and at every
/// `intervals`-th push, and value() is scale x [S - (newest - oldest) / 2],
/// within the bound of the direct form.
class TrapezoidMean {
 public:
  /// Sizes the ring (allocates: prepare() only). `intervals` >= 1.
  void reset(std::size_t intervals, double scale, Summation form);
  /// Every sample of the ring set to `x`: the constant history before t = 0.
  void fill(double x);
  /// `x` becomes the newest sample; the oldest leaves.
  void push(double x);
  [[nodiscard]] double value() const;
  /// S of the Running form, whose rounding bound the tests check.
  [[nodiscard]] double running_sum() const {
    return sum_;
  }

 private:
  void recompute();

  util::Ring ring_;
  double scale_ = 0.0;
  Summation form_ = Summation::Direct;
  double sum_ = 0.0;             // Running: S
  std::size_t since_reset_ = 0;  // Running: pushes since S was recomputed
};

/// The frequency of an angle that moved by S [rad] over the six-cycle
/// window, f = f0 + S / (2 pi T_f) [Hz], T_f = kFrequencyWindowCycles / f0.
/// The factor f0 / (2 pi 6) = 1 /
/// (2 pi T_f) is formed once from f0 alone, so it is the same double at both
/// fidelities and on every grid; the one frequency line of the angle-form
/// transducers.
class WindowAngleFrequency {
 public:
  WindowAngleFrequency() = default;
  explicit WindowAngleFrequency(double f0_hz);
  [[nodiscard]] double of(double sum_rad) const {
    return f0_hz_ + (hz_per_rad_ * sum_rad);
  }
  /// 1 / (2 pi T_f) [Hz per rad], as `of` multiplies it.
  [[nodiscard]] double hz_per_rad() const {
    return hz_per_rad_;
  }

 private:
  double f0_hz_ = 0.0;
  double hz_per_rad_ = 0.0;  // f0 / (2 pi 6) = 1 / (2 pi T_f)
};

/// The low-voltage guard of the bus-frequency transducer [pu]:
/// a one-cycle phasor below it is
/// masked. The design's choice, below PRC-029-1 Table 2's lowest row
/// (0.10 pu).
inline constexpr double kBusFrequencyGuardPu = 0.1;

/// One bus's frequency as the transducer publishes it: f_bus [Hz];
/// whether it is present, 1 when its
/// window holds no masked increment; the
/// counts the run summary reports, the phasor samples below the guard and the
/// ambiguous increments; and the
/// newest angle increment d psi_k [rad] with whether it was formed (0 for
/// a masked or ambiguous one, whose d_psi_rad is the 0 the sum took), the
/// input of the clearance criterion (protection::AngleTrend).
/// At start() the increment is the history's, 0, formed when Phi_0 is
/// above the guard.
struct BusFrequencyOutput {
  double f_hz = 0.0;
  std::uint8_t present = 0;
  std::size_t guarded = 0;
  std::size_t ambiguous = 0;
  double d_psi_rad = 0.0;
  std::uint8_t d_psi_formed = 0;
};

/// The frequency stage of the bus-frequency transducer,
/// one definition that both
/// engines feed with their own one-cycle positive-sequence phasor Phi_k on
/// their own step (the EMT voltage transducers' positive sequence, the
/// RMS one-cycle mean of the bus phasor). Per bus: the increment, the angle of
/// Phi_k conj(Phi_{k-1}) written out in real arithmetic as util::arctangent(im
/// / re), ambiguous when re <= 0 (an increment of pi / 2 or more: masked and
/// counted), its sum over the last n_f = 6
/// N_c increments in the running form (the
/// S of a Running TrapezoidMean, recomputed from its ring every n_f pushes),
/// f_bus = f0 + f0 / (2 pi 6) S, the guard and the masking rule.
class BusFrequencies {
 public:
  /// A new bus's output, at a stable address (registration, before reset()).
  const BusFrequencyOutput* add();
  /// The output of bus `b`, the b-th add().
  [[nodiscard]] const BusFrequencyOutput* output(std::size_t b) const {
    return &out_.at(b);
  }
  /// The bytes reset() sizes for `buses` buses at N_c = `samples_per_cycle`.
  [[nodiscard]] static double bytes(std::size_t buses, std::size_t samples_per_cycle);
  /// Every bus's state sized for f0_hz at N_c = `samples_per_cycle`
  /// (allocates: prepare() only).
  void reset(double f0_hz, std::size_t samples_per_cycle);
  /// Phi_0 of bus `b` [pu]. The history before t = 0 is the steady state, a
  /// constant phasor, so its increments are 0 and f_bus(0) = f0; masked
  /// throughout when |Phi_0| is below the guard.
  void start(std::size_t b, std::complex<double> phi_pu);
  /// Phi_k of bus `b`, k = 1, 2, ... in order.
  void push(std::size_t b, std::complex<double> phi_pu);

 private:
  void publish(std::size_t b);

  std::deque<BusFrequencyOutput> out_;  // stable addresses
  std::vector<TrapezoidMean> sum_;      // the increments; their sum is S
  std::vector<std::complex<double>> last_;
  std::vector<std::uint8_t> last_masked_;
  std::vector<std::size_t> clear_;  // unmasked increments in a row, at most n_f
  std::size_t n_f_ = 0;
  WindowAngleFrequency line_;
};

/// The trailing one-cycle phasors of `channels` signals u_c (pu) sampled at
/// step h with N samples per cycle: c(n) = (2/N) [ (g_{n-N} + g_n) /
/// 2 + sum_{i = n-N+1}^{n-1} g_i ], g_i = u_i W_{i mod N}, in the bounded form:
/// per channel a ring of N + 1 samples and the running sum S_n of g
/// over i = n-N+1 .. n, updated by (u_n - u_{n-N}) W_{n mod N} and recomputed
/// from the ring in index order whenever n mod N = 0, so that from each such
/// sample on the output depends only on the ring.
/// The factor 2/N is formed as compare::two_over_period_hz(f0) h.
///
/// When N = K + theta is not an integer, the window is the fractional one:
/// the trapezoid over the K whole
/// intervals, the exact integral of the linear interpolant over the fractional
/// one and the end correction on the
/// three oldest samples, so that a pure fundamental is returned to rounding.
/// Per channel a ring of K + 2 = ceil(N) + 1 samples and the running sum S_n of
/// g over the ages 0 .. K - 2, recomputed
/// from the ring every K samples; the rotation table holds the P samples after
/// which the rotation repeats.
class CyclePhasors {
 public:
  /// The bytes of the rings, sums and table reset() sizes for `channels`
  /// signals on window `w`.
  [[nodiscard]] static double bytes(std::size_t channels, const CycleWindow& w);
  /// Sizes the rings and builds the table for `channels` signals of f0_hz
  /// sampled at step_s (allocates: prepare() only; the caller checks
  /// bytes() against the run's bound first). `NetlistError` from
  /// cycle_window.
  void reset(std::size_t channels, double f0_hz, double step_s, std::string_view who);
  /// Sample n = 0 of every channel and its history n = -L + 1 .. -1 (L
  /// the ring's length), the periodic extension Re(U_c conj(W_{i mod P}))
  /// of its steady-state phasor U_c (pu, peak, cosine convention).
  /// Then the sums at n = 0 (a recompute).
  void start(std::span<const std::complex<double>> phasors_pu, std::span<const double> u0_pu);
  /// Sample n + 1 of every channel.
  void push(std::span<const double> u_pu);
  /// c(n) of channel `c`.
  [[nodiscard]] std::complex<double> phasor(std::size_t c) const;
  /// S_n of channel `c`, as an invariant test checks it.
  [[nodiscard]] std::complex<double> running_sum(std::size_t c) const;
  [[nodiscard]] std::span<const std::complex<double>> table() const {
    return table_;
  }
  [[nodiscard]] const CycleWindow& window() const {
    return w_;
  }

 private:
  void push_fraction(std::span<const double> u_pu);
  void recompute();
  void recompute_fraction();
  [[nodiscard]] std::size_t next_slot(std::size_t slot) const {
    return slot == last_ ? 0 : slot + 1;
  }
  /// The ring position and table index of the sample of age `age`.
  [[nodiscard]] std::size_t slot_of(std::size_t age) const {
    return newest_ >= age ? newest_ - age : newest_ + last_ + 1 - age;
  }
  [[nodiscard]] std::size_t index_of(std::size_t age) const {
    return r_ >= age ? r_ - age : r_ + n_period_ - age;
  }
  /// Channel `c`'s last_ + 1 ring samples, and the one at ring position
  /// `slot` (per sample: the callers' indices stay below last_ + 1).
  [[nodiscard]] double* row(std::size_t c) {
    return &ring_[c * (last_ + 1)];
  }
  [[nodiscard]] const double* row(std::size_t c) const {
    return &ring_[c * (last_ + 1)];
  }
  [[nodiscard]] double at(std::size_t c, std::size_t slot) const {
    return row(c)[slot];
  }
  /// g of channel `c` at age `age`, u times its table entry.
  [[nodiscard]] std::complex<double> g_at(std::size_t c, std::size_t age) const;

  CycleWindow w_;
  std::size_t channels_ = 0;
  std::size_t n_ = 0;         // N when theta = 0, K otherwise
  std::size_t n_period_ = 0;  // P, the table's length (N when theta = 0)
  std::size_t last_ = 0;      // the ring's last position: N, or K + 1
  std::size_t newest_ = 0;    // ring position of sample n
  std::size_t r_ = 0;         // n mod P
  std::size_t since_ = 0;     // theta > 0: pushes since S was recomputed
  double scale_ = 0.0;        // 2/N as 2 f0 h
  std::vector<std::complex<double>> table_;
  std::vector<double> ring_;                 // channel c's last_ + 1 samples at c (last_ + 1)
  std::vector<std::complex<double>> sum_;    // S_n per channel
  std::vector<std::complex<double>> delta_;  // theta = 0: (u_n - u_{n-N}) W_{n mod N} per channel
};

/// The probes vt_fund, vt_fund_min, vt_fund_max of a bus at EMT fidelity:
/// stable pointers to the values the probes record.
struct FundamentalOutputs {
  const double* fund = nullptr;
  const double* min = nullptr;
  const double* max = nullptr;
  /// re, im of the one-cycle phasors c_a, c_b, c_c (six doubles): the
  /// fidelity trace's envelope signals.
  const double* phases = nullptr;
};

/// The EMT voltage transducers of a run: per registered bus the per-phase
/// phasors c_p of u_p = v_p / V_base,pk (CyclePhasors, one channel per phase)
/// and, at each publish(), |c_p| (util::magnitude) with their minimum and
/// maximum and the positive sequence
/// |(c_a + a c_b + a^2 c_c) / 3|. The
/// magnitudes are formed only when published: at the rows the run records (and
/// the common-grid samples a monitor reads).
class EmtVoltageTransducers {
 public:
  /// The outputs per bus: vt_fund, vt_fund_min, vt_fund_max and the six
  /// phasor parts.
  static constexpr std::size_t kOutputsPerBus = 9;
  /// Registers bus `bus` (once; a second call returns the same outputs) with
  /// the solution indices of its phase nodes a, b, c and its peak
  /// phase-to-ground base [V]; `spec` names the probe in refusals.
  FundamentalOutputs add(int bus, std::array<int, 3> unknowns, double base_pk_v,
                         std::string_view spec);
  /// Registers bus `bus` as add() does and its frequency f_bus
  /// on the run's own step, from the
  /// positive sequence of its per-phase phasors, updated by every push()
  /// (once; a second call returns the same output).
  const BusFrequencyOutput* add_frequency(int bus, std::array<int, 3> unknowns, double base_pk_v,
                                          std::string_view spec);
  [[nodiscard]] bool empty() const {
    return bus_.empty();
  }
  /// What prepare(f0_hz, dt_s) will size, with samples_per_cycle's
  /// refusal naming the first probe registered.
  [[nodiscard]] TransducerNeed need(double f0_hz, double dt_s) const;
  /// Sizes the phasors and the bus frequencies for f0_hz at step dt_s
  /// (allocates).
  void prepare(double f0_hz, double dt_s);
  /// Sample 0 from the solution `x` of row 0 and the history from the
  /// steady-state node phasors [V] (indexed like x), then publish().
  void start(std::span<const double> x, std::span<const std::complex<double>> node_phasors_v);
  /// The next full-step sample from the solution `x`, and every bus
  /// frequency's next phasor.
  void push(std::span<const double> x);
  void publish();

 private:
  std::size_t slot(int bus, std::array<int, 3> unknowns, double base_pk_v, std::string_view spec);
  /// N for the bus frequencies on window `w`: K (unused) when none is
  /// registered; `NetlistError` when one is and N is not an integer.
  [[nodiscard]] std::size_t frequency_cycle(const CycleWindow& w, double dt_s) const;
  void gather(std::span<const double> x);
  /// The per-phase phasors c_a, c_b, c_c of registered bus `b`.
  [[nodiscard]] std::array<std::complex<double>, 3> phases(std::size_t b) const;

  std::vector<int> bus_;
  std::vector<std::array<int, 3>> unknowns_;
  std::vector<double> base_pk_v_;
  // fund, min, max, then re and im of phases a, b, c per bus; stable
  // addresses
  std::deque<std::array<double, kOutputsPerBus>> out_;
  std::string first_spec_;
  CyclePhasors phasors_;
  std::vector<double> samples_;                  // u_p per bus and phase
  std::vector<std::complex<double>> phasor_pu_;  // U_p per bus and phase, start() only
  std::vector<std::size_t> frequency_bus_;       // the registered bus of each frequency
  BusFrequencies frequencies_;
};

/// The two device values f_meas(<device>) reads: the device's
/// angle state [rad], differenced over the window, and its frequency [pu of
/// f0], read at start() only for the history before t = 0. A machine's
/// rotor `angle` and `speed`, an inverter's PLL `pll_delta` and `freq`.
struct DeviceAngle {
  const double* angle_rad = nullptr;
  const double* frequency_pu = nullptr;
};

/// The six-cycle frequency means f_meas of a run's machines and inverters in
/// Hz, the angle form: f0 + (delta_j -
/// delta_{j - n_f}) / (2 pi T_f), delta the device's angle state. Per device
/// the increment d delta_k = delta_k - delta_{k-1} of the samples, summed over
/// the newest n_f in the running form (the
/// S of a Running TrapezoidMean), and the value through WindowAngleFrequency,
/// the stage BusFrequencies shares. A sample is taken at the run's full steps n
/// = j M only, M the run's steps per grid step (M = 100 at EMT in a paired run
/// at 1/24000 s, M = 1 at RMS and on the EMT engine's own step), never between,
/// so both fidelities form the same double from the same angles. The value is
/// formed at each sample and held until the next.
class FrequencyMeans {
 public:
  /// Registers f_meas of `device` from its angle and frequency, found by
  /// `lookup(kind)` (the engine's device-store lookup, null when no store
  /// provides `kind` for `device`): a machine's `angle` and `speed` or,
  /// when no store provides a speed, an inverter's `pll_delta` and `freq`;
  /// `NetlistError` naming the probe when neither frequency exists, and the
  /// device and the angle's kind when the frequency exists without the
  /// angle (once per angle; a second call returns the same mean); `spec`
  /// names the probe in refusals. Returns the stable pointer to the mean
  /// the probe, the monitors and the relays read.
  const double* add(std::string_view spec, std::string_view device,
                    const std::function<const double*(std::string_view kind)>& lookup);
  [[nodiscard]] bool empty() const {
    return source_.empty();
  }
  /// What prepare will size: M = common_stride(dt_s, common_dt_s), N' =
  /// samples_per_cycle(f0, common_dt_s), per device a ring of n_f + 1
  /// increments, n_f = kFrequencyWindowCycles N', and the last angle; the
  /// refusals of both, naming the first probe.
  [[nodiscard]] TransducerNeed need(double f0_hz, double dt_s, double common_dt_s) const;
  /// Sizes the rings for f0_hz on the grid common_dt_s of a run of step
  /// dt_s (allocates) and forms the constants once: the frequency line and
  /// w_b common_dt_s, the history's increment per pu of frequency deviation.
  void prepare(double f0_hz, double dt_s, double common_dt_s);
  /// The history before t = 0: every increment w_b H (w_0 - 1)
  /// from the device's row-0 frequency w_0, the last angle its row-0 angle;
  /// then each mean formed (f0 w_0, f0 exactly when w_0 = 1).
  void start();
  /// After the run's full step into step `n`: a sample when n mod M = 0.
  void after_full_step(std::size_t n);

 private:
  void sample();

  std::vector<DeviceAngle> source_;
  std::deque<double> out_;  // stable addresses
  std::string first_spec_;
  std::vector<TrapezoidMean> increments_;  // Running: S, the newest n_f increments
  std::vector<double> last_rad_;           // the angle at the previous sample
  WindowAngleFrequency line_;
  double rad_per_pu_ = 0.0;  // w_b times the grid step
  std::size_t stride_ = 1;
};

/// The RMS voltage transducers of a run: per registered bus slot the
/// trailing one-cycle trapezoid mean of |V| over N' = 1 / (f0 H) intervals
/// of the common grid H, which vt_fund, vt_fund_min and vt_fund_max
/// all record (a positive-sequence model has one magnitude).
/// |V| is util::magnitude of the accepted bus voltage.
class RmsVoltageTransducers {
 public:
  /// Registers bus slot `slot` (once; a second call returns the same
  /// output); `spec` names the probe in refusals.
  const double* add(int slot, std::string_view spec);
  /// Registers bus slot `slot`'s frequency f_bus
  /// on the run's own step: the one-cycle trapezoid mean Phi of its
  /// phasor (two direct means, its real and imaginary parts), then
  /// BusFrequencies (once; a second call returns the same output).
  const BusFrequencyOutput* add_frequency(int slot, std::string_view spec);
  [[nodiscard]] bool empty() const {
    return slot_.empty() && frequency_slot_.empty();
  }
  /// As FrequencyMeans::need, with N' intervals per ring, and the bus
  /// frequencies' rings.
  [[nodiscard]] TransducerNeed need(double f0_hz, double dt_s, double common_dt_s) const;
  /// As FrequencyMeans::prepare, with N' intervals and the factor 1 / N';
  /// `NetlistError` naming the first probe when a bus frequency is
  /// registered and M > 1 (it reads the run's own step, which is the common
  /// grid only when M = 1).
  void prepare(double f0_hz, double dt_s, double common_dt_s);
  /// Every ring filled with |V| (or V) of the row-0 voltages `v_pu` (by
  /// slot).
  void start(std::span<const std::complex<double>> v_pu);
  /// After the run's full step into step `n`: a sample of `v_pu` when n mod
  /// M = 0.
  void after_full_step(std::size_t n, std::span<const std::complex<double>> v_pu);

 private:
  void sample(std::span<const std::complex<double>> v_pu);
  /// Phi of bus frequency `i`, the two means' values.
  [[nodiscard]] std::complex<double> phasor_mean(std::size_t i) const;

  std::vector<int> slot_;
  std::deque<double> out_;  // stable addresses
  std::string first_spec_;
  std::vector<TrapezoidMean> mean_;
  std::size_t stride_ = 1;
  std::vector<int> frequency_slot_;
  std::vector<TrapezoidMean> phasor_mean_;  // the real and the imaginary part of each, in turn
  BusFrequencies frequencies_;
};

}  // namespace dommel::protection
