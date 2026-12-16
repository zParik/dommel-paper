#pragma once

// The relays on the definite-time
// elements (src/protection/element.hpp), one per
// relayed device:
//  - the generator relay: undervoltage 27 and overvoltage 59 on
//    vt_fund_min and vt_fund_max at the machine's high-side bus, the
//    instantaneous 81U and 81O on the six-cycle f_meas, and the PRC-024-3
//    frequency curves carried by definite-time elements on them, placed by
//    the lateness factor kappa, built from each
//    threshold outward up to the last that can complete inside the run, the
//    count bounded and refused above
//    kMaxCurveElements;
//  - the inverter's ride-through trip: the PRC-029-1 Table 2 voltage
//    elements, the Table 3 frequency elements on the six-cycle f_meas of its
//    freq, and the RoCoF element of R3 on the RoCoF quotient
// over the samples of D_r.
// Each element carries its trip condition psi_e as a formula of the
// STL tree (stl::TripCondition), fed the same
// samples; the sign invariant is asserted at every sample, and -rho(psi_e) is the element's trip
// margin. Both engines own one Relays and call sample(j) at each common
// instant t_j after the accepted solve, the row and the monitors;
// each decision enters the engine's run-time
// trip at k = (j + n_b) M. prepare() sizes everything, after the bound
// kMaxRelayBytes; sample() allocates nothing.

#include "dommel/errors.hpp"
#include "dommel/protection/params.hpp"
#include "dommel/result.hpp"

#include "protection/element.hpp"
#include "stl/operators.hpp"
#include "stl/specification.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::protection {

struct BusFrequencyOutput;

/// PRC-024-3 Attachment 1 Table 1, Eastern Interconnection (page 14 of 22; the
/// exponent was read from the PDF's glyph geometry): T_lo(f) =
/// 10^(kLowCurveSlope f - kLowCurveOffset) for f <= 59.5 Hz, T_hi(f) =
/// 10^(kHighCurveOffset - kHighCurveSlope f) for f >= 60.5 Hz [s], each falling
/// to the instantaneous threshold.
inline constexpr double kLowCurveSlope = 1.7373;
inline constexpr double kLowCurveOffset = 100.116;
inline constexpr double kHighCurveOffset = 90.935;
inline constexpr double kHighCurveSlope = 1.45713;
inline constexpr double kLowThresholdHz = 57.8;   // "<=57.8 | Instantaneous"
inline constexpr double kLowCurveEndHz = 59.5;    // "<=59.5 | 10^(...)"
inline constexpr double kHighThresholdHz = 61.8;  // ">=61.8 | Instantaneous"
inline constexpr double kHighCurveEndHz = 60.5;   // ">=60.5 | 10^(...)"
/// The lateness factor, a named choice: at
/// most 35 low and 22 high curve elements for any run length.
inline constexpr double kCurveKappa = 1.22;
/// The ruled bound on a generator relay's curve elements
/// (kappa >= 1.212 keeps it): a smaller
/// curve_kappa that needs more is refused.
inline constexpr std::size_t kMaxCurveElements = 60;
/// The bound on the elements' trip-condition rings and the RoCoF lines of
/// every relay of one run together [B]: refused at prepare(), before any is
/// sized, naming the need, the limit and the largest contributor. 64 MiB
/// holds a 12 s run's generator relay (about 0.3 MB at 1/240 s) two hundred
/// times; an 1800 s run's full staircase on one machine needs about 50 MB.
inline constexpr std::size_t kMaxRelayBytes = std::size_t{64} << 20;

/// The signal an element reads: the high-side bus's vt_fund_min or
/// vt_fund_max [pu], the device's f_meas [Hz], or the absolute RoCoF
/// quotient of f_meas [Hz/s].
enum class Quantity : std::uint8_t { VoltageMin, VoltageMax, Frequency, Rocof };

/// One element of a relay as its record and the standard's tables define it,
/// with its count N_e on a run's grid and whether it is built (N_e <= n_H +
/// 1: it can complete inside the run). A curve element has `curve` -1 (the
/// low curve) or +1 (the high), `curve_index` i >= 1, or 0 for the closing
/// row on the curve's own end.
struct ElementSetting {
  std::string name;
  std::string setting;
  Quantity quantity = Quantity::VoltageMin;
  stl::Direction direction = stl::Direction::Below;
  double pickup = 0.0;
  double delay_s = 0.0;
  std::size_t samples = 0;
  bool built = false;
  int curve = 0;
  std::size_t curve_index = 0;
};

/// The curve elements for `kappa`: per side,
/// the pickups f_i = 57.8 + i Df_lo (<=) below 59.5 Hz and f_i = 61.8 - i Df_hi
/// (>=) above 60.5 Hz, Df = log10(kappa) / slope, then the closing row on the
/// curve's end, each with its delay T(f_i) on the cited curve (libm's log10 and
/// pow: prepare() only). `NetlistError` through refuse(p) when the two sides
/// need more than kMaxCurveElements; `samples` and `built` are left unset.
[[nodiscard]] std::vector<ElementSetting> curve_settings(const RelayParams& p, double kappa);

/// Every element of relay `p` on a run of n_h + 1 common samples of h_s, in
/// the order voltage under, voltage over, frequency under, frequency over,
/// the low curve, the high curve, RoCoF; each with N_e and its built flag.
[[nodiscard]] std::vector<ElementSetting> element_settings(const RelayParams& p, double h_s,
                                                           std::size_t n_h);

/// The signals one relay reads, each a stable pointer for the run: the measured
/// bus's vt_fund_min and vt_fund_max and the device's f_meas, from the engine's
/// transducers (the probes' own values: one evaluation path), and for an
/// inverter relay whose RoCoF element reads the bus frequency
/// (RocofSignal::BusFrequency) the bus's frequency transducer output,
/// null otherwise.
struct RelayInputs {
  const double* v_min = nullptr;
  const double* v_max = nullptr;
  const double* f_meas = nullptr;
  const BusFrequencyOutput* f_bus = nullptr;
};

/// The run the relays decide on: the common step H, the last common sample
/// n_H and the samples n_f of f_meas's window (the RoCoF exclusion's T_f).
struct RelayGrid {
  double h_s = 0.0;
  std::size_t n_h = 0;
  std::size_t n_f = 0;
};

/// One relay's decision at a sample: the relay, the device's index among the
/// engine's relayed devices, and n_b = n(T_b).
struct Decision {
  std::size_t relay = 0;
  std::size_t relayed = 0;
  std::size_t breaker_samples = 0;
};

class Relay {
 public:
  /// The relay of `p` with its built `settings`, reading `in`, for the
  /// engine's relayed device `relayed` (allocates).
  Relay(const RelayParams& p, std::vector<ElementSetting> settings, RelayInputs in,
        const RelayGrid& grid, std::size_t relayed);
  /// Common-grid sample j (consecutive from 0): every armed element and its
  /// trip condition fed its signal; the sign invariant
  /// asserted for each (Error naming the
  /// element and the sample if it fails); returns whether the device trips at
  /// j, after which every element is disarmed. SolverError naming the signal,
  /// the relay and the time for a non-finite sample.
  bool sample(std::size_t j);
  /// The engine applied the decision at event step `k`, or recorded it as
  /// after the run.
  void applied(std::size_t k, bool after_the_run);
  /// The device left the run by another decision, its own protection's:
  /// every element and its condition disarmed,
  /// so this relay neither samples nor decides again (one trip per
  /// device, the first decision wins). The relay has no trip record of its
  /// own. Allocation-free.
  void disarm();
  /// The test seam's input override:
  /// quantity `q` read from `x` from now on.
  void set_input(Quantity q, const double* x);

  [[nodiscard]] const std::string& device() const {
    return device_;
  }
  [[nodiscard]] std::size_t relayed() const {
    return relayed_;
  }
  [[nodiscard]] std::size_t breaker_samples() const {
    return breaker_samples_;
  }
  [[nodiscard]] RelayReport report() const;
  /// The trip record, when the device tripped.
  [[nodiscard]] bool tripped() const {
    return tripped_;
  }
  [[nodiscard]] TripRecord trip() const;
  [[nodiscard]] std::vector<TripMargin> margins() const;
  /// The bytes the elements' conditions and the RoCoF line of `settings`
  /// need (the memory bound's count, before any is sized).
  [[nodiscard]] static std::size_t bytes(std::span<const ElementSetting> settings, double h_s);

 private:
  struct Armed {
    Element element;
    stl::TripCondition condition;
    std::size_t setting = 0;
    double last = 0.0;
    bool completed = false;
    bool past_at_row0 = false;
  };

  [[nodiscard]] double read(const double* x, std::string_view what, std::size_t j) const;
  [[nodiscard]] bool rocof_domain(std::size_t j);
  /// The RoCoF element's |r| at sample j and whether it is scored there: on
  /// f_meas (`f`) every sample forms r, scored on D_r; on f_bus a masked
  /// sample or a quotient window holding one is not scored.
  [[nodiscard]] std::pair<double, bool> rocof_at(std::size_t j, double f);
  /// SolverError when the RoCoF element on f_bus scored no sample of its
  /// D_r up to the run's last sample.
  void require_scored() const;
  /// The constructor's parts: the built elements armed; the RoCoF quotient
  /// and its exclusion D_r on f_meas or on f_bus.
  void arm_elements();
  void init_rocof(const RelayParams& p);
  [[nodiscard]] std::vector<stl::Tree::Interval> bus_exclusions(const RelayParams& p,
                                                                std::size_t n_r) const;
  bool sample_element(Armed& a, std::size_t j, double x, bool in_domain);
  void trip_at_sample(std::size_t j);
  void disarm_elements();
  [[nodiscard]] std::string signal_name(Quantity q) const;
  [[nodiscard]] std::optional<std::string> curve_not_built(int side) const;
  [[nodiscard]] std::vector<std::string> report_notes() const;

  std::string device_;
  std::string kind_;
  std::string origin_;
  int bus_ = 0;
  double breaker_time_s_ = 0.0;
  std::string breaker_setting_;
  std::size_t breaker_samples_ = 0;
  std::size_t relayed_ = 0;
  RelayGrid grid_;
  RelayInputs in_;
  std::vector<ElementSetting> settings_;
  // vt_fund_min(<bus>), vt_fund_max(<bus>), f_meas(<device>): formed once,
  // for the refusal of a non-finite sample on the step path.
  std::array<std::string, 3> labels_;
  std::vector<Armed> armed_;
  bool rocof_ = false;
  bool rocof_bus_ = false;          // the RoCoF element reads in_.f_bus (RocofSignal::BusFrequency)
  std::string rocof_label_;         // f_bus(<bus>), for the refusal of a non-finite sample
  std::size_t rocof_scored_ = 0;    // samples of D_r on which r of f_bus was scored
  std::size_t rocof_unscored_ = 0;  // samples of D_r with f_bus masked or r not formed
  stl::RocofQuotient quotient_;
  std::vector<stl::Tree::Interval> excluded_;
  std::size_t excluded_cursor_ = 0;
  bool tripped_ = false;
  bool disarmed_ = false;  // the device tripped by another decision (disarm())
  std::size_t trip_sample_ = 0;
  bool after_the_run_ = false;
  std::size_t event_step_ = 0;
};

/// The relays of one run.
class Relays {
 public:
  /// The relays of `params` on `grid`, `inputs` and `relayed` in the same
  /// order (allocates): every element's setting (element_settings: the
  /// curve's count bound), then the memory bound kMaxRelayBytes over every
  /// relay before any ring is sized, then the elements and their
  /// conditions.
  void prepare(std::span<const RelayParams> params, std::span<const RelayInputs> inputs,
               std::span<const std::size_t> relayed, const RelayGrid& grid);
  [[nodiscard]] bool empty() const {
    return relays_.empty();
  }
  /// Common-grid sample j: every relay of a device not yet tripped
  /// (Relay::sample); the decisions of this sample in decisions().
  /// Allocation-free (the decisions' capacity is the relay count).
  void sample(std::size_t j);
  [[nodiscard]] std::span<const Decision> decisions() const {
    return decisions_;
  }
  void applied(const Decision& d, std::size_t k, bool after_the_run);
  /// The engine's relayed device `relayed` tripped by its own protection:
  /// every relay of it disarmed
  /// (Relay::disarm). Allocation-free.
  void device_tripped(std::size_t relayed);
  /// Common-grid sample j and its decisions: each enters the engine's
  /// run-time trip through `schedule(relayed, k)` at k = (j + n_b) `stride`
  /// (M, the run's steps per common step), which returns whether k was past
  /// the run (the decision recorded, nothing applied). The one decision loop
  /// both engines use; allocation-free when `schedule` is.
  template <class Schedule>
  void decide(std::size_t j, std::size_t stride, const Schedule& schedule) {
    sample(j);
    for (const Decision& d : decisions_) {
      const std::size_t k = (j + d.breaker_samples) * stride;
      applied(d, k, schedule(d.relayed, k));
    }
  }
  /// The test seam (SimulatorTestAccess::set_relay_input): Error for a
  /// device with no relay or for the derived RoCoF quantity.
  void set_input(std::string_view device, Quantity q, const double* x);
  /// After prepare(): each relay as built, its trips, its elements'
  /// margins (allocate).
  [[nodiscard]] std::vector<RelayReport> reports() const;
  [[nodiscard]] std::vector<TripRecord> trips() const;
  [[nodiscard]] std::vector<TripMargin> margins() const;

 private:
  std::vector<Relay> relays_;
  std::vector<Decision> decisions_;
};

/// The common grid of a run's relays: M = H / dt, n_H and n_f
/// (protection::common_grid's rule, t_end on the H grid; N' = 1 / (f0 H)
/// an integer, and, for an EMT run's per-phase transducers (`per_phase`
/// true), N = 1 / (f0 dt) too).
/// `NetlistError` through refuse() of the first relay otherwise.
struct RelayRunGrid {
  RelayGrid grid;
  std::size_t stride = 1;
};
[[nodiscard]] RelayRunGrid relay_grid(std::span<const RelayParams> relays, std::size_t n_steps,
                                      double dt_s, double h_s, double t_end_s, double f0_hz,
                                      bool per_phase);

/// The device of relay `p` is the kind it names: a generator relay needs a
/// GENROU machine (a device with a rotor speed), an inverter relay a WECC
/// inverter (a device with a frequency and no rotor). `NetlistError`
/// through refuse(p) otherwise.
void check_device_kind(const RelayParams& p, bool machine, bool inverter);

/// add_relay()'s checks of record `p` (validate, then against the relays
/// added before it, `added`): the build must list its device among the
/// relayed devices (`relayed`), since the breaker a trip opens exists only
/// if the build put it there, so a relay cannot be added after the build;
/// and one relay per device, so a device trips at most once.
/// `NetlistError` through refuse(p), the second naming the first's origin.
void check_relay_added(const RelayParams& p, std::span<const RelayParams> added, bool relayed);

/// A solver failure of a run: the time of the solve or the sample that
/// failed, and the SolverError's message.
struct RunFailure {
  double t_s = 0.0;
  std::string message;
};

/// `step()`, a solve or a sample of the run at `t_s`; a SolverError from it
/// is recorded in `failure` (the outcome's) and rethrown, so it leaves the
/// run as before. Both engines' prepare() and advance() steps go through it.
template <class Step>
void recording_failure(std::optional<RunFailure>& failure, double t_s, const Step& step) {
  try {
    step();
  } catch (const SolverError& e) {
    failure = RunFailure{.t_s = t_s, .message = e.what()};
    throw;
  }
}

/// The outcome of a run from its relays, its specifications' scores
/// and its failure, if it had one, once the run has ended (`ended`: its last
/// step taken, or a failure recorded; Error naming `step` of `n_steps`
/// otherwise); the one assembly both engines use.
[[nodiscard]] OutcomeRecord make_outcome(const Relays& relays,
                                         std::vector<SpecificationScore> specifications,
                                         const std::optional<RunFailure>& failure, bool ended,
                                         std::size_t step, std::size_t n_steps);

}  // namespace dommel::protection
