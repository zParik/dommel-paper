#pragma once

// The online robustness monitors:
// the specifications of a run built as one fixed tree (src/stl/
// specification.hpp) over the signals the engines already compute, fed once
// per common-grid sample after the accepted full step at both fidelities
// (the EMT run's steps n = j M, every RMS step), and the same code over a
// Result in memory (score_recorded, the recorded-probe form). The signals
// read are the transducers' outputs (f_meas, vt_fund, vt_fund_min,
// vt_fund_max of src/protection/transducer.hpp, one evaluation path with
// the probes) and the raw speed and freq for the damping template; the
// derived signals (the RoCoF quotient on its delay line, the
// centre-of-inertia deviation, the damping template's q - A on its two
// sliding-window extremum queues) are formed here. prepare() sizes everything, after the
// memory bound kMaxMonitorBytes; sample() allocates nothing.

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/live_feed.hpp"
#include "dommel/result.hpp"
#include "dommel/stl/params.hpp"

#include "devices/trip_steps.hpp"
#include "stl/clearance.hpp"
#include "stl/fidelity_trace.hpp"
#include "stl/operators.hpp"
#include "stl/specification.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::protection {
// The bus-frequency transducer's output (protection/transducer.hpp), which
// the monitors only point to: declared here so that this header's includers
// do not depend on the transducers.
struct BusFrequencyOutput;
}  // namespace dommel::protection

namespace dommel::stl {

/// The bound on the queues, delay lines and tables of every monitor of one
/// run together [B]: 64 MiB, below the 131 MiB a
/// recorded 12 s 39-bus EMT run costs, so a monitor never costs more than
/// the record it replaces. The transducers the monitors read are bounded by
/// protection::kMaxTransducerBytes. Refused at prepare(), before any queue,
/// line or table is sized, naming the need, the limit and the largest
/// contributor.
inline constexpr std::size_t kMaxMonitorBytes = std::size_t{64} << 20;

/// A trip step that never comes: the stores' own sentinel, so a mask
/// compares like with like.
inline constexpr std::size_t kNoTrip = devices::TripSteps::kNoTrip;

/// One device of a run as the monitors read it: its raw frequency signal
/// (a machine's speed or an inverter's freq, pu), its six-cycle mean f_meas
/// (Hz; null when no specification reads it), the step of the run at which
/// it trips (its store's trip step, kNoTrip until a trip is set; read at
/// every sample, so a run-time trip set later is seen), and for a machine
/// M = 2 H S / S_base, its inertia on the system base.
struct DeviceSignals {
  std::string name;
  const double* raw = nullptr;
  const double* f_meas = nullptr;
  const std::size_t* trip_step = nullptr;
  double inertia_pu = 0.0;
};

/// One bus as the monitors read it: vt_fund, vt_fund_min, vt_fund_max (pu),
/// and its frequency f_bus with the transducer's mask and counts,
/// null when no record reads it.
struct BusSignals {
  int bus = 0;
  const double* fund = nullptr;
  const double* min = nullptr;
  const double* max = nullptr;
  const protection::BusFrequencyOutput* frequency = nullptr;
  /// The one-cycle phasor (re, im) of phases a, b, c (kPhaseParts doubles),
  /// for the fidelity trace of an envelope; null when no trace reads
  /// it.
  const double* phases = nullptr;
};

/// The run the monitors score: f0, the monitor's grid step h_s (the common step
/// H, or for the native records at EMT the engine's own step),
/// M the run's steps per grid step, n_H the
/// last grid sample, the run's common step H (common_h_s: h_s itself except for
/// the EMT engine's native records; a bus-rocof record's criterion is evaluated
/// on it past the search spans, while its clearance and faults lie on H = T_c /
/// 4), the instants [s] at which the
/// run's perturbation windows start and end (attack_edges_s, the clearance
/// criterion's report), every machine and inverter of the run in the builder's
/// device order (the generators in case order, the same at both fidelities),
/// and the buses the specifications read.
struct RunContext {
  double f0_hz = 0.0;
  double h_s = 0.0;
  std::size_t stride = 1;
  std::size_t n_h = 0;
  double common_h_s = 0.0;
  std::vector<double> attack_edges_s;
  std::vector<DeviceSignals> machines;
  std::vector<DeviceSignals> inverters;
  std::vector<BusSignals> buses;
  /// The switch flags of the fidelity trace (each inverter's limiter
  /// flags, 1 or 0) and their labels; empty when no trace is recorded.
  std::vector<const double*> switch_flags = {};
  std::vector<std::string> switch_flag_labels = {};
};

/// The edges of the perturbation windows `windows` that install something
/// (cyber::SnappedWindow::no_op false), as instants [s]: k_on and k_off
/// times each window's snapping step. The engines' attack_edges_s.
[[nodiscard]] std::vector<double> attack_edges(std::span<const cyber::SnappedWindow> windows);

/// What the transducers must provide for `specs` before they are sized:
/// the devices whose f_meas a frequency band or RoCoF reads, the buses an
/// envelope or a vt_fund damping instance reads, the buses whose f_bus a
/// RoCoF that lists buses reads (each once, in first-use order).
/// `machines` and `inverters` are the run's, for the defaults.
struct Needs {
  std::vector<std::string> frequency_means;
  std::vector<int> buses;
  std::vector<int> bus_frequencies;
};
[[nodiscard]] Needs needs(std::span<const Params> specs, std::span<const std::string> machines,
                          std::span<const std::string> inverters);

/// The entry of `bus` in `run.buses`, or null when there is none.
[[nodiscard]] const BusSignals* find_bus(const RunContext& run, int bus);

/// The entry of `bus` in `run.buses`, appended (empty) when there is none:
/// how an engine adds a bus's f_bus beside its voltages.
BusSignals& bus_signals(RunContext& run, int bus);

/// The refusal of a probe f_bus(<bus>), named `probe`, that no rocof
/// record of `run` reads: the transducer's mask and its counts
/// are reported only in such a record's notes, so the probe alone would
/// record masked samples as numbers with no report. `NetlistError` naming
/// the probe, the bus and the record to add; how both engines check their
/// f_bus probes at prepare().
void check_bus_frequency_probe(const RunContext& run, std::string_view probe, int bus);

/// `p` appended to `specs` after validate(p); `NetlistError` beginning with
/// p's origin when `specs` holds a specification of that name already (the
/// simulators' add_specification).
void add_checked(std::vector<Params>& specs, Params p);

/// The inertia M = 2 H S / S_base [pu, system base], formed as (2 H) (S /
/// S_base): the one expression both engines use, so that the centre-of-inertia
/// weights are the same doubles at both fidelities.
[[nodiscard]] inline double inertia_pu(double two_h_s, double base_ratio) {
  return two_h_s * base_ratio;
}

/// The common grid of a run's specifications on `run`: f0, H, M = H / dt
/// (protection::common_stride's rule) and n_H = step_count(t_end, H), with
/// the run's `n_steps` required to be M n_H so that both fidelities score
/// the same samples; `NetlistError` naming the counts otherwise, beginning
/// with the first of `specs`' origin (the records that ask for the grid).
/// The one definition both engines use.
void set_common_grid(RunContext& run, std::span<const Params> specs, std::size_t n_steps,
                     double dt_s, double h_s, double t_end_s, double f0_hz);

/// A run's records split by resolution: the
/// common-grid ones and the native ones, each in record order, and which of the
/// two each record went to, so their scores merge back in record order.
struct ResolutionSplit {
  std::vector<Params> common;
  std::vector<Params> native;
  std::vector<std::uint8_t> native_at;  // 1 when record i is native
};
[[nodiscard]] ResolutionSplit split_by_resolution(std::span<const Params> specs);

/// The unit of a record's margin rho: Hz, Hz/s or pu by template and signal.
[[nodiscard]] std::string unit_of(const Params& p);

/// The exclusion from a RoCoF quotient's samples:
/// each fault's [t_on, t_c + n_r H + T_f] in instants of the common
/// grid `h_s` (T_f = n_f H, the f_meas window), a fault not cleared before the
/// run's last instant `n_h` excluded to n_h, intervals that overlap or touch
/// merged so a sample is excluded once. The
/// one definition the RoCoF template and the inverter relay's RoCoF element
/// use.
[[nodiscard]] std::vector<Tree::Interval> rocof_exclusions(std::span<const Fault> faults,
                                                           double h_s, std::size_t n_h,
                                                           std::size_t n_r, std::size_t n_f);

/// The exclusion of a bus-rocof record:
/// each fault's samples k_on + 1 .. k_* - 1 on the grid `h_s`, k_* =
/// k_c + n_after with n_after = n_x + N_c + n_f + n_r, so that the onset sample
/// k_on (the pre-fault left limit) and k_* are scored; a fault not cleared
/// before the run's last instant `n_h` excluded to n_h; merged as
/// rocof_exclusions merges.
[[nodiscard]] std::vector<Tree::Interval> bus_rocof_exclusions(std::span<const Fault> faults,
                                                               double h_s, std::size_t n_h,
                                                               std::size_t n_after);

/// The rule text of a bus an engine cannot measure, "bus <b> cannot be
/// measured (<why>)", `why` the engine's own lookup message, which says
/// whether the bus is unknown, has no base voltage or is not built: the
/// one text the specifications' and the relays' refusals carry.
[[nodiscard]] std::string bus_refusal(int bus, std::string_view why);

/// The refusal of a bus the engine cannot measure, at the first of `specs` that reads
/// it: "<origin>: specification '<name>': " and bus_refusal(bus, why).
[[noreturn]] void refuse_bus(std::span<const Params> specs, int bus, std::string_view why);

/// Device `name` as the monitors read it (both engines): its raw `kind`
/// value from `device_value(spec, kind, name)`, the engine's lookup, and,
/// when `need` lists it among the frequency means, its f_meas registered
/// with `frequency_means` (the engine's protection::FrequencyMeans, which
/// reads the device's angle and frequency through the same lookup); Error
/// when the device has no `kind` value, which stl::needs rules out.
template <class DeviceValue, class Means>
[[nodiscard]] DeviceSignals device_signals(const Needs& need, const std::string& name,
                                           std::string_view kind, double inertia_pu,
                                           const DeviceValue& device_value,
                                           Means& frequency_means) {
  const std::string spec = std::string(kind) + "(" + name + ") of the specifications";
  const double* raw = device_value(spec, kind, name);
  if (raw == nullptr) {
    throw Error("the specifications: no " + std::string(kind) + " value for " + name);
  }
  const bool mean = std::ranges::find(need.frequency_means, name) != need.frequency_means.end();
  const double* f_meas = nullptr;
  if (mean) {
    const std::string mean_spec = "f_meas(" + name + ") of the specifications";
    f_meas = frequency_means.add(
        mean_spec, name, [&](std::string_view k) { return device_value(mean_spec, k, name); });
  }
  return {.name = name, .raw = raw, .f_meas = f_meas, .inertia_pu = inertia_pu};
}

/// The trip step of device `name` in the first of `stores` that can trip
/// it (DeviceStore::trip_index, trip_step), or null; for either engine's
/// device stores.
template <class Stores>
[[nodiscard]] const std::size_t* trip_step_in(const Stores& stores, std::string_view name) {
  for (const auto& store : stores) {
    if (const std::optional<std::size_t> d = store->trip_index(name)) {
      return store->trip_step(*d);
    }
  }
  return nullptr;
}

class Monitor;

/// Every device of `run` bound to its trip step in `stores` (after the
/// stores' event_steps of this prepare(), which set them).
template <class Stores>
void bind_trip_steps(RunContext& run, const Stores& stores) {
  for (DeviceSignals& d : run.machines) {
    d.trip_step = trip_step_in(stores, d.name);
  }
  for (DeviceSignals& d : run.inverters) {
    d.trip_step = trip_step_in(stores, d.name);
  }
}

/// bind_trip_steps(run, stores), then `monitor.prepare(specs, run)`: the
/// RMS engine's last monitor step of prepare().
template <class Stores>
void prepare_monitor(Monitor& monitor, std::span<const Params> specs, RunContext& run,
                     const Stores& stores);

class Monitor {
 public:
  /// Builds the specifications on `run` (allocates): every refusal of the
  /// specification rules that needs the run,
  /// a `NetlistError` beginning with the record's origin (a
  /// horizon past n_H, a range of no instant, an unknown device or bus, a
  /// damping record with no clearing time and no t_ref_s, the memory bound),
  /// then the queues, lines and tables sized: build(), then allocate().
  void prepare(std::span<const Params> specs, RunContext run);
  /// prepare()'s first half: every refusal, this monitor's own memory bound
  /// included, and bytes() counted; nothing sized yet.
  void build(std::span<const Params> specs, RunContext run);
  /// prepare()'s second half: the queues, lines and tables build() counted
  /// sized (allocates), and every state reset to the start of a run.
  void allocate();
  /// The bound kMaxMonitorBytes on `a` and `b` together (the EMT run's
  /// common-grid and native monitors),
  /// after both build() and before either allocate():
  /// `NetlistError` at the largest contributor's origin, naming the need
  /// and the limit, when their bytes add up to more.
  static void check_total_bytes(const Monitor& a, const Monitor& b);
  [[nodiscard]] bool empty() const {
    return specs_.empty();
  }
  /// Common-grid sample j, read after the accepted full step into the run's
  /// step j M (j = 0: row 0, at prepare()). `SolverError` naming the
  /// signal, the specification and the time for a non-finite sample it
  /// reads.
  void sample(std::size_t j);
  /// Every specification's score so far (allocates: after the run).
  [[nodiscard]] std::vector<SpecificationScore> scores() const;
  /// `split`'s scores in record order from the monitor of its common
  /// records and that of its native ones (allocates: after the run).
  [[nodiscard]] static std::vector<SpecificationScore> merged_scores(const ResolutionSplit& split,
                                                                     const Monitor& common,
                                                                     const Monitor& native);
  /// The formulas (ranges) of every specification, the count scores()
  /// lists.
  [[nodiscard]] std::size_t formula_count() const;
  /// `split`'s formulas in the order of merged_scores(), each scored so far:
  /// the common monitor has read
  /// `common_taken` samples and the native one `native_taken`. Throws
  /// `Error` when `out` does not hold exactly every formula. Allocates
  /// nothing.
  static void merged_live_scores(const ResolutionSplit& split, const Monitor& common,
                                 std::size_t common_taken, const Monitor& native,
                                 std::size_t native_taken, std::span<LiveFormulaScore> out);
  /// This monitor's formulas in the order of scores(), each scored so far
  /// after `taken` samples (one monitor: the RMS engine's). Throws `Error`
  /// when `out` does not hold exactly formula_count(). Allocates nothing.
  void live_scores_into(std::size_t taken, std::span<LiveFormulaScore> out) const;
  /// The trace's signals as a plot sees them, `spec_of` mapping this
  /// monitor's specification index to the case's (allocates: after
  /// prepare()).
  [[nodiscard]] std::vector<LiveTraceSignal> live_trace_signals(
      std::span<const std::size_t> spec_of) const;
  /// The trace signals each formula of specification `index` reads, in
  /// its scores() order (allocates; for a display after prepare()).
  [[nodiscard]] std::vector<std::vector<std::size_t>> formula_signals(std::size_t index) const;
  /// Drops the trace before allocate() (a live trace above
  /// kMaxFidelityBytes: the run goes on without it, and says so).
  void drop_trace();
  /// The bytes of the queues, lines and tables of specification `s` (the memory
  /// of the monitor), and of every
  /// specification.
  [[nodiscard]] std::size_t bytes(std::size_t s) const;
  [[nodiscard]] std::size_t bytes() const;

  /// The fidelity trace: a row at
  /// every `stride`-th sample of this monitor's grid; 0, the default,
  /// records none. Before build().
  void set_trace(std::size_t stride);
  [[nodiscard]] const FidelityTrace& trace() const {
    return trace_;
  }
  /// The bound kMaxFidelityBytes on the traces of `a` and `b` together (a
  /// run's common-grid and native monitors), after both build() and before
  /// either allocate(): `NetlistError` at the first record of the monitor
  /// with the larger trace, naming the need and the limit.
  static void check_trace_bytes(const Monitor& a, const Monitor& b);
  /// The largest slack n_i h - T_i [s] of an envelope specification's
  /// snapped band durations;
  /// 0 for every other template.
  [[nodiscard]] double snap_slack_s(std::size_t spec) const;
  /// The number of signals (the length of a replay's spans).
  [[nodiscard]] std::size_t signal_count() const {
    return signals_.size();
  }
  /// This monitor's specifications, signals and tree without any source:
  /// every pointer into the run nulled, no trace, its state reset (allocates).
  /// What a verifier replays a level's trace through after the run's
  /// simulator is gone.
  [[nodiscard]] Monitor replica() const;
  /// The form the tree evaluates in (stl::Tree::set_bound).
  void set_bound(Bound b) {
    tree_.set_bound(b);
  }
  /// Sample j of this monitor's grid with every signal's value (the lower
  /// end in a bounded form), presence and, in a bounded form, upper end
  /// given instead of read: L_hat and the tree as sample() updates them,
  /// with nothing derived (so a damping record's bound, which reads A_0
  /// from its margin's derived state, lacks that term). On a replica, in
  /// order from j = 0. Error for a
  /// span whose size is not signal_count() (upper: 0 or signal_count()).
  void replay(std::size_t j, std::span<const double> value, std::span<const std::uint8_t> present,
              std::span<const double> upper = {});

 private:
  enum class Kind : std::uint8_t { Read, Rocof, CoiDeviation, DampingMargin };
  static constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
  struct Signal {
    Kind kind = Kind::Read;
    std::size_t spec = kNone;
    std::string label;
    std::string device = {};  // a read's device, for the trip notes; empty for a bus
    const double* source = nullptr;
    const std::size_t* trip = nullptr;
    std::size_t from = kNone;  // a derived signal's operand
    // L_hat leaves out the differences within lip_window + 1 samples after
    // an event step: the transducer's
    // window of the signal (0 for a raw one), and how many it left out.
    std::size_t lip_window = 0;
    std::size_t lip_excluded = 0;
    // The first sample whose difference L_hat counts: 0, or for a damping
    // template's x the first sample its A windows read (j0 - n_w).
    std::size_t lip_from = 0;
    double f0_hz = 0.0;           // CoiDeviation: f0
    double sigma_per_s = 0.0;     // DampingMargin: sigma_min
    std::size_t window = 0;       // the RoCoF's n(T_r), the damping window's samples
    std::size_t storage = kNone;  // its RoCoF quotient, or its first damping queue
    std::size_t j0 = 0;           // the damping reference's first instant
    double kappa = 0.0;
    double eps_x = 0.0;  // DampingMargin: eps in the unit of x (Hz or pu)
    double kappa_a0 = 0.0;
    double a0 = 0.0;
    std::size_t table = kNone;
    std::size_t table_length = 0;
    bool have_last = false;
    double last = 0.0;
    double l_hat = 0.0;
    // A read of f_bus, its transducer's output (mask and counts);
    // the samples the mask left out (a read of f_bus) or the quotients not
    // formed because their window held a masked f_bus (a RoCoF on it).
    const protection::BusFrequencyOutput* frequency = nullptr;
    std::size_t masked = 0;
    // A bus-rocof quotient: its clearance criterion, or kNone.
    std::size_t clearance = kNone;
    // The fidelity trace's rule for it, and an envelope read's bus.
    TraceRule rule = TraceRule::Smooth;
    int bus = 0;
  };
  struct Spec {
    std::string name;
    std::string origin;
    Template kind = Template::FrequencyBand;
    std::string unit;
    std::vector<std::size_t> ranges;
    std::vector<std::size_t> predicate_signals;
    std::vector<std::size_t> damping_x;
    std::vector<std::string> notes;
    std::vector<std::size_t> events;  // the faults' onsets and clearings, instants
    std::size_t queue_entries = 0;
    std::size_t ring_bytes = 0;
    int depth = 1;
    DampingConstants damping{};
    double snap_slack_s = 0.0;
  };
  struct Coi {
    std::vector<std::size_t> speed;
    std::vector<double> inertia;
    std::vector<double> weight;
    std::size_t in_service = kNone;
    std::size_t spec = kNone;  // the first specification that reads it
    bool needed = false;
    bool present = false;
    double value = 0.0;
  };
  struct Range {
    std::size_t first = 0;
    std::size_t last = 0;
  };
  /// A device a record names, and whether it is a machine (else an inverter).
  struct Device {
    const DeviceSignals* signals = nullptr;
    bool machine = false;
  };

  void build_spec(const Params& p);
  void build_frequency_band(const Params& p, Spec& s, Range r);
  void build_rocof(const Params& p, Spec& s, Range r);
  void build_bus_rocof(const Params& p, Spec& s, Range r, std::size_t n_r);
  std::size_t add_quotient(const Params& p, Spec& s, Range r, std::size_t f, std::string label,
                           std::size_t n_r, const std::vector<Tree::Interval>& excluded,
                           std::size_t extra_lip = 0);
  /// T_x of bus-rocof record `p` in samples of the monitor's
  /// grid, after its refusals, the samples of that grid per step of the
  /// run's common grid (the late nodes' stride) and per H = T_c / 4 (T_x's
  /// unit).
  struct ClearanceSteps {
    std::size_t n_x = 0;
    std::size_t stride = 1;
    std::size_t per_h = 1;
  };
  [[nodiscard]] ClearanceSteps clearance_steps(const Params& p) const;
  [[nodiscard]] ClearanceSetup clearance_setup(const Params& p, Range r, std::size_t n_r,
                                               const ClearanceSteps& c,
                                               std::vector<Tree::Interval> excluded) const;
  void build_envelope(const Params& p, Spec& s, Range r);
  void build_damping(const Params& p, Spec& s, Range r);
  [[nodiscard]] std::vector<std::pair<std::string, std::size_t>> damping_signals(const Params& p,
                                                                                 Spec& s,
                                                                                 std::size_t spec,
                                                                                 bool speed);
  [[nodiscard]] Range range_of(const Params& p, Spec& s) const;
  [[nodiscard]] std::vector<Device> devices_of(const Params& p) const;
  [[nodiscard]] const BusSignals& bus_of(const Params& p, int bus) const;
  [[nodiscard]] std::vector<Tree::Interval> fault_exclusions(const Params& p) const;
  [[nodiscard]] std::size_t clearing_instant(const Params& p) const;
  [[nodiscard]] std::size_t reference_instant(const Params& p, Spec& s, bool speed,
                                              std::size_t n_w) const;
  std::size_t add_signal(Signal s);
  std::size_t add_read(std::size_t spec, std::string label, const double* source,
                       const DeviceSignals* device, std::size_t window);
  void note_terminal_bus(Spec& s, int bus) const;
  [[nodiscard]] bool near_event(const Signal& s, std::size_t j) const;
  void add_range(const Params& p, Spec& s, std::size_t root, Range r, std::string label,
                 std::vector<Tree::Interval> excluded = {});
  [[nodiscard]] std::size_t largest_spec() const;
  [[noreturn]] void refuse_bytes(std::size_t total) const;
  /// The grid step `t_s` of the record field `field` snaps to, with a note
  /// in `s` when it is off the grid.
  [[nodiscard]] std::size_t snap_endpoint(Spec& s, std::string_view field, double t_s) const;
  [[noreturn]] static void refuse_at(const Spec& s, const std::string& message);
  void read_signal(Signal& s, std::size_t i, std::size_t n, std::size_t j);
  void derive_signal(Signal& s, std::size_t i, std::size_t j);
  void derive_rocof(Signal& s, std::size_t i, std::size_t j);
  void update_coi();
  void update_lipschitz(Signal& s, std::size_t i, std::size_t j);
  [[nodiscard]] SpecificationScore score(std::size_t index) const;
  std::size_t live_score_into(std::size_t index, std::size_t taken,
                              std::span<LiveFormulaScore> out) const;
  [[nodiscard]] TraceLayout trace_layout() const;
  [[nodiscard]] std::size_t first_event_sample() const;
  void add_trip_notes(std::size_t spec, SpecificationScore& out) const;
  void add_mask_notes(std::size_t spec, SpecificationScore& out) const;
  void add_clearance_notes(std::size_t spec, SpecificationScore& out) const;
  void add_damping_bound(const Spec& s, SpecificationScore& out) const;

  /// N' = 1 / (f0 H), which the frequency signals need an integer
  /// (protection::samples_per_cycle's refusal otherwise).
  [[nodiscard]] std::size_t whole_cycle() const;
  /// n_f = 6 N', f_meas's and f_bus's window.
  [[nodiscard]] std::size_t frequency_window() const;
  /// vt_fund's read window in samples of H: the samples j - n .. j its
  /// transducer reads, ceil(L / M) for the window's L = read_steps on the
  /// run's step H / M,
  /// N' when N' is an integer.
  [[nodiscard]] std::size_t vt_read_window() const;

  RunContext run_;
  /// whole_cycle()'s value, formed on first use per build().
  mutable std::optional<std::size_t> whole_cycle_;
  std::size_t n_read_ = 0;  // vt_read_window()
  std::vector<Spec> specs_;
  std::vector<Signal> signals_;
  std::vector<double> value_;
  std::vector<std::uint8_t> present_;
  std::vector<RocofQuotient> quotients_;
  std::vector<ExtremumQueue> queues_;
  std::vector<std::vector<double>> tables_;
  std::vector<ClearanceSetup> clearance_setups_;
  std::vector<Clearance> clearances_;
  Coi coi_;
  Tree tree_;
  std::size_t trace_stride_ = 0;
  FidelityTrace trace_;
};

template <class Stores>
void prepare_monitor(Monitor& monitor, std::span<const Params> specs, RunContext& run,
                     const Stores& stores) {
  bind_trip_steps(run, stores);
  monitor.prepare(specs, run);
}

/// What one run leaves for the fidelity scoring verifier:
/// its records' split, the replicas of
/// its common-grid and native monitors (Monitor::replica) and their traces
/// without sources (FidelityTrace::detached), with the rows the run recorded.
struct FidelityRecord {
  ResolutionSplit split;
  Monitor common;
  Monitor native;
  FidelityTrace common_trace;
  FidelityTrace native_trace;
};

/// The record of a run from its split and monitors (allocates: after the
/// run). A monitor of no record gives an empty replica and an off trace.
[[nodiscard]] FidelityRecord fidelity_record(const ResolutionSplit& split, const Monitor& common,
                                             const Monitor& native);

/// The presence of every signal at row `row` of `trace` (its kPresentAtRow
/// bits), the presence a replay of the row gives the tree.
[[nodiscard]] std::vector<std::uint8_t> row_presence(const FidelityTrace& trace, std::size_t row);

/// The scores of `trace`'s recorded rows replayed in order through a copy
/// of `replica` in its value form (Monitor::replay, row r as sample r of the
/// replica's grid): on the run's own trace at stride 1 the run's scores bit
/// for bit (the null). Error when the
/// trace's signals are not the replica's. Allocates.
[[nodiscard]] std::vector<SpecificationScore> replay_scores(const Monitor& replica,
                                                            const FidelityTrace& trace);

/// One device of a recorded run: its name, a machine's inertia (as
/// DeviceSignals) and the common sample at whose step it tripped, if it did.
struct RecordedDevice {
  std::string name;
  double inertia_pu = 0.0;
  std::optional<std::size_t> trip_sample = std::nullopt;
};

/// A Result in memory whose rows are the samples j = 0 .. n_H of its grid
/// h_s (the common grid: an RMS run, or an EMT run recorded every M steps;
/// or, for native records, an engine's own step), with the columns the
/// specifications read under their probe names
/// (f_meas(<device>), speed(<machine>), freq(<inverter>), vt_fund(<bus>),
/// vt_fund_min(<bus>), vt_fund_max(<bus>)).
struct RecordedRun {
  double f0_hz = 0.0;
  double h_s = 0.0;
  std::vector<RecordedDevice> machines = {};
  std::vector<RecordedDevice> inverters = {};
};

/// The recorded-probe form: the same Monitor fed the
/// result's rows in order, so on the same doubles its scores are bit-equal
/// to the online ones. `NetlistError` for a column it needs that `result`
/// lacks (Result::column's), and the Monitor's refusals.
[[nodiscard]] std::vector<SpecificationScore> score_recorded(const Result& result,
                                                             std::span<const Params> specs,
                                                             const RecordedRun& run);

}  // namespace dommel::stl
