#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iosfwd>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel {

/// The robustness of one formula of a specification over its outer range:
/// one band of one bus, one machine's
/// frequency, and so on, named by `label`. `scored` is false when every
/// sample it would read is masked (a tripped device's signals); then
/// it has no value.
struct FormulaScore {
  std::string label;
  bool scored = false;
  double rho = 0.0;
  /// The common-grid instant that attains rho (the first, at a tie between
  /// instants) and its time [s].
  std::size_t instant = 0;
  double t_s = 0.0;
  /// The binding sample and its time [s]: the sample whose
  /// predicate value is rho. It is `instant` for a formula with no window
  /// inside its range (rocof, a frequency band, a 0 s envelope band); for an
  /// envelope band of n samples, whose instant is its window's start, it is
  /// the sample in [instant, instant + n] where the window's F attains rho,
  /// the earliest at a tie.
  /// On the same grid as `instant`.
  std::size_t sample = 0;
  double sample_t_s = 0.0;
};

/// The run summary of one specification at either fidelity (src/stl/):
/// its robustness rho, the minimum
/// over its formulas (rho > 0 satisfied, rho < 0 violated, rho = 0 reported
/// as a tie), in `unit` (Hz, Hz/s or pu); the formula and instant that
/// attain it; the a-posteriori Lipschitz estimate L_hat = max_j |mu_{j+1} -
/// mu_j| / H over its predicate signals, leaving out the differences within
/// one transducer window after each fault's onset and clearing (the count
/// in lipschitz_excluded), a lower bound on L by the mean value theorem, and
/// the sampling bound d L_hat H / 2 (d the nesting depth of temporal
/// operators) evaluated with it, which is
/// therefore an estimate, not a guarantee; `notes` what the run reports and
/// does not refuse (a range end off the common grid, snapped as event times
/// are; the damping reference's first window; a terminal bus named; a
/// device's trip and the instant its masks start).
struct SpecificationScore {
  std::string name;
  std::string kind;
  std::string unit;
  bool scored = false;
  double rho = 0.0;
  bool tie = false;
  std::size_t instant = 0;
  double t_s = 0.0;
  /// The binding formula's binding sample and its time (FormulaScore).
  std::size_t sample = 0;
  double sample_t_s = 0.0;
  std::string formula;
  double lipschitz_hat = 0.0;
  std::string lipschitz_signal;
  /// The differences left out of lipschitz_hat for its signal: those within
  /// one transducer window after an event step.
  std::size_t lipschitz_excluded = 0;
  double bound_estimate = 0.0;
  std::vector<FormulaScore> formulas;
  std::vector<std::string> notes;
};

/// Whether a specification's margin is undecided at the grid: |rho| within
/// its sampling bound estimate, so the time step could move rho across zero.
/// The one classification the CLI's
/// summary and the terminal view both use.
[[nodiscard]] inline bool undecided_at_the_grid(double rho, double bound_estimate) {
  return std::abs(rho) <= bound_estimate;
}

/// One definite-time element of a relay as built for a run:
/// its name (the cell's comparison,
/// pickup and delay, e.g. "27 < 0.45 pu for 0.15 s"), the signal it reads
/// (vt_fund_min(<bus>), vt_fund_max(<bus>), f_meas(<device>) or
/// rocof(<device>)), where its setting comes from (the standard's cell
/// cited, with the delegation it rests on and "default", or "set by the
/// case"), its count N_e = n(T_e) + 1 on the common grid, and whether its
/// signal was past pickup at row 0 (a case whose steady state is a
/// trip state is worth knowing).
struct RelayElementReport {
  std::string name;
  std::string signal;
  std::string setting;
  std::size_t samples = 0;
  bool past_at_row0 = false;
};

/// The relay of one device as built for a run: its kind ("generator" or
/// "inverter"), the bus it measures at, its breaker time T_b with where it
/// comes from and its count n_b = n(T_b), every element built, every element
/// of its record or of the standards' settings tables that cannot complete
/// inside the run (N_e > n_H + 1; the curve elements as index ranges),
/// and notes (a terminal bus named where the standards measure at the high
/// side).
struct RelayReport {
  std::string device;
  std::string kind;
  int bus = 0;
  double breaker_time_s = 0.0;
  std::string breaker_setting;
  std::size_t breaker_samples = 0;
  std::vector<RelayElementReport> elements = {};
  std::vector<std::string> not_built = {};
  std::vector<std::string> notes = {};
};

/// The network interface of one WECC inverter as built for an EMT run:
/// the run's step dt_s and
/// the terminal's step-scale node impedance c [pu of the inverter base] at
/// that step and the initial switch states, the largest over the
/// zero-sequence-free subspace. The inverter stamps nothing (k = 0); c sets the size c dI of the
/// inductive spike that a jump dI of its command leaves at the terminal. On an unbalanced
/// terminal c is the larger eigenvalue.
struct InterfaceReport {
  std::string device;
  double dt_s = 0.0;
  double c_pu = 0.0;
  /// What the terminal runs with after the damper certificate:
  /// "explicit", "cover" or "none".
  std::string damper;
  /// A certificate of the initial topology counted zeros outside the contour
  /// with the terminal's damper and again without it: U_0 > 0, U_0 = N(D_0)
  /// + 2 p; reported, not refused.
  /// U_0 is the closed loop's count, not the terminal's
  /// own: p = N(det A_1) - N(Y_1) counts the open-loop zeros of the whole
  /// network that the terminal does not see, which on a first pass include
  /// other units'. The four counts below are that
  /// certificate's (the first such record); all zero when the flag is false.
  bool unstable_at_rest = false;
  int rest_count = 0;        // U_0
  int rest_short_poles = 0;  // p
  int rest_open_zeros = 0;   // N(det A_1), every terminal's open-loop zeros
  int rest_y_count = 0;      // N(Y_1) of this terminal
  /// c |J_F|, the loop gain of the inverter pre-step's coupling error at the
  /// rest: the chain's one-step feedthrough from the terminal voltage times
  /// c; reported, not refused.
  double feedthrough_gain = 0.0;
};

/// A relay's trip decision: the device, every element that completed
/// its count on the decision sample with its signal's value there, the
/// sample j and its time t_j, and the event step k = (j + n_b) M at which
/// the trip acts, or `after_the_run` when k is not below the run's steps (a
/// decision at t_end, or one whose breaker time passes it: recorded,
/// nothing applied, the waveform the run's own). A device's own protection
/// (the element "dc_uv") decides at a grid step,
/// not on the common grid, and acts at once with no breaker time: its record
/// holds that EMT step n in `sample` and in `event_step`, and t_n in `t_s`.
struct TripRecord {
  std::string device;
  std::vector<std::string> elements = {};
  std::vector<double> values = {};
  std::size_t sample = 0;
  double t_s = 0.0;
  bool after_the_run = false;
  std::size_t event_step = 0;
};

/// The trip margin -rho(psi_e) of one element:
/// rho(psi_e) the maximum over the windows of
/// N_e consecutive samples of its armed range of the window's minimum of
/// mu_e, in the signal's `unit`; positive while the element has not tripped
/// and not tied, the distance by which its closest window missed. `scored`
/// is false when the armed range holds no whole window (the device tripped
/// by another element before N_e samples). `tie` at rho = 0, where the
/// element's direction decides; `instant` is the first sample of the
/// window that attains rho, at `t_s`. `tripped` is whether the element
/// completed its count.
struct TripMargin {
  std::string device;
  std::string element;
  std::string unit;
  bool scored = false;
  double margin = 0.0;
  bool tripped = false;
  bool tie = false;
  std::size_t instant = 0;
  double t_s = 0.0;
};

/// The kind of a run's outcome:
/// `SolverFailure` when the run stopped on a SolverError, else `Trip` when a
/// device tripped, else `Finished` (t_end reached with no trip). A run whose
/// blocks' limits hold an unstable loop in a bounded oscillation to t_end
/// is `Finished` or `Trip`, and its specifications decide its score.
enum class OutcomeKind : std::uint8_t { Finished, Trip, SolverFailure };
/// "finished", "trip", "solver_failure".
[[nodiscard]] std::string_view to_string(OutcomeKind k);

/// One run's outcome: its kind, a solver failure's time (the time
/// of the solve or sample that failed) and message, the trips (also those
/// before a failure), each element's trip margin, and beside the kind the
/// robustness of every specification of the run, so a run that came close
/// to a trip, or a limit cycle, is scored and not only counted.
struct OutcomeRecord {
  OutcomeKind kind = OutcomeKind::Finished;
  double failure_t_s = 0.0;
  std::string failure_message;
  std::vector<TripRecord> trips;
  std::vector<TripMargin> margins;
  std::vector<SpecificationScore> specifications;
};

/// Recorded waveforms of one run at either fidelity (EMT or RMS): one time
/// column plus one column per probe, all of the length the run plans (row 0
/// the initial state at t = 0; a run of N steps recorded every s steps has
/// N / s + 1 rows). The constructor allocates every column; record() fills
/// the next row in place and never allocates, so an engine's time loop stays
/// allocation-free. A run that ends early keeps the rows recorded so far:
/// rows() counts them and write_csv writes only those; the columns hold the
/// planned length, the rows past rows() unset.
class Result {
 public:
  Result() = default;
  /// `names` the probe columns in recording order; `rows_planned` the rows
  /// the run will record (row 0 the initial state). Throws `NetlistError`
  /// for a repeated name.
  Result(std::vector<std::string> names, std::size_t rows_planned);

  /// Writes row rows(): time `t_s` and `values`, one per name in order.
  /// Throws `Error` if every planned row is recorded already or
  /// values.size() != names().size(); nothing is written in either case.
  void record(double t_s, std::span<const double> values);

  [[nodiscard]] const std::vector<double>& time() const;
  /// Column of the probe named `probe` (e.g. "v(n1)", "i(L1)"). Throws
  /// `NetlistError` if no such probe was recorded.
  [[nodiscard]] const std::vector<double>& column(std::string_view probe) const;
  [[nodiscard]] const std::vector<std::string>& names() const;
  /// Rows recorded so far: every planned row after a completed run, fewer
  /// after one that ended early (an error, a stop request), 0 before the
  /// first record() (an engine records row 0 in its prepare()).
  [[nodiscard]] std::size_t rows() const;
  /// Writes a CSV file with header "t,<names...>" and the rows() recorded
  /// rows, values printed %.17g.
  /// Throws `dommel::Error` if the file cannot be written.
  void write_csv(const std::filesystem::path& path) const;
  /// Writes the same CSV (header "t,<names...>", the recorded rows, values
  /// printed %.17g) to an already-open stream. Throws `dommel::Error` if the
  /// stream is left in a failed state after writing.
  void write_csv(std::ostream& out) const;

 private:
  std::vector<double> time_;
  std::vector<std::string> names_;
  std::vector<std::vector<double>> columns_;
  std::size_t rows_ = 0;  // recorded so far (record)
};

}  // namespace dommel
