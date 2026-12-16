#pragma once

#include <complex>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::compare {

/// A CSV file as written by `dommel::Result::write_csv` ("t,<names...>" header,
/// one row per sample) or an equivalent reduced reference recording: the
/// first column is always the time axis, whatever its header name (Dommel's
/// own CSVs call it "t"; the reduced ParaEMT references call it "Time" --
/// `read_csv` does not care which). Every remaining column is named after
/// its header cell.
struct Csv {
  std::vector<double> time;
  std::vector<std::string> names;
  std::vector<std::vector<double>> columns;

  /// The column named `name` (same order as `time`). Throws `NetlistError`
  /// if no such column exists.
  [[nodiscard]] const std::vector<double>& column(std::string_view name) const;
};

/// Parses CSV text held in memory: header row, then one or more data rows,
/// comma separated, ragged rows rejected. `time` must be non-decreasing.
/// `source_name` labels the document in error messages ("<source_name>:
/// <line>: <reason>"). Throws `NetlistError` for a header with fewer than
/// one column, a row whose field count does not match the header, a
/// non-numeric field, a non-finite field (NaN or +/-Infinity -- accepted by
/// the underlying parser's grammar but rejected here, naming the column, so
/// a diverged run's "nan" cells fail loudly instead of propagating into an
/// undiagnosed NaN/Infinity result), a document with no data rows, or a
/// time column that decreases.
[[nodiscard]] Csv parse_csv(std::string_view text, std::string_view source_name = "<string>");

/// Reads a CSV file (see `parse_csv`). Throws `NetlistError`
/// ("<path>: cannot open file") if `path` cannot be opened, else whatever
/// `parse_csv` throws with `path` as the source name.
[[nodiscard]] Csv read_csv(const std::filesystem::path& path);

/// Which normalisation `nrmse_table` reports for a signal: `Nrmse` is the
/// normal RMS(error) / (max - min of the adjusted reference) result;
/// `MaxAbs` is max(|error|) over the window, used when the adjusted
/// reference has zero range over the window (NRMSE has no defined
/// normalisation there) or when a `Signal` requests it explicitly.
enum class Metric : std::uint8_t { Nrmse, MaxAbs };

/// "nrmse" or "max_abs" (the same spelling the map file's `metric` key
/// accepts).
[[nodiscard]] std::string_view to_string(Metric metric);

/// One `[[signal]]` entry of a comparison map file: `ours` and `ref` are
/// column names (looked up in the "ours" and "ref" `Csv` respectively).
///
/// The reference value is `ref_scale * (ref[ref] - ref[ref_minus]) +
/// ref_offset` when `ref_minus` is set, else `ref_scale * ref[ref] +
/// ref_offset` (`ref_minus` names a second column of the *reference*
/// file, e.g. a reference machine's angle, so the comparison uses a
/// relative quantity such as rotor angle measured against that machine).
///
/// The "ours" value compared against it is `ours[ours] - ours[ours_minus]`
/// when `ours_minus` is set (a column of the "ours" file, symmetric to
/// `ref_minus`; both interpolated onto the same query time before
/// subtracting -- needed for the same relative-angle comparison on
/// Dommel's own side, since `angle(<machine>)` is an absolute probe),
/// else plain `ours[ours]`.
///
/// `metric`, if set, forces `nrmse_table`'s choice of `Metric` for this
/// signal instead of the default (attempt `Nrmse`, falling back to
/// `MaxAbs` only if the adjusted reference is constant over the window).
struct Signal {
  std::string ours;
  std::string ref;
  double ref_scale = 1.0;
  double ref_offset = 0.0;
  std::optional<std::string> ref_minus;
  std::optional<std::string> ours_minus;
  double threshold = 0.0;
  std::optional<Metric> metric;
};

/// Parses comparison map TOML text held in memory: zero or more
/// `[[signal]]` tables, each with required string keys `ours`, `ref`,
/// required number key `threshold`, optional number keys `ref_scale`
/// (default 1.0), `ref_offset` (default 0.0), optional string keys
/// `ref_minus`, `ours_minus`, and optional string key `metric` ("nrmse" or
/// "max_abs"). `source_name` labels the document in error messages
/// ("<source_name>:<line>: <reason>"). Throws `NetlistError` for malformed
/// TOML, a wrong-typed or unknown key, an unrecognised `metric` value, or
/// a missing required key.
[[nodiscard]] std::vector<Signal> parse_map(std::string_view text,
                                            std::string_view source_name = "<string>");

/// Reads a comparison map file (see `parse_map`). Throws `NetlistError`
/// ("<path>: cannot open file") if `path` cannot be opened, else whatever
/// `parse_map` throws with `path` as the source name.
[[nodiscard]] std::vector<Signal> read_map(const std::filesystem::path& path);

/// A closed time interval `[begin, end]` restricting a comparison to part
/// of the reference recording; either bound left unset (`std::nullopt`)
/// means unbounded on that side.
struct Window {
  std::optional<double> begin;
  std::optional<double> end;
};

/// One row of an NRMSE comparison table: `ours`/`ref`/`threshold` echo the
/// `Signal` compared; `metric` says which normalisation `value` uses
/// (`Nrmse`: RMS(error) / (max - min of the adjusted reference signal),
/// `MaxAbs`: max(|error|)), both over `window`, where `error` is the
/// (possibly `ours_minus`-adjusted) "ours" value, linearly interpolated
/// onto each in-window `ref` sample time, minus the (possibly
/// `ref_minus`-adjusted) reference value -- see `Signal`'s doc comment;
/// `pass` is `value <= threshold`.
struct SignalResult {
  std::string ours;
  std::string ref;
  double value = 0.0;
  Metric metric = Metric::Nrmse;
  double threshold = 0.0;
  bool pass = false;
};

/// One signal's in-window comparison samples (see `nrmse_table`): each
/// in-window reference time, the error there ("ours", interpolated, minus
/// the adjusted reference, both as `Signal` describes) and the adjusted
/// reference value. `nrmse_table` reduces exactly these; they are exposed
/// for other statistics of the same samples.
struct SignalErrors {
  std::vector<double> time;
  std::vector<double> error;
  std::vector<double> ref;
};

/// The samples of `signal` over `window`. Throws what `nrmse_table` throws
/// for that signal: `NetlistError` for an unknown column, a time outside
/// "ours"'s range (beyond 1e-9 s), or no sample in the window.
[[nodiscard]] SignalErrors signal_errors(const Csv& ours, const Csv& ref, const Signal& signal,
                                         const Window& window = {});

/// Computes the comparison table for every entry of `map`: for each
/// in-window sample time of `ref`'s time column, `ours`'s (and, if set,
/// `ours_minus`'s) named column is linearly interpolated onto that time
/// (extrapolation beyond `ours`'s own time range is accepted only within
/// 1e-9 s, absorbing floating-point step rounding; a genuinely out-of-range
/// time throws `NetlistError`, since silently holding the first/last value
/// -- appropriate for a source waveform -- would instead mask a real
/// difference in coverage between the two recordings being compared).
/// `window` restricts the compared `ref` sample times to
/// `[window.begin, window.end]` (either side unbounded when unset);
/// `NetlistError` if that leaves no samples.
///
/// The metric per signal is `Signal::metric` if set; otherwise `Nrmse`,
/// unless the adjusted reference is constant over the window (max - min ==
/// 0, so NRMSE has no defined normalisation), in which case it falls back
/// to `MaxAbs` rather than throwing (a flat reference recording -- e.g. a
/// quiet stretch of a "flat start" run -- is a legitimate input, not an
/// error). `Signal::metric == Nrmse` explicitly still falls back to
/// `MaxAbs` on a zero-range window for the same reason; `Signal::metric ==
/// MaxAbs` always computes `MaxAbs` directly (no range check).
///
/// Throws `NetlistError` if any `Signal::ours`/`ours_minus` is not a
/// column of `ours`, or `Signal::ref`/`ref_minus` is not a column of
/// `ref`.
[[nodiscard]] std::vector<SignalResult> nrmse_table(const Csv& ours, const Csv& ref,
                                                    const std::vector<Signal>& map,
                                                    const Window& window = {});

/// True if every row of `table` has `pass == true` (vacuously true for an
/// empty table).
[[nodiscard]] bool all_pass(const std::vector<SignalResult>& table);

/// One bus's three phase-to-ground voltages [V] on a recorded time grid [s]:
/// four views of equal length (columns of a `Csv` or a `dommel::Result`).
/// The grid must be strictly increasing; it need not be uniform.
struct PhaseVoltages {
  std::span<const double> time_s;
  std::span<const double> va_v;
  std::span<const double> vb_v;
  std::span<const double> vc_v;
};

/// The rotation e^{-j w0 t} = (cos(w0 t), -sin(w0 t)) of the fundamental
/// phasor's integrand at time `t_s` [s], w0 = 2 pi `f0_hz` formed as
/// (2 pi) f0_hz and the argument as w0 t_s: the one definition that
/// `fundamental_magnitude_pu` and `terminal_current_pu` evaluate at each
/// sample time and the online voltage transducer evaluates at r h to build
/// its N-entry table.
/// libm's cos and sin: callers use it outside a time
/// loop only.
[[nodiscard]] std::complex<double> fundamental_rotation(double f0_hz, double t_s);

/// The factor 2/T = 2 f0_hz [1/s] of the one-cycle fundamental phasor,
/// shared by `fundamental_magnitude_pu`
/// and the online voltage transducer.
[[nodiscard]] constexpr double two_over_period_hz(double f0_hz) {
  return 2.0 * f0_hz;
}

/// The centred one-cycle fundamental positive-sequence magnitude c_b(t) [pu]
/// at each evaluation time t:
/// with T = 1 / f0_hz and w = 2 pi f0_hz,
/// each phase's phasor V_p(t) = (2/T) integral over [t - T/2, t + T/2] of
/// (v_p / base_pk_v) e^{-j w tau} d tau, taken as the exact integral of the
/// piecewise-linear interpolant of the sampled integrand (the trapezoid rule
/// on whole grid intervals, the interpolant's partial integral where a window
/// edge falls inside an interval); the result is |(V_a + a V_b + a^2 V_c) /
/// 3|. `base_pk_v` is the peak phase-to-ground base sqrt(2) V_LL,base /
/// sqrt(3), which makes c_b equal the RMS solver's |V| at a balanced steady
/// state.
///
/// The half-cycle rule: a row is undefined, and refused with `NetlistError`
/// naming the evaluation row, its time and the rule, when its window leaves
/// the recorded grid (the first and last half cycle of a recording) or holds
/// one of `switching_times_s` strictly inside it (|t - t_e| < T/2). A window
/// edge within 1e-9 s of the grid's ends or of a switching instant counts as
/// on it (floating-point step rounding). Also throws `NetlistError` for views
/// of unequal length, fewer than two samples, a grid that does not strictly
/// increase, a non-finite sample, evaluation time or switching instant, or a
/// `base_pk_v` or `f0_hz` that is not finite and positive.
[[nodiscard]] std::vector<double> fundamental_magnitude_pu(
    const PhaseVoltages& bus, double base_pk_v, double f0_hz, std::span<const double> eval_times_s,
    std::span<const double> switching_times_s);

/// The half-cycle rule of `fundamental_magnitude_pu` as a predicate: true
/// when that function would compute c_b at `t_s` on the grid `time_s` for
/// `f0_hz` and `switching_times_s` rather than refuse the row (a finite
/// time whose window lies on the grid and holds no switching instant
/// strictly inside it, with the same 1e-9 s edge tolerance). A caller that
/// selects its rows with it applies the rule the function enforces
///. Throws `NetlistError` for a grid of fewer than
/// two samples, an
/// `f0_hz` that is not finite and positive, or a non-finite switching
/// instant.
[[nodiscard]] bool fundamental_row_defined(std::span<const double> time_s, double f0_hz, double t_s,
                                           std::span<const double> switching_times_s);

/// A three-phase terminal on a recorded grid: its bus's phase-to-ground
/// voltages [V] and the instantaneous power and reactive power through it
/// [pu, system base] (a GENROU machine's `pe(<m>)` and `qe(<m>)`), every
/// view of one length.
struct TerminalRecording {
  PhaseVoltages bus;
  std::span<const double> p_pu;
  std::span<const double> q_pu;
};

/// Which centred one-cycle mean of the terminal current terminal_current_pu
/// takes.
enum class CurrentComponent : unsigned char {
  Dc,           // (1/T) integral of i_s: the stationary current vector's DC part
  Fundamental,  // (1/T) integral of i_s e^{-j w tau}: its fundamental phasor
};

/// The terminal voltage |v_s| [pu] below which terminal_current_pu refuses
/// a sample, a vanishing voltage:
/// the current's rounding does not grow as |v_s| falls (each phase is at
/// most sqrt(3/2) |v_s|, so i_s carries about 6 eps |i_s|), and its one
/// error, 2 |v0| |i0| / |v_s| from zero-sequence voltage v0 and current i0,
/// is about 1e-20 pu here for a balanced run's rounding-level v0, i0 of
/// 1e-13 pu each. The gates' post-clearing ring takes a machine terminal to
/// 0.038 pu (measured, 9-bus bus-7 fault, machine 3_1 at 1.0892 s).
inline constexpr double kMinTerminalVoltagePu = 1e-6;

/// The largest zero-sequence voltage |v0| = |u_a + u_b + u_c| / 3 that
/// terminal_current_pu accepts at a sample, as a fraction of |v_s| there.
/// With zero sequence p gains 2 v0
/// i0, so conj(s / v_s) is off by 2 |v0| |i0| / |v_s|; i0 is not in the
/// recording, so the refusal bounds the voltage side and the current is
/// exact only for a balanced recording, where v0 is the phase solve's
/// rounding, while an unbalanced event puts |v0| at the order of its
/// unbalance. Chosen between the two; the measured figure of the rounding
/// is not recorded. An accepted
/// sample's error is at most 2e-9 |i0|.
inline constexpr double kMaxZeroSequenceRatio = 1e-9;

/// The terminal current's centred one-cycle `component` at each evaluation
/// time [pu, system base].
/// The stationary-frame current space vector is i_s = conj((p + j q) / v_s)
/// at every sample, v_s = (2/3) (u_a + a u_b + a^2 u_c), u_p = v_p /
/// `base_pk_v`, exact for any recording without zero sequence; its
/// mean over [t - T/2, t + T/2] (with e^{-j w tau} for the fundamental) is
/// the exact integral of the piecewise-linear interpolant of the sampled
/// integrand, as in fundamental_magnitude_pu. A balanced current I e^{j w t}
/// gives Fundamental I and Dc 0; a stationary vector d e^{-t/T_d} gives Dc
/// d(t) sinh(x) / x, x = T / (2 T_d).
///
/// Refused with `NetlistError` as fundamental_magnitude_pu refuses (views
/// of unequal length, a grid that does not strictly increase, a non-finite
/// sample, the half-cycle rule), and when a sample inside a window has
/// |v_s| below kMinTerminalVoltagePu or |v0| above kMaxZeroSequenceRatio
/// |v_s|, naming the sample and its time.
[[nodiscard]] std::vector<std::complex<double>> terminal_current_pu(
    const TerminalRecording& terminal, double base_pk_v, double f0_hz, CurrentComponent component,
    std::span<const double> eval_times_s, std::span<const double> switching_times_s);

}  // namespace dommel::compare
