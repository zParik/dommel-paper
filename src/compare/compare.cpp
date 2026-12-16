#include "dommel/compare.hpp"

#include "dommel/errors.hpp"

#include "compare/interpolant.hpp"
#include "devices/three_phase_math.hpp"
#include "io/capped_file.hpp"
#include "util/elementary.hpp"
#include "util/lines.hpp"
#include "util/magnitude.hpp"
#include "util/text.hpp"
#include <toml++/toml.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::compare {

namespace {

using util::fail_at_line;
using util::split_lines;
using util::trim;

// -----------------------------------------------------------------------
// The CSV helpers. The line splitting and the line refusal are
// src/util/lines.hpp's, shared with the MATPOWER and PSS/E RAW readers.
// -----------------------------------------------------------------------

std::vector<std::string_view> split_csv_row(std::string_view row) {
  std::vector<std::string_view> fields;
  std::size_t start = 0;
  while (start <= row.size()) {
    const auto comma = row.find(',', start);
    const std::string_view field =
        (comma == std::string_view::npos) ? row.substr(start) : row.substr(start, comma - start);
    fields.push_back(trim(field));
    if (comma == std::string_view::npos) {
      break;
    }
    start = comma + 1;
  }
  return fields;
}

// `field_name` is the column header the field belongs to ("t"/"Time" for
// the time column), used only to name the column in a non-finite error.
double parse_double(std::string_view tok, std::string_view source_name, int line,
                    std::string_view field_name) {
  const std::optional<double> parsed = util::parse_whole<double>(tok);
  if (!parsed) {
    fail_at_line(source_name, line, "expected a number, got '" + std::string(tok) + "'");
  }
  const double value = *parsed;
  // std::from_chars accepts "nan"/"inf"/"-inf" (strtod's grammar); reject
  // them here so a diverged reference run's "nan" cells fail loudly instead
  // of silently propagating into an undiagnosed NaN/Infinity NRMSE result.
  if (!std::isfinite(value)) {
    fail_at_line(source_name, line,
                 "column '" + std::string(field_name) + "': expected a finite number, got '" +
                     std::string(tok) + "'");
  }
  return value;
}

// -----------------------------------------------------------------------
// Map (TOML) helpers, matching src/io/toml_netlist.cpp's error-formatting
// convention.
// -----------------------------------------------------------------------

std::string format_toml_error(const toml::source_region& src, std::string_view source_name,
                              std::string_view reason) {
  const std::string file = src.path ? *src.path : std::string(source_name);
  return file + ":" + std::to_string(src.begin.line) + ": " + std::string(reason);
}

[[noreturn]] void fail_node(const toml::node& n, std::string_view source_name,
                            std::string_view reason) {
  throw NetlistError(format_toml_error(n.source(), source_name, reason));
}

[[noreturn]] void fail_table(const toml::table& t, std::string_view source_name,
                             std::string_view reason) {
  throw NetlistError(format_toml_error(t.source(), source_name, reason));
}

[[noreturn]] void fail_key(const toml::key& k, std::string_view source_name,
                           std::string_view reason) {
  throw NetlistError(format_toml_error(k.source(), source_name, reason));
}

constexpr std::array<std::string_view, 8> kSignalKeys = {
    "ours", "ref", "ref_scale", "ref_offset", "ref_minus", "ours_minus", "threshold", "metric"};

Metric parse_metric(const toml::node& n, std::string_view source_name) {
  const auto v = n.value_exact<std::string>();
  if (!v) {
    fail_node(n, source_name, "signal: 'metric' must be a string");
  }
  if (*v == "nrmse") {
    return Metric::Nrmse;
  }
  if (*v == "max_abs") {
    return Metric::MaxAbs;
  }
  fail_node(n, source_name, "signal: 'metric' must be 'nrmse' or 'max_abs', got '" + *v + "'");
}

Signal read_signal(const toml::table& t, std::string_view source_name) {
  for (auto&& [key, value] : t) {
    (void)value;
    if (std::ranges::find(kSignalKeys, key.str()) == kSignalKeys.end()) {
      fail_key(key, source_name, "signal: unknown key '" + std::string(key.str()) + "'");
    }
  }

  Signal s;

  const toml::node* ours_n = t.get("ours");
  if (ours_n == nullptr) {
    fail_table(t, source_name, "signal: missing key 'ours'");
  }
  if (const auto v = ours_n->value_exact<std::string>()) {
    s.ours = *v;
  } else {
    fail_node(*ours_n, source_name, "signal: 'ours' must be a string");
  }

  const toml::node* ref_n = t.get("ref");
  if (ref_n == nullptr) {
    fail_table(t, source_name, "signal: missing key 'ref'");
  }
  if (const auto v = ref_n->value_exact<std::string>()) {
    s.ref = *v;
  } else {
    fail_node(*ref_n, source_name, "signal: 'ref' must be a string");
  }

  const toml::node* threshold_n = t.get("threshold");
  if (threshold_n == nullptr) {
    fail_table(t, source_name, "signal: missing key 'threshold'");
  }
  if (const auto v = threshold_n->value<double>()) {
    s.threshold = *v;
  } else {
    fail_node(*threshold_n, source_name, "signal: 'threshold' must be a number");
  }

  if (const toml::node* n = t.get("ref_scale")) {
    if (const auto v = n->value<double>()) {
      s.ref_scale = *v;
    } else {
      fail_node(*n, source_name, "signal: 'ref_scale' must be a number");
    }
  }

  if (const toml::node* n = t.get("ref_offset")) {
    if (const auto v = n->value<double>()) {
      s.ref_offset = *v;
    } else {
      fail_node(*n, source_name, "signal: 'ref_offset' must be a number");
    }
  }

  if (const toml::node* n = t.get("ref_minus")) {
    if (const auto v = n->value_exact<std::string>()) {
      s.ref_minus = *v;
    } else {
      fail_node(*n, source_name, "signal: 'ref_minus' must be a string");
    }
  }

  if (const toml::node* n = t.get("ours_minus")) {
    if (const auto v = n->value_exact<std::string>()) {
      s.ours_minus = *v;
    } else {
      fail_node(*n, source_name, "signal: 'ours_minus' must be a string");
    }
  }

  if (const toml::node* n = t.get("metric")) {
    s.metric = parse_metric(*n, source_name);
  }

  return s;
}

// -----------------------------------------------------------------------
// nrmse_table helpers
// -----------------------------------------------------------------------

// Linear interpolation of `(t, y)` at `query`. `t` must be non-empty and
// non-decreasing (guaranteed by `parse_csv`). Extrapolation beyond `t`'s
// range is accepted only within `kExtrapolationToleranceS` (floating-point
// step rounding); anything further out throws, since silently holding the
// boundary value would mask a real coverage mismatch between the two
// recordings being compared (see `nrmse_table`'s doc comment).
constexpr double kExtrapolationToleranceS = 1e-9;

double interpolate_at(const std::vector<double>& t, const std::vector<double>& y, double query) {
  if (query < t.front() - kExtrapolationToleranceS || query > t.back() + kExtrapolationToleranceS) {
    throw NetlistError("compare: time " + std::to_string(query) + "s is outside the data range [" +
                       std::to_string(t.front()) + ", " + std::to_string(t.back()) + "]s");
  }
  const double q = std::clamp(query, t.front(), t.back());
  const auto it = std::ranges::upper_bound(t, q);
  if (it == t.begin()) {
    return y.front();
  }
  if (it == t.end()) {
    return y.back();
  }
  const auto idx1 = static_cast<std::size_t>(it - t.begin());
  const auto idx0 = idx1 - 1;
  const double t0 = t.at(idx0);
  const double t1 = t.at(idx1);
  if (t1 == t0) {
    return y.at(idx0);  // duplicate timestamps: avoid a 0/0 division
  }
  return y.at(idx0) + (y.at(idx1) - y.at(idx0)) * (q - t0) / (t1 - t0);
}

bool in_window(double t, const Window& window) {
  if (window.begin && t < *window.begin) {
    return false;
  }
  if (window.end && t > *window.end) {
    return false;
  }
  return true;
}

// -----------------------------------------------------------------------
// fundamental_magnitude_pu helpers
// -----------------------------------------------------------------------

std::string seconds(double t_s) {
  return std::format("{:.10g}", t_s);
}

void check_finite_positive(double value, std::string_view name) {
  if (!std::isfinite(value) || value <= 0.0) {
    throw NetlistError("compare: fundamental phasor: " + std::string(name) +
                       " must be finite and positive, got " + seconds(value));
  }
}

void check_sample_count(std::size_t n) {
  if (n < 2) {
    throw NetlistError("compare: fundamental phasor: the grid needs at least two samples");
  }
}

void check_grid(const PhaseVoltages& bus) {
  const std::size_t n = bus.time_s.size();
  if (bus.va_v.size() != n || bus.vb_v.size() != n || bus.vc_v.size() != n) {
    throw NetlistError(
        "compare: fundamental phasor: the time and phase views must have equal "
        "length, got " +
        std::to_string(n) + ", " + std::to_string(bus.va_v.size()) + ", " +
        std::to_string(bus.vb_v.size()) + ", " + std::to_string(bus.vc_v.size()));
  }
  check_sample_count(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(bus.time_s[i]) || (i > 0 && !(bus.time_s[i] > bus.time_s[i - 1]))) {
      throw NetlistError(
          "compare: fundamental phasor: the time grid must be finite and strictly "
          "increasing; sample " +
          std::to_string(i) + " is " + seconds(bus.time_s[i]) + " s");
    }
  }
}

// The half-cycle rule: a row at `t_s` is
// defined only when [t - T/2, t + T/2] lies on the grid and holds no
// switching instant strictly inside it. A window edge within
// kExtrapolationToleranceS of the grid's ends or of a switching instant is
// taken as on it: evaluation times such as k/240 s and the edges t -/+ T/2
// carry rounding of order 1e-16 s. The most the tolerance can move a phasor
// is (2/T) x 1e-9 s x |u| = 1.2e-7 |u| at 60 Hz (the grid's end clamped, or
// a switch inside the window by that much); rounding never comes near it.
bool window_on_grid(std::span<const double> time_s, double t_s, double half_period_s) {
  return t_s - half_period_s >= time_s.front() - kExtrapolationToleranceS &&
         t_s + half_period_s <= time_s.back() + kExtrapolationToleranceS;
}

// The first of `switching_s` strictly inside the window centred at `t_s`.
std::optional<double> straddled_instant(double t_s, double half_period_s,
                                        std::span<const double> switching_s) {
  for (const double t_e : switching_s) {
    if (std::abs(t_s - t_e) < half_period_s - kExtrapolationToleranceS) {
      return t_e;
    }
  }
  return std::nullopt;
}

void check_instants(std::span<const double> switching_s) {
  for (const double t_e : switching_s) {
    if (!std::isfinite(t_e)) {
      throw NetlistError("compare: fundamental phasor: a switching instant must be finite, got " +
                         seconds(t_e));
    }
  }
}

// The start of a refused row's message: the row, its time and its window.
// Built only when a row is refused, so the check of a defined row
// allocates nothing.
std::string refused_row(std::size_t row, double t_s, double half_period_s) {
  return "compare: fundamental phasor at evaluation row " + std::to_string(row) +
         " (t = " + seconds(t_s) + " s): its window [t - T/2, t + T/2] = [" +
         seconds(t_s - half_period_s) + ", " + seconds(t_s + half_period_s) + "] s";
}

// Refuses row `row` at `t_s` unless the half-cycle rule defines it.
void check_row(std::span<const double> time_s, double t_s, std::size_t row, double half_period_s,
               std::span<const double> switching_s) {
  if (!std::isfinite(t_s)) {
    throw NetlistError(refused_row(row, t_s, half_period_s) +
                       ": the evaluation time must be finite");
  }
  if (!window_on_grid(time_s, t_s, half_period_s)) {
    throw NetlistError(refused_row(row, t_s, half_period_s) + " leaves the recorded grid [" +
                       seconds(time_s.front()) + ", " + seconds(time_s.back()) +
                       "] s; by the half-cycle rule the first and last half cycle of a recording "
                       "are undefined");
  }
  if (const auto t_e = straddled_instant(t_s, half_period_s, switching_s)) {
    throw NetlistError(refused_row(row, t_s, half_period_s) + " holds the switching instant " +
                       seconds(*t_e) +
                       " s strictly inside it; by the half-cycle rule a row within T/2 = " +
                       seconds(half_period_s) + " s of a switching instant is undefined");
  }
}

// The integrand u_p e^{-j w tau} of the one-cycle fundamental phasor on the
// grid, its real and imaginary parts in `g_re` and `g_im`, from the rotation
// table e^{-j w t_n} (fundamental_rotation).
// u (-sin) is the same double as -u sin: IEEE
// rounding is symmetric in sign.
void fill_integrand(std::span<const double> v_v, double base_pk_v, std::string_view phase,
                    std::span<const std::complex<double>> rotation, std::span<double> g_re,
                    std::span<double> g_im) {
  for (std::size_t i = 0; i < v_v.size(); ++i) {
    if (!std::isfinite(v_v[i])) {
      throw NetlistError("compare: fundamental phasor: phase " + std::string(phase) + " sample " +
                         std::to_string(i) + " is not finite");
    }
    const double u_pu = v_v[i] / base_pk_v;
    g_re[i] = u_pu * rotation[i].real();
    g_im[i] = u_pu * rotation[i].imag();
  }
}

}  // namespace

namespace detail {

namespace {

// The interval [t_n, t_n+1] that holds x: the largest n with t_n <= x,
// capped so that the interval exists (x = t_back is in the last one).
std::size_t interval_of(std::span<const double> t, double x) {
  const auto it = std::ranges::upper_bound(t, x);
  const auto after = static_cast<std::size_t>(it - t.begin());
  return std::clamp(after, std::size_t{1}, t.size() - 1) - 1;
}

// The interpolant's integral from t_n to x inside [t_n, t_n+1].
double partial_integral(std::span<const double> t, std::span<const double> y, std::size_t n,
                        double x) {
  const double h = t[n + 1] - t[n];
  const double theta = (x - t[n]) / h;
  return h * ((theta * y[n]) + (0.5 * theta * theta * (y[n + 1] - y[n])));
}

}  // namespace

double interpolant_integral(std::span<const double> t, std::span<const double> y, double lo,
                            double hi) {
  const std::size_t n_lo = interval_of(t, lo);
  const std::size_t n_hi = interval_of(t, hi);
  double whole = 0.0;
  for (std::size_t n = n_lo; n < n_hi; ++n) {
    whole += 0.5 * (t[n + 1] - t[n]) * (y[n] + y[n + 1]);
  }
  return whole - partial_integral(t, y, n_lo, lo) + partial_integral(t, y, n_hi, hi);
}

}  // namespace detail

const std::vector<double>& Csv::column(std::string_view name) const {
  const auto it = std::ranges::find(names, name);
  if (it == names.end()) {
    throw NetlistError("compare: no column named '" + std::string(name) + "'");
  }
  return columns.at(static_cast<std::size_t>(it - names.begin()));
}

Csv parse_csv(std::string_view text, std::string_view source_name) {
  const auto lines = split_lines(text);
  if (lines.empty()) {
    fail_at_line(source_name, 1, "empty file");
  }
  const auto header = split_csv_row(lines.front());
  if (header.empty()) {
    fail_at_line(source_name, 1, "header must have at least one column (time)");
  }

  Csv csv;
  csv.names.reserve(header.size() - 1);
  for (std::size_t j = 1; j < header.size(); ++j) {
    csv.names.emplace_back(header.at(j));
  }
  csv.columns.resize(csv.names.size());

  for (std::size_t li = 1; li < lines.size(); ++li) {
    const std::string_view raw_line = lines.at(li);
    if (trim(raw_line).empty()) {
      continue;
    }
    const int line_no = static_cast<int>(li) + 1;
    const auto fields = split_csv_row(raw_line);
    if (fields.size() != header.size()) {
      fail_at_line(source_name, line_no,
                   "expected " + std::to_string(header.size()) + " fields, got " +
                       std::to_string(fields.size()));
    }
    const double t = parse_double(fields.at(0), source_name, line_no, header.at(0));
    if (!csv.time.empty() && t < csv.time.back()) {
      fail_at_line(source_name, line_no,
                   "time column is not non-decreasing (" + std::to_string(t) + " < " +
                       std::to_string(csv.time.back()) + ")");
    }
    csv.time.push_back(t);
    for (std::size_t j = 1; j < fields.size(); ++j) {
      csv.columns.at(j - 1).push_back(
          parse_double(fields.at(j), source_name, line_no, header.at(j)));
    }
  }

  if (csv.time.empty()) {
    fail_at_line(source_name, 1, "no data rows");
  }
  return csv;
}

Csv read_csv(const std::filesystem::path& path) {
  return parse_csv(io::detail::read_capped(path, io::detail::kCompareCsv), path.string());
}

std::vector<Signal> parse_map(std::string_view text, std::string_view source_name) {
  std::vector<Signal> out;
  try {
    const toml::table doc = toml::parse(text, source_name);
    const toml::node* n = doc.get("signal");
    if (n == nullptr) {
      return out;
    }
    const toml::array* arr = n->as_array();
    if (arr == nullptr) {
      fail_node(*n, source_name, "'signal' must be an array of tables (use [[signal]])");
    }
    out.reserve(arr->size());
    for (auto&& item : *arr) {
      const toml::table* st = item.as_table();
      if (st == nullptr) {
        fail_node(item, source_name, "'signal' entries must be tables (use [[signal]])");
      }
      out.push_back(read_signal(*st, source_name));
    }
  } catch (const toml::parse_error& e) {
    throw NetlistError(format_toml_error(e.source(), source_name, e.description()));
  }
  return out;
}

std::vector<Signal> read_map(const std::filesystem::path& path) {
  return parse_map(io::detail::read_capped(path, io::detail::kCompareMap), path.string());
}

SignalErrors signal_errors(const Csv& ours, const Csv& ref, const Signal& s, const Window& window) {
  const std::vector<double>& ours_col = ours.column(s.ours);
  const std::vector<double>* ours_minus_col = s.ours_minus ? &ours.column(*s.ours_minus) : nullptr;
  const std::vector<double>& ref_col = ref.column(s.ref);
  const std::vector<double>* ref_minus_col = s.ref_minus ? &ref.column(*s.ref_minus) : nullptr;

  SignalErrors out;
  for (std::size_t i = 0; i < ref.time.size(); ++i) {
    const double t = ref.time.at(i);
    if (!in_window(t, window)) {
      continue;
    }
    const double raw_ref = ref_col.at(i) - (ref_minus_col ? ref_minus_col->at(i) : 0.0);
    const double adjusted_ref = s.ref_scale * raw_ref + s.ref_offset;
    double ours_value = interpolate_at(ours.time, ours_col, t);
    if (ours_minus_col != nullptr) {
      ours_value -= interpolate_at(ours.time, *ours_minus_col, t);
    }
    out.time.push_back(t);
    out.error.push_back(ours_value - adjusted_ref);
    out.ref.push_back(adjusted_ref);
  }
  if (out.error.empty()) {
    throw NetlistError("compare: no reference samples for signal '" + s.ours +
                       "' in the requested window");
  }
  return out;
}

std::vector<SignalResult> nrmse_table(const Csv& ours, const Csv& ref,
                                      const std::vector<Signal>& map, const Window& window) {
  std::vector<SignalResult> table;
  table.reserve(map.size());
  for (const Signal& s : map) {
    const SignalErrors e = signal_errors(ours, ref, s, window);
    const auto [min_ref, max_ref] = std::ranges::minmax(e.ref);
    // Requested metric: explicit override, else attempt Nrmse and fall
    // back to MaxAbs only if the adjusted reference has zero range (a
    // flat reference recording is a legitimate input, not an error).
    Metric metric = s.metric.value_or(Metric::Nrmse);
    if (metric == Metric::Nrmse && max_ref - min_ref == 0.0) {
      metric = Metric::MaxAbs;
    }
    double value = 0.0;
    if (metric == Metric::Nrmse) {
      double sum_sq_error = 0.0;
      for (const double x : e.error) {
        sum_sq_error += x * x;
      }
      value = std::sqrt(sum_sq_error / static_cast<double>(e.error.size())) / (max_ref - min_ref);
    } else {
      for (const double x : e.error) {
        value = std::max(value, std::abs(x));
      }
    }
    table.push_back(SignalResult{.ours = s.ours,
                                 .ref = s.ref,
                                 .value = value,
                                 .metric = metric,
                                 .threshold = s.threshold,
                                 .pass = value <= s.threshold});
  }
  return table;
}

std::complex<double> fundamental_rotation(double f0_hz, double t_s) {
  const double omega_rad_s = 2.0 * std::numbers::pi * f0_hz;
  return {util::cosine(omega_rad_s * t_s), -util::sine(omega_rad_s * t_s)};
}

std::vector<double> fundamental_magnitude_pu(const PhaseVoltages& bus, double base_pk_v,
                                             double f0_hz, std::span<const double> eval_times_s,
                                             std::span<const double> switching_times_s) {
  check_grid(bus);
  check_finite_positive(base_pk_v, "base_pk_v");
  check_finite_positive(f0_hz, "f0_hz");
  check_instants(switching_times_s);
  const double half_period_s = 0.5 / f0_hz;
  const std::size_t rows = eval_times_s.size();
  for (std::size_t k = 0; k < rows; ++k) {
    check_row(bus.time_s, eval_times_s[k], k, half_period_s, switching_times_s);
  }

  // Sized once here; the per-row loops below allocate nothing.
  const std::size_t samples = bus.time_s.size();
  std::vector<std::complex<double>> rotation(samples);
  for (std::size_t i = 0; i < samples; ++i) {
    rotation[i] = fundamental_rotation(f0_hz, bus.time_s[i]);
  }
  std::vector<double> g_re(samples);
  std::vector<double> g_im(samples);
  std::vector<std::array<std::complex<double>, 3>> phasors(rows);
  const std::array<std::span<const double>, 3> phase_v = {bus.va_v, bus.vb_v, bus.vc_v};
  constexpr std::array<std::string_view, 3> kPhaseName = {"a", "b", "c"};
  const double scale_hz = two_over_period_hz(f0_hz);  // 2/T, the phasor's factor
  for (std::size_t p = 0; p < 3; ++p) {
    fill_integrand(phase_v.at(p), base_pk_v, kPhaseName.at(p), rotation, g_re, g_im);
    for (std::size_t k = 0; k < rows; ++k) {
      const double lo = std::max(eval_times_s[k] - half_period_s, bus.time_s.front());
      const double hi = std::min(eval_times_s[k] + half_period_s, bus.time_s.back());
      phasors[k].at(p) = {scale_hz * detail::interpolant_integral(bus.time_s, g_re, lo, hi),
                          scale_hz * detail::interpolant_integral(bus.time_s, g_im, lo, hi)};
    }
  }

  // The positive-sequence phasor and its magnitude.
  // The magnitude is util::magnitude, not std::abs of a complex,
  // whose hypot rounds as the C library chooses. The rotation table's libm cos
  // and sin are accepted as they are.
  std::vector<double> magnitude_pu(rows);
  for (std::size_t k = 0; k < rows; ++k) {
    magnitude_pu[k] = util::magnitude(devices::three_phase::positive_sequence(phasors[k]));
  }
  return magnitude_pu;
}

bool fundamental_row_defined(std::span<const double> time_s, double f0_hz, double t_s,
                             std::span<const double> switching_times_s) {
  check_sample_count(time_s.size());
  check_finite_positive(f0_hz, "f0_hz");
  check_instants(switching_times_s);
  const double half_period_s = 0.5 / f0_hz;
  return std::isfinite(t_s) && window_on_grid(time_s, t_s, half_period_s) &&
         !straddled_instant(t_s, half_period_s, switching_times_s);
}

namespace {

// -----------------------------------------------------------------------
// terminal_current_pu helpers
// -----------------------------------------------------------------------

void check_terminal(const TerminalRecording& t) {
  check_grid(t.bus);
  const std::size_t n = t.bus.time_s.size();
  if (t.p_pu.size() != n || t.q_pu.size() != n) {
    throw NetlistError("compare: terminal current: the p and q views must have the grid's " +
                       std::to_string(n) + " samples, got " + std::to_string(t.p_pu.size()) +
                       " and " + std::to_string(t.q_pu.size()));
  }
}

// The first and last sample the windows centred at `eval_times_s` read
// (every window already checked to lie on the grid).
std::pair<std::size_t, std::size_t> window_samples(std::span<const double> time_s,
                                                   std::span<const double> eval_times_s,
                                                   double half_period_s) {
  double lo = time_s.back();
  double hi = time_s.front();
  for (const double t_s : eval_times_s) {
    lo = std::min(lo, t_s - half_period_s);
    hi = std::max(hi, t_s + half_period_s);
  }
  lo = std::max(lo, time_s.front());
  hi = std::min(hi, time_s.back());
  return {detail::interval_of(time_s, lo), detail::interval_of(time_s, hi) + 1};
}

// The positive-sequence current at sample n: i_s = conj(s / v_s) = conj(s) v_s /
// |v_s|^2, s = p + j q, v_s = (2/3) (u_a + a u_b + a^2 u_c) with
// a = -1/2 + j sqrt(3)/2, in real arithmetic (no complex division, so the
// result is the same on every platform).
std::complex<double> current_at(const TerminalRecording& t, double base_pk_v, std::size_t n) {
  const double ua = t.bus.va_v[n] / base_pk_v;
  const double ub = t.bus.vb_v[n] / base_pk_v;
  const double uc = t.bus.vc_v[n] / base_pk_v;
  const double p = t.p_pu[n];
  const double q = t.q_pu[n];
  if (!std::isfinite(ua) || !std::isfinite(ub) || !std::isfinite(uc) || !std::isfinite(p) ||
      !std::isfinite(q)) {
    throw NetlistError("compare: terminal current: sample " + std::to_string(n) + " is not finite");
  }
  constexpr double kTwoThirds = 2.0 / 3.0;
  const double v_re = kTwoThirds * (ua - (0.5 * (ub + uc)));
  const double v_im = kTwoThirds * (0.5 * std::numbers::sqrt3) * (ub - uc);
  const double v2 = (v_re * v_re) + (v_im * v_im);
  if (!(v2 >= kMinTerminalVoltagePu * kMinTerminalVoltagePu)) {
    throw NetlistError(
        std::format("compare: terminal current at sample {} (t = {} s): |v_s| = {:.6g} pu is below "
                    "kMinTerminalVoltagePu = {} pu, a vanishing voltage where conj(s / v_s) is "
                    "undefined",
                    n, seconds(t.bus.time_s[n]), std::sqrt(v2), kMinTerminalVoltagePu));
  }
  // The one error of that recovery, 2 |v0| |i0| / |v_s|: refused unless the voltage is
  // balanced to kMaxZeroSequenceRatio (i0 is not in the recording).
  const double v0 = (ua + ub + uc) / 3.0;
  if (!(v0 * v0 <= kMaxZeroSequenceRatio * kMaxZeroSequenceRatio * v2)) {
    throw NetlistError(std::format(
        "compare: terminal current at sample {} (t = {} s): |v0| = {:.6g} pu exceeds "
        "kMaxZeroSequenceRatio = {} of |v_s| = {:.6g} pu; conj(s / v_s) is exact only without "
        "zero sequence",
        n, seconds(t.bus.time_s[n]), std::abs(v0), kMaxZeroSequenceRatio, std::sqrt(v2)));
  }
  return {((p * v_re) + (q * v_im)) / v2, ((p * v_im) - (q * v_re)) / v2};
}

}  // namespace

std::vector<std::complex<double>> terminal_current_pu(const TerminalRecording& terminal,
                                                      double base_pk_v, double f0_hz,
                                                      CurrentComponent component,
                                                      std::span<const double> eval_times_s,
                                                      std::span<const double> switching_times_s) {
  check_terminal(terminal);
  check_finite_positive(base_pk_v, "base_pk_v");
  check_finite_positive(f0_hz, "f0_hz");
  check_instants(switching_times_s);
  const double half_period_s = 0.5 / f0_hz;
  const std::span<const double> grid_s = terminal.bus.time_s;
  for (std::size_t k = 0; k < eval_times_s.size(); ++k) {
    check_row(grid_s, eval_times_s[k], k, half_period_s, switching_times_s);
  }
  std::vector<std::complex<double>> out(eval_times_s.size());
  if (out.empty()) {
    return out;
  }
  // The integrand on the samples the windows read: i_s, or i_s e^{-j
  // w tau} for the fundamental (fundamental_rotation, as in
  // fundamental_magnitude_pu). With w = (c, -s): x w.im = -(x s) exactly,
  // so the two parts are the same doubles as (re c + im s, im c - re s).
  const auto [first, last] = window_samples(grid_s, eval_times_s, half_period_s);
  const std::size_t count = last - first + 1;
  const std::span<const double> time_s = grid_s.subspan(first, count);
  std::vector<double> g_re(count);
  std::vector<double> g_im(count);
  for (std::size_t i = 0; i < count; ++i) {
    const std::complex<double> i_s = current_at(terminal, base_pk_v, first + i);
    if (component == CurrentComponent::Dc) {
      g_re[i] = i_s.real();
      g_im[i] = i_s.imag();
      continue;
    }
    const std::complex<double> w = fundamental_rotation(f0_hz, time_s[i]);
    g_re[i] = (i_s.real() * w.real()) - (i_s.imag() * w.imag());
    g_im[i] = (i_s.imag() * w.real()) + (i_s.real() * w.imag());
  }
  for (std::size_t k = 0; k < out.size(); ++k) {
    const double lo = std::max(eval_times_s[k] - half_period_s, time_s.front());
    const double hi = std::min(eval_times_s[k] + half_period_s, time_s.back());
    out[k] = {f0_hz * detail::interpolant_integral(time_s, g_re, lo, hi),
              f0_hz * detail::interpolant_integral(time_s, g_im, lo, hi)};
  }
  return out;
}

bool all_pass(const std::vector<SignalResult>& table) {
  return std::ranges::all_of(table, [](const SignalResult& r) { return r.pass; });
}

std::string_view to_string(Metric metric) {
  switch (metric) {
    case Metric::Nrmse:
      return "nrmse";
    case Metric::MaxAbs:
      return "max_abs";
  }
  throw Error("compare: unreachable Metric value");
}

}  // namespace dommel::compare
