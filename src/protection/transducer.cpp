#include "protection/transducer.hpp"

#include "dommel/compare.hpp"
#include "dommel/errors.hpp"

#include "devices/three_phase_math.hpp"
#include "emt/grid_time.hpp"
#include "emt/probe_spec.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/finite_checks.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <functional>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::protection {

namespace {

constexpr double kDoubleBytes = sizeof(double);
constexpr double kComplexBytes = sizeof(std::complex<double>);

void check_positive(std::string_view who, double value, std::string_view what) {
  if (!util::is_positive_finite(value)) {
    throw NetlistError(
        std::format("{}: the transducers need {} positive and finite, got {}", who, what, value));
  }
}

/// `NetlistError` for an f0 or a step that is not positive and finite.
void check_f0_and_step(std::string_view who, double f0_hz, double step_s) {
  check_positive(who, f0_hz, "f0 [Hz]");
  check_positive(who, step_s, "the step [s]");
}

std::size_t next(std::size_t i, std::size_t size) {
  return i + 1 == size ? 0 : i + 1;
}

/// The need of `count` means of `intervals` intervals each, named `name`.
TransducerNeed means_need(std::string_view name, std::size_t count, std::size_t intervals) {
  const double per_ring = static_cast<double>(intervals + 1) * kDoubleBytes;
  return {.what = std::format("{}: {} rings of {} samples, {:.0f} B per ring", name, count,
                              intervals + 1, per_ring),
          .bytes = static_cast<double>(count) * per_ring};
}

/// `count` means of `intervals` intervals, factor `scale` and summation
/// `form` (the bytes checked by the caller, check_transducer_bytes).
void size_means(std::vector<TrapezoidMean>& means, std::size_t count, std::size_t intervals,
                double scale, Summation form) {
  means.assign(count, TrapezoidMean{});
  for (TrapezoidMean& m : means) {
    m.reset(intervals, scale, form);
  }
}

/// The angle of Phi_k conj(Phi_{k-1}), the product in real
/// arithmetic, as util::arctangent(im / re); none when re <= 0, where the
/// increment is ambiguous: |d psi| >= pi / 2, an exact test. A
/// NaN re passes on, so the monitor's finite-sample check stays loud.
std::optional<double> angle_increment(std::complex<double> now, std::complex<double> before) {
  const double re = (now.real() * before.real()) + (now.imag() * before.imag());
  const double im = (now.imag() * before.real()) - (now.real() * before.imag());
  if (re <= 0.0) {
    return std::nullopt;
  }
  return util::arctangent(im / re);
}

/// The phasor lies below the low-voltage guard.
bool below_guard(std::complex<double> phi_pu) {
  return util::magnitude(phi_pu) < kBusFrequencyGuardPu;
}

}  // namespace

void check_transducer_bytes(std::span<const TransducerNeed> needs) {
  double total = 0.0;
  const TransducerNeed* largest = nullptr;
  for (const TransducerNeed& n : needs) {
    total += n.bytes;
    if (largest == nullptr || n.bytes > largest->bytes) {
      largest = &n;
    }
  }
  if (largest != nullptr && total > static_cast<double>(kMaxTransducerBytes)) {
    throw NetlistError(std::format(
        "the transducers' rings and tables need {:.0f} B, above kMaxTransducerBytes = {} B"
        "; the largest contributor is {} "
        "({:.0f} B)",
        total, kMaxTransducerBytes, largest->what, largest->bytes));
  }
}

namespace {

/// The angle and frequency f_meas(<device>) reads, for FrequencyMeans::add
/// (its one caller; the refusals are documented there).
DeviceAngle frequency_source(std::string_view spec, std::string_view device,
                             const std::function<const double*(std::string_view kind)>& lookup) {
  std::string_view angle_kind = emt::detail::kMachineAngleKind;
  const double* frequency = lookup(emt::detail::kMachineSpeedKind);
  if (frequency == nullptr) {
    angle_kind = emt::detail::kInverterAngleKind;
    frequency = lookup(emt::detail::kInverterFrequencyKind);
  }
  if (frequency == nullptr) {
    throw NetlistError("probe " + std::string(spec) + ": no machine (speed) or inverter (freq) '" +
                       std::string(device) + "'; f_meas differences a device's angle");
  }
  const double* angle = lookup(angle_kind);
  if (angle == nullptr) {
    throw NetlistError(std::format(
        "probe {}: device '{}' has a frequency but no angle ({}) to difference; f_meas is the "
        "change of the device's angle over its window",
        spec, device, angle_kind));
  }
  return {.angle_rad = angle, .frequency_pu = frequency};
}

}  // namespace

std::size_t samples_per_cycle(double f0_hz, double step_s, std::string_view who) {
  check_f0_and_step(who, f0_hz, step_s);
  const double period_s = 1.0 / f0_hz;
  const std::optional<std::size_t> n = emt::detail::whole_multiple(period_s, step_s);
  if (!n) {
    throw NetlistError(std::format(
        "{}: one cycle of f0 = {} Hz is N = T / h = {} steps of h = {} s, not an integer by the "
        "off-grid rule |T - k h| <= max(1e-9 h, 4 ulp(T)); the one-cycle transducers need N = "
        "1 / (f0 h) integer",
        who, f0_hz, period_s / step_s, step_s));
  }
  return *n;
}

std::size_t frequency_window_samples(double f0_hz, double step_s, std::string_view who) {
  return kFrequencyWindowCycles * samples_per_cycle(f0_hz, step_s, who);
}

namespace {

/// The fewest whole cycles k T on the grid of
/// step_s, as P = k T / step_s samples, k >= 2 (k = 1 is the integer case).
/// `NetlistError` when P would exceed kMaxRotationTable.
std::pair<std::size_t, std::size_t> rotation_period(double period_s, double step_s,
                                                    std::size_t whole, std::string_view who) {
  for (std::size_t k = 2; k * whole <= kMaxRotationTable; ++k) {
    if (const std::optional<std::size_t> p =
            emt::detail::whole_multiple(static_cast<double>(k) * period_s, step_s)) {
      if (*p <= kMaxRotationTable) {
        return {k, *p};
      }
      break;
    }
  }
  throw NetlistError(std::format(
      "{}: one cycle of N = T / h = {} steps of h = {} s repeats its rotation e^(-j w0 n h) "
      "after no whole number of cycles within kMaxRotationTable = {} samples; the one-cycle "
      "window of non-integer N needs a table of P = k N entries",
      who, period_s / step_s, step_s, kMaxRotationTable));
}

/// The end correction (p, -(p + q), q) on the ages K - 1, K, K + 1 that cancels
/// the image moment E of the uncorrected weights,
/// written out in real arithmetic. x = 2 w0 h; zeta^m = e^{j
/// m x}.
void fit_end(CycleWindow& w, double f0_hz, double step_s) {
  const double x = 4.0 * std::numbers::pi * f0_hz * step_s;
  const double k = static_cast<double>(w.whole);
  const double theta = w.fraction;
  const double alpha = theta * (2.0 - theta) / 2.0;  // the fractional interval's weight at age K
  const double beta = theta * theta / 2.0;           // and at age K + 1
  const double half_cot = 0.5 / util::tangent(x / 2.0);
  const double c_k = util::cosine(k * x);
  const double s_k = util::sine(k * x);
  const double c_k1 = util::cosine((k + 1.0) * x);
  const double s_k1 = util::sine((k + 1.0) * x);
  // E = (j/2) cot(x/2) (1 - zeta^K) + alpha zeta^K + beta zeta^(K+1)
  const double e_re = (half_cot * s_k) + (alpha * c_k) + (beta * c_k1);
  const double e_im = (half_cot * (1.0 - c_k)) + (alpha * s_k) + (beta * s_k1);
  // den = zeta^(K-1) (1 - zeta)
  const double c_m = util::cosine((k - 1.0) * x);
  const double s_m = util::sine((k - 1.0) * x);
  const double one_c = 1.0 - util::cosine(x);
  const double s_x = util::sine(x);
  const double d_re = (c_m * one_c) + (s_m * s_x);
  const double d_im = (s_m * one_c) - (c_m * s_x);
  const double d2 = (d_re * d_re) + (d_im * d_im);
  // D = -E / den, then p - q zeta = D with p, q real
  const double big_re = -((e_re * d_re) + (e_im * d_im)) / d2;
  const double big_im = -((e_im * d_re) - (e_re * d_im)) / d2;
  const double q = -big_im / s_x;
  const double p = big_re + (q * util::cosine(x));
  w.end = {1.0 + p, 0.5 + alpha - (p + q), beta + q};
  const double a_max = std::max({1.0, w.end[0], w.end[1], w.end[2]});
  w.weight_steps = (k + theta) / a_max;
  w.gain_extra = w.scale * (theta + (2.0 * (std::abs(p) + std::abs(q))));
}

}  // namespace

CycleWindow cycle_window(double f0_hz, double step_s, std::string_view who) {
  check_f0_and_step(who, f0_hz, step_s);
  const double period_s = 1.0 / f0_hz;
  CycleWindow w{.scale = compare::two_over_period_hz(f0_hz) * step_s};
  if (const std::optional<std::size_t> n = emt::detail::whole_multiple(period_s, step_s)) {
    w.whole = *n;
    w.read_steps = *n;
    w.period = *n;
    w.weight_steps = static_cast<double>(*n);
    return w;
  }
  const double n_real = period_s / step_s;
  if (!(n_real >= static_cast<double>(kMinFractionalCycleSamples))) {
    throw NetlistError(std::format(
        "{}: one cycle of f0 = {} Hz is N = T / h = {} steps of h = {} s, not an integer and "
        "below kMinFractionalCycleSamples = {}; a one-cycle window of non-integer N needs N >= "
        "{}",
        who, f0_hz, n_real, step_s, kMinFractionalCycleSamples, kMinFractionalCycleSamples));
  }
  w.whole_cycle = false;
  w.whole = static_cast<std::size_t>(std::floor(n_real));
  const auto [k, p] = rotation_period(period_s, step_s, w.whole, who);
  if (!(p > k * w.whole && p < k * (w.whole + 1))) {
    throw Error(
        std::format("cycle_window: P = {} samples of {} cycles is not between k K and "
                    "k (K + 1) for K = {} (N = {})",
                    p, k, w.whole, n_real));
  }
  w.period = p;
  w.fraction = static_cast<double>(p - (k * w.whole)) / static_cast<double>(k);
  w.read_steps = w.whole + 1;
  fit_end(w, f0_hz, step_s);
  return w;
}

std::size_t common_stride(double dt_s, double common_dt_s, std::string_view who) {
  check_positive(who, dt_s, "the run's step [s]");
  check_positive(who, common_dt_s, "the common step H [s]");
  const std::optional<std::size_t> m = emt::detail::whole_multiple(common_dt_s, dt_s);
  if (!m) {
    throw NetlistError(std::format(
        "{}: the common step H = {} s is not an integer multiple M >= 1 of the run's step {} s "
        "(H / dt = {}); the transducers sample the common grid at the steps n = j M",
        who, common_dt_s, dt_s, common_dt_s / dt_s));
  }
  return *m;
}

CommonGrid common_grid(std::size_t n_steps, double dt_s, double h_s, double t_end_s,
                       std::string_view who) {
  const std::size_t stride = common_stride(dt_s, h_s, who);
  const std::optional<std::size_t> n_h = emt::detail::steps_on_grid(n_steps, stride, t_end_s, h_s);
  if (!n_h) {
    const std::size_t at_h = emt::detail::step_count(t_end_s, h_s);
    throw NetlistError(std::format(
        "{}: t_end = {} s is {} steps of dt = {} s and {} of H = {} s, and {} is not M = {} "
        "times {}; put t_end on the H grid so both fidelities read the same samples",
        who, t_end_s, n_steps, dt_s, at_h, h_s, n_steps, stride, at_h));
  }
  return {.stride = stride, .n_h = *n_h};
}

std::vector<std::complex<double>> rotation_table(double f0_hz, double step_s, std::size_t n) {
  std::vector<std::complex<double>> table(n);
  for (std::size_t r = 0; r < n; ++r) {
    table[r] = compare::fundamental_rotation(f0_hz, static_cast<double>(r) * step_s);
  }
  return table;
}

// Per-sample code below indexes with operator[]: every index is a ring
// position or a channel below the sizes reset() fixed.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void TrapezoidMean::reset(std::size_t intervals, double scale, Summation form) {
  ring_.reset(intervals + 1);
  scale_ = scale;
  form_ = form;
  sum_ = 0.0;
  since_reset_ = 0;
}

void TrapezoidMean::fill(double x) {
  ring_.fill(x);
  if (form_ == Summation::Running) {
    recompute();
  }
}

void TrapezoidMean::push(double x) {
  ring_.push(x);
  if (form_ == Summation::Direct) {
    return;
  }
  // The sample that left the sum is the ring's oldest after the push.
  if (++since_reset_ == ring_.size() - 1) {
    recompute();
  } else {
    sum_ += x - ring_.oldest();
  }
}

// S from the ring alone, from the oldest summed sample to the newest
// (the reset's property).
void TrapezoidMean::recompute() {
  double s = 0.0;
  for (std::size_t age = 1; age < ring_.size(); ++age) {
    s += ring_.from_oldest(age);
  }
  sum_ = s;
  since_reset_ = 0;
}

double TrapezoidMean::value() const {
  if (form_ == Summation::Running) {
    return scale_ * (sum_ - (0.5 * (ring_.newest() - ring_.oldest())));
  }
  const std::size_t size = ring_.size();
  double interior = 0.0;
  for (std::size_t age = 1; age + 1 < size; ++age) {
    interior += ring_.from_oldest(age);
  }
  return scale_ * (interior + (0.5 * (ring_.oldest() + ring_.newest())));
}

WindowAngleFrequency::WindowAngleFrequency(double f0_hz)
    : f0_hz_(f0_hz),
      hz_per_rad_(f0_hz / (2.0 * std::numbers::pi * static_cast<double>(kFrequencyWindowCycles))) {}

const BusFrequencyOutput* BusFrequencies::add() {
  out_.emplace_back();
  return &out_.back();
}

double BusFrequencies::bytes(std::size_t buses, std::size_t samples_per_cycle) {
  const std::size_t n_f = kFrequencyWindowCycles * samples_per_cycle;
  // The increments' ring, Phi_{k-1}, its mask and the count of clear
  // increments.
  const double per_bus = (static_cast<double>(n_f + 1) * kDoubleBytes) + kComplexBytes +
                         static_cast<double>(sizeof(std::uint8_t) + sizeof(std::size_t));
  return static_cast<double>(buses) * per_bus;
}

void BusFrequencies::reset(double f0_hz, std::size_t samples_per_cycle) {
  n_f_ = kFrequencyWindowCycles * samples_per_cycle;
  line_ = WindowAngleFrequency(f0_hz);
  // Only the Running form's S is read, so the trapezoid's scale is unused.
  size_means(sum_, out_.size(), n_f_, 1.0, Summation::Running);
  last_.assign(out_.size(), {});
  last_masked_.assign(out_.size(), 0);
  clear_.assign(out_.size(), 0);
  for (BusFrequencyOutput& o : out_) {
    o = {};
  }
}

void BusFrequencies::start(std::size_t b, std::complex<double> phi_pu) {
  const bool masked = below_guard(phi_pu);
  out_[b] = {.guarded = masked ? std::size_t{1} : std::size_t{0},
             .d_psi_formed = masked ? std::uint8_t{0} : std::uint8_t{1}};
  sum_[b].fill(0.0);
  last_[b] = phi_pu;
  last_masked_[b] = masked ? 1 : 0;
  clear_[b] = masked ? 0 : n_f_;
  publish(b);
}

// A masked or ambiguous increment adds 0 and restarts the
// count of clear increments; f_bus is present once n_f clear ones follow.
void BusFrequencies::push(std::size_t b, std::complex<double> phi_pu) {
  BusFrequencyOutput& o = out_[b];
  const bool masked = below_guard(phi_pu);
  bool clear = !masked && last_masked_[b] == 0;
  double d_psi = 0.0;
  if (clear) {
    if (const std::optional<double> increment = angle_increment(phi_pu, last_[b])) {
      d_psi = *increment;
    } else {
      ++o.ambiguous;
      clear = false;
    }
  }
  if (masked) {
    ++o.guarded;
  }
  sum_[b].push(d_psi);
  o.d_psi_rad = d_psi;
  o.d_psi_formed = clear ? 1 : 0;
  clear_[b] = clear ? std::min(clear_[b] + 1, n_f_) : 0;
  last_[b] = phi_pu;
  last_masked_[b] = masked ? 1 : 0;
  publish(b);
}

void BusFrequencies::publish(std::size_t b) {
  out_[b].f_hz = line_.of(sum_[b].running_sum());
  out_[b].present = clear_[b] >= n_f_ ? 1 : 0;
}

double CyclePhasors::bytes(std::size_t channels, const CycleWindow& w) {
  const std::size_t length = w.read_steps + 1;
  const double rings = static_cast<double>(channels) * static_cast<double>(length) * kDoubleBytes;
  const double complexes =
      (static_cast<double>(w.period) + (2.0 * static_cast<double>(channels))) * kComplexBytes;
  return rings + complexes;
}

void CyclePhasors::reset(std::size_t channels, double f0_hz, double step_s, std::string_view who) {
  w_ = cycle_window(f0_hz, step_s, who);
  channels_ = channels;
  n_ = w_.whole;
  n_period_ = w_.period;
  last_ = w_.read_steps;
  scale_ = w_.scale;
  table_ = rotation_table(f0_hz, step_s, n_period_);
  ring_.assign(channels * (last_ + 1), 0.0);
  sum_.assign(channels, {});
  delta_.assign(w_.whole_cycle ? channels : 0, {});
  newest_ = last_;
  r_ = 0;
  since_ = 0;
}

void CyclePhasors::start(std::span<const std::complex<double>> phasors_pu,
                         std::span<const double> u0_pu) {
  // Sample i = q - last_ sits at position q; its table index i mod P is q
  // when theta = 0 (P = N = last_) and P - last_ + q otherwise.
  const std::size_t first_index = n_period_ - last_;
  for (std::size_t c = 0; c < channels_; ++c) {
    const std::complex<double> u = phasors_pu[c];
    double* ring = row(c);
    for (std::size_t q = 0; q < last_; ++q) {
      const std::complex<double> w = table_[first_index + q];
      ring[q] = (u.real() * w.real()) + (u.imag() * w.imag());  // Re(U conj(W_q))
    }
    ring[last_] = u0_pu[c];
  }
  newest_ = last_;
  r_ = 0;
  if (w_.whole_cycle) {
    recompute();
  } else {
    recompute_fraction();
  }
}

void CyclePhasors::push(std::span<const double> u_pu) {
  if (!w_.whole_cycle) {
    push_fraction(u_pu);
    return;
  }
  newest_ = next_slot(newest_);  // u_{n-N}'s position, now u_{n+1}'s
  r_ = next(r_, n_);
  const std::size_t oldest = next_slot(newest_);  // u_{n+1-N}
  const std::complex<double> w = table_[r_];
  for (std::size_t c = 0; c < channels_; ++c) {
    double* ring = row(c);
    ring[newest_] = u_pu[c];
    const double d = u_pu[c] - ring[oldest];
    delta_[c] = {d * w.real(), d * w.imag()};
  }
  if (r_ == 0) {
    recompute();
    return;
  }
  for (std::size_t c = 0; c < channels_; ++c) {
    sum_[c] = {sum_[c].real() + delta_[c].real(), sum_[c].imag() + delta_[c].imag()};
  }
}

// S_n = S_{n-1} + g_n - g_{n-K+1}, the two samples on their own
// table entries; recomputed from the ring every K samples.
void CyclePhasors::push_fraction(std::span<const double> u_pu) {
  newest_ = next_slot(newest_);  // u_{n-K-1}'s position, now u_{n+1}'s
  r_ = next(r_, n_period_);
  for (std::size_t c = 0; c < channels_; ++c) {
    ring_[(c * (last_ + 1)) + newest_] = u_pu[c];
  }
  if (++since_ == n_) {
    recompute_fraction();
    return;
  }
  const std::complex<double> w_in = table_[r_];
  const std::size_t out_slot = slot_of(n_ - 1);
  const std::complex<double> w_out = table_[index_of(n_ - 1)];
  for (std::size_t c = 0; c < channels_; ++c) {
    const double* ring = row(c);
    const double u_in = ring[newest_];
    const double u_out = ring[out_slot];
    sum_[c] = {sum_[c].real() + ((u_in * w_in.real()) - (u_out * w_out.real())),
               sum_[c].imag() + ((u_in * w_in.imag()) - (u_out * w_out.imag()))};
  }
}

// S_n = sum of u_i W_{i mod N} over i = n-N+1 .. n, from the oldest sample
// to the newest, and delta_n = (u_n - u_{n-N}) W_{n mod N}, from the ring
// alone.
void CyclePhasors::recompute() {
  const std::size_t oldest = next_slot(newest_);
  const std::complex<double> w_now = table_[r_];
  for (std::size_t c = 0; c < channels_; ++c) {
    const double* ring = row(c);
    double re = 0.0;
    double im = 0.0;
    std::size_t slot = oldest;
    std::size_t index = r_;
    for (std::size_t q = 0; q < n_; ++q) {
      slot = next_slot(slot);
      index = next(index, n_);
      re += ring[slot] * table_[index].real();
      im += ring[slot] * table_[index].imag();
    }
    sum_[c] = {re, im};
    const double d = ring[newest_] - ring[oldest];
    delta_[c] = {d * w_now.real(), d * w_now.imag()};
  }
}

// S_n = sum of g over the ages K - 2 .. 0, from the oldest sample to
// the newest, from the ring alone.
void CyclePhasors::recompute_fraction() {
  since_ = 0;
  for (std::size_t c = 0; c < channels_; ++c) {
    double re = 0.0;
    double im = 0.0;
    for (std::size_t age = n_ - 1; age-- > 0;) {
      const double u = at(c, slot_of(age));
      const std::complex<double> w = table_[index_of(age)];
      re += u * w.real();
      im += u * w.imag();
    }
    sum_[c] = {re, im};
  }
}

std::complex<double> CyclePhasors::g_at(std::size_t c, std::size_t age) const {
  const double u = at(c, slot_of(age));
  const std::complex<double> w = table_[index_of(age)];
  return {u * w.real(), u * w.imag()};
}

std::complex<double> CyclePhasors::phasor(std::size_t c) const {
  if (w_.whole_cycle) {
    return {scale_ * (sum_[c].real() - (0.5 * delta_[c].real())),
            scale_ * (sum_[c].imag() - (0.5 * delta_[c].imag()))};
  }
  // S_n - g_n / 2 + a_{K-1} g_{n-K+1} + a_K g_{n-K} + a_{K+1} g_{n-K-1}
  const std::complex<double> g0 = g_at(c, 0);
  const std::complex<double> g1 = g_at(c, n_ - 1);
  const std::complex<double> g2 = g_at(c, n_);
  const std::complex<double> g3 = g_at(c, n_ + 1);
  const std::array<double, 3>& a = w_.end;
  const double re = (sum_[c].real() - (0.5 * g0.real())) +
                    ((a[0] * g1.real()) + (a[1] * g2.real()) + (a[2] * g3.real()));
  const double im = (sum_[c].imag() - (0.5 * g0.imag())) +
                    ((a[0] * g1.imag()) + (a[1] * g2.imag()) + (a[2] * g3.imag()));
  return {scale_ * re, scale_ * im};
}

std::complex<double> CyclePhasors::running_sum(std::size_t c) const {
  return sum_[c];
}

std::size_t EmtVoltageTransducers::slot(int bus, std::array<int, 3> unknowns, double base_pk_v,
                                        std::string_view spec) {
  const auto it = std::ranges::find(bus_, bus);
  const auto b = static_cast<std::size_t>(it - bus_.begin());
  if (it == bus_.end()) {
    bus_.push_back(bus);
    unknowns_.push_back(unknowns);
    base_pk_v_.push_back(base_pk_v);
    out_.push_back({});
    if (first_spec_.empty()) {
      first_spec_ = "probe " + std::string(spec);
    }
  }
  return b;
}

FundamentalOutputs EmtVoltageTransducers::add(int bus, std::array<int, 3> unknowns,
                                              double base_pk_v, std::string_view spec) {
  const std::array<double, kOutputsPerBus>& out = out_[slot(bus, unknowns, base_pk_v, spec)];
  return {.fund = &out[0], .min = &out[1], .max = &out[2], .phases = &out[3]};
}

const BusFrequencyOutput* EmtVoltageTransducers::add_frequency(int bus, std::array<int, 3> unknowns,
                                                               double base_pk_v,
                                                               std::string_view spec) {
  const std::size_t b = slot(bus, unknowns, base_pk_v, spec);
  const auto it = std::ranges::find(frequency_bus_, b);
  if (it != frequency_bus_.end()) {
    return frequencies_.output(static_cast<std::size_t>(it - frequency_bus_.begin()));
  }
  frequency_bus_.push_back(b);
  return frequencies_.add();
}

std::size_t EmtVoltageTransducers::frequency_cycle(const CycleWindow& w, double dt_s) const {
  if (frequency_bus_.empty() || w.whole_cycle) {
    return w.whole;
  }
  throw NetlistError(std::format(
      "{}: a bus frequency f_bus sums its phasor's angle increments over 6 N samples, and one "
      "cycle at h = {} s is N = {} + {} steps, not an integer; f_bus needs N = 1 / (f0 h) "
      "integer",
      first_spec_, dt_s, w.whole, w.fraction));
}

TransducerNeed EmtVoltageTransducers::need(double f0_hz, double dt_s) const {
  const CycleWindow w = cycle_window(f0_hz, dt_s, first_spec_);
  const std::size_t channels = 3 * bus_.size();
  // The phasors' rings, sums and table, plus samples_ and phasor_pu_, and
  // the bus frequencies' rings.
  const double bytes = CyclePhasors::bytes(channels, w) +
                       (static_cast<double>(channels) * (kDoubleBytes + kComplexBytes)) +
                       BusFrequencies::bytes(frequency_bus_.size(), frequency_cycle(w, dt_s));
  return {
      .what = std::format("the one-cycle phasors of {} bus(es): {} channels of {} samples "
                          "(N = 1 / (f0 h) = {} + {}, h = {} s) and a table of {}, about "
                          "{:.0f} B per channel, and {} bus frequencies of 6 N + 1 increments",
                          bus_.size(), channels, w.read_steps + 1, w.whole, w.fraction, dt_s,
                          w.period, bytes / static_cast<double>(channels), frequency_bus_.size()),
      .bytes = bytes};
}

void EmtVoltageTransducers::prepare(double f0_hz, double dt_s) {
  const std::size_t channels = 3 * bus_.size();
  phasors_.reset(channels, f0_hz, dt_s, first_spec_);
  samples_.assign(channels, 0.0);
  phasor_pu_.assign(channels, {});
  frequencies_.reset(f0_hz, frequency_cycle(phasors_.window(), dt_s));
}

void EmtVoltageTransducers::start(std::span<const double> x,
                                  std::span<const std::complex<double>> node_phasors_v) {
  for (std::size_t b = 0; b < bus_.size(); ++b) {
    for (std::size_t p = 0; p < 3; ++p) {
      const std::complex<double> v = node_phasors_v[static_cast<std::size_t>(unknowns_[b].at(p))];
      phasor_pu_[(3 * b) + p] = {v.real() / base_pk_v_[b], v.imag() / base_pk_v_[b]};
    }
  }
  gather(x);
  phasors_.start(phasor_pu_, samples_);
  for (std::size_t i = 0; i < frequency_bus_.size(); ++i) {
    frequencies_.start(i, devices::three_phase::positive_sequence(phases(frequency_bus_[i])));
  }
  publish();
}

void EmtVoltageTransducers::push(std::span<const double> x) {
  gather(x);
  phasors_.push(samples_);
  for (std::size_t i = 0; i < frequency_bus_.size(); ++i) {
    frequencies_.push(i, devices::three_phase::positive_sequence(phases(frequency_bus_[i])));
  }
}

std::array<std::complex<double>, 3> EmtVoltageTransducers::phases(std::size_t b) const {
  return {phasors_.phasor(3 * b), phasors_.phasor((3 * b) + 1), phasors_.phasor((3 * b) + 2)};
}

void EmtVoltageTransducers::gather(std::span<const double> x) {
  for (std::size_t b = 0; b < bus_.size(); ++b) {
    for (std::size_t p = 0; p < 3; ++p) {
      samples_[(3 * b) + p] = x[static_cast<std::size_t>(unknowns_[b].at(p))] / base_pk_v_[b];
    }
  }
}

void EmtVoltageTransducers::publish() {
  for (std::size_t b = 0; b < bus_.size(); ++b) {
    const std::array<std::complex<double>, 3> c = phases(b);
    const std::array<double, 3> m = {util::magnitude(c[0]), util::magnitude(c[1]),
                                     util::magnitude(c[2])};
    out_[b] = {util::magnitude(devices::three_phase::positive_sequence(c)),
               std::min({m[0], m[1], m[2]}),
               std::max({m[0], m[1], m[2]}),
               c[0].real(),
               c[0].imag(),
               c[1].real(),
               c[1].imag(),
               c[2].real(),
               c[2].imag()};
  }
}

const double* FrequencyMeans::add(
    std::string_view spec, std::string_view device,
    const std::function<const double*(std::string_view kind)>& lookup) {
  const DeviceAngle source = frequency_source(spec, device, lookup);
  const auto it = std::ranges::find(source_, source.angle_rad, &DeviceAngle::angle_rad);
  if (it != source_.end()) {
    return &out_[static_cast<std::size_t>(it - source_.begin())];
  }
  source_.push_back(source);
  out_.push_back(0.0);
  if (first_spec_.empty()) {
    first_spec_ = "probe " + std::string(spec);
  }
  return &out_.back();
}

TransducerNeed FrequencyMeans::need(double f0_hz, double dt_s, double common_dt_s) const {
  (void)common_stride(dt_s, common_dt_s, first_spec_);
  const std::size_t intervals = frequency_window_samples(f0_hz, common_dt_s, first_spec_);
  // The increments' ring and the last angle.
  const double per_device = (static_cast<double>(intervals + 1) + 1.0) * kDoubleBytes;
  return {.what = std::format("the six-cycle frequency means: {} rings of {} angle increments and "
                              "the last angle, {:.0f} B per device",
                              source_.size(), intervals + 1, per_device),
          .bytes = static_cast<double>(source_.size()) * per_device};
}

void FrequencyMeans::prepare(double f0_hz, double dt_s, double common_dt_s) {
  stride_ = common_stride(dt_s, common_dt_s, first_spec_);
  const std::size_t intervals = frequency_window_samples(f0_hz, common_dt_s, first_spec_);
  // Only the Running form's S is read, so the trapezoid's scale is unused.
  size_means(increments_, source_.size(), intervals, 1.0, Summation::Running);
  last_rad_.assign(source_.size(), 0.0);
  line_ = WindowAngleFrequency(f0_hz);
  rad_per_pu_ = 2.0 * std::numbers::pi * f0_hz * common_dt_s;
}

// A constant frequency w_0 turns the angle by
// w_b H (w_0 - 1) per grid step, 0 at every shipped start.
void FrequencyMeans::start() {
  for (std::size_t i = 0; i < source_.size(); ++i) {
    increments_[i].fill(rad_per_pu_ * (*source_[i].frequency_pu - 1.0));
    last_rad_[i] = *source_[i].angle_rad;
    out_[i] = line_.of(increments_[i].running_sum());
  }
}

void FrequencyMeans::after_full_step(std::size_t n) {
  if (n % stride_ == 0) {
    sample();
  }
}

void FrequencyMeans::sample() {
  for (std::size_t i = 0; i < source_.size(); ++i) {
    const double angle_rad = *source_[i].angle_rad;
    increments_[i].push(angle_rad - last_rad_[i]);
    last_rad_[i] = angle_rad;
    out_[i] = line_.of(increments_[i].running_sum());
  }
}

const double* RmsVoltageTransducers::add(int slot, std::string_view spec) {
  const auto it = std::ranges::find(slot_, slot);
  if (it != slot_.end()) {
    return &out_[static_cast<std::size_t>(it - slot_.begin())];
  }
  slot_.push_back(slot);
  out_.push_back(0.0);
  if (first_spec_.empty()) {
    first_spec_ = "probe " + std::string(spec);
  }
  return &out_.back();
}

const BusFrequencyOutput* RmsVoltageTransducers::add_frequency(int slot, std::string_view spec) {
  const auto it = std::ranges::find(frequency_slot_, slot);
  if (it != frequency_slot_.end()) {
    return frequencies_.output(static_cast<std::size_t>(it - frequency_slot_.begin()));
  }
  frequency_slot_.push_back(slot);
  if (first_spec_.empty()) {
    first_spec_ = "probe " + std::string(spec);
  }
  return frequencies_.add();
}

TransducerNeed RmsVoltageTransducers::need(double f0_hz, double dt_s, double common_dt_s) const {
  (void)common_stride(dt_s, common_dt_s, first_spec_);
  const std::size_t n = protection::samples_per_cycle(f0_hz, common_dt_s, first_spec_);
  TransducerNeed out = means_need("the one-cycle means of |V| and of V",
                                  slot_.size() + (2 * frequency_slot_.size()), n);
  out.bytes += BusFrequencies::bytes(frequency_slot_.size(), n);
  return out;
}

void RmsVoltageTransducers::prepare(double f0_hz, double dt_s, double common_dt_s) {
  stride_ = common_stride(dt_s, common_dt_s, first_spec_);
  if (stride_ != 1 && !frequency_slot_.empty()) {
    throw NetlistError(std::format(
        "{}: the bus frequency f_bus reads the run's own step, which is the common grid only "
        "when M = 1; this run has M = {}",
        first_spec_, stride_));
  }
  const std::size_t intervals = protection::samples_per_cycle(f0_hz, common_dt_s, first_spec_);
  const double scale = 1.0 / static_cast<double>(intervals);
  size_means(mean_, slot_.size(), intervals, scale, Summation::Direct);
  size_means(phasor_mean_, 2 * frequency_slot_.size(), intervals, scale, Summation::Direct);
  frequencies_.reset(f0_hz, intervals);
}

void RmsVoltageTransducers::start(std::span<const std::complex<double>> v_pu) {
  for (std::size_t i = 0; i < slot_.size(); ++i) {
    mean_[i].fill(util::magnitude(v_pu[static_cast<std::size_t>(slot_[i])]));
    out_[i] = mean_[i].value();
  }
  for (std::size_t i = 0; i < frequency_slot_.size(); ++i) {
    const std::complex<double> v = v_pu[static_cast<std::size_t>(frequency_slot_[i])];
    phasor_mean_[2 * i].fill(v.real());
    phasor_mean_[(2 * i) + 1].fill(v.imag());
    frequencies_.start(i, phasor_mean(i));
  }
}

std::complex<double> RmsVoltageTransducers::phasor_mean(std::size_t i) const {
  return {phasor_mean_[2 * i].value(), phasor_mean_[(2 * i) + 1].value()};
}

void RmsVoltageTransducers::after_full_step(std::size_t n,
                                            std::span<const std::complex<double>> v_pu) {
  if (n % stride_ == 0) {
    sample(v_pu);
  }
}

void RmsVoltageTransducers::sample(std::span<const std::complex<double>> v_pu) {
  for (std::size_t i = 0; i < slot_.size(); ++i) {
    mean_[i].push(util::magnitude(v_pu[static_cast<std::size_t>(slot_[i])]));
    out_[i] = mean_[i].value();
  }
  // M = 1 when a bus frequency is registered (prepare()), so this is every
  // step of the run.
  for (std::size_t i = 0; i < frequency_slot_.size(); ++i) {
    const std::complex<double> v = v_pu[static_cast<std::size_t>(frequency_slot_[i])];
    phasor_mean_[2 * i].push(v.real());
    phasor_mean_[(2 * i) + 1].push(v.imag());
    frequencies_.push(i, phasor_mean(i));
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace dommel::protection
