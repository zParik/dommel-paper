#include "cyber/injector.hpp"

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"

#include "cyber/history.hpp"
#include "cyber/onset_refusal.hpp"
#include "emt/grid_time.hpp"
#include "util/finite_checks.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::cyber {

namespace {

/// The weight of each neighbour in a half step's read midway between two
/// accepted samples.
constexpr double kHalf = 0.5;

/// The largest step ratio a grid accepts: integers stay exact in binary64
/// below 2^53, which the index arithmetic of the grid relies on.
constexpr double kMaxExactIndex = 9007199254740992.0;  // 2^53

void require_field(const Params& p, bool given, bool wanted, std::string_view field) {
  if (given && !wanted) {
    refuse(p, std::format("class {} takes no {}", to_string(p.cls), field));
  }
  if (!given && wanted) {
    refuse(p, std::format("class {} needs {}", to_string(p.cls), field));
  }
}

void check_fields(const Params& p) {
  if (p.name.empty()) {
    throw NetlistError(origin_prefix(p) + "perturbation: a perturbation needs a name");
  }
  if (p.device.empty()) {
    refuse(p, "it names no device");
  }
  require_field(p, p.signal.has_value(), p.cls != Class::Parameter, "signal");
  require_field(p, p.parameter.has_value(), p.cls == Class::Parameter, "parameter");
  require_field(p, p.tau_s.has_value(), p.cls == Class::Delay, "tau");
  require_field(p, p.source.has_value(), p.cls == Class::Replay, "source window");
  if (p.rise_s && !takes_rise(p.cls)) {
    refuse(p, std::format("class {} takes no rise; a trapezoid window is an offset's, of a bias, "
                          "a set-point or a ramp, or a PLL gain's",
                          to_string(p.cls)));
  }
  if (p.rise_s && p.cls == Class::Parameter && !takes_gain_rise(p.parameter.value_or(""))) {
    refuse(p, std::format("a rise on a parameter change is for pll.kp and pll.ki alone, got {}",
                          p.parameter.value_or("no parameter")));
  }
  if (p.cls == Class::Delay && p.magnitude != 0.0) {
    refuse(p,
           std::format("a delay's size is its tau; its magnitude must be 0, got {}", p.magnitude));
  }
}

/// A delay's tau and a replay's source window, which validate() requires
/// for their classes; Error naming the record if either is missing.
double tau_of(const Params& p) {
  if (!p.tau_s) {
    throw Error("perturbation '" + p.name + "': a delay without tau (validate refuses it)");
  }
  return *p.tau_s;
}

const ReplaySource& source_of(const Params& p) {
  if (!p.source) {
    throw Error("perturbation '" + p.name + "': a replay without a source (validate refuses it)");
  }
  return *p.source;
}

void check_finite(const Params& p) {
  const std::array<std::pair<double, std::string_view>, 7> values = {{
      {p.t0_s, "t0"},
      {p.duration_s, "duration"},
      {p.magnitude, "magnitude"},
      {p.tau_s.value_or(0.0), "tau"},
      {p.source ? p.source->start_s : 0.0, "source start"},
      {p.source ? p.source->length_s : 0.0, "source length"},
      {p.rise_s.value_or(1.0), "rise"},
  }};
  for (const auto& [v, field] : values) {
    if (!std::isfinite(v)) {
      refuse(p, std::format("{} must be finite, got {}", field, v));
    }
  }
}

void check_ranges(const Params& p) {
  if (p.t0_s < 0.0) {
    refuse(p, std::format("t0 must be >= 0 s, got {} s", p.t0_s));
  }
  if (!(p.duration_s > 0.0)) {
    refuse(p, std::format("duration must be > 0 s, got {} s", p.duration_s));
  }
  if (p.tau_s && *p.tau_s < 0.0) {
    refuse(p, std::format("tau must be >= 0 s, got {} s", *p.tau_s));
  }
  if (p.rise_s && !(*p.rise_s > 0.0)) {
    refuse(p, std::format("rise must be > 0 s, got {} s", *p.rise_s));
  }
}

void check_replay_ranges(const Params& p) {
  if (p.source && p.source->start_s < 0.0) {
    refuse(p, std::format("the source window's start must be >= 0 s, got {} s", p.source->start_s));
  }
  if (p.source && !(p.source->length_s > 0.0)) {
    refuse(p,
           std::format("the source window's length must be > 0 s, got {} s", p.source->length_s));
  }
  if (p.cls == Class::Replay && !(p.magnitude >= 0.0 && p.magnitude <= 1.0)) {
    refuse(p, std::format("a replay's magnitude (the blend weight) must lie in [0, 1], got {}",
                          p.magnitude));
  }
}

// 0 < tau < G is refused; a tau within the off-grid tolerance of G
// counts as G.
bool below_one_step(double tau_s, double snap_s) {
  if (tau_s >= snap_s) {
    return false;
  }
  return emt::detail::snap_step(tau_s, snap_s) == 0 || emt::detail::is_off_grid(tau_s, snap_s);
}

/// The invariants make_grid establishes, checked again where a Grid is used
/// a hand-built grid with M = 0 or a zero step would
/// otherwise turn the index arithmetic of the grid
/// into infinities. n_steps below
/// 2^52 keeps 2 n_steps + 4 M exact.
void check_grid(const Grid& g) {
  const bool steps_ok =
      std::isfinite(g.dt_s) && g.dt_s > 0.0 && std::isfinite(g.snap_s) && g.snap_s > 0.0;
  if (!steps_ok || g.m < 1 || g.n_steps == 0 ||
      static_cast<double>(g.n_steps) >= kMaxExactIndex / 2.0) {
    throw Error(
        std::format("cyber::Injector: a grid needs dt and G positive and finite, M >= 1 "
                    "and 1 to 2^52 steps; got dt = {} s, G = {} s, M = {}, {} steps "
                    "(build it with cyber::make_grid)",
                    g.dt_s, g.snap_s, g.m, g.n_steps));
  }
  if (emt::detail::is_off_grid(g.snap_s, g.dt_s) ||
      static_cast<std::int64_t>(emt::detail::snap_step(g.snap_s, g.dt_s)) != g.m) {
    throw Error(
        std::format("cyber::Injector: the grid's G = {} s is not M = {} times its step "
                    "{} s (build it with cyber::make_grid)",
                    g.snap_s, g.m, g.dt_s));
  }
}

}  // namespace

std::string origin_prefix(const Params& p) {
  return p.origin.empty() ? std::string() : p.origin + ": ";
}

void refuse(const Params& p, std::string_view rule) {
  throw NetlistError(std::format("{}perturbation '{}': {}", origin_prefix(p), p.name, rule));
}

double checked_common_step(std::string_view caller, double common_dt_s) {
  if (!util::is_positive_finite(common_dt_s)) {
    throw NetlistError(std::string(caller) + ": the common step must be positive and finite, got " +
                       std::to_string(common_dt_s) + " s");
  }
  return common_dt_s;
}

Grid make_grid(double dt_s, std::size_t n_steps, std::optional<double> common_dt_s) {
  if (!util::is_positive_finite(dt_s)) {
    throw NetlistError(
        std::format("perturbations: the run's step must be positive and finite, "
                    "got {} s",
                    dt_s));
  }
  if (n_steps == 0) {
    throw NetlistError("perturbations: the run has no steps");
  }
  if (!common_dt_s) {
    return {.dt_s = dt_s, .n_steps = n_steps, .snap_s = dt_s, .m = 1};
  }
  const double h_s = *common_dt_s;
  const std::optional<std::size_t> m = emt::detail::whole_multiple(h_s, dt_s);
  if (!m) {
    throw NetlistError(std::format(
        "perturbations: a paired run snaps its perturbations on the common step H = {} s "
        "([rms] dt), which must be an integer multiple M >= 1 of the run's step {} s; H / dt = "
        "{}",
        h_s, dt_s, h_s / dt_s));
  }
  return {.dt_s = dt_s, .n_steps = n_steps, .snap_s = h_s, .m = static_cast<std::int64_t>(*m)};
}

// Invariant of a parameter change, for every field:
// theta_0 (1 + m) keeps the field's sign,
// so the liveness verdicts that rest on a sign stay true over the whole axis.
void check_parameter_change(const Params& p) {
  if (p.cls == Class::Parameter && !(1.0 + p.magnitude > 0.0)) {
    refuse(p, std::format("a parameter change theta_0 (1 + m) needs 1 + m > 0, got 1 + m = {}: "
                          "a change that flips a parameter's sign is a different model, not a "
                          "perturbation of it",
                          1.0 + p.magnitude));
  }
}

void validate(const Params& p) {
  check_fields(p);
  check_finite(p);
  check_ranges(p);
  check_replay_ranges(p);
  check_parameter_change(p);
}

void check_name_unused(std::span<const Params> earlier, const Params& p) {
  const auto same = std::ranges::find(earlier, p.name, &Params::name);
  if (same != earlier.end()) {
    refuse(p, "another perturbation has that name" +
                  (same->origin.empty() ? std::string() : ", at " + same->origin));
  }
}

Injector::Injector(Params p, const Grid& g)
    : p_(std::move(p)), m_(g.m), n_steps_(static_cast<std::int64_t>(g.n_steps)) {
  check_grid(g);
  validate(p_);
  snap_window(g);
  if (p_.rise_s) {
    snap_rise(g);
  }
  if (p_.cls == Class::Replay) {
    snap_replay(g);
  }
  if (p_.cls == Class::Delay) {
    snap_delay(g);
  }
  if (history_samples_ > kMaxInjectorHistorySamples) {
    const bool delay = p_.cls == Class::Delay;
    refuse(p_, std::format("its {} {} s needs {} history samples ({} B) at the run's step {} s, "
                           "above kMaxInjectorHistorySamples = {}, about {} s of history at that "
                           "step",
                           delay ? "delay tau =" : "replay source of",
                           delay ? tau_of(p_) : source_of(p_).length_s, history_samples_,
                           history_samples_ * sizeof(double), g.dt_s, kMaxInjectorHistorySamples,
                           static_cast<double>(kMaxInjectorHistorySamples) * g.dt_s));
  }
  const double size = p_.cls == Class::Delay ? tau_of(p_) : p_.magnitude;
  identity_ = size == 0.0 || k_on_ == k_off_;
}

// round(t_s / G) by the engines' rule (src/emt/grid_time.hpp). A time whose
// index would pass kMaxExactIndex / (4 M) is refused rather than clipped: 2 M
// k + 2 M stays an exact integer of binary64 (and of int64), so phi and
// sigma are exact at every index; clipping k_off,
// as the first form did, changes the ramp's slope.
std::int64_t Injector::snap_index(double t_s, std::string_view what, const Grid& g) const {
  const double steps = t_s / g.snap_s;
  if (!(steps < kMaxExactIndex / (4.0 * static_cast<double>(m_)))) {
    refuse(p_, std::format("its {} {} s is {} steps of {} s, past the {} steps that keep the "
                           "half-step indices exact (2^53 / 4M)",
                           what, t_s, steps, g.snap_s,
                           kMaxExactIndex / (4.0 * static_cast<double>(m_))));
  }
  return static_cast<std::int64_t>(emt::detail::snap_step(t_s, g.snap_s));
}

std::optional<std::string> onset_refusal(const Params& p, const Grid& g) {
  const auto k_on = static_cast<std::int64_t>(emt::detail::snap_step(p.t0_s, g.snap_s));
  if (g.m * k_on < static_cast<std::int64_t>(g.n_steps)) {
    return std::nullopt;
  }
  return std::format(
      "its onset t0 = {} s snaps to step {} of {} s, at or after the run's end "
      "({} steps of {} s); it would act on no solve",
      p.t0_s, k_on, g.snap_s, g.n_steps, g.dt_s);
}

void Injector::snap_window(const Grid& g) {
  k_on_ = snap_index(p_.t0_s, "onset t0 =", g);
  if (const std::optional<std::string> why = onset_refusal(p_, g)) {
    refuse(p_, *why);
  }
  // The run's end clips the window (the tap acts through the last solve);
  // k_off stays round((t0 + D) / G), which the ramp's fraction reads.
  const double end_s = p_.t0_s + p_.duration_s;
  k_off_ = snap_index(end_s, "end t0 + D =", g);
  onset_off_grid_ = emt::detail::is_off_grid(p_.t0_s, g.snap_s);
  end_off_grid_ = emt::detail::is_off_grid(end_s, g.snap_s);
  p2_on_ = 2 * m_ * k_on_;
  p2_off_ = 2 * m_ * k_off_;
}

// The edge lies on the snapping grid (its kinks on the common
// instants), spans at least kMinRiseSteps of its steps, and both edges fit
// in the snapped window. Refused, never snapped: moving a kink off the
// grid's instants would break the interpolation identity the rule rests on.
void Injector::snap_rise(const Grid& g) {
  const double rise_s = p_.rise_s.value();
  k_rise_ = snap_index(rise_s, "rise", g);
  if (emt::detail::is_off_grid(rise_s, g.snap_s)) {
    refuse(p_, std::format("its rise {} s is not a whole number of snapping steps of {} s; a "
                           "trapezoid's edges have their kinks on the grid",
                           rise_s, g.snap_s));
  }
  if (k_rise_ < kMinRiseSteps) {
    refuse(p_, std::format("its rise {} s spans {} snapping steps of {} s, below the {} steps an "
                           "edge spans so that its main lobe lies below 1 / (4 G)",
                           rise_s, k_rise_, g.snap_s, kMinRiseSteps));
  }
  if (k_off_ - k_on_ < 2 * k_rise_) {
    refuse(p_,
           std::format("its window snaps to {} steps of {} s, which hold no rise and fall of {} "
                       "steps each",
                       k_off_ - k_on_, g.snap_s, k_rise_));
  }
  p2_rise_ = 2 * m_ * k_rise_;
}

// The weight of the solve with target `p2` in the window, formed from
// integers in half steps as the ramp's fraction is, so the two grids'
// weights at a common instant are one quotient of one rational. A bias or
// set-point rises over (P_on, P_on + R] and falls over [P_off - R, P_off);
// a ramp rises over (P_on, P_off - R] and falls over [P_off - R, P_off].
// k_off - k_on >= 2 k_rise (snap_rise), so the two edges never overlap.
double Injector::offset_weight(std::int64_t p2) const {
  const std::int64_t from_on = p2 - p2_on_;
  const std::int64_t to_off = p2_off_ - p2;
  if (p_.cls == Class::Ramp) {
    const std::int64_t rise = p2_off_ - p2_rise_ - p2_on_;
    return to_off >= p2_rise_ ? static_cast<double>(from_on) / static_cast<double>(rise)
                              : static_cast<double>(to_off) / static_cast<double>(p2_rise_);
  }
  if (from_on < p2_rise_) {
    return static_cast<double>(from_on) / static_cast<double>(p2_rise_);
  }
  if (to_off < p2_rise_) {
    return static_cast<double>(to_off) / static_cast<double>(p2_rise_);
  }
  return 1.0;
}

bool takes_gain_rise(std::string_view field) {
  return field == "pll.kp" || field == "pll.ki";
}

void Injector::snap_replay(const Grid& g) {
  const ReplaySource& src = source_of(p_);
  const std::int64_t s = snap_index(src.start_s, "source start", g);
  l_ = snap_index(src.length_s, "source length", g);
  if (l_ < 1) {
    refuse(p_, std::format("its source length {} s snaps to 0 steps of {} s; a source window "
                           "lasts at least one step",
                           src.length_s, g.snap_s));
  }
  if (s + l_ > k_on_) {
    refuse(p_, std::format("its source window from {} s for {} s (steps {} to {} of {} s) ends "
                           "after its onset t0 = {} s (step {}); the source is recorded before "
                           "the onset",
                           src.start_s, src.length_s, s, s + l_, g.snap_s, p_.t0_s, k_on_));
  }
  src_first_ = m_ * s;
  src_len_ = m_ * l_;
  one_minus_m_ = 1.0 - p_.magnitude;
  history_samples_ = static_cast<std::size_t>(src_len_ + 1);
}

void Injector::snap_delay(const Grid& g) {
  const double tau_s = tau_of(p_);
  if (tau_s == 0.0) {
    return;
  }
  if (below_one_step(tau_s, g.snap_s)) {
    refuse(p_, std::format("its delay tau = {} s lies between 0 and the snapping step {} s; a "
                           "delay is 0 (the identity) or at least one step",
                           tau_s, g.snap_s));
  }
  // Row n reads sample n - q at the latest, so q >= n_steps + 1 reads sample
  // 0 on every row: a frozen measurement, which one sample holds.
  if (tau_s / g.dt_s >= static_cast<double>(n_steps_ + 1)) {
    set_delay_reads(n_steps_ + 1, 0.0);
    history_samples_ = 1;
    return;
  }
  // q whole steps and a fraction w of one: q_EMT = M q_RMS exactly on the
  // snapping grid.
  if (!emt::detail::is_off_grid(tau_s, g.snap_s)) {
    set_delay_reads(m_ * static_cast<std::int64_t>(emt::detail::snap_step(tau_s, g.snap_s)), 0.0);
  } else if (!emt::detail::is_off_grid(tau_s, g.dt_s)) {
    set_delay_reads(static_cast<std::int64_t>(emt::detail::snap_step(tau_s, g.dt_s)), 0.0);
  } else {
    const double steps = tau_s / g.dt_s;
    const double whole = std::floor(steps);
    set_delay_reads(static_cast<std::int64_t>(whole), steps - whole);
  }
  // ceil(tau / Delta) + 2 samples, never more than the run holds; the
  // full step's read reaches ceil(tau / Delta) samples back.
  history_samples_ = static_cast<std::size_t>(std::min(even_.back + 2, n_steps_ + 1));
}

// The even and odd target's reads of a delay of q + w steps.
void Injector::set_delay_reads(std::int64_t q, double w) {
  if (w == 0.0) {
    even_ = {.back = q, .f = 0.0, .one_minus_f = 1.0};
    odd_ = {.back = q, .f = kHalf, .one_minus_f = kHalf};
    return;
  }
  even_ = {.back = q + 1, .f = 1.0 - w, .one_minus_f = w};
  const bool newer = w <= kHalf;
  const double f = newer ? kHalf - w : 1.0 + kHalf - w;
  odd_ = {.back = newer ? q : q + 1, .f = f, .one_minus_f = 1.0 - f};
}

double Injector::read(const Read& r, std::int64_t p2, const History& h) const {
  const std::int64_t lo = (p2 / 2) - r.back;
  if (r.f == 0.0) {
    return h.at(lo);
  }
  return (r.one_minus_f * h.at(lo)) + (r.f * h.at(lo + 1));
}

// sigma = 2 s + ((P - 1) mod 2 l) + 1 in half samples, P the target
// in half steps from the onset; an odd sigma is a half step's read.
double Injector::replay_sample(std::int64_t p2, const History& h) const {
  const std::int64_t from_onset = p2 - p2_on_;
  const std::int64_t sigma = (2 * src_first_) + ((from_onset - 1) % (2 * src_len_)) + 1;
  if (sigma % 2 == 0) {
    return h.at(sigma / 2);
  }
  return (kHalf * h.at((sigma - 1) / 2)) + (kHalf * h.at((sigma + 1) / 2));
}

Tap Injector::replay_blend(double x_rep) const {
  if (p_.magnitude == 1.0) {
    return {.mode = Tap::Mode::Replace, .value = x_rep};
  }
  return {.mode = Tap::Mode::Blend, .value = p_.magnitude * x_rep, .weight = one_minus_m_};
}

Tap Injector::replay_tap(std::int64_t p2, const History& h) const {
  return replay_blend(replay_sample(p2, h));
}

// The offsets' tap at target p2: m w with a rise, m phi for the ramp,
// m for bias and set-point.
Tap Injector::offset_tap(std::int64_t p2) const {
  if (k_rise_ > 0) {
    return {.mode = Tap::Mode::Add, .value = p_.magnitude * offset_weight(p2)};  // trapezoid window
  }
  if (p_.cls == Class::Ramp) {
    // The ramp's phi by indices.
    const double phi =
        static_cast<double>(p2 - p2_on_) / static_cast<double>(p2_off_ - p2_on_);  // by indices
    return {.mode = Tap::Mode::Add, .value = p_.magnitude * phi};
  }
  return {.mode = Tap::Mode::Add, .value = p_.magnitude};
}

Tap Injector::tap_at(std::int64_t p2, const History& h) const {
  if (!active(p2)) {
    return {};
  }
  if (k_rise_ > 0) {
    return offset_tap(p2);
  }
  switch (p_.cls) {
    case Class::Bias:
    case Class::SetPoint:
    case Class::Ramp:
      return offset_tap(p2);
    case Class::Parameter:
      return {};
    case Class::Delay:
      return {.mode = Tap::Mode::Replace, .value = read(p2 % 2 == 0 ? even_ : odd_, p2, h)};
    case Class::Replay:
      return replay_tap(p2, h);
  }
  throw Error("cyber::Injector::tap_at: unreachable Class value");
}

// The map's limit from above at
// t_k. A delay's read at a full-step target is x(t_k - tau) already; a
// replay's source position is sigma = 2 s + ((2k - P_on) mod 2 l) half
// samples, even, which is sample s at the onset and at every wrap.
Tap Injector::tap_right(std::int64_t p2, const History& h) const {
  if (!active_right(p2)) {
    return {};
  }
  if (k_rise_ > 0) {
    return offset_tap(p2);
  }
  switch (p_.cls) {
    case Class::Bias:
    case Class::SetPoint:
    case Class::Ramp:
      return offset_tap(p2);
    case Class::Parameter:
      return {};
    case Class::Delay:
      return {.mode = Tap::Mode::Replace, .value = read(even_, p2, h)};
    case Class::Replay: {
      const std::int64_t sigma = (2 * src_first_) + ((p2 - p2_on_) % (2 * src_len_));
      return replay_blend(h.at(sigma / 2));
    }
  }
  throw Error("cyber::Injector::tap_right: unreachable Class value");
}

double Injector::probe(std::int64_t p2, const Tap& t, double x) const {
  if (!active(p2)) {
    return 0.0;
  }
  if (p_.cls == Class::Parameter) {
    return k_rise_ > 0 ? p_.magnitude * offset_weight(p2) : p_.magnitude;
  }
  if (t.mode == Tap::Mode::Add) {
    return t.value;
  }
  return apply(t, x) - x;
}

History Injector::make_history() const {
  if (p_.cls == Class::Delay && history_samples_ > 0) {
    return History::ring(history_samples_);
  }
  if (p_.cls == Class::Replay) {
    return History::record(src_first_, history_samples_);
  }
  return {};
}

void Injector::append_breakpoints(std::vector<std::size_t>& out) const {
  if (identity_ || k_rise_ > 0) {  // a trapezoid's map makes no jump
    return;
  }
  const auto add = [&](std::int64_t k) {
    if (m_ * k < n_steps_) {
      out.push_back(static_cast<std::size_t>(m_ * k));
    }
  };
  if (p_.cls != Class::Ramp) {
    add(k_on_);
  }
  add(k_off_);
  if (p_.cls != Class::Replay) {
    return;
  }
  // Each wrap t0 + i L inside the window, at most n_steps / M of them.
  for (std::int64_t k = k_on_ + l_; k < k_off_ && m_ * k < n_steps_; k += l_) {
    add(k);
  }
}

std::vector<std::size_t> breakpoint_steps(std::span<const Injector> injectors) {
  std::vector<std::size_t> steps;
  for (const Injector& inj : injectors) {
    inj.append_breakpoints(steps);
  }
  emt::detail::sorted_unique(steps);
  return steps;
}

namespace {

bool share_a_channel(const Params& a, const Params& b) {
  if (a.device != b.device) {
    return false;
  }
  if (a.cls == Class::Parameter || b.cls == Class::Parameter) {
    return a.cls == b.cls;
  }
  return a.signal == b.signal;
}

bool overlap(const Injector& a, const Injector& b) {
  return a.k_on() < b.k_off() && b.k_on() < a.k_off();
}

std::string channel_of(const Params& p) {
  if (p.cls == Class::Parameter) {
    return std::format(
        "the parameters of '{}' (one parameter change per inverter at any "
        "instant)",
        p.device);
  }
  return std::format("signal {} of '{}' (one injector per tap at any instant)",
                     to_string(*p.signal), p.device);
}

}  // namespace

void check_overlaps(std::span<const Injector> injectors) {
  for (std::size_t i = 0; i < injectors.size(); ++i) {
    for (std::size_t j = i + 1; j < injectors.size(); ++j) {
      const Injector& a = injectors[i];
      const Injector& b = injectors[j];
      if (share_a_channel(a.params(), b.params()) && overlap(a, b)) {
        const std::string& b_origin = b.params().origin;
        throw NetlistError(std::format(
            "{}perturbations '{}' and '{}' overlap on {}: steps {} to {} and {} to {} of the "
            "snapping grid{}",
            origin_prefix(a.params()), a.params().name, b.params().name, channel_of(a.params()),
            a.k_on(), a.k_off(), b.k_on(), b.k_off(),
            b_origin.empty() ? std::string() : "; '" + b.params().name + "' is at " + b_origin));
      }
    }
  }
}

void check_bank_bytes(std::span<const Injector> injectors,
                      std::span<const std::size_t> alternate_bytes) {
  if (alternate_bytes.size() != injectors.size()) {
    throw Error(std::format("cyber::check_bank_bytes: {} alternate sizes for {} injectors",
                            alternate_bytes.size(), injectors.size()));
  }
  std::size_t histories = 0;
  std::size_t alternates = 0;
  std::optional<std::size_t> past;  // the first injector past the limit
  std::size_t i = 0;
  for (const auto& [inj, bytes] : std::views::zip(injectors, alternate_bytes)) {
    histories += inj.history_bytes();
    alternates += bytes;
    if (!past && histories + alternates > kMaxInjectorBankBytes) {
      past = i;
    }
    ++i;
  }
  if (!past) {
    return;
  }
  const Params& p = injectors[*past].params();
  throw NetlistError(std::format(
      "{}perturbations: the {} injectors need {} B: {} B of history (the delay rings and the "
      "replay sources, 8 B per sample) and {} B of alternate chains for the parameter changes; "
      "the limit is kMaxInjectorBankBytes = {} B; the running "
      "total passes it at perturbation '{}' ({} of {})",
      origin_prefix(p), injectors.size(), histories + alternates, histories, alternates,
      kMaxInjectorBankBytes, p.name, *past + 1, injectors.size()));
}

}  // namespace dommel::cyber
