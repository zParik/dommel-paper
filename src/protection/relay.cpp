#include "protection/relay.hpp"

#include "dommel/errors.hpp"
#include "dommel/protection/params.hpp"
#include "dommel/result.hpp"

#include "emt/grid_time.hpp"
#include "protection/element.hpp"
#include "protection/transducer.hpp"
#include "stl/clearance.hpp"
#include "stl/monitor.hpp"
#include "stl/operators.hpp"
#include "stl/specification.hpp"
#include "util/elementary.hpp"
#include "util/enum_names.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::protection {

namespace {

// The default settings, each table cited
// where it is used below. PRC-024-3 Attachment 2 Table 1 (page 18 of 22): the
// low voltage cells "<0.45 / 0.15" to "<0.90 / 3.00" and the high voltage cells
// ">=1.200 / 0.00" to ">=1.10 / 1.00".
constexpr std::array<double, 4> kGenUnderPu = {0.45, 0.65, 0.75, 0.90};
constexpr std::array<double, 4> kGenUnderS = {0.15, 0.30, 2.00, 3.00};
constexpr std::array<double, 4> kGenOverPu = {1.200, 1.175, 1.15, 1.10};
constexpr std::array<double, 4> kGenOverS = {0.00, 0.20, 0.50, 1.00};
// PRC-024-3 Attachment 1 Table 1 (page 14 of 22): "<=57.8 | Instantaneous"
// and ">=61.8 | Instantaneous", on the six-cycle window of footnote 9.
constexpr std::array<double, 1> kGenUnderHz = {kLowThresholdHz};
constexpr std::array<double, 1> kGenOverHz = {kHighThresholdHz};
constexpr std::array<double, 1> kInstantS = {0.0};
// PRC-029-1 Attachment 1 Table 2 (page 12 of 14): the rows of
// stl::kUnderPu / kUnderS (the envelope's, one definition) and, above, the
// "> 1.05 / Continuous Operation Region / 1800" row before stl::kOverPu's
// "> 1.10 / 1.0" and "> 1.20 / N/A" (footnote 17).
constexpr std::array<double, 3> kInvOverPu = {1.05, stl::kOverPu[0], stl::kOverPu[1]};
constexpr std::array<double, 3> kInvOverS = {1800.0, stl::kOverS[0], stl::kOverS[1]};
// PRC-029-1 Attachment 2 Table 3 (page 14 of 14): "< 57.0 | May trip", "<
// 58.8 | 299", "> 61.8 | May trip", "> 61.2 | 299".
constexpr std::array<double, 2> kInvUnderHz = {57.0, 58.8};
constexpr std::array<double, 2> kInvOverHz = {61.8, 61.2};
constexpr std::array<double, 2> kInvFrequencyS = {0.0, 299.0};

constexpr std::string_view kU6 = "U6, the default";
constexpr std::string_view kU1 = "U1, the default";

/// One pickup and delay array pair of a record, with its defaults.
struct Group {
  Quantity quantity;
  stl::Direction direction;
  std::string_view code;
  std::string_view unit;
  // A view of the record's two arrays for one call of element_settings,
  // which outlives no record.
  // NOLINTBEGIN(cppcoreguidelines-avoid-const-or-ref-data-members)
  const std::optional<std::vector<double>>& pickup;
  const std::optional<std::vector<double>>& delay;
  // NOLINTEND(cppcoreguidelines-avoid-const-or-ref-data-members)
  std::span<const double> default_pickup;
  std::span<const double> default_delay;
  std::string cited;
};

/// One common sample's readings of a relay, one per Quantity.
struct Readings {
  double v_min = 0.0;
  double v_max = 0.0;
  double f = 0.0;
  double rocof = 0.0;
};

/// The reading element quantity `q` takes, matched by name.
double reading(Quantity q, const Readings& x) {
  switch (q) {
    case Quantity::VoltageMin:
      return x.v_min;
    case Quantity::VoltageMax:
      return x.v_max;
    case Quantity::Frequency:
      return x.f;
    case Quantity::Rocof:
      return x.rocof;
  }
  util::unreachable_enum("reading", "a quantity");
}

std::string_view comparison(stl::Direction d) {
  switch (d) {
    case stl::Direction::Below:
      return "<";
    case stl::Direction::AtOrBelow:
      return "<=";
    case stl::Direction::Above:
      return ">";
    case stl::Direction::AtOrAbove:
      return ">=";
  }
  throw Error("protection: direction out of range");
}

std::string_view unit_of(Quantity q) {
  switch (q) {
    case Quantity::VoltageMin:
    case Quantity::VoltageMax:
      return "pu";
    case Quantity::Frequency:
      return "Hz";
    case Quantity::Rocof:
      return "Hz/s";
  }
  throw Error("protection: quantity out of range");
}

void add_group(std::vector<ElementSetting>& out, const Group& g) {
  const bool set = g.pickup.has_value() && g.delay.has_value();
  if (g.pickup.has_value() != g.delay.has_value()) {
    throw Error(
        std::format("protection: {}: a pickup array without its delays, or the other way "
                    "round (validate refuses this first)",
                    g.code));
  }
  const std::span<const double> pickup =
      set ? std::span<const double>(*g.pickup) : g.default_pickup;
  const std::span<const double> delay = set ? std::span<const double>(*g.delay) : g.default_delay;
  for (std::size_t i = 0; i < pickup.size(); ++i) {
    out.push_back({.name = std::format("{} {} {} {} for {} s", g.code, comparison(g.direction),
                                       pickup[i], g.unit, delay[i]),
                   .setting = set ? std::string("set by the case") : g.cited + "; default",
                   .quantity = g.quantity,
                   .direction = g.direction,
                   .pickup = pickup[i],
                   .delay_s = delay[i]});
  }
}

void generator_groups(std::vector<ElementSetting>& out, const RelayParams& p) {
  const std::string voltage = std::format(
      "cited: PRC-024-3 Attachment 2 Table 1 (page 18 of 22), at the high side of the GSU "
      "(footnote 10); {}",
      kU6);
  const std::string frequency = std::format(
      "cited: PRC-024-3 Attachment 1 Table 1, Eastern Interconnection (page 14 of 22), "
      "instantaneous on the six-cycle f_meas (footnote 9); {}",
      kU6);
  add_group(out, {Quantity::VoltageMin, stl::Direction::Below, "27", "pu", p.under_pu, p.under_s,
                  kGenUnderPu, kGenUnderS, voltage});
  add_group(out, {Quantity::VoltageMax, stl::Direction::AtOrAbove, "59", "pu", p.over_pu, p.over_s,
                  kGenOverPu, kGenOverS, voltage});
  add_group(out, {Quantity::Frequency, stl::Direction::AtOrBelow, "81U", "Hz", p.f_under_hz,
                  p.f_under_s, kGenUnderHz, kInstantS, frequency});
  add_group(out, {Quantity::Frequency, stl::Direction::AtOrAbove, "81O", "Hz", p.f_over_hz,
                  p.f_over_s, kGenOverHz, kInstantS, frequency});
}

void inverter_groups(std::vector<ElementSetting>& out, const RelayParams& p) {
  const std::string voltage = std::format(
      "cited: PRC-029-1 Attachment 1 Table 2 (page 12 of 14) and footnote 17, at the high side "
      "of the main power transformer (note 5); {}",
      kU1);
  const std::string frequency = std::format(
      "cited: PRC-029-1 Attachment 2 Table 3 (page 14 of 14), on the six-cycle f_meas (notes 2 "
      "and 3); {}",
      kU1);
  add_group(out, {Quantity::VoltageMin, stl::Direction::Below, "UV", "pu", p.under_pu, p.under_s,
                  stl::kUnderPu, stl::kUnderS, voltage});
  add_group(out, {Quantity::VoltageMax, stl::Direction::Above, "OV", "pu", p.over_pu, p.over_s,
                  kInvOverPu, kInvOverS, voltage});
  add_group(out, {Quantity::Frequency, stl::Direction::Below, "UF", "Hz", p.f_under_hz, p.f_under_s,
                  kInvUnderHz, kInvFrequencyS, frequency});
  add_group(out, {Quantity::Frequency, stl::Direction::Above, "OF", "Hz", p.f_over_hz, p.f_over_s,
                  kInvOverHz, kInvFrequencyS, frequency});
}

/// T_lo(f) and T_hi(f) of the cited curves [s] (prepare() only; Dommel's own
/// power of ten).
double low_curve_s(double f_hz) {
  return util::power_of_ten((kLowCurveSlope * f_hz) - kLowCurveOffset);
}

double high_curve_s(double f_hz) {
  return util::power_of_ten(kHighCurveOffset - (kHighCurveSlope * f_hz));
}

ElementSetting curve_element(int side, std::size_t i, double f_hz, const std::string& setting) {
  const bool low = side < 0;
  const stl::Direction d = low ? stl::Direction::AtOrBelow : stl::Direction::AtOrAbove;
  const double t_s = low ? low_curve_s(f_hz) : high_curve_s(f_hz);
  const std::string index = i == 0 ? std::string("closing") : std::to_string(i);
  return {.name = std::format("{} curve {} {} {:.5f} Hz for {:.4f} s", low ? "81U" : "81O", index,
                              comparison(d), f_hz, t_s),
          .setting = setting,
          .quantity = Quantity::Frequency,
          .direction = d,
          .pickup = f_hz,
          .delay_s = t_s,
          .curve = side,
          .curve_index = i};
}

/// `out` may take one more curve element, else the count's refusal.
void check_curve_room(const RelayParams& p, const std::vector<ElementSetting>& out) {
  if (out.size() >= kMaxCurveElements) {
    // kappa >= 1.212 keeps 60.
    refuse(p, std::format("curve_kappa = {} needs more than kMaxCurveElements = {} curve "
                          "elements",
                          p.curve_kappa.value_or(kCurveKappa), kMaxCurveElements));
  }
}

/// One side of the curve: pickups from the
/// threshold outward while they stay short of the curve's end, then the closing
/// row on the end. The loop is bounded by kMaxCurveElements over both sides
/// (check_curve_room).
void add_curve_side(std::vector<ElementSetting>& out, const RelayParams& p, int side, double df_hz,
                    const std::string& setting) {
  const bool low = side < 0;
  const double threshold = low ? kLowThresholdHz : kHighThresholdHz;
  const double end = low ? kLowCurveEndHz : kHighCurveEndHz;
  for (std::size_t i = 1;; ++i) {
    const double di = static_cast<double>(i) * df_hz;
    const double f = low ? threshold + di : threshold - di;
    if (low ? !(f < end) : !(f > end)) {
      break;
    }
    check_curve_room(p, out);
    out.push_back(curve_element(side, i, f, setting));
  }
  check_curve_room(p, out);
  out.push_back(curve_element(side, 0, end, setting));
}

/// For the relay of `p` on
/// f_bus, on its grid of `h_s` with N_c = `n_c` samples a cycle: T_x =
/// clearance_s in samples, a positive multiple of H = T_c /
/// kClearanceUnitsPerCycle at most T_f, the rocof record's rules
/// (stl::Monitor::clearance_steps). NetlistError through refuse(p) otherwise.
std::size_t clearance_samples(const RelayParams& p, std::size_t n_c, double h_s) {
  if (!p.clearance_s) {
    refuse(p,
           "a relay with rocof_signal \"f_bus\" needs 'clearance_s', the clearance's end T_x "
           "after each clearing, so that it and a rocof record on its bus exclude one D_r"
           "; it "
           "has no default: it is measured per case by the clearance criterion");
  }
  const std::size_t per_h = n_c / stl::kClearanceUnitsPerCycle;
  const std::optional<stl::ClearanceUnits> x =
      n_c % stl::kClearanceUnitsPerCycle == 0 ? stl::clearance_units(*p.clearance_s, h_s, per_h)
                                              : std::nullopt;
  if (!x) {
    refuse(p, std::format("'clearance_s' = {:.15g} s is not a positive multiple of H = T_c / {} "
                          "on the relay's grid of {:.15g} s",
                          *p.clearance_s, stl::kClearanceUnitsPerCycle, h_s));
  }
  if (x->units > stl::kMaxClearanceUnits) {
    refuse(p, std::format("'clearance_s' = {:.15g} s = {} H is above the cap T_x,max = T_f = {} H",
                          *p.clearance_s, x->units, stl::kMaxClearanceUnits));
  }
  return x->n_x;
}

/// The RoCoF element's setting line: its pickup's source, and with
/// rocof_signal "f_bus" the signal it reads.
std::string rocof_setting(const RelayParams& p) {
  std::string out = p.rocof_max_hz_per_s ? std::string("set by the case")
                                         : std::format(
                                               "cited: PRC-029-1 Requirement R3 and footnote 9 "
                                               "(page 4 of 14); {}; default",
                                               kU1);
  if (p.rocof_signal == RocofSignal::BusFrequency) {
    out += std::format(
        "; on f_bus({}), the bus frequency, "
        "on D_r with T_x = clearance_s (rocof_signal \"f_bus\": PRC-029-1 R3 "
        "and M3, page 4 "
        "of 14, the System frequency at the high side of the main power "
        "transformer)",
        p.bus);
  }
  return out;
}

}  // namespace

std::vector<ElementSetting> curve_settings(const RelayParams& p, double kappa) {
  const std::string setting =
      p.curve_kappa ? std::string("set by the case (curve_kappa)")
                    : std::format(
                          "derived: on the cited curves of PRC-024-3 Attachment 1 Table 1, "
                          "Eastern (page 14 of 22), at the lateness factor kappa = {} (a named "
                          "choice); {}; default",
                          kCurveKappa, kU6);
  const double lg = util::log_ten(kappa);
  std::vector<ElementSetting> out;
  add_curve_side(out, p, -1, lg / kLowCurveSlope, setting);
  add_curve_side(out, p, +1, lg / kHighCurveSlope, setting);
  return out;
}

std::vector<ElementSetting> element_settings(const RelayParams& p, double h_s, std::size_t n_h) {
  std::vector<ElementSetting> out;
  if (p.kind == RelayKind::Generator) {
    generator_groups(out, p);
    for (ElementSetting& s : curve_settings(p, p.curve_kappa.value_or(kCurveKappa))) {
      out.push_back(std::move(s));
    }
  } else {
    inverter_groups(out, p);
    out.push_back({.name = std::format("RoCoF > {} Hz/s",
                                       p.rocof_max_hz_per_s.value_or(stl::kRocofMaxHzPerS)),
                   .setting = rocof_setting(p),
                   .quantity = Quantity::Rocof,
                   .direction = stl::Direction::Above,
                   .pickup = p.rocof_max_hz_per_s.value_or(stl::kRocofMaxHzPerS),
                   .delay_s = 0.0});
  }
  for (ElementSetting& s : out) {
    s.samples = element_samples(s.delay_s, h_s);
    s.built = s.samples <= n_h + 1;
  }
  return out;
}

// ---------------------------------------------------------------------------
// Relay
// ---------------------------------------------------------------------------

std::size_t Relay::bytes(std::span<const ElementSetting> settings, double h_s) {
  std::size_t total = 0;
  for (const ElementSetting& s : settings) {
    if (!s.built) {
      continue;
    }
    total += stl::TripCondition::bytes(s.samples - 1);
    if (s.quantity == Quantity::Rocof) {
      total += stl::RocofQuotient::bytes(stl::duration_samples(stl::kTrS, h_s));
    }
  }
  return total;
}

Relay::Relay(const RelayParams& p, std::vector<ElementSetting> settings, RelayInputs in,
             const RelayGrid& grid, std::size_t relayed)
    : device_(p.device),
      kind_(to_string(p.kind)),
      origin_(p.origin),
      bus_(p.bus),
      breaker_time_s_(p.breaker_time_s.value_or(0.0)),
      breaker_setting_(p.breaker_time_s ? std::string("set by the case")
                                        : std::format("T_b = 0 s: {}; counted up", kU6)),
      breaker_samples_(stl::duration_samples(breaker_time_s_, grid.h_s)),
      relayed_(relayed),
      grid_(grid),
      in_(in),
      settings_(std::move(settings)),
      labels_{signal_name(Quantity::VoltageMin), signal_name(Quantity::VoltageMax),
              signal_name(Quantity::Frequency)} {
  if (in_.v_min == nullptr || in_.v_max == nullptr || in_.f_meas == nullptr) {
    throw Error("relay on '" + device_ + "': the engine registered no signal to read");
  }
  arm_elements();
  init_rocof(p);
}

void Relay::arm_elements() {
  std::size_t built = 0;
  for (const ElementSetting& s : settings_) {
    built += s.built ? 1 : 0;
  }
  armed_.reserve(built);
  for (std::size_t i = 0; i < settings_.size(); ++i) {
    const ElementSetting& s = settings_.at(i);
    if (!s.built) {
      continue;
    }
    armed_.push_back(
        {.element = Element(s.direction, s.pickup, s.samples),
         .condition = stl::TripCondition(s.direction, s.pickup, s.samples - 1, grid_.n_h + 1),
         .setting = i});
    rocof_ = rocof_ || s.quantity == Quantity::Rocof;
  }
}

void Relay::init_rocof(const RelayParams& p) {
  rocof_bus_ = rocof_ && p.rocof_signal == RocofSignal::BusFrequency;
  rocof_label_ = std::format("f_bus({})", bus_);
  if (!rocof_) {
    return;
  }
  const std::size_t n_r = stl::duration_samples(stl::kTrS, grid_.h_s);
  quotient_.reset(n_r, grid_.h_s);
  excluded_ = rocof_bus_ ? bus_exclusions(p, n_r)
                         : stl::rocof_exclusions(p.faults, grid_.h_s, grid_.n_h, n_r, grid_.n_f);
}

std::vector<stl::Tree::Interval> Relay::bus_exclusions(const RelayParams& p,
                                                       std::size_t n_r) const {
  if (in_.f_bus == nullptr) {
    throw Error("relay on '" + device_ +
                "': its RoCoF element reads f_bus, and the engine registered no bus frequency");
  }
  // f_bus reads n_f + N_c samples, N_c = n_f / 6 on H
  // (n_f = kFrequencyWindowCycles N_c), and the exclusion runs to t_* = t_c +
  // T_x + T_c + T_f + T_r, the rocof record's on the same bus.
  const std::size_t n_c = grid_.n_f / kFrequencyWindowCycles;
  const std::size_t n_x = clearance_samples(p, n_c, grid_.h_s);
  return stl::bus_rocof_exclusions(p.faults, grid_.h_s, grid_.n_h, n_x + n_c + grid_.n_f + n_r);
}

void Relay::set_input(Quantity q, const double* x) {
  if (x == nullptr) {
    throw Error("relay on '" + device_ + "': set_input needs a value to read");
  }
  switch (q) {
    case Quantity::VoltageMin:
      in_.v_min = x;
      return;
    case Quantity::VoltageMax:
      in_.v_max = x;
      return;
    case Quantity::Frequency:
      in_.f_meas = x;
      return;
    case Quantity::Rocof:
      throw Error("relay on '" + device_ +
                  "': the RoCoF quotient is derived from f_meas; set the frequency input instead");
  }
}

std::string Relay::signal_name(Quantity q) const {
  switch (q) {
    case Quantity::VoltageMin:
      return std::format("vt_fund_min({})", bus_);
    case Quantity::VoltageMax:
      return std::format("vt_fund_max({})", bus_);
    case Quantity::Frequency:
      return "f_meas(" + device_ + ")";
    case Quantity::Rocof:
      return rocof_bus_ ? std::format("rocof(f_bus({}))", bus_) : "rocof(" + device_ + ")";
  }
  throw Error("protection: quantity out of range");
}

// Per-sample code below indexes with operator[]: every index was fixed by
// the constructor.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

double Relay::read(const double* x, std::string_view what, std::size_t j) const {
  const double v = *x;
  if (!std::isfinite(v)) {
    throw SolverError(std::format(
        "relay on '{}': signal {} is {} at t = {:.15g} s; nothing decides on a non-finite sample",
        device_, what, v, emt::detail::grid_time(j, grid_.h_s)));
  }
  return v;
}

// The RoCoF domain D_r: the samples
// outside every merged exclusion interval; j rises by one per call, so the
// cursor only moves forward.
bool Relay::rocof_domain(std::size_t j) {
  while (excluded_cursor_ < excluded_.size() && excluded_[excluded_cursor_].hi < j) {
    ++excluded_cursor_;
  }
  return !(excluded_cursor_ < excluded_.size() && excluded_[excluded_cursor_].lo <= j);
}

std::pair<double, bool> Relay::rocof_at(std::size_t j, double f) {
  if (!rocof_bus_) {
    // The relay reads f at every sample and never skips one, so r is
    // formed at every sample; value() would throw if that ever broke.
    return {std::abs(quotient_.sample(j, f).value()), rocof_domain(j)};
  }
  // A masked f_bus is skipped, and RocofQuotient's gap rule forms r
  // again only once its window holds no masked sample, as the monitor's
  // rocof record does (stl::Monitor::derive_rocof); an unformed r is not
  // scored, like a sample outside D_r, and each such sample of D_r is
  // counted (report_notes), so the element cannot go blind unreported.
  // rocof_domain is advanced every sample so its cursor stays on j.
  const bool domain = rocof_domain(j);
  std::optional<double> r;
  if (in_.f_bus->present == 0) {
    quotient_.skip();
  } else {
    r = quotient_.sample(j, read(&in_.f_bus->f_hz, rocof_label_, j));
  }
  if (domain) {
    ++(r ? rocof_scored_ : rocof_unscored_);
  }
  if (j == grid_.n_h) {
    require_scored();
  }
  return r ? std::pair<double, bool>{std::abs(*r), domain} : std::pair<double, bool>{0.0, false};
}

void Relay::require_scored() const {
  if (rocof_scored_ == 0 && rocof_unscored_ > 0) {
    throw SolverError(std::format(
        "relay on '{}': {} was not scored on any of the {} samples of its D_r: the bus "
        "frequency was masked or its 0.1 s quotient not formed throughout ({} phasors below {} pu, "
        "{} ambiguous increments), so the RoCoF element "
        "could not decide",
        device_, signal_name(Quantity::Rocof), rocof_unscored_, in_.f_bus->guarded,
        kBusFrequencyGuardPu, in_.f_bus->ambiguous));
  }
}

bool Relay::sample_element(Armed& a, std::size_t j, double x, bool in_domain) {
  const stl::Direction d = a.element.direction();
  bool done = false;
  if (in_domain) {
    done = a.element.sample(x);
    a.condition.sample(x);
  } else {
    // Outside D_r a sample is not past pickup and psi_e is masked.
    a.element.reset_timer();
    a.condition.skip();
  }
  if (j == 0) {
    a.past_at_row0 = in_domain && stl::past_pickup(d, stl::element_mu(d, a.element.pickup(), x));
  }
  if (done != a.condition.trips()) {
    throw Error(std::format(
        "relay on '{}': element '{}' at sample {}: its count {} and rho(psi_e) = {} disagree, "
        "which breaks the sign invariant",
        device_, settings_[a.setting].name, j, done ? "completes" : "does not complete",
        a.condition.robustness().rho));
  }
  a.completed = done;
  a.last = x;
  return done;
}

bool Relay::sample(std::size_t j) {
  if (tripped_ || disarmed_) {
    return false;
  }
  const double v_min = read(in_.v_min, labels_[0], j);
  const double v_max = read(in_.v_max, labels_[1], j);
  const double f = read(in_.f_meas, labels_[2], j);
  const auto [rocof, in_domain] = rocof_ ? rocof_at(j, f) : std::pair<double, bool>{0.0, true};
  const Readings x{.v_min = v_min, .v_max = v_max, .f = f, .rocof = rocof};
  bool trips = false;
  for (Armed& a : armed_) {
    const Quantity q = settings_[a.setting].quantity;
    trips = sample_element(a, j, reading(q, x), q != Quantity::Rocof || in_domain) || trips;
  }
  if (trips) {
    trip_at_sample(j);
  }
  return trips;
}

/// The relay trips at common sample j: every element and its condition
/// disarmed, so nothing decides again.
void Relay::trip_at_sample(std::size_t j) {
  tripped_ = true;
  trip_sample_ = j;
  disarm_elements();
}

void Relay::disarm() {
  disarmed_ = true;
  disarm_elements();
}

void Relay::disarm_elements() {
  for (Armed& a : armed_) {
    a.element.disarm();
    a.condition.disarm();
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void Relay::applied(std::size_t k, bool after_the_run) {
  event_step_ = k;
  after_the_run_ = after_the_run;
}

RelayReport Relay::report() const {
  RelayReport out{.device = device_,
                  .kind = kind_,
                  .bus = bus_,
                  .breaker_time_s = breaker_time_s_,
                  .breaker_setting = breaker_setting_,
                  .breaker_samples = breaker_samples_};
  for (const Armed& a : armed_) {
    const ElementSetting& s = settings_.at(a.setting);
    out.elements.push_back({.name = s.name,
                            .signal = signal_name(s.quantity),
                            .setting = s.setting,
                            .samples = s.samples,
                            .past_at_row0 = a.past_at_row0});
  }
  for (const int side : {-1, +1}) {
    if (std::optional<std::string> line = curve_not_built(side)) {
      out.not_built.push_back(std::move(*line));
    }
  }
  const std::size_t limit = grid_.n_h + 1;
  for (const ElementSetting& s : settings_) {
    if (!s.built && s.curve == 0) {
      out.not_built.push_back(
          std::format("{}: N_e = {} above n_H + 1 = {}", s.name, s.samples, limit));
    }
  }
  out.notes = report_notes();
  return out;
}

/// The report line of the curve elements of `side` (-1 the 81U curve, +1
/// the 81O) that cannot complete inside the run, or empty when every one
/// of them is built.
std::optional<std::string> Relay::curve_not_built(int side) const {
  std::vector<const ElementSetting*> left;
  for (const ElementSetting& s : settings_) {
    if (!s.built && s.curve == side) {
      left.push_back(&s);
    }
  }
  if (left.empty()) {
    return std::nullopt;
  }
  const std::size_t limit = grid_.n_h + 1;
  const ElementSetting& first = *left.front();
  const std::string code = side < 0 ? "81U" : "81O";
  if (first.curve_index == 0) {
    return std::format("{} curve closing row {} {} Hz: N_e = {} above n_H + 1 = {}", code,
                       comparison(first.direction), first.pickup, first.samples, limit);
  }
  return std::format(
      "{} curve i = {} to {} ({:.5f} to {:.5f} Hz) and the closing row {} {} Hz: N_e from {} "
      "above n_H + 1 = {}",
      code, first.curve_index, left.at(left.size() - 2)->curve_index, first.pickup,
      left.at(left.size() - 2)->pickup, comparison(first.direction), left.back()->pickup,
      first.samples, limit);
}

/// The report's notes: a breaker time off the common grid, and a bus that
/// is the device's own terminal bus.
std::vector<std::string> Relay::report_notes() const {
  std::vector<std::string> notes;
  if (emt::detail::is_off_grid(breaker_time_s_, grid_.h_s)) {
    notes.push_back(std::format(
        "breaker_time_s = {} s is off the common grid H = {} s: counted up to n_b = {} samples "
        "({} s), never shortened",
        breaker_time_s_, grid_.h_s, breaker_samples_,
        emt::detail::grid_time(breaker_samples_, grid_.h_s)));
  }
  if (device_.starts_with(std::to_string(bus_) + "_")) {
    notes.push_back(std::format(
        "bus {} is the terminal bus of {}; the standards measure at the high side of its step-up "
        "transformer where it has one",
        bus_, device_));
  }
  if (rocof_bus_ && rocof_unscored_ > 0) {
    notes.push_back(std::format(
        "{}: {} of the {} samples of D_r it sampled were not scored, the bus frequency masked or "
        "its 0.1 s quotient not formed after a masked sample ({} phasors below {} pu, {} "
        "ambiguous increments so far); the RoCoF element "
        "could not trip there",
        signal_name(Quantity::Rocof), rocof_unscored_, rocof_unscored_ + rocof_scored_,
        in_.f_bus->guarded, kBusFrequencyGuardPu, in_.f_bus->ambiguous));
  }
  return notes;
}

TripRecord Relay::trip() const {
  TripRecord out{.device = device_,
                 .sample = trip_sample_,
                 .t_s = emt::detail::grid_time(trip_sample_, grid_.h_s),
                 .after_the_run = after_the_run_,
                 .event_step = event_step_};
  for (const Armed& a : armed_) {
    if (a.completed) {
      out.elements.push_back(settings_.at(a.setting).name);
      out.values.push_back(a.last);
    }
  }
  return out;
}

std::vector<TripMargin> Relay::margins() const {
  std::vector<TripMargin> out;
  for (const Armed& a : armed_) {
    const ElementSetting& s = settings_.at(a.setting);
    const stl::RangeValue v = a.condition.robustness();
    out.push_back({.device = device_,
                   .element = s.name,
                   .unit = std::string(unit_of(s.quantity)),
                   .scored = v.scored,
                   .margin = 0.0 - v.rho,  // -rho, with +0 at a tie
                   .tripped = a.completed,
                   .tie = v.scored && v.rho == 0.0,
                   .instant = v.instant,
                   .t_s = emt::detail::grid_time(v.instant, grid_.h_s)});
  }
  return out;
}

// ---------------------------------------------------------------------------
// Relays
// ---------------------------------------------------------------------------

void Relays::prepare(std::span<const RelayParams> params, std::span<const RelayInputs> inputs,
                     std::span<const std::size_t> relayed, const RelayGrid& grid) {
  relays_.clear();
  decisions_.clear();
  if (params.size() != inputs.size() || params.size() != relayed.size()) {
    throw Error("Relays::prepare: one input set and one relayed index per relay");
  }
  std::vector<std::vector<ElementSetting>> settings;
  std::vector<std::size_t> bytes;
  for (const RelayParams& p : params) {
    settings.push_back(element_settings(p, grid.h_s, grid.n_h));
    bytes.push_back(Relay::bytes(settings.back(), grid.h_s));
  }
  std::size_t total = 0;
  std::size_t largest = 0;
  for (std::size_t r = 0; r < bytes.size(); ++r) {
    total += bytes.at(r);
    largest = bytes.at(r) > bytes.at(largest) ? r : largest;
  }
  if (total > kMaxRelayBytes) {
    refuse(params[largest],
           std::format("the relays' trip-condition rings and RoCoF lines need {} B, above "
                       "kMaxRelayBytes = {} B; the largest contributor is this relay, {} B",
                       total, kMaxRelayBytes, bytes.at(largest)));
  }
  relays_.reserve(params.size());
  for (std::size_t r = 0; r < params.size(); ++r) {
    relays_.emplace_back(params[r], std::move(settings.at(r)), inputs[r], grid, relayed[r]);
  }
  decisions_.reserve(relays_.size());
}

void Relays::sample(std::size_t j) {
  decisions_.clear();
  for (std::size_t r = 0; r < relays_.size(); ++r) {
    Relay& relay = relays_[r];
    if (relay.sample(j)) {
      decisions_.push_back(
          {.relay = r, .relayed = relay.relayed(), .breaker_samples = relay.breaker_samples()});
    }
  }
}

void Relays::applied(const Decision& d, std::size_t k, bool after_the_run) {
  relays_.at(d.relay).applied(k, after_the_run);
}

void Relays::device_tripped(std::size_t relayed) {
  for (Relay& r : relays_) {
    if (r.relayed() == relayed) {
      r.disarm();
    }
  }
}

void Relays::set_input(std::string_view device, Quantity q, const double* x) {
  const auto it = std::ranges::find(relays_, device, &Relay::device);
  if (it == relays_.end()) {
    throw Error("set_relay_input: no relay on '" + std::string(device) + "'");
  }
  it->set_input(q, x);
}

std::vector<RelayReport> Relays::reports() const {
  std::vector<RelayReport> out;
  out.reserve(relays_.size());
  for (const Relay& r : relays_) {
    out.push_back(r.report());
  }
  return out;
}

std::vector<TripRecord> Relays::trips() const {
  std::vector<TripRecord> out;
  for (const Relay& r : relays_) {
    if (r.tripped()) {
      out.push_back(r.trip());
    }
  }
  std::ranges::stable_sort(out, {}, &TripRecord::sample);  // in time, the relays' order at a tie
  return out;
}

std::vector<TripMargin> Relays::margins() const {
  std::vector<TripMargin> out;
  for (const Relay& r : relays_) {
    for (TripMargin& m : r.margins()) {
      out.push_back(std::move(m));
    }
  }
  return out;
}

RelayRunGrid relay_grid(std::span<const RelayParams> relays, std::size_t n_steps, double dt_s,
                        double h_s, double t_end_s, double f0_hz, bool per_phase) {
  RelayRunGrid out;
  try {
    const CommonGrid g = common_grid(n_steps, dt_s, h_s, t_end_s, "the relays");
    if (per_phase) {
      (void)samples_per_cycle(f0_hz, dt_s, "the relays' per-phase voltage transducers");
    }
    out.grid = {
        .h_s = h_s, .n_h = g.n_h, .n_f = frequency_window_samples(f0_hz, h_s, "the relays")};
    out.stride = g.stride;
  } catch (const NetlistError& e) {
    refuse(relays.front(), e.what());
  }
  return out;
}

void check_device_kind(const RelayParams& p, bool machine, bool inverter) {
  if (p.kind == RelayKind::Generator && !machine) {
    refuse(p, inverter ? "a generator relay needs a GENROU machine, and this device is a WECC "
                         "inverter (kind = \"inverter\")"
                       : "a generator relay needs a GENROU machine, and the run has none of "
                         "this name");
  }
  if (p.kind == RelayKind::Inverter && (machine || !inverter)) {
    refuse(p, machine ? "an inverter relay needs a WECC inverter, and this device is a GENROU "
                        "machine (kind = \"generator\")"
                      : "an inverter relay needs a WECC inverter, and the run has none of this "
                        "name");
  }
}

void check_relay_added(const RelayParams& p, std::span<const RelayParams> added, bool relayed) {
  validate(p);
  if (!relayed) {
    refuse(p,
           "the device is not a relayed device of the build: a trip opens the breaker the "
           "builder inserts for each generator of build::Options::relayed (the case file's "
           "[[relay]] tables), and the network gains no breaker after the build, so a relay "
           "cannot be added after it");
  }
  const auto it = std::ranges::find(added, p.device, &RelayParams::device);
  if (it != added.end()) {
    refuse(p, "a relay on this device is there already" +
                  (it->origin.empty() ? std::string() : " (" + it->origin + ")") +
                  ": one relay per device, so a device trips at most once");
  }
}

OutcomeRecord make_outcome(const Relays& relays, std::vector<SpecificationScore> specifications,
                           const std::optional<RunFailure>& failure, bool ended, std::size_t step,
                           std::size_t n_steps) {
  if (!failure && !ended) {
    throw Error(std::format("outcome: the run has not ended (step {} of {}, no SolverError)", step,
                            n_steps));
  }
  OutcomeRecord out;
  out.trips = relays.trips();
  out.margins = relays.margins();
  out.specifications = std::move(specifications);
  if (failure) {
    out.kind = OutcomeKind::SolverFailure;
    out.failure_t_s = failure->t_s;
    out.failure_message = failure->message;
  } else {
    out.kind = out.trips.empty() ? OutcomeKind::Finished : OutcomeKind::Trip;
  }
  return out;
}

}  // namespace dommel::protection
