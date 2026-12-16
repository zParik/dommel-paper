#include "stl/specification.hpp"

#include "dommel/errors.hpp"
#include "dommel/stl/params.hpp"

#include "stl/operators.hpp"
#include "util/elementary.hpp"
#include "util/enum_names.hpp"
#include "util/finite_checks.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::stl {

namespace {

constexpr std::array<std::pair<std::string_view, Template>, 4> kTemplates = {{
    {"frequency_band", Template::FrequencyBand},
    {"rocof", Template::Rocof},
    {"envelope", Template::Envelope},
    {"damping", Template::Damping},
}};

constexpr std::array<std::pair<std::string_view, DampingSignal>, 2> kDampingSignals = {{
    {"speed_coi", DampingSignal::SpeedCoi},
    {"vt_fund", DampingSignal::VtFund},
}};

constexpr std::array<std::pair<std::string_view, Resolution>, 2> kResolutions = {{
    {"common", Resolution::Common},
    {"native", Resolution::Native},
}};

/// The spelling of `value` in `table`; Error naming `what` when it has none.
template <class T, std::size_t N>
std::string_view spelling(const std::array<std::pair<std::string_view, T>, N>& table, T value,
                          std::string_view what) {
  for (const auto& [name, v] : table) {
    if (v == value) {
      return name;
    }
  }
  throw Error("stl::to_string: " + std::string(what) + " out of range");
}

/// The value spelled `name` in `table`, if any.
template <class T, std::size_t N>
std::optional<T> named(const std::array<std::pair<std::string_view, T>, N>& table,
                       std::string_view name) {
  for (const auto& [spelling, v] : table) {
    if (spelling == name) {
      return v;
    }
  }
  return std::nullopt;
}

using detail::refuse;

void check_finite(const Params& p, const std::optional<double>& v, std::string_view field) {
  if (v && !std::isfinite(*v)) {
    refuse(p, std::format("'{}' must be finite, got {}", field, *v));
  }
}

void check_positive(const Params& p, const std::optional<double>& v, std::string_view field) {
  check_finite(p, v, field);
  if (v && !(*v > 0.0)) {
    refuse(p, std::format("'{}' must be positive, got {}", field, *v));
  }
}

void check_nonnegative(const Params& p, const std::optional<double>& v, std::string_view field) {
  check_finite(p, v, field);
  if (v && *v < 0.0) {
    refuse(p, std::format("'{}' must be nonnegative, got {}", field, *v));
  }
}

/// The fields of other templates must be absent: a field of another
/// template is refused by name.
struct Foreign {
  std::string_view field;
  bool given;
  Template owner;
};

void refuse_foreign(const Params& p) {
  const std::array<Foreign, 16> fields = {{
      {"f_lo_hz", p.f_lo_hz.has_value(), Template::FrequencyBand},
      {"f_hi_hz", p.f_hi_hz.has_value(), Template::FrequencyBand},
      {"rocof_max_hz_per_s", p.rocof_max_hz_per_s.has_value(), Template::Rocof},
      {"t_r_s", p.t_r_s.has_value(), Template::Rocof},
      {"clearance_s", p.clearance_s.has_value(), Template::Rocof},
      {"under_pu", p.under_pu.has_value(), Template::Envelope},
      {"under_s", p.under_s.has_value(), Template::Envelope},
      {"over_pu", p.over_pu.has_value(), Template::Envelope},
      {"over_s", p.over_s.has_value(), Template::Envelope},
      {"signal", p.signal.has_value(), Template::Damping},
      {"zeta_min", p.zeta_min.has_value(), Template::Damping},
      {"f_m_hz", p.f_m_hz.has_value(), Template::Damping},
      {"t_w_s", p.t_w_s.has_value(), Template::Damping},
      {"eps_hz", p.eps_hz.has_value(), Template::Damping},
      {"eps_pu", p.eps_pu.has_value(), Template::Damping},
      {"t_ref_s", p.t_ref_s.has_value(), Template::Damping},
  }};
  for (const Foreign& f : fields) {
    if (f.given && f.owner != p.kind) {
      refuse(p, std::format("template {} takes no '{}' (a field of {})", to_string(p.kind), f.field,
                            to_string(f.owner)));
    }
  }
  if (p.resolution && p.kind != Template::Rocof && p.kind != Template::Envelope) {
    refuse(p, std::format("template {} takes no 'resolution' (a field of rocof and envelope)",
                          to_string(p.kind)));
  }
}

void check_bands(const Params& p, const std::optional<std::vector<double>>& pu,
                 const std::optional<std::vector<double>>& s, std::string_view pu_field,
                 std::string_view s_field) {
  if (pu.has_value() != s.has_value()) {
    refuse(p, std::format("'{}' and '{}' are given together or not at all", pu_field, s_field));
  }
  if (!pu) {
    return;
  }
  if (pu->empty() || pu->size() != s->size()) {
    refuse(p, std::format("'{}' and '{}' must be nonempty and of one length, got {} and {}",
                          pu_field, s_field, pu->size(), s->size()));
  }
  for (std::size_t i = 0; i < pu->size(); ++i) {
    check_positive(p, pu->at(i), pu_field);
    check_nonnegative(p, s->at(i), s_field);
  }
}

/// The damping constants' domains: zeta_min in (0, 1), positive f_m_hz and
/// t_w_s with t_w_s >= 1 / f_m_hz, nonnegative eps and t_ref_s.
void validate_damping_constants(const Params& p) {
  check_positive(p, p.f_m_hz, "f_m_hz");
  check_positive(p, p.t_w_s, "t_w_s");
  check_nonnegative(p, p.eps_hz, "eps_hz");
  check_nonnegative(p, p.eps_pu, "eps_pu");
  check_nonnegative(p, p.t_ref_s, "t_ref_s");
  check_finite(p, p.zeta_min, "zeta_min");
  const double zeta = p.zeta_min.value_or(kZetaMin);
  if (!(zeta > 0.0 && zeta < 1.0)) {
    refuse(p, std::format("'zeta_min' must lie in (0, 1), got {}", zeta));
  }
  const double f_m = p.f_m_hz.value_or(kFmHz);
  const double t_w = p.t_w_s.value_or(kTwS);
  if (t_w < 1.0 / f_m) {
    refuse(p, std::format("'t_w_s' = {} s is below 1 / f_m_hz = {} s, the shortest window for "
                          "which the bound holds",
                          t_w, 1.0 / f_m));
  }
}

/// The speed_coi kind's rules: eps in Hz, devices and no buses.
void validate_speed_coi(const Params& p) {
  if (p.eps_pu) {
    refuse(p, "signal \"speed_coi\" is in Hz: it takes 'eps_hz', not 'eps_pu'");
  }
  if (!p.buses.empty()) {
    refuse(p,
           "signal \"speed_coi\" scores devices: it takes 'machines' and 'inverters', not "
           "'buses'");
  }
}

/// The vt_fund kind's rules: eps in pu, buses (at least one) and no
/// devices.
void validate_vt_fund(const Params& p) {
  if (p.eps_hz) {
    refuse(p, "signal \"vt_fund\" is in pu: it takes 'eps_pu', not 'eps_hz'");
  }
  if (p.machines || p.inverters) {
    refuse(p, "signal \"vt_fund\" scores buses: it takes 'buses', not 'machines' or 'inverters'");
  }
  if (p.buses.empty()) {
    refuse(p,
           "signal \"vt_fund\" needs at least one bus (the case reader's default is every "
           "inverter's bus, and this case or record gives none)");
  }
}

/// The signal kind's rules: the eps of its own unit, devices for speed_coi,
/// buses (at least one) for vt_fund.
void validate_damping_kind(const Params& p) {
  if (!p.signal) {
    throw Error("stl: specification '" + p.name +
                "': a damping record without 'signal' reached validate_damping_kind "
                "(validate_damping refuses this first)");
  }
  if (*p.signal == DampingSignal::SpeedCoi) {
    validate_speed_coi(p);
  } else {
    validate_vt_fund(p);
  }
}

void validate_damping(const Params& p) {
  if (!p.signal) {
    refuse(p, "a damping record needs 'signal' (\"speed_coi\" or \"vt_fund\"; no default)");
  }
  validate_damping_constants(p);
  validate_damping_kind(p);
}

/// A rocof record that lists buses
/// scores their bus frequency, on each engine's own step, and no device;
/// only it takes the clearance T_x, whose grid rules need the
/// run and are the monitor's.
void validate_rocof_buses(const Params& p) {
  if (p.buses.empty()) {
    if (p.clearance_s) {
      refuse(p,
             "'clearance_s' is the clearance's end of a rocof record that lists 'buses'"
             "; a rocof record on devices keeps the "
             "exclusion and takes none");
    }
    return;
  }
  if (p.machines || p.inverters) {
    refuse(p,
           "a rocof record that lists 'buses' scores their bus frequency f_bus"
           ": it takes no 'machines' or 'inverters'");
  }
  if (p.resolution != Resolution::Native) {
    refuse(p,
           "a rocof record that lists 'buses' reads the bus-frequency transducer on each "
           "engine's own step: it needs resolution = \"native\"");
  }
}

void validate_template(const Params& p) {
  switch (p.kind) {
    case Template::FrequencyBand: {
      check_finite(p, p.f_lo_hz, "f_lo_hz");
      check_finite(p, p.f_hi_hz, "f_hi_hz");
      const double lo = p.f_lo_hz.value_or(kFLoHz);
      const double hi = p.f_hi_hz.value_or(kFHiHz);
      if (!(lo < hi)) {
        refuse(p, std::format("'f_lo_hz' = {} must be below 'f_hi_hz' = {}", lo, hi));
      }
      return;
    }
    case Template::Rocof:
      check_positive(p, p.rocof_max_hz_per_s, "rocof_max_hz_per_s");
      check_positive(p, p.t_r_s, "t_r_s");
      check_positive(p, p.clearance_s, "clearance_s");
      validate_rocof_buses(p);
      return;
    case Template::Envelope:
      check_bands(p, p.under_pu, p.under_s, "under_pu", "under_s");
      check_bands(p, p.over_pu, p.over_s, "over_pu", "over_s");
      if (p.buses.empty()) {
        refuse(p, "an envelope needs 'buses' (no default: each names a measured bus)");
      }
      if (p.machines || p.inverters) {
        refuse(p, "an envelope scores buses: it takes 'buses', not 'machines' or 'inverters'");
      }
      return;
    case Template::Damping:
      validate_damping(p);
      return;
  }
}

std::string number(double v) {
  return std::format("{}", v);
}

std::string numbers(std::span<const double> v) {
  std::string s = "[";
  for (std::size_t i = 0; i < v.size(); ++i) {
    s += (i == 0 ? "" : ", ") + number(v[i]);
  }
  return s + "]";
}

Constant scalar(std::string field, const std::optional<double>& given, double def,
                std::string_view unit, std::string tag) {
  return {.field = std::move(field),
          .value = number(given.value_or(def)) + std::string(unit),
          .tag = given ? std::string() : std::move(tag),
          .set_by_case = given.has_value(),
          .settable = true};
}

Constant array(std::string field, const std::optional<std::vector<double>>& given,
               std::span<const double> def, std::string tag) {
  return {.field = std::move(field),
          .value = given ? numbers(*given) : numbers(def),
          .tag = given ? std::string() : std::move(tag),
          .set_by_case = given.has_value(),
          .settable = true};
}

/// A constant the case's record sets, printed as `value` with no tag.
Constant set_by_case(std::string field, std::string value) {
  return {.field = std::move(field),
          .value = std::move(value),
          .tag = std::string(),
          .set_by_case = true,
          .settable = true};
}

/// The key `resolution`, as a line of its
/// own only when the record sets it, so that a record without it prints what it
/// printed before (earlier records stay regenerable).
void append_resolution(const Params& p, std::vector<Constant>& out) {
  if (p.resolution) {
    out.push_back(set_by_case("resolution", std::string(to_string(*p.resolution))));
  }
}

std::vector<Constant> damping_constants_in_force(const Params& p) {
  const std::string measured =
      "measured on the reference waveform, at "
      "or below the lowest lightly damped mode";
  std::vector<Constant> out = {
      scalar("zeta_min", p.zeta_min, kZetaMin, "",
             "conjecture: a placeholder chosen before any measurement"),
      scalar("f_m_hz", p.f_m_hz, kFmHz, " Hz", measured),
      scalar("t_w_s", p.t_w_s, kTwS, " s", "derived: 1 / f_m, the shortest window"),
  };
  if (p.signal && *p.signal == DampingSignal::VtFund) {
    out.push_back(scalar("eps_pu", p.eps_pu, kEpsPu, " pu",
                         "conjecture: above the derived floor (1 + kappa) L H"));
  } else {
    out.push_back(scalar("eps_hz", p.eps_hz, kEpsHz, " Hz",
                         "conjecture: above the derived floor (1 + kappa) L H"));
  }
  const DampingConstants k =
      damping_constants(p.zeta_min.value_or(kZetaMin), p.f_m_hz.value_or(kFmHz));
  out.push_back({.field = "kappa",
                 .value = std::format("{:.6f}", k.kappa),
                 .tag = "derived: from zeta_min",
                 .set_by_case = false,
                 .settable = false});
  out.push_back({.field = "sigma_min",
                 .value = std::format("{:.6f} 1/s", k.sigma_per_s),
                 .tag = "derived: from zeta_min and f_m_hz",
                 .set_by_case = false,
                 .settable = false});
  return out;
}

}  // namespace

void detail::refuse(const Params& p, std::string_view rule) {
  std::string prefix = p.origin.empty() ? std::string() : p.origin + ": ";
  throw NetlistError(prefix + "specification '" + p.name + "': " + std::string(rule));
}

std::string_view to_string(Template t) {
  return spelling(kTemplates, t, "template");
}

std::optional<Template> template_named(std::string_view name) {
  return named(kTemplates, name);
}

std::string_view to_string(DampingSignal s) {
  return spelling(kDampingSignals, s, "damping signal");
}

std::optional<DampingSignal> damping_signal_named(std::string_view name) {
  return named(kDampingSignals, name);
}

std::string_view to_string(Resolution r) {
  return spelling(kResolutions, r, "resolution");
}

std::optional<Resolution> resolution_named(std::string_view name) {
  return named(kResolutions, name);
}

namespace {

/// A name or bus listed twice would build two formulas of one signal.
template <class T>
void refuse_repeats(const Params& p, const std::vector<T>& list, std::string_view field) {
  for (std::size_t i = 0; i < list.size(); ++i) {
    if (std::ranges::find(list.begin(), list.begin() + static_cast<std::ptrdiff_t>(i), list[i]) !=
        list.begin() + static_cast<std::ptrdiff_t>(i)) {
      refuse(p, std::format("'{}' lists {} twice", field, list[i]));
    }
  }
}

/// The record's lists: no bus, machine or inverter named twice, and none of
/// another kind's fields (refuse_foreign).
void validate_lists(const Params& p) {
  refuse_repeats(p, p.buses, "buses");
  if (p.machines) {
    refuse_repeats(p, *p.machines, "machines");
  }
  if (p.inverters) {
    refuse_repeats(p, *p.inverters, "inverters");
  }
  refuse_foreign(p);
}

/// The record's times: t_a_s and t_b_s nonnegative and in order, and each
/// fault 0 <= t_on <= t_off with t_on finite.
void validate_times(const Params& p) {
  check_nonnegative(p, p.t_a_s, "t_a_s");
  check_nonnegative(p, p.t_b_s, "t_b_s");
  if (p.t_a_s && p.t_b_s && *p.t_a_s > *p.t_b_s) {
    refuse(p, std::format("'t_a_s' = {} s is after 't_b_s' = {} s", *p.t_a_s, *p.t_b_s));
  }
  for (const Fault& f : p.faults) {
    if (!util::is_nonnegative_finite(f.t_on_s) || std::isnan(f.t_off_s) || f.t_off_s < f.t_on_s) {
      refuse(p, std::format("a fault needs 0 <= t_on <= t_off, t_on finite, got [{}, {}] s",
                            f.t_on_s, f.t_off_s));
    }
  }
}

}  // namespace

void validate(const Params& p) {
  if (p.name.empty()) {
    refuse(p, "a specification needs a name");
  }
  validate_lists(p);
  validate_times(p);
  validate_template(p);
}

DampingConstants damping_constants(double zeta_min, double f_m_hz) {
  const double delta = (2.0 * std::numbers::pi * zeta_min) / std::sqrt(1.0 - (zeta_min * zeta_min));
  return {.delta = delta,
          .sigma_per_s = delta * f_m_hz,
          .kappa = 2.0 / (util::exponential(-delta / 2.0) + util::exponential(-delta))};
}

std::vector<Constant> constants(const Params& p) {
  const std::string table3 = "cited: PRC-029-1 Attachment 2 Table 3";
  const std::string table2 = "cited: PRC-029-1 Attachment 1 Table 2";
  switch (p.kind) {
    case Template::FrequencyBand:
      return {scalar("f_lo_hz", p.f_lo_hz, kFLoHz, " Hz", table3),
              scalar("f_hi_hz", p.f_hi_hz, kFHiHz, " Hz", table3)};
    case Template::Rocof: {
      std::vector<Constant> out = {
          scalar("rocof_max_hz_per_s", p.rocof_max_hz_per_s, kRocofMaxHzPerS, " Hz/s",
                 "cited: PRC-029-1 Requirement R3"),
          scalar("t_r_s", p.t_r_s, kTrS, " s", "cited: PRC-029-1 footnote 9, its minimum")};
      append_resolution(p, out);
      if (p.clearance_s) {
        out.push_back(set_by_case("clearance_s", number(*p.clearance_s) + " s"));
      }
      return out;
    }
    case Template::Envelope: {
      std::vector<Constant> out = {
          array("under_pu", p.under_pu, kUnderPu, table2),
          array("under_s", p.under_s, kUnderS, table2),
          array("over_pu", p.over_pu, kOverPu, table2 + " and footnote 17"),
          array("over_s", p.over_s, kOverS, table2 + " and footnote 17")};
      append_resolution(p, out);
      return out;
    }
    case Template::Damping:
      return damping_constants_in_force(p);
  }
  throw Error("stl::constants: template out of range");
}

// ---------------------------------------------------------------------------
// Tree
// ---------------------------------------------------------------------------

// Per-sample code below indexes with operator[]: every index was checked
// when the node or range was added.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

std::size_t Tree::add_node(Node n) {
  nodes_.push_back(n);
  return nodes_.size() - 1;
}

std::size_t Tree::add_predicate(std::size_t signal, Side side, double c) {
  return add_node({.kind = Kind::Predicate, .signal = signal, .side = side, .c = c});
}

std::size_t Tree::add_not(std::size_t child) {
  const Node& ch = nodes_.at(child);
  const std::size_t first = children_.size();
  children_.push_back(child);
  return add_node(
      {.kind = Kind::Not, .first = first, .count = 1, .lag = ch.lag, .depth = ch.depth});
}

std::size_t Tree::add_junction(Kind kind, std::span<const std::size_t> children) {
  if (children.empty()) {
    throw Error(R"(stl::Tree: an "and" or an "or" needs at least one operand)");
  }
  const std::size_t lag = nodes_.at(children.front()).lag;
  int depth = 0;
  const std::size_t first = children_.size();
  for (const std::size_t c : children) {
    if (nodes_.at(c).lag != lag) {
      throw Error(
          "stl::Tree: the operands of an \"and\" or an \"or\" must share one lag (the "
          "streaming form aligns nothing, src/stl/specification.hpp)");
    }
    depth = std::max(depth, nodes_[c].depth);
    children_.push_back(c);
  }
  return add_node(
      {.kind = kind, .first = first, .count = children.size(), .lag = lag, .depth = depth});
}

std::size_t Tree::add_and(std::span<const std::size_t> children) {
  return add_junction(Kind::And, children);
}

std::size_t Tree::add_or(std::span<const std::size_t> children) {
  return add_junction(Kind::Or, children);
}

std::size_t Tree::add_temporal(Extremum kind, std::size_t a, std::size_t b, std::size_t child) {
  if (a > b) {
    throw Error(std::format("stl::Tree: a window [{}, {}] holds no sample", a, b));
  }
  const Node& ch = nodes_.at(child);
  const std::size_t first = children_.size();
  children_.push_back(child);
  return add_node({.kind = Kind::Temporal,
                   .first = first,
                   .count = 1,
                   .extremum = kind,
                   .window = b - a + 1,
                   .lag = ch.lag + b,
                   .depth = ch.depth + 1});
}

std::vector<std::size_t> Tree::signals_of(std::size_t r) const {
  std::vector<std::size_t> out;
  std::vector<std::size_t> stack{ranges_.at(r).root};
  // A tree's walk visits each node at most once per parent edge; the node
  // count bounds the edges, so the loop ends.
  while (!stack.empty()) {
    const Node& n = nodes_.at(stack.back());
    stack.pop_back();
    if (n.kind == Kind::Predicate) {
      if (std::ranges::find(out, n.signal) == out.end()) {
        out.push_back(n.signal);
      }
      continue;
    }
    for (std::size_t c = n.first + n.count; c > n.first; --c) {
      stack.push_back(children_.at(c - 1));
    }
  }
  return out;
}

std::size_t Tree::add_range(Extremum kind, std::size_t root, std::size_t first, std::size_t last,
                            std::vector<Interval> excluded, std::string label) {
  if (root >= nodes_.size()) {
    throw Error(std::format("stl::Tree: a range over node {} of {}", root, nodes_.size()));
  }
  if (first > last) {
    throw Error(std::format("stl::Tree: a range [{}, {}] holds no instant", first, last));
  }
  Range r;
  r.root = root;
  r.first = first;
  r.last = last;
  r.excluded = std::move(excluded);
  r.kind = kind;
  r.label = std::move(label);
  ranges_.push_back(std::move(r));
  return ranges_.size() - 1;
}

std::size_t Tree::horizon(std::size_t r) const {
  const Range& range = ranges_.at(r);
  return range.last + nodes_.at(range.root).lag;
}

int Tree::depth(std::size_t r) const {
  return nodes_.at(ranges_.at(r).root).depth + 1;
}

std::size_t Tree::queue_entries() const {
  std::size_t total = 0;
  for (const Node& n : nodes_) {
    if (n.kind == Kind::Temporal && n.window >= 2) {
      total += n.window;
    }
  }
  return total;
}

bool Tree::keeps_samples(const Node& n) const {
  return n.kind == Kind::Temporal && n.window >= 2 && nodes_[children_[n.first]].lag > 0;
}

std::size_t Tree::sample_ring_bytes() const {
  std::size_t slots = 0;
  for (const Node& n : nodes_) {
    slots += keeps_samples(n) ? n.window : 0;
  }
  return slots * sizeof(std::size_t);
}

void Tree::reset() {
  queues_.clear();
  std::size_t slots = 0;
  for (Node& n : nodes_) {
    n.queue = kNone;
    n.ring = kNone;
    if (n.kind == Kind::Temporal && n.window >= 2) {
      n.queue = queues_.size();
      queues_.emplace_back().reset(n.extremum, n.window);
    }
    if (keeps_samples(n)) {
      n.ring = slots;
      slots += n.window;
    }
  }
  sample_ring_.assign(slots, 0);
  value_.assign(nodes_.size(), 0.0);
  present_.assign(nodes_.size(), 0);
  sample_.assign(nodes_.size(), 0);
  for (Range& r : ranges_) {
    r.cursor = 0;
    r.acc.reset(r.kind);
  }
}

void Tree::step_junction(std::size_t i) {
  const Node& n = nodes_[i];
  bool any = false;
  double v = 0.0;
  std::size_t sample = 0;
  for (std::size_t q = 0; q < n.count; ++q) {
    const std::size_t c = children_[n.first + q];
    if (present_[c] == 0) {
      continue;  // a masked operand is the neutral element
    }
    const bool better = n.kind == Kind::And ? value_[c] < v : value_[c] > v;
    if (!any || better) {
      v = value_[c];
      sample = sample_[c];
    }
    any = true;
  }
  present_[i] = any ? 1 : 0;
  value_[i] = v;
  sample_[i] = sample;
}

// The front's sample: its index for a child of lag 0, whose value at
// arrival k is built of predicates read at k (so its sample is k); else the
// child's sample stored at the arrival's ring slot.
void Tree::step_temporal(std::size_t i, std::size_t k) {
  const Node& n = nodes_[i];
  const std::size_t c = children_[n.first];
  if (n.queue == kNone) {
    present_[i] = present_[c];
    value_[i] = value_[c];
    sample_[i] = sample_[c];
    return;
  }
  ExtremumQueue& q = queues_[n.queue];
  if (present_[c] != 0) {
    q.advance(k, value_[c]);
    if (n.ring != kNone) {
      sample_ring_[n.ring + (k % n.window)] = sample_[c];
    }
  } else {
    q.expire(k);
  }
  present_[i] = (k >= n.lag && !q.empty()) ? 1 : 0;
  value_[i] = q.empty() ? 0.0 : q.front();
  if (q.empty()) {
    sample_[i] = 0;
  } else {
    const std::size_t front = q.front_index();
    sample_[i] = n.ring == kNone ? front : sample_ring_[n.ring + (front % n.window)];
  }
}

void Tree::step_node(std::size_t i, std::size_t k, const SignalView& s) {
  const Node& n = nodes_[i];
  switch (n.kind) {
    case Kind::Predicate: {
      const double x = read(n, s);
      present_[i] = s.present[n.signal];
      value_[i] = n.side == Side::AtLeast ? x - n.c : n.c - x;
      sample_[i] = k;
      return;
    }
    case Kind::Not:
      present_[i] = present_[children_[n.first]];
      value_[i] = -value_[children_[n.first]];
      sample_[i] = sample_[children_[n.first]];
      return;
    case Kind::And:
    case Kind::Or:
      step_junction(i);
      return;
    case Kind::Temporal:
      step_temporal(i, k);
      return;
  }
}

void Tree::step_range(Range& r, std::size_t k) {
  const Node& root = nodes_[r.root];
  if (k < root.lag) {
    return;
  }
  const std::size_t j = k - root.lag;
  if (j < r.first || j > r.last || present_[r.root] == 0) {
    return;
  }
  while (r.cursor < r.excluded.size() && r.excluded[r.cursor].hi < j) {
    ++r.cursor;
  }
  if (r.cursor < r.excluded.size() && r.excluded[r.cursor].lo <= j) {
    return;
  }
  r.acc.add(j, value_[r.root], sample_[r.root]);
}

void Tree::set_bound(Bound b) {
  if (b != Bound::Value &&
      std::ranges::any_of(nodes_, [](const Node& n) { return n.kind == Kind::Not; })) {
    throw Error(
        "stl::Tree: a bounded evaluation of a tree that holds a \"not\": \"not\" is antitone, so "
        "the predicates' lower ends would not bound the robustness from below");
  }
  bound_ = b;
}

double Tree::read(const Node& n, const SignalView& s) const {
  switch (bound_) {
    case Bound::Value:
      return s.value[n.signal];
    case Bound::Lower:
      return n.side == Side::AtLeast ? s.value[n.signal] : s.upper[n.signal];
    case Bound::Upper:
      return n.side == Side::AtLeast ? s.upper[n.signal] : s.value[n.signal];
  }
  util::unreachable_enum("stl::Tree", "a bound");
}

void Tree::step(std::size_t k, const SignalView& s) {
  if (bound_ != Bound::Value && s.upper.size() != s.value.size()) {
    throw Error(std::format(
        "stl::Tree: a bounded step needs the upper end of every signal: {} lower ends, {} upper",
        s.value.size(), s.upper.size()));
  }
  for (std::size_t i = 0; i < nodes_.size(); ++i) {
    step_node(i, k, s);
  }
  for (Range& r : ranges_) {
    step_range(r, k);
  }
}

void Tree::end_range_at(std::size_t r, std::size_t last) {
  Range& range = ranges_.at(r);
  range.last = std::min(range.last, last);
}

RangeValue Tree::value(std::size_t r) const {
  const Range& range = ranges_.at(r);
  return {.scored = range.acc.present(),
          .rho = range.acc.value(),
          .instant = range.acc.index(),
          .sample = range.acc.sample()};
}

const std::string& Tree::label(std::size_t r) const {
  return ranges_.at(r).label;
}

bool Tree::present(std::size_t node) const {
  return present_.at(node) != 0;
}

double Tree::node_value(std::size_t node) const {
  return value_.at(node);
}

std::size_t Tree::node_sample(std::size_t node) const {
  return sample_.at(node);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

// ---------------------------------------------------------------------------
// TripCondition
// ---------------------------------------------------------------------------

namespace {

bool below(Direction d) {
  return d == Direction::Below || d == Direction::AtOrBelow;
}

bool strict(Direction d) {
  return d == Direction::Below || d == Direction::Above;
}

}  // namespace

double element_mu(Direction d, double pickup, double x) {
  return below(d) ? pickup - x : x - pickup;
}

bool past_pickup(Direction d, double mu) {
  return strict(d) ? mu > 0.0 : mu >= 0.0;
}

TripCondition::TripCondition(Direction d, double pickup, std::size_t n_e_minus_one,
                             std::size_t max_samples)
    : direction_(d), window_(n_e_minus_one + 1) {
  if (max_samples <= n_e_minus_one) {
    throw Error(std::format("TripCondition: {} samples hold no window of {} samples", max_samples,
                            n_e_minus_one + 1));
  }
  // mu_e = p - x (below) or x - p (above): x <= p and x >= p as predicates.
  const std::size_t mu = tree_.add_predicate(0, below(d) ? Side::AtMost : Side::AtLeast, pickup);
  const std::size_t g = tree_.add_temporal(Extremum::Min, 0, n_e_minus_one, mu);
  range_ = tree_.add_range(Extremum::Max, g, 0, max_samples - 1 - n_e_minus_one, {}, "psi_e");
  tree_.reset();
}

void TripCondition::sample(double x) {
  if (!armed_) {
    return;
  }
  value_.front() = x;
  tree_.step(next_, {.value = value_, .present = present_});
  ++next_;
}

void TripCondition::skip() {
  if (window_ != 1) {
    throw Error(std::format(
        "TripCondition: a masked sample in a window of {} samples (masking leaves the sample out "
        "of its windows, the element's timer resets there; the two agree for one sample only)",
        window_));
  }
  if (!armed_) {
    return;
  }
  value_.front() = 0.0;
  present_.front() = 0;
  tree_.step(next_, {.value = value_, .present = present_});
  present_.front() = 1;
  ++next_;
}

std::size_t TripCondition::bytes(std::size_t n_e_minus_one) {
  return n_e_minus_one == 0 ? 0 : (n_e_minus_one + 1) * ExtremumQueue::kEntryBytes;
}

// The windows that end at the trip sample were scored by its arrival; no
// later sample arrives, so the armed range ends there.
void TripCondition::disarm() {
  armed_ = false;
}

RangeValue TripCondition::robustness() const {
  return tree_.value(range_);
}

bool TripCondition::trips() const {
  const RangeValue v = robustness();
  return v.scored && past_pickup(direction_, v.rho);
}

bool TripCondition::tie() const {
  const RangeValue v = robustness();
  return v.scored && v.rho == 0.0;
}

}  // namespace dommel::stl
