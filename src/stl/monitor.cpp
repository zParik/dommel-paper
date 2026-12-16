#include "stl/monitor.hpp"

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/result.hpp"
#include "dommel/stl/params.hpp"

#include "emt/grid_time.hpp"
#include "protection/angle_trend.hpp"
#include "protection/transducer.hpp"
#include "stl/clearance.hpp"
#include "stl/operators.hpp"
#include "stl/specification.hpp"
#include "util/elementary.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::stl {

namespace {

constexpr std::size_t kDoubleBytes = sizeof(double);

using detail::refuse;

/// The list `given` names, or every name of `all` (the default).
std::vector<std::string> names_or_all(const std::optional<std::vector<std::string>>& given,
                                      std::span<const std::string> all) {
  return given ? *given : std::vector<std::string>(all.begin(), all.end());
}

template <class T>
void push_unique(std::vector<T>& v, const T& x) {
  if (std::ranges::find(v, x) == v.end()) {
    v.push_back(x);
  }
}

/// A RoCoF that lists buses reads their f_bus, not a device's f_meas.
bool reads_bus_frequency(const Params& p) {
  return p.kind == Template::Rocof && !p.buses.empty();
}

bool reads_frequency_means(const Params& p) {
  return p.kind == Template::FrequencyBand ||
         (p.kind == Template::Rocof && !reads_bus_frequency(p));
}

bool reads_buses(const Params& p) {
  return p.kind == Template::Envelope ||
         (p.kind == Template::Damping && p.signal == DampingSignal::VtFund);
}

}  // namespace

std::string unit_of(const Params& p) {
  switch (p.kind) {
    case Template::FrequencyBand:
      return "Hz";
    case Template::Rocof:
      return "Hz/s";
    case Template::Envelope:
      return "pu";
    case Template::Damping:
      return p.signal == DampingSignal::VtFund ? "pu" : "Hz";
  }
  throw Error("stl::Monitor: template out of range");
}

namespace {

/// Merges sorted closed intervals that overlap or touch (a sample
/// is excluded once).
std::vector<Tree::Interval> merged(std::vector<Tree::Interval> v) {
  std::ranges::sort(v, {}, &Tree::Interval::lo);
  std::vector<Tree::Interval> out;
  for (const Tree::Interval& i : v) {
    if (!out.empty() && i.lo <= out.back().hi + 1) {
      out.back().hi = std::max(out.back().hi, i.hi);
    } else {
      out.push_back(i);
    }
  }
  return out;
}

/// Fault `f` on the grid `h_s` of a run whose last sample is `n_h`: its
/// onset and clearing samples, and whether it clears before n_h (a clearing
/// at infinity, or at or past n_h, does not).
ClearanceFault snap_fault(const Fault& f, double h_s, std::size_t n_h) {
  const bool finite = std::isfinite(f.t_off_s);
  const std::size_t k_c = finite ? emt::detail::snap_step(f.t_off_s, h_s) : 0;
  return {
      .k_on = emt::detail::snap_step(f.t_on_s, h_s), .k_c = k_c, .cleared = finite && k_c < n_h};
}

/// The sample `n_after` samples after `f`'s clearing, clamped to n_h; n_h
/// when `f` does not clear.
std::size_t exclusion_end(const ClearanceFault& f, std::size_t n_after, std::size_t n_h) {
  return f.cleared ? std::min(f.k_c + n_after, n_h) : n_h;
}

/// `given`, or the built-in table `def` when the record gives none.
template <class Table>
std::vector<double> or_default(const std::optional<std::vector<double>>& given, const Table& def) {
  return given.value_or(std::vector<double>(std::begin(def), std::end(def)));
}

}  // namespace

Needs needs(std::span<const Params> specs, std::span<const std::string> machines,
            std::span<const std::string> inverters) {
  Needs out;
  for (const Params& p : specs) {
    if (reads_frequency_means(p)) {
      for (const std::string& m : names_or_all(p.machines, machines)) {
        push_unique(out.frequency_means, m);
      }
      for (const std::string& i : names_or_all(p.inverters, inverters)) {
        push_unique(out.frequency_means, i);
      }
    }
    if (reads_buses(p)) {
      for (const int b : p.buses) {
        push_unique(out.buses, b);
      }
    }
    if (reads_bus_frequency(p)) {
      for (const int b : p.buses) {
        push_unique(out.bus_frequencies, b);
      }
    }
  }
  return out;
}

const BusSignals* find_bus(const RunContext& run, int bus) {
  const auto it = std::ranges::find(run.buses, bus, &BusSignals::bus);
  return it == run.buses.end() ? nullptr : &*it;
}

BusSignals& bus_signals(RunContext& run, int bus) {
  const auto it = std::ranges::find(run.buses, bus, &BusSignals::bus);
  if (it != run.buses.end()) {
    return *it;
  }
  return run.buses.emplace_back(BusSignals{.bus = bus});
}

void check_bus_frequency_probe(const RunContext& run, std::string_view probe, int bus) {
  const BusSignals* found = find_bus(run, bus);
  if (found == nullptr || found->frequency == nullptr) {
    throw NetlistError(std::format(
        "probe {}: no rocof record reads bus {}'s frequency. The transducer masks a phasor below "
        "{} pu and an increment of pi / 2 or more, and reports those counts only in such a "
        "record's notes, so the probe alone would record masked samples as numbers with no "
        "report; add a rocof record with buses = [{}] and "
        "resolution = \"native\"",
        probe, bus, protection::kBusFrequencyGuardPu, bus));
  }
}

std::vector<Tree::Interval> rocof_exclusions(std::span<const Fault> faults, double h_s,
                                             std::size_t n_h, std::size_t n_r, std::size_t n_f) {
  std::vector<Tree::Interval> out;
  for (const Fault& f : faults) {
    const ClearanceFault k = snap_fault(f, h_s, n_h);
    out.push_back({.lo = std::min(k.k_on, n_h), .hi = exclusion_end(k, n_r + n_f, n_h)});
  }
  return merged(std::move(out));
}

std::vector<Tree::Interval> bus_rocof_exclusions(std::span<const Fault> faults, double h_s,
                                                 std::size_t n_h, std::size_t n_after) {
  std::vector<Tree::Interval> out;
  for (const Fault& f : faults) {
    const ClearanceFault k = snap_fault(f, h_s, n_h);
    const std::size_t lo = k.k_on + 1;
    const std::size_t hi = exclusion_end(k, n_after - 1, n_h);
    if (lo <= hi) {
      out.push_back({.lo = lo, .hi = hi});
    }
  }
  return merged(std::move(out));
}

std::vector<double> attack_edges(std::span<const cyber::SnappedWindow> windows) {
  std::vector<double> out;
  for (const cyber::SnappedWindow& w : windows) {
    if (w.no_op) {
      continue;
    }
    out.push_back(static_cast<double>(w.k_on) * w.snap_s);
    out.push_back(static_cast<double>(w.k_off) * w.snap_s);
  }
  return out;
}

void set_common_grid(RunContext& run, std::span<const Params> specs, std::size_t n_steps,
                     double dt_s, double h_s, double t_end_s, double f0_hz) {
  protection::CommonGrid grid;
  try {
    grid = protection::common_grid(n_steps, dt_s, h_s, t_end_s, "the specifications");
  } catch (const NetlistError& e) {
    refuse(specs.front(), e.what());
  }
  run.f0_hz = f0_hz;
  run.h_s = h_s;
  run.stride = grid.stride;
  run.n_h = grid.n_h;
  run.common_h_s = h_s;
}

ResolutionSplit split_by_resolution(std::span<const Params> specs) {
  ResolutionSplit out;
  for (const Params& p : specs) {
    const bool native = p.resolution == Resolution::Native;
    (native ? out.native : out.common).push_back(p);
    out.native_at.push_back(native ? 1 : 0);
  }
  return out;
}

std::string bus_refusal(int bus, std::string_view why) {
  return std::format("bus {} cannot be measured ({})", bus, why);
}

void refuse_bus(std::span<const Params> specs, int bus, std::string_view why) {
  for (const Params& p : specs) {
    if ((reads_buses(p) || reads_bus_frequency(p)) &&
        std::ranges::find(p.buses, bus) != p.buses.end()) {
      refuse(p, bus_refusal(bus, why));
    }
  }
  throw Error(std::format("refuse_bus: no specification reads bus {}", bus));
}

void add_checked(std::vector<Params>& specs, Params p) {
  validate(p);
  const auto it = std::ranges::find(specs, p.name, &Params::name);
  if (it != specs.end()) {
    refuse(p, "a specification of this name is there already" +
                  (it->origin.empty() ? std::string() : " (" + it->origin + ")"));
  }
  specs.push_back(std::move(p));
}

// ---------------------------------------------------------------------------
// Building
// ---------------------------------------------------------------------------

std::size_t Monitor::add_signal(Signal s) {
  signals_.push_back(std::move(s));
  return signals_.size() - 1;
}

std::size_t Monitor::add_read(std::size_t spec, std::string label, const double* source,
                              const DeviceSignals* device, std::size_t window) {
  if (source == nullptr) {
    throw Error("stl::Monitor: signal " + label +
                " has no value to read (the engine did not register it before prepare())");
  }
  return add_signal({.kind = Kind::Read,
                     .spec = spec,
                     .label = std::move(label),
                     .device = device == nullptr ? std::string() : device->name,
                     .source = source,
                     .trip = device == nullptr ? nullptr : device->trip_step,
                     .lip_window = window});
}

std::size_t Monitor::snap_endpoint(Spec& s, std::string_view field, double t_s) const {
  const double h = run_.h_s;
  const std::size_t k = emt::detail::snap_step(t_s, h);
  if (emt::detail::is_off_grid(t_s, h)) {
    s.notes.push_back(std::format("{} = {:.15g} s off the common grid, snapped to {:.15g} s", field,
                                  t_s, emt::detail::grid_time(k, h)));
  }
  return k;
}

Monitor::Range Monitor::range_of(const Params& p, Spec& s) const {
  Range r{.first = 0, .last = run_.n_h};
  if (p.t_a_s) {
    r.first = snap_endpoint(s, "t_a_s", *p.t_a_s);
  }
  if (p.t_b_s) {
    r.last = snap_endpoint(s, "t_b_s", *p.t_b_s);
  }
  return r;
}

void Monitor::add_range(const Params& p, Spec& s, std::size_t root, Range r, std::string label,
                        std::vector<Tree::Interval> excluded) {
  const double h = run_.h_s;
  if (r.first > r.last) {
    refuse(p,
           std::format("{}: its range [{:.15g}, {:.15g}] s holds no instant after snapping", label,
                       emt::detail::grid_time(r.first, h), emt::detail::grid_time(r.last, h)));
  }
  const std::size_t index =
      tree_.add_range(Extremum::Min, root, r.first, r.last, std::move(excluded), label);
  const std::size_t horizon = tree_.horizon(index);
  if (horizon > run_.n_h) {
    refuse(p, std::format("{}: its horizon {:.15g} s (the last sample it reads) passes the run's "
                          "end t_end = {:.15g} s, so it would be scored on a partial window",
                          label, emt::detail::grid_time(horizon, h),
                          emt::detail::grid_time(run_.n_h, h)));
  }
  s.depth = std::max(s.depth, tree_.depth(index));
  s.ranges.push_back(index);
}

std::vector<Monitor::Device> Monitor::devices_of(const Params& p) const {
  std::vector<Device> out;
  const auto pick = [&](const std::optional<std::vector<std::string>>& given,
                        const std::vector<DeviceSignals>& all, bool machine) {
    if (!given) {
      for (const DeviceSignals& d : all) {
        out.push_back({.signals = &d, .machine = machine});
      }
      return;
    }
    for (const std::string& name : *given) {
      const auto it = std::ranges::find(all, name, &DeviceSignals::name);
      if (it == all.end()) {
        refuse(p, std::format("no {} '{}' in the run", machine ? "machine" : "inverter", name));
      }
      out.push_back({.signals = &*it, .machine = machine});
    }
  };
  pick(p.machines, run_.machines, true);
  // The speed_coi damping instance defaults to the synchronous machines
  // only: an inverter's freq is no rotor speed (the PLL's at EMT, the
  // filtered angle derivative at RMS), and
  // its fast transients make the instance's sampling-bound estimate
  // useless. A
  // record that names inverters still scores them.
  const bool coi = p.kind == Template::Damping && p.signal == DampingSignal::SpeedCoi;
  if (p.inverters || !coi) {
    pick(p.inverters, run_.inverters, false);
  }
  if (out.empty()) {
    refuse(p, "names no machine or inverter, and the run has none to default to");
  }
  return out;
}

/// A record that names a device's terminal
/// bus (the bus of "<bus>_<id>") is accepted and the summary says so.
void Monitor::note_terminal_bus(Spec& s, int bus) const {
  const std::string prefix = std::to_string(bus) + "_";
  for (const auto* all : {&run_.machines, &run_.inverters}) {
    for (const DeviceSignals& d : *all) {
      if (d.name.starts_with(prefix)) {
        s.notes.push_back(std::format(
            "bus {} is the terminal bus of {}; the standards measure at the high side of its "
            "step-up transformer where it has one",
            bus, d.name));
      }
    }
  }
}

const BusSignals& Monitor::bus_of(const Params& p, int bus) const {
  const BusSignals* found = find_bus(run_, bus);
  if (found == nullptr) {
    refuse(p, std::format("bus {} was not registered with the run's voltage transducers", bus));
  }
  return *found;
}

void Monitor::build_frequency_band(const Params& p, Spec& s, Range r) {
  const std::size_t spec = specs_.size();
  for (const Device& dev : devices_of(p)) {
    const DeviceSignals* d = dev.signals;
    const std::string label = "f_meas(" + d->name + ")";
    const std::size_t x = add_read(spec, label, d->f_meas, d, frequency_window());
    s.predicate_signals.push_back(x);
    const std::array<std::size_t, 2> both = {
        tree_.add_predicate(x, Side::AtLeast, p.f_lo_hz.value_or(kFLoHz)),
        tree_.add_predicate(x, Side::AtMost, p.f_hi_hz.value_or(kFHiHz))};
    add_range(p, s, tree_.add_and(both), r, label);
  }
}

std::vector<Tree::Interval> Monitor::fault_exclusions(const Params& p) const {
  return rocof_exclusions(p.faults, run_.h_s, run_.n_h,
                          duration_samples(p.t_r_s.value_or(kTrS), run_.h_s), frequency_window());
}

/// The RoCoF quotient of frequency signal `f` with |r|
/// <= R on range `r` less `excluded`: its window reads f's window and n_r
/// samples more, so L_hat's left-out window after an event is f's plus n_r,
/// plus `extra_lip` (a bus record's n_x - 1). Returns the
/// quotient's signal.
std::size_t Monitor::add_quotient(const Params& p, Spec& s, Range r, std::size_t f,
                                  std::string label, std::size_t n_r,
                                  const std::vector<Tree::Interval>& excluded,
                                  std::size_t extra_lip) {
  const double limit = p.rocof_max_hz_per_s.value_or(kRocofMaxHzPerS);
  const std::size_t x = add_signal({.kind = Kind::Rocof,
                                    .spec = specs_.size(),
                                    .label = label,
                                    .from = f,
                                    .lip_window = signals_.at(f).lip_window + n_r + extra_lip,
                                    .window = n_r,
                                    .storage = quotients_.size()});
  quotients_.emplace_back();
  s.ring_bytes += RocofQuotient::bytes(n_r);
  s.predicate_signals.push_back(x);
  // |r| <= R as r <= R and r >= -R.
  const std::array<std::size_t, 2> both = {tree_.add_predicate(x, Side::AtMost, limit),
                                           tree_.add_predicate(x, Side::AtLeast, -limit)};
  add_range(p, s, tree_.add_and(both), r, std::move(label), excluded);
  return x;
}

void Monitor::build_rocof(const Params& p, Spec& s, Range r) {
  const std::size_t n_r = duration_samples(p.t_r_s.value_or(kTrS), run_.h_s);
  if (reads_bus_frequency(p)) {
    build_bus_rocof(p, s, r, n_r);
    return;
  }
  const std::size_t spec = specs_.size();
  const std::vector<Tree::Interval> excluded = fault_exclusions(p);
  for (const Device& dev : devices_of(p)) {
    const DeviceSignals* d = dev.signals;
    const std::size_t f =
        add_read(spec, "f_meas(" + d->name + ")", d->f_meas, d, frequency_window());
    add_quotient(p, s, r, f, "rocof(" + d->name + ")", n_r, excluded);
  }
}

namespace {

/// The samples of the monitor's grid per H = T_c / 4, T_x's unit at every run
/// class: N_c / 4, refused for record `p` when N_c is not
/// a multiple of 4, since H then falls between samples.
std::size_t samples_per_h(const Params& p, std::size_t n_c) {
  if (n_c % kClearanceUnitsPerCycle != 0) {
    refuse(p, std::format("the clearance's unit H = T_c / {} is no whole number of samples: the "
                          "monitor's step gives N_c = {} samples per cycle, not a multiple of {}",
                          kClearanceUnitsPerCycle, n_c, kClearanceUnitsPerCycle));
  }
  return n_c / kClearanceUnitsPerCycle;
}

/// The refusal of fault `f` of bus-rocof record `p` with a time off the grid of
/// H, `per_h` samples of the step `h_s`:
/// its exclusion would start or end off a sample of a compared grid, which the
/// first scored instant needs.
void check_fault_on_grid(const Params& p, const Fault& f, double h_s, std::size_t per_h) {
  const auto off = [&](double t) {
    return std::isfinite(t) &&
           (emt::detail::is_off_grid(t, h_s) || emt::detail::snap_step(t, h_s) % per_h != 0);
  };
  if (off(f.t_on_s) || off(f.t_off_s)) {
    refuse(p, std::format("the fault at [{:.15g}, {:.15g}] s has its {} off the grid of H = T_c / "
                          "{} = {:.15g} s; a bus-rocof record's exclusion starts and ends on "
                          "samples of every compared grid",
                          f.t_on_s, f.t_off_s, off(f.t_on_s) ? "onset" : "clearing",
                          kClearanceUnitsPerCycle, emt::detail::grid_time(per_h, h_s)));
  }
}

/// The refusal's text for fault `a`'s search span (lo, hi] meeting fault
/// `b`'s own span (b_on - n_W, b_end], all in samples of `c`'s grid.
std::string span_overlap(const Fault& a, const Fault& b, const ClearanceSetup& c, std::size_t lo,
                         std::size_t hi, std::size_t b_on, std::size_t b_end) {
  const double s = c.step_s;
  return std::format(
      "the fault at [{:.15g}, {:.15g}] s has its search span ({:.15g}, {:.15g}] s, which meets the "
      "span ({:.15g}, {:.15g}] s of the fault at [{:.15g}, {:.15g}] s, whose criterion reads that "
      "fault's own input (from W before its onset to the end of its search span, or to the run's "
      "end when it does not clear): the clearance criterion is derived for a search span that "
      "reads one clearing",
      a.t_on_s, a.t_off_s, emt::detail::grid_time(lo, s), emt::detail::grid_time(hi, s),
      emt::detail::grid_time(b_on, s) - emt::detail::grid_time(c.n_w, s),
      emt::detail::grid_time(b_end, s), b.t_on_s, b.t_off_s);
}

/// Refuses bus-rocof record `p` when a cleared fault's search span
/// (k_c + N_c, k_c + N_c + n_f] meets another fault's own span (k_on - n_W,
/// k_c + N_c + n_f], to the run's last sample `n_h` when that fault does not
/// clear: a tau_last set by another fault's input is not the clearance the
/// criterion measures.
void check_one_fault_per_span(const Params& p, const ClearanceSetup& c, std::size_t n_h) {
  for (std::size_t i = 0; i < c.faults.size(); ++i) {
    const ClearanceFault& a = c.faults.at(i);
    const std::size_t lo = a.k_c + c.n_c;
    const std::size_t hi = lo + c.n_f;
    for (std::size_t j = 0; j < c.faults.size(); ++j) {
      const ClearanceFault& b = c.faults.at(j);
      const std::size_t end = b.cleared ? b.k_c + c.n_c + c.n_f : n_h;
      // (lo, hi] meets (b.k_on - n_W, end], n_W moved across to stay unsigned.
      if (a.cleared && j != i && lo < end && b.k_on < hi + c.n_w) {
        refuse(p, span_overlap(p.faults.at(i), p.faults.at(j), c, lo, hi, b.k_on, end));
      }
    }
  }
}

}  // namespace

// T_x = clearance_s, a positive multiple of H = T_c / 4 at
// most T_f, on faults whose onset and clearing lie on the grid of H; H is
// N_c / 4 samples of the monitor's grid at every run class, the late nodes'
// stride the run's common grid.
Monitor::ClearanceSteps Monitor::clearance_steps(const Params& p) const {
  const double h_common = run_.common_h_s;
  if (!(h_common > 0.0)) {
    throw Error(
        std::format("stl::Monitor: specification '{}': the run gave no common step H "
                    "(RunContext::common_h_s), which a rocof record on buses needs",
                    p.name));
  }
  const std::size_t stride = protection::common_stride(run_.h_s, h_common, "the specifications");
  if (!p.clearance_s) {
    refuse(p,
           "a rocof record that lists 'buses' needs 'clearance_s', the clearance's end T_x "
           "after each clearing; it has no "
           "default: it is measured per case by the clearance criterion");
  }
  const std::size_t per_h = samples_per_h(p, whole_cycle());
  const double h_s = emt::detail::grid_time(per_h, run_.h_s);
  const std::optional<ClearanceUnits> x = clearance_units(*p.clearance_s, run_.h_s, per_h);
  if (!x) {
    refuse(p, std::format("'clearance_s' = {:.15g} s is not a positive multiple of H = T_c / {} = "
                          "{:.15g} s",
                          *p.clearance_s, kClearanceUnitsPerCycle, h_s));
  }
  if (x->units > kMaxClearanceUnits) {
    refuse(p, std::format("'clearance_s' = {:.15g} s = {} H is above the cap T_x,max = T_f = {} "
                          "H: an exclusion longer than one frequency window removes "
                          "post-clearing response the standard scores, so a case that needs "
                          "more goes to the user",
                          *p.clearance_s, x->units, kMaxClearanceUnits));
  }
  for (const Fault& f : p.faults) {
    check_fault_on_grid(p, f, run_.h_s, per_h);
  }
  return {.n_x = x->n_x, .stride = stride, .per_h = per_h};
}

ClearanceSetup Monitor::clearance_setup(const Params& p, Range r, std::size_t n_r,
                                        const ClearanceSteps& c,
                                        std::vector<Tree::Interval> excluded) const {
  const double h = run_.h_s;
  ClearanceSetup out{.f0_hz = run_.f0_hz,
                     .step_s = h,
                     .n_c = whole_cycle(),
                     .n_f = frequency_window(),
                     .n_r = n_r,
                     .n_w = protection::trend_window(whole_cycle()),
                     .stride = c.stride,
                     .samples_per_h = c.per_h,
                     .first = r.first,
                     .last = r.last,
                     .excluded = std::move(excluded),
                     .faults = {},
                     .attack_edges = {}};
  for (const Fault& f : p.faults) {
    out.faults.push_back(snap_fault(f, h, run_.n_h));
  }
  for (const double e : run_.attack_edges_s) {
    const std::size_t k = emt::detail::snap_step(e, h);
    if (k <= run_.n_h) {
      out.attack_edges.push_back(k);
    }
  }
  return out;
}

// The RoCoF of each listed bus's f_bus,
// which reads the input samples over n_f + N' intervals; the
// exclusion is (t_on, t_*), t_* = t_c + T_x + T_c + T_f + T_r;
// L_hat's left-out window
// is n_x - 1 longer than the response
// window's; the clearance criterion runs
// beside each quotient.
void Monitor::build_bus_rocof(const Params& p, Spec& s, Range r, std::size_t n_r) {
  const std::size_t spec = specs_.size();
  const std::size_t window = whole_cycle() + frequency_window();
  const ClearanceSteps c = clearance_steps(p);
  const std::size_t n_after = c.n_x + window + n_r;
  const std::vector<Tree::Interval> excluded =
      bus_rocof_exclusions(p.faults, run_.h_s, run_.n_h, n_after);
  const ClearanceSetup setup = clearance_setup(p, r, n_r, c, excluded);
  check_one_fault_per_span(p, setup, run_.n_h);
  for (const int bus : p.buses) {
    const BusSignals& b = bus_of(p, bus);
    if (b.frequency == nullptr) {
      throw Error(
          std::format("stl::Monitor: f_bus({}) has no value to read (the engine did not "
                      "register the bus's frequency before prepare())",
                      bus));
    }
    note_terminal_bus(s, bus);
    const std::string label = std::format("f_bus({})", bus);
    const std::size_t f = add_read(spec, label, &b.frequency->f_hz, nullptr, window);
    signals_.at(f).frequency = b.frequency;
    const std::size_t x =
        add_quotient(p, s, r, f, "rocof(" + label + ")", n_r, excluded, c.n_x - 1);
    signals_.at(x).clearance = clearance_setups_.size();
    clearance_setups_.push_back(setup);
    s.ring_bytes += Clearance::bytes(clearance_setups_.back().n_w, frequency_window(), n_r);
  }
  s.notes.push_back(std::format(
      "rocof reads the bus-frequency transducer f_bus (the one-cycle positive-sequence phasor's "
      "angle increments summed over six cycles): each "
      "fault's exclusion is (t_on, t_*), t_* = t_c + T_x + T_c + T_f + T_r = t_c + {:.15g} s "
      "with T_x = clearance_s = {:.15g} s,; t_on and t_* are scored",
      emt::detail::grid_time(n_after, run_.h_s), *p.clearance_s));
}

void Monitor::build_envelope(const Params& p, Spec& s, Range r) {
  const std::size_t spec = specs_.size();
  const std::vector<double> under_pu = or_default(p.under_pu, kUnderPu);
  const std::vector<double> under_s = or_default(p.under_s, kUnderS);
  const std::vector<double> over_pu = or_default(p.over_pu, kOverPu);
  const std::vector<double> over_s = or_default(p.over_s, kOverS);
  for (const int bus : p.buses) {
    const BusSignals& b = bus_of(p, bus);
    note_terminal_bus(s, bus);
    const std::size_t lo =
        add_read(spec, std::format("vt_fund_min({})", bus), b.min, nullptr, n_read_);
    const std::size_t hi =
        add_read(spec, std::format("vt_fund_max({})", bus), b.max, nullptr, n_read_);
    signals_.at(lo).rule = TraceRule::EnvelopeMin;
    signals_.at(lo).bus = bus;
    signals_.at(hi).rule = TraceRule::EnvelopeMax;
    signals_.at(hi).bus = bus;
    s.predicate_signals.push_back(lo);
    s.predicate_signals.push_back(hi);
    // Band i: never n_i + 1 consecutive samples past V_i, G[t_a, t_b - n_i H]
    // F[0, n_i H] of v_min - V_i (or V_k - v_max).
    const auto band = [&](std::size_t x, Side side, double v_pu, double t_s, char sense) {
      const std::size_t n = duration_samples(t_s, run_.h_s);
      s.snap_slack_s = std::max(s.snap_slack_s, emt::detail::grid_time(n, run_.h_s) - t_s);
      const std::string label =
          std::format("vt_fund_{}({}) {} {} pu for {} s", side == Side::AtLeast ? "min" : "max",
                      bus, sense, v_pu, t_s);
      if (r.last < n) {
        refuse(p, std::format("{}: its window of {} samples does not fit the range", label, n + 1));
      }
      const std::size_t root =
          tree_.add_temporal(Extremum::Max, 0, n, tree_.add_predicate(x, side, v_pu));
      add_range(p, s, root, {.first = r.first, .last = r.last - n}, label);
    };
    for (std::size_t i = 0; i < under_pu.size(); ++i) {
      band(lo, Side::AtLeast, under_pu.at(i), under_s.at(i), '<');
    }
    for (std::size_t i = 0; i < over_pu.size(); ++i) {
      band(hi, Side::AtMost, over_pu.at(i), over_s.at(i), '>');
    }
  }
}

std::size_t Monitor::clearing_instant(const Params& p) const {
  const double h = run_.h_s;
  if (p.t_ref_s) {
    return emt::detail::snap_step(*p.t_ref_s, h);
  }
  if (p.faults.empty()) {
    refuse(p, "a damping record needs t_c: the run has no fault, so give 't_ref_s'");
  }
  std::size_t j_c = 0;
  for (const Fault& f : p.faults) {
    if (!std::isfinite(f.t_off_s) || emt::detail::snap_step(f.t_off_s, h) >= run_.n_h) {
      refuse(p, std::format("the fault at {:.15g} s is not cleared before t_end, so the damping "
                            "template has no clearing time: give 't_ref_s'",
                            f.t_on_s));
    }
    j_c = std::max(j_c, emt::detail::snap_step(f.t_off_s, h));
  }
  return j_c;
}

std::size_t Monitor::reference_instant(const Params& p, Spec& s, bool speed,
                                       std::size_t n_w) const {
  // A_0 reads no transducer output that
  // depends on a sample at or before t_ref, whose row holds the pre-event
  // value (the left-limit rule); a transducer of n_sig samples reads j -
  // n_sig .. j, so A_0's window is (t_ref + n_sig H, t_ref + (n_sig + 1) H +
  // T_w]: n_sig = 0 for the raw speed and freq, N' for vt_fund.
  const double h = run_.h_s;
  const std::size_t n_sig = speed ? 0 : n_read_;
  const std::size_t j_ref = clearing_instant(p);
  const std::size_t j0 = j_ref + n_sig + 1 + n_w;
  s.notes.push_back(std::format(
      "A_0 read at t = {:.15g} s over ({:.15g}, {:.15g}] s: t_ref = {:.15g} s, offset (n_sig + 1) "
      "H = {:.15g} s with n_sig = {} samples ({}), then T_w",
      emt::detail::grid_time(j0, h), emt::detail::grid_time(j_ref + n_sig, h),
      emt::detail::grid_time(j0, h), emt::detail::grid_time(j_ref, h),
      emt::detail::grid_time(n_sig + 1, h), n_sig,
      speed ? "the raw speed and freq" : "the window of vt_fund"));
  return j0;
}

void Monitor::build_damping(const Params& p, Spec& s, Range r) {
  const std::size_t spec = specs_.size();
  s.damping = damping_constants(p.zeta_min.value_or(kZetaMin), p.f_m_hz.value_or(kFmHz));
  const std::size_t n_w = duration_samples(p.t_w_s.value_or(kTwS), run_.h_s);
  const bool speed = p.signal == DampingSignal::SpeedCoi;
  const std::size_t j0 = reference_instant(p, s, speed, n_w);
  const Range range{.first = std::max(r.first, j0), .last = r.last};
  const double eps = speed ? p.eps_hz.value_or(kEpsHz) : p.eps_pu.value_or(kEpsPu);
  // One table e^{-sigma_min m H} per specification, shared
  // by its signals, which have one j0 and one range.
  const std::size_t table = range.last >= j0 ? range.last - j0 + 1 : 0;
  const std::size_t table_index = tables_.size();
  tables_.emplace_back();
  s.ring_bytes += table * kDoubleBytes;
  for (const auto& [label, x] : damping_signals(p, s, spec, speed)) {
    s.damping_x.push_back(x);
    signals_.at(x).lip_from = j0 - n_w;  // x's slope over the samples A reads
    const std::size_t y = add_signal({.kind = Kind::DampingMargin,
                                      .spec = spec,
                                      .label = "q - A of " + label,
                                      .from = x,
                                      .sigma_per_s = s.damping.sigma_per_s,
                                      .window = n_w,
                                      .storage = queues_.size(),
                                      .j0 = j0,
                                      .kappa = s.damping.kappa,
                                      .eps_x = eps,
                                      .table = table_index});
    queues_.emplace_back();
    queues_.emplace_back();
    signals_.at(y).table_length = table;
    signals_.at(y).lip_window = signals_.at(x).lip_window;
    s.ring_bytes += 2 * (n_w + 1) * ExtremumQueue::kEntryBytes;
    s.predicate_signals.push_back(y);
    add_range(p, s, tree_.add_predicate(y, Side::AtLeast, 0.0), range, label);
  }
}

/// The x signals of damping record `p` (specification `spec`), each with
/// its label: per device its deviation from the centre of inertia (speed_coi,
/// which marks the centre of inertia needed), or per bus its vt_fund.
std::vector<std::pair<std::string, std::size_t>> Monitor::damping_signals(const Params& p, Spec& s,
                                                                          std::size_t spec,
                                                                          bool speed) {
  std::vector<std::pair<std::string, std::size_t>> xs;
  if (!speed) {
    for (const int bus : p.buses) {
      const std::string label = std::format("vt_fund({})", bus);
      note_terminal_bus(s, bus);
      xs.emplace_back(label, add_read(spec, label, bus_of(p, bus).fund, nullptr, n_read_));
    }
    return xs;
  }
  if (!coi_.needed) {
    coi_.spec = spec;
  }
  coi_.needed = true;
  for (const Device& dev : devices_of(p)) {
    const DeviceSignals* d = dev.signals;
    const std::size_t raw =
        add_read(spec, (dev.machine ? "speed(" : "freq(") + d->name + ")", d->raw, d, 0);
    const std::string label = d->name + " - coi";
    xs.emplace_back(label, add_signal({.kind = Kind::CoiDeviation,
                                       .spec = spec,
                                       .label = label,
                                       .from = raw,
                                       .f0_hz = run_.f0_hz}));
  }
  return xs;
}

void Monitor::build_spec(const Params& p) {
  validate(p);
  Spec s;
  s.name = p.name;
  s.origin = p.origin;
  s.kind = p.kind;
  s.unit = unit_of(p);
  const Range r = range_of(p, s);
  for (const Fault& f : p.faults) {
    for (const double t : {f.t_on_s, f.t_off_s}) {
      if (std::isfinite(t) && emt::detail::snap_step(t, run_.h_s) <= run_.n_h) {
        s.events.push_back(emt::detail::snap_step(t, run_.h_s));
      }
    }
  }
  const std::size_t entries = tree_.queue_entries();
  const std::size_t sample_rings = tree_.sample_ring_bytes();
  switch (p.kind) {
    case Template::FrequencyBand:
      build_frequency_band(p, s, r);
      break;
    case Template::Rocof:
      build_rocof(p, s, r);
      break;
    case Template::Envelope:
      build_envelope(p, s, r);
      break;
    case Template::Damping:
      build_damping(p, s, r);
      break;
  }
  s.queue_entries = tree_.queue_entries() - entries;
  s.ring_bytes += tree_.sample_ring_bytes() - sample_rings;
  specs_.push_back(std::move(s));
}

std::size_t Monitor::bytes(std::size_t s) const {
  const Spec& spec = specs_.at(s);
  return (spec.queue_entries * ExtremumQueue::kEntryBytes) + spec.ring_bytes;
}

std::size_t Monitor::bytes() const {
  std::size_t total = 0;
  for (std::size_t s = 0; s < specs_.size(); ++s) {
    total += bytes(s);
  }
  return total;
}

std::size_t Monitor::largest_spec() const {
  std::size_t largest = 0;
  std::size_t largest_bytes = specs_.empty() ? 0 : bytes(0);
  for (std::size_t s = 1; s < specs_.size(); ++s) {
    const std::size_t b = bytes(s);
    if (b > largest_bytes) {
      largest = s;
      largest_bytes = b;
    }
  }
  return largest;
}

void Monitor::refuse_at(const Spec& s, const std::string& message) {
  Params at;
  at.name = s.name;
  at.origin = s.origin;
  refuse(at, message);
}

/// The refusal of `total` bytes, at this monitor's largest specification.
void Monitor::refuse_bytes(std::size_t total) const {
  const std::size_t largest = largest_spec();
  const Spec& big = specs_.at(largest);
  refuse_at(big, std::format("the monitors' queues, delay lines and tables need {} B, above "
                             "kMaxMonitorBytes = {} B"
                             "; the largest contributor is this specification, {} B: {} "
                             "queue entries of {} B and {} B of delay lines and tables",
                             total, kMaxMonitorBytes, bytes(largest), big.queue_entries,
                             ExtremumQueue::kEntryBytes, big.ring_bytes));
}

void Monitor::check_total_bytes(const Monitor& a, const Monitor& b) {
  const std::size_t total = a.bytes() + b.bytes();
  if (total <= kMaxMonitorBytes) {
    return;
  }
  const bool in_a =
      b.empty() || (!a.empty() && a.bytes(a.largest_spec()) >= b.bytes(b.largest_spec()));
  (in_a ? a : b).refuse_bytes(total);
}

void Monitor::allocate() {
  tree_.reset();
  clearances_.assign(clearance_setups_.size(), Clearance{});
  for (std::size_t i = 0; i < clearances_.size(); ++i) {
    clearances_.at(i).reset(clearance_setups_.at(i));
  }
  value_.assign(signals_.size(), 0.0);
  present_.assign(signals_.size(), 0);
  if (trace_.on()) {
    trace_.allocate();
  }
  for (Signal& s : signals_) {
    s.have_last = false;
    s.l_hat = 0.0;
    s.lip_excluded = 0;
    s.a0 = 0.0;
    s.kappa_a0 = 0.0;
    s.masked = 0;
    if (s.kind == Kind::Rocof) {
      quotients_.at(s.storage).reset(s.window, run_.h_s);
    } else if (s.kind == Kind::DampingMargin) {
      // A_i over the samples j - n_w .. j: two sliding-window extremum queues
      // of n_w + 1 entries each (two rings, so no
      // schedule between the two updates matters).
      queues_.at(s.storage).reset(Extremum::Max, s.window + 1);
      queues_.at(s.storage + 1).reset(Extremum::Min, s.window + 1);
      // e^{-sigma_min m H}, m = 0 .. the range's last instant - j0, with
      // libm's exp here and nowhere on the step path.
      std::vector<double>& table = tables_.at(s.table);
      if (table.size() != s.table_length) {
        table.assign(s.table_length, 0.0);
        for (std::size_t m = 0; m < s.table_length; ++m) {
          table.at(m) = util::exponential(-s.sigma_per_s * emt::detail::grid_time(m, run_.h_s));
        }
      }
    }
  }
}

std::size_t Monitor::whole_cycle() const {
  if (!whole_cycle_) {
    whole_cycle_ = protection::samples_per_cycle(run_.f0_hz, run_.h_s, "the specifications");
  }
  return *whole_cycle_;
}

std::size_t Monitor::frequency_window() const {
  return protection::kFrequencyWindowCycles * whole_cycle();
}

std::size_t Monitor::vt_read_window() const {
  const std::size_t m = run_.stride;
  const protection::CycleWindow w =
      protection::cycle_window(run_.f0_hz, run_.h_s / static_cast<double>(m), "the specifications");
  return (w.read_steps + m - 1) / m;
}

void Monitor::prepare(std::span<const Params> specs, RunContext run) {
  build(specs, std::move(run));
  allocate();
}

void Monitor::build(std::span<const Params> specs, RunContext run) {
  run_ = std::move(run);
  whole_cycle_.reset();
  specs_.clear();
  signals_.clear();
  quotients_.clear();
  queues_.clear();
  tables_.clear();
  clearance_setups_.clear();
  clearances_.clear();
  coi_ = Coi{};
  tree_ = Tree{};
  n_read_ = vt_read_window();
  for (const Params& p : specs) {
    build_spec(p);
  }
  if (bytes() > kMaxMonitorBytes) {
    refuse_bytes(bytes());
  }
  if (coi_.needed) {
    for (const DeviceSignals& m : run_.machines) {
      coi_.speed.push_back(
          add_read(coi_.spec, "speed(" + m.name + ") (centre of inertia)", m.raw, &m, 0));
      coi_.inertia.push_back(m.inertia_pu);
    }
    coi_.weight.assign(coi_.speed.size(), 0.0);
  }
  trace_ = trace_stride_ == 0 ? FidelityTrace{} : FidelityTrace(trace_layout());
}

// ---------------------------------------------------------------------------
// Sampling
// ---------------------------------------------------------------------------

// Per-sample code below indexes with operator[]: every index was fixed by
// prepare().
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void Monitor::read_signal(Signal& s, std::size_t i, std::size_t n, std::size_t j) {
  // A tripped device's signals are masked from the first sample after
  // its trip step; a masked sample is not read.
  if (s.trip != nullptr && *s.trip < n) {
    present_[i] = 0;
    return;
  }
  // The bus-frequency transducer's own mask.
  if (s.frequency != nullptr && s.frequency->present == 0) {
    ++s.masked;
    present_[i] = 0;
    return;
  }
  const double x = *s.source;
  if (!std::isfinite(x)) {
    throw SolverError(std::format(
        "specification '{}': signal {} is {} at t = {:.15g} s; nothing scores a non-finite "
        "sample",
        specs_.at(s.spec).name, s.label, x, emt::detail::grid_time(j, run_.h_s)));
  }
  value_[i] = x;
  present_[i] = 1;
}

// w_COI = sum_k (M_k / sum M) w_k over the machines in service, in machine
// order; the weights are formed again only when that set changes (a trip
// leaves it from the sample after the trip).
void Monitor::update_coi() {
  std::size_t count = 0;
  for (const std::size_t i : coi_.speed) {
    count += present_[i];
  }
  if (count != coi_.in_service) {
    coi_.in_service = count;
    double total = 0.0;
    for (std::size_t m = 0; m < coi_.speed.size(); ++m) {
      total += present_[coi_.speed[m]] != 0 ? coi_.inertia[m] : 0.0;
    }
    for (std::size_t m = 0; m < coi_.speed.size(); ++m) {
      coi_.weight[m] = present_[coi_.speed[m]] != 0 ? coi_.inertia[m] / total : 0.0;
    }
  }
  double w = 0.0;
  for (std::size_t m = 0; m < coi_.speed.size(); ++m) {
    if (present_[coi_.speed[m]] != 0) {
      w += coi_.weight[m] * value_[coi_.speed[m]];
    }
  }
  coi_.present = count != 0;
  coi_.value = w;
}

// The RoCoF quotient on its operand f. A
// masked f (a tripped device's, for good; a
// bus frequency's, for a while) is skipped, and the quotient forms r
// only once its window [j - n_r, j] holds no masked f again (RocofQuotient's
// gap rule), so nothing is interpolated.
void Monitor::derive_rocof(Signal& s, std::size_t i, std::size_t j) {
  RocofQuotient& quotient = quotients_[s.storage];
  std::optional<double> r;
  if (present_[s.from] != 0) {
    r = quotient.sample(j, value_[s.from]);
  } else {
    quotient.skip();
  }
  if (!r) {
    s.masked += signals_[s.from].frequency != nullptr ? std::size_t{1} : std::size_t{0};
    return;
  }
  value_[i] = *r;
  present_[i] = 1;
}

void Monitor::derive_signal(Signal& s, std::size_t i, std::size_t j) {
  present_[i] = 0;
  if (s.kind == Kind::Rocof) {
    derive_rocof(s, i, j);
    return;
  }
  if (present_[s.from] == 0) {
    return;  // a derived signal of a tripped device stops at its trip
  }
  const double x = value_[s.from];
  switch (s.kind) {
    case Kind::Read:
    case Kind::Rocof:
      return;
    case Kind::CoiDeviation:
      if (coi_.present) {
        value_[i] = s.f0_hz * (x - coi_.value);
        present_[i] = 1;
      }
      return;
    case Kind::DampingMargin: {
      // A over the last n_w + 1 samples; q from A at j0 on.
      ExtremumQueue& hi = queues_[s.storage];
      ExtremumQueue& lo = queues_[s.storage + 1];
      hi.advance(j, x);
      lo.advance(j, x);
      const double a = hi.front() - lo.front();
      if (j < s.j0) {
        return;
      }
      if (j == s.j0) {
        s.a0 = a;
        s.kappa_a0 = s.kappa * a;
      }
      value_[i] = ((s.kappa_a0 * tables_[s.table][j - s.j0]) + s.eps_x) - a;
      present_[i] = 1;
      return;
    }
  }
}

// The difference ending at sample j is
// left out of L_hat when an event step k of the record lies with k + 1 <= j
// <= k + lip_window + 1, the differences whose transducer windows hold both
// sides of the step.
bool Monitor::near_event(const Signal& s, std::size_t j) const {
  for (const std::size_t k : specs_[s.spec].events) {
    if (j >= k + 1 && j <= k + s.lip_window + 1) {
      return true;
    }
  }
  return false;
}

void Monitor::update_lipschitz(Signal& s, std::size_t i, std::size_t j) {
  if (present_[i] == 0) {
    s.have_last = false;
    return;
  }
  if (s.have_last && j > s.lip_from) {
    if (near_event(s, j)) {
      ++s.lip_excluded;
    } else {
      s.l_hat = std::max(s.l_hat, std::abs(value_[i] - s.last) / run_.h_s);
    }
  }
  s.last = value_[i];
  s.have_last = true;
}

void Monitor::sample(std::size_t j) {
  const std::size_t n = j * run_.stride;
  for (std::size_t i = 0; i < signals_.size(); ++i) {
    if (signals_[i].kind == Kind::Read) {
      read_signal(signals_[i], i, n, j);
    }
  }
  if (coi_.needed) {
    update_coi();
  }
  for (std::size_t i = 0; i < signals_.size(); ++i) {
    if (signals_[i].kind != Kind::Read) {
      derive_signal(signals_[i], i, j);
    }
    update_lipschitz(signals_[i], i, j);
    if (signals_[i].clearance != kNone) {
      const protection::BusFrequencyOutput& o = *signals_[signals_[i].from].frequency;
      clearances_[signals_[i].clearance].sample(j, o.d_psi_rad, o.d_psi_formed != 0,
                                                present_[i] != 0);
    }
  }
  tree_.step(j, {.value = value_, .present = present_});
  if (trace_.on()) {
    trace_.sample(j, value_, present_);
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

// ---------------------------------------------------------------------------
// Scores
// ---------------------------------------------------------------------------

// The summary reports the trip of each device whose signals a
// specification reads, since its masks start there.
void Monitor::add_trip_notes(std::size_t spec, SpecificationScore& out) const {
  std::vector<std::string> seen;
  for (const Signal& sig : signals_) {
    if (sig.spec != spec || sig.trip == nullptr || sig.device.empty() ||
        std::ranges::find(seen, sig.device) != seen.end()) {
      continue;
    }
    const std::size_t k = *sig.trip;
    if (k == kNoTrip || k >= run_.n_h * run_.stride) {
      continue;
    }
    seen.push_back(sig.device);
    const std::size_t first = (k / run_.stride) + 1;
    out.notes.push_back(std::format(
        "{} tripped at step {} of the run (t = {:.15g} s): its signals are masked from the "
        "common instant {} (t = {:.15g} s) on",
        sig.device, k, run_.h_s * static_cast<double>(k) / static_cast<double>(run_.stride), first,
        emt::detail::grid_time(first, run_.h_s)));
  }
}

// Per bus frequency a specification's RoCoF reads, what its
// transducer masked over the run and what that left out, when anything.
void Monitor::add_mask_notes(std::size_t spec, SpecificationScore& out) const {
  for (const Signal& r : signals_) {
    if (r.spec != spec || r.kind != Kind::Rocof || signals_.at(r.from).frequency == nullptr) {
      continue;
    }
    const Signal& f = signals_.at(r.from);
    const protection::BusFrequencyOutput& o = *f.frequency;
    if (o.guarded == 0 && o.ambiguous == 0 && f.masked == 0 && r.masked == 0) {
      continue;
    }
    out.notes.push_back(std::format(
        "{}: its transducer masked {} phasor samples below {} pu and {} angle increments past "
        "pi/2; {} was not read at {} samples and {} not formed at {} (a window that holds a "
        "masked sample is left out, never interpolated)",
        f.label, o.guarded, protection::kBusFrequencyGuardPu, o.ambiguous, f.label, f.masked,
        r.label, r.masked));
  }
}

// Per bus-rocof quotient of the specification, its clearance
// criterion's notes (magnitudes and instants).
void Monitor::add_clearance_notes(std::size_t spec, SpecificationScore& out) const {
  for (const Signal& r : signals_) {
    if (r.spec != spec || r.clearance == kNone) {
      continue;
    }
    for (std::string& n : clearances_.at(r.clearance).notes(signals_.at(r.from).label)) {
      out.notes.push_back(std::move(n));
    }
  }
}

SpecificationScore Monitor::score(std::size_t index) const {
  const Spec& s = specs_.at(index);
  const double h = run_.h_s;
  SpecificationScore out;
  out.name = s.name;
  out.kind = std::string(to_string(s.kind));
  out.unit = s.unit;
  out.notes = s.notes;
  for (const std::size_t r : s.ranges) {
    const RangeValue v = tree_.value(r);
    out.formulas.push_back({.label = tree_.label(r),
                            .scored = v.scored,
                            .rho = v.rho,
                            .instant = v.instant,
                            .t_s = emt::detail::grid_time(v.instant, h),
                            .sample = v.sample,
                            .sample_t_s = emt::detail::grid_time(v.sample, h)});
    if (v.scored && (!out.scored || v.rho < out.rho)) {
      const FormulaScore& f = out.formulas.back();
      out.scored = true;
      out.rho = v.rho;
      out.instant = f.instant;
      out.t_s = f.t_s;
      out.sample = f.sample;
      out.sample_t_s = f.sample_t_s;
      out.formula = f.label;
    }
  }
  out.tie = out.scored && out.rho == 0.0;
  add_mask_notes(index, out);
  add_clearance_notes(index, out);
  for (const std::size_t i : s.predicate_signals) {
    if (signals_.at(i).l_hat >= out.lipschitz_hat) {
      out.lipschitz_hat = signals_.at(i).l_hat;
      out.lipschitz_signal = signals_.at(i).label;
      out.lipschitz_excluded = signals_.at(i).lip_excluded;
    }
  }
  add_trip_notes(index, out);
  if (s.kind == Template::Damping) {
    add_damping_bound(s, out);
  } else {
    // Sampling bound: depth * L_hat * H / 2.
    out.bound_estimate = static_cast<double>(s.depth) * out.lipschitz_hat * h / 2.0;
  }
  return out;
}

// The sampling bound of the damping template:
// (2 + kappa) L H + sigma_min kappa A_0 H / 2, L the slope of x_i over
// the samples the formula's windows read (from lip_from = t_0 - T_w on), A_0
// the largest reference amplitude. The report names that slope, its signal and
// its first sample, since the specification line's L_hat is the predicate q -
// A's, which starts at t_0 and so leaves out nothing the estimate left out.
void Monitor::add_damping_bound(const Spec& s, SpecificationScore& out) const {
  const double h = run_.h_s;
  const Signal* x = nullptr;
  for (const std::size_t i : s.damping_x) {
    if (x == nullptr || signals_.at(i).l_hat > x->l_hat) {
      x = &signals_.at(i);
    }
  }
  if (x == nullptr) {
    throw Error(
        std::format("specification '{}': a damping record without a signal x_i reached "
                    "score() (build_damping adds one per device or bus)",
                    s.name));
  }
  double a0 = 0.0;
  for (const std::size_t i : s.predicate_signals) {
    a0 = std::max(a0, signals_.at(i).a0);
  }
  out.bound_estimate = ((2.0 + s.damping.kappa) * x->l_hat * h) +
                       (s.damping.sigma_per_s * s.damping.kappa * a0 * h / 2.0);
  // Derivation of the bound.
  out.notes.push_back(std::format(
      "the sampling bound estimate reads L_hat,x = {:.6g} {}/s of {}, the largest slope of the "
      "damping signals from t = {:.15g} s (t_0 - T_w, the first sample A_0's window reads) on, "
      "{} differences within one transducer window after an event left out; the L_hat of the "
      "specification line is q - A's, from t_0",
      x->l_hat, s.unit, x->label, emt::detail::grid_time(x->lip_from, h), x->lip_excluded));
}

std::vector<SpecificationScore> Monitor::scores() const {
  std::vector<SpecificationScore> out;
  out.reserve(specs_.size());
  for (std::size_t s = 0; s < specs_.size(); ++s) {
    out.push_back(score(s));
  }
  return out;
}

std::vector<SpecificationScore> Monitor::merged_scores(const ResolutionSplit& split,
                                                       const Monitor& common,
                                                       const Monitor& native) {
  std::vector<SpecificationScore> out;
  out.reserve(split.native_at.size());
  std::size_t c = 0;
  std::size_t n = 0;
  for (const std::uint8_t at : split.native_at) {
    out.push_back(at != 0 ? native.score(n++) : common.score(c++));
  }
  return out;
}

std::size_t Monitor::formula_count() const {
  std::size_t total = 0;
  for (const Spec& s : specs_) {
    total += s.ranges.size();
  }
  return total;
}

// Every range of this tree is a
// minimum (add_range above is the only caller of Tree::add_range here), so a
// scored rho below zero is final, and the sign is final once the monitor
// read the range's horizon.
std::size_t Monitor::live_score_into(std::size_t index, std::size_t taken,
                                     std::span<LiveFormulaScore> out) const {
  const Spec& s = specs_.at(index);
  const double h = run_.h_s;
  const double checked_s = taken == 0 ? -1.0 : emt::detail::grid_time(taken - 1, h);
  std::size_t i = 0;
  for (const std::size_t r : s.ranges) {
    const RangeValue v = tree_.value(r);
    const std::size_t horizon = tree_.horizon(r);
    out[i] = {.scored = v.scored,
              .rho = v.rho,
              .t_s = emt::detail::grid_time(v.instant, h),
              .sample_t_s = emt::detail::grid_time(v.sample, h),
              .checked_through_t_s = checked_s,
              .decided_at_t_s = emt::detail::grid_time(horizon, h),
              .decided = (v.scored && v.rho < 0.0) || taken > horizon};
    ++i;
  }
  return i;
}

void Monitor::merged_live_scores(const ResolutionSplit& split, const Monitor& common,
                                 std::size_t common_taken, const Monitor& native,
                                 std::size_t native_taken, std::span<LiveFormulaScore> out) {
  const std::size_t need = common.formula_count() + native.formula_count();
  if (out.size() != need) {
    throw Error(std::format("stl::Monitor: live scores need a span of exactly {} formulas, got {}",
                            need, out.size()));
  }
  std::size_t c = 0;
  std::size_t n = 0;
  std::size_t at_formula = 0;
  for (const std::uint8_t at : split.native_at) {
    const std::span<LiveFormulaScore> rest = out.subspan(at_formula);
    at_formula += at != 0 ? native.live_score_into(n++, native_taken, rest)
                          : common.live_score_into(c++, common_taken, rest);
  }
}

void Monitor::live_scores_into(std::size_t taken, std::span<LiveFormulaScore> out) const {
  if (out.size() != formula_count()) {
    throw Error(std::format("stl::Monitor: live scores need a span of exactly {} formulas, got {}",
                            formula_count(), out.size()));
  }
  std::size_t at_formula = 0;
  for (std::size_t i = 0; i < specs_.size(); ++i) {
    at_formula += live_score_into(i, taken, out.subspan(at_formula));
  }
}

std::vector<LiveTraceSignal> Monitor::live_trace_signals(
    std::span<const std::size_t> spec_of) const {
  std::vector<LiveTraceSignal> out;
  out.reserve(signals_.size());
  for (const Signal& s : signals_) {
    if (s.spec >= spec_of.size()) {
      throw Error(std::format("stl::Monitor: signal {} names specification {} of {}", s.label,
                              s.spec, spec_of.size()));
    }
    LiveTraceSignal t{.label = s.label, .spec = spec_of[s.spec]};
    if (s.kind == Kind::Read && s.rule == TraceRule::EnvelopeMin) {
      t.rule = LiveTraceRule::EnvelopeMin;
      t.bus = s.bus;
    } else if (s.kind == Kind::Read && s.rule == TraceRule::EnvelopeMax) {
      t.rule = LiveTraceRule::EnvelopeMax;
      t.bus = s.bus;
    }
    out.push_back(std::move(t));
  }
  return out;
}

std::vector<std::vector<std::size_t>> Monitor::formula_signals(std::size_t index) const {
  std::vector<std::vector<std::size_t>> out;
  for (const std::size_t r : specs_.at(index).ranges) {
    out.push_back(tree_.signals_of(r));
  }
  return out;
}

void Monitor::drop_trace() {
  trace_stride_ = 0;
  trace_ = FidelityTrace{};
}

// ---------------------------------------------------------------------------
// The fidelity trace and the replay
// ---------------------------------------------------------------------------

void Monitor::set_trace(std::size_t stride) {
  trace_stride_ = stride;
}

void Monitor::check_trace_bytes(const Monitor& a, const Monitor& b) {
  const std::size_t total = a.trace_.bytes() + b.trace_.bytes();
  if (total <= kMaxFidelityBytes) {
    return;
  }
  const Monitor& big = a.trace_.bytes() >= b.trace_.bytes() ? a : b;
  refuse_at(big.specs_.front(),
            std::format("the fidelity trace needs {} B, above kMaxFidelityBytes = {} B: {} rows "
                        "of {} signals, {} phase slots and {} flags in this monitor"
                        "; a coarser record step s_0 or "
                        "fewer specifications fit",
                        total, kMaxFidelityBytes, big.trace_.rows(), big.trace_.signals(),
                        big.trace_.phase_slots(), big.trace_.flags()));
}

double Monitor::snap_slack_s(std::size_t spec) const {
  return specs_.at(spec).snap_slack_s;
}

// The earliest fault onset or clearing of any specification and the
// earliest perturbation edge, on this monitor's grid; n_H + 1 when none.
std::size_t Monitor::first_event_sample() const {
  std::size_t first = run_.n_h + 1;
  for (const Spec& s : specs_) {
    for (const std::size_t k : s.events) {
      first = std::min(first, k);
    }
  }
  for (const double t : run_.attack_edges_s) {
    first = std::min(first, emt::detail::snap_step(t, run_.h_s));
  }
  return first;
}

TraceLayout Monitor::trace_layout() const {
  TraceLayout out{.stride = trace_stride_,
                  .last_sample = run_.n_h,
                  .flags = run_.switch_flags,
                  .flag_labels = run_.switch_flag_labels,
                  .first_event_sample = first_event_sample()};
  std::vector<int> slot_bus;
  for (std::size_t i = 0; i < signals_.size(); ++i) {
    const Signal& s = signals_.at(i);
    TraceSignal t{.rule = s.rule,
                  .read_window = s.lip_window,
                  .operand = s.from == kNone ? TraceSignal::kNone : s.from,
                  .spec = s.spec,
                  .label = s.label};
    if (s.kind == Kind::CoiDeviation || s.kind == Kind::DampingMargin) {
      t.rule = TraceRule::Unsupported;
    }
    t.predicate = std::ranges::any_of(specs_, [i](const Spec& p) {
      return std::ranges::find(p.predicate_signals, i) != p.predicate_signals.end();
    });
    if (t.rule == TraceRule::EnvelopeMin || t.rule == TraceRule::EnvelopeMax) {
      const auto at = std::ranges::find(slot_bus, s.bus);
      t.phase_slot = static_cast<std::size_t>(at - slot_bus.begin());
      if (at == slot_bus.end()) {
        const BusSignals* b = nullptr;
        for (const BusSignals& c : run_.buses) {
          b = c.bus == s.bus ? &c : b;
        }
        if (b == nullptr || b->phases == nullptr) {
          throw Error(
              std::format("stl::Monitor: the fidelity trace of {} needs the phasors of bus "
                          "{}, which the engine did not register before prepare()",
                          s.label, s.bus));
        }
        slot_bus.push_back(s.bus);
        out.phases.push_back(b->phases);
        out.phase_labels.push_back(std::format("phases({})", s.bus));
      }
    }
    out.signals.push_back(std::move(t));
  }
  return out;
}

Monitor Monitor::replica() const {
  Monitor out = *this;
  for (Signal& s : out.signals_) {
    s.source = nullptr;
    s.trip = nullptr;
    s.frequency = nullptr;
    s.clearance = kNone;
  }
  out.run_.machines.clear();
  out.run_.inverters.clear();
  out.run_.buses.clear();
  out.run_.switch_flags.clear();
  out.run_.switch_flag_labels.clear();
  out.clearance_setups_.clear();
  out.trace_stride_ = 0;
  out.trace_ = FidelityTrace{};
  out.allocate();
  return out;
}

FidelityRecord fidelity_record(const ResolutionSplit& split, const Monitor& common,
                               const Monitor& native) {
  return {.split = split,
          .common = common.replica(),
          .native = native.replica(),
          .common_trace = common.trace().detached(),
          .native_trace = native.trace().detached()};
}

std::vector<std::uint8_t> row_presence(const FidelityTrace& trace, std::size_t row) {
  const std::span<const std::uint8_t> s = trace.states(row);
  std::vector<std::uint8_t> out(s.size());
  std::ranges::transform(s, out.begin(), [](std::uint8_t b) {
    return static_cast<std::uint8_t>((b & kPresentAtRow) != 0 ? 1 : 0);
  });
  return out;
}

std::vector<SpecificationScore> replay_scores(const Monitor& replica, const FidelityTrace& trace) {
  if (trace.signals() != replica.signal_count()) {
    throw Error(std::format("stl::replay_scores: a trace of {} signals through a monitor of {}",
                            trace.signals(), replica.signal_count()));
  }
  Monitor m = replica;
  for (std::size_t r = 0; r < trace.recorded(); ++r) {
    m.replay(r, trace.values(r), row_presence(trace, r));
  }
  return m.scores();
}

void Monitor::replay(std::size_t j, std::span<const double> value,
                     std::span<const std::uint8_t> present, std::span<const double> upper) {
  const std::size_t n = signals_.size();
  if (value.size() != n || present.size() != n || (!upper.empty() && upper.size() != n)) {
    throw Error(std::format(
        "stl::Monitor: a replay of {} values, {} presences and {} upper ends for {} signals",
        value.size(), present.size(), upper.size(), n));
  }
  std::ranges::copy(value, value_.begin());
  std::ranges::copy(present, present_.begin());
  for (std::size_t i = 0; i < n; ++i) {
    update_lipschitz(signals_.at(i), i, j);
  }
  tree_.step(j, {.value = value_, .present = present_, .upper = upper});
}

// ---------------------------------------------------------------------------
// The recorded-probe form
// ---------------------------------------------------------------------------

namespace {

/// The row buffer score_recorded feeds the monitor from: one slot per
/// column read, at a stable address (the slots are reserved first).
struct Row {
  std::vector<double> slot;
  std::vector<const std::vector<double>*> column;
  const double* bind(const Result& r, const std::string& name) {
    if (slot.size() == slot.capacity()) {
      throw Error("score_recorded: a slot past the reserve would move every bound one");
    }
    column.push_back(&r.column(name));
    slot.push_back(0.0);
    return &slot.back();
  }
};

/// The names of `devices`, in order.
std::vector<std::string> names_of(std::span<const RecordedDevice> devices) {
  std::vector<std::string> names;
  names.reserve(devices.size());
  for (const RecordedDevice& d : devices) {
    names.push_back(d.name);
  }
  return names;
}

/// `monitor` fed every row of `result` through `row`'s slots, in row order;
/// its scores.
std::vector<SpecificationScore> score_rows(Monitor& monitor, Row& row, const Result& result) {
  for (std::size_t j = 0; j < result.rows(); ++j) {
    for (std::size_t c = 0; c < row.slot.size(); ++c) {
      row.slot.at(c) = row.column.at(c)->at(j);
    }
    monitor.sample(j);
  }
  return monitor.scores();
}

bool reads_raw(std::span<const Params> specs) {
  return std::ranges::any_of(specs, [](const Params& p) {
    return p.kind == Template::Damping && p.signal == DampingSignal::SpeedCoi;
  });
}

}  // namespace

std::vector<SpecificationScore> score_recorded(const Result& result, std::span<const Params> specs,
                                               const RecordedRun& run) {
  if (result.rows() == 0) {
    throw Error("score_recorded: the result has no row");
  }
  const Needs need = needs(specs, names_of(run.machines), names_of(run.inverters));
  for (const Params& p : specs) {
    if (reads_bus_frequency(p)) {
      refuse(p,
             "a rocof record that lists 'buses' reads the bus-frequency transducer's own mask"
             ", which a recorded run does not carry: it is "
             "scored online only");
    }
  }
  const bool raw = reads_raw(specs);
  Row row;
  row.slot.reserve((3 * (run.machines.size() + run.inverters.size())) + (3 * need.buses.size()));
  std::vector<std::size_t> trips;
  trips.reserve(run.machines.size() + run.inverters.size());
  RunContext ctx;
  ctx.f0_hz = run.f0_hz;
  ctx.h_s = run.h_s;
  ctx.n_h = result.rows() - 1;
  const auto device = [&](const RecordedDevice& d, std::string_view raw_kind) {
    trips.push_back(d.trip_sample.value_or(kNoTrip));
    DeviceSignals s{.name = d.name, .trip_step = &trips.back(), .inertia_pu = d.inertia_pu};
    if (raw) {
      s.raw = row.bind(result, std::string(raw_kind) + "(" + d.name + ")");
    }
    if (std::ranges::find(need.frequency_means, d.name) != need.frequency_means.end()) {
      s.f_meas = row.bind(result, "f_meas(" + d.name + ")");
    }
    return s;
  };
  for (const RecordedDevice& d : run.machines) {
    ctx.machines.push_back(device(d, "speed"));
  }
  for (const RecordedDevice& d : run.inverters) {
    ctx.inverters.push_back(device(d, "freq"));
  }
  for (const int b : need.buses) {
    ctx.buses.push_back({.bus = b,
                         .fund = row.bind(result, std::format("vt_fund({})", b)),
                         .min = row.bind(result, std::format("vt_fund_min({})", b)),
                         .max = row.bind(result, std::format("vt_fund_max({})", b))});
  }
  Monitor monitor;
  monitor.prepare(specs, std::move(ctx));
  return score_rows(monitor, row, result);
}

}  // namespace dommel::stl
