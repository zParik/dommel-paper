// Time-controlled switch: a two-state resistor whose conductance is g_on
// (closed) or g_off (open) between a and b. The sparsity pattern never
// changes -- every toggle and every reset rewrites each switch's four
// `Circuit::values` slots and costs at most one numeric refactorisation,
// regardless of how many switches change state on the same event step
// (Simulator::Impl::advance() calls toggle_switches() once per event step
// and factors only if it reports a toggle happened).
//
// Conductances are reconstructed exactly rather than updated by a running
// +-delta: g_on and g_off are many orders of magnitude apart by default
// (1e6 and 1e-9), so `values[slot] += (g_new - g_old)` loses precision to
// catastrophic cancellation against whatever is already summed into that
// slot. Instead, `SwitchStore::base_values` holds a one-time snapshot of
// `Circuit::values` with no switch contribution at all, and every toggle or
// reset rewrites the affected slots as base + a fresh sum of every switch's
// *current* conductance there -- exact, and correct even when two switches
// happen to share a slot (e.g. two switches wired between the same nodes).

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "emt/circuit.hpp"
#include "emt/grid_time.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <string>
#include <vector>

namespace dommel::emt::detail {

void fill_switch_store(const Netlist& net, Circuit& c) {
  auto& sw = c.switches;
  for (const auto& e : net.switches()) {
    sw.a.push_back(e.a);
    sw.b.push_back(e.b);
    const char closed = e.initially_closed ? 1 : 0;
    sw.closed.push_back(closed);
    sw.initial_closed.push_back(closed);
    sw.g_on.push_back(1.0 / e.r_on);
    sw.g_off.push_back(1.0 / e.r_off);
    sw.toggle_times.push_back(e.toggle_times);
    sw.runtime.push_back(0);
  }
  for (const RelayedDevice& r : net.relayed_devices()) {
    for (const std::string& name : r.breaker) {
      const auto it = std::ranges::find(net.switches(), name, &Switch::name);
      sw.runtime.at(static_cast<std::size_t>(it - net.switches().begin())) = 1;
    }
  }
  sw.slot.resize(sw.a.size());
}

// Resolves each switch's four value-array slots. Deliberately does not add
// any conductance into `c.values`: this runs before lines and transformers
// stamp (see circuit.cpp's resolve_and_stamp), so applying a switch's
// starting conductance here would leave `base_values` (captured later, once
// every other kind including lines and transformers has stamped) short of
// their contribution at any slot a switch happens to share with them. The
// starting conductance is applied by reset_switches() instead, which always
// runs (via reset_state()) before the first factorisation.
void stamp_switches(Circuit& c) {
  auto& sw = c.switches;
  for (std::size_t e = 0; e < sw.a.size(); ++e) {
    sw.slot.at(e) = conductance_slots(c.pattern, sw.a.at(e), sw.b.at(e));
  }
}

namespace {

// values[slot] = base[slot] unless slot is -1 (ground row or column).
// std::span has no bounds-checked .at(); mirrors circuit.hpp's
// add_value/inject, which are NOLINT-exempted for the same reason.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
inline void restore_slot(std::span<double> values, std::span<const double> base, int slot) {
  if (slot >= 0) {
    values[static_cast<std::size_t>(slot)] = base[static_cast<std::size_t>(slot)];
  }
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace

// Rewrites every switch's four value slots as base + the sum of every
// switch's current conductance there. Two passes -- reset every affected
// slot to base, then add every switch's current stamp -- so switches
// sharing a slot sum correctly regardless of visitation order.
void restamp_switches(Circuit& c) {
  auto& sw = c.switches;
  std::span<double> values(c.values);
  const std::span<const double> base(sw.base_values);
  for (std::size_t e = 0; e < sw.a.size(); ++e) {
    for (const int slot : sw.slot.at(e)) {
      restore_slot(values, base, slot);
    }
  }
  for (std::size_t e = 0; e < sw.a.size(); ++e) {
    const double g = sw.closed.at(e) != 0 ? sw.g_on.at(e) : sw.g_off.at(e);
    add_conductance(values, sw.slot.at(e), g);
  }
}

void reset_switches(Circuit& c) {
  auto& sw = c.switches;
  if (sw.a.empty()) {
    return;
  }
  // c.values holds every other kind's contribution and, on the very first
  // call (from the first prepare(), before any switch has ever been
  // stamped), nothing from switches at all -- exactly the base to capture.
  // A later reset_switches() call (e.g. a restart's prepare()) leaves the
  // already-captured base alone.
  if (sw.base_values.empty()) {
    sw.base_values = c.values;
  }
  for (std::size_t e = 0; e < sw.a.size(); ++e) {
    sw.closed.at(e) = sw.initial_closed.at(e);
  }
  restamp_switches(c);
}

namespace {

// Same window rule as circuit.cpp's fill_source_events. One switch's toggle
// times `times` appended to `step` as steps: toggles that snap to the same
// step collapse by parity, an even count at one step being a net no-op (the
// switch ends up back where it started, so an even count does not by
// itself force a refactorisation either) that leaves no event there, an odd
// count one net toggle.
void append_parity_steps(const std::vector<double>& times, double window, double h,
                         std::size_t n_steps, std::vector<std::size_t>& step) {
  bool have_run = false;
  std::size_t run_step = 0;
  int run_count = 0;
  for (const double te : times) {
    if (te > window) {
      continue;
    }
    const std::size_t k = snap_step(te, h);
    if (k > n_steps) {
      continue;
    }
    if (have_run && k == run_step) {
      ++run_count;
      continue;
    }
    if (have_run && (run_count % 2) != 0) {
      step.push_back(run_step);
    }
    run_step = k;
    run_count = 1;
    have_run = true;
  }
  if (have_run && (run_count % 2) != 0) {
    step.push_back(run_step);
  }
}

/// The other contact state of a switch (1 closed, 0 open).
void toggle(char& closed) {
  closed = closed != 0 ? 0 : 1;
}

// Every switch's steps (append_parity_steps), and a relayed breaker's
// trailing run-time entry outside the parity count; the cursors rewound.
void fill_switch_events(const std::vector<std::vector<double>>& toggle_times,
                        const std::vector<char>& runtime, double h, std::size_t n_steps,
                        SwitchEvents& ev) {
  const double window = event_window(h, n_steps);
  ev.begin.assign(1, 0);
  ev.step.clear();
  for (std::size_t e = 0; e < toggle_times.size(); ++e) {
    append_parity_steps(toggle_times.at(e), window, h, n_steps, ev.step);
    if (runtime.at(e) != 0) {
      ev.step.push_back(kNoRuntimeToggle);  // outside the parity count, last
    }
    ev.begin.push_back(ev.step.size());
  }
  ev.cursor.assign(toggle_times.size(), 0);
  for (std::size_t e = 0; e < toggle_times.size(); ++e) {
    ev.cursor.at(e) = ev.begin.at(e);
  }
}

}  // namespace

std::vector<std::size_t> init_switch_events(Circuit& c, std::size_t n_steps) {
  fill_switch_events(c.switches.toggle_times, c.switches.runtime, c.h, n_steps, c.switches.events);
  std::vector<std::size_t> steps;
  for (const std::size_t k : c.switches.events.step) {
    if (k < n_steps) {
      steps.push_back(k);
    }
  }
  sorted_unique(steps);
  return steps;
}

bool toggle_switches(Circuit& c, std::size_t k) {
  auto& sw = c.switches;
  auto& ev = sw.events;
  bool toggled = false;
  for (std::size_t e = 0; e < sw.a.size(); ++e) {
    std::size_t& cur = ev.cursor.at(e);
    const std::size_t end = ev.begin.at(e + 1);
    while (cur < end && ev.step.at(cur) < k) {
      ++cur;
    }
    if (cur >= end || ev.step.at(cur) != k) {
      continue;
    }
    toggle(sw.closed.at(e));
    ++cur;
    toggled = true;
  }
  if (toggled) {
    restamp_switches(c);
  }
  return toggled;
}

std::vector<std::pair<std::size_t, std::vector<char>>> scheduled_switch_states(const Circuit& c) {
  const auto& sw = c.switches;
  const auto& ev = sw.events;
  std::vector<std::size_t> steps;
  for (const std::size_t k : ev.step) {
    if (k != kNoRuntimeToggle) {
      steps.push_back(k);
    }
  }
  sorted_unique(steps);
  std::vector<char> closed = sw.closed;
  std::vector<std::pair<std::size_t, std::vector<char>>> out;
  for (const std::size_t k : steps) {  // bounded by the schedule's length
    for (std::size_t e = 0; e < sw.a.size(); ++e) {
      for (std::size_t q = ev.begin.at(e); q < ev.begin.at(e + 1); ++q) {
        if (ev.step.at(q) == k) {
          toggle(closed.at(e));
        }
      }
    }
    out.emplace_back(k, closed);
  }
  return out;
}

namespace {

/// The index of switch `e`'s run-time toggle entry; Error for a switch that
/// is not a relayed breaker's.
std::size_t runtime_entry(const SwitchStore& sw, std::size_t e) {
  if (sw.runtime.at(e) == 0) {
    throw Error("switch " + std::to_string(e) +
                ": not a relayed device's breaker, so it has no run-time toggle");
  }
  return sw.events.begin.at(e + 1) - 1;
}

}  // namespace

std::size_t runtime_toggle(const Circuit& c, std::size_t e) {
  return c.switches.events.step.at(runtime_entry(c.switches, e));
}

void set_runtime_toggle(Circuit& c, std::size_t e, std::size_t k) {
  std::size_t& entry = c.switches.events.step.at(runtime_entry(c.switches, e));
  if (entry != kNoRuntimeToggle) {
    throw Error("switch " + std::to_string(e) + ": its run-time toggle is set already, to step " +
                std::to_string(entry) + " (each relayed device trips at most once)");
  }
  entry = k;
}

}  // namespace dommel::emt::detail
