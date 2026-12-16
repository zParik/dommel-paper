#include "emt/refine_window.hpp"

#include "dommel/errors.hpp"

#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "util/elementary.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <utility>

namespace dommel::emt::detail {

WindowCursor::WindowCursor(const RefinePolicy& p) : windows_(p.windows) {
  events_.reserve(p.events.size());
  for (const RefineEventPolicy& e : p.events) {
    events_.emplace_back(e.step, e.r);
  }
}

unsigned WindowCursor::event_ratio(std::size_t k) {
  while (next_event_ < events_.size() && events_[next_event_].first < k) {  // bounded: events
    ++next_event_;
  }
  if (next_event_ < events_.size() && events_[next_event_].first == k) {
    return events_[next_event_].second;
  }
  return 0;
}

WindowStep WindowCursor::at(std::size_t k) {
  if (started_ && k <= last_k_) {
    throw Error("WindowCursor::at: the steps must increase");
  }
  started_ = true;
  last_k_ = k;
  const unsigned before = r_;
  if (fine_ && k >= end_) {
    fine_ = false;
    r_ = 1;
  }
  const unsigned at_event = event_ratio(k);
  if (next_window_ < windows_.size() && windows_[next_window_].start == k) {
    // Entry: the ratio of the event that opens the window.
    end_ = windows_[next_window_].end;
    ++next_window_;
    fine_ = true;
    r_ = std::max(at_event, 1U);
  } else if (fine_ && at_event != 0) {
    // An event inside the window raises the ratio, never lowers it.
    if (at_event < r_) {
      throw Error(
          std::format("WindowCursor::at: the event at step {} has ratio {} below the {} in force",
                      k, at_event, r_));
    }
    r_ = at_event;
  }
  return {.r = r_, .changed = r_ != before, .fine = fine_};
}

std::vector<unsigned> WindowCursor::ratios() const {
  std::vector<unsigned> out;
  for (const auto& [step, r] : events_) {
    if (r > 1U && std::ranges::find(out, r) == out.end()) {
      out.push_back(r);
    }
  }
  std::ranges::sort(out);
  return out;
}

StepSet capture_step_set(const Circuit& c, unsigned r) {
  return {.r = r,
          .h_s = c.h,
          .h_companion_s = c.h_companion,
          .inductor_g = c.inductors.g,
          .capacitor_g = c.capacitors.g,
          .transformer_lh = c.transformers.lh,
          .transformer_g = c.transformers.g,
          .coupled_g = c.coupled_inductors.g,
          // A circuit whose switches were never reset holds no switch stamp in
          // its values yet (reset_switches), so its values are the base.
          .base = c.switches.base_values.empty() ? c.values : c.switches.base_values};
}

double companion_step(double h_s, double w0_rad_s) {
  if (w0_rad_s == 0.0) {
    return h_s;
  }
  if (!(w0_rad_s > 0.0 && w0_rad_s * h_s < std::numbers::pi)) {
    throw Error(std::format("prewarp: needs 0 < w0 h < pi (w0 {} rad/s, h {} s)", w0_rad_s, h_s));
  }
  return 2.0 * util::tangent(w0_rad_s * h_s / 2.0) / w0_rad_s;
}

void set_device_steps(std::span<const std::unique_ptr<DeviceStore>> devices, double h_s,
                      double w0_rad_s) {
  for (const auto& d : devices) {
    d->set_step(h_s);
    if (w0_rad_s != 0.0) {
      d->set_companion_step(companion_step(h_s, w0_rad_s));
    }
  }
}

StepSet build_step_set(const Netlist& net, const Circuit& c,
                       std::span<const std::unique_ptr<DeviceStore>> devices, unsigned r,
                       double w0_rad_s) {
  const double h_f = c.h / static_cast<double>(r);
  set_device_steps(devices, h_f, w0_rad_s);
  const Circuit fine = build_circuit(net, h_f, devices, companion_step(h_f, w0_rad_s));
  set_device_steps(devices, c.h, w0_rad_s);
  if (fine.pattern.col_ptr != c.pattern.col_ptr || fine.pattern.row_idx != c.pattern.row_idx) {
    throw Error("refine: the circuit at h / r has another pattern than the run's");
  }
  StepSet s = capture_step_set(fine, r);
  check_step_set(s, c);
  return s;
}

void check_step_set(const StepSet& s, const Circuit& c) {
  // install_step_set copies each vector over the run's own: a shorter one
  // would leave the rest at h's values, silently.
  const std::array<std::pair<std::size_t, std::size_t>, 6> sizes = {{
      {s.inductor_g.size(), c.inductors.g.size()},
      {s.capacitor_g.size(), c.capacitors.g.size()},
      {s.transformer_lh.size(), c.transformers.lh.size()},
      {s.transformer_g.size(), c.transformers.g.size()},
      {s.coupled_g.size(), c.coupled_inductors.g.size()},
      {s.base.size(), c.values.size()},
  }};
  constexpr std::array<const char*, 6> kNames = {"inductor g",    "capacitor g", "transformer lh",
                                                 "transformer g", "coupled g",   "base values"};
  for (std::size_t i = 0; i < sizes.size(); ++i) {
    if (sizes.at(i).first != sizes.at(i).second) {
      throw Error(std::format(
          "refine: the step set of ratio {} holds {} {} where the run's circuit holds {}", s.r,
          sizes.at(i).first, kNames.at(i), sizes.at(i).second));
    }
  }
}

void install_step_set(const StepSet& s, Circuit& c, double w0_rad_s,
                      std::span<const std::unique_ptr<DeviceStore>> devices) {
  std::ranges::copy(s.inductor_g, c.inductors.g.begin());
  std::ranges::copy(s.capacitor_g, c.capacitors.g.begin());
  std::ranges::copy(s.transformer_lh, c.transformers.lh.begin());
  std::ranges::copy(s.transformer_g, c.transformers.g.begin());
  std::ranges::copy(s.coupled_g, c.coupled_inductors.g.begin());
  std::ranges::copy(s.base, c.values.begin());
  if (!c.switches.a.empty()) {
    std::ranges::copy(s.base, c.switches.base_values.begin());
    restamp_switches(c);
  }
  const double from_h_s = c.h;
  c.h = s.h_s;
  c.h_companion = s.h_companion_s;
  set_device_steps(devices, s.h_s, w0_rad_s);
  for (const auto& d : devices) {
    d->step_changed(from_h_s);
  }
}

}  // namespace dommel::emt::detail
