#include "dommel/emt/refine.hpp"
#include "dommel/result.hpp"

#include "cli/interface_report.hpp"

#include <cstddef>
#include <format>
#include <ostream>
#include <span>
#include <string>

namespace dommel::cli::detail {

void report_interfaces(std::ostream& err, std::span<const InterfaceReport> interfaces) {
  for (const InterfaceReport& r : interfaces) {
    // The closed loop's count without the damper and what it
    // rests on, not a verdict on the unit alone.
    const std::string rest =
        r.unstable_at_rest
            ? std::format(
                  ", count without damper at rest U_0 = {} (2 p = {}, p = N(det A_1) {} - "
                  "N(Y_1) {}: open-loop zeros this terminal does not see)",
                  r.rest_count, 2 * r.rest_short_poles, r.rest_open_zeros, r.rest_y_count)
            : std::string{};
    err << std::format(
        "inverter_interface: {}: dt = {:.6g} s, c = {:.6g} pu, c J_F = {:.3g}, damper = {}{}\n",
        r.device, r.dt_s, r.c_pu, r.feedthrough_gain, r.damper, rest);
  }
}

namespace {

void report_window_gains(std::ostream& err, const emt::RefineEventPolicy& e) {
  if (e.window_gains_s.empty()) {
    return;
  }
  err << std::format("refine_window_gains: step {}: r {}:", e.step, e.r);
  for (const double g : e.window_gains_s) {
    err << std::format(" {:.9g}", g);
  }
  err << " S\n";
}

}  // namespace

void report_refine(std::ostream& err, const emt::RefinePolicy* p) {
  if (p == nullptr) {
    return;
  }
  for (std::size_t t = 0; t < p->topologies.size(); ++t) {
    const emt::RefineTopology& c = p->topologies[t];
    err << std::format(
        "refine_topology: {}: modes {} (zeros {}, clustered {}), newton_failures {}, recounts {}, "
        "factorisations {} (multiple zeros {}, audit {}, pivot fallbacks {}), sequence_split {}, "
        "mode_table {}, nyquist_order {}, wall_s {:.3f}\n",
        t, c.modes, c.zeros, c.clustered, c.newton_failures, c.recounts, c.factorisations,
        c.multi_evaluations, c.audit_evaluations, c.pivot_fallbacks,
        c.sequence_split ? "yes" : "no", c.mode_table, c.nyquist_order, c.wall_s);
    for (const emt::RefineMode& m : c.mode_list) {
      err << std::format(
          "refine_mode: {}: f {:.6g} Hz, sigma {:.6g} 1/s, |z| {:.9f}, multiplicity {}, "
          "pll_shift/sigma {:.3g}{}\n",
          t, m.f_hz, m.sigma_1_s, m.z_abs, m.multiplicity, m.pll_shift_over_sigma,
          m.pll_moved
              ? std::format(", sized on D_k (network f {:.6g} Hz, sigma {:.6g} 1/s), {} roots",
                            m.network_f_hz, m.network_sigma_1_s, m.loop_cluster_roots)
          : m.stamp_made ? std::string(", made by its own damper (not moved)")
                         : std::string());
    }
  }
  bool decidable = true;
  for (const emt::RefineEventPolicy& e : p->events) {
    decidable = decidable && e.decidable;
    if (p->fixed) {
      err << std::format("refine_event: step {}: ports {}, r {}, window {} steps, fixed\n", e.step,
                         e.ports, e.r, e.window_steps);
      report_window_gains(err, e);
      continue;
    }
    err << std::format(
        "refine_event: step {}: topology {}, ports {}, r {} (need {}), window {} steps, m* {}, "
        "{}{}, sized {} (unrefined {}), earlier_rings {}, ga/b_acc {:.4g}, inner/b_acc {:.4g} "
        "for {} steps, factorisations {}, wall_s {:.3f}, levels {} (factorisations {}, wall_s "
        "{:.3f})\n",
        e.step, e.topology, e.ports, e.r, e.r_need, e.window_steps, e.m_star,
        e.decidable ? "decidable" : "undecidable", e.undamped ? ", undamped" : "", e.sized,
        e.unrefined, e.earlier_rings, e.ga_over_b, e.inner_over_b, e.inner_steps, e.factorisations,
        e.wall_s, e.levels, e.level_factorisations, e.level_wall_s);
    if (e.rectified > 0) {
      err << std::format("refine_rectified: step {}: inputs {}, bias/b_acc {:.4g} at h\n", e.step,
                         e.rectified, e.bias_over_b);
    }
    report_window_gains(err, e);
  }
  for (const emt::RefineWindow& w : p->windows) {
    err << std::format("refine_window: [{}, {}) r {}\n", w.start, w.end, w.r);
  }
  if (p->fixed) {
    err << std::format("refine_policy: events {}, windows {}, fixed\n", p->events.size(),
                       p->windows.size());
    return;
  }
  err << std::format("refine_policy: events {}, windows {}, scored_probes {}, f_lo {:.4g} Hz, {}\n",
                     p->events.size(), p->windows.size(), p->scored_probes, p->f_lo_hz,
                     decidable ? "decidable" : "undecidable");
}

}  // namespace dommel::cli::detail
