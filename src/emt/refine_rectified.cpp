#include "emt/refine_rectified.hpp"

#include "dommel/errors.hpp"

#include "devices/three_phase_math.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <span>
#include <string>

namespace dommel::emt::detail {

using cd = std::complex<double>;

double bias_integral_bound(double a_pu, cd s, double v_pu) {
  const double sigma = -s.real();
  if (!(sigma > 0.0) || !(v_pu > 0.0)) {
    throw Error(std::format(
        "bias_integral_bound: needs a decaying ring and a terminal voltage (sigma {} 1/s, "
        "V {} pu)",
        sigma, v_pu));
  }
  return a_pu * a_pu * (1.0 + (sigma / util::magnitude(s))) / (4.0 * sigma * v_pu);
}

double birth_term(double w_rad_s, double h_s, unsigned r, EventStep step) {
  const double x_r = w_rad_s * h_s / (2.0 * static_cast<double>(r));
  const double u = x_r * x_r;
  if (step == EventStep::CdaPair) {
    return -u / (1.0 + u);
  }
  // (1 + 4u) / (1 + u)^3 - 1 with its numerator expanded, so that a small u
  // keeps its digits.
  const double d = 1.0 + u;
  return (u - (3.0 * u * u) - (u * u * u)) / (d * d * d);
}

double birth_error(double w_rad_s, double h_s, unsigned r, EventStep step) {
  return std::abs(birth_term(w_rad_s, h_s, r, step));
}

double stretch_coefficient(double w_rad_s, double h_s, unsigned r, EventStep step) {
  const double x = w_rad_s * h_s / 2.0;
  const double x_r = x / static_cast<double>(r);
  const double u = x_r * x_r;
  const double d = 1.0 + u;
  const double cda = ((x * x) - u) / (d * d);
  return step == EventStep::CdaPair ? cda : cda * (1.0 + (4.0 * u)) / (d * d);
}

ConfluentNorm confluent_norm(double a_pu, double b_pu_s, cd s_k, std::span<const cd> near) {
  if (near.empty()) {
    throw Error("confluent_norm: needs a pair in the convolution form");
  }
  const double k_abs = util::magnitude(s_k);
  double sigma = -s_k.real();
  double s_abs = k_abs;
  double cube = std::numeric_limits<double>::infinity();
  for (const cd s_n : near) {
    sigma = std::min(sigma, -s_n.real());
    s_abs = std::min(s_abs, util::magnitude(s_n));
    cube = std::min(cube, k_abs * util::magnitude(s_n) * util::magnitude(s_k + s_n));
  }
  if (!(sigma > 0.0) || !(cube > 0.0)) {
    throw Error(
        std::format("confluent_norm: needs decaying rings off the origin (sigma* {} 1/s)", sigma));
  }
  // K_a bounds every member's ring, K_b the secular term's square.
  const double k_a = (1.0 / (4.0 * sigma)) + (1.0 / (4.0 * s_abs));
  const double k_b = (1.0 / (8.0 * sigma * sigma * sigma)) + (1.0 / (4.0 * cube));
  const double root_a = std::sqrt(k_a);
  return {.alpha = (a_pu * root_a) + (b_pu_s * std::sqrt(k_b)), .beta = b_pu_s * root_a};
}

double convolved_birth_error(double w_rad_s, double h_s, unsigned r) {
  const double x_r = w_rad_s * h_s / (2.0 * static_cast<double>(r));
  return x_r * x_r;
}

double convolved_stretch_coefficient(double w_rad_s, double h_s, unsigned r) {
  const double x = w_rad_s * h_s / 2.0;
  const double x_r = x / static_cast<double>(r);
  return (x * x) - (x_r * x_r);
}

std::vector<MachineTerminal> run_machines(std::span<const std::unique_ptr<DeviceStore>> devices,
                                          double tan_half) {
  std::vector<MachineTerminal> out;
  for (const auto& d : devices) {
    for (const MachineTerminal& m : d->machine_terminals(tan_half)) {
      out.push_back(m);
    }
  }
  return out;
}

namespace {

/// The positive-sequence component of `v` at a machine's three nodes.
cd terminal_v1(std::span<const cd> v, const MachineTerminal& m) {
  return devices::three_phase::positive_sequence(
      {node_value(v, m.nodes[0]), node_value(v, m.nodes[1]), node_value(v, m.nodes[2])});
}

/// dP_tot / d alpha [W] with machine i's EMF scaled by 1 + alpha,
/// P_m = (3/2) Re(e_m conj(y1_m (e_m - v1_m))) its air-gap power (peak
/// phasors), v1 and dv1 the terminal's positive sequence at rest and its
/// derivative.
double power_derivative(std::span<const MachineTerminal> machines, std::span<const cd> v1,
                        std::span<const cd> dv1, std::size_t i) {
  double sum = 0.0;
  for (std::size_t m = 0; m < machines.size(); ++m) {
    const MachineTerminal& g = machines[m];
    const cd de = m == i ? g.e_v : cd{};
    const cd i_rest = g.y1_s * (g.e_v - v1[m]);
    const cd di = g.y1_s * (de - dv1[m]);
    sum += 1.5 * ((de * std::conj(i_rest)) + (g.e_v * std::conj(di))).real();
  }
  return sum;
}

}  // namespace

BiasSensitivity bias_sensitivity(const Circuit& c, const Netlist& net, double f0_hz,
                                 std::span<const PhasorStamp> stamps, std::span<const char> closed,
                                 std::span<const MachineTerminal> machines) {
  Circuit post = c;
  if (closed.size() != post.switches.closed.size()) {
    throw Error("bias_sensitivity: one switch state per switch");
  }
  post.switches.closed.assign(closed.begin(), closed.end());
  const std::vector<cd> rest = solve_steady_state(post, net, f0_hz, stamps);
  BiasSensitivity out{.s_pu = std::vector<double>(machines.size(), 0.0),
                      .v1_pu = std::vector<double>(machines.size(), 0.0)};
  std::vector<cd> v1(machines.size());
  for (std::size_t m = 0; m < machines.size(); ++m) {
    v1[m] = terminal_v1(rest, machines[m]);
    out.v1_pu[m] = util::magnitude(v1[m]) / machines[m].base_v;
  }
  std::vector<PhasorStamp> with(stamps.begin(), stamps.end());
  std::vector<cd> dv1(machines.size());
  for (std::size_t i = 0; i < machines.size(); ++i) {  // bounded by the machine count
    const MachineTerminal& g = machines[i];
    if (!g.rectified) {
      continue;
    }
    // The network is linear in the EMFs: one more Norton injection y1 e_i
    // at machine i is the derivative in alpha of E_i -> (1 + alpha) E_i.
    with.emplace_back([&g](PhasorSystem& sys) {
      for (std::size_t j = 0; j < 3; ++j) {
        sys.inject(g.nodes[j], g.y1_s * g.e_v * devices::three_phase::phase_rotation(j));
      }
    });
    const std::vector<cd> moved = solve_steady_state(post, net, f0_hz, with);
    with.pop_back();
    for (std::size_t m = 0; m < machines.size(); ++m) {
      dv1[m] = terminal_v1(moved, machines[m]) - v1[m];
    }
    const double dv_v = (std::conj(v1[i]) * dv1[i]).real() / util::magnitude(v1[i]);
    if (!(dv_v > 0.0)) {
      throw SolverError(std::format(
          "{}: the refinement needs the machine's terminal magnitude to rise "
          "with its EMF on every topology the refinement sizes (d|V1| / d alpha = {:.6g} V)",
          g.name, dv_v));
    }
    const double dp_w = power_derivative(machines, v1, dv1, i);
    out.s_pu[i] = std::abs((dp_w / g.s_sys_va) / (dv_v / g.base_v));
  }
  return out;
}

}  // namespace dommel::emt::detail
