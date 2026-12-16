#include "dommel/build/three_phase.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/netlist.hpp"

#include "build/case_topology.hpp"
#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <map>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace dommel::build {

namespace {

using Complex = std::complex<double>;

constexpr std::array<double, 3> kPhaseShift = {0.0, -2.0 * std::numbers::pi / 3.0,
                                               2.0 * std::numbers::pi / 3.0};
constexpr std::array<char, 3> kPhaseLetter = {'a', 'b', 'c'};

/// Closed resistance of an event breaker, per unit of its bus's Zbase.
///
/// Upper bound, from the validation tolerances (vt within 1e-4 pu, pe within
/// 1e-3 pu of the power flow): a closed breaker carrying current I [pu]
/// drops I r across itself and dissipates I^2 r. The largest machine
/// current in cases/ieee39 is 10.3 pu (bus 39: |S| / Vm from `dommel pf
/// cases/ieee39/39bus.raw`), so r <= 1e-4 / 10.3 = 9.7e-6 pu keeps the
/// drop and r <= 1e-3 / 10.3^2 = 9.4e-6 pu keeps the loss inside the
/// tolerances: r must be below about 1e-5 pu. 1e-7 pu gives a drop of
/// 1.0e-6 pu and a loss of 1.1e-5 pu, two orders below them.
///
/// Lower bound, from conditioning: the breaker adds a conductance 1 / r =
/// 1e7 pu to its two nodes' diagonal entries. Against the network's own
/// admittances in cases/ieee39 that is a ratio of 2e3 (the largest, 1/r =
/// 5e3 pu of the smallest line resistance r = 2e-4 pu) to 1.6e5 (a
/// line-charging companion 2C/dt of up to 64 pu at dt = 50 us), which
/// bounds the extra relative rounding in the solve at about 1.6e5 x
/// 1.1e-16 = 2e-11, far below the tolerances. Much smaller r would push
/// that ratio toward 1 / eps.
constexpr double kBreakerROnPu = 1e-7;

/// Zbase [ohm] = kV^2 / MVA (the standard result for a per-unit system built
/// on a line-to-line kV base and a three-phase MVA base: it is at once the
/// three-phase Zbase and the per-phase, wye-equivalent Zbase).
double zbase(double base_kv, double base_mva) {
  return (base_kv * base_kv) / base_mva;
}

std::string bus_name(const grid::Bus& bus) {
  return std::to_string(bus.number);
}

std::string phase_node(const std::string& bus, int phase) {
  return bus + "." + kPhaseLetter.at(static_cast<std::size_t>(phase));
}

/// Peak phase-to-ground voltage [V] at per-unit magnitude `vm` on base
/// `base_kv` (line-to-line, kV): sqrt(2) vm Vbase / sqrt(3), Vbase = base_kv
/// * 1000.
double peak_phase_v(double vm, double base_kv) {
  return std::numbers::sqrt2 * vm * base_kv * 1000.0 / std::numbers::sqrt3;
}

/// A branch's per-phase series R [ohm] and L [H] from its per-unit r, x on
/// `from_base_kv`/`base_mva` and the system angular frequency `omega`; a
/// negative x (a series capacitor, as the WECC 240-bus case's compensated
/// lines carry) is the capacitance C [F] with 1 / (omega C) = -x Zbase at
/// the system frequency instead, and L is 0.
struct SeriesRl {
  double r;
  double l;
  double c = 0.0;
};

SeriesRl branch_series_rl(const grid::Branch& br, double from_base_kv, double base_mva,
                          double omega) {
  const double zb = zbase(from_base_kv, base_mva);
  if (br.x < 0.0) {
    return {.r = br.r * zb, .l = 0.0, .c = 1.0 / (omega * (-br.x) * zb)};
  }
  return {.r = br.r * zb, .l = br.x * zb / omega};
}

/// Adds a line's per-phase series R-L between `from_node` and `to_node`,
/// named "<prefix>.r"/"<prefix>.l" with an internal mid node "<prefix>.m"
/// (mirroring `Netlist::add_pi_line`'s own per-section naming); a resistance
/// of exactly 0 (not expected of any real line, but handled the same way
/// add_pi_line handles a lossless section) is left out, so the inductor
/// joins `from_node` to `to_node` directly and no mid node is created.
/// `Simulator::probe_current(prefix + ".l")` is this branch's from-to
/// series current on this phase -- the naming this builder documents for
/// branch-current probes. A series capacitor (SeriesRl::c > 0) takes the
/// inductor's place as "<prefix>.c".
void add_branch_series(Netlist& net, const std::string& prefix, NodeId from_node, NodeId to_node,
                       const SeriesRl& rl) {
  NodeId series_from = from_node;
  if (rl.r > 0.0) {
    series_from = net.node(prefix + ".m");
    net.add_resistor(prefix + ".r", from_node, series_from, rl.r);
  }
  if (rl.c > 0.0) {
    net.add_capacitor(prefix + ".c", series_from, to_node, rl.c);
  } else {
    net.add_inductor(prefix + ".l", series_from, to_node, rl.l);
  }
}

/// Adds a branch's charging shunt, named "<prefix>.ca"/"<prefix>.cb"
/// (mirroring add_pi_line); either half left out if it is 0. A line's two
/// halves are equal (c_half_from == c_half_to, both b_pu / (2 Zbase(from)
/// omega)); a transformer's are not (see three_phase()'s call site).
void add_branch_shunt(Netlist& net, const std::string& prefix, NodeId from_node, NodeId to_node,
                      double c_half_from, double c_half_to) {
  if (c_half_from > 0.0) {
    net.add_capacitor(prefix + ".ca", from_node, ground, c_half_from);
  }
  if (c_half_to > 0.0) {
    net.add_capacitor(prefix + ".cb", to_node, ground, c_half_to);
  }
}

/// Adds a constant-impedance load's per-phase series branch from `node` to
/// ground: series R (named "<prefix>.r", left out if r == 0) then, for a
/// nonzero reactance, an inductor ("<prefix>.l", x > 0) or capacitor
/// ("<prefix>.c", x < 0) -- an internal mid node "<prefix>.m" is created
/// only when both R and a reactive element are present. Nothing is added
/// when both r == 0 and x == 0 (a zero-power load). Precondition: r >= 0
/// (a passive impedance's real part); the caller rejects r < 0 before
/// this is reached, so it is never silently dropped here.
void add_load_branch(Netlist& net, const std::string& prefix, NodeId node, double r, double x,
                     double omega) {
  NodeId far = node;
  if (r > 0.0) {
    if (x != 0.0) {
      far = net.node(prefix + ".m");
    } else {
      net.add_resistor(prefix + ".r", node, ground, r);
      return;
    }
    net.add_resistor(prefix + ".r", node, far, r);
  }
  if (x > 0.0) {
    net.add_inductor(prefix + ".l", far, ground, x / omega);
  } else if (x < 0.0) {
    net.add_capacitor(prefix + ".c", far, ground, -1.0 / (omega * x));
  }
}

/// Adds a bus's fixed-shunt elements on one phase, straight from `node` to
/// ground (not in series with each other): a resistor ("<prefix>.r") for a
/// nonzero `gs`, and a capacitor ("<prefix>.c", `bs` > 0) or inductor
/// ("<prefix>.l", `bs` < 0) for a nonzero `bs`. `zb` is the bus's own Zbase
/// (never a from-bus's).
void add_fixed_shunt(Netlist& net, const std::string& prefix, NodeId node, double gs, double bs,
                     double zb, double omega) {
  if (gs != 0.0) {
    net.add_resistor(prefix + ".r", node, ground, zb / gs);
  }
  if (bs != 0.0) {
    const double b_siemens = bs / zb;
    if (b_siemens > 0.0) {
      net.add_capacitor(prefix + ".c", node, ground, b_siemens / omega);
    } else {
      net.add_inductor(prefix + ".l", node, ground, -1.0 / (omega * b_siemens));
    }
  }
}

/// What every build step reads (the case and its solution, never null), and
/// the network it writes.
struct Builder {
  const grid::Case* c = nullptr;
  const pf::Solution* solution = nullptr;
  detail::Topology topo;
  detail::ResolvedEvents events;
  /// The breaker switches of each relayed device, by device name, for
  /// add_relayed_devices.
  std::map<std::string, std::array<std::string, 3>> relay_breakers;
  double base_mva = 0.0;
  double omega_rad_s = 0.0;
  Built built;

  /// Power-flow phasor [V, peak] of bus index `i` on `phase`.
  [[nodiscard]] Complex bus_phasor(std::size_t i, int phase) const {
    const grid::Bus& bus = c->buses.at(i);
    const double peak = peak_phase_v(solution->vm.at(i), bus.base_kv);
    const double a = solution->va_rad.at(i) + kPhaseShift.at(static_cast<std::size_t>(phase));
    return Complex{peak * util::cosine(a), peak * util::sine(a)};
  }

  /// The three phase nodes of bus `bus`.
  std::array<NodeId, 3> phase_nodes(const grid::Bus& bus) {
    const std::string name = bus_name(bus);
    std::array<NodeId, 3> nodes{};
    for (int phase = 0; phase < 3; ++phase) {
      nodes.at(static_cast<std::size_t>(phase)) = built.netlist.node(phase_node(name, phase));
    }
    return nodes;
  }
};

/// Nodes, per-bus base voltage and initial phasors (built buses only).
void add_bus_nodes(Builder& b) {
  for (std::size_t i = 0; i < b.c->buses.size(); ++i) {
    if (!b.topo.bus.at(i)) {
      continue;
    }
    const grid::Bus& bus = b.c->buses.at(i);
    const std::string name = bus_name(bus);
    b.built.bus_base_peak_v[bus.number] = peak_phase_v(1.0, bus.base_kv);
    for (int phase = 0; phase < 3; ++phase) {
      std::string node_name = phase_node(name, phase);
      b.built.netlist.node(node_name);
      b.built.phasors.nodes.emplace_back(std::move(node_name), b.bus_phasor(i, phase));
    }
  }
}

/// The three switches of a breaker and the nodes on its far side.
struct Breaker {
  std::array<NodeId, 3> far;
  std::array<std::string, 3> switches;
};

/// A closed three-phase breaker "<prefix>.brk.<phase>" from bus index
/// `bus_idx`'s phase nodes to new nodes "<prefix>.<node_tag>.<phase>"
/// (given the bus's phasor), toggling at `toggles`; returns the new nodes
/// and the switches' names. R_on is kBreakerROnPu Zbase of that bus, not a
/// fixed ohm value: on the 39-bus case's 1 kV bases (Zbase = 0.01 ohm) the
/// switch default of 1e-6 ohm is 1e-4 pu, ten times kBreakerROnPu's upper
/// bound. R_off stays the switch default (1e9 ohm).
Breaker add_breaker(Builder& b, const std::string& prefix, std::string_view node_tag,
                    std::size_t bus_idx, const std::vector<double>& toggles) {
  const grid::Bus& bus = b.c->buses.at(bus_idx);
  const std::string bname = bus_name(bus);
  const double r_on_ohm = kBreakerROnPu * zbase(bus.base_kv, b.base_mva);
  Breaker out{};
  for (int phase = 0; phase < 3; ++phase) {
    const auto p = static_cast<std::size_t>(phase);
    const char ph = kPhaseLetter.at(p);
    std::string node_name = prefix + "." + std::string(node_tag) + "." + ph;
    const NodeId far_node = b.built.netlist.node(node_name);
    out.far.at(p) = far_node;
    out.switches.at(p) = prefix + ".brk." + ph;
    b.built.phasors.nodes.emplace_back(std::move(node_name), b.bus_phasor(bus_idx, phase));
    b.built.netlist.add_switch(out.switches.at(p), b.built.netlist.node(phase_node(bname, phase)),
                               far_node, true, toggles, r_on_ohm);
  }
  return out;
}

/// A transformer branch per phase: ideal ratio n = tap (from_kv / to_kv)
/// plus from-side leakage, and shunt capacitors for its own `b`.
///
/// The ideal ratio sits between the leakage and the to-bus (add_transformer's
/// topology: p1 --leakage-- mid --ideal ratio-- s1,s2), so the leakage that
/// reproduces the power flow's from-side-tap model (Yff = y/tap^2, Yft = Ytf
/// = -y/tap, Ytt = y; src/pf/newton.cpp's branch_flow) is tap^2 times the
/// r_pu/x_pu Zbase(from) figure: referring an impedance across an ideal
/// transformer of ratio n scales it by n^2, and n^2 Zbase(to) = tap^2
/// Zbase(from). A transformer branch can carry a nonzero charging /
/// magnetising `b` (MATPOWER does not reserve `b` for lines, and
/// the 118-bus MATPOWER case has such transformers): the power flow folds
/// j b/2 into Yff scaled by 1/tap^2 like the series term, and into Ytt
/// unscaled, so C(from) = b_pu / (2 tap^2 Zbase(from) omega) and C(to) =
/// b_pu / (2 Zbase(to) omega). The two ends generally differ because a
/// transformer's buses can be on different base kV even at tap == 1.
void add_transformer_branch(Builder& b, const grid::Branch& br, const std::string& base_prefix,
                            const std::array<NodeId, 3>& from_nodes, const SeriesRl& rl) {
  if (rl.c > 0.0) {
    throw NetlistError("three_phase: transformer " + std::to_string(br.from) + "-" +
                       std::to_string(br.to) + " '" + br.id +
                       "' has a negative series reactance; only a line may be a series capacitor");
  }
  const grid::Bus& from_bus = b.c->buses.at(b.c->bus_index(br.from));
  const grid::Bus& to_bus = b.c->buses.at(b.c->bus_index(br.to));
  const double n = br.tap * (from_bus.base_kv / to_bus.base_kv);
  const double tap2 = br.tap * br.tap;
  const double c_half_from =
      (br.b / (tap2 * zbase(from_bus.base_kv, b.base_mva))) / (2.0 * b.omega_rad_s);
  const double c_half_to = (br.b / zbase(to_bus.base_kv, b.base_mva)) / (2.0 * b.omega_rad_s);
  const std::string to_name = bus_name(to_bus);
  for (int phase = 0; phase < 3; ++phase) {
    const std::string name = base_prefix + "." + kPhaseLetter.at(static_cast<std::size_t>(phase));
    const NodeId from_node = from_nodes.at(static_cast<std::size_t>(phase));
    const NodeId to_node = b.built.netlist.node(phase_node(to_name, phase));
    b.built.netlist.add_transformer(name, from_node, ground, to_node, ground, n, rl.l * tap2,
                                    rl.r * tap2);
    add_branch_shunt(b.built.netlist, name, from_node, to_node, c_half_from, c_half_to);
  }
}

/// A line per phase: nominal pi, series R-L and C/2 at each end.
void add_line_branch(Builder& b, const grid::Branch& br, const std::string& base_prefix,
                     const std::array<NodeId, 3>& from_nodes, const SeriesRl& rl) {
  const grid::Bus& from_bus = b.c->buses.at(b.c->bus_index(br.from));
  const std::string to_name = bus_name(b.c->buses.at(b.c->bus_index(br.to)));
  const double c_half = (br.b / zbase(from_bus.base_kv, b.base_mva)) / (2.0 * b.omega_rad_s);
  for (int phase = 0; phase < 3; ++phase) {
    const std::string prefix = base_prefix + "." + kPhaseLetter.at(static_cast<std::size_t>(phase));
    const NodeId from_node = from_nodes.at(static_cast<std::size_t>(phase));
    const NodeId to_node = b.built.netlist.node(phase_node(to_name, phase));
    add_branch_series(b.built.netlist, prefix, from_node, to_node, rl);
    add_branch_shunt(b.built.netlist, prefix, from_node, to_node, c_half, c_half);
  }
}

/// Branches: lines and transformers, per phase; behind a from-end breaker
/// when they have events.
void add_branches(Builder& b) {
  for (std::size_t bi = 0; bi < b.c->branches.size(); ++bi) {
    if (!b.topo.branch.at(bi)) {
      continue;
    }
    const grid::Branch& br = b.c->branches.at(bi);
    const std::size_t from_idx = b.c->bus_index(br.from);
    const grid::Bus& from_bus = b.c->buses.at(from_idx);
    const std::string base_prefix = detail::branch_label(from_bus.number, br.to, br.id);
    const SeriesRl rl = branch_series_rl(br, from_bus.base_kv, b.base_mva, b.omega_rad_s);
    std::array<NodeId, 3> from_nodes = b.phase_nodes(from_bus);
    if (const auto it = b.events.branch_toggles.find(bi); it != b.events.branch_toggles.end()) {
      from_nodes = add_breaker(b, base_prefix, "f", from_idx, it->second).far;
    }
    if (br.is_transformer) {
      add_transformer_branch(b, br, base_prefix, from_nodes, rl);
    } else {
      add_line_branch(b, br, base_prefix, from_nodes, rl);
    }
  }
}

/// A load as a ZIP device: the name and parameters the RMS builder forms
/// too (detail::load_name, detail::zip_load_params), so the two fidelities
/// carry the same device under the same probe name.
void add_zip_load_device(Builder& b, const grid::Load& load, std::size_t bus_idx) {
  const grid::Bus& bus = b.c->buses.at(bus_idx);
  b.built.netlist.add_zip_load(
      detail::load_name(bus.number, load.id), b.phase_nodes(bus),
      detail::zip_load_params(load, bus, b.base_mva, b.c->f_hz, b.solution->vm.at(bus_idx)));
}

/// A load as a per-phase constant impedance Z = |V0|^2 / conj(S0) Zbase at
/// its solved voltage (S0 the shared load law, detail::load_power_at; a load
/// with P0 < 0 is refused by detail::require_passive_load rather than
/// stamped as a negative resistor or, with Q0 = 0 too, silently dropped).
/// Z is formed from S0 in this order, not as 1 / detail::load_admittance_pu:
/// complex division rounds differently in the two orders (see the header),
/// and the EMT waveforms are pinned byte for byte.
void add_constant_impedance_load(Builder& b, const grid::Load& load, std::size_t bus_idx) {
  const grid::Bus& bus = b.c->buses.at(bus_idx);
  const double v0 = b.solution->vm.at(bus_idx);
  detail::require_passive_load(load, v0);
  const Complex s0 = detail::load_power_at(load, v0);
  if (s0.real() == 0.0 && s0.imag() == 0.0) {
    return;
  }
  const Complex z0 =
      util::divide(Complex(v0 * v0, 0.0), std::conj(s0)) * zbase(bus.base_kv, b.base_mva);
  const std::string name = bus_name(bus);
  for (int phase = 0; phase < 3; ++phase) {
    const std::string prefix =
        name + ".load#" + load.id + "." + kPhaseLetter.at(static_cast<std::size_t>(phase));
    const NodeId node = b.built.netlist.node(phase_node(name, phase));
    add_load_branch(b.built.netlist, prefix, node, z0.real(), z0.imag(), b.omega_rad_s);
  }
}

void add_loads(Builder& b, bool as_zip) {
  for (const grid::Load& load : b.c->loads) {
    if (!detail::load_is_built(*b.c, b.topo, load)) {
      continue;
    }
    const std::size_t bus_idx = b.c->bus_index(load.bus);
    if (as_zip) {
      add_zip_load_device(b, load, bus_idx);
    } else {
      add_constant_impedance_load(b, load, bus_idx);
    }
  }
}

/// Fixed shunts: per phase, parallel R (Gs) and C or L (Bs). A negative Gs
/// is a negative resistor, not representable passively; add_resistor()
/// would reject it too, but naming the generated element rather than the
/// bus, so it is rejected here first.
void add_fixed_shunts(Builder& b) {
  for (std::size_t bus_idx = 0; bus_idx < b.c->buses.size(); ++bus_idx) {
    const grid::Bus& bus = b.c->buses.at(bus_idx);
    if ((bus.gs == 0.0 && bus.bs == 0.0) || !b.topo.bus.at(bus_idx)) {
      continue;
    }
    if (bus.gs < 0.0) {
      throw NetlistError("three_phase: bus " + std::to_string(bus.number) +
                         " has a negative fixed-shunt conductance (Gs = " + std::to_string(bus.gs) +
                         " pu); a negative-conductance shunt is not representable as a resistor");
    }
    const std::string name = bus_name(bus);
    const double zb = zbase(bus.base_kv, b.base_mva);
    for (int phase = 0; phase < 3; ++phase) {
      const std::string prefix =
          name + ".shunt." + kPhaseLetter.at(static_cast<std::size_t>(phase));
      const NodeId node = b.built.netlist.node(phase_node(name, phase));
      add_fixed_shunt(b.built.netlist, prefix, node, bus.gs, bus.bs, zb, b.omega_rad_s);
    }
  }
}

/// An ideal three-phase sinusoidal source "<machine>.<phase>" at the bus's
/// power-flow phasor.
void add_ideal_source(Builder& b, const std::string& machine, std::size_t bus_idx) {
  const grid::Bus& bus = b.c->buses.at(bus_idx);
  const std::string bname = bus_name(bus);
  const double peak = peak_phase_v(b.solution->vm.at(bus_idx), bus.base_kv);
  for (int phase = 0; phase < 3; ++phase) {
    const double a =
        b.solution->va_rad.at(bus_idx) + kPhaseShift.at(static_cast<std::size_t>(phase));
    const NodeId node = b.built.netlist.node(phase_node(bname, phase));
    const std::string name = machine + "." + kPhaseLetter.at(static_cast<std::size_t>(phase));
    b.built.netlist.add_voltage_source(
        name, node, ground,
        Sine{.amplitude = peak, .freq_hz = b.c->f_hz, .phase_rad = a + (std::numbers::pi / 2.0)});
  }
}

/// The Netlist record of a governor, one overload per alternative of
/// control::GovernorParams. `vmin_tol_pu`: TGOV1's initial tolerance below
/// VMIN.
void add_governor(Netlist& net, const std::string& machine, const control::GastParams& p,
                  double /*vmin_tol_pu*/) {
  net.add_gast(machine, p);
}
void add_governor(Netlist& net, const std::string& machine, control::Tgov1Params p,
                  double vmin_tol_pu) {
  p.vmin_tol_pu = vmin_tol_pu;
  net.add_tgov1(machine, p);
}
void add_governor(Netlist& net, const std::string& machine, const control::HygovParams& p,
                  double /*vmin_tol_pu*/) {
  net.add_hygov(machine, p);
}

/// Controls of `gen` from `dyn` (detail::controls_of): exciter first (a
/// stabiliser feeds it), then governor and stabiliser.
void add_controls(Netlist& net, const grid::Dynamics& dyn, const grid::Generator& gen,
                  const std::string& machine, double vmin_tol_pu) {
  const detail::GeneratorControls controls = detail::controls_of(dyn, gen);
  if (controls.sexs) {
    net.add_sexs(machine, *controls.sexs);
  }
  if (controls.governor) {
    std::visit([&](const auto& p) { add_governor(net, machine, p, vmin_tol_pu); },
               *controls.governor);
  }
  if (controls.ieeest) {
    net.add_ieeest(machine, *controls.ieeest);
  }
}

/// Generator gi's terminal nodes: the bus's phase nodes, or, for a gen_trip
/// (the breaker toggles at the trip time) or a relayed generator (the same
/// breaker with no scheduled toggle), the far
/// nodes of a breaker "<device>.brk.<phase>" from the bus.
struct Terminal {
  std::array<NodeId, 3> nodes;
  std::array<std::string, 3> breaker;  // empty names without one
  std::optional<double> trip_s;
  bool relayed = false;
};

Terminal add_terminal(Builder& b, std::size_t gi, const std::string& device, std::size_t bus_idx) {
  Terminal t{.nodes = b.phase_nodes(b.c->buses.at(bus_idx)),
             .breaker = {},
             .trip_s = {},
             .relayed = b.events.relayed.contains(gi)};
  if (const auto trip = b.events.gen_trips.find(gi); trip != b.events.gen_trips.end()) {
    t.trip_s = trip->second;
  }
  if (t.trip_s || t.relayed) {
    Breaker br = add_breaker(b, device, "term", bus_idx,
                             t.trip_s ? std::vector<double>{*t.trip_s} : std::vector<double>{});
    t.nodes = br.far;
    t.breaker = std::move(br.switches);
  }
  return t;
}

/// A GENROU machine with its controls at its terminal (add_terminal),
/// tripped at its gen_trip's time or registered as relayed.
void add_genrou_machine(Builder& b, const grid::Dynamics& dyn, std::size_t gi,
                        const std::string& machine, std::size_t bus_idx) {
  const grid::Generator& gen = b.c->generators.at(gi);
  const grid::Bus& bus = b.c->buses.at(bus_idx);
  const grid::MachineDynamics& md = detail::machine_record(dyn, gen);
  Terminal t = add_terminal(b, gi, machine, bus_idx);
  const GenrouParams gp = detail::genrou_params(md, gen, bus, b.c->f_hz);
  b.built.netlist.add_genrou(
      machine, t.nodes, gp, {b.solution->p_gen.at(gi), b.solution->q_gen.at(gi)}, b.base_mva,
      util::polar(b.solution->vm.at(bus_idx), b.solution->va_rad.at(bus_idx)));
  // The bus's residual bound capped at
  // kVminClampMaxPu, both on the system base, then on the machine base; none
  // without the stored state's print precision.
  const std::vector<double>& bound = b.solution->residual_bound_pu;
  const double vmin_tol_pu = bound.empty() ? 0.0
                                           : std::min(bound.at(bus_idx), control::kVminClampMaxPu) *
                                                 b.base_mva / gp.mbase_mva;
  add_controls(b.built.netlist, dyn, gen, machine, vmin_tol_pu);
  if (t.trip_s) {
    b.built.netlist.trip_genrou(machine, *t.trip_s);
  } else if (t.relayed) {
    b.relay_breakers.emplace(machine, std::move(t.breaker));
  }
}

/// A WECC inverter at generator gi's power-flow point (its record's mbase,
/// else the generator's MBASE; the bus's base kV; the case frequency), at
/// its terminal (add_terminal), tripped at its gen_trip's time or
/// registered as relayed: at the trip its breaker opens and it injects
/// nothing (src/devices/wecc_ibr.hpp).
void add_wecc_ibr_device(Builder& b, const grid::IbrDynamics& rec, std::size_t gi,
                         const std::string& name, std::size_t bus_idx) {
  const grid::Generator& gen = b.c->generators.at(gi);
  const grid::Bus& bus = b.c->buses.at(bus_idx);
  Terminal t = add_terminal(b, gi, name, bus_idx);
  b.built.netlist.add_wecc_ibr(
      name, t.nodes, detail::wecc_ibr_params(rec, gen, bus, b.c->f_hz),
      {b.solution->p_gen.at(gi), b.solution->q_gen.at(gi)}, b.base_mva,
      util::polar(b.solution->vm.at(bus_idx), b.solution->va_rad.at(bus_idx)));
  if (t.trip_s) {
    b.built.netlist.trip_wecc_ibr(name, *t.trip_s);
  } else if (t.relayed) {
    b.relay_breakers.emplace(name, std::move(t.breaker));
  }
}

/// Two inverters at one bus
/// share its damper only on the same terminal nodes. A gen_trip or a relay
/// puts an inverter behind its own breaker on far nodes, so two inverters
/// at one bus of which any has a breaker would each carry the node's whole
/// damper across the closed breakers: refused until that is designed.
void check_shared_inverter_buses(const Builder& b, const grid::Dynamics& dynamics) {
  std::map<std::size_t, std::vector<std::size_t>> by_bus;
  for (std::size_t gi = 0; gi < b.c->generators.size(); ++gi) {
    const grid::Generator& gen = b.c->generators.at(gi);
    if (detail::generator_is_built(*b.c, b.topo, gen) &&
        detail::ibr_record(dynamics, gen) != nullptr) {
      by_bus[b.c->bus_index(gen.bus)].push_back(gi);
    }
  }
  for (const auto& [bus_idx, units] : by_bus) {
    const auto behind_breaker = [&](std::size_t gi) {
      return b.events.gen_trips.contains(gi) || b.events.relayed.contains(gi);
    };
    if (units.size() < 2 || std::ranges::none_of(units, behind_breaker)) {
      continue;
    }
    const grid::Generator& g0 = b.c->generators.at(units[0]);
    const grid::Generator& g1 = b.c->generators.at(units[1]);
    throw NetlistError(
        "three_phase: inverters " + detail::generator_name(g0.bus, g0.id) + " and " +
        detail::generator_name(g1.bus, g1.id) + " at bus " +
        std::to_string(b.c->buses.at(bus_idx).number) +
        " with a gen_trip or a relay on either: each would sit behind its own breaker and carry "
        "the bus's whole damper, which is not designed");
  }
}

/// A GFL-AVG inverter at generator gi's power-flow point (its record's
/// mbase, else the generator's MBASE; the bus's base kV; the case
/// frequency), at its terminal (add_terminal), tripped at its gen_trip's
/// time behind the breaker add_terminal adds, or registered as relayed
/// (src/devices/gfl_avg.hpp).
void add_gfl_device(Builder& b, const grid::GflDynamics& rec, std::size_t gi,
                    const std::string& name, std::size_t bus_idx) {
  const grid::Generator& gen = b.c->generators.at(gi);
  const grid::Bus& bus = b.c->buses.at(bus_idx);
  Terminal t = add_terminal(b, gi, name, bus_idx);
  b.built.netlist.add_gfl_avg(
      name, t.nodes, rec.params,
      {.mbase_mva = rec.mbase.value_or(gen.mbase), .vbase_kv = bus.base_kv, .f_hz = b.c->f_hz},
      {b.solution->p_gen.at(gi), b.solution->q_gen.at(gi)}, b.base_mva,
      util::polar(b.solution->vm.at(bus_idx), b.solution->va_rad.at(bus_idx)));
  if (t.trip_s) {
    b.built.netlist.trip_gfl_avg(name, *t.trip_s);
  } else if (t.relayed) {
    b.relay_breakers.emplace(name, std::move(t.breaker));
  }
}

/// Generators: ideal sources, or with `dynamics` WECC inverters (generators
/// with an [[ibr]] record), GFL-AVG inverters (an [[ibr_gfl]] record) and
/// GENROU machines (the others).
void add_generators(Builder& b, const grid::Dynamics* dynamics) {
  if (dynamics != nullptr) {
    check_shared_inverter_buses(b, *dynamics);
  }
  for (std::size_t gi = 0; gi < b.c->generators.size(); ++gi) {
    const grid::Generator& gen = b.c->generators.at(gi);
    const std::size_t bus_idx = b.c->bus_index(gen.bus);
    if (!detail::generator_is_built(*b.c, b.topo, gen)) {
      continue;
    }
    const std::string machine = detail::generator_name(gen.bus, gen.id);
    if (dynamics == nullptr) {
      b.built.generator_names.push_back(machine);
      add_ideal_source(b, machine, bus_idx);
    } else if (const grid::IbrDynamics* ibr = detail::ibr_record(*dynamics, gen)) {
      b.built.ibr_names.push_back(machine);
      add_wecc_ibr_device(b, *ibr, gi, machine, bus_idx);
    } else if (const grid::GflDynamics* gfl = detail::gfl_record(*dynamics, gen)) {
      b.built.ibr_names.push_back(machine);
      add_gfl_device(b, *gfl, gi, machine, bus_idx);
    } else {
      b.built.generator_names.push_back(machine);
      add_genrou_machine(b, *dynamics, gi, machine, bus_idx);
    }
  }
}

/// Every relayed device registered with its breaker in the order both
/// engines share (detail::relayed_device_names).
void add_relayed_devices(Builder& b) {
  for (const std::string& name : detail::relayed_device_names(*b.c, b.events)) {
    b.built.netlist.add_relayed_device(name, b.relay_breakers.at(name));
  }
}

/// Bus faults: three switches to ground per fault.
void add_bus_faults(Builder& b) {
  for (const auto& [index, fault] : b.events.faults) {
    const grid::Bus& bus = b.c->buses.at(b.c->bus_index(fault.bus));
    const std::string bname = bus_name(bus);
    const double r_on_ohm = fault.r_pu * zbase(bus.base_kv, b.base_mva);
    for (int phase = 0; phase < 3; ++phase) {
      b.built.netlist.add_switch(bname + ".fault" + std::to_string(index) + "." +
                                     kPhaseLetter.at(static_cast<std::size_t>(phase)),
                                 b.built.netlist.node(phase_node(bname, phase)), ground, false,
                                 {fault.t, fault.t + fault.duration}, r_on_ohm, 1e9);
    }
  }
}

Built build(const grid::Case& solved_case, const pf::Solution& solution,
            const grid::Dynamics* dynamics, const Options& options) {
  grid::validate(solved_case);
  detail::Topology topo = detail::built_topology(solved_case);
  detail::check_build_inputs(solved_case, solution, dynamics, topo, "three_phase",
                             detail::SharedBus::AllowWithDynamics);
  detail::ResolvedEvents events =
      detail::resolve_events(solved_case, topo, options.events, dynamics != nullptr);
  detail::resolve_relayed(solved_case, topo, options.relayed, dynamics != nullptr, events);
  Builder b{.c = &solved_case,
            .solution = &solution,
            .topo = std::move(topo),
            .events = std::move(events),
            .relay_breakers = {},
            .base_mva = solved_case.base_mva,
            .omega_rad_s = 2.0 * std::numbers::pi * solved_case.f_hz,
            .built = {}};
  b.built.phasors.frequency_hz = solved_case.f_hz;
  b.built.generator_model.kind =
      dynamics != nullptr ? GeneratorModel::Kind::Genrou : GeneratorModel::Kind::IdealSource;
  add_bus_nodes(b);
  add_branches(b);
  add_loads(b, options.loads_as_zip);
  add_fixed_shunts(b);
  add_generators(b, dynamics);
  add_relayed_devices(b);
  add_bus_faults(b);
  for (const ExternalIo& e : options.externals) {
    b.built.netlist.add_external_io(e);
  }
  return std::move(b.built);
}

}  // namespace

Built three_phase(const grid::Case& solved_case, const pf::Solution& solution,
                  const Options& options) {
  return build(solved_case, solution, nullptr, options);
}

Built three_phase(const grid::Case& solved_case, const pf::Solution& solution,
                  const grid::Dynamics& dynamics, const Options& options) {
  return build(solved_case, solution, &dynamics, options);
}

}  // namespace dommel::build
