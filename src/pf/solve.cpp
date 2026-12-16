// pf::solve and pf::with_solution: the starting point, the Newton solve
// (src/pf/newton.cpp) and the Solution built from its result.

#include "dommel/errors.hpp"
#include "dommel/pf/power_flow.hpp"

#include "pf/controls.hpp"
#include "pf/generation_share.hpp"
#include "pf/network.hpp"

#include <cstddef>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

namespace dommel::pf {

namespace {

using detail::BusData;
using detail::ControlledSolve;
using detail::NewtonResult;
using detail::QState;
using detail::TapGroup;

constexpr double kDegToRad = std::numbers::pi / 180.0;
constexpr double kRadToDeg = 180.0 / std::numbers::pi;

Eigen::VectorXd initial_vm(const std::vector<BusData>& bus, const grid::Case& case_in,
                           const Options& options) {
  const std::size_t n = case_in.buses.size();
  Eigen::VectorXd vm(static_cast<Eigen::Index>(n));
  for (std::size_t i = 0; i < n; ++i) {
    const grid::BusType type = bus.at(i).type;
    if (type == grid::BusType::PV || type == grid::BusType::Slack) {
      vm(static_cast<Eigen::Index>(i)) = bus.at(i).vm_setpoint;
    } else {
      // PQ (solved from here) or Isolated/anything else (never a Newton
      // unknown -- see make_formulation -- so it must read back exactly
      // Bus::vm, untouched; BusData::vm_setpoint is only ever populated for
      // PV/Slack and would silently read its 0.0 default here otherwise).
      // flat_start only overrides the PQ case: an Isolated bus isn't being
      // solved for, so there is nothing for "flat" to mean for it.
      const bool flat_here = options.flat_start && type == grid::BusType::PQ;
      vm(static_cast<Eigen::Index>(i)) = flat_here ? 1.0 : case_in.buses.at(i).vm;
    }
  }
  return vm;
}

Eigen::VectorXd initial_va(const grid::Case& case_in, const Options& options) {
  const std::size_t n = case_in.buses.size();
  Eigen::VectorXd va(static_cast<Eigen::Index>(n));
  for (std::size_t i = 0; i < n; ++i) {
    const grid::Bus& b = case_in.buses.at(i);
    // flat_start resets every angle that's actually a Newton unknown (PV or
    // PQ) to 0. The slack angle is always Bus::va_deg (never iterated, see
    // make_formulation), and so is an Isolated bus's angle (also never a
    // Newton unknown): both must read back exactly what was given, "flat"
    // or not.
    const bool flat_here =
        options.flat_start && (b.type == grid::BusType::PV || b.type == grid::BusType::PQ);
    va(static_cast<Eigen::Index>(i)) = flat_here ? 0.0 : (b.va_deg * kDegToRad);
  }
  return va;
}

/// Each in-service generator's solved P/Q: its bus's net injection plus the
/// bus's own load at the solved voltage, split among the bus's generators
/// by detail::share_generation (MATPOWER's pfsoln rule). A PV or slack
/// bus's Q was found by the solve, or is held at its generators' summed
/// limit (`Free`: every generator at the same fraction of its range); a PQ
/// bus's is its generators' own `qg` (`Fixed`).
void credit_generators(const grid::Case& case_in, const std::vector<BusData>& bus,
                       const NewtonResult& res, Solution& sol) {
  const std::size_t n = case_in.buses.size();
  std::vector<double> p_bus(n, 0.0);
  std::vector<double> q_bus(n, 0.0);
  std::vector<detail::BusQ> bus_q(n, detail::BusQ::Fixed);
  for (std::size_t i = 0; i < n; ++i) {
    const auto k = static_cast<Eigen::Index>(i);
    p_bus.at(i) = res.s(k).real() + detail::load_p(bus.at(i), res.vm(k));
    q_bus.at(i) = res.s(k).imag() + detail::load_q(bus.at(i), res.vm(k));
    const grid::BusType type = bus.at(i).type;
    if (type == grid::BusType::PV || type == grid::BusType::Slack) {
      bus_q.at(i) = detail::BusQ::Free;
    }
  }
  detail::share_generation(case_in, p_bus, q_bus, bus_q, sol);
}

QLimit q_limit_flag(const grid::Generator& g, double q, QState bus_state, double tol_q) {
  if (bus_state == QState::AtMax) {
    return QLimit::AtMax;
  }
  if (bus_state == QState::AtMin) {
    return QLimit::AtMin;
  }
  if (q > g.qmax + tol_q) {
    return QLimit::AboveMax;
  }
  return q < g.qmin - tol_q ? QLimit::BelowMin : QLimit::Within;
}

/// Each generator's reactive output against its own limits, from the
/// solved and shared Q.
std::vector<QLimit> q_limit_flags(const grid::Case& c, const std::vector<QState>& q_state,
                                  const Solution& sol) {
  std::vector<QLimit> flags(c.generators.size(), QLimit::Within);
  for (std::size_t g = 0; g < c.generators.size(); ++g) {
    const grid::Generator& gen = c.generators.at(g);
    if (!gen.in_service || c.buses.at(c.bus_index(gen.bus)).type == grid::BusType::Isolated) {
      continue;
    }
    flags.at(g) = q_limit_flag(gen, sol.q_gen.at(g), q_state.at(c.bus_index(gen.bus)),
                               detail::q_limit_tolerance(c));
  }
  return flags;
}

bool in_band(double v, double lo, double hi) {
  return v >= lo && v <= hi;
}

/// Every tap control's outcome. Locked or inactive controls keep their case
/// position; an adjusted group's members report their shifted positions.
std::vector<TapControlResult> tap_results(const grid::Case& c, const ControlledSolve& cs) {
  std::vector<TapControlResult> out;
  for (const grid::TapControl& t : c.tap_controls) {
    const double v = cs.res.vm(static_cast<Eigen::Index>(c.bus_index(t.controlled_bus)));
    const bool active = grid::branch_active(c, c.branches.at(t.branch));
    const TapStatus status = !active                        ? TapStatus::Inactive
                             : in_band(v, t.vm_lo, t.vm_hi) ? TapStatus::InBand
                                                            : TapStatus::OutOfBand;
    out.push_back({.status = status, .position = t.position0});
  }
  for (std::size_t gi = 0; gi < cs.problem.groups.size(); ++gi) {
    const TapGroup& g = cs.problem.groups.at(gi);
    const int n = cs.n.at(gi);
    const double v = cs.res.vm(static_cast<Eigen::Index>(g.bus));
    const TapStatus status = !in_band(v, g.vm_lo, g.vm_hi) ? TapStatus::AtLimit
                             : n == 0                      ? TapStatus::InBand
                                                           : TapStatus::Moved;
    for (const detail::TapMember& m : g.members) {
      out.at(m.control) = {.status = status, .position = m.position0 + (m.sign * n)};
    }
  }
  return out;
}

/// The power flow models a generator that regulates its own bus as a
/// conventional machine. An in-service generator at a voltage-controlled
/// (PV or slack) bus that regulates a remote bus (grid::Generator::reg_bus)
/// or whose wind control mode is set (grid::Generator::wind_mode) is
/// refused, since either would change how it regulates and neither is
/// modelled.
void require_modelled_generators(const grid::Case& c) {
  for (const grid::Generator& g : c.generators) {
    const grid::BusType type = c.buses.at(c.bus_index(g.bus)).type;
    if (!g.in_service || (type != grid::BusType::PV && type != grid::BusType::Slack)) {
      continue;
    }
    if (g.reg_bus != 0) {
      throw NetlistError("power flow: generator '" + g.id + "' at bus " + std::to_string(g.bus) +
                         " regulates bus " + std::to_string(g.reg_bus) +
                         " (remote voltage regulation), which the power flow does not model");
    }
    if (g.wind_mode != 0) {
      throw NetlistError("power flow: generator '" + g.id + "' at bus " + std::to_string(g.bus) +
                         " has wind control mode WMOD = " + std::to_string(g.wind_mode) +
                         " at a voltage-controlled bus; the power flow does not model it");
    }
  }
}

/// A case with enabled tap controls needs an explicit choice.
void require_tap_choice(const grid::Case& c, const Options& options) {
  if (c.tap_controls.empty() || options.tap_adjustment.has_value()) {
    return;
  }
  const grid::TapControl& t = c.tap_controls.front();
  const grid::Branch& br = c.branches.at(t.branch);
  throw NetlistError(t.source + ": transformer " + std::to_string(br.from) + "-" +
                     std::to_string(br.to) +
                     " has enabled voltage control (COD1 = 1); set tap_adjustment to \"lock\" or "
                     "\"adjust\" ([power_flow] in a case file, --tap-adjustment on the command "
                     "line)");
}

Solution make_solution(const grid::Case& case_in, const std::vector<BusData>& bus,
                       const ControlledSolve& cs) {
  Solution sol;
  sol.vm.resize(case_in.buses.size());
  sol.va_rad.resize(case_in.buses.size());
  for (std::size_t i = 0; i < case_in.buses.size(); ++i) {
    sol.vm.at(i) = cs.res.vm(static_cast<Eigen::Index>(i));
    sol.va_rad.at(i) = cs.res.va(static_cast<Eigen::Index>(i));
  }
  credit_generators(case_in, bus, cs.res, sol);
  sol.q_limit = q_limit_flags(case_in, cs.q_state, sol);
  sol.flows.resize(case_in.branches.size());
  for (std::size_t k = 0; k < case_in.branches.size(); ++k) {
    sol.flows.at(k) =
        detail::branch_flow(case_in, case_in.branches.at(k), cs.problem.taps.at(k), cs.res.v);
  }
  sol.tap = cs.problem.taps;
  sol.tap_controls = tap_results(case_in, cs);
  sol.iterations = cs.iterations;
  sol.rounds = cs.rounds;
  sol.max_mismatch = cs.res.max_mismatch;
  return sol;
}

}  // namespace

Solution solve(const grid::Case& case_in, const Options& options) {
  grid::validate(case_in);
  if (case_in.buses.empty()) {
    throw SolverError("power flow: case has no buses");
  }
  require_modelled_generators(case_in);
  require_tap_choice(case_in, options);
  std::vector<BusData> bus = detail::aggregate_buses(case_in);
  const bool adjust = options.tap_adjustment == TapAdjustment::Adjust;
  Eigen::VectorXd vm = initial_vm(bus, case_in, options);
  Eigen::VectorXd va = initial_va(case_in, options);
  const std::vector<TapGroup> groups =
      adjust ? detail::make_tap_groups(case_in) : std::vector<TapGroup>{};
  const ControlledSolve cs =
      detail::solve_with_controls(case_in, bus, groups, std::move(vm), std::move(va), options,
                                  detail::round_bound(bus, groups, options));
  return make_solution(case_in, bus, cs);
}

grid::Case with_solution(grid::Case case_in, const Solution& solution) {
  for (std::size_t i = 0; i < case_in.buses.size(); ++i) {
    case_in.buses.at(i).vm = solution.vm.at(i);
    case_in.buses.at(i).va_deg = solution.va_rad.at(i) * kRadToDeg;
  }
  for (std::size_t g = 0; g < case_in.generators.size(); ++g) {
    case_in.generators.at(g).pg = solution.p_gen.at(g);
    case_in.generators.at(g).qg = solution.q_gen.at(g);
  }
  for (std::size_t k = 0; k < case_in.branches.size(); ++k) {
    case_in.branches.at(k).tap = solution.tap.at(k);
  }
  // A moved ratio is now the case ratio: its control's case position moves
  // with it, so the solved case passes grid::validate's position check.
  for (std::size_t k = 0; k < case_in.tap_controls.size(); ++k) {
    case_in.tap_controls.at(k).position0 = solution.tap_controls.at(k).position;
  }
  return case_in;
}

}  // namespace dommel::pf
