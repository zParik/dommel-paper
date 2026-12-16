// Tap groups and generator reactive limits on one active set of Newton
// solves. The rules are the stepping of a tap group on its group variable and
// the complementarity form of the reactive limits, with one joint active set
// and guards on the number of rounds.

#include "pf/controls.hpp"

#include "dommel/errors.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <iterator>
#include <limits>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace dommel::pf::detail {

namespace {

// Reactive-limit tolerance: MATPOWER's opf.violation default, 5e-6 in the
// units of QG, Mvar (lib/mpoption.m:227, applied at lib/runpf.m:368).
constexpr double kQLimitTolMvar = 5e-6;
// Voltage margin past the setpoint before a bus held at a limit returns to
// voltage control. The value is a conjecture.
constexpr double kReturnTolPu = 1e-8;
// Returns to voltage control allowed per bus: powsybl OpenLoadFlow's
// reactiveLimitsMaxPqPvSwitch default; exceeding it is an error here.
constexpr int kMaxReturnsPerBus = 3;
// A sensitivity by which a group's whole shift range moves its bus by less
// than this has no meaningful sign, so the CONT1 side check skips it
// ("CONT1 side check"); a conjecture.
constexpr double kSignificantShiftPu = 1e-9;
// Changes one bus may make in the joint loop's bound: to a limit, then
// three returns each followed by another switch.
constexpr int kMaxChangesPerBus = 1 + (2 * kMaxReturnsPerBus);

/// The joint configuration: each bus's reactive state and returns so far,
/// and each group's integer position shift.
struct ActiveSet {
  std::vector<QState> q;
  std::vector<int> returns;
  std::vector<int> n;
};

/// The group stepped by one position in the previous round, and the side of
/// its band its bus was on before the step (+1 below, -1 above).
struct LastStep {
  std::size_t group = kNoGroup;
  int from_side = 0;
};

bool limit_eligible(const BusData& b) {
  return b.type == grid::BusType::PV && b.has_gen;
}

std::string bus_label(const grid::Case& c, std::size_t i) {
  return std::to_string(c.buses.at(i).number);
}

TapMember make_member(const grid::Case& c, std::size_t k) {
  const grid::TapControl& t = c.tap_controls.at(k);
  return TapMember{.branch = t.branch,
                   .control = k,
                   .t0 = c.branches.at(t.branch).tap,
                   .tap_lo = t.tap_lo,
                   .step = (t.tap_hi - t.tap_lo) / static_cast<double>(t.positions - 1),
                   .position0 = t.position0,
                   .sign = t.on_winding1_side ? 1 : -1};
}

// Narrows the group's shift range to keep this member's position
// position0 + sign n inside [0, positions - 1].
void narrow_range(TapGroup& group, const grid::TapControl& t, int sign) {
  const int down = -t.position0;
  const int up = t.positions - 1 - t.position0;
  group.n_lo = std::max(group.n_lo, sign > 0 ? down : -up);
  group.n_hi = std::min(group.n_hi, sign > 0 ? up : -down);
}

// ---- generators ----------------------------

QState next_q_state(const BusData& b, QState current, double q, double v, double tol_q) {
  switch (current) {
    case QState::Regulating:
      if (q > b.qmax + tol_q) {
        return QState::AtMax;
      }
      return q < b.qmin - tol_q ? QState::AtMin : QState::Regulating;
    case QState::AtMax:
      return v > b.vm_setpoint + kReturnTolPu ? QState::Regulating : QState::AtMax;
    case QState::AtMin:
      return v < b.vm_setpoint - kReturnTolPu ? QState::Regulating : QState::AtMin;
  }
  return current;
}

// ---- tap groups -----------------------------------------------

// +1 when the group's bus is below its band, -1 above, 0 inside.
int band_side(const TapGroup& g, const NewtonResult& res) {
  const double v = res.vm(static_cast<Eigen::Index>(g.bus));
  if (v < g.vm_lo) {
    return 1;
  }
  return v > g.vm_hi ? -1 : 0;
}

// How far the group's bus is outside its band, or 0 when it is inside or
// the group is at the limit that would move it toward the band.
double stepping_need(const TapGroup& g, int n, const NewtonResult& res) {
  const double v = res.vm(static_cast<Eigen::Index>(g.bus));
  const int side = band_side(g, res);
  if ((side > 0 && n >= g.n_hi) || (side < 0 && n <= g.n_lo)) {
    return 0.0;
  }
  return side > 0 ? g.vm_lo - v : (side < 0 ? v - g.vm_hi : 0.0);
}

// A bus that one position of its own group carried from one side of the
// band to the other, with every other quantity of the configuration
// unchanged, cannot be held inside that band by these transformers
// (the band is narrower than one tap step here).
void check_crossing(const grid::Case& c, const std::vector<TapGroup>& groups,
                    const NewtonResult& res, const LastStep& last) {
  if (last.group == kNoGroup) {
    return;
  }
  const TapGroup& g = groups.at(last.group);
  if (band_side(g, res) != -last.from_side) {
    return;
  }
  throw SolverError(std::format(
      "power flow: one tap position of transformers {} moves bus {} from the {} side of its "
      "band [{:.6g}, {:.6g}] pu to {:.6g} pu on the other side: the band is narrower than one "
      "tap step at this operating point",
      group_label(c, g), bus_label(c, g.bus), last.from_side > 0 ? "low" : "high", g.vm_lo, g.vm_hi,
      res.vm(static_cast<Eigen::Index>(g.bus))));
}

// Moves group gi one position toward its band, after checking
// with the Jacobian sensitivity dV/dn that its ratios move its bus the way
// the CONT1 side declares. A group that cannot move its bus still steps
// one position at a time: the tap also moves the tap-side bus's voltage,
// and with it that bus's reactive state, so skipping positions can skip
// the one where the band is met.
void step_group(const grid::Case& c, const Problem& p, const NewtonResult& res, std::size_t gi,
                ActiveSet& s, LastStep& last) {
  const TapGroup& g = p.groups.at(gi);
  const int side = band_side(g, res);
  const double sigma = voltage_sensitivity(c, p, res, gi);
  const bool significant =
      std::abs(sigma) * static_cast<double>(g.n_hi - g.n_lo) >= kSignificantShiftPu;
  if (significant && sigma < 0.0) {
    throw SolverError(std::format(
        "power flow: transformers {} are declared (CONT1) to raise bus {} by moving their ratios "
        "one way, but dV/dn = {:.6g} pu per position at the solution says the other",
        group_label(c, g), bus_label(c, g.bus), sigma));
  }
  s.n.at(gi) += side;
  last = {.group = gi, .from_side = side};
}

// ---- the joint loop ----------------------------------

Problem make_problem(const grid::Case& c, const std::vector<BusData>& bus,
                     const std::vector<TapGroup>& groups, const ActiveSet& s) {
  Problem p;
  p.bus = bus;
  p.groups = groups;
  p.form = make_formulation(bus, s.q);
  for (const grid::Branch& br : c.branches) {
    p.taps.push_back(br.tap);
  }
  for (std::size_t gi = 0; gi < groups.size(); ++gi) {
    for (const TapMember& m : groups.at(gi).members) {
      p.taps.at(m.branch) = member_tap(m, s.n.at(gi));
    }
  }
  return p;
}

// A regulating PV bus's magnitude is its setpoint, not an unknown: after
// a return from a reactive limit the warm start still holds the voltage the
// bus had while limited, which the Newton system would otherwise keep.
void hold_regulated_voltages(const std::vector<BusData>& bus, const ActiveSet& s,
                             Eigen::VectorXd& vm) {
  for (std::size_t i = 0; i < bus.size(); ++i) {
    if (limit_eligible(bus.at(i)) && s.q.at(i) == QState::Regulating) {
      vm(static_cast<Eigen::Index>(i)) = bus.at(i).vm_setpoint;
    }
  }
}

// Moves to the next configuration after a converged round: generators
// first; otherwise one tap group by one position. Returns whether anything
// changed.
bool next_configuration(const grid::Case& c, const std::vector<BusData>& bus, const Problem& p,
                        const NewtonResult& res, ActiveSet& s, const Options& options,
                        LastStep& last) {
  if (options.enforce_q_limits && update_generators(c, bus, res, s.q, s.returns)) {
    last = {};
    return true;
  }
  check_crossing(c, p.groups, res, last);
  const std::size_t gi = group_to_step(p.groups, s.n, res);
  if (gi == kNoGroup) {
    return false;
  }
  step_group(c, p, res, gi, s, last);
  return true;
}

std::vector<int> configuration_key(const ActiveSet& s) {
  std::vector<int> key;
  key.reserve(s.q.size() + s.n.size());
  for (const QState q : s.q) {
    key.push_back(static_cast<int>(q));
  }
  key.insert(key.end(), s.n.begin(), s.n.end());
  return key;
}

std::string configuration_label(const grid::Case& c, const std::vector<TapGroup>& groups,
                                const ActiveSet& s) {
  std::string label = "buses at a reactive limit: [";
  for (std::size_t i = 0; i < s.q.size(); ++i) {
    if (s.q.at(i) != QState::Regulating) {
      label += " " + bus_label(c, i);
    }
  }
  label += " ]; tap groups:";
  for (std::size_t gi = 0; gi < groups.size(); ++gi) {
    label += std::format(" {} at shift {}", group_label(c, groups.at(gi)), s.n.at(gi));
  }
  return label;
}

// A group whose bus a generator holds at a setpoint outside its band has
// contradictory data ("Controlled bus held by a generator").
void check_held_buses(const grid::Case& c, const std::vector<BusData>& bus,
                      const std::vector<TapGroup>& groups) {
  for (const TapGroup& g : groups) {
    const BusData& b = bus.at(g.bus);
    const bool held = b.type == grid::BusType::PV || b.type == grid::BusType::Slack;
    if (held && (b.vm_setpoint < g.vm_lo || b.vm_setpoint > g.vm_hi)) {
      const grid::TapControl& t = c.tap_controls.at(g.members.front().control);
      throw NetlistError(std::format(
          "{}: bus {} voltage is held at {:.6g} pu by its generator, outside the control band "
          "[{:.6g}, {:.6g}] of transformers {}",
          t.source, bus_label(c, g.bus), b.vm_setpoint, g.vm_lo, g.vm_hi, group_label(c, g)));
    }
  }
}

}  // namespace

std::size_t group_to_step(const std::vector<TapGroup>& groups, const std::vector<int>& n,
                          const NewtonResult& res) {
  std::size_t pick = kNoGroup;
  double worst = 0.0;
  for (std::size_t gi = 0; gi < groups.size(); ++gi) {
    const double need = stepping_need(groups.at(gi), n.at(gi), res);
    if (need > worst) {
      worst = need;
      pick = gi;
    }
  }
  return pick;
}

std::vector<TapGroup> make_tap_groups(const grid::Case& c) {
  std::vector<TapGroup> groups;
  for (std::size_t k = 0; k < c.tap_controls.size(); ++k) {
    const grid::TapControl& t = c.tap_controls.at(k);
    if (!grid::branch_active(c, c.branches.at(t.branch))) {
      continue;
    }
    const std::size_t bus = c.bus_index(t.controlled_bus);
    auto it = std::ranges::find_if(groups, [&](const TapGroup& g) { return g.bus == bus; });
    if (it == groups.end()) {
      groups.push_back(TapGroup{.bus = bus,
                                .vm_lo = t.vm_lo,
                                .vm_hi = t.vm_hi,
                                .n_lo = std::numeric_limits<int>::min(),
                                .n_hi = std::numeric_limits<int>::max(),
                                .members = {}});
      it = std::prev(groups.end());
    }
    it->members.push_back(make_member(c, k));
    narrow_range(*it, t, it->members.back().sign);
  }
  return groups;
}

int round_bound(const std::vector<BusData>& bus, const std::vector<TapGroup>& groups,
                const Options& options) {
  // In int64 and saturated at INT_MAX - 1: 4000 limit-eligible buses and
  // eight 9999-position groups already give 28001 x 79985, past int's range.
  // Each factor is below 2^31, so the product fits in int64. One below
  // INT_MAX so that the round counter in solve_with_controls, which runs to
  // the cap inclusive, never increments past INT_MAX.
  const std::int64_t eligible =
      options.enforce_q_limits ? std::ranges::count_if(bus, limit_eligible) : 0;
  std::int64_t steps = 0;
  for (const TapGroup& g : groups) {
    steps += static_cast<std::int64_t>(g.n_hi) - g.n_lo;
  }
  const std::int64_t cap = std::numeric_limits<int>::max() - 1;
  const std::int64_t epochs = std::min(cap, (kMaxChangesPerBus * eligible) + 1);
  return static_cast<int>(std::min(cap, epochs * std::min(cap, steps + 1)));
}

// A guard on the stepping logic: every shift is an integer kept inside
// [n_lo, n_hi] by construction, so this fails only if that logic breaks.
void check_on_grid(const grid::Case& c, const std::vector<TapGroup>& groups,
                   const std::vector<int>& n, const std::vector<double>& taps) {
  for (std::size_t gi = 0; gi < groups.size(); ++gi) {
    for (const TapMember& m : groups.at(gi).members) {
      const int position = m.position0 + (m.sign * n.at(gi));
      const grid::TapControl& t = c.tap_controls.at(m.control);
      const double grid_ratio = m.tap_lo + (static_cast<double>(position) * m.step);
      if (position < 0 || position >= t.positions ||
          std::abs(taps.at(m.branch) - grid_ratio) > grid::kTapGridTol) {
        throw SolverError(std::format(
            "power flow: {}: solved ratio {:.9g} at position {} is not a tap position of [{:.6g}, "
            "{:.6g}] with {} positions",
            t.source, taps.at(m.branch), position, t.tap_lo, t.tap_hi, t.positions));
      }
    }
  }
}

bool update_generators(const grid::Case& c, const std::vector<BusData>& bus,
                       const NewtonResult& res, std::vector<QState>& q_state,
                       std::vector<int>& returns) {
  const double tol_q = q_limit_tolerance(c);
  bool changed = false;
  for (std::size_t i = 0; i < bus.size(); ++i) {
    if (!limit_eligible(bus.at(i))) {
      continue;
    }
    const auto k = static_cast<Eigen::Index>(i);
    const double q = res.s(k).imag() + load_q(bus.at(i), res.vm(k));
    const QState next = next_q_state(bus.at(i), q_state.at(i), q, res.vm(k), tol_q);
    if (next == q_state.at(i)) {
      continue;
    }
    if (next == QState::Regulating && ++returns.at(i) > kMaxReturnsPerBus) {
      throw SolverError(std::format(
          "power flow: bus {} returned to voltage control more than {} times; its reactive "
          "limits and the rest of the active set cycle",
          bus_label(c, i), kMaxReturnsPerBus));
    }
    q_state.at(i) = next;
    changed = true;
  }
  return changed;
}

double q_limit_tolerance(const grid::Case& c) {
  return kQLimitTolMvar / c.base_mva;
}

std::string group_label(const grid::Case& c, const TapGroup& group) {
  std::string label;
  for (const TapMember& m : group.members) {
    const grid::Branch& br = c.branches.at(m.branch);
    label += std::format("{}{}-{} ({})", label.empty() ? "" : ", ", br.from, br.to,
                         c.tap_controls.at(m.control).source);
  }
  return label;
}

ControlledSolve solve_with_controls(const grid::Case& c, const std::vector<BusData>& bus,
                                    const std::vector<TapGroup>& groups, Eigen::VectorXd vm,
                                    Eigen::VectorXd va, const Options& options, int max_rounds) {
  check_held_buses(c, bus, groups);
  ActiveSet s{.q = std::vector<QState>(bus.size(), QState::Regulating),
              .returns = std::vector<int>(bus.size(), 0),
              .n = std::vector<int>(groups.size(), 0)};
  std::set<std::vector<int>> seen{configuration_key(s)};
  LastStep last;
  int iterations = 0;
  for (int round = 1; round <= max_rounds; ++round) {
    Problem p = make_problem(c, bus, groups, s);
    hold_regulated_voltages(bus, s, vm);
    NewtonResult res = iterate(c, p, vm, va, options);
    iterations += res.iterations;
    vm = res.vm;
    va = res.va;
    if (!next_configuration(c, bus, p, res, s, options, last)) {
      check_on_grid(c, groups, s.n, p.taps);
      return ControlledSolve{.res = std::move(res),
                             .problem = std::move(p),
                             .n = std::move(s.n),
                             .q_state = std::move(s.q),
                             .iterations = iterations,
                             .rounds = round};
    }
    if (!seen.insert(configuration_key(s)).second) {
      throw SolverError(
          "power flow: the tap and reactive-limit active set repeats a "
          "configuration (" +
          configuration_label(c, groups, s) + ")");
    }
  }
  throw SolverError(std::format(
      "power flow: the tap and reactive-limit active set did not settle within its bound of {} "
      "rounds ({})",
      max_rounds, configuration_label(c, groups, s)));
}

}  // namespace dommel::pf::detail
