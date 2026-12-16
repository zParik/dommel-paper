#pragma once

// Tap groups and generator reactive limits on one active set of Newton
// solves. Internal.

#include "dommel/grid/case.hpp"
#include "dommel/pf/power_flow.hpp"

#include "pf/network.hpp"

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace dommel::pf::detail {

/// The group index that stands for no group.
inline constexpr std::size_t kNoGroup = std::numeric_limits<std::size_t>::max();

/// The tap groups of `c`'s controls on active transformers: one group per
/// controlled bus, its members in `Case::tap_controls` order.
[[nodiscard]] std::vector<TapGroup> make_tap_groups(const grid::Case& c);

/// The outcome of `solve_with_controls`: the last solve, the problem it
/// solved, each group's integer position shift, each bus's reactive state,
/// the Newton steps of all solves together and the rounds used.
struct ControlledSolve {
  NewtonResult res;
  Problem problem;
  std::vector<int> n;
  std::vector<QState> q_state;
  int iterations = 0;
  int rounds = 0;
};

/// The cap on the joint loop's rounds for these groups and buses: (7 N_g +
/// 1) (S + 1), saturated at INT_MAX - 1.
/// A heuristic backstop, not a bound on every run: the loop
/// terminates because it never repeats a configuration of a finite state.
[[nodiscard]] int round_bound(const std::vector<BusData>& bus, const std::vector<TapGroup>& groups,
                              const Options& options);

/// The group to step one position in this round:
/// the one whose bus is furthest outside its band at the
/// converged state `res`, among the groups not already at the ratio limit
/// that would move it toward the band, with ties to the lowest index
/// (`Case::tap_controls` order); `kNoGroup` when none needs stepping. `n`
/// holds each group's current shift.
[[nodiscard]] std::size_t group_to_step(const std::vector<TapGroup>& groups,
                                        const std::vector<int>& n, const NewtonResult& res);

/// Solves `c` from `vm`/`va`, stepping the tap groups `groups` (none when
/// the case's ratios are locked) one position per round toward their bands
/// and, if `options.enforce_q_limits`, holding the non-slack PV buses inside
/// their reactive limits, in at most `max_rounds` rounds. Throws
/// `NetlistError` for a group whose bus a generator holds at a setpoint
/// outside the band, and `SolverError` naming the transformers or buses
/// for: `max_rounds` exhausted, a repeated configuration, a band narrower
/// than one tap step, a contradicted `CONT1` side, too many returns of one
/// bus to voltage control, or a final ratio off its grid.
[[nodiscard]] ControlledSolve solve_with_controls(const grid::Case& c,
                                                  const std::vector<BusData>& bus,
                                                  const std::vector<TapGroup>& groups,
                                                  Eigen::VectorXd vm, Eigen::VectorXd va,
                                                  const Options& options, int max_rounds);

/// Moves each non-slack PV bus with generators to its next reactive state
/// from the converged state `res`:
/// regulating past a limit goes to that limit, a bus at a
/// limit whose voltage has recovered past the setpoint returns to
/// regulating. `returns` counts each bus's returns; a fourth is a
/// `SolverError` naming the bus. Returns whether any state changed.
bool update_generators(const grid::Case& c, const std::vector<BusData>& bus,
                       const NewtonResult& res, std::vector<QState>& q_state,
                       std::vector<int>& returns);

/// Throws `SolverError` unless every member of every group sits on a tap
/// position of its grid, within `grid::kTapGridTol`, at the integer group
/// shifts `n` and the ratios `taps` (indexed like `Case::branches`): the
/// end-of-solve invariant of `solve_with_controls`.
void check_on_grid(const grid::Case& c, const std::vector<TapGroup>& groups,
                   const std::vector<int>& n, const std::vector<double>& taps);

/// Reactive-limit tolerance in per unit on `c.base_mva`: MATPOWER's
/// `opf.violation` default of 5e-6 Mvar (lib/mpoption.m:227, applied at
/// lib/runpf.m:368).
[[nodiscard]] double q_limit_tolerance(const grid::Case& c);

/// The transformer label used in messages: "31-6 (39bus.raw:150)" for every
/// member of `group`, comma separated.
[[nodiscard]] std::string group_label(const grid::Case& c, const TapGroup& group);

}  // namespace dommel::pf::detail
