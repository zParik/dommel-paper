#pragma once

#include "dommel/grid/case.hpp"

#include <cstdint>
#include <optional>
#include <vector>

namespace dommel::pf {

/// How `solve` treats a case's enabled transformer voltage controls
/// (`grid::Case::tap_controls`): `Lock` holds
/// every ratio at its case value; `Adjust` moves them to hold each
/// controlled bus inside its band, on the transformers' tap positions.
enum class TapAdjustment : std::uint8_t { Lock, Adjust };

/// Newton-Raphson solver settings.
struct Options {
  /// Convergence threshold on the largest bus mismatch, per unit on
  /// `Case::base_mva` (both P and Q mismatches share this one tolerance).
  double tolerance = 1e-10;
  /// Upper bound on the number of Newton steps of one solve; exceeding it
  /// without converging throws `SolverError`.
  int max_iterations = 30;
  /// true: ignore the case's own `Bus::vm`/`va_deg` and start every PQ bus
  /// at 1 pu / 0 rad and every non-slack angle at 0 rad (PV/slack voltage
  /// magnitudes are a boundary condition, not a guess, so they are always
  /// the generator setpoint regardless of this flag). false (default):
  /// start from the case's own `vm`/`va_deg`.
  bool flat_start = false;
  /// Required when the case has enabled tap controls, and unused otherwise:
  /// there is no default, because the two choices give different answers.
  std::optional<TapAdjustment> tap_adjustment;
  /// true: hold every non-slack PV bus's generators inside their summed
  /// [qmin, qmax], switching the bus to fixed Q at a violated limit and back
  /// to voltage control when its voltage recovers past the setpoint.
  /// False (default, as MATPOWER's runpf): the
  /// limits are only reported (`Solution::q_limit`).
  bool enforce_q_limits = false;
};

/// One branch's complex power flow at each end, per unit on `Case::base_mva`,
/// from -> to positive (matching `Branch::from`/`Branch::to`).
struct BranchFlow {
  double pf;
  double qf;
  double pt;
  double qt;
};

/// A generator's reactive output against its limits in the solved state:
/// inside them, outside them (possible without enforcement, and at the
/// slack with it), or held at one by `Options::enforce_q_limits`.
enum class QLimit : std::uint8_t { Within, AboveMax, BelowMin, AtMax, AtMin };

/// A tap control's outcome: its bus in band with the ratio untouched
/// (`InBand`); moved into its band (`Moved`: stepped one position at a time
/// from the case ratio until the bus entered the band); at a ratio limit with
/// the bus still outside the band (`AtLimit`); left outside its band because the solve
/// locked the ratios (`OutOfBand`, `TapAdjustment::Lock` only); or not part
/// of the network because its transformer is inactive (`Inactive`).
enum class TapStatus : std::uint8_t { InBand, Moved, AtLimit, OutOfBand, Inactive };

/// One `grid::Case::tap_controls` entry's outcome: its status and its
/// 0-based tap position.
struct TapControlResult {
  TapStatus status;
  int position;
};

/// The solved state of a `grid::Case`. `vm`/`va_rad`, `flows` and `tap` are
/// indexed the same as `Case::buses` and `Case::branches`; `p_gen`/`q_gen`/
/// `q_limit` the same as `Case::generators` (an out-of-service generator
/// reads zero and `Within`; several generators at one bus share its total
/// as `solve`'s doc comment says); `tap_controls` the same as
/// `Case::tap_controls`. `iterations` sums the Newton steps of every solve
/// the controls needed, and `rounds` counts those solves (1 when no tap or
/// reactive-limit control acts).
struct Solution {
  std::vector<double> vm;
  std::vector<double> va_rad;
  std::vector<double> p_gen;
  std::vector<double> q_gen;
  std::vector<QLimit> q_limit;
  std::vector<BranchFlow> flows;
  std::vector<double> tap;
  std::vector<TapControlResult> tap_controls;
  int iterations = 0;
  int rounds = 0;
  double max_mismatch = 0.0;
  /// Per bus, the bound on the stored state's residual that its print
  /// precision leaves, when the operating point is a case's stored state
  /// with its print precision (io::solve_grid_case); empty otherwise.
  std::vector<double> residual_bound_pu;
};

/// Polar Newton-Raphson AC power flow (MATPOWER branch/bus conventions):
/// series y = 1/(r + jx), charging susceptance b split b/2 to each end, tap
/// ratio `t` on the from side (Yff = (y + jb/2)/t^2, Yft = Ytf = -y/t, Ytt =
/// y + jb/2); bus shunt `gs + j*bs`. `Case::loads` (not `Bus::pd`/`qd`,
/// which the MATPOWER/RAW readers already fold into a `Load` -- summing
/// both would double-count) are voltage dependent: a bus's load at its
/// iterated voltage magnitude V is P = sum(p + ip V + yp V^2), Q = sum(q +
/// iq V + yq V^2), with the matching dP/dV = ip + 2 yp V and dQ/dV = iq + 2
/// yq V terms in the Jacobian -- the same law the three-phase builder
/// evaluates at the solved V (`build::three_phase`), so the EMT network
/// starts at this solution. A MATPOWER case's loads are pure constant power
/// (ip = iq = yp = yq = 0), so its solution is unaffected.
///
/// An isolated bus (`BusType::Isolated`) is never an unknown: its `vm`/
/// `va_deg` pass through unchanged. An in-service branch with an isolated
/// end bus is out of service in effect (MATPOWER's convention): it is left
/// out of the network equations and its flow reads zero, so the isolated
/// bus's fixed voltage never drives the network; a generator at an
/// isolated bus reads zero in `p_gen`/`q_gen`.
///
/// A bus's generators (in-service only) sum for its P/Q injection; a PV or
/// slack bus's voltage magnitude is its first in-service generator's `vg`
/// (falling back to `Bus::vm` if none is in service); the slack bus's angle
/// is always `Bus::va_deg`, never iterated. When more than one in-service
/// generator shares a bus, the solved bus total is split among them after
/// MATPOWER 8.1's `pfsoln`: every generator but
/// the first keeps its specified `pg` and the first takes the rest of P; at
/// a PV or slack bus every generator sits at the same fraction of its own
/// [qmin, qmax] (equal shares of the violation when the bus's range is below
/// 10 eps Mvar), and at a PQ bus every generator but the first keeps its
/// specified `qg` and the first takes the rest of Q. Where MATPOWER keeps a
/// specified value instead, the two differ by at most the solve's mismatch.
///
/// Calls `grid::validate` first, then refuses (`NetlistError`) an in-service
/// generator at a PV or slack bus with a remote `reg_bus` or a nonzero
/// `wind_mode`, which it does not model. Converges when every bus's P mismatch (PV,
/// PQ) and Q mismatch (PQ, and PV held at a reactive limit) is within
/// `options.tolerance`, in at most `options.max_iterations` Newton steps;
/// otherwise throws `SolverError` ("... did not converge ...") naming the
/// iteration count and the largest mismatch reached.
///
/// Tap controls and reactive limits:
/// with `TapAdjustment::Adjust`, each group of
/// transformers controlling one bus is stepped one tap position per Newton
/// solve toward the bus's band, until the bus is inside it or the group is
/// at a ratio limit; with `enforce_q_limits`, each non-slack PV bus ends
/// regulating inside its generators' summed limits or held at one with its
/// voltage on the correct side of the setpoint. Both run on one active set
/// of Newton solves, generators before taps. Throws `NetlistError` when the
/// case has enabled tap controls and `options.tap_adjustment` is unset, or,
/// with `Adjust`, when a controlled bus is held by its generator at a
/// setpoint outside the band; throws `SolverError` naming the transformers
/// or buses involved when the active set exceeds its round cap, repeats a
/// configuration, one tap position carries a bus across its whole band, a
/// group moves its bus the opposite way to its `CONT1` side, or a bus
/// returns to voltage control more than three times.
[[nodiscard]] Solution solve(const grid::Case& case_in, const Options& options = {});

/// Returns a copy of `case_in` with its buses' `vm`/`va_deg`, generators'
/// `pg`/`qg`, branches' `tap` and tap controls' `position0` overwritten from
/// `solution` (`solution` must have come from
/// `solve` on this same case: same bus/generator count and order).
[[nodiscard]] grid::Case with_solution(grid::Case case_in, const Solution& solution);

/// The stored operating point of a case as a solution (route C2):
/// each bus's stored VM and VA, each
/// in-service generator's own PG and QG (0 out of service or at an isolated
/// bus), each generator's QG flagged against its own limits, the branch
/// flows at the stored voltages with the case's ratios, the tap controls at
/// their case positions, no iteration, and `max_mismatch` the largest real
/// or imaginary part of the stored state's residual in Dommel's network
/// equations. Calls `grid::validate` first.
[[nodiscard]] Solution case_state(const grid::Case& c);

/// Half a unit of each printed field of a solved case file, per unit: bus
/// VM (`vm_pu`) and VA (`va_deg`, degrees); an injection's MW or Mvar on the
/// system base (`power_pu`); a bus shunt's Mvar at 1 pu (`shunt_pu`); and the
/// relative rounding of a branch's printed parameters (`branch_rel`).
struct PrintPrecision {
  double vm_pu = 0.0;
  double va_deg = 0.0;
  double power_pu = 0.0;
  double shunt_pu = 0.0;
  double branch_rel = 0.0;
};

/// Per bus, the magnitude of the
/// stored state's residual and its bound from the printed precision; and
/// the power flow with every non-slack bus PQ at the stored generation
/// (`held`), started from the stored state.
struct CaseStateCheck {
  std::vector<double> residual_pu;
  std::vector<double> bound_pu;
  Solution held;
};

/// The case of the power flow with the stored reactive powers held: every PV
/// bus made a PQ bus, every generator at its stored PG and QG, the slack's
/// generators holding its stored VM and regulating it locally (their reg_bus
/// and wind_mode cleared).
[[nodiscard]] grid::Case case_with_stored_q(grid::Case c);

/// The bound b_i per bus on the residual of `c`'s stored state that the
/// printed precision `p` alone leaves.
/// Throws what `grid::validate` throws.
[[nodiscard]] std::vector<double> case_state_bounds(const grid::Case& c, const PrintPrecision& p);

/// Runs the checks of CaseStateCheck on `c`. Throws what `grid::validate`
/// and `solve` throw.
[[nodiscard]] CaseStateCheck check_case_state(const grid::Case& c, const PrintPrecision& p);

}  // namespace dommel::pf
