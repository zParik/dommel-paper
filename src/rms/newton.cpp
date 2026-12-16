#include "rms/newton.hpp"

#include "dommel/errors.hpp"

#include "util/finite_checks.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>

namespace dommel::rms::detail {

// Spans and vectors sized once by the workspace are indexed with operator[]
// in the per-iteration loops.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

NewtonWorkspace::NewtonWorkspace(const Network& net, Stores stores)
    : i_dev(net.size()),
      yv(net.size()),
      r(2 * net.size(), 0.0),
      delta(2 * net.size(), 0.0),
      jac(net.pattern().row_idx.size(), 0.0),
      row_sum(2 * net.size(), 0.0),
      block_offset(stores.size() + 1, 0),
      g(2 * net.size(), 0.0),
      noise(net.size(), 0.0),
      est_x(2 * net.size(), 0.0),
      est_v(2 * net.size(), 0.0),
      est_sign(2 * net.size(), 0.0),
      row_terms(max_row_terms(net)) {
  for (std::size_t s = 0; s < stores.size(); ++s) {
    block_offset[s + 1] = block_offset[s] + stores[s]->size();
  }
  blocks.assign(block_offset.back(), DeviceStore::Block2x2{});
  units.assign(block_offset.back(), Complex{1.0, 0.0});
  frames.assign(block_offset.back(), FrameBlock{});
  partial.assign(block_offset.back(), DeviceStore::Block2x2{});
  diag_slot.reserve(net.size());
  for (std::size_t slot = 0; slot < net.size(); ++slot) {
    diag_slot.push_back(net.diagonal_slots(static_cast<int>(slot)));
  }
  held.s.assign(2 * net.size(), 0.0);
}

void count_solve(SolverCounters& c, const NewtonStats& st) {
  ++c.solves;
  if (st.iterations == 0) {
    ++c.first_iterate_accepts;
  }
  c.applied_updates += static_cast<std::size_t>(st.iterations);
  c.discarded_updates += static_cast<std::size_t>(st.discarded_updates);
  for (std::size_t r = 0; r < kRefreshReasons; ++r) {
    c.refreshes[r] += static_cast<std::size_t>(st.refreshes[r]);
  }
  c.cheap_refreshes += static_cast<std::size_t>(st.cheap_refreshes);
  c.residual_holds += static_cast<std::size_t>(st.residual_holds);
  c.floor_estimates += static_cast<std::size_t>(st.floor_estimates);
  c.largest_ratio = std::max(c.largest_ratio, st.largest_ratio);
}

void start_iterate(std::span<Complex> v_pu, std::span<Complex> previous_pu, bool extrapolate) {
  for (std::size_t i = 0; i < v_pu.size(); ++i) {
    const Complex v_k = v_pu[i];
    if (extrapolate) {
      v_pu[i] = {(2.0 * v_k.real()) - previous_pu[i].real(),
                 (2.0 * v_k.imag()) - previous_pu[i].imag()};
    }
    previous_pu[i] = v_k;
  }
}

bool remainder_is_stale(double theta1, double theta2, double delta0_pu, double beta_pu) {
  const double stale = (2.0 * theta1) - theta2;
  const double curvature = theta2 - theta1;
  const bool stale_denies = stale * stale * delta0_pu > beta_pu;
  const bool curvature_allows =
      curvature <= 0.0 || 2.0 * curvature * curvature * delta0_pu <= beta_pu;
  return stale_denies && curvature_allows;
}

FrameBlock into_frame(const DeviceStore::Block2x2& blk, Complex u) {
  // b conj(u)^2 with conj(u)^2 = (c^2 - s^2) - j 2 c s for u = c + j s.
  const double c2 = (u.real() * u.real()) - (u.imag() * u.imag());
  const double s2 = -2.0 * u.real() * u.imag();
  const double b_re = (blk.drr - blk.dii) / 2.0;
  const double b_im = (blk.dir + blk.dri) / 2.0;
  return {.a_re = (blk.drr + blk.dii) / 2.0,
          .a_im = (blk.dir - blk.dri) / 2.0,
          .b_re = (b_re * c2) - (b_im * s2),
          .b_im = (b_re * s2) + (b_im * c2)};
}

DeviceStore::Block2x2 out_of_frame(const FrameBlock& fb, Complex u) {
  // b u^2 with u^2 = (c^2 - s^2) + j 2 c s; then drr = Re a + Re b, dri =
  // Im b - Im a, dir = Im a + Im b, dii = Re a - Re b (dI = a dV + b
  // conj(dV) for dV = x + j y).
  const double c2 = (u.real() * u.real()) - (u.imag() * u.imag());
  const double s2 = 2.0 * u.real() * u.imag();
  const double b_re = (fb.b_re * c2) - (fb.b_im * s2);
  const double b_im = (fb.b_re * s2) + (fb.b_im * c2);
  return {
      .drr = fb.a_re + b_re, .dri = b_im - fb.a_im, .dir = fb.a_im + b_im, .dii = fb.a_re - b_re};
}

void step_candidates_all(Stores stores, std::span<const Complex> v_pu, double dt_s,
                         control::wecc::Method m, std::span<Complex> i_dev) {
  std::ranges::fill(i_dev, Complex{});
  for (const auto& s : stores) {
    s->step_candidates(v_pu, dt_s, m, i_dev);
  }
}

Residual residual(const Network& net, std::span<const Complex> v_pu, std::span<const Complex> i_dev,
                  std::span<Complex> yv, std::span<double> r) {
  net.multiply(v_pu, yv);
  const std::size_t n = net.size();
  Residual worst{.max_abs_pu = 0.0, .slot = 0};
  for (std::size_t i = 0; i < n; ++i) {
    const Complex ri = yv[i] - i_dev[i];
    r[i] = ri.real();
    r[i + n] = ri.imag();
    const double mag = std::max(std::abs(ri.real()), std::abs(ri.imag()));
    if (!util::finite(ri)) {
      // A NaN compares greater than nothing, so the
      // running maximum below would skip it; the first non-finite entry is
      // the worst, whatever the finite ones hold.
      if (std::isfinite(worst.max_abs_pu)) {
        worst = {.max_abs_pu = std::numeric_limits<double>::infinity(),
                 .slot = static_cast<int>(i)};
      }
    } else if (mag > worst.max_abs_pu) {
      worst = {.max_abs_pu = mag, .slot = static_cast<int>(i)};
    }
  }
  return worst;
}

double subtract_blocks(const Network& net, Stores stores, NewtonWorkspace& ws) {
  std::ranges::copy(net.values(), ws.jac.begin());
  if (!ws.device_blocks) {
    return net.infinity_norm(ws.jac, ws.row_sum);
  }
  for (std::size_t s = 0; s < stores.size(); ++s) {
    const DeviceStore& store = *stores[s];
    for (std::size_t d = 0; d < store.size(); ++d) {
      const DeviceStore::Block2x2& b = ws.blocks[ws.block_offset[s] + d];
      const std::array<int, 4>& slot = ws.diag_slot[static_cast<std::size_t>(store.bus_of(d))];
      ws.jac[static_cast<std::size_t>(slot[0])] -= b.drr;
      ws.jac[static_cast<std::size_t>(slot[1])] -= b.dri;
      ws.jac[static_cast<std::size_t>(slot[2])] -= b.dir;
      ws.jac[static_cast<std::size_t>(slot[3])] -= b.dii;
    }
  }
  return net.infinity_norm(ws.jac, ws.row_sum);
}

double assemble_jacobian(const Network& net, Stores stores, std::span<const Complex> v_pu,
                         double dt_s, control::wecc::Method m, NewtonWorkspace& ws) {
  if (ws.device_blocks) {
    for (std::size_t s = 0; s < stores.size(); ++s) {
      stores[s]->jacobian_blocks(
          v_pu, dt_s, m, std::span(ws.blocks.data() + ws.block_offset[s], stores[s]->size()));
    }
  }
  return subtract_blocks(net, stores, ws);
}

void newton_failure(const Network& net, double t_s, const NewtonStats& st, double last_ratio,
                    Residual worst) {
  int refreshes = 0;
  for (const int r : st.refreshes) {
    refreshes += r;
  }
  throw SolverError(std::format(
      "rms: Newton did not converge at t = {} s after {} updates ({} applied, {} discarded) and "
      "{} Jacobian refreshes; last update ratio {:.3g}; largest residual {:.3g} pu at bus {}",
      t_s, st.iterations + st.discarded_updates, st.iterations, st.discarded_updates, refreshes,
      last_ratio, worst.max_abs_pu, net.bus_number(worst.slot)));
}

namespace {

/// The SolverError of a non-finite residual entry at
/// `slot` (the first, residual() reports it as the worst) in iteration
/// `it` of the solve at `t_s`, naming the bus's KCL equation and its part.
[[noreturn]] void non_finite_residual(const Network& net, double t_s, int it,
                                      std::span<const double> r, int slot) {
  const std::size_t n = net.size();
  const auto s = static_cast<std::size_t>(slot);
  const bool real = !std::isfinite(r[s]);
  throw SolverError(std::format(
      "rms: non-finite Newton iterate at t = {} s, iteration {}: the KCL residual of bus {} ({} "
      "part) is {}",
      t_s, it, net.bus_number(slot), real ? "real" : "imaginary", real ? r[s] : r[s + n]));
}

/// Every entry of the update `delta` (2N reals, Re V then
/// Im V) is finite, else the SolverError naming the time, the iteration and
/// the first non-finite unknown. Checked before any iterate takes the
/// update: |Delta|_inf of a NaN update compares below every tolerance.
void require_finite_update(const Network& net, double t_s, int it, std::span<const double> delta) {
  const std::size_t n = net.size();
  for (std::size_t i = 0; i < delta.size(); ++i) {
    if (!std::isfinite(delta[i])) {
      throw SolverError(std::format(
          "rms: non-finite Newton iterate at t = {} s, iteration {}: the update of {} V at bus {} "
          "is {}",
          t_s, it, i < n ? "Re" : "Im", net.bus_number(static_cast<int>(i % n)), delta[i]));
    }
  }
}

/// A store's SolverError (a device map's inner iteration
/// past its bound) names the device, and the solve, which owns the time,
/// prepends it. Wraps the two store calls of an iteration.
template <class Call>
decltype(auto) naming_time(double t_s, const Call& call) {
  try {
    return call();
  } catch (const SolverError& e) {
    throw SolverError(std::format("at t = {} s: {}", t_s, e.what()));
  }
}

/// lu.factor(ws.jac); a failure names the time and the bus of the failed
/// column (column c of the 2N system belongs to slot c mod N): a singular
/// Jacobian, or, on a refactorisation, a kept pivot that became exactly 0
/// while the Jacobian may be nonsingular.
void factor_jacobian(const Network& net, double t_s, emt::detail::SparseLu& lu,
                     NewtonWorkspace& ws) {
  try {
    lu.factor(ws.jac);
  } catch (const SolverError& e) {
    const int col = lu.failed_column();
    const std::string where =
        col >= 0 ? std::format(" at bus {}", net.bus_number(col % static_cast<int>(net.size())))
                 : std::string{};
    if (lu.kept_sequence_failed()) {
      throw SolverError(std::format("rms: the Jacobian could not be refactored at t = {} s{}: {}",
                                    t_s, where, emt::detail::kept_sequence_cause(col, e.what())));
    }
    throw SolverError(
        std::format("rms: singular Jacobian at t = {} s{} ({})", t_s, where, e.what()));
  }
}

/// The stores' candidates at `v_pu` into ws.i_dev and their residual into
/// ws.r, in iteration `it` of the solve at `step`; a
/// non-finite residual entry is refused (non_finite_residual).
Residual evaluate(const Network& net, Stores stores, const SolveStep& step, int it,
                  std::span<const Complex> v_pu, NewtonWorkspace& ws) {
  naming_time(step.t_s, [&] { step_candidates_all(stores, v_pu, step.dt_s, step.m, ws.i_dev); });
  const Residual worst = residual(net, v_pu, ws.i_dev, ws.yv, ws.r);
  if (!std::isfinite(worst.max_abs_pu)) {
    non_finite_residual(net, step.t_s, it, ws.r, worst.slot);
  }
  return worst;
}

/// The Jacobian at `v_pu`, whose candidates ws.i_dev holds,
/// assembled into ws.jac and factored into `lu`; counted under `why`, its
/// norm folded into stats.jacobian_norm and returned.
double refresh_jacobian(const Network& net, Stores stores, const SolveStep& step,
                        std::span<const Complex> v_pu, RefreshReason why, emt::detail::SparseLu& lu,
                        NewtonWorkspace& ws, NewtonStats& stats) {
  const double norm = naming_time(
      step.t_s, [&] { return assemble_jacobian(net, stores, v_pu, step.dt_s, step.m, ws); });
  stats.jacobian_norm = std::max(stats.jacobian_norm, norm);
  factor_jacobian(net, step.t_s, lu, ws);
  ++stats.refreshes[static_cast<std::size_t>(why)];
  return norm;
}

/// The update Delta = -J^{-1} r of the factored Jacobian into ws.delta (one
/// solve), refused when not finite (require_finite_update); returns
/// |Delta|_inf.
double measure_update(const Network& net, double t_s, int it, emt::detail::SparseLu& lu,
                      NewtonWorkspace& ws) {
  std::ranges::transform(ws.r, ws.delta.begin(), [](double x) { return -x; });
  lu.solve(ws.delta);
  require_finite_update(net, t_s, it, ws.delta);
  double delta_inf = 0.0;
  for (const double x : ws.delta) {
    delta_inf = std::max(delta_inf, std::abs(x));
  }
  return delta_inf;
}

/// v += Delta (2N reals, Re V then Im V).
void apply_update(std::span<Complex> v_pu, std::span<const double> delta) {
  const std::size_t n = v_pu.size();
  for (std::size_t i = 0; i < n; ++i) {
    v_pu[i] += Complex(delta[i], delta[i + n]);
  }
}

/// Records the applied update `it` of infinity norm `delta_inf` and its
/// ratio to the one before.
void record_update(NewtonStats& stats, int it, double delta_inf) {
  const auto k = static_cast<std::size_t>(it);
  stats.update_inf_pu[k] = delta_inf;
  if (k > 0 && stats.update_inf_pu[k - 1] > 0.0) {
    stats.largest_ratio = std::max(stats.largest_ratio, delta_inf / stats.update_inf_pu[k - 1]);
  }
}

NewtonStats no_updates(double jacobian_norm) {
  return {.iterations = 0,
          .discarded_updates = 0,
          .refreshes = {},
          .cheap_refreshes = 0,
          .residual_holds = 0,
          .floor_estimates = 0,
          .largest_ratio = 0.0,
          .c_h = std::numeric_limits<double>::quiet_NaN(),
          .d_acc_pu = std::numeric_limits<double>::quiet_NaN(),
          .residual_inf_pu = 0.0,
          .residual_slot = 0,
          .jacobian_norm = jacobian_norm,
          .update_inf_pu = {}};
}

/// The solve's stats at the accepted iterate after `it` applied updates,
/// whose residual is `worst`.
NewtonStats accepted(int it, Residual worst, NewtonStats stats) {
  stats.iterations = it;
  stats.residual_inf_pu = worst.max_abs_pu;
  stats.residual_slot = worst.slot;
  return stats;
}

/// A Jacobian at every iterate that takes an update, converged when
/// the update just applied is at most kNewtonTolPu.
NewtonStats refresh_every_update(const Network& net, Stores stores, const SolveStep& step,
                                 std::span<Complex> v_pu, emt::detail::SparseLu& lu,
                                 NewtonWorkspace& ws) {
  NewtonStats stats = no_updates(0.0);
  double delta_inf = 0.0;
  // Iteration `it` evaluates the candidates at the iterate the update
  // `it - 1` produced; the convergence test is on that update, so
  // the accepted states are the candidates just computed. Bounded by
  // kMaxNewtonIterations updates: the iteration after the last one returns
  // or throws.
  for (int it = 0;; ++it) {
    const Residual worst = evaluate(net, stores, step, it, v_pu, ws);
    if (it > 0 && delta_inf <= kNewtonTolPu) {
      return accepted(it, worst, stats);
    }
    if (it == kMaxNewtonIterations) {
      const auto k = static_cast<std::size_t>(it);
      newton_failure(net, step.t_s, accepted(it, worst, stats),
                     stats.update_inf_pu[k - 1] / stats.update_inf_pu[k - 2], worst);
    }
    refresh_jacobian(net, stores, step, v_pu, RefreshReason::EveryUpdate, lu, ws, stats);
    delta_inf = measure_update(net, step.t_s, it, lu, ws);
    apply_update(v_pu, ws.delta);
    record_update(stats, it, delta_inf);
  }
}

// A ratio is recorded when the update it divides by is above this many
// floors, so the ratio resolves at least 1/64 of itself.
constexpr double kRecordableFloors = 64.0;
// A recorded ratio at or above this refreshes the Jacobian; below it the
// accepted iterate's error is bounded by twice the update.
constexpr double kRatioRefresh = 0.5;
// While d_acc is the floor (a floor of at least
// kJacobianRelErr kNewtonTolPu = 1e-15, every validation solve), the budget arm
// refreshes whenever the ratio arm does. A recorded theta >= kRatioRefresh
// needs |Delta^{k-1}| > kRecordableFloors floor, so |Delta^k| >
// kRecordableFloors kRatioRefresh d_acc; at k >= 1 the budget arm
// multiplies by thetahat >= theta up to kChordBudget - 1 times, leaving x >
// kRecordableFloors kRatioRefresh^kChordBudget d_acc = 8 d_acc > d_acc. So
// the ratio arm decides alone only when the floor is below 1e-15. If the
// constants change so that the product drops to 1 or below, the ratio arm
// decides on the validation solves and needs a test of its own: the assertion
// says so at compile time.
static_assert(
    [] {
      double x = kRecordableFloors;
      for (int j = 0; j < kChordBudget; ++j) {
        x *= kRatioRefresh;
      }
      return x;
    }() > 1.0,
    "R2's ratio arm is no longer shadowed by its budget arm when d_acc is the floor: test it");

JacobianKey key_of(const Network& net, const SolveStep& step) {
  return {.network_epoch = net.epoch(),
          .input_epoch = step.input_epoch,
          .dt_s = step.dt_s,
          .m = step.m};
}

/// The stores' map noise at their last candidates by slot, then the
/// row weights at `v_pu` (whose injections ws.i_dev holds) into `g`.
void weights_at(const Network& net, Stores stores, std::span<const Complex> v_pu,
                NewtonWorkspace& ws, std::span<double> g) {
  std::ranges::fill(ws.noise, 0.0);
  for (const auto& s : stores) {
    s->add_map_noise(ws.noise);
  }
  row_weights(net, v_pu, ws.i_dev, ws.noise, ws.row_terms, g);
}

/// c_h = kFloorSafety times the estimate of ||J_h^{-1} diag(s)||_inf
/// for the s ws.held holds and the J_h `lu` holds; counted, and the cheap
/// refreshes since the last estimate restart.
void estimate_c_h(emt::detail::SparseLu& lu, NewtonWorkspace& ws) {
  ws.held.c_h =
      kFloorSafety * inverse_norm_estimate(lu, ws.held.s, ws.est_x, ws.est_v, ws.est_sign);
  ws.held.cheap_since_estimate = 0;
  ++ws.held.estimates;
}

/// Every store's frame units at `v_pu` (DeviceStore::frame_units) into
/// ws.units.
void frame_units_at(Stores stores, std::span<const Complex> v_pu, NewtonWorkspace& ws) {
  for (std::size_t s = 0; s < stores.size(); ++s) {
    stores[s]->frame_units(v_pu,
                           std::span(ws.units.data() + ws.block_offset[s], stores[s]->size()));
  }
}

/// Whether `hb` turns the held blocks to the devices' current frames, and
/// whether it adds the stores' partial analytic blocks.
bool transports(HeldBlocks hb) {
  return hb == HeldBlocks::Transported || hb == HeldBlocks::AnalyticTransported;
}

bool analytic(HeldBlocks hb) {
  return hb == HeldBlocks::Analytic || hb == HeldBlocks::AnalyticTransported;
}

/// Store `s`'s partial analytic blocks at `v_pu` (DeviceStore::
/// partial_blocks) into ws.partial when ws.held_blocks adds them; whether
/// the store has them.
bool partial_of(Stores stores, std::size_t s, const SolveStep& step, std::span<const Complex> v_pu,
                NewtonWorkspace& ws) {
  const DeviceStore& store = *stores[s];
  return analytic(ws.held_blocks) &&
         store.partial_blocks(v_pu, step.dt_s, step.m,
                              std::span(ws.partial.data() + ws.block_offset[s], store.size()));
}

DeviceStore::Block2x2 plus(const DeviceStore::Block2x2& x, const DeviceStore::Block2x2& y) {
  return {.drr = x.drr + y.drr, .dri = x.dri + y.dri, .dir = x.dir + y.dir, .dii = x.dii + y.dii};
}

DeviceStore::Block2x2 minus(const DeviceStore::Block2x2& x, const DeviceStore::Block2x2& y) {
  return {.drr = x.drr - y.drr, .dri = x.dri - y.dri, .dir = x.dir - y.dir, .dii = x.dii - y.dii};
}

}  // namespace

void hold_frames(Stores stores, const SolveStep& step, std::span<const Complex> v_pu,
                 NewtonWorkspace& ws) {
  const bool turn = transports(ws.held_blocks);
  if (turn) {
    frame_units_at(stores, v_pu, ws);
  }
  for (std::size_t s = 0; s < stores.size(); ++s) {
    const bool has = partial_of(stores, s, step, v_pu, ws);
    for (std::size_t i = ws.block_offset[s]; i < ws.block_offset[s + 1]; ++i) {
      DeviceStore::Block2x2 rem = ws.blocks[i];
      if (has) {
        rem = turn ? minus(rem, ws.partial[i]) : DeviceStore::Block2x2{};
      }
      ws.frames[i] = into_frame(rem, turn ? ws.units[i] : Complex{1.0, 0.0});
    }
  }
}

void cheap_blocks(Stores stores, const SolveStep& step, std::span<const Complex> v_pu,
                  NewtonWorkspace& ws) {
  const bool turn = transports(ws.held_blocks);
  if (turn) {
    frame_units_at(stores, v_pu, ws);
  }
  for (std::size_t s = 0; s < stores.size(); ++s) {
    const bool has = partial_of(stores, s, step, v_pu, ws);
    for (std::size_t i = ws.block_offset[s]; i < ws.block_offset[s + 1]; ++i) {
      ws.blocks[i] = out_of_frame(ws.frames[i], turn ? ws.units[i] : Complex{1.0, 0.0});
      if (has) {
        ws.blocks[i] = plus(ws.blocks[i], ws.partial[i]);
      }
    }
  }
}

namespace {

/// The Jacobian `lu` holds, of norm `norm` and formed by a full refresh at
/// `v_pu` for `step`, becomes ws.held: its key, its norm, the row weights
/// at `v_pu` as s and c_h, and, unless ws.held_blocks is Differences, what
/// its cheap refreshes start from (hold_frames).
void hold(const Network& net, Stores stores, const SolveStep& step, std::span<const Complex> v_pu,
          double norm, emt::detail::SparseLu& lu, NewtonWorkspace& ws) {
  HeldJacobian& h = ws.held;
  h.valid = true;
  h.key = key_of(net, step);
  h.norm_inf = norm;
  h.remainder_stale = false;
  weights_at(net, stores, v_pu, ws, h.s);
  estimate_c_h(lu, ws);
  if (ws.held_blocks != HeldBlocks::Differences) {
    hold_frames(stores, step, v_pu, ws);
  }
}

/// The cheap refresh at `v_pu` for reason `why`: cheap_blocks, assembled,
/// factored, its norm held; c_h and the row weights s re-estimated at every
/// kCheapRefreshesPerEstimate-th. The acceptance test measures what the cheap
/// blocks leave stale. Returns whether s was formed at `v_pu`.
bool cheap_refresh(const Network& net, Stores stores, const SolveStep& step,
                   std::span<const Complex> v_pu, RefreshReason why, emt::detail::SparseLu& lu,
                   NewtonWorkspace& ws, NewtonStats& stats) {
  cheap_blocks(stores, step, v_pu, ws);
  const double norm = subtract_blocks(net, stores, ws);
  stats.jacobian_norm = std::max(stats.jacobian_norm, norm);
  factor_jacobian(net, step.t_s, lu, ws);
  ++stats.refreshes[static_cast<std::size_t>(why)];
  ++stats.cheap_refreshes;
  ws.held.norm_inf = norm;
  if (++ws.held.cheap_since_estimate < kCheapRefreshesPerEstimate) {
    return false;
  }
  weights_at(net, stores, v_pu, ws, ws.held.s);
  estimate_c_h(lu, ws);
  return true;
}

/// One solve's progress under HoldWithinSolve: the updates applied, whether
/// the Jacobian in use was formed at the current iterate (and whether by a
/// full refresh, whose next update is Newton's), whether the one before
/// took Newton's update, the last applied update, the largest recorded
/// ratio of this Jacobian's updates, the last measured ratio, for the
/// failure message, and the floor's estimates before the solve; for the
/// held Residual update, whether the solve
/// applied its held update, whether the Jacobian
/// in use was formed by a cheap refresh at V^0 and not refreshed since,
/// and the first two chord ratios theta_1, theta_2 where they resolve.
struct Chord {
  int applied = 0;
  bool formed_here = false;
  bool full_here = false;
  bool newton_test = false;
  double previous_pu = 0.0;
  double ratio_hat = 0.0;
  bool has_ratio = false;
  double last_ratio = 0.0;
  std::uint64_t estimates_before = 0;
  bool held_update = false;
  bool cheap_at_start = false;
  std::array<std::optional<double>, 2> ratios{};
};

/// A refresh at V^0 of a Jacobian an earlier solve formed (Unsettled,
/// Refused) is cheap unless ws.held_blocks is Differences;
/// every other refresh replaces a Jacobian formed in this solve, whose
/// stale parts a second cheap refresh would not change, or follows a key
/// change, and is a full one.
bool is_cheap(const NewtonWorkspace& ws, RefreshReason why) {
  return ws.held_blocks != HeldBlocks::Differences &&
         (why == RefreshReason::Unsettled || why == RefreshReason::Refused);
}

/// A refresh at `v_pu` for reason `why`, full or cheap (is_cheap), held with
/// its floor. Returns whether the row weights s were formed at `v_pu`.
bool hold_refresh(const Network& net, Stores stores, const SolveStep& step,
                  std::span<const Complex> v_pu, RefreshReason why, emt::detail::SparseLu& lu,
                  NewtonWorkspace& ws, NewtonStats& stats, Chord& c) {
  bool weighted = true;
  c.full_here = !is_cheap(ws, why);
  if (c.full_here) {
    const double norm = refresh_jacobian(net, stores, step, v_pu, why, lu, ws, stats);
    hold(net, stores, step, v_pu, norm, lu, ws);
  } else {
    weighted = cheap_refresh(net, stores, step, v_pu, why, lu, ws, stats);
  }
  c.formed_here = true;
  c.cheap_at_start = !c.full_here && c.applied == 0;
  c.ratio_hat = 0.0;
  c.has_ratio = false;
  return weighted;
}

/// The refresh at V^0 after a key change or of an unsettled previous solve
/// (a full one for Remainder when that solve found the held remainders
/// stale), then this solve's row weights g.
void start_solve(const Network& net, Stores stores, const SolveStep& step,
                 std::span<const Complex> v_pu, emt::detail::SparseLu& lu, NewtonWorkspace& ws,
                 NewtonStats& stats, Chord& c) {
  const HeldJacobian& h = ws.held;
  bool weighted = false;
  if (!h.valid || !(h.key == key_of(net, step))) {
    weighted = hold_refresh(net, stores, step, v_pu, RefreshReason::Key, lu, ws, stats, c);
  } else if (!h.settled) {
    const RefreshReason why =
        h.remainder_stale ? RefreshReason::Remainder : RefreshReason::Unsettled;
    weighted = hold_refresh(net, stores, step, v_pu, why, lu, ws, stats, c);
  }
  if (weighted) {
    std::ranges::copy(h.s, ws.g.begin());
  } else {
    weights_at(net, stores, v_pu, ws, ws.g);
  }
}

/// delta_floor = c_h max_q (g_q / s_q); c_h is re-estimated at this
/// solve's weights when a row has s_q = 0 < g_q, where the ratio bounds
/// nothing.
double floor_pu(emt::detail::SparseLu& lu, NewtonWorkspace& ws) {
  const double ratio = weight_ratio(ws.g, ws.held.s);
  if (std::isfinite(ratio)) {
    return ws.held.c_h * ratio;
  }
  std::ranges::copy(ws.g, ws.held.s.begin());
  estimate_c_h(lu, ws);
  return ws.held.c_h;
}

/// The acceptance test at an iterate: its measured update, the floor, d_acc,
/// and whether the update test and the residual test hold.
struct Measured {
  double delta_pu;
  double floor_pu;
  double d_acc_pu;
  bool s1m;
  bool s1r;
};

double d_acc_of(double floor) {
  return std::max(kJacobianRelErr * kNewtonTolPu, floor);
}

Measured measure_and_test(const Network& net, const SolveStep& step, std::span<const Complex> v_pu,
                          Residual worst, int it, emt::detail::SparseLu& lu, NewtonWorkspace& ws) {
  const double d = measure_update(net, step.t_s, it, lu, ws);
  const double floor = floor_pu(lu, ws);
  const double bound = residual_bound_pu(ws.held.norm_inf, ws.row_terms, v_pu);
  return {.delta_pu = d,
          .floor_pu = floor,
          .d_acc_pu = d_acc_of(floor),
          .s1m = d <= d_acc_of(floor),
          .s1r = worst.max_abs_pu <= bound};
}

/// Whether the contraction rule refreshes
/// a Jacobian formed at an earlier iterate of this solve, which measured `m`
/// after the update c.previous_pu: a recorded ratio at or above
/// kRatioRefresh, or more updates predicted than kChordBudget, by at most
/// kChordBudget multiplications (no logarithm on the step path).
bool contraction_fails(Chord& c, const Measured& m) {
  if (c.previous_pu > kRecordableFloors * m.floor_pu) {
    const double theta = m.delta_pu / c.previous_pu;
    c.ratio_hat = std::max(c.ratio_hat, theta);
    c.has_ratio = true;
    if (theta >= kRatioRefresh) {
      return true;
    }
  }
  if (!c.has_ratio) {
    return false;
  }
  double x = m.delta_pu;
  for (int j = 0; x > m.d_acc_pu && c.applied + 1 + j <= kChordBudget; ++j) {
    x *= c.ratio_hat;
  }
  return x > m.d_acc_pu;
}

/// Whether a residual-test refusal of an iterate that the update test accepts
/// is answered by applying the measured update `m` once in the solve: the
/// update it divides resolves (above kRecordableFloors floors) and its
/// ratio and the largest of this Jacobian are below kRatioRefresh, the
/// evidence for rho < 1/2 that the error bound needs. The ratio is this
/// update's own: the contraction rule records it only after the update-test
/// branch.
///
/// The ratio test is shadowed. Here the update test
/// holds, |Delta^k| <= d_acc, and the update before resolves,
/// |Delta^{k-1}| > kRecordableFloors floor, so theta_k < d_acc /
/// (kRecordableFloors floor), which is 1 / kRecordableFloors = 1/64 while
/// d_acc is the floor (a floor of at least kJacobianRelErr kNewtonTolPu =
/// 1e-15, every validation solve); and thetahat < kRatioRefresh at every pass,
/// since R2 refreshes on any recorded ratio at or above it and a refresh
/// clears thetahat. So the test decides only under a floor below
/// kJacobianRelErr kNewtonTolPu / (kRecordableFloors kRatioRefresh), about
/// 3e-17 pu, and is kept for that case; the assertion below holds the
/// shadowing condition. The one-per-solve rule is shadowed the same way: a
/// held update passed, so a second one would divide by at most d_acc,
/// under the kRecordableFloors floors the guard needs while d_acc is the
/// floor and the floor moves by less than that factor between two
/// iterates; it decides under a floor below kJacobianRelErr kNewtonTolPu /
/// kRecordableFloors and keeps the rule of at most one held update a solve
/// there.
static_assert(
    1.0 / kRecordableFloors < kRatioRefresh,
    "the held update's ratio test is no longer shadowed by the refresh rules and resolvability "
    "when d_acc is the floor: test it");
bool holds_update(const Chord& c, const Measured& m) {
  if (c.held_update || !(c.previous_pu > kRecordableFloors * m.floor_pu)) {
    return false;
  }
  return std::max(m.delta_pu / c.previous_pu, c.ratio_hat) < kRatioRefresh;
}

/// Whether, and why, the solver refreshes after a refused acceptance test
/// `m`: never at the iterate the Jacobian was
/// formed at; Refused at the first iterate (the Jacobian is an earlier
/// solve's); when the update test held, the held update where holds_update
/// allows it, Residual otherwise;
/// Contraction when the contraction rule fails.
std::optional<RefreshReason> refresh_reason(Chord& c, const Measured& m) {
  if (c.formed_here) {
    return std::nullopt;
  }
  if (c.applied == 0) {
    return RefreshReason::Refused;
  }
  if (m.s1m) {
    if (holds_update(c, m)) {
      c.held_update = true;
      return std::nullopt;
    }
    return RefreshReason::Residual;
  }
  if (contraction_fails(c, m)) {
    return RefreshReason::Contraction;
  }
  return std::nullopt;
}

/// The first two chord ratios of the Jacobian in use, measured at
/// V^1 and V^2 with `m`, where the update they divide resolves.
void record_ratio(Chord& c, const Measured& m) {
  if ((c.applied == 1 || c.applied == 2) && c.previous_pu > kRecordableFloors * m.floor_pu) {
    c.ratios[static_cast<std::size_t>(c.applied - 1)] = m.delta_pu / c.previous_pu;
  }
}

/// At the accept at `v_pu` of a solve of three or more updates whose
/// Jacobian was formed by a cheap refresh at V^0 and held since: whether its
/// ratios find the held remainders stale.
bool finds_stale_remainder(const Chord& c, const NewtonStats& stats, const NewtonWorkspace& ws,
                           std::span<const Complex> v_pu) {
  if (!c.cheap_at_start || c.applied < 3 || !c.ratios[0] || !c.ratios[1]) {
    return false;
  }
  return remainder_is_stale(*c.ratios[0], *c.ratios[1], stats.update_inf_pu[0],
                            residual_bound_pu(1.0, ws.row_terms, v_pu));
}

/// The chord's stats at its accepted iterate `v_pu`; the held Jacobian is
/// settled when no update was needed, and marked stale for the next refresh
/// at V^0 when finds_stale_remainder says so.
NewtonStats accept_held(Residual worst, const Chord& c, double d_acc, std::span<const Complex> v_pu,
                        NewtonWorkspace& ws, NewtonStats stats) {
  ws.held.settled = c.applied == 0;
  ws.held.remainder_stale = finds_stale_remainder(c, stats, ws, v_pu);
  stats.residual_holds = c.held_update ? 1 : 0;
  stats.c_h = ws.held.c_h;
  stats.d_acc_pu = d_acc;
  stats.floor_estimates = static_cast<int>(ws.held.estimates - c.estimates_before);
  return accepted(c.applied, worst, stats);
}

/// The chord within a solve. Each pass
/// evaluates the iterate, accepts it by the increment test after an update
/// with a Jacobian of a full refresh or by the update and residual tests
/// on the update the held factors measure, or refreshes (R1, R2, a refusal;
/// cheap or full, is_cheap) and applies an update, or applies the measured
/// update as the held update.
/// Bounded by kMaxNewtonIterations applied and discarded updates: every pass
/// that does not return applies one.
NewtonStats hold_within_solve(const Network& net, Stores stores, const SolveStep& step,
                              std::span<Complex> v_pu, emt::detail::SparseLu& lu,
                              NewtonWorkspace& ws) {
  NewtonStats stats = no_updates(ws.held.norm_inf);
  Chord c{.estimates_before = ws.held.estimates};
  for (;;) {
    const Residual worst = evaluate(net, stores, step, c.applied, v_pu, ws);
    if (c.newton_test && c.previous_pu <= kNewtonTolPu) {
      return accept_held(worst, c, d_acc_of(floor_pu(lu, ws)), v_pu, ws, stats);
    }
    if (c.applied == 0) {
      start_solve(net, stores, step, v_pu, lu, ws, stats, c);
    }
    const Measured m = measure_and_test(net, step, v_pu, worst, c.applied, lu, ws);
    record_ratio(c, m);
    if (m.s1m && m.s1r) {
      return accept_held(worst, c, m.d_acc_pu, v_pu, ws, stats);
    }
    if (c.applied > 0) {
      c.last_ratio = m.delta_pu / c.previous_pu;
    }
    double delta_inf = m.delta_pu;
    if (const std::optional<RefreshReason> why = refresh_reason(c, m)) {
      ++stats.discarded_updates;
      hold_refresh(net, stores, step, v_pu, *why, lu, ws, stats, c);
      delta_inf = measure_update(net, step.t_s, c.applied, lu, ws);
    }
    if (c.applied + stats.discarded_updates >= kMaxNewtonIterations) {
      newton_failure(net, step.t_s, accepted(c.applied, worst, stats), c.last_ratio, worst);
    }
    apply_update(v_pu, ws.delta);
    record_update(stats, c.applied, delta_inf);
    c.newton_test = c.full_here;
    c.formed_here = false;
    c.full_here = false;
    c.previous_pu = delta_inf;
    ++c.applied;
  }
}

}  // namespace

std::unique_ptr<emt::detail::SparseLu> make_jacobian_lu(emt::Backend backend) {
  return emt::detail::make_sparse_lu(backend, kJacobianPivotThreshold);
}

double factor_initial_jacobian(const Network& net, Stores stores, const SolveStep& step,
                               std::span<const Complex> v_pu, emt::detail::SparseLu& lu,
                               NewtonWorkspace& ws) {
  naming_time(0.0, [&] { step_candidates_all(stores, v_pu, step.dt_s, step.m, ws.i_dev); });
  const double norm =
      naming_time(0.0, [&] { return assemble_jacobian(net, stores, v_pu, step.dt_s, step.m, ws); });
  factor_jacobian(net, 0.0, lu, ws);
  if (ws.policy == JacobianPolicy::HoldWithinSolve) {
    hold(net, stores, step, v_pu, norm, lu, ws);
    ws.held.settled = true;
  }
  return norm;
}

NewtonStats newton_iterate(const Network& net, Stores stores, const SolveStep& step,
                           std::span<Complex> v_pu, emt::detail::SparseLu& lu,
                           NewtonWorkspace& ws) {
  if (ws.policy == JacobianPolicy::RefreshEveryUpdate) {
    return refresh_every_update(net, stores, step, v_pu, lu, ws);
  }
  return hold_within_solve(net, stores, step, v_pu, lu, ws);
}

NewtonStats newton_solve(const Network& net, Stores stores, const SolveStep& step,
                         std::span<Complex> v_pu, emt::detail::SparseLu& lu, NewtonWorkspace& ws) {
  const NewtonStats stats = newton_iterate(net, stores, step, v_pu, lu, ws);
  for (const auto& s : stores) {
    s->accept();
  }
  return stats;
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

}  // namespace dommel::rms::detail
