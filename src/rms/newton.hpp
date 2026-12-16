#pragma once

// The solve at one instant:
// Newton-type iteration on the 2N real bus voltages of r(V) = Y_aug V -
// sum_d I_d(Phi_d(x_n, V_d), V_d) with J = Y_R - blockdiag(B_d), the device
// blocks by forward differences of the devices' own maps, one call per
// store; the Jacobian is held within a solve and an iterate accepted on a
// measured update. Every function here is allocation-free once the
// NewtonWorkspace is sized. Internal to src/rms.

#include "dommel/rms/simulator.hpp"

#include "control/wecc_blocks.hpp"
#include "emt/sparse_lu.hpp"
#include "rms/acceptance_floor.hpp"
#include "rms/device.hpp"
#include "rms/network.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace dommel::rms::detail {

using Stores = std::span<const std::unique_ptr<DeviceStore>>;

/// The updates a held Jacobian may be predicted to need before a refresh.
/// A measurement gave equal counts for 3
/// and 4 on both validation cases; the smaller wastes less on a Jacobian
/// that contracts slowly.
inline constexpr int kChordBudget = 3;

/// Which Jacobian a solve updates with. HoldWithinSolve: the chord, the
/// product's. RefreshEveryUpdate: a Jacobian at every iterate that takes an
/// update and the increment test, the solver before the chord bit for bit
/// (SimulatorTestAccess::refresh_jacobian_every_update and
/// hold_jacobian_to_network).
enum class JacobianPolicy : std::uint8_t { HoldWithinSolve, RefreshEveryUpdate };

/// How HoldWithinSolve forms the Jacobian at V^0 of a solve whose held
/// Jacobian is an earlier solve's (the refreshes Unsettled and Refused of
/// RefreshReason). Differences: a full refresh by forward differences, the
/// chord. Transported: the blocks of the last full refresh, kept in each device's own frame, turned
/// to the frame its candidate has at V^0 (DeviceStore::frame_units). Analytic: a device with a
/// partial analytic block (DeviceStore::partial_blocks, GENROU) takes that block at V^0, every
/// other device holds its block as the last full refresh formed it. AnalyticTransported, the
/// product's: the partial analytic block at V^0 plus the remainder of the last full refresh (its
/// block less the partial block there, the frozen term) turned to the
/// current frame, and every other device transported. Every other refresh
/// is a full one under all four (transport and
/// the partial analytic block). Declared in device.hpp for
/// SimulatorTestAccess::set_held_blocks.
enum class HeldBlocks : std::uint8_t { Differences, Transported, Analytic, AnalyticTransported };

/// The product's HeldBlocks: the one place the default is set, read by
/// NewtonWorkspace and by the simulator.
inline constexpr HeldBlocks kProductHeldBlocks = HeldBlocks::AnalyticTransported;

/// The cheap refreshes between two estimates of the floor's c_h (a full
/// refresh always re-estimates it). The norm moves as
/// ||J_new^{-1} D|| <= ||J_old^{-1} D|| / (1 - ||J_old^{-1} (J_new -
/// J_old)||), and the Jacobian itself moves by ||J_h^{-1} (J_h - J_n)|| =
/// 5.7e-4 (median) to 1.9e-3 (99th percentile) per step on the 9-bus case
/// (measured as the rho of a plain hold), about 1.5e-2 over 8 steps, so c_h
/// ages by about 1.5 % between estimates (derived). An aged floor errs both
/// ways: a c_h too low makes the update test stricter; a c_h too high, or
/// row weights s older than the solve's g, loosen it as far as the residual
/// test allows, and the residual test is the residual bound at the held norm,
/// so every iterate the update test accepts after a cheap refresh still meets
/// the bound. Measured in the per-solve check of the chord tests (Debug
/// windows): the 39-bus largest d_acc is 8.2e-13 pu under Differences,
/// 6.5e-12 under Transported and 1.05e-12 under the product's
/// AnalyticTransported. Chosen against the 4 to 10 solves one estimate costs;
/// a test pins the re-estimate at every eighth cheap refresh.
inline constexpr int kCheapRefreshesPerEstimate = 8;

/// A device's 2 x 2 real block B as dI = a dV + b conj(dV), a = ((drr + dii)
/// + j (dir - dri)) / 2 and b = ((drr - dii) + j (dir + dri)) / 2, with b in
/// the device's own frame: b_net conj(u)^2 for the frame unit u it was formed
/// at. a commutes with every rotation; b turns by u^2 when the frame turns by
/// u (the transport of held blocks).
struct FrameBlock {
  double a_re, a_im;
  double b_re, b_im;
};

/// `blk`, formed with the device's frame at `u` (|u| = 1), in that frame.
[[nodiscard]] FrameBlock into_frame(const DeviceStore::Block2x2& blk, Complex u);

/// The network-frame block of `fb` for the device's frame now at `u`: a
/// dV + b u^2 conj(dV).
[[nodiscard]] DeviceStore::Block2x2 out_of_frame(const FrameBlock& fb, Complex u);

/// What a Jacobian's device blocks depend on besides the iterate.
struct JacobianKey {
  std::uint64_t network_epoch;  // Network::epoch()
  std::uint64_t input_epoch;    // the run's set-point changes
  double dt_s;
  control::wecc::Method m;
  friend bool operator==(const JacobianKey&, const JacobianKey&) = default;
};

/// The factored Jacobian between solves under HoldWithinSolve, and what the
/// acceptance floor knows of it.
struct HeldJacobian {
  bool valid = false;  // factored at a key (prepare() onwards)
  JacobianKey key{};
  double norm_inf = 0.0;  // ||J_h||_inf
  /// 3 times the estimate of ||J_h^{-1} diag(s)||_inf, s the row weights
  /// at the refresh (the floor).
  double c_h = 0.0;
  std::vector<double> s;  // 2N: the row weights g at the last estimate
  /// The last solve was accepted at its first iterate, so the next one
  /// measures its first update with this Jacobian before any refresh.
  bool settled = true;
  /// Cheap refreshes since c_h was last estimated (kCheapRefreshesPerEstimate).
  int cheap_since_estimate = 0;
  /// The last solve found the remainders this Jacobian's cheap
  /// refreshes carry stale, so the next refresh at V^0 is a full one
  /// (RefreshReason::Remainder); every full refresh clears it.
  bool remainder_stale = false;
  /// Estimates of c_h since prepare(), for NewtonStats::floor_estimates.
  std::uint64_t estimates = 0;
};

/// The vectors one solve needs, sized once for a network and its stores
/// (prepare()); nothing grows afterwards.
struct NewtonWorkspace {
  NewtonWorkspace(const Network& net, Stores stores);

  std::vector<Complex> i_dev;                 // N: the devices' Norton injections at the iterate
  std::vector<Complex> yv;                    // N: Y_aug V
  std::vector<double> r;                      // 2N: the residual, real parts then imaginary
  std::vector<double> delta;                  // 2N: the update -J^{-1} r, the same order
  std::vector<double> jac;                    // the Jacobian's values on the network's pattern
  std::vector<double> row_sum;                // 2N: for the infinity norm
  std::vector<DeviceStore::Block2x2> blocks;  // every device's block, store by store
  std::vector<std::size_t> block_offset;      // stores.size() + 1: blocks of store s
  std::vector<std::array<int, 4>> diag_slot;  // per slot: rr, ri, ir, ii of its block
  std::vector<double> g;      // 2N: the acceptance floor's row weights at the solve's V^0
  std::vector<double> noise;  // N: the stores' map noise by slot
  std::vector<double> est_x;  // 2N: the norm estimate's vectors
  std::vector<double> est_v;
  std::vector<double> est_sign;
  std::vector<Complex> units;                  // every device's frame unit, store by store
  std::vector<FrameBlock> frames;              // the last full refresh's remainders in their frames
  std::vector<DeviceStore::Block2x2> partial;  // the partial analytic blocks of a refresh
  /// m = 2 n_i + 2 for the row of Y_aug with the most entries.
  double row_terms = 0.0;
  /// False only through SimulatorTestAccess::hold_jacobian_to_network: the
  /// Jacobian is Y_R alone and no device block is computed, the Picard
  /// iteration, measured against Newton. Not a
  /// product option.
  bool device_blocks = true;
  JacobianPolicy policy = JacobianPolicy::HoldWithinSolve;
  HeldBlocks held_blocks = kProductHeldBlocks;
  HeldJacobian held;
};

/// The largest |r_i| over the 2N real residual entries and the slot it sits
/// at; +inf and the slot of the first non-finite entry when any entry is
/// not finite (such an entry is the worst).
struct Residual {
  double max_abs_pu;
  int slot;
};

/// Why a solve formed and factored a Jacobian, the index of
/// NewtonStats::refreshes: Key (the key changed), Unsettled (the previous
/// solve took updates, so this one forms its Jacobian at V^0), Refused (a
/// Jacobian held from an earlier solve measured a first update that the
/// acceptance test refused), Contraction (the contraction rule), Residual
/// (the update test held and the residual test refused where the held
/// update does not apply), Remainder (the previous solve found the held
/// remainders stale, so this one forms its Jacobian at V^0 by differences),
/// EveryUpdate (the RefreshEveryUpdate policy).
enum class RefreshReason : std::uint8_t {
  Key,
  Unsettled,
  Refused,
  Contraction,
  Residual,
  Remainder,
  EveryUpdate
};
inline constexpr std::size_t kRefreshReasons = 7;

/// One solve's instant: the time it solves into [s] (for messages), its
/// step [s], its rule (BackwardEuler on an event step's half steps) and
/// the run's input epoch (the key of the held Jacobian).
struct SolveStep {
  double t_s;
  double dt_s;
  control::wecc::Method m;
  std::uint64_t input_epoch;
};

/// What one solve did: the updates applied (`iterations`; the candidates of
/// the last iterate are the accepted states), the updates measured and not
/// applied (a refresh's discarded update; none when every update has its
/// own Jacobian), the Jacobians formed and factored by reason, how many of
/// them were cheap (no forward difference, no device map; HeldBlocks), the
/// held updates (a residual-test refusal answered by applying the measured
/// update, at most one per solve), the estimates
/// of the floor's c_h, the largest ratio |Delta_k|_inf / |Delta_{k-1}|_inf
/// of two successive applied updates (0 below two updates), the condition
/// factor c_h of the acceptance floor and the distance d_acc of the update
/// test at
/// the accepted iterate (both NaN when every update has its own Jacobian),
/// the KCL residual of the accepted iterate and its slot, and the largest
/// infinity norm of a Jacobian it used. `update_inf_pu` holds
/// |Delta_k|_inf of every applied update k < iterations: a diagnostic the
/// convergence tests read,
/// not an input of the engine; fixed size so
/// the stats allocate nothing.
struct NewtonStats {
  int iterations;
  int discarded_updates;
  std::array<int, kRefreshReasons> refreshes;
  int cheap_refreshes;
  int residual_holds;
  int floor_estimates;
  double largest_ratio;
  double c_h;
  double d_acc_pu;
  double residual_inf_pu;
  int residual_slot;
  double jacobian_norm;
  std::array<double, kMaxNewtonIterations> update_inf_pu;
};

/// A run's solves summed (SimulatorTestAccess::solver_counters): solves,
/// solves accepted at their first iterate, applied and discarded updates,
/// refreshes by reason, the cheap ones among them, the held updates, the
/// estimates of c_h,
/// and the largest ratio of two successive applied updates in any solve;
/// and the event-time factorisations of Y_new that the stator DC model
/// makes (one per event step with rms::Options::stator_dc_terms, beside
/// the Jacobian's), counted by the Simulator.
struct SolverCounters {
  std::size_t solves = 0;
  std::size_t first_iterate_accepts = 0;
  std::size_t applied_updates = 0;
  std::size_t discarded_updates = 0;
  std::array<std::size_t, kRefreshReasons> refreshes{};
  std::size_t cheap_refreshes = 0;
  std::size_t residual_holds = 0;
  std::size_t floor_estimates = 0;
  double largest_ratio = 0.0;
  std::size_t event_factorisations = 0;
};

/// Adds the solve `st` to `c`.
void count_solve(SolverCounters& c, const NewtonStats& st);

/// The guard of the two-point predictor: the
/// solve of step `k` starts from the two-point extrapolation when k >= 1 and
/// neither step k (`event_now`) nor step k - 1 (`event_before`) is an event
/// step: an extrapolation across a jump would carry the jump into the next
/// start, and an event step's own solves are half steps, not the grid's.
[[nodiscard]] constexpr bool extrapolates(std::size_t k, bool event_now, bool event_before) {
  return k >= 1 && !event_now && !event_before;
}

/// The first iterate of a step's solve. On entry `v_pu`
/// holds V_k and `previous_pu` V_{k-1} (N each); with `extrapolate`, v_pu
/// becomes 2 V_k - V_{k-1} part by part (2a is exact, so each part is one
/// correctly rounded subtraction and a steady state returns V_k bit for
/// bit), otherwise it stays V_k. previous_pu becomes V_k either way.
/// Allocation-free.
void start_iterate(std::span<Complex> v_pu, std::span<Complex> previous_pu, bool extrapolate);

/// Whether a solve that took three or more updates with a
/// Jacobian formed by a cheap refresh at its V^0, its first two chord ratios
/// `theta1` = |Delta^1| / |Delta^0| and `theta2` = |Delta^2| / |Delta^1|
/// and its first update `delta0_pu`, found the held remainders stale: the
/// stale part |2 theta1 - theta2| alone denies a two-update accept,
/// (2 theta1 - theta2)^2 |Delta^0| > beta, and the curvature theta2 -
/// theta1 alone would allow one, 2 (theta2 - theta1)^2 |Delta^0| <= beta
/// or theta2 <= theta1. `beta_pu` is the residual test's bound over ||J_h||
/// (residual_bound_pu at a unit norm). Products and comparisons
/// only.
[[nodiscard]] bool remainder_is_stale(double theta1, double theta2, double delta0_pu,
                                      double beta_pu);

/// i_dev = the Norton injections of every store's candidates at `v_pu`.
void step_candidates_all(Stores stores, std::span<const Complex> v_pu, double dt_s,
                         control::wecc::Method m, std::span<Complex> i_dev);

/// r = Y_aug v - i_dev as 2N reals (real parts, then imaginary
/// parts) into `r`, through `yv`; returns its largest entry and slot.
[[nodiscard]] Residual residual(const Network& net, std::span<const Complex> v_pu,
                                std::span<const Complex> i_dev, std::span<Complex> yv,
                                std::span<double> r);

/// ws.jac = the network's values minus every device's block in
/// ws.blocks at its slot (the network's values alone when ws.device_blocks
/// is false); returns the Jacobian's infinity norm.
[[nodiscard]] double subtract_blocks(const Network& net, Stores stores, NewtonWorkspace& ws);

/// Every store's forward-difference blocks at `v_pu` into
/// ws.blocks (none when ws.device_blocks is false), then subtract_blocks.
[[nodiscard]] double assemble_jacobian(const Network& net, Stores stores,
                                       std::span<const Complex> v_pu, double dt_s,
                                       control::wecc::Method m, NewtonWorkspace& ws);

/// What the next cheap refreshes start from,
/// after a full refresh at
/// `v_pu` (the stores' candidates there) whose blocks ws.blocks holds: each
/// block less its partial analytic block there (the remainder), in its
/// device's frame when ws.held_blocks transports and as it is otherwise,
/// into ws.frames. Under HeldBlocks::Analytic a device with a partial block
/// keeps no remainder: its cheap block is the partial block alone. Not called
/// under HeldBlocks::Differences.
void hold_frames(Stores stores, const SolveStep& step, std::span<const Complex> v_pu,
                 NewtonWorkspace& ws);

/// A cheap refresh's blocks at `v_pu` (whose candidates the stores
/// hold) into ws.blocks: the held remainders of hold_frames, turned to the
/// frame each candidate has at `v_pu` when ws.held_blocks transports (the
/// turn is exact; what changed in the device's own frame is stale,
/// DeviceStore::frame_units names it per kind), plus the partial analytic
/// blocks at `v_pu` when it adds them (exact but for the frozen term).
void cheap_blocks(Stores stores, const SolveStep& step, std::span<const Complex> v_pu,
                  NewtonWorkspace& ws);

/// The SolverError of a solve at `t_s` that reached kMaxNewtonIterations
/// applied and discarded updates, naming the
/// time, the
/// applied and discarded updates and the refreshes of `st`, the ratio of
/// the last measured update to the last applied one, and the largest
/// residual and its bus.
[[noreturn]] void newton_failure(const Network& net, double t_s, const NewtonStats& st,
                                 double last_ratio, Residual worst);

/// The partial-pivoting threshold of the Jacobian's factorisation:
/// 1.0, so each column's pivot is its largest row-scaled candidate: for a
/// column that pivots on its own bus's rows, in an inductive 2 x 2 block,
/// the susceptance entry, at the branch sum after a trip (some columns
/// pivot on a neighbour's row instead); at KLU's default 0.001 the pivot is
/// the real diagonal, which a trip at a lossless bus sets to exactly 0.
/// That every later pivot survives a trip is a conjecture checked on the
/// repository's machine trips, not a proof; a pivot that does become 0 is a
/// SolverError.
inline constexpr double kJacobianPivotThreshold = 1.0;

/// The Jacobian's SparseLu on `backend`, at kJacobianPivotThreshold.
[[nodiscard]] std::unique_ptr<emt::detail::SparseLu> make_jacobian_lu(emt::Backend backend);

/// prepare()'s one factorisation: the stores' candidates at `v_pu` (the
/// power-flow voltages; not accepted), the Jacobian at them over
/// step.dt_s under step.m, assembled into ws.jac and factored into `lu`;
/// under HoldWithinSolve it becomes ws.held at the key of `step` with its
/// floor estimate, so the first solve measures with it, and
/// its blocks what its cheap refreshes start from (HeldBlocks). The KLU backend allocates its
/// numeric object on its first factor(), so this call in prepare() is what lets the first advance()
/// refactor without allocating. The bare Y_R would not do: a built bus whose only ground path is a
/// device has a zero diagonal in Y_aug and the device's block is what makes the Jacobian regular
/// there. Returns the Jacobian's infinity norm; a singular Jacobian is a SolverError naming t = 0
/// and the bus of the failed column.
[[nodiscard]] double factor_initial_jacobian(const Network& net, Stores stores,
                                             const SolveStep& step, std::span<const Complex> v_pu,
                                             emt::detail::SparseLu& lu, NewtonWorkspace& ws);

/// One solve at `step` from `v_pu` (in: the previous accepted solve; out:
/// the accepted iterate), leaving the stores' candidates at the accepted
/// iterate and their accepted states as they were: under ws.policy, the
/// chord (HoldWithinSolve: the held Jacobian, the update and residual
/// tests, the refreshes R1 and R2, the cheap refresh of ws.held_blocks at
/// V^0) or a Jacobian at every iterate that takes an update with the
/// increment test (RefreshEveryUpdate).
/// Applied and
/// discarded updates at most kMaxNewtonIterations, then newton_failure; a
/// singular Jacobian is a SolverError naming the time and the bus of the
/// failed column, and so is a pivot of the sequence kept from prepare()
/// that became exactly 0, named as that cause, not as a singularity;
/// a non-finite residual or update entry is a SolverError naming the time,
/// the iteration and the bus's equation or unknown, before anything is
/// accepted; a store's SolverError (a device map past its
/// inner bound) is rethrown with "at t = <t_s> s: " in front.
[[nodiscard]] NewtonStats newton_iterate(const Network& net, Stores stores, const SolveStep& step,
                                         std::span<Complex> v_pu, emt::detail::SparseLu& lu,
                                         NewtonWorkspace& ws);

/// newton_iterate, then the stores accept the candidates of the accepted
/// iterate.
[[nodiscard]] NewtonStats newton_solve(const Network& net, Stores stores, const SolveStep& step,
                                       std::span<Complex> v_pu, emt::detail::SparseLu& lu,
                                       NewtonWorkspace& ws);

}  // namespace dommel::rms::detail
