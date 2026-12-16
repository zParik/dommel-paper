#pragma once

// Netlist -> MNA circuit compilation and the per-step element kernels.
//
// Unknowns (MNA): node voltages 0..node_count-1 (a NodeId is its own unknown
// index), then one branch current per voltage source, then per transformer
// its internal node `<name>.int` (only when it has a series R or L) followed
// by its primary branch current. Ground is -1 everywhere and is dropped at
// stamping.
//
// Each element kind is one structure of arrays; per-step work is one tight
// loop per kind. Matrix entries are resolved at build time to "slots",
// indices into `Circuit::values` (aligned with `Circuit::pattern`), so
// re-stamping on a refactorisation writes straight into the value array.

#include "dommel/emt/simulator.hpp"
#include "dommel/netlist.hpp"
#include "dommel/waveform.hpp"

#include "emt/csc_pattern.hpp"
#include "emt/grid_time.hpp"
#include "emt/sparse_lu.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

class DeviceStore;  // src/emt/device.hpp

/// Indices into `Circuit::values` for the four entries of a two-terminal
/// stamp, in the order given by the store; -1 where a row or column is ground.
using Slots = std::array<int, 4>;

/// Integration rule for one solve. CDA half steps use backward Euler with
/// step h/2, whose companion conductances equal trapezoidal's with step h, so
/// only the history terms differ and the matrix is never refactored.
/// `Initial` is not a step but the t = 0 solve that records row 0 when the
/// state was set from initial phasors (apply_initial_phasors): every
/// companion's history is chosen so the element reproduces its stored t = 0
/// state (i_hist = i - g v for inductor-like branches, g v - i for a
/// capacitor), lines read their prefilled ring buffers as usual, and each
/// source takes its left limit at 0 under BeforeStart::Formula (no event
/// cursor moves). The solve's result is recorded but not written back into
/// element state, so the stored steady state is what the first step
/// integrates from.
enum class Rule : std::uint8_t { Trapezoidal, BackwardEulerHalf, Initial };

/// Conductance g between a and b. slot = (a,a),(a,b),(b,a),(b,b).
struct ResistorStore {
  std::vector<int> a, b;
  std::vector<double> g;  // 1/R
  std::vector<Slots> slot;
};

/// Companion model: conductance g in parallel with history source i_hist
/// flowing a -> b. i = g*v + i_hist.
struct InductorStore {
  std::vector<int> a, b;
  std::vector<double> g;       // h/(2L)
  std::vector<double> i_hist;  // history current source
  std::vector<double> i, v;    // branch current (a -> b) and voltage at the last solve
  std::vector<Slots> slot;     // (a,a),(a,b),(b,a),(b,b)
};

/// Companion model: conductance g in parallel with history source i_hist
/// flowing b -> a. i = g*v - i_hist.
struct CapacitorStore {
  std::vector<int> a, b;
  std::vector<double> g;       // 2C/h
  std::vector<double> i_hist;  // history current source
  std::vector<double> i, v;    // branch current (a -> b) and voltage at the last solve
  std::vector<Slots> slot;     // (a,a),(a,b),(b,a),(b,b)
};

/// Grid step index meaning "this solve is not at a grid time" (the first CDA
/// half step, at t_k + h/2).
inline constexpr std::size_t kOffGrid = static_cast<std::size_t>(-1);

/// Discontinuities of each source's waveform snapped to the grid, flattened.
/// Left-limit rule: the solve into grid step k uses a source's pre-event value
/// when one of its own discontinuities snapped to k (row k records that
/// pre-event solution; the CDA half steps k -> k+1 then use post-event values).
struct SourceEvents {
  std::vector<std::size_t> begin;   // per source, offset into step/time; size sources + 1
  std::vector<std::size_t> step;    // snapped step, strictly increasing per source
  std::vector<double> time;         // earliest actual event time snapped to that step
  std::vector<std::size_t> cursor;  // per source, first entry not yet passed
};

/// Branch unknown `row` is the current from pos through the source to neg.
/// slot = (pos,row),(row,pos),(neg,row),(row,neg) holding +1,+1,-1,-1.
struct VoltageSourceStore {
  std::vector<int> pos, neg, row;
  std::vector<Waveform> w;
  std::vector<Slots> slot;
  SourceEvents events;
};

/// Injects value(t) into `to` and draws it from `from`.
struct CurrentSourceStore {
  std::vector<int> from, to;
  std::vector<Waveform> w;
  std::vector<double> value;  // source value at the last solve
  SourceEvents events;
};

/// Toggle steps of every switch, flattened like `SourceEvents` (a switch has
/// no waveform, so only the snapped step is kept, not an exact time). A
/// relayed breaker's switch (SwitchStore::runtime) has one more, trailing
/// entry outside the parity count: kNoRuntimeToggle until the relay's trip
/// writes its step (set_runtime_toggle), a step no k equals, so that
/// toggle_switches neither applies nor skips past it.
struct SwitchEvents {
  std::vector<std::size_t> begin;   // per switch, offset into step; size switches + 1
  std::vector<std::size_t> step;    // snapped step, strictly increasing per switch
  std::vector<std::size_t> cursor;  // per switch, first entry not yet applied
};

/// Two-state resistor: g_on (closed) or g_off (open) between a and b. `closed`
/// is the current state; `initial_closed` is the netlist's starting state,
/// kept to restore both on reset_state(). `base_values` is a snapshot of
/// `Circuit::values` with no switch contribution at all, taken once the
/// first time a switch's conductance is applied (after every other kind,
/// including lines and transformers, has stamped); every toggle and every
/// reset then rewrites each switch's four `slot` entries as base + the sum
/// of every switch's current conductance there, rather than adding or
/// subtracting g_on/g_off directly -- those are many orders of magnitude
/// apart by default (1e6 and 1e-9), so a running +-delta loses precision to
/// cancellation. The sparsity pattern itself never changes.
struct SwitchStore {
  std::vector<int> a, b;
  std::vector<char> closed, initial_closed;
  std::vector<double> g_on, g_off;
  std::vector<Slots> slot;                        // (a,a),(a,b),(b,a),(b,b)
  std::vector<std::vector<double>> toggle_times;  // per switch, raw netlist times
  std::vector<char> runtime;        // per switch: 1 for a relayed device's breaker (Netlist)
  std::vector<double> base_values;  // Circuit::values with no switch contribution; captured once
  SwitchEvents events;
};

/// Bergeron (lossless) line between ends a and b. Each end is g = 1/zc to
/// ground in parallel with a history source: i_ab = g v_a + I_a (current
/// entering the line at a), i_ba = g v_b + I_b, with
///   I_a(t) = -(g v_b(t - tau) + i_ba(t - tau)),
///   I_b(t) = -(g v_a(t - tau) + i_ab(t - tau)).
/// End voltages and currents are kept in per-line ring buffers of `cap`
/// samples at grid times (sample m at slot m mod cap, non-negative even for
/// m < 0, flattened with offset `buf_begin`); values at t - tau are linearly
/// interpolated between the two bracketing samples. Samples before t = 0
/// are zero (reset_lines) or, with initial phasors, the steady-state past
/// (init_lines). Only full grid solves write
/// to the buffers; the first CDA half step (off grid) reads at t_k + h/2 - tau
/// and writes nothing. The integration rule does not affect the line.
struct LineStore {
  std::vector<std::string> name;  // netlist names, for diagnostics
  std::vector<int> a, b;
  std::vector<double> g;               // 1/zc
  std::vector<double> tau_steps;       // tau/h (>= 1)
  std::vector<double> hist_a, hist_b;  // I_a, I_b of the pending/last solve
  std::vector<double> v_a, v_b;        // end voltages at the last solve
  std::vector<double> i_ab, i_ba;      // currents entering the line at a / b at the last solve
  std::vector<Slots> slot;             // (a,a), -1, -1, (b,b)
  std::vector<std::size_t> cap;        // ring capacity ceil(tau/h) + 2
  std::vector<std::size_t> buf_begin;  // per line offset into the buffers; size lines + 1
  std::vector<double> buf_va, buf_vb, buf_iab, buf_iba;  // sized in reset_lines()
  /// Grid step of the pending solve (set by load_rhs), or kOffGrid; the
  /// following update_state writes the ring buffers only when it is on grid.
  std::size_t write_step = kOffGrid;
};

/// Two-winding transformer: ideal ratio n = Np/Ns plus an optional series
/// branch (winding resistance r and leakage l, referred to the primary) from
/// p1 to the internal node `mid`. Without either, mid = p1 and no series
/// branch is stamped. Branch unknown `row` is j, the current into the ideal
/// primary winding at its mid side:
///   row j: v_mid - v_p2 - n (v_s1 - v_s2) = 0
///   KCL:   +j at mid, -j at p2, -n j at s1, +n j at s2.
/// The series branch is one companion conductance g = 1/(r + 2l/h) (the same
/// for trapezoidal and the CDA backward-Euler half step) with history source
/// i_hist flowing p1 -> mid: i = g v + i_hist.
struct TransformerStore {
  std::vector<int> p1, p2, s1, s2, mid, row;
  std::vector<double> n;
  std::vector<char> series;    // 1 when r or l is nonzero
  std::vector<double> r, lh;   // winding resistance, 2 l / h
  std::vector<double> g;       // series conductance 1/(r + 2l/h), 0 without series
  std::vector<double> i_hist;  // series history source
  std::vector<double> i, v;    // series current (p1 -> mid) and voltage at the last solve
  std::vector<Slots> slot;     // series (p1,p1),(p1,mid),(mid,p1),(mid,mid)
  /// Ideal part: (row,mid),(row,p2),(row,s1),(row,s2),(mid,row),(p2,row),
  /// (s1,row),(s2,row) holding 1,-1,-n,n,1,-1,-n,n.
  std::vector<std::array<int, 8>> ideal_slot;
};

/// Maximum windings a coupled inductor may have.
inline constexpr std::size_t kMaxWindings = 3;

/// N-winding (N <= kMaxWindings) coupled inductance. Adds no MNA unknowns:
/// like a plain inductor, its companion model is a conductance stamped
/// directly between each winding's terminals, generalised to a matrix.
/// Companion: i(t) = G v(t) + I_hist, with v_k = V(from[k]) - V(to[k]) and
/// i_k the current flowing from[k] -> to[k]; G = (h/2) L^-1 (n x n, SPD --
/// validated by Netlist::add_coupled_inductor). Trapezoidal history
/// I_hist = i(t-h) + G v(t-h); BE(h/2) (CDA half step) I_hist = i(t-h), same
/// G. This is the exact n = 1 reduction of InductorStore's g = h/(2L),
/// ih = i + g v (trapezoidal) / ih = i (BE half step).
///
/// Every per-winding array uses a fixed stride of kMaxWindings (n x n blocks:
/// kMaxWindings^2) regardless of an element's actual winding count `n`, so
/// state is reset with one std::ranges::fill; entries at index >= n are never
/// read or written by the per-step loops, which iterate 0..n-1 only.
struct CoupledInductorStore {
  std::vector<std::size_t> n;        // winding count, 1..kMaxWindings
  std::vector<int> from, to;         // flat, stride kMaxWindings
  std::vector<double> g;             // flat n x n row-major, stride kMaxWindings^2
  std::vector<double> i_hist, i, v;  // flat, stride kMaxWindings
  std::vector<Slots> slot;           // flat n x n block (k,j), stride kMaxWindings^2
};

/// Disjoint-set union over node ids [-1, node_count), indexed as id + 1 so
/// ground (-1) is slot 0. Used only for the pre-solve diagnostics
/// (check_connectivity, check_voltage_source_loops and the device stores'
/// DeviceStore::connect_dc_paths), never per step.
class NodeUnionFind {
 public:
  explicit NodeUnionFind(std::size_t node_count) : parent_(node_count + 1) {
    // std::ranges::iota (clang-tidy's modernize-use-ranges suggestion) is
    // absent from libstdc++ 14 and the matching libc++, the pinned CI
    // toolchain's standard libraries, though the compilers otherwise accept
    // C++23 (a build on that toolchain failed on it).
    // NOLINTNEXTLINE(modernize-use-ranges)
    std::iota(parent_.begin(), parent_.end(), std::size_t{0});
  }

  void unite(NodeId a, NodeId b) {
    const std::size_t ra = find(idx(a));
    const std::size_t rb = find(idx(b));
    if (ra != rb) {
      parent_.at(ra) = rb;
    }
  }

  [[nodiscard]] bool connected(NodeId a, NodeId b) {
    return find(idx(a)) == find(idx(b));
  }

  /// The class of a, an index below node_count + 1.
  [[nodiscard]] std::size_t root(NodeId a) {
    return find(idx(a));
  }

 private:
  static std::size_t idx(NodeId id) {
    // id >= -1 (ground); wraps id = -1 to SIZE_MAX, then +1 wraps to 0.
    return static_cast<std::size_t>(id) + 1;
  }

  std::size_t find(std::size_t x) {
    while (parent_.at(x) != x) {
      parent_.at(x) = parent_.at(parent_.at(x));
      x = parent_.at(x);
    }
    return x;
  }

  std::vector<std::size_t> parent_;
};

struct Circuit {
  int n = 0;           // unknown count
  int node_count = 0;  // unknowns 0..node_count-1 are node voltages
  double h = 0.0;      // time step
  /// The step the inductive and capacitive companions are built at: h, or
  /// under the exact prewarp (2 / w0) tan(w0 h / 2).
  double h_companion = 0.0;
  CscPattern pattern;
  std::vector<double> values;  // trapezoidal system matrix, aligned with pattern
  std::vector<std::string> unknown_names;

  ResistorStore resistors;
  InductorStore inductors;
  CapacitorStore capacitors;
  VoltageSourceStore voltage_sources;
  CurrentSourceStore current_sources;
  SwitchStore switches;
  LineStore lines;
  TransformerStore transformers;
  CoupledInductorStore coupled_inductors;
};

/// Compiles `net` for time step `h`: unknown map, element stores, CSC
/// pattern, slot maps and numeric values. Each of `devices` adds its
/// constant pattern entries (DeviceStore::collect_pattern) and then stamps
/// its constant conductances into the values (DeviceStore::stamp, after
/// every netlist element); devices add no unknowns. Throws `NetlistError`
/// for a line whose travel time is below `h`. `h_companion_s` (0: h) is
/// the step of the inductors', capacitors', transformers' and coupled
/// windings' companions (Circuit::h_companion); lines and the rest keep h.
[[nodiscard]] Circuit build_circuit(const Netlist& net, double h,
                                    std::span<const std::unique_ptr<DeviceStore>> devices = {},
                                    double h_companion_s = 0.0);

/// Zeroes all element state (history, branch currents and voltages, line
/// ring buffers) and reverts every switch to its netlist starting state
/// (undoing any toggle deltas written into `c.values`). Sizes the line ring
/// buffers, so it allocates on its first call; call from prepare().
void reset_state(Circuit& c);

/// Build-time helpers for the switch kind, implemented in
/// elements/switch.cpp: appends `net.switches()` into `c.switches` (called
/// from fill_stores); resolves each switch's four value-array slots once
/// `c.pattern` exists (called from resolve_and_stamp, before lines and
/// transformers stamp -- it does not touch `c.values` itself, since a
/// switch's starting conductance is only safe to apply once every other
/// kind, including lines and transformers, has stamped); and reverts every
/// switch to its starting state, capturing `base_values` from `c.values` the
/// first time it runs (called from reset_state, so this always happens
/// before the first factor()). Not part of the public build_circuit/
/// reset_state contract; declared here only so circuit.cpp can call them.
void fill_switch_store(const Netlist& net, Circuit& c);
void stamp_switches(Circuit& c);
void reset_switches(Circuit& c);
/// Rewrites every switch's value slots as base_values plus every switch's
/// present conductance (after base_values changed with the step).
/// Does not allocate.
void restamp_switches(Circuit& c);

/// Build-time and per-step helpers for Bergeron lines (elements/line.cpp) and
/// transformers (elements/transformer.cpp), called from circuit.cpp like the
/// switch helpers above. fill_line_store throws `NetlistError` if a line's
/// tau < h; fill_transformer_store appends internal unknowns (c.n grows).
/// The load_* functions add history terms into `rhs`; the update_* functions
/// read the solution. None of the per-step functions allocate.
void fill_line_store(const Netlist& net, Circuit& c);
void add_line_pattern(const Circuit& c, std::vector<std::pair<int, int>>& coords);
void stamp_lines(Circuit& c);
void reset_lines(Circuit& c);
void load_line_rhs(Circuit& c, double t, std::size_t grid_step, std::span<double> rhs);
void update_lines(Circuit& c, std::span<const double> x);

void fill_transformer_store(const Netlist& net, Circuit& c);
void add_transformer_pattern(const Circuit& c, std::vector<std::pair<int, int>>& coords);
void stamp_transformers(Circuit& c);
void reset_transformers(Circuit& c);
void load_transformer_rhs(Circuit& c, Rule rule, std::span<double> rhs);
void update_transformers(Circuit& c, std::span<const double> x);

/// Build-time and per-step helpers for coupled inductors
/// (elements/coupled_inductor.cpp), called from circuit.cpp like the line and
/// transformer helpers above. Adds no unknowns (c.n is untouched). None of
/// the per-step functions allocate.
void fill_coupled_inductor_store(const Netlist& net, Circuit& c);
void add_coupled_inductor_pattern(const Circuit& c, std::vector<std::pair<int, int>>& coords);
void stamp_coupled_inductors(Circuit& c);
void reset_coupled_inductors(Circuit& c);
void load_coupled_inductor_rhs(Circuit& c, Rule rule, std::span<double> rhs);
void update_coupled_inductors(Circuit& c, std::span<const double> x);

/// Every event (source discontinuity or switch toggle) of `net` whose
/// requested time is off grid by grid_time.hpp's is_off_grid rule, over the
/// window init_source_events and init_switch_events use (steps <= n_steps),
/// in netlist order: voltage sources, then current sources, then switches,
/// each in time order. Every requested time is listed,
/// including jumps of one source sharing a step and switch toggles that
/// cancel by parity. Allocates; call from prepare().
[[nodiscard]] std::vector<SnappedEvent> snapped_events(const Netlist& net, double h,
                                                       std::size_t n_steps);

/// Snaps every source discontinuity te to step round(te/h) over the whole
/// simulated window (te up to and including the half step past n_steps*h, so
/// an event snapping down onto the last step is never missed even when
/// t_end < n_steps*h), fills each source's `events` (steps <= n_steps) and
/// rewinds their cursors. `before` decides whether t = 0 is an event
/// (discontinuities()): BeforeStart::Zero from the zero state,
/// BeforeStart::Formula when starting from initial phasors. Returns the
/// sorted, unique CDA event steps k in [0, n_steps). Allocates; call from
/// prepare().
std::vector<std::size_t> init_source_events(Circuit& c, std::size_t n_steps, BeforeStart before);

/// Snaps every switch's toggle times to step round(te/h) over the same
/// simulated window as init_source_events, fills `c.switches.events` and
/// rewinds its cursors. Several toggles of one switch snapping to the same
/// step collapse by parity: an even count is a net no-op and leaves no event
/// for that switch at that step; an odd count is one net toggle. Returns the
/// sorted, unique event steps k in [0, n_steps) across all switches (a step
/// where every switch's count there was even contributes nothing). Allocates;
/// call from prepare(). Implemented in elements/switch.cpp.
std::vector<std::size_t> init_switch_events(Circuit& c, std::size_t n_steps);

/// Toggles every switch scheduled at step `k` (advancing its cursor; several
/// toggles of one switch snapped to the same step already collapsed to net
/// parity by init_switch_events, so every entry here is a real state change).
/// If any switch actually toggled, rewrites every switch's four `c.values`
/// slots exactly from `base_values` plus the current sum of every switch's
/// conductance (see SwitchStore); a step with no switch scheduled touches
/// nothing. Returns whether any switch toggled, so the caller knows whether a
/// refactorisation is needed. Does not allocate. Implemented in
/// elements/switch.cpp.
bool toggle_switches(Circuit& c, std::size_t k);

/// Every step at which a scheduled toggle acts, in order, with the switch
/// states it leaves, replayed from the present ones; run-time toggles, which
/// no schedule holds, are not replayed.
/// Allocates; for prepare().
[[nodiscard]] std::vector<std::pair<std::size_t, std::vector<char>>> scheduled_switch_states(
    const Circuit& c);

/// The run-time toggle entry's value before a relay writes it.
inline constexpr std::size_t kNoRuntimeToggle = std::numeric_limits<std::size_t>::max();

/// The run-time toggle step of switch `e` (kNoRuntimeToggle until
/// set_runtime_toggle), after init_switch_events. Error naming the switch
/// for one that is not a relayed breaker's. Does not allocate.
[[nodiscard]] std::size_t runtime_toggle(const Circuit& c, std::size_t e);

/// Writes step `k` into switch `e`'s run-time toggle entry, so that
/// toggle_switches opens it at k. Error,
/// naming the invariant, for a switch that is not a relayed breaker's or
/// whose entry was written already (each relayed device trips at most
/// once). The caller has checked k against the run (EventCursor::
/// schedule). Does not allocate.
void set_runtime_toggle(Circuit& c, std::size_t e, std::size_t k);

/// Sets every element's state to the sinusoidal steady state at angular
/// frequency `omega` implied by the node phasors `v` (one per node, peak,
/// cosine convention, size node_count), as if that steady state had run for
/// all t < 0 under the trapezoidal rule at step h (see
/// Simulator::set_initial_phasors): each two-terminal or coupled companion
/// takes its trapezoidal steady-state admittance -- the continuous one at the
/// bilinear-transform frequency s = j (2/h) tan(omega h / 2) -- and stores
/// the real parts of its branch current and voltage phasors; lines fill
/// their ring buffers (init_lines). Call after reset_state(); throws
/// `SolverError` for a line whose steady state is indeterminate (a
/// half-wave resonance). Allocates nothing.
void apply_initial_phasors(Circuit& c, double omega, std::span<const std::complex<double>> v);

/// Per-kind parts of apply_initial_phasors for lines (elements/line.cpp),
/// transformers (elements/transformer.cpp) and coupled inductors
/// (elements/coupled_inductor.cpp). `tan_half` is tan(omega h / 2).
///
/// Lines: with the interpolation delay operator the ring buffers realise,
/// D = z^floor(-q) ((1 - f) + f z), z = e^{j omega h}, q = tau/h,
/// f = -q - floor(-q) (e^{-j omega tau} up to O((omega h)^2)), the end
/// currents solve i_ab = g v_a - D (g v_b + i_ba) and its mirror:
/// i_ab = g ((1 + D^2) v_a - 2 D v_b) / (1 - D^2); every buffer sample at
/// step -m (m = 0 .. cap-1) is the real part of phasor * z^-m.
void init_lines(Circuit& c, double omega, std::span<const std::complex<double>> v);
void init_transformers(Circuit& c, double tan_half, std::span<const std::complex<double>> v);
void init_coupled_inductors(Circuit& c, double tan_half, std::span<const std::complex<double>> v);

/// Bergeron line `e`'s discrete delay operator D at `omega` (see init_lines)
/// and its steady-state two-port admittance: i_ab = y11 v_a + y12 v_b,
/// i_ba = y12 v_a + y11 v_b, y11 = g (1 + D^2)/(1 - D^2),
/// y12 = -2 g D/(1 - D^2). Throws `SolverError` naming the line at a
/// half-wave resonance (|1 - D^2| < 1e-12), where no steady state exists.
struct LinePhasorAdmittance {
  std::complex<double> y11, y12;
};
[[nodiscard]] LinePhasorAdmittance line_phasor_admittance(const Circuit& c, std::size_t e,
                                                          double omega);

/// Complex MNA system of the discretised network's sinusoidal steady state
/// at one frequency, assembled by solve_steady_state(). Unknowns are the real
/// MNA's (c.n: node voltages, voltage-source branch currents, transformer
/// internal nodes and primary currents), as peak phasors in the cosine
/// convention. add() and inject() drop ground (-1) like their real
/// counterparts; duplicate entries are summed.
struct PhasorSystem {
  double frequency_hz = 0.0;  // steady-state frequency [Hz]
  double omega = 0.0;         // angular frequency 2 pi frequency_hz [rad/s]
  double tan_half = 0.0;      // tan(omega h / 2): s = j (2/h) tan_half
  std::vector<std::pair<std::pair<int, int>, std::complex<double>>> entries;  // ((row, col), y)
  std::vector<std::complex<double>> rhs;                                      // size c.n

  void add(int row, int col, std::complex<double> y) {
    if (row >= 0 && col >= 0) {
      entries.push_back({{row, col}, y});
    }
  }
  /// Admittance y between a and b (a two-terminal stamp).
  void add_admittance(int a, int b, std::complex<double> y) {
    add(a, a, y);
    add(a, b, -y);
    add(b, a, -y);
    add(b, b, y);
  }
  void inject(int row, std::complex<double> v) {
    if (row >= 0) {
      rhs.at(static_cast<std::size_t>(row)) += v;
    }
  }
};

/// Extra stamps for the steady-state solve beyond the netlist elements: the
/// hook through which device stores (DeviceStore::phasor_stamp) add their
/// Norton admittance entries and phasor current injections to the system
/// before it is solved. Called once each, after every element has stamped.
using PhasorStamp = std::function<void(PhasorSystem&)>;

/// Phasor of source waveform `w` at `omega` for the steady-state solve: a
/// Sine A sin(w t + phi) at exactly `frequency_hz` with zero offset is
/// A e^{j(phi - pi/2)} (cosine convention, so Re{P e^{j w t}} equals
/// evaluate()); any waveform identically zero for t < 0 under
/// BeforeStart::Formula (Dc 0, a zero-amplitude Sine, a Step with amplitude
/// 0 or t0 >= 0, a Ramp with slope 0 or t0 >= 0, a PWL zero on (-inf, 0))
/// is 0 -- its later changes are ordinary events. Anything else throws
/// `NetlistError` naming `owner`.
[[nodiscard]] std::complex<double> source_phasor(const Waveform& w, double frequency_hz,
                                                 std::string_view owner);

/// tan(omega h / 2), omega = 2 pi frequency_hz: the trapezoid's steady state
/// at that frequency is the continuous one at s = j (2/h) tan_half (the
/// PhasorSystem's tan_half). Implemented in steady_state.cpp.
[[nodiscard]] double phasor_tan_half(double h_s, double frequency_hz);

/// Node phasors (size node_count) of the exact sinusoidal steady state of the
/// discretised network at `frequency_hz`: one complex MNA solve with every
/// element at its trapezoidal steady-state admittance (resistors; switches
/// at their current state; inductors, capacitors, coupled inductors and the
/// transformer series branch at s = j (2/h) tan(omega h / 2); the ideal
/// transformer rows as in the real MNA; lines as their two-port
/// line_phasor_admittance), sources at source_phasor(), then every
/// `phasor_stamp` callback. Feeding the result to apply_initial_phasors()
/// starts the simulation exactly on that discrete steady state. `net` must
/// be the netlist `c` was built from (source names for errors). Throws
/// `NetlistError` for a source with no phasor at this frequency and
/// `SolverError` for a singular steady-state system (e.g. an undamped LC
/// resonance at exactly this frequency). Allocates; call from prepare().
/// Implemented in steady_state.cpp.
[[nodiscard]] std::vector<std::complex<double>> solve_steady_state(
    const Circuit& c, const Netlist& net, double frequency_hz,
    std::span<const PhasorStamp> phasor_stamp = {});

/// Per-kind stamps of solve_steady_state for lines, transformers and
/// coupled inductors (implemented beside their other helpers).
void add_line_phasor_stamps(const Circuit& c, PhasorSystem& sys);
void add_transformer_phasor_stamps(const Circuit& c, PhasorSystem& sys);
void add_coupled_inductor_phasor_stamps(const Circuit& c, PhasorSystem& sys);

/// Throws `SolverError` naming every node with no path to ground through
/// any element that stamps a conductance or an MNA constraint: union-find
/// over resistors, inductors, capacitors (the trapezoidal companion 2C/h
/// keeps the matrix nonsingular), voltage sources, switches (both open and
/// closed are finite resistors), transformer windings (primary and secondary
/// unioned separately, never across windings), coupled inductor windings
/// (each from[k]-to[k] unioned separately, never across windings) and line
/// ends each unioned to ground through Zc. Current sources stamp nothing and
/// link nothing, so an island joined to the rest only by current sources (or
/// an unreferenced transformer or coupled inductor winding) stays an error.
/// Each of `devices` then adds its own DC paths
/// (DeviceStore::connect_dc_paths; e.g. a machine's stator ties each
/// terminal to ground through its EMF).
///
/// Magnetic coupling alone never counts as a path, and that is exact, not
/// conservative: in an island joined to the rest only through the mutual
/// coupling of coupled-inductor windings lying wholly inside it, every
/// element in the island (each such winding included) takes as much current
/// out of the island's nodes as it puts in, so the island's KCL rows sum to
/// exactly zero and the MNA matrix is singular.
void check_connectivity(const Netlist& net,
                        std::span<const std::unique_ptr<DeviceStore>> devices = {});

/// Throws `SolverError` naming the first voltage source whose two terminals
/// are already connected by other voltage sources (a loop of ideal voltage
/// sources).
void check_voltage_source_loops(const Netlist& net);

/// Computes history terms for a solve to time `t` under `rule` and writes the
/// full right-hand side into `rhs` (size n). `grid_step` is the step index k
/// with t = t_k, or kOffGrid; successive calls must not decrease it. Sources
/// with a discontinuity snapped to `grid_step` contribute their pre-event
/// value. Does not allocate.
void load_rhs(Circuit& c, Rule rule, double t, std::size_t grid_step, std::span<double> rhs);

/// Updates branch voltages and currents from the solution `x` (size n).
void update_state(Circuit& c, std::span<const double> x);

/// The four-stage event step: every
/// stage is a backward-Euler h/2 solve X_j = s_j + (h/2) f(X_j) on the
/// trapezoid's matrix, and each start s_j is a fixed combination of x_n and
/// the stages before it. Slot 0 holds x_n, slot j the stage X_j.
inline constexpr std::size_t kEventSlots = 4;
using StageWeights = std::array<double, kEventSlots>;
/// The starts of stages 3 and 4 over the slots (x_n, X_1, X_2, X_3).
inline constexpr StageWeights kStage3Start = {1.0, -1.0, 1.0, 0.0};
inline constexpr StageWeights kStage4Start = {0.0, 1.0, 1.0, -1.0};

/// The stage states of every netlist element whose backward-Euler h/2
/// history reads only its own state: inductor and coupled-inductor
/// currents, capacitor voltages, transformer series currents. A line's
/// history reads its delay buffers, which no stage moves.
struct EventStages {
  std::array<std::vector<double>, kEventSlots> l, c, t, k;
};

/// Sizes `s` for `c` (prepare(); the time loop then allocates nothing).
void size_event_stages(const Circuit& c, EventStages& s);
/// Stores the element states of `c` in slot `slot` of `s`.
void save_event_stage(const Circuit& c, EventStages& s, std::size_t slot);
/// Writes sum_j w[j] slot_j into every element state of `c`: the next
/// stage's start, so the backward-Euler h/2 solve from it is that stage.
void restage_event(Circuit& c, const EventStages& s, const StageWeights& w);

/// sum_j w[j] slots[j], the start of a stage from saved stage values (a
/// real or complex state).
template <class T>
[[nodiscard]] T stage_start(const std::array<T, kEventSlots>& slots, const StageWeights& w) {
  T v = slots[0] * w[0];
  for (std::size_t j = 1; j < kEventSlots; ++j) {
    v += slots[j] * w[j];
  }
  return v;
}

/// The same for a state of N phases, phase by phase.
template <std::size_t N>
[[nodiscard]] std::array<double, N> stage_start(
    const std::array<std::array<double, N>, kEventSlots>& slots, const StageWeights& w) {
  std::array<double, N> v{};
  for (std::size_t p = 0; p < N; ++p) {
    v[p] = stage_start(
        std::array<double, kEventSlots>{slots[0][p], slots[1][p], slots[2][p], slots[3][p]}, w);
  }
  return v;
}

/// Slots (a,a),(a,b),(b,a),(b,b) of a conductance between a and b.
[[nodiscard]] Slots conductance_slots(const CscPattern& p, int a, int b);

/// Adds conductance `g` at `s` (from conductance_slots): +g on the diagonal
/// entries, -g off the diagonal.
void add_conductance(std::span<double> values, const Slots& s, double g);

// Per-step kernels index with operator[]: every index is an unknown or slot
// resolved and range-checked (find_slot, pattern building) at build time, and
// these run once per element per step, so a bounds check per access is pure
// overhead. The unchecked-access check is suppressed only around them.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

/// Value of unknown `k` in `x`; ground reads 0.
inline double at(std::span<const double> x, int k) {
  return k < 0 ? 0.0 : x[static_cast<std::size_t>(k)];
}

/// Phasor of node `k` in `v` (node phasors, indexed by NodeId); ground reads
/// 0. Used only at prepare(), but kept beside at() as its phasor twin.
inline std::complex<double> phasor_at(std::span<const std::complex<double>> v, int k) {
  return k < 0 ? std::complex<double>{} : v[static_cast<std::size_t>(k)];
}

/// rhs[k] += v unless k is ground.
inline void inject(std::span<double> rhs, int k, double v) {
  if (k >= 0) {
    rhs[static_cast<std::size_t>(k)] += v;
  }
}

/// values[slot] += v unless slot is -1 (ground row or column).
inline void add_value(std::span<double> values, int slot, double v) {
  if (slot >= 0) {
    values[static_cast<std::size_t>(slot)] += v;
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace dommel::emt::detail
