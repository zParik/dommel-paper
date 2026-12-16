#pragma once

// The discretised network seen at a complex step shift z: every element's
// exact discrete transfer, every source zeroed, each device's admittance at
// z (DeviceStore::loop_stamp), and the positive-sequence driving-point
// admittance of a set of three-phase terminals.
// The damper certificate evaluates it
// on a contour |z| = rho; one factorisation per z serves every terminal.

#include "emt/complex_lu.hpp"
#include "emt/csc_pattern.hpp"
#include "emt/mode_count.hpp"
#include "emt/scaled_complex.hpp"
#include "util/worker_pool.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <string>
#include <vector>

namespace dommel::emt::detail {

struct Circuit;
class DeviceStore;

/// One device stamp's entry and its slot in the loop network's pattern.
struct StampSlot {
  int row;
  int col;
  int slot;
};

/// A device's stamps at w = z^-1 into the loop network's matrix
/// (DeviceStore::loop_stamp). A network's devices stamp the same entries in
/// the same order at every point, so the k-th `add` takes its slot from the
/// k-th entry of the network's slot map when that names the same (row, col);
/// otherwise (a device whose stamps changed with its state) the entry is
/// found by binary search, with the same slot. With `record` the map is
/// built instead (allocates; the network's construction only). An entry
/// missing from the pattern is an Error (the device's collect_loop_pattern
/// or its time-step pattern must hold it).
class LoopStamp {
 public:
  LoopStamp(const CscPattern& p, std::span<std::complex<double>> values, std::complex<double> w,
            double h_s, std::vector<StampSlot>& slots, bool record)
      : p_(p), values_(values), w_(w), h_s_(h_s), slots_(slots), record_(record) {}
  /// w = z^-1, the step's delay at the point of evaluation.
  [[nodiscard]] std::complex<double> w() const {
    return w_;
  }
  /// The run's step [s].
  [[nodiscard]] double h_s() const {
    return h_s_;
  }
  /// Adds `y` at (row, col); ground (-1) is dropped.
  void add(int row, int col, std::complex<double> y);

 private:
  const CscPattern& p_;
  std::span<std::complex<double>> values_;
  std::complex<double> w_;
  double h_s_;
  std::vector<StampSlot>& slots_;
  bool record_;
  std::size_t next_ = 0;
};

/// The complex sparse LU the loop network factorises at each z (KLU's
/// complex routines, or Eigen's real SparseLU on the real embedding). Defined in
/// emt/complex_lu.hpp.
class ComplexLu;

class LoopNetwork {
  struct LaneTag {};  // the lanes' constructor's key

 public:
  /// Builds the pattern (the circuit's, each line's coupling between its
  /// ends, and every store's collect_loop_pattern), the per-kind value
  /// arrays and the symbolic analysis, for the three-phase `terminals`
  /// (node ids). `klu` selects KLU's complex routines (allocation-free after
  /// construction) over Eigen's. Allocates; call at prepare().
  /// `threads` in [1, util::WorkerPool::kMaxThreads]: the lanes a count's
  /// cells run on, one per thread; the result does not depend on it.
  LoopNetwork(const Circuit& c, std::span<const std::unique_ptr<DeviceStore>> devices,
              std::vector<std::array<int, 3>> terminals, bool klu, std::size_t threads);
  /// A lane of another network: the same pattern and buffers,
  /// without lanes of its own; its phase sequences serve its terminals'
  /// solves alone, so has_phase_triples() is false on it.
  LoopNetwork(LaneTag, const Circuit& c, std::span<const std::unique_ptr<DeviceStore>> devices,
              std::vector<std::array<int, 3>> terminals, bool klu);
  ~LoopNetwork();
  LoopNetwork(const LoopNetwork&) = delete;
  LoopNetwork& operator=(const LoopNetwork&) = delete;
  LoopNetwork(LoopNetwork&&) = delete;
  LoopNetwork& operator=(LoopNetwork&&) = delete;

  /// Takes the switches' present states from `c` (the topology). Does not
  /// allocate.
  void set_switches(const Circuit& c);
  /// The same from a state vector (one entry per switch, nonzero closed).
  void set_switches(std::span<const char> closed);

  /// The positive-sequence driving-point admittance Y_1 [S] of every
  /// terminal at w = z^-1 into `y` (size terminals), from one factorisation.
  /// `fresh_allowed` permits a fresh numeric factorisation (which
  /// allocates) when the kept pivot sequence loses accuracy; without it that
  /// case is a SolverError. SolverError for a singular matrix or a backward
  /// error above 1e-8 after refinement. A terminal whose response
  /// departs from balance (|Z_2| > 1e-6 |Z_1|) is flagged. Where the
  /// loop matrix is block circulant the columns are solved on its
  /// positive-sequence network.
  void admittances(std::complex<double> w, std::span<std::complex<double>> y, bool fresh_allowed);
  /// Terminal t's Y_1 [S] at w as admittances() gives it, from one
  /// factorisation, solving and refining column t alone: the kept-pivot
  /// acceptance and the fresh fallback are decided on column t, so the value
  /// can differ from admittances()'s y[t] within the stated bound.
  /// Flags terminal t only and leaves the
  /// other columns as they were. Errors as admittances(); Error for t out of
  /// range.
  [[nodiscard]] std::complex<double> admittance(std::complex<double> w, std::size_t t,
                                                bool fresh_allowed);
  /// The columns admittances() and admittance() have solved (one per
  /// right-hand side per solve, refinement included), for the test that
  /// admittance() solves one column.
  [[nodiscard]] std::size_t terminal_columns_solved() const {
    return terminal_columns_solved_;
  }
  /// The admittances() and admittance()
  /// calls so far whose terminals' accepted solve was the positive-sequence
  /// network's (the lanes' included after a run_lanes()).
  [[nodiscard]] std::size_t positive_terminal_solves() const {
    return positive_terminal_solves_;
  }
  /// The positive-sequence transfer
  /// impedances of the last admittances() call into `z` (terminals^2
  /// entries), z[s * terminals + t] the Z_1 at terminal s of terminal t's
  /// unit injection; with `corrected`, of each accepted solve plus its last
  /// residual correction, whose difference from the plain reading
  /// estimates the entries' error. Does not allocate. Error when the last solve was an
  /// admittance() of one column, whose other columns are stale.
  void terminal_impedances(std::span<std::complex<double>> z, bool corrected);
  /// For each of ratio.size() sets of
  /// shunts (one admittance [S] per terminal, set after set in `shunts`),
  /// det(A_1(w) + S) / det A_1(w) into `ratio`, S the set's shunts on the
  /// terminals' diagonal entries of the positive-sequence matrix, from sparse
  /// factorisations on the kept pivots; into `error` the relative difference
  /// from the same ratio of the matrices scaled by kProbeScale, an estimate
  /// of the ratio's rounding error. False, with nothing written, where the
  /// route is not there: the Eigen backend (no determinant of its factors),
  /// no positive-sequence terminal system or no pivots kept on it yet, a
  /// loop matrix that is not block circulant at w, or a factorisation the
  /// kept pivots refuse; the caller then takes terminal_impedances(). Leaves
  /// the last admittances() call's solutions as they were. Does not allocate.
  [[nodiscard]] bool terminal_shunt_ratios(std::complex<double> w,
                                           std::span<const std::complex<double>> shunts,
                                           std::span<std::complex<double>> ratio,
                                           std::span<double> error);
  /// The scale of terminal_shunt_ratios()'s second evaluation. Not a
  /// power of two, so every entry and every operation of the factorisation
  /// rounds anew.
  static constexpr double kProbeScale = 3.0;
  /// The most shunt sets of one terminal_shunt_ratios() call.
  static constexpr std::size_t kMaxShuntSets = 4;

  /// det A(w) of the loop network's matrix at w = z^-1,
  /// refactorised on the pivots kept for
  /// the present topology and sequence network, or factorised afresh when
  /// there are none or they fail the multiplier test. Allocates;
  /// prepare only. SolverError when the matrix is singular at w; NetlistError on
  /// the Eigen backend.
  [[nodiscard]] ScaledComplex determinant(std::complex<double> w);

  /// The counted function F(w) = det A(w) (1 + w)^k_C prod_g (1 - d_g(w))^k_g+
  /// (1 + d_g(w))^k_g-, with each k the structural rank of its pole's
  /// residue: analytic for |z| >= 1/2 away
  /// from z = 1 and from the real poles of the series RL entries
  /// (real_poles()), its zeros the zeros of det A; times (1 + w)^-m_-1 once
  /// set_nyquist_order has set the order at z = -1. Allocates;
  /// prepare only.
  [[nodiscard]] ScaledComplex counted(std::complex<double> w);
  /// counted() times (1 - w)^-n_1, the order at z = 1 that
  /// set_unit_order set divided out: the function the finder's audit counts.
  [[nodiscard]] ScaledComplex counted_audit(std::complex<double> w);
  /// The order m_-1 of the counted function's zero at z = -1 (the
  /// trapezoid's alternation), divided out of counted() from now on: its
  /// factor (1 + w) is taken k_C - m_-1 times. 0 restores.
  void set_nyquist_order(int m) {
    nyquist_order_ = m;
  }
  /// The order n_1 of the counted function's zero at z = 1 (negative
  /// for the inductors' pole there), measured on a box about z = 1 and
  /// divided out of counted_audit() from now on: its factor (1 - w) is taken
  /// -n_1 times.
  void set_unit_order(int n) {
    unit_order_ = n;
  }
  /// x = A(w)^-1 b, from a fresh factorisation with iterative refinement to
  /// the backward error of the loop matrix.
  /// Both spans
  /// hold n entries. Allocates; prepare only. SolverError when singular or
  /// when refinement cannot reach the bound.
  void solve_at(std::complex<double> w, std::span<const std::complex<double>> b,
                std::span<std::complex<double>> x);
  /// The loop network's matrix A(w) into `dense` (n x n, column-major), for
  /// the tests that hold the determinant against a dense factorisation.
  void matrix_at(std::complex<double> w, std::span<std::complex<double>> dense);
  /// Whether every unknown is one of a phase triple (names ending in
  /// ".a", ".b", ".c" with one stem), the condition for the sequence
  /// networks.
  [[nodiscard]] bool has_phase_triples() const;
  /// Whether A(w) is block circulant at w bit for bit: every 3 x 3
  /// block between two triples is [[a, b, b], [b, a, b], [b, b, a]], in the
  /// values at w and in each of the coefficient arrays they are built from.
  /// Allocates nothing beyond the fill; prepare only.
  [[nodiscard]] bool circulant_at(std::complex<double> w);
  /// counted() and determinant() on the zero (0) or positive (1)
  /// sequence network, A_0 = a + 2b and A_1 = a - b per block, or on the
  /// full network (-1, the default). On a sequence network a point where
  /// A(w) is not block circulant is a SolverError.
  void set_sequence(int s);
  /// The sequence networks' pattern, slot maps and LU (opaque).
  struct Sequences;
  /// The matrix order n (unknowns).
  [[nodiscard]] std::size_t unknowns() const;
  /// The structural order of the alternation's zero
  /// at z = -1 for the present switch states: the components left at w = -1
  /// once every element that vanishes there (inductors, coupled windings,
  /// transformer series branches, machine stators) is removed, that reach no
  /// ground through a resistor, a capacitor, a conducting switch, an ideal
  /// source or an ideal winding. Each three-phase node counts once per phase.
  [[nodiscard]] int alternation_order() const;
  /// alternation_order with every open switch removed, the order
  /// the alternation reaches as the switches' leakage g_off tends to 0. Each
  /// component an open switch's g_off alone keeps from being free adds one
  /// real zero within about 4 g_off L / h of z = -1, so the box about z = -1
  /// counts between alternation_order() and this.
  [[nodiscard]] int alternation_order_without_open_switches() const;
  /// The real poles of the counted
  /// function of the present network (set_sequence): each transformer series
  /// branch's 1 / (r + (2 l / h) q) and each store's loop_poles, grouped by
  /// place, with a bound on their order in det A: the sum of the entries'
  /// residue ranks on the full and the zero-sequence network, half of it
  /// (rounded down) on the positive-sequence one. Allocates; prepare only.
  [[nodiscard]] std::vector<RealPole> real_poles() const;
  /// k_C, the capacitors' pole order bound at z = -1.
  [[nodiscard]] int capacitor_pole_order() const {
    return k_cap_;
  }

  /// Whether terminal t responded unbalanced at a point since the last
  /// clear_unbalanced() (the scalar loop does not hold it).
  [[nodiscard]] bool unbalanced(std::size_t t) const {
    return unbalanced_.at(t) != 0;
  }
  /// The largest |Z_2| / |Z_1| plus the solve's terminal error estimate
  /// that terminal t responded with since the last clear_unbalanced().
  [[nodiscard]] double unbalance(std::size_t t) const {
    return unbalance_.at(t);
  }
  void clear_unbalanced();
  /// The largest rounding level of
  /// terminal t's response per |Z_1| computed since the last
  /// clear_unbalanced(), 0 where none was needed (every response within
  /// kMaxUnbalance with its error estimate).
  [[nodiscard]] double rounding(std::size_t t) const {
    return rounding_.at(t);
  }
  /// The error estimate of terminal t's accepted solve at the last
  /// admittances() call, max(|Z_1(d)|, |Z_2(d)|) / |Z_1(x)| of the accepted
  /// iterate x and its own correction d. Above kMaxTerminalError only when
  /// the solve was accepted as the best iterate without a fresh
  /// factorisation left to try.
  [[nodiscard]] double terminal_error(std::size_t t) const {
    return terminal_error_.at(t);
  }
  /// The run's step [s].
  [[nodiscard]] double h_s() const;
  /// The lanes of a count run in parallel. Lane 0 is this network;
  /// lanes 1 .. lane_count() - 1 are copies on the same pattern with their
  /// own factors, solve buffers and readings, one per thread of the pool.
  /// run_lanes() gives every lane the kept pivots of this network first, so
  /// a solve on any lane is, bit for bit, the solve this network would make
  /// (a solve on kept pivots is a
  /// function of w and of the values the pivots were chosen on).
  [[nodiscard]] std::size_t lane_count() const {
    return lanes_.size() + 1;
  }
  [[nodiscard]] LoopNetwork& lane(std::size_t i);
  /// f(item, lane) for every item < count, one lane per thread, lane 0 the
  /// calling thread's. The lanes' kept pivots are synced to this network's
  /// before the run; their readings (unbalanced, unbalance, rounding: or,
  /// max, max) and counters are merged into this network's after it. Error
  /// without kept pivots (no solve on this network yet) or from a lane's
  /// thread. f must not throw: the pool has no way back for an exception.
  template <class F>
  void run_lanes(std::size_t count, F&& f) {
    begin_lanes();
    pool_.run(count, [&](std::size_t item) { f(item, util::WorkerPool::lane()); });
    end_lanes();
  }
  [[nodiscard]] std::size_t terminal_count() const {
    return terminals_.size();
  }
  /// Network factorisations so far (for the cost reports).
  [[nodiscard]] std::size_t factorisations() const {
    return factorisations_;
  }
  /// Determinant evaluations whose kept pivots failed the refactorisation or
  /// its multiplier test and were factorised afresh at the
  /// same point.
  [[nodiscard]] std::size_t pivot_fallbacks() const {
    return pivot_fallbacks_;
  }

 private:
  struct LineTerms {
    std::array<int, 4> slot;  // (a,a), (a,b), (b,a), (b,b)
    double g_s;
    int m0;
    double f;
  };
  struct SeriesTerms {
    std::array<int, 4> slot;  // (p1,p1), (p1,mid), (mid,p1), (mid,mid)
    double r_ohm;
    double lh_ohm;  // 2 l / h
  };
  struct SwitchTerms {
    std::array<int, 4> slot;
    double g_on_s;
    double g_off_s;
  };

  /// Lines with one delay operator (m0, f) share their poles; k_plus and
  /// k_minus are the residue ranks where d = +1 and d = -1.
  struct LineGroup {
    int m0;
    double f;
    int k_plus;
    int k_minus;
  };

  /// The system the terminals' columns
  /// are solved on, with its buffers: the three-phase loop matrix, or its
  /// positive-sequence network (one unknown per phase triple) where that
  /// matrix is block circulant.
  struct TerminalSystem {
    const CscPattern* p = nullptr;
    const std::vector<std::complex<double>>* values = nullptr;
    std::size_t n = 0;  // the unknowns; 0: the system is not there
    /// On the positive-sequence network each terminal's triple, its one
    /// row; empty on the three-phase matrix.
    std::vector<std::size_t> row;
    /// On the positive-sequence network each terminal's diagonal
    /// entry (its slot in the values), and one matrix's values with shunts;
    /// empty where a terminal has no diagonal entry.
    std::vector<std::size_t> diagonal;
    std::vector<std::complex<double>> shunted;
    // ||A||_inf of the values in the |re| + |im| modulus, set by set_norm():
    // the backward error's matrix norm, the same for every column solved at w.
    double a_norm = 0.0;
    int max_row_entries = 0;  // the most entries in a row of A
    // The terminals' unit injections, solutions and residual corrections,
    // in the layout of at(); the columns past the last terminal in the last
    // block are zero and stay so.
    std::vector<std::complex<double>> rhs, x, d;
    std::vector<std::complex<double>> work;        // one block's scratch per block
    std::vector<std::complex<double>> r;           // one column's residual
    std::vector<std::complex<double>> column;      // one gathered column
    std::vector<std::complex<double>> best_x;      // the best iterate of one terminal
    std::vector<std::complex<double>> best_d;      // that iterate's own correction
    std::vector<std::complex<double>> transposed;  // A^-T l for one functional
    std::vector<double> floor;  // |b| + |A| |x| of one solve; set_norm()'s row sums

    /// The buffers for `terminals` columns on `pattern` with values `vals`.
    void size(const CscPattern& pattern, const std::vector<std::complex<double>>& vals,
              std::size_t terminals);
    void set_norm();
    /// Where column t of a terminal matrix (x, d, rhs) holds its
    /// entry for unknown i. The columns come in blocks of kSolveBlock, each
    /// block the n x kSolveBlock row-major matrix one ComplexLu::solve_block()
    /// sweeps; a column's entries are kSolveBlock apart.
    [[nodiscard]] std::size_t at(std::size_t i, std::size_t t) const {
      return ((((t / kSolveBlock) * n) + i) * kSolveBlock) + (t % kSolveBlock);
    }
    /// Block b's rows of x, d, rhs or work: n x kSolveBlock entries.
    [[nodiscard]] std::span<std::complex<double>> block(std::vector<std::complex<double>>& v,
                                                        std::size_t b) const {
      return std::span<std::complex<double>>{v}.subspan(b * n * kSolveBlock, n * kSolveBlock);
    }
  };
  /// The values a factorisation's pivots were chosen on with their
  /// generation (0: none kept yet), and on a lane the generation its pivots
  /// match.
  struct KeptPivots {
    std::vector<std::complex<double>> values;
    std::uint64_t generation = 0;
    std::uint64_t synced = 0;
  };

  /// The constructor's parts: the resistors, inductors, capacitors and
  /// sources into fixed_, ind_ and cap_; the transformers' ideal rows and
  /// series terms; the coupled inductors; the lines' and switches' terms.
  void stamp_lumped();
  void stamp_transformers();
  void stamp_coupled_inductors();
  void collect_branch_terms();
  void fill_values(std::complex<double> w);
  void structural_orders();
  void note_shared_roots();
  /// The terminals' unit injections into s.rhs: the positive-sequence
  /// set a^-j on a terminal's phases, or 1 at its triple.
  void set_rhs(TerminalSystem& s) const;
  /// The positive-sequence terminal solves' system, factors and kept
  /// pivots, when every terminal is a phase triple.
  void size_positive_terminals(bool klu);
  /// Whether the terminals at the filled values_ solve on the
  /// positive-sequence network; its values and norm are set when so. Its
  /// pivots are chosen at the first such solve outside a run_lanes() with
  /// `fresh_allowed`.
  [[nodiscard]] bool positive_solve(bool fresh_allowed);
  /// Terminal t's (Z_1, Z_2) of the column v on s (entries
  /// v[i * stride]).
  [[nodiscard]] std::array<std::complex<double>, 2> terminal_parts(const TerminalSystem& s,
                                                                   const std::complex<double>* v,
                                                                   std::size_t stride,
                                                                   std::size_t t) const;
  [[nodiscard]] ScaledComplex sequence_determinant(std::complex<double> w);
  /// Factorises `values` on the kept pivots of `lu` unless `renew`
  /// is set or they fail, then afresh; false when singular.
  /// The free components at w = -1, an open switch joining its
  /// nodes through g_off only when `open_switches_join`.
  [[nodiscard]] int free_components_at_minus_one(bool open_switches_join) const;
  [[nodiscard]] bool factor_on_kept(ComplexLu& lu, const CscPattern& p,
                                    std::span<const std::complex<double>> values, bool& renew);
  /// How a terminal solve on one system ended: accepted, refused on
  /// the kept pivots with no fresh factorisation allowed, or refused on the
  /// fresh one too.
  enum class Solve : std::uint8_t { kAccepted, kKeptPivotsLost, kRefused };
  /// The refined solve on the system s: the kept pivots' solve of terminals first ..
  /// first + count - 1, then, when it is not accepted and `fresh_allowed`,
  /// the fresh factorisation's.
  [[nodiscard]] Solve solve_terminals_on(TerminalSystem& s, ComplexLu& kept_lu, ComplexLu& fresh_lu,
                                         KeptPivots& kept, std::size_t first, std::size_t count,
                                         bool fresh_allowed);
  /// Factorises at w on the kept pivots and solves terminals first ..
  /// first + count - 1, falling back to a fresh factorisation when one of
  /// them is not accepted (when `fresh_allowed`); SolverError otherwise.
  void solve_terminals_at(std::complex<double> w, std::size_t first, std::size_t count,
                          bool fresh_allowed);
  [[nodiscard]] bool solve_terminals(TerminalSystem& s, ComplexLu& lu, std::size_t first,
                                     std::size_t count, bool required);
  /// `lu`'s factors on `values`: afresh when `fresh` or when no pivots are
  /// kept yet (the values are kept for the lanes), else on the kept
  /// pivots. False when the factorisation was refused.
  [[nodiscard]] static bool factor_kept(ComplexLu& lu, KeptPivots& kept, const CscPattern& p,
                                        std::span<const std::complex<double>> values, bool fresh);
  /// The kept pivots on lu_ when their refactorisation keeps every
  /// multiplier within KLU's tolerance, else new pivots here.
  [[nodiscard]] bool factor_lu_on_kept();
  // `is_lane`: no lanes of its own, and its phase sequences serve the
  // terminals' solves alone.
  LoopNetwork(const Circuit& c, std::span<const std::unique_ptr<DeviceStore>> devices,
              std::vector<std::array<int, 3>> terminals, bool klu, std::size_t threads,
              bool is_lane);
  /// The lanes' switch states and kept pivots brought to this
  /// network's.
  void begin_lanes();
  /// The lanes' readings and counters merged into this network's and
  /// cleared.
  void end_lanes();
  /// Column t of s.x or s.d gathered and solved alone with `lu`'s factors.
  void solve_column(TerminalSystem& s, ComplexLu& lu, std::span<std::complex<double>> x,
                    std::size_t t);
  /// Block b's part of solve_terminals: x = A^-1 b, the residual
  /// into d, d = A^-1 d, each on the block's columns up to `last`.
  void solve_block_terminals(TerminalSystem& s, ComplexLu& lu, std::size_t b, std::size_t last);
  /// Terminal t's Y_1 from its solved column, its balance recorded.
  [[nodiscard]] std::complex<double> terminal_admittance(std::size_t t);
  /// Terminal t's refinement loop of solve_terminals; false when it
  /// cannot be accepted.
  [[nodiscard]] bool refine_terminal(TerminalSystem& s, ComplexLu& lu, std::size_t t,
                                     bool required);
  /// Terminal t's backward error; its residual into s.d's column t.
  double residual_into_correction(TerminalSystem& s, std::size_t t);
  /// The same for block b's columns up to `last`, one sweep of A: each
  /// backward error into backward_errors_ and each residual into s.d.
  void residual_block(TerminalSystem& s, std::size_t b, std::size_t last);
  /// The rounding level of terminal t's (Z_1, Z_2) per |Z_1| = z1
  /// that the residual correction cannot see, from the last solve.
  [[nodiscard]] double rounding_level(std::size_t t, double z1);
  /// The normwise backward error on s of the column x (entries
  /// x[i * x_stride]) against b (entries b[i * b_stride]); r = b - A x is
  /// left in s.r.
  [[nodiscard]] static double backward_error_of(TerminalSystem& s, const std::complex<double>* x,
                                                std::size_t x_stride, const std::complex<double>* b,
                                                std::size_t b_stride);

  const Circuit& c_;
  std::span<const std::unique_ptr<DeviceStore>> devices_;
  std::vector<std::array<int, 3>> terminals_;
  CscPattern p_;
  std::vector<double> fixed_, ind_, cap_;  // constant, (1+w)/(1-w), (1-w)/(1+w) parts
  std::vector<LineTerms> lines_;
  std::vector<SeriesTerms> series_;
  std::vector<SwitchTerms> switches_;
  std::vector<char> closed_;
  std::vector<LineGroup> line_groups_;
  int k_cap_ = 0;
  int nyquist_order_ = 0;    // the zero at z = -1 divided out of counted()
  int unit_order_ = 0;       // the zero at z = 1 divided out of counted_audit()
  std::string shared_root_;  // a line whose poles share a root with another group
  std::vector<std::complex<double>> values_;
  TerminalSystem full_;    // the terminals' solves on the three-phase matrix
  util::WorkerPool pool_;  // the lanes' threads
  std::unique_ptr<ComplexLu> lu_;
  std::unique_ptr<ComplexLu> fresh_lu_;  // admittances' fresh fallback
  // The lanes (none on a lane) and lu_'s kept pivots.
  std::vector<std::unique_ptr<LoopNetwork>> lanes_;
  KeptPivots kept_;
  bool is_lane_;
  bool lanes_running_ = false;  // inside run_lanes()
  // The sequence networks; null without phase triples.
  std::unique_ptr<Sequences> seq_;
  int sequence_ = -1;
  std::size_t factorisations_ = 0;
  std::size_t terminal_columns_solved_ = 0;
  std::size_t positive_terminal_solves_ = 0;  // solves on the positive-sequence network
  bool all_columns_ = true;              // the last solve was admittances(), every column current
  std::size_t pivot_fallbacks_ = 0;      // fresh factorisations after lost kept pivots
  bool renew_ = true;                    // the next full determinant factorises afresh
  double last_error_ = -1.0;             // the last refined solve's backward error, for the message
  double last_terminal_error_ = -1.0;    // the error estimate, for the message
  std::vector<double> terminal_error_;   // each terminal's last error estimate
  std::vector<double> backward_errors_;  // each terminal's backward error
  double best_error_ = -1.0;             // the best iterate's backward error
  std::vector<char> unbalanced_;         // per terminal, since clear_unbalanced()
  std::vector<double> unbalance_;        // per terminal, the largest delta
  std::vector<double> rounding_;         // per terminal, the largest rounding level
  TerminalSystem* solved_ = &full_;      // the system of the last admittances() call
  ComplexLu* solved_by_ = nullptr;       // its factors
  std::vector<StampSlot> stamp_slots_;   // the devices' slot map (LoopStamp)
  bool record_stamps_ = false;
};

}  // namespace dommel::emt::detail
