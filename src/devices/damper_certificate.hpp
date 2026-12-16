#pragma once

// The explicit damper's stability certificate:
// the count of unstable zeros of D(z) = Y_a Y_b - P_a Y_b - P_b Y_a on the
// contour |z| = 1 + epsilon, with the device's PLL angle path P in the
// loop, by an adaptive search over one table of network solves per
// topology. Allocation-free after construction when the loop network is
// (KLU).

#include "dommel/errors.hpp"

#include "emt/loop_network.hpp"

#include <array>
#include <atomic>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <span>
#include <string>
#include <vector>

namespace dommel::devices {

/// The chain's inputs as one vector (WeccChain::Inputs): Vt, v_d, v_q, P, Q,
/// the frequency, and the measured current's real and imaginary parts.
inline constexpr std::size_t kChainInputs = 8;
/// The most chain states a linearised chain keeps (the WECC chain has about
/// fifty doubles, of which the states its inputs reach and its command reads
/// are kept); a larger one is an Error where it is built.
inline constexpr std::size_t kMaxChainStates = 64;

/// One inverter unit's chain (REPC_A,
/// REEC, REGC_A and the voltage transducer) linearised at its rest at one
/// step, x_n = A x_{n-1} + B in_n, and the injected command of a solve, the
/// pre-step from the last state and the inputs extrapolated one step,
/// E_n = A_E x_{n-1} + B_E (2 in_{n-1} - in_{n-2}) (E = Ip - j Iq as the
/// rows Ip, Iq). States the inputs do not reach or the command does not read
/// are left out.
struct ChainLoop {
  std::size_t n = 0;            // states kept
  std::vector<double> a;        // n x n, row-major
  std::vector<double> b;        // n x kChainInputs
  std::vector<double> a_e;      // 2 x n
  std::vector<double> b_e;      // 2 x kChainInputs
  std::complex<double> e0_cmd;  // the chain's rest command Ip - j Iq [pu]
  std::complex<double> e0_inj;  // the injection's rest: the command and a cover's compensation
  double vt0_pu = 0.0;          // the unit's rest terminal voltage
  double ipk_a = 0.0;           // the unit's peak phase base current
  double vpk_v = 0.0;           // the unit's peak phase base voltage
  std::vector<std::complex<double>>
      modes;  // the unit's modes on a stiff bus, lambda
  // The flag the rest lies on the edge of: the chain has no
  // derivative there, so nothing else of the chain is set and no count may
  // use it; empty for a rest inside every limit and band.
  std::string rest_on_edge;
};

/// The rest operating point and constants of one inverter's PLL angle path.
struct PllLoop {
  double kp = 0.0;             // PLL proportional gain [pu]
  double ki = 0.0;             // PLL integral gain [pu/s]
  double wb_rad_s = 0.0;       // rated angular frequency
  double h_s = 0.0;            // the run's step
  double vt0_pu = 0.0;         // rest terminal voltage
  double ipk_a = 0.0;          // peak phase base current
  double vpk_v = 0.0;          // peak phase base voltage
  std::complex<double> e0_pu;  // the chain's rest command Ip - j Iq
  // On the passive cover, the compensation's admittance Y_c [pu of i_pk per
  // pu of v_pk] that follows the terminal;
  // zero off the cover and when the compensation is held.
  std::complex<double> comp_pu{};
  // The node's units' linearised chains, and which of them are in the loop
  // (bit i for chains[i]); none leaves the chain's paths out, as the loop did
  // before chains were added.
  std::span<const ChainLoop> chains{};
  std::uint64_t chains_in_loop = 0;
};

/// The chain's paths at the rest frame's delay w_s [S]: the injection
/// changes by alpha s_v^dq + beta conj s_v^dq. Summed over the node's units in
/// the loop; zero without chains. `work` holds kMaxChainStates x
/// (kMaxChainStates + kChainInputs) values; allocates nothing.
struct ChainTerms {
  std::complex<double> alpha;
  std::complex<double> beta;
};
[[nodiscard]] ChainTerms chain_terms_dq(const PllLoop& p, std::complex<double> w_s,
                                        std::span<std::complex<double>> work);

/// The modes of `c` on a stiff bus (the terminal voltage
/// held, the PLL at rest), from the chain, its pre-step and the injection's
/// measurement of its own command, as lambda of x_n = lambda x_{n-1}.
[[nodiscard]] std::vector<std::complex<double>> chain_stiff_bus_modes(const ChainLoop& c,
                                                                      double phi_b);

/// P_dq(w_s) [S], the PLL path at the rest frame's delay w_s.
[[nodiscard]] std::complex<double> pll_admittance_dq(const PllLoop& p, std::complex<double> w_s);

/// H_dq(w_s) [S]: the compensation's direct path, the injection's response to
/// the terminal's space vector in the rest frame.
[[nodiscard]] std::complex<double> cover_comp_direct_dq(const PllLoop& p, std::complex<double> w_s);

/// P_c(w_s) [S]: the compensation's path through the PLL, the coefficient of
/// (s_v - conj s_v) as P_dq's.
[[nodiscard]] std::complex<double> cover_comp_pll_dq(const PllLoop& p, std::complex<double> w_s);

/// P_c(s) [S]: P_dq's limit at h -> 0, i_pk E_0 G_c / (2 v_pk) with
/// G_c = A_c / (1 + v_t0 A_c) and A_c = w_b (K_p + K_i / s) / s.
[[nodiscard]] std::complex<double> pll_admittance_continuous(const PllLoop& p,
                                                             std::complex<double> s);

/// The poles omega_i of P_dq in w_s, the roots of
/// N(w) = c_3 w^3 + c_2 w^2 + c_1 w + c_0 (the denominator of the PLL path
/// once A's factor (3 - w) cancels the frame lead's pole), each polished by
/// Newton on N. A degree drop (c_3 = 0) gives two roots and the third entry
/// is not finite (infinity in both parts).
[[nodiscard]] std::array<std::complex<double>, 3> pll_denominator_roots(const PllLoop& p);

/// What ended the bisection of a cell that fails the cell rule.
enum class UnresolvedStop : std::uint8_t { kNone, kFloor, kStack, kRefinements };

/// One terminal's verdict.
struct CertificateVerdict {
  // U = N(D) + 2 p, the closed loop's
  // zeros outside the contour; the same with the terminal's own damper
  // removed (when unstable > 0).
  int unstable = 0;
  int unstable_without = 0;
  // The counts U rests on: N(D), the
  // winding count of the contour (zeros less poles of D); N(Y_1) of the
  // terminal's network admittance as solved; N(det A_1) = -N(G), the open
  // loop's zeros (every damper, no PLL); p = N(det A_1) - N(Y_1), the poles of
  // Y_1. poles_unresolved: a count behind p unresolved, its premise (a
  // balanced network) not met, or p < 0 or U < 0 (each counts zeros of a
  // function analytic outside the contour): the terminal fails as not proven.
  int d_count = 0;
  int y_count = 0;
  int open_zeros = 0;
  int short_poles = 0;
  bool poles_unresolved = false;
  // The parts of poles_unresolved that are not p < 0 or U < 0: the open
  // loop's count not proven (an unresolved count, N(G) > 0,
  // the two loads disagreeing, an unbalanced network or G's error above
  // kOpenError) and N(Y_1) unresolved.
  bool open_unproven = false;
  bool y_unresolved = false;
  bool unresolved = false;  // a floor cell failed the cell rule
  bool unbalanced = false;  // the terminal's network is not balanced
  // A chain in the loop rests on a limit or band edge: nothing
  // was counted and the loop is not certified.
  bool chain_on_edge = false;
  double min_mu = 0.0;       // least |D| / (|Y_a Y_b| + |P_a Y_b| + |P_b Y_a|) seen
  double worst_theta = 0.0;  // where min_mu was seen [rad per step]
  double unbalance = 0.0;    // the largest |Z_2| / |Z_1| the terminal responded with
  // The largest rounding level of the terminal's response per |Z_1| (0 where
  // every response met the balance test with its accuracy estimate); when it
  // is set, unbalance includes it.
  double rounding = 0.0;
  // The first unresolved cell: its start [rad per step], its width
  // [rad] and |D_b - D_a| / |D_a| there.
  double unresolved_theta = 0.0;
  double unresolved_width = 0.0;
  double unresolved_mu = 0.0;
  // How many terminals of the network responded unbalanced
  // and the first of them (its terminal index): on a balanced
  // terminal they are what leaves p unproven.
  std::size_t unbalanced_terminals = 0;
  std::size_t first_unbalanced = 0;
  // What stopped that cell's bisection: the floor cell kFloorCell, the
  // search stack's depth, or the refinement bound of one count; and whether
  // it was the count with the terminal's own damper removed.
  UnresolvedStop unresolved_stop = UnresolvedStop::kNone;
  bool unresolved_without = false;
  // The parts of open_unproven for the refusal's text: the
  // second passive split's N(det A_1) (open_zeros is the first's), the open
  // loop's count unresolved, some terminal's network unbalanced (G is det
  // A_1 only on a balanced network) and G's error estimate (refused above
  // kOpenError).
  int open_zeros_split = 0;
  bool open_unresolved = false;
  bool open_unbalanced = false;
  double open_error = 0.0;
  // For a cover with its compensation:
  // the count of the cover alone (the compensation held at its rest), its
  // cell rule's outcome and least mu, and the largest |D - D_0| / |D_0| over
  // that count's samples (D with the compensation following, D_0 held).
  int unstable_held = 0;
  bool held_unresolved = false;
  // Of the held count's unresolved floor cells, those where D_0 / Y_a meets
  // the cell rule (a pole of the terminal's own Y_1) and those
  // where it does not either.
  int held_pole_cells = 0;
  bool comp_unresolved = false;
  double held_min_mu = 0.0;
  double comp_change = 0.0;
  // U was counted with the cover's compensation following the
  // terminal (its own path in the loop); false for a held one or none.
  bool comp_follows = false;
  /// The closed loop with the damper has no zero outside the
  /// contour, U = 0, on resolved counts (unstable_without is reported, it
  /// does not pass a terminal).
  [[nodiscard]] bool passed() const {
    return unstable == 0 && !poles_unresolved && !unresolved && !unbalanced && !chain_on_edge;
  }
  /// The terminal fails only through zeros of the open loop
  /// it does not see (N(det A_1) > 0, N(Y_1) <= 0, and N(D) - 2 N(Y_1), its
  /// U were the open loop stable, is 0), on resolved counts.
  [[nodiscard]] bool fails_through_the_open_loop() const {
    return open_zeros > 0 && y_count <= 0 && d_count - (2 * y_count) == 0 && !poles_unresolved &&
           !unresolved && !unbalanced && !chain_on_edge;
  }
  /// The compensation moves no zero of the cover's scalar loop (Rouche's
  /// theorem on the sampled contour, the share kCompShare), that loop's count
  /// is resolved, and the terminal's unbalance is small enough for the scalar
  /// loop to hold it.
  [[nodiscard]] bool compensation_holds() const;
  /// For a SolverError: "U unstable modes, U' without the damper; U = N(D)
  /// + 2 p with N(D) ..., p = N(det A_1) - N(Y_1) = ..." followed by
  /// verdict_flags(), so a failure through p or an unproven count is named
  /// with its cause. Allocates; error paths only.
  [[nodiscard]] std::string counts_text() const;
};

/// The parts of a failed verdict besides its counts, for a refusal: each
/// flag that is set (unresolved, poles_unresolved with the cause of each
/// part, unbalanced) with the numbers it could not resolve, each part
/// starting "; ". Empty when none is set.
[[nodiscard]] std::string verdict_flags(const CertificateVerdict& v);

/// The window's gains,
/// certified jointly. `gains` holds each slot's window gain G_d(c(h / r)) on
/// entry and the certified gains on return. Each pass stamps every gain
/// (`stamp(gains)`, which also samples the network) and certifies every slot
/// with `active(i)` (`certify(i)` with its gain stamped); a slot that fails
/// goes to 0 when its N_0, the count without its own damper, is 0, and
/// `refuse(i, verdict)` ([[noreturn]], a SolverError) otherwise, or when it
/// fails at 0. The passes repeat until none changes a gain: each change sets
/// one more gain to 0, so at most gains.size() + 1 passes (bounded below).
/// Allocates nothing itself.
template <class Active, class Stamp, class Certify, class Refuse>
void certify_window_gains(std::span<double> gains, const Active& active, const Stamp& stamp,
                          const Certify& certify, const Refuse& refuse) {
  for (std::size_t pass = 0; pass <= gains.size(); ++pass) {
    stamp(std::span<const double>(gains));
    bool changed = false;
    for (std::size_t i = 0; i < gains.size(); ++i) {
      if (!active(i)) {
        continue;
      }
      const CertificateVerdict v = certify(i);
      if (v.passed()) {
        continue;
      }
      if (gains[i] == 0.0 || v.unstable_without != 0 || v.unresolved || v.unbalanced ||
          v.chain_on_edge || v.poles_unresolved) {
        refuse(i, v);
      }
      gains[i] = 0.0;
      changed = true;
    }
    if (!changed) {
      return;
    }
  }
  throw Error("window gains: more passes than terminals (an invariant)");
}

class DamperCertificate {
 public:
  /// The contour's epsilon.
  static constexpr double kEpsilon = 1e-7;
  /// The cell rule's eta and the floor cell.
  static constexpr double kEta = 0.5;
  static constexpr double kFloorCell = kEpsilon / 100.0;
  /// The sampled ratio |D - D_0| / |D_0| below which, under the search's linear
  /// model on each accepted cell, |D - D_0| < |D_0| on the whole contour:
  /// eta / (2 (2 - eta) (1 + eta)), 1/9 at eta = 1/2.
  static constexpr double kCompShare = kEta / (2.0 * (2.0 - kEta) * (1.0 + kEta));
  /// The largest relative error estimate of G the open loop's count accepts.
  /// An error e moves each sample's argument by at
  /// most asin(e), 0.10 rad, so an accepted cell's turn (at most
  /// asin(kEta), 0.52 rad, computed) stays below pi and the count is that
  /// of the exact G.
  static constexpr double kOpenError = 0.1;
  /// The passive loads k of the two splits, k g_t (1 - w) / 2
  /// at each terminal in place of its damper's y_e.
  static constexpr std::array<double, 2> kOpenLoads{16.0, 64.0};

  /// Grid and buffers for `net`'s terminals at rated angle per step
  /// phi_b = w_b h. Allocates; call at prepare().
  DamperCertificate(emt::detail::LoopNetwork& net, double phi_b);

  /// The table of Y_1 at every grid point of [0, pi] and at the mirrors
  /// that wrap past -pi, for the network's present topology, and
  /// the counts p rests on: every terminal's N(Y_1) and the open
  /// loop's N(G). `damper_g_s` (one entry per terminal, 0 where none) is the
  /// explicit damper's gain the network has stamped at each terminal, the
  /// coefficient of y_e in its admittance (a cover's Y_p stays in the
  /// passive part).
  void sample(bool fresh_allowed, std::span<const double> damper_g_s);

  /// Terminal t's verdict with the table of the last sample(), its PLL
  /// path `pll`, its stamped damper gain `own_g_s` and `extra_g_s` siemens
  /// added to it (a re-measured gain). When the loop has
  /// unstable zeros, they are counted again with the damper removed.
  /// `cover`: the terminal's own damper is the explicit damper with the
  /// passive cover, G (y_e + Y_p / G_d).
  /// A nonzero `pll.comp_pu` adds the cover's compensation to the loop;
  /// the count without the damper leaves it out too.
  [[nodiscard]] CertificateVerdict certify(std::size_t t, const PllLoop& pll, double own_g_s,
                                           double extra_g_s, bool cover, bool fresh_allowed);

 private:
  // Points are held in grid units u, theta = u Delta: the base grid is
  // u = k + 1/2, a bisection's midpoints are exact binary fractions, and
  // the mirror theta - 2 phi_b is u - M, so a network solve at |u| serves
  // every sample that needs it (Y_1(conj z) = conj Y_1(z)).
  struct Cell {
    double a, b;  // ends [grid units]
    std::complex<double> da, db;
    std::complex<double> qa{}, qb{};  // a Held count's D_0 / Y_a at the ends
    // A neighbour of the cell's width (its sibling, or for a base
    // cell either base neighbour) fails the cell rule, so the cell is
    // bisected even when its own ends meet it.
    bool beside_failure = false;
  };
  struct Eval {
    std::complex<double> d;
    double mu;
    std::complex<double> q{};  // a Held count's D_0 / Y_a
  };

  // One lane of a count: the network lane it solves on, its solve
  // buffers and search stack, and the error terms it accumulates, merged
  // into the certificate's by merge_lanes() (each a maximum, so the merge
  // does not depend on which lane saw which point).
  struct Lane {
    emt::detail::LoopNetwork* net = nullptr;
    std::vector<std::complex<double>> y;           // one solve's terminals
    std::vector<std::complex<double>> open_spill;  // a point the full table did not take
    std::vector<std::complex<double>> shunts;      // -Y_n of each split, per terminal
    // Z_T from the accepted solves and from the
    // corrected ones, and I - Y_n Z_T for each (load, pass), one matrix per
    // determinant.
    std::array<std::vector<std::complex<double>>, 2> zt;
    std::array<std::vector<std::complex<double>>, 2 * kOpenLoads.size()> lu;
    std::vector<std::complex<double>> chain_work;  // chain_terms_dq's workspace
    std::array<Cell, 64> stack{};
    double open_error = 0.0;   // into open_error_
    double open_sens = 0.0;    // into open_sens_
    double comp_change = 0.0;  // into comp_change_
  };

  [[nodiscard]] Eval d_at(double u, std::size_t t, const PllLoop& pll, double extra_g_s,
                          bool fresh_allowed, Lane& ln);
  [[nodiscard]] std::complex<double> own_shape(std::complex<double> w) const;
  [[nodiscard]] std::complex<double> y_at(std::size_t t, double u, bool fresh_allowed, Lane& ln);
  // G = det(I - Y_n Z_T) of each split at the point the lane's
  // network solved last (delay w), with its error estimate from the
  // corrected solves into the lane's open_error.
  [[nodiscard]] std::array<std::complex<double>, kOpenLoads.size()> open_loop_values(
      std::complex<double> w, Lane& ln);
  // The same G at delay w as the determinant ratio of the
  // positive-sequence network with and without Y_n, no solve needed, with
  // its error estimate into the lane's open_error; false where the network
  // has no such route at w (then open_loop_values() after a solve).
  [[nodiscard]] bool open_loop_ratios(std::complex<double> w, Lane& ln,
                                      std::array<std::complex<double>, kOpenLoads.size()>& g);
  // One G and its error estimate into the lane's open_error and open_sens.
  static void note_open(Lane& ln, std::complex<double> g, double error);
  [[nodiscard]] std::complex<double> open_at(double u, bool fresh_allowed, Lane& ln);
  // The open loop's point at folded key a off the grid: G of every split
  // (kOpenLoads.size() values).
  [[nodiscard]] const std::complex<double>* open_point(double a, bool fresh_allowed, Lane& ln);
  [[nodiscard]] std::complex<double> dense_determinant(std::span<std::complex<double>> a) const;
  // Row k of the base grid: each terminal's Y_1 into table_ and the open
  // loop's G of every split into open_table_.
  void base_row(std::size_t k, bool fresh_allowed, Lane& ln);
  void merge_lanes();
  void count_poles(bool fresh_allowed);
  [[nodiscard]] const std::complex<double>* cached(double key, bool fresh_allowed, Lane& ln);
  [[nodiscard]] double cell_turn(std::size_t t, Cell c, const PllLoop& pll, double extra_g_s,
                                 bool fresh_allowed, Lane& ln, CertificateVerdict& v);
  // The PLL's closed-loop poles of D (P_a's and P_b's) for the
  // count of D under way, and whether one of them sees the chord of the cell
  // [a, b] (grid units) under more than a right angle.
  void set_pll_poles(const PllLoop& pll);
  void set_chain_poles(const PllLoop& pll, std::complex<double> rot);
  [[nodiscard]] bool pll_pole_beside(double a, double b) const;
  void note(const Eval& e, double u, CertificateVerdict& v) const;
  [[nodiscard]] int count(std::size_t t, const PllLoop& pll, double extra_g_s, bool fresh_allowed,
                          CertificateVerdict& v);

  emt::detail::LoopNetwork& net_;
  double phi_b_;
  double delta_;   // grid cell [rad]
  double turn_u_;  // 2 pi in grid units
  double m_;       // grid cells per 2 phi_b
  long k_;         // grid points in [0, pi]
  std::size_t terms_;
  std::vector<std::complex<double>> table_;  // the base grid, k_ rows of terms_
  // One count's values on the full base grid (2 k_ points) and whether each
  // base cell meets the cell rule.
  std::vector<Eval> base_;
  std::vector<char> base_ok_;
  // Off-grid solves, open addressing on the folded key's bits, `stride`
  // values per slot; filled at most half full, after which a solve is not
  // stored; cleared by sample(). Read and filled from every lane at once:
  // a slot is claimed by one atomic exchange of its key and read
  // only once its values are published; a point two lanes reach together is
  // solved by both (the same bits either way) and stored by the first.
  struct SolveCache {
    std::vector<std::atomic<std::uint64_t>> keys;  // the key's bits; kEmptyKey when free
    std::vector<std::atomic<char>> ready;          // 1 once the slot's values are published
    std::vector<std::complex<double>> values;
    std::size_t stride = 0;
    unsigned shift = 0;  // 64 - log2(slots): the hash's top bits index the table
    std::atomic<std::size_t> used{0};
    SolveCache(std::size_t slots, std::size_t stride_values);
    void clear();
    [[nodiscard]] std::size_t home(std::uint64_t bits) const;
    // The values published for `key`, or nullptr.
    [[nodiscard]] const std::complex<double>* find(double key) const;
    // `v` stored under `key` and published: its address, or nullptr when the
    // table may take no more or another lane stored the point.
    [[nodiscard]] const std::complex<double>* store(double key,
                                                    std::span<const std::complex<double>> v);
  };
  SolveCache y_cache_;  // each terminal's Y_1
  // The open loop's points, G of every split.
  SolveCache open_cache_;
  bool cover_ = false;  // the terminal under test runs on the cover
  // The count's D holds the PllLoop's cover compensation (Follow), the
  // cover alone with the compensation held at its rest (Held), or none.
  enum class Comp : std::uint8_t { kNone, kFollow, kHeld };
  Comp comp_ = Comp::kNone;
  // count() reads D, the terminal's network Y_1, or the open loop's G.
  enum class Counted : std::uint8_t { kLoop, kAdmittance, kOpenLoop };
  Counted counted_ = Counted::kLoop;
  // Each terminal's N(Y_1) of the last sample() and its cell rule's
  // outcome; the open loop's N(det A_1) = -N(G) and whether it is proven
  // (resolved, a balanced network, N(G) <= 0, G's error estimate below
  // kOpenError); the stamped damper gains, G on the base grid, and the
  // terminal matrix with its dense factorisation's work space.
  std::vector<int> y_counts_;
  std::vector<char> y_unresolved_;
  int open_zeros_ = 0;
  int open_zeros_split_ = 0;  // the second split's
  std::size_t load_ = 0;      // the split open_at() reads
  bool open_unproven_ = false;
  bool open_unresolved_ = false;
  double open_error_ = 0.0;  // into OpenLoopCount::error
  double open_sens_ = 0.0;   // the largest |1 - G| / |G| of the last sample()
  // The terminals that responded unbalanced in the last
  // sample(), and the first of them.
  std::size_t unbalanced_terminals_ = 0;
  std::size_t first_unbalanced_ = 0;
  std::vector<double> g_s_;
  std::vector<std::complex<double>> open_table_;
  double comp_change_ = 0.0;  // the largest |D - D_0| / |D_0| of a Held count
  // The z-plane poles of P_a and P_b, and of the chain's paths,
  // kept out of every accepted cell of D's count; none while Y_1 or
  // G is counted.
  static constexpr std::size_t kMaxLoopPoles = 1024;
  std::array<std::complex<double>, kMaxLoopPoles> pll_poles_{};
  std::size_t pll_pole_count_ = 0;
  // One lane per lane of net_, lane 0 the calling thread's; and one
  // count's outcome per base cell (its turn, its verdict, the error that
  // stopped it), written on the lanes and folded in cell order.
  std::vector<Lane> lanes_;
  std::vector<double> cell_turn_;
  std::vector<CertificateVerdict> cell_verdict_;
  std::vector<std::exception_ptr> cell_error_;
};

/// The open loop's count
/// N(det A_1) = -N(G) from the two passive splits, and its premises.
struct OpenLoopCount {
  std::array<int, DamperCertificate::kOpenLoads.size()> n_g{};  // N(G) at each load
  bool unresolved = false;  // a cell of either count failed the cell rule
  bool unbalanced = false;  // a terminal responded unbalanced (G needs)
  double error = 0.0;       // G's largest relative error estimate
  /// Proven: both counts resolved, N(G) <= 0 (G = det A_P / det A_1 with
  /// A_P passive has no zero outside the contour), the two loads agree (a
  /// difference is a miss of one count), the network balanced and G's error
  /// within kOpenError. A count that is not proven fails every terminal.
  [[nodiscard]] bool proven() const;
};

/// What the count of a terminal on the
/// passive cover, taken on the loop that runs, says about that loop.
/// `compensation_follows`: that loop holds the cover's compensation following
/// the terminal, an active path.
enum class CoverVerdict : std::uint8_t {
  kProven,               // U = 0 on resolved counts: the covered loop is stable
  kUnstableAtRest,       // 0 < U <= U_0, resolved, no active path: the operating point's own
  kUnbalanced,           // the scalar loop does not hold the terminal
  kUnbalancedElsewhere,  // p unproven by another's unbalance, U <= U_0, held
  kNotProven,            // anything else: the cover's loop is not proven
};
[[nodiscard]] CoverVerdict cover_verdict(const CertificateVerdict& v, bool compensation_follows);

/// The cell rule |b - a| <= eta min(|a|, |b|) on a cell's end values.
[[nodiscard]] bool meets_cell_rule(std::complex<double> a, std::complex<double> b);

/// A floor cell of the Held count that failed the cell rule.
/// When D_0 / Y_a (`qa`, `qb` at its ends) meets the rule, the cell is a pole
/// of the terminal's own Y_1 and is counted in held_pole_cells; otherwise
/// Rouche's bound cannot be read there and comp_unresolved is set, so
/// compensation_holds() fails.
void note_held_floor_cell(std::complex<double> qa, std::complex<double> qb, CertificateVerdict& v);

/// One base cell's verdict `c` (a count on its lane, from min_mu =
/// infinity) folded into the count's verdict `v` as cell_turn() would have
/// written it: the least mu by strict comparison, the first unresolved cell,
/// the held floor cells' tally and the flags.
void fold_cell(const CertificateVerdict& c, CertificateVerdict& v);

}  // namespace dommel::devices
