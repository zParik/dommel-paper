#pragma once

// The ring an inverter's PLL path makes of a network mode, on the run's own
// discretised loop D_k(z) at the step in force:
// D_k at one certified terminal, the
// admissible sector about a cluster of its roots with separate radial and
// angular extents, the argument-principle counts that fix how many roots the
// sector holds, the assignment of those roots by deflated Newton in z, and
// the continuous limit s_inf of a ring on the plant without dampers.

#include "emt/device.hpp"
#include "emt/loop_network.hpp"
#include "emt/mode_count.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <functional>
#include <optional>
#include <span>
#include <vector>

namespace dommel::emt::detail {

/// Two roots are one when closer than this times |z|, a million times
/// Newton's tolerance.
inline constexpr double kDistinct = 1e-6;

/// Certified terminal `t` of the loop network, owned by `store` as its
/// terminal `local`.
struct PllTerminal {
  const LoopModel* store = nullptr;
  std::size_t local = 0;
  std::size_t t = 0;
};

/// The loop's terms at a point z: the delays at which Y_a and Y_b are read
/// and the PLL path's P_a and P_b.
struct LoopTerms {
  std::complex<double> w_a;
  std::complex<double> w_b;
  std::complex<double> p_a;
  std::complex<double> p_b;
};
using LoopForm = std::function<LoopTerms(std::complex<double>)>;

/// The run's discrete loop at terminal p, D_k at the store's step.
[[nodiscard]] LoopForm discrete_form(const PllTerminal& p);

/// The continuous loop D_c read at z = T^-1(s) of step h_s (Y_1 on
/// lumped elements is the continuous admittance there), its image at
/// s - 2 j w_b.
[[nodiscard]] LoopForm continuous_form(const PllTerminal& p, double h_s);

/// D = Y_a Y_b - P_a Y_b - P_b Y_a at z on `net`'s terminal t, Y_1 read on
/// column t alone.
[[nodiscard]] std::complex<double> loop_characteristic(LoopNetwork& net, const LoopForm& form,
                                                       std::size_t t, std::complex<double> z);

/// The sector about centre z0 with radial half extent dr and
/// angular half extent dth [rad].
struct LoopSector {
  std::complex<double> z0;
  double dr = 0.0;
  double dth = 0.0;
};

/// The annular sector of `q`.
[[nodiscard]] Sector sector_of(const LoopSector& q);

/// q lies in 1/2 < |z| < 1 + 2^-10, its angular width is below
/// pi, and it misses the box of half width 2^-13 about each of `excluded`.
[[nodiscard]] bool admissible(const LoopSector& q, std::span<const std::complex<double>> excluded);

/// The counts on one sector: the windings of g, of Y_a
/// and of Y_b, and the zeros of det A_g1 at Y_a's and at Y_b's delay (Y_1's
/// poles in Y_a and in Y_b; loop_mode takes out the zeros det A_g1 shares
/// with det A_1). Y_a Y_b holds m() zeros there and D holds
/// m() + w_g.
struct LoopCounts {
  int w_g = 0;
  int w_ya = 0;
  int w_yb = 0;
  int n_ga = 0;
  int n_gb = 0;
  std::size_t evaluations = 0;  // function calls over the five counts
  /// The sum in z of D's zeros in the sector.
  std::complex<double> zero_sum{};
  [[nodiscard]] int m() const {
    return w_ya + w_yb + n_ga + n_gb;
  }
};

/// The five counts of `form` on sector s.
[[nodiscard]] LoopCounts count_loop(LoopNetwork& net, const LoopForm& form, std::size_t t,
                                    const Sector& s);

/// One cluster's result.
struct LoopMode {
  std::vector<std::complex<double>> roots;      // the distinct roots of D_k in the sector, in z
  std::complex<double> root;                    // the one nearest z0's near local root
  std::array<std::complex<double>, 2> local{};  // the local quadratic's d_+ and d_-
  LoopSector sector;
  LoopCounts counts;
  int growths = 0;
  double rouche = 0.0;  // sampled max over the boundary of |P_a / Y_a + P_b / Y_b|
};

/// The roots of D_k about start z0, a zero of Y_1 at
/// the network's step. `starts` are every zero of Y_1 the sizing knows (the
/// mode table's zeros and their mirrors, in z); their images are formed
/// here. SolverError when the first sector is not admissible, when the
/// count still differs at the largest admissible sector, or when fewer
/// distinct roots than the count are reached.
[[nodiscard]] LoopMode loop_mode(LoopNetwork& net, const PllTerminal& p, std::complex<double> z0,
                                 std::span<const std::complex<double>> starts,
                                 std::span<std::complex<double>> y);

/// The first sector loop_mode() counts on about start z0, the
/// members taken; no count is made.
[[nodiscard]] LoopSector loop_sector(LoopNetwork& net, const PllTerminal& p,
                                     std::complex<double> z0,
                                     std::span<const std::complex<double>> starts,
                                     std::span<std::complex<double>> y);

/// Whether Y_1 sees start i of `starts`: Y_1 winds about it on the start's own
/// sector, of half extents kDistinct |z| or a quarter of its gap to the
/// nearest other start if that is smaller (a pole of Y_1 in a wider sector
/// hid the start; one this close is a cancellation).
/// SolverError when two starts coincide.
[[nodiscard]] bool seen_by_y1(LoopNetwork& net, const PllTerminal& p,
                              std::span<const std::complex<double>> starts, std::size_t i);

/// What a start's visibility holds. Any value but
/// kUnseen counts as seen; kUntested marks a start no sector has asked about.
inline constexpr char kUnseen = 0;
inline constexpr char kSeen = 1;
inline constexpr char kUntested = 2;

/// Whether Y_1 sees each start whose point or image lies in one of
/// `sectors` (seen_by_y1); a start neither of whose points lies in any sector
/// keeps its value in `known`, and so does every start `known` has already
/// decided (a mode is seen or not whatever the step, so the
/// answer at h holds at h / r). A mode the terminal does not see (a
/// zero-sequence mode, or one it does not see in the positive sequence)
/// is no start of D_k's roots and labels none. The image
/// counts as points_in reads it.
[[nodiscard]] std::vector<char> visible_starts(LoopNetwork& net, const PllTerminal& p,
                                               std::span<const std::complex<double>> starts,
                                               std::span<const LoopSector> sectors,
                                               std::span<const char> known);

/// The member points of the cluster on sector q, 2 j for start j
/// and 2 j + 1 for its image, of the starts `visible` marks that lie in q:
/// one per zero of Y_a Y_b there, so as many as the cluster's `roots`;
/// SolverError otherwise.
[[nodiscard]] std::vector<std::size_t> points_in(const PllTerminal& p, const LoopSector& q,
                                                 std::span<const std::complex<double>> starts,
                                                 std::span<const char> visible, std::size_t roots);

/// The roots of D_k about a set of member points.
struct MemberRoots {
  std::vector<std::complex<double>> roots;
  std::vector<std::size_t> points;
};

/// The cluster about z0 and, for each of `points` (member points
/// of the same cluster at another step) that no cluster so far holds, the
/// cluster about that point's start, each passing points_in's member check
/// on `net` with the visibility `known` decided at h (visible_starts); their
/// roots and member points, each once. The clusters are formed on `starts`;
/// the member points are read at `at`, the same starts with the entry's own
/// start at its zero of det A_1 (level_rings), as the labels are.
[[nodiscard]] MemberRoots member_roots(LoopNetwork& net, const PllTerminal& p,
                                       std::complex<double> z0,
                                       std::span<const std::complex<double>> starts,
                                       std::span<const std::complex<double>> at,
                                       std::span<const char> known,
                                       std::span<const std::size_t> points,
                                       std::span<std::complex<double>> y);

/// The zeros of det A_1 on q as `net` stamps it now: the zeros of
/// Y_1 there with any mode the terminal does not see. With the terminal's own
/// damper gain at 0 a zero its damper makes is gone.
[[nodiscard]] int positive_zeros(LoopNetwork& net, const LoopSector& q);

/// The zero of det A_1, the positive-sequence network's determinant (the full
/// network's without the sequence split), reached by Newton from z0, bounded
/// as the Newton of the cluster region. Newton runs on
/// det A_1, not on Y_1, because a pole of Y_1 (a short-circuit mode) beside the
/// zero throws Newton on Y_1 off. SolverError when it does not converge.
[[nodiscard]] std::complex<double> positive_zero(LoopNetwork& net, std::complex<double> z0);

/// The starts at the step `net` stamps, from their places
/// `predicted` there (T^-1 at that step of the mode table's s): each moved to
/// the zero of det A_1 that Newton reaches from it when that zero lies within
/// a quarter of the start's gap (to the other predicted starts and to
/// z = +-1), else kept (det A_1, and so Y_1, has no zero that close: a
/// zero-sequence mode). Under the exact prewarp the prediction is off by
/// about (w0 h)^2 (1 - 1 / r^2) / 12 |log z|, above kDistinct |z|.
/// SolverError when two predicted starts coincide.
[[nodiscard]] std::vector<std::complex<double>> level_starts(
    LoopNetwork& net, std::span<const std::complex<double>> predicted);

/// The root of D_k at terminal p reached by Newton from z0;
/// SolverError when it does not converge.
[[nodiscard]] std::complex<double> loop_root(LoopNetwork& net, const PllTerminal& p,
                                             std::complex<double> z0);

/// The root of D_k at terminal p, as `net` stamps it now, reached by
/// Newton from z_from and accepted as the one zero of D_k on the admissible
/// sector about it whose extents are twice the distance to z_from (floored at
/// kDistinct |z|); no value when Newton does not converge, the sector is not
/// admissible or its count is not one. One certified step of a continuation.
[[nodiscard]] std::optional<std::complex<double>> continued_root(LoopNetwork& net,
                                                                 const PllTerminal& p,
                                                                 std::complex<double> z_from);

/// Sets every damper gain of the loop to `scale` times its value in force.
using GainScale = std::function<void(double)>;

/// Root z of D_k continued in certified steps (continued_root)
/// while `set_scale` takes the damper gains from 1 to 0 times their values;
/// a step that is not certified is halved. Leaves the scale at 0.
/// SolverError when the step falls below 2^-20 or 256 steps do not reach 0.
[[nodiscard]] std::complex<double> damper_free_root(LoopNetwork& net, const PllTerminal& p,
                                                    std::complex<double> z,
                                                    const GainScale& set_scale);

/// s_inf, the root [1/s] of the
/// plant's continuous characteristic reached by Newton from s_start, `net`
/// stamping no damper of any terminal. Accepted only as the one zero of
/// D_c on the sector about T^-1(s_inf) whose extents are twice the distance
/// to T^-1(s_start) (counted as count_loop); SolverError otherwise.
[[nodiscard]] std::complex<double> plant_limit(LoopNetwork& net, const PllTerminal& p,
                                               std::complex<double> s_start);

}  // namespace dommel::emt::detail
