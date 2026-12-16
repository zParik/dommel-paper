#include "emt/mode_finder.hpp"

#include "dommel/errors.hpp"

#include "util/elementary.hpp"
#include "util/finite_checks.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <string>
#include <tuple>
#include <utility>

namespace dommel::emt::detail {

using cd = std::complex<double>;

namespace {

/// The region's outer radius, the certificate's contour 1 + epsilon.
constexpr double kROut = 1.0 + 1e-7;
/// The inner radius: a mode with |z| < 1/2 halves every step and carries
/// no ring.
constexpr double kRIn = 0.5;
/// Half the certificate's largest grid cell (pi/64): the upper sectors
/// stop this short of z = -1 and the Nyquist sector spans it on both sides.
constexpr double kNyquistMargin = std::numbers::pi / 128.0;
/// Where a cut falls along its side, first choice first: off the middle, so
/// that the Nyquist sector's first cut misses the real axis and no cut
/// passes the centre where Newton started; the others when a cut
/// disagrees with its parent's count. Binary fractions.
constexpr std::array<double, 3> kCutFractions = {7.0 / 16.0, 5.0 / 16.0, 9.0 / 16.0};
/// Newton iterations of a mode tracked to another step from its bilinear
/// image, which starts within the delay operator's second-order error.
constexpr int kTrackIterations = 12;
/// Newton's convergence: a step below this fraction of |z|.
constexpr double kNewtonTol = 1e-10;
/// The difference step of the derivative, as a fraction of the piece's
/// smaller width (exact for a linear F).
constexpr double kDiffFraction = 1e-6;
/// An iterate this far from the origin (twice the region's radius) has
/// left for another zero or none: the piece is cut again.
constexpr double kFarAway = 2.0;
/// Bisections of a piece that still holds two or more zeros: enough to take a
/// sector (width below 1) down to kClusterWidth on both sides, 2 x 27 cuts.
constexpr int kMaxSplitDepth = 64;
/// A piece with m >= 2 zeros narrower than this fraction of |z| is one
/// cluster of multiplicity m, located at its centre: a balanced
/// network's double zeros, split by rounding near 1e-8, are such clusters.
constexpr double kClusterWidth = 1e-7;
/// The half width, as a fraction of |z|, of the sector that verifies an
/// m-fold root of Newton by its own count.
constexpr double kVerifyWidth = 1e-6;
/// Bisections of an angle to the last bit.
constexpr int kAngleBisections = 64;
/// The resolutions a disagreeing cut is counted at, each with four
/// times the last one's initial cells per edge (4 to 256 by default).
constexpr int kResolutions = 4;
/// Pieces one search may hold at once (a bound on the loop).
constexpr std::size_t kMaxPieces = std::size_t{1} << 16U;
/// The audit counts every region sector at this many times the
/// initial cells per edge before the modes are returned; a sector it
/// disagrees with is searched again at that resolution and audited at
/// kConfirmFactor times it once more.
constexpr std::size_t kAuditFactor = 16;
constexpr std::size_t kConfirmFactor = 4;
/// The audit's outer arc, 2^-10 beyond the unit circle, so that a zero
/// on or near the search's outer arc 1 + 1e-7 lies a thousandth inside it,
/// resolved by the audit's cells; a growing mode between the two arcs is
/// a difference the audit reports.
constexpr double kAuditROut = 1.0 + (1.0 / 1024.0);
/// Where the audit partition may cut each search sector, first choice
/// first: binary fractions off the middle, the first at which the found
/// zeros cannot make an audit cell misread.
constexpr std::array<double, 5> kAuditCuts = {7.0 / 16.0, 5.0 / 16.0, 9.0 / 16.0, 3.0 / 8.0,
                                              5.0 / 8.0};

struct Piece {
  Sector s;
  int count;
  int split_depth;     // bisections so far
  int depth;           // bisections below the first count-1 piece
  std::size_t spe;     // initial cells per edge of this piece's counts
  std::size_t sector;  // the region sector it lies in, for the audit
  cd start;            // Newton's start: the mean of its zeros by the moment
};

/// An audit ray at theta_rad from r_lo to kAuditROut, its initial
/// cells (spe on the edge of either audit sector) and their length,
/// the longest cell the count accepts on it.
struct AuditRay {
  double theta_rad;
  double r_lo;
  std::size_t spe;
  double cell;
};

/// The bound on an audit ray's accepted cells, at the
/// window and on the side where it is largest, and its parts there.
struct RayBound {
  double worst = 0.0;  // that side's sum [rad]
  double at_r = 0.0;   // the window's inner end, |z|
  /// found zeros, their mirrors, the zeros outside the region, the real
  /// poles, the box's dipoles, the order at z = 1 [rad]
  std::array<double, 6> parts{};
};

/// The bound on the turn that the zeros on one side of an audit ray
/// may give one of its accepted cells, counting the found zeros, their
/// mirrors and the zeros counted outside the region. A misread needs a turn
/// of 2 pi - pi/6 (the cell rule accepts |arg q| <= pi/6); the last pi/6 is
/// left for what the bound does not count: the zeros inside |z| = 1/2, a
/// conjecture with its measured envelope, and the samples' error.
constexpr double kAuditTurnBudget = 5.0 * std::numbers::pi / 3.0;

/// A piece of the annulus outside the region and its mirror, with
/// a bound on its zeros: the winding the audit counted there plus the order
/// of the real poles inside it.
struct RestPiece {
  Sector s;
  int zeros;
};

/// A bound not yet taken, larger than any.
constexpr double kNoBound = std::numeric_limits<double>::infinity();

/// Angle a - b brought into (-pi, pi].
double wrapped(double a, double b) {
  double d = a - b;
  for (int i = 0; i < 2 && d <= -std::numbers::pi; ++i) {
    d += 2.0 * std::numbers::pi;
  }
  for (int i = 0; i < 2 && d > std::numbers::pi; ++i) {
    d -= 2.0 * std::numbers::pi;
  }
  return d;
}

/// z against the segment {rho u : r_lo <= rho <= r_hi}, |u| = 1: its distance
/// from the segment and its signed offset across the line (> 0 on the side
/// of increasing angle).
struct RayOffset {
  double distance;
  double across;
};

RayOffset ray_offset(cd z, cd u, double r_lo, double r_hi) {
  const double along = (z.real() * u.real()) + (z.imag() * u.imag());
  const double across = (z.imag() * u.real()) - (z.real() * u.imag());
  double past = 0.0;
  if (along < r_lo) {
    past = r_lo - along;
  } else if (along > r_hi) {
    past = along - r_hi;
  }
  return {.distance = std::sqrt((past * past) + (across * across)), .across = across};
}

/// The distance between the radial segments [a, b] e^{j th} and
/// [ra, rb] e^{j phi} at different angles: they meet nowhere, so the least
/// distance is from an end of one to the other.
double segments_apart(double th, double a, double b, double phi, double ra, double rb) {
  const cd u = util::polar(1.0, th);
  const cd v = util::polar(1.0, phi);
  return std::min({ray_offset(a * u, v, ra, rb).distance, ray_offset(b * u, v, ra, rb).distance,
                   ray_offset(ra * v, u, a, b).distance, ray_offset(rb * v, u, a, b).distance});
}

/// A lower bound on the distance from the segment [a, b] e^{j th}
/// to the annular sector p: for each modulus the nearest point of p lies on
/// its edge at the angle nearer th, so the distance is to that edge; 0 when
/// th lies inside p's angles.
double piece_distance(const Sector& p, double th, double a, double b) {
  const double to_a = wrapped(p.theta_a_rad, th);
  const double to_b = wrapped(p.theta_b_rad, th);
  if (to_a <= 0.0 && to_b >= 0.0) {
    return 0.0;
  }
  const double phi = std::abs(to_a) < std::abs(to_b) ? p.theta_a_rad : p.theta_b_rad;
  return segments_apart(th, a, b, phi, p.r_in, p.r_out);
}

/// -1 when every point of p lies on the side of decreasing angle of
/// the line through the ray at th, +1 when every point lies on the other
/// side, 0 when p reaches both.
int piece_side(const Sector& p, double th) {
  const double d = wrapped(p.theta_a_rad, th);
  const double w = p.theta_b_rad - p.theta_a_rad;
  if (d > -std::numbers::pi && d + w < 0.0) {
    return -1;
  }
  if (d > 0.0 && d + w < std::numbers::pi) {
    return 1;
  }
  return 0;
}

/// The turn one zero at distance d from a segment of length l gives
/// it, at most the angle the segment subtends there.
double subtended(double l, double d) {
  return d * std::numbers::pi > l ? l / d : std::numbers::pi;
}

std::string where(const Sector& s) {
  return std::format("sector [{:.9g}, {:.9g}] rad, |z| in [{:.9g}, {:.9g}]", s.theta_a_rad,
                     s.theta_b_rad, s.r_in, s.r_out);
}

cd centre(const Sector& s) {
  const double r = 0.5 * (s.r_in + s.r_out);
  const double th = 0.5 * (s.theta_a_rad + s.theta_b_rad);
  return {r * util::cosine(th), r * util::sine(th)};
}

/// The forward-difference Newton from z with difference step
/// `delta`; true with z the root when a step falls below kNewtonTol |z|
/// within the iterations.
bool newton_from(const AnalyticFn& f, double delta, int iterations, int m, cd& z) {
  for (int i = 0; i < iterations; ++i) {
    const ScaledComplex f0 = f(z);
    if (is_zero(f0)) {
      return true;
    }
    const cd q = ratio(f(z + delta), f0) - 1.0;
    if (q == cd{}) {
      return false;
    }
    // An m-fold zero takes m times the step.
    const cd dz = util::divide(cd{-delta * static_cast<double>(m), 0.0}, q);
    z += dz;
    if (util::norm2(z) > kFarAway * kFarAway) {
      return false;  // diverging
    }
    if (util::norm2(dz) <= kNewtonTol * kNewtonTol * util::norm2(z)) {
      return true;
    }
  }
  return false;
}

/// Newton on f from the piece's centre with a forward-difference
/// derivative; true with z set when it converges inside the piece.
bool newton(const AnalyticFn& f, const Piece& p, int iterations, cd& z) {
  const double rad_width = p.s.r_out - p.s.r_in;
  const double arc_width = p.s.r_in * (p.s.theta_b_rad - p.s.theta_a_rad);
  // The contour moment's mean of the piece's zeros, when it lies in
  // the piece; the centre otherwise. An iterate may leave the piece; the
  // converged root may not.
  z = inside(p.s, p.start) ? p.start : centre(p.s);
  return newton_from(f, kDiffFraction * (rad_width < arc_width ? rad_width : arc_width), iterations,
                     p.count, z) &&
         inside(p.s, z);
}

/// The larger of a piece's radial width and its arc at r_out.
double width(const Sector& s) {
  const double rad = s.r_out - s.r_in;
  const double arc = s.r_out * (s.theta_b_rad - s.theta_a_rad);
  return rad > arc ? rad : arc;
}

/// The angle of z, which lies in s, by bisection on the cross product with
/// each mid ray (no arctangent).
double angle_in(const Sector& s, cd z) {
  double lo = s.theta_a_rad;
  double hi = s.theta_b_rad;
  for (int i = 0; i < kAngleBisections; ++i) {
    const double mid = 0.5 * (lo + hi);
    if ((util::cosine(mid) * z.imag()) - (util::sine(mid) * z.real()) >= 0.0) {
      lo = mid;
    } else {
      hi = mid;
    }
  }
  return 0.5 * (lo + hi);
}

/// p cut in two across its longer side (the arc at r_in against the radial
/// width), so pieces shrink towards squares and the centre nears the root.
std::pair<Sector, Sector> halves(const Piece& p, double fraction) {
  Sector a = p.s;
  Sector b = p.s;
  if (p.s.r_in * (p.s.theta_b_rad - p.s.theta_a_rad) >= p.s.r_out - p.s.r_in) {
    a.theta_b_rad = b.theta_a_rad =
        p.s.theta_a_rad + (fraction * (p.s.theta_b_rad - p.s.theta_a_rad));
  } else {
    a.r_out = b.r_in = p.s.r_in + (fraction * (p.s.r_out - p.s.r_in));
  }
  return {a, b};
}

class Finder {
 public:
  Finder(const AnalyticFn& f, const AnalyticFn& f_audit, double h_s, const FinderLimits& lim)
      : f_(f), fa_(f_audit), h_s_(h_s), lim_(lim) {}

  void sector(const Sector& s) {
    sectors_.push_back(s);
    counted_in_.push_back(0);
    found_in_.push_back(0);
    search(sectors_.size() - 1, lim_.samples_per_edge, count_zeros(f_, s, lim_.samples_per_edge));
  }

  void run() {
    while (!work_.empty()) {  // bounded: kMaxPieces, kMaxSplitDepth, max_depth
      Piece p = work_.back();
      work_.pop_back();
      cd z;
      const bool converged = newton(f_, p, lim_.newton_iterations, z);
      if (converged && p.count == 1) {
        add(z, 1, p.sector);
        continue;
      }
      if (converged && p.count > 1 && holds_all(p, z)) {
        add(z, p.count, p.sector);
        continue;
      }
      if (p.count > 1 && width(p.s) <= kClusterWidth * p.s.r_out) {
        add(centre(p.s), p.count, p.sector);  // one cluster of multiplicity m
        ++stats_.clusters;
        continue;
      }
      if (p.count == 1) {
        ++stats_.newton_failures;
        if (p.depth >= lim_.max_depth) {
          throw SolverError(std::format(
              "refine sizing: {}: Newton did not converge inside its count-1 piece after {} "
              "subdivisions",
              where(p.s), lim_.max_depth));
        }
      }
      split(p);
    }
  }

  /// The region counted again on a second partition, its rays moved
  /// off the search's and its outer arc out to kAuditROut, at kAuditFactor
  /// times the initial cells, against the zeros found inside each of its
  /// sectors. On a difference the search's sectors it overlaps are searched
  /// again at that resolution out to its outer arc, and the audit sector is
  /// counted once more at kConfirmFactor times it; a difference that
  /// remains is a SolverError. Each audit ray lies where no cell can misread,
  /// checked again after a repair.
  void audit() {
    const std::size_t audit_spe = lim_.samples_per_edge * kAuditFactor;
    count_rest(audit_spe);
    const std::vector<AuditRay> rays = audit_rays(audit_spe);
    const std::vector<Sector> shifted = audit_partition(rays);
    std::vector<char> on_f_of(shifted.size(), 0);  // per audit sector
    stats_.audit_sectors += shifted.size();
    for (std::size_t j = 0; j < shifted.size(); ++j) {  // bounded: the partition
      on_f_of[j] = note_on_f(rays, j) ? 1 : 0;
      if (audited(shifted[j], edge_cells(rays, j, audit_spe), on_f_of[j] != 0) !=
          found_inside(shifted[j])) {
        repair(j, audit_spe, rays, shifted[j], on_f_of);
      }
    }
  }

  /// counted_on_f for audit sector j, recorded in the stats (sector 0 on
  /// its own).
  bool note_on_f(const std::vector<AuditRay>& rays, std::size_t j) {
    const bool on_f = counted_on_f(rays, j);
    stats_.audit_on_f += on_f ? 1U : 0U;
    stats_.audit_sector0_on_f += (on_f && j == 0) ? 1U : 0U;
    return on_f;
  }

  /// Audit sector j differs. The region sectors it overlaps, j - 1
  /// and j (only 0 for j = 0), are searched again once at its resolution out
  /// to its outer arc, its rays are checked with the repair's zeros, and it
  /// is counted once more at kConfirmFactor times; a difference that remains
  /// is a SolverError.
  void repair(std::size_t j, std::size_t spe, const std::vector<AuditRay>& rays, const Sector& s,
              const std::vector<char>& on_f_of) {
    ++stats_.audit_repairs;
    for (std::size_t i = j == 0 ? 0 : j - 1; i <= j; ++i) {
      drop_sector(i);
      sectors_[i].r_out = kAuditROut;
      search(i, spe, count_zeros(f_, sectors_[i], spe));
      run();
    }
    recheck_rays(j, rays, s, on_f_of);
    const std::size_t finer_spe = spe * kConfirmFactor;
    const int finer = audited(s, edge_cells(rays, j, finer_spe), on_f_of[j] != 0);
    if (finer != found_inside(s)) {
      throw SolverError(std::format(
          "refine sizing: {}: the audit counts {} zeros at {} cells per edge, the search found "
          "{}",
          where(s), finer, finer_spe, found_inside(s)));
    }
  }

  /// Audit sector j is bounded by rays j - 1 and j (the region's own low and
  /// high rays at either end). Ray k bounds sectors k and k + 1, and the pole
  /// is charged on it when either was counted on F (sector
  /// j - 1's reading of ray j - 1 on F is certified again with the repair's
  /// zeros; sector j + 1 is read later, with them).
  void recheck_rays(std::size_t j, const std::vector<AuditRay>& rays, const Sector& s,
                    const std::vector<char>& on_f_of) const {
    for (std::size_t k = j == 0 ? 0 : j - 1; k < std::min(j + 1, rays.size()); ++k) {
      const bool charged = on_f_of[k] != 0 || on_f_of[k + 1] != 0;
      if (!clear_of_found(rays[k], 0) || (charged && !clear_of_found(rays[k], lim_.unit_order))) {
        throw SolverError(std::format(
            "refine sizing: {}: with the zeros the audit's repair found, its ray at {:.9g} rad "
            "may misread a cell of {:.3g}",
            where(s), rays[k].theta_rad, rays[k].cell));
      }
    }
  }

  [[nodiscard]] const FinderStats& stats() const {
    return stats_;
  }

  std::vector<Mode> modes() {
    int counted_total = 0;
    int found = 0;
    for (std::size_t i = 0; i < sectors_.size(); ++i) {
      counted_total += counted_in_[i];
      found += found_in_[i];
    }
    if (found != counted_total) {
      throw SolverError(
          std::format("refine sizing: argument count {}, found {} zeros with multiplicity",
                      counted_total, found));
    }
    std::vector<Mode> out;
    for (const auto& [m, sector] : modes_) {
      // The audit's repair searches out to kAuditROut, so it can find
      // a zero outside the region's own arc: a mode that grows.
      if (util::norm2(m.z) > kROut * kROut) {
        throw SolverError(std::format(
            "refine sizing: a growing mode at |z| {:.9f} ({:.6g} Hz, sigma {:.6g} 1/s), outside "
            "|z| = 1 + 1e-7: the network is unstable at rest, which the certificate reports"
            "; a refinement policy needs a stable network",
            util::magnitude(m.z), m.f_hz, m.sigma_1_s));
      }
      out.push_back(m);
    }
    return out;
  }

 private:
  /// Starts sector i's search from its count c at spe cells per edge.
  void search(std::size_t i, std::size_t spe, const SectorCount& c) {
    if (c.zeros < 0) {
      throw SolverError(std::format("refine sizing: {}: a negative winding {} (a pole inside)",
                                    where(sectors_[i]), c.zeros));
    }
    counted_in_[i] = c.zeros;
    if (c.zeros > 0) {
      push({.s = sectors_[i],
            .count = c.zeros,
            .split_depth = 0,
            .depth = 0,
            .spe = spe,
            .sector = i,
            .start = zero_mean(c)});
    }
  }

  /// One audit ray inside each search sector but the last, at the
  /// first of kAuditCuts where no cell can misread; a SolverError
  /// naming the sector when none is. Rays inside sectors 0 to S - 2 put every
  /// interior search ray inside an audit sector; the last sector, the Nyquist
  /// sector of search_region, is pi/64 wide, and its stiff real zeros lie
  /// within an audit cell of every fraction.
  [[nodiscard]] std::vector<AuditRay> audit_rays(std::size_t spe) {
    std::vector<AuditRay> out;
    for (std::size_t i = 0; i + 1 < sectors_.size(); ++i) {
      out.push_back(audit_ray(i, spe));
    }
    return out;
  }

  /// The ray inside search sector i. Every cut is tried at the
  /// audit's cells, then with the ray's cells 2, 4, ... up to max_ray_factor
  /// times finer, which shortens every accepted cell on it and so every term
  /// of the bound but the saturated ones; the first that clears is taken.
  [[nodiscard]] AuditRay audit_ray(std::size_t i, std::size_t spe) {
    const Sector& s = sectors_[i];
    // The ray bounds audit sectors i and i + 1, which start at these two
    // search sectors' inner radii; its longer initial cell bounds them all.
    const double r_lo = std::min(s.r_in, sectors_[i + 1].r_in);
    RayBound best{.worst = kNoBound};
    AuditRay best_ray{};
    for (std::size_t f = 1; f <= lim_.max_ray_factor; f *= 2) {  // bounded: log2 of the cap
      for (const double fraction : kAuditCuts) {
        const AuditRay ray{
            .theta_rad = s.theta_a_rad + (fraction * (s.theta_b_rad - s.theta_a_rad)),
            .r_lo = r_lo,
            .spe = spe * f,
            .cell = (kAuditROut - r_lo) / static_cast<double>(spe * f)};
        const RayBound b = bound_of(ray, 0);
        if (b.worst <= kAuditTurnBudget) {
          stats_.audit_ray_factor = std::max(stats_.audit_ray_factor, f);
          return ray;
        }
        if (b.worst < best.worst) {
          best = b;
          best_ray = ray;
        }
      }
    }
    throw SolverError(std::format(
        "refine sizing: {}: at every audit cut (7/16, 5/16, 9/16, 3/8 and 5/8 of the sector) the "
        "found zeros, their mirrors and the zeros outside the region on one side may turn a cell "
        "of {:.3g} by more than 5 pi / 3, with the ray's cells up to {} times finer than the "
        "audit's; at the cut that comes nearest ({:.9g} rad, cells of {:.3g}) a cell beside "
        "|z| = {:.6g} may turn by {:.4g} rad: found zeros {:.4g}, their mirrors {:.4g}, zeros "
        "outside the region (their winding plus the real poles' order there) {:.4g}, real poles "
        "{:.4g}, the box's dipoles {:.4g}",
        where(s), (kAuditROut - r_lo) / static_cast<double>(spe), lim_.max_ray_factor,
        best_ray.theta_rad, best_ray.cell, best.at_r, best.worst, best.parts[0], best.parts[1],
        best.parts[2], best.parts[3], best.parts[4]));
  }

  /// Audit sector j's initial cells per edge: spe on its arcs, and
  /// on each of its rays the ray's own, times spe over the audit's.
  [[nodiscard]] std::array<std::size_t, 4> edge_cells(const std::vector<AuditRay>& rays,
                                                      std::size_t j, std::size_t spe) const {
    const std::size_t base = lim_.samples_per_edge * kAuditFactor;
    const auto on = [&](std::size_t k) { return rays[k].spe / base * spe; };
    return {spe, j < rays.size() ? on(j) : spe, spe, j > 0 ? on(j - 1) : spe};
  }

  [[nodiscard]] bool clear_of_found(const AuditRay& ray, int unit_order) const {
    return bound_of(ray, unit_order).worst <= kAuditTurnBudget;
  }

  /// The turn the zeros and poles on each side of the ray may give
  /// any segment of it at most ray.cell long (an accepted cell of either
  /// audit sector). Each window of two initial cells holds every such segment
  /// that starts in its first cell; there a zero at distance d turns it by at
  /// most min(pi, cell / d), a zero on the line counts on both sides, and the
  /// box's dipoles count on both. A real pole turns it as a zero on
  /// the other side would. With unit_order != 0 the order at z = 1 of the
  /// function read (a pole when negative) is charged too: below every ray, so
  /// a pole turns a cell as a zero above it would.
  [[nodiscard]] RayBound bound_of(const AuditRay& ray, int unit_order) const {
    const cd u = util::polar(1.0, ray.theta_rad);
    const std::size_t windows =
        static_cast<std::size_t>(std::ceil((kAuditROut - ray.r_lo) / ray.cell));
    RayBound out;
    for (std::size_t i = 0; i < windows; ++i) {  // bounded: the ray's initial cells
      const double a = ray.r_lo + (static_cast<double>(i) * ray.cell);
      const double b = std::min(a + (2.0 * ray.cell), kAuditROut);
      std::array<std::array<double, 6>, 2> side{};  // below, above; by part
      const auto add = [&side](std::size_t part, double across, double turn) {
        side[0][part] += across <= 0.0 ? turn : 0.0;
        side[1][part] += across >= 0.0 ? turn : 0.0;
      };
      for (const auto& [m, sector] : modes_) {
        const double k = static_cast<double>(m.multiplicity);
        const RayOffset o = ray_offset(m.z, u, a, b);
        add(0, o.across, k * subtended(ray.cell, o.distance));
        // F(conj z) = conj F(z), so the mirror of a found zero is
        // a zero, found already only when it lies in the region.
        if (!in_region(std::conj(m.z))) {
          const RayOffset c = ray_offset(std::conj(m.z), u, a, b);
          add(1, c.across, k * subtended(ray.cell, c.distance));
        }
      }
      for (const RestPiece& p : rest_) {
        add(2, static_cast<double>(piece_side(p.s, ray.theta_rad)),
            p.zeros * subtended(ray.cell, piece_distance(p.s, ray.theta_rad, a, b)));
      }
      for (const RealPole& p : lim_.real_poles) {
        if (charged(p)) {
          const RayOffset o = ray_offset(cd{p.z, 0.0}, u, a, b);
          add(3, -o.across, p.rank * subtended(ray.cell, o.distance));
        }
      }
      const double d_1 = ray_offset(cd{1.0, 0.0}, u, a, b).distance;
      add(4, 0.0, dipole_turn(ray.cell, d_1));
      add(5, unit_order < 0 ? 1.0 : -1.0, std::abs(unit_order) * subtended(ray.cell, d_1));
      for (const auto& parts : side) {
        const double sum = std::accumulate(parts.begin(), parts.end(), 0.0);
        if (sum > out.worst) {
          out = {.worst = sum, .at_r = a, .parts = parts};
        }
      }
    }
    return out;
  }

  /// A real pole the bound charges: in the annulus the audit reads,
  /// outside the box about z = 1 whose order was divided out (a pole inside
  /// it is part of that order). A real pole inside the region is refused by
  /// find_modes.
  [[nodiscard]] bool charged(const RealPole& p) const {
    const double r_in = sectors_.front().r_in;
    return std::abs(p.z) >= r_in && std::abs(p.z) <= kAuditROut &&
           std::abs(1.0 - p.z) > lim_.unit_box_rad;
  }

  /// The turn of the box's zeros about z = 1 and the order left
  /// there, on a segment of length l at distance d from z = 1: at most K of
  /// them, each within rho of z = 1, so the pairs turn it by at most
  /// K rho l / ((d - rho) d).
  [[nodiscard]] double dipole_turn(double l, double d) const {
    const double beta = lim_.unit_box_rad;
    if (!(beta > 0.0)) {
      return 0.0;
    }
    const double rho = beta * std::sqrt(2.0 + beta);
    if (!(d > rho)) {
      return std::numeric_limits<double>::infinity();
    }
    return static_cast<double>(lim_.max_modes) * rho * l / ((d - rho) * d);
  }

  [[nodiscard]] bool in_region(cd z) const {
    return std::ranges::any_of(sectors_, [z](const Sector& s) { return inside(s, z); });
  }

  /// The annulus r_in <= |z| <= kAuditROut outside the region and
  /// its mirror, each counted at spe cells per edge: the low wedge
  /// |arg z| <= theta_lo about z = 1 and, when the region ends below pi, the
  /// gap from its end to its mirror's about z = -1.
  void count_rest(std::size_t spe) {
    rest_.clear();
    low_wedge_.reset();
    const double lo = sectors_.front().theta_a_rad;
    const double hi = sectors_.back().theta_b_rad;
    const double r_in = sectors_.front().r_in;
    if (lo > 0.0) {
      count_span(-lo, lo, r_in, spe);
    }
    if (hi < std::numbers::pi) {
      count_span(hi, (2.0 * std::numbers::pi) - hi, r_in, spe);
    }
  }

  /// The span [a, b] of angle cut into the fewest odd number of equal pieces
  /// narrower than pi, so that no cut falls on its middle (z = 1 or z = -1),
  /// each counted.
  void count_span(double a, double b, double r_in, std::size_t spe) {
    std::size_t n = 1;
    while ((b - a) / static_cast<double>(n) >= std::numbers::pi) {  // bounded: b - a < 2 pi
      n += 2;
    }
    for (std::size_t k = 0; k < n; ++k) {
      const double from = a + ((b - a) * static_cast<double>(k) / static_cast<double>(n));
      const double to =
          k + 1 == n ? b : a + ((b - a) * static_cast<double>(k + 1) / static_cast<double>(n));
      count_piece({.theta_a_rad = from, .theta_b_rad = to, .r_in = r_in, .r_out = kAuditROut}, spe);
    }
  }

  void count_piece(const Sector& p, std::size_t spe) {
    const SectorCount c = counted_rest(p, spe);
    // The winding is the zeros less the poles inside; the real
    // poles' order bounds the latter, so the sum bounds the zeros.
    int poles = 0;
    for (const RealPole& q : lim_.real_poles) {
      poles += charged(q) && inside(p, cd{q.z, 0.0}) ? q.rank : 0;
    }
    const int zeros = c.zeros + poles;
    if (zeros < 0) {
      throw SolverError(std::format(
          "refine sizing: {}, outside the region: a winding {} below minus the order {} of the "
          "real poles inside, a pole the counted function should not have",
          where(p), c.zeros, poles));
    }
    if (zeros > 0) {
      rest_.push_back({.s = p, .zeros = zeros});
    }
  }

  /// p's winding on F_a, read on F_a and on F. The two differ by
  /// the order n_1 divided out at z = 1 when p holds z = 1 and agree
  /// otherwise; a cell of p's edges beside a crowded low wedge can misread on
  /// one function and not on the other (seen on the 240-bus case). Both are counted
  /// again at kConfirmFactor times the cells, up to max_ray_factor times
  /// the audit's, until they agree; a disagreement that remains is a
  /// SolverError. The low wedge's two windings are kept for counted_on_f.
  SectorCount counted_rest(const Sector& p, std::size_t spe) {
    const bool holds_one = inside(p, cd{1.0, 0.0});
    const int order = holds_one ? lim_.unit_order : 0;
    const bool same = &f_ == &fa_;  // find_modes without an audit function
    int on_f = 0;
    for (std::size_t n = spe; n <= spe * lim_.max_ray_factor; n *= kConfirmFactor) {  // bounded
      const SectorCount a = winding_of(fa_, p, n);
      stats_.audit_evaluations += a.evaluations;
      if (same) {
        return a;
      }
      const SectorCount b = winding_of(f_, p, n);
      stats_.audit_evaluations += b.evaluations;
      on_f = b.zeros;
      if (a.zeros == b.zeros - order) {
        if (holds_one) {
          low_wedge_ = {.on_f = b.zeros, .on_fa = a.zeros};
        }
        return a;
      }
    }
    throw SolverError(std::format(
        "refine sizing: {}, outside the region: the counted function winds {} there and the "
        "audit's, with the order {} at z = 1 divided out, does not wind {} at up to {} times the "
        "audit's cells: a cell of its edges misreads on one of them",
        where(p), on_f, order, on_f - order, lim_.max_ray_factor));
  }

  /// The audit's sectors between consecutive audit rays, so a zero
  /// near a search ray lies inside an audit sector and no cut falls on the
  /// real axis.
  [[nodiscard]] std::vector<Sector> audit_partition(const std::vector<AuditRay>& rays) const {
    std::vector<Sector> out;
    double from = sectors_.front().theta_a_rad;
    for (std::size_t i = 0; i < rays.size(); ++i) {
      const double cut = rays[i].theta_rad;
      out.push_back(
          {.theta_a_rad = from, .theta_b_rad = cut, .r_in = sectors_[i].r_in, .r_out = kAuditROut});
      from = cut;
    }
    out.push_back({.theta_a_rad = from,
                   .theta_b_rad = sectors_.back().theta_b_rad,
                   .r_in = sectors_.back().r_in,
                   .r_out = kAuditROut});
    return out;
  }

  /// Audit sector j is counted on the search's F, which keeps the
  /// order at z = 1, when each of its interior rays holds the bound with that
  /// order charged too; on F_a otherwise. Either way each sector reads its
  /// rays without a misread. Sector 0's low edge, the region's low ray beside
  /// the low wedge, is a contour the audit shares with the search and that no
  /// bound certifies; it is read on the function whose net order in
  /// the wedge is the smaller, F when the wedge's zeros outweigh the order
  /// divided out (|winding_F(W)| < |winding_Fa(W)|), F_a otherwise.
  [[nodiscard]] bool counted_on_f(const std::vector<AuditRay>& rays, std::size_t j) const {
    if (j == 0 && !(low_wedge_ && std::abs(low_wedge_->on_f) < std::abs(low_wedge_->on_fa))) {
      return false;
    }
    return (j == 0 || clear_of_found(rays[j - 1], lim_.unit_order)) &&
           (j >= rays.size() || clear_of_found(rays[j], lim_.unit_order));
  }

  int audited(const Sector& s, const std::array<std::size_t, 4>& spe, bool on_f) {
    const SectorCount c = winding_of(on_f ? f_ : fa_, s, spe);
    stats_.audit_evaluations += c.evaluations;
    return c.zeros;
  }

  /// The zeros found inside s, with multiplicity.
  [[nodiscard]] int found_inside(const Sector& s) const {
    int n = 0;
    for (const auto& [m, sector] : modes_) {
      n += inside(s, m.z) ? m.multiplicity : 0;
    }
    return n;
  }

  /// Removes sector i's modes before it is searched again.
  void drop_sector(std::size_t i) {
    std::erase_if(modes_, [i](const auto& entry) { return entry.second == i; });
    found_in_[i] = 0;
    counted_in_[i] = 0;
  }

  void push(const Piece& p) {
    if (work_.size() >= kMaxPieces) {
      throw SolverError(
          std::format("refine sizing: more than {} pieces in the search", kMaxPieces));
    }
    work_.push_back(p);
  }

  /// Whether the m-fold Newton root z of piece p holds all p.count zeros: the
  /// count on a sector of half width kVerifyWidth around it.
  bool holds_all(const Piece& p, cd z) {
    const double r = util::magnitude(z);
    const double th = angle_in(p.s, z);
    const Sector tiny{.theta_a_rad = th - kVerifyWidth,
                      .theta_b_rad = th + kVerifyWidth,
                      .r_in = r * (1.0 - kVerifyWidth),
                      .r_out = r * (1.0 + kVerifyWidth)};
    const SectorCount c = count_zeros(f_, tiny, p.spe);
    stats_.multi_evaluations += c.evaluations;
    return c.zeros == p.count;
  }

  void add(cd z, int multiplicity, std::size_t sector) {
    if (modes_.size() >= lim_.max_modes) {
      throw SolverError(
          std::format("refine sizing: more than {} modes, the mode table's bound", lim_.max_modes));
    }
    Mode m = mode_of(z, h_s_);
    m.multiplicity = multiplicity;
    modes_.emplace_back(m, sector);
    found_in_[sector] += multiplicity;
  }

  void split(Piece p) {
    if (p.split_depth >= kMaxSplitDepth) {
      throw SolverError(std::format(
          "refine sizing: {}: {} zeros not separated after {} bisections (a multiple zero)",
          where(p.s), p.count, kMaxSplitDepth));
    }
    Sector a;
    Sector b;
    SectorCount ca;
    SectorCount cb;
    if (!agreeing_cut(p, a, b, ca, cb)) {
      if (p.s.r_out == kROut) {
        search_to_audit_arc(p.sector);
        return;
      }
      throw SolverError(std::format(
          "refine sizing: {}: argument count {}, its halves {} and {} at every cut and every "
          "resolution, with the sector searched out to |z| = 1 + 2^-10: zeros within a cell of "
          "an edge that no outer arc resolves",
          where(p.s), p.count, ca.zeros, cb.zeros));
    }
    const int depth = p.count == 1 ? p.depth + 1 : 0;
    for (const auto& [s, c] : {std::pair{a, ca}, std::pair{b, cb}}) {
      if (c.zeros > 0) {
        push({.s = s,
              .count = c.zeros,
              .split_depth = p.split_depth + 1,
              .depth = depth,
              .spe = p.spe,
              .sector = p.sector,
              .start = zero_mean(c)});
      }
    }
  }

  /// A piece on the outer arc 1 + 1e-7 whose count no cut and no
  /// resolution settles holds zeros within a cell of that arc. Sector i is
  /// searched again from the start out to the audit's arc 1 + 2^-10, at the
  /// audit's cells, as the audit's repair does: its pending pieces and found
  /// zeros are dropped first. A zero the new search finds beyond 1 + 1e-7 is
  /// a growing mode, which modes() refuses.
  void search_to_audit_arc(std::size_t i) {
    ++stats_.outer_arc_searches;
    std::erase_if(work_, [i](const Piece& q) { return q.sector == i; });
    drop_sector(i);
    sectors_[i].r_out = kAuditROut;
    const std::size_t spe = lim_.samples_per_edge * kAuditFactor;
    search(i, spe, count_zeros(f_, sectors_[i], spe));
  }

  /// Halves of p whose counts add up to p's: a cut within a cell of a zero
  /// can miss it (the cell rule's miss bound), so the cut moves;
  /// when no cut agrees, p and its halves are counted again with four times
  /// the cells, kResolutions times, and p's count is revised to the finer one
  /// when that agrees with its halves.
  bool agreeing_cut(Piece& p, Sector& a, Sector& b, SectorCount& ca, SectorCount& cb) {
    std::size_t spe = p.spe;
    for (int level = 0; level < kResolutions; ++level, spe *= 4) {
      const int parent = level == 0 ? p.count : counted(p.s, spe, p.count).zeros;
      for (const double fraction : kCutFractions) {
        std::tie(a, b) = halves(p, fraction);
        ca = counted(a, spe, p.count);
        cb = counted(b, spe, p.count);
        // A negative winding is a miss too: it never agrees.
        if (parent >= 0 && ca.zeros >= 0 && cb.zeros >= 0 && ca.zeros + cb.zeros == parent) {
          if (parent != p.count) {
            counted_in_[p.sector] += parent - p.count;  // the coarse count missed a zero
            ++stats_.recounts;
            p.count = parent;
          }
          return true;
        }
      }
    }
    return false;
  }

  /// The signed winding of s with spe initial cells per edge; its evaluations go to
  /// the multiple-zero cost when the piece holds two or more zeros.
  SectorCount counted(const Sector& s, std::size_t spe, int piece_count) {
    const SectorCount c = winding_of(f_, s, spe);
    if (piece_count > 1) {
      stats_.multi_evaluations += c.evaluations;
    }
    return c;
  }

  const AnalyticFn& f_;
  const AnalyticFn& fa_;  // the function the audit counts
  double h_s_;
  const FinderLimits& lim_;
  FinderStats stats_;
  std::vector<Sector> sectors_;
  // Each sector's count, revised by the recount and the audit.
  std::vector<int> counted_in_;
  std::vector<int> found_in_;  // each sector's zeros found, with multiplicity
  std::vector<Piece> work_;
  std::vector<std::pair<Mode, std::size_t>> modes_;  // a mode and its sector
  std::vector<RestPiece> rest_;                      // zeros outside the region
  /// The low wedge's winding on F and on F_a, once counted.
  struct WedgeWindings {
    int on_f;
    int on_fa;
  };
  std::optional<WedgeWindings> low_wedge_;
};

}  // namespace

cd bilinear_zero(cd s, double h_s) {
  const cd half = s * (h_s / 2.0);
  return util::divide(1.0 + half, 1.0 - half);
}

cd bilinear_mode(cd z, double h_s) {
  return (2.0 / h_s) * util::divide(z - 1.0, z + 1.0);
}

Mode mode_of(cd z_found, double h_s) {
  // A zero within the finder's resolution of the real axis is real,
  // its own mirror, whatever the sign of its rounded Im z.
  const bool real = std::abs(z_found.imag()) <= kClusterWidth * util::magnitude(z_found);
  const cd z = real ? cd{z_found.real(), 0.0} : z_found;
  const cd s = bilinear_mode(z, h_s);
  if (!util::finite(s)) {
    throw SolverError(
        "refine sizing: a zero at or within rounding of z = -1 has no continuous mode (s = T(z) "
        "is not finite); a pole order there was not accounted for");
  }
  return {.z = z,
          .s = s,
          .f_hz = real ? 0.0 : s.imag() / (2.0 * std::numbers::pi),
          .sigma_1_s = -s.real(),
          .conjugate = !real && z.imag() < 0.0,
          .multiplicity = 1,
          .z_run = z};
}

std::vector<Sector> search_region(double h_s, double f_lo_hz, std::size_t sectors) {
  const double lo = 2.0 * std::numbers::pi * f_lo_hz * h_s;
  const double hi = std::numbers::pi - kNyquistMargin;
  if (!(h_s > 0.0 && lo > 0.0 && lo < hi) || sectors == 0) {
    throw Error("search_region: needs h > 0, 0 < 2 pi f_lo h < pi - pi/128 and a sector");
  }
  std::vector<Sector> out;
  out.reserve(sectors + 1);
  for (std::size_t k = 0; k < sectors; ++k) {
    const double a = lo + ((hi - lo) * static_cast<double>(k) / static_cast<double>(sectors));
    const double b =
        k + 1 == sectors
            ? hi
            : lo + ((hi - lo) * static_cast<double>(k + 1) / static_cast<double>(sectors));
    out.push_back({.theta_a_rad = a, .theta_b_rad = b, .r_in = kRIn, .r_out = kROut});
  }
  // The Nyquist sector straddles z = -1; its zeros below the axis are
  // the conjugates of those above it.
  out.push_back({.theta_a_rad = hi,
                 .theta_b_rad = std::numbers::pi + kNyquistMargin,
                 .r_in = kRIn,
                 .r_out = kROut});
  return out;
}

std::vector<Mode> find_modes(const AnalyticFn& f, std::span<const Sector> region, double h_s,
                             const FinderLimits& lim, FinderStats* stats) {
  return find_modes(f, f, region, h_s, lim, stats);
}

std::vector<Mode> find_modes(const AnalyticFn& f, const AnalyticFn& f_audit,
                             std::span<const Sector> region, double h_s, const FinderLimits& lim,
                             FinderStats* stats) {
  if (lim.max_modes == 0 || lim.newton_iterations < 1 || lim.max_depth < 0 ||
      !std::has_single_bit(lim.max_ray_factor)) {
    throw Error(
        "find_modes: a mode table, at least one Newton iteration, a depth >= 0 and a ray factor "
        "that is a power of two");
  }
  // A real pole inside the region (a series branch with r > 2 l / h
  // puts it on the negative real axis) would cancel a zero's count there.
  for (const RealPole& p : lim.real_poles) {
    if (std::ranges::any_of(region, [&p](const Sector& s) { return inside(s, cd{p.z, 0.0}); })) {
      throw SolverError(std::format(
          "refine sizing: a real pole of the counted function at z = {:.9g} (order up to {}) lies "
          "inside the search region, where the argument count would net it against a zero",
          p.z, p.rank));
    }
  }
  Finder finder(f, f_audit, h_s, lim);
  for (const Sector& s : region) {
    finder.sector(s);
  }
  finder.run();
  finder.audit();
  std::vector<Mode> out = finder.modes();
  if (stats != nullptr) {
    *stats = finder.stats();
  }
  return out;
}

}  // namespace dommel::emt::detail

namespace dommel::emt::detail {

Mode track_mode(const AnalyticFn& f_to, const Mode& m, double h_to_s, double accept_radius) {
  if (!(h_to_s > 0.0 && accept_radius > 0.0)) {
    throw Error("track_mode: needs a step and an acceptance radius above 0");
  }
  const cd z0 = bilinear_zero(m.s, h_to_s);
  cd z = z0;
  if (!newton_from(f_to, kDiffFraction * accept_radius, kTrackIterations, 1, z) ||
      util::norm2(z - z0) > accept_radius * accept_radius) {
    throw SolverError(std::format(
        "refine sizing: the mode at {:.6g} Hz, sigma {:.6g} 1/s has no zero within {:.3g} of its "
        "bilinear image at step {:.6g} s",
        m.f_hz, m.sigma_1_s, accept_radius, h_to_s));
  }
  return mode_of(z, h_to_s);
}

cd richardson_s(const Mode& at_h, const Mode& at_half) {
  return ((4.0 * at_half.s) - at_h.s) / 3.0;
}

}  // namespace dommel::emt::detail
