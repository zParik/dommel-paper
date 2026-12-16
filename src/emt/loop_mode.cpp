#include "emt/loop_mode.hpp"

#include "dommel/errors.hpp"

#include "emt/mode_finder.hpp"
#include "emt/refine_excitation.hpp"
#include "emt/scaled_complex.hpp"
#include "util/arctangent.hpp"
#include "util/elementary.hpp"
#include "util/finite_checks.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <format>
#include <map>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

namespace dommel::emt::detail {

using cd = std::complex<double>;

namespace {

/// Newton's bound (the power flow's cap), its step test relative
/// to |z| and the central difference's offset relative to |z|.
constexpr int kNewtonCap = 30;
constexpr double kNewtonTol = 1e-12;
constexpr double kDiffStep = 1e-6;
/// Initial cells per edge of each count, the finder's.
constexpr std::size_t kSamples = 4;
/// The box half width about each excluded point, and the arcs
/// the sector stays between.
constexpr double kBoxBeta = 0x1p-13;
constexpr double kInnerArc = 0.5;
constexpr double kOuterArc = 1.0 + 0x1p-10;
/// The largest ratio of a cluster sector's arc to its radial extent
/// that the sector is built with when the arcs leave room: its counts then
/// need at most this many cells per arc (a cost bound, chosen).
constexpr double kMaxSectorAspect = 1024.0;
/// The residue's circle as a fraction of the start's gap.
constexpr double kResidueFraction = 0.25;
/// Points per edge of the sampled Rouche maximum (reported only).
constexpr std::size_t kRoucheSamples = 16;
/// The plant limit's sector and each step of the damper gain
/// continuation's reach twice the distance from the root to
/// Newton's start.
constexpr double kLimitMargin = 2.0;
/// The damper gain continuation's bounds, attempts in all and the
/// smallest step of the gain scale: cost bounds; each step is certified, not
/// sized by these.
constexpr int kMaxGainSteps = 256;
constexpr double kMinGainStep = 0x1p-20;

/// sqrt(c) from real square roots of magnitudes (correctly rounded IEEE
/// operations), the principal branch.
cd principal_root(cd c) {
  const double r = util::magnitude(c);
  if (r == 0.0) {
    return {};
  }
  if (c.real() >= 0.0) {
    const double u = std::sqrt(0.5 * (r + c.real()));
    return {u, c.imag() / (2.0 * u)};
  }
  const double v = std::copysign(std::sqrt(0.5 * (r - c.real())), c.imag());
  return {c.imag() / (2.0 * v), v};
}

/// The roots d of d^2 - (eps + a + b) d + a eps, the larger by the
/// stable sign and the other from the product a eps.
std::array<cd, 2> local_roots(cd eps, cd a, cd b) {
  const cd sum = eps + a + b;
  const cd sq = principal_root((sum * sum) - (4.0 * a * eps));
  const bool same = (sum.real() * sq.real()) + (sum.imag() * sq.imag()) >= 0.0;
  const cd big = 0.5 * (same ? sum + sq : sum - sq);
  if (big == cd{}) {
    return {cd{}, cd{}};
  }
  return {big, util::divide(a * eps, big)};
}

double arg_from(cd z, cd z0) {
  const cd q = z * std::conj(z0);
  return util::full_angle(q.imag(), q.real());
}

/// A start of D_k's roots and its pair: the zero z of Y_a, its image z rot
/// (a zero of Y_b) and the local quadratic's two roots z + d.
struct Pair {
  cd z;
  std::array<cd, 2> d{};
};

/// The residue of Z_1 = 1 / Y_1 at terminal p at its pole z, on the circle of
/// a quarter of z's gap to the other starts and to z = +-1.
cd z1_residue(LoopNetwork& net, const PllTerminal& p, cd z, std::span<const cd> starts,
              std::span<cd> y) {
  double gap = std::min(util::magnitude(z - 1.0), util::magnitude(z + 1.0));
  for (const cd s : starts) {
    const double d = util::magnitude(s - z);
    gap = d > kDistinct * util::magnitude(z) ? std::min(gap, d) : gap;
  }
  std::vector<cd> r(y.size());
  const VectorFn sample = [&](cd q, std::span<cd> v) {
    net.admittances(util::divide(1.0, q), y, true);
    for (std::size_t t = 0; t < v.size(); ++t) {
      v[t] = util::divide(1.0, y[t]);
    }
  };
  residues_z(sample, z, kResidueFraction * gap, r);
  return r[p.t];
}

Pair pair_of(LoopNetwork& net, const PllTerminal& p, cd z, cd rot, std::span<const cd> starts,
             std::span<cd> y) {
  const cd r = z1_residue(net, p, z, starts, y);
  const LoopModel::PllTerms t = p.store->pll_terms(p.local, util::divide(1.0, z));
  return {.z = z, .d = local_roots((z * rot) - z, r * t.p_a, r * rot * t.p_b)};
}

/// The half extents about z0 that hold every point of `pairs` with the
/// factor-2 margin; the radial one at least the angular
/// arc over kMaxSectorAspect, where half the arcs' room allows it.
LoopSector extents_of(cd z0, cd rot, std::span<const Pair> pairs) {
  LoopSector q{.z0 = z0};
  const double r0 = util::magnitude(z0);
  for (const Pair& a : pairs) {
    for (const cd x : {a.z, a.z * rot, a.z + a.d[0], a.z + a.d[1]}) {
      q.dr = std::max(q.dr, 2.0 * std::abs(util::magnitude(x) - r0));
      q.dth = std::max(q.dth, 2.0 * std::abs(arg_from(x, z0)));
    }
  }
  const double room = 0.5 * std::min(r0 - kInnerArc, kOuterArc - r0);
  q.dr = std::max(q.dr, std::min(q.dth * r0 / kMaxSectorAspect, room));
  return q;
}

/// The sector of growth g: the pairs' extents, each times 2^g.
LoopSector grown(cd rot, std::span<const Pair> pairs, int g) {
  LoopSector q = extents_of(pairs.front().z, rot, pairs);
  q.dr = std::ldexp(q.dr, g);
  q.dth = std::ldexp(q.dth, g);
  return q;
}

/// Newton on D / prod (z - r) over `found` from z0; no value when it does not
/// converge in kNewtonCap.
std::optional<cd> try_newton(LoopNetwork& net, const LoopForm& form, std::size_t t, cd z0,
                             std::span<const cd> found) {
  const auto f = [&](cd z) {
    cd d = loop_characteristic(net, form, t, z);
    for (const cd r : found) {
      d = util::divide(d, z - r);
    }
    return d;
  };
  cd z = z0;
  for (int it = 1; it <= kNewtonCap; ++it) {  // bounded: kNewtonCap
    const double h = kDiffStep * util::magnitude(z);
    const cd slope = (f(z + h) - f(z - h)) / (2.0 * h);
    const cd step = util::divide(f(z), slope);
    if (!util::finite(step)) {
      return std::nullopt;
    }
    z -= step;
    if (util::magnitude(step) <= kNewtonTol * util::magnitude(z)) {
      return z;
    }
  }
  return std::nullopt;
}

/// det A_1 at delay w, up to factors without zeros in an admissible sector:
/// the positive-sequence counted function. By Cramer's rule on the
/// positive-sequence block Y_1 = det A_1 / det A_g1, so the zeros of det A_g1
/// (Y_1's poles) on a sector are W(det A_1) - W(Y_1), each count taken on
/// its own function (a count of the ratio reads the cancellation of the two
/// at every zero of Y_1, where both are small; measured wrong by one on the
/// 39-bus case).
ScaledComplex positive_det(LoopNetwork& net, cd w) {
  if (!net.has_phase_triples()) {
    throw SolverError(
        "refine sizing: the count of Y_1's poles reads the positive-sequence network, which needs "
        "every unknown in a phase triple (\".a\", \".b\", \".c\")");
  }
  net.set_sequence(1);
  const ScaledComplex d = net.counted(w);
  net.set_sequence(-1);
  return d;
}

/// moment / (2 pi j) in real arithmetic (no library complex division).
cd moment_sum(const SectorCount& c) {
  const double inv = 1.0 / (2.0 * std::numbers::pi);
  return {c.moment.imag() * inv, -c.moment.real() * inv};
}

/// The sampled maximum of |P_a / Y_a + P_b / Y_b| on the boundary of s.
double rouche_maximum(LoopNetwork& net, const LoopForm& form, std::size_t t, const Sector& s) {
  double out = 0.0;
  const auto at = [&](cd z) {
    const LoopTerms q = form(z);
    const cd y_a = net.admittance(q.w_a, t, true);
    const cd y_b = net.admittance(q.w_b, t, true);
    out = std::max(out, util::magnitude(util::divide(q.p_a, y_a) + util::divide(q.p_b, y_b)));
  };
  for (std::size_t i = 0; i < kRoucheSamples; ++i) {
    const double u = (static_cast<double>(i) + 0.5) / static_cast<double>(kRoucheSamples);
    const double th = s.theta_a_rad + (u * (s.theta_b_rad - s.theta_a_rad));
    const double r = s.r_in + (u * (s.r_out - s.r_in));
    at(util::polar(s.r_in, th));
    at(util::polar(s.r_out, th));
    at(util::polar(r, s.theta_a_rad));
    at(util::polar(r, s.theta_b_rad));
  }
  return out;
}

/// Root r into `roots` when it lies in s and is not there already.
void add_root(std::optional<cd> r, const Sector& s, std::vector<cd>& roots) {
  if (!r || !inside(s, *r)) {
    return;
  }
  const auto same = [&](cd x) {
    return util::magnitude(x - *r) <= kDistinct * util::magnitude(*r);
  };
  if (std::ranges::none_of(roots, same)) {
    roots.push_back(*r);
  }
}

/// deflated Newton from every pair's local roots
/// and points, then, with one root missing, from the count's moment.
std::vector<cd> assign(LoopNetwork& net, const PllTerminal& p, const Sector& s, cd rot,
                       std::span<const Pair> pairs, const LoopCounts& c) {
  const LoopForm form = discrete_form(p);
  std::vector<cd> roots;
  for (const Pair& a : pairs) {
    for (const cd z : {a.z + a.d[0], a.z + a.d[1], a.z, a.z * rot}) {
      add_root(try_newton(net, form, p.t, z, roots), s, roots);
    }
  }
  if (std::cmp_equal(roots.size() + 1, c.m() + c.w_g)) {
    cd z = c.zero_sum;
    for (const cd r : roots) {
      z -= r;
    }
    add_root(try_newton(net, form, p.t, z, roots), s, roots);
  }
  return roots;
}

/// Adds the pairs of the starts Y_1 sees whose point or image lies in the
/// sector of growth g, the entry's own first (bounded: a rescan per pair
/// taken).
void take_members(LoopNetwork& net, const PllTerminal& p, cd rot, std::span<const cd> starts, int g,
                  std::vector<char>& taken, std::vector<Pair>& pairs, std::span<cd> y) {
  bool again = true;
  while (again) {  // bounded: each pass takes a start or ends
    again = false;
    const Sector s = sector_of(grown(rot, pairs, g));
    for (std::size_t i = 0; i < starts.size() && !again; ++i) {
      if (taken[i] == 0 && (inside(s, starts[i]) || inside(s, starts[i] * rot))) {
        taken[i] = 1;
        if (seen_by_y1(net, p, starts, i)) {
          pairs.push_back(pair_of(net, p, starts[i], rot, starts, y));
          again = true;
        }
      }
    }
  }
}

/// The starts already taken: z0's own entry.
std::vector<char> taken_at(cd z0, std::span<const cd> starts) {
  std::vector<char> taken(starts.size(), 0);
  for (std::size_t i = 0; i < starts.size(); ++i) {
    taken[i] = util::magnitude(starts[i] - z0) <= kDistinct * util::magnitude(z0) ? 1 : 0;
  }
  return taken;
}

/// z = +-1, Y_b's images of them and P's poles, for the discrete
/// loop at rotation rot.
std::vector<cd> discrete_excluded(const PllTerminal& p, cd rot) {
  std::vector<cd> out{cd{1.0, 0.0}, cd{-1.0, 0.0}, rot, -rot};
  for (const cd q : p.store->pll_pole_points(p.local)) {
    out.push_back(q);
  }
  return out;
}

[[noreturn]] void refuse(cd z0, const LoopSector& q, const LoopCounts* c, std::string_view why) {
  throw SolverError(std::format(
      "refine sizing: the cluster about z = ({:.9g}, {:.9g}) {}: radial half extent {:.6g}, "
      "angular {:.6g} rad{}",
      z0.real(), z0.imag(), why, q.dr, q.dth,
      c == nullptr
          ? std::string{}
          : std::format("; D_k winds {} against Y_a Y_b, which holds {} zeros", c->w_g, c->m())));
}

/// The extents grown from `pairs` while the count differs; SolverError at
/// the first inadmissible sector (bounded: log2(1 / (2 dr_0)) doublings).
void grow_until_counted(LoopNetwork& net, const PllTerminal& p, cd rot,
                        std::span<const cd> excluded, std::span<const cd> starts,
                        std::vector<char>& taken, std::vector<Pair>& pairs, LoopMode& out,
                        std::span<cd> y) {
  const LoopForm form = discrete_form(p);
  for (out.counts = count_loop(net, form, p.t, sector_of(out.sector)); out.counts.w_g != 0;
       out.counts = count_loop(net, form, p.t, sector_of(out.sector))) {
    take_members(net, p, rot, starts, out.growths + 1, taken, pairs, y);
    const LoopSector next = grown(rot, pairs, out.growths + 1);
    if (!admissible(next, excluded)) {
      refuse(out.sector.z0, out.sector, &out.counts,
             "keeps a count that differs up to its largest sector");
    }
    out.sector = next;
    ++out.growths;
  }
}

/// The order of det A_1's zero at start z that det A_g1 shares, a
/// mode the terminal does not see: on the sector of half extents kDistinct
/// |z| about z, W(det A_1) less the zeros of Y_1 there. Singularities of Y_1
/// that close to a zero of det A_1 are taken as at it: a cancellation to
/// within the distinctness radius, whose root of D_k beside it is the
/// network's mode.
int shared_order(LoopNetwork& net, const PllTerminal& p, cd z) {
  const Sector s = sector_of({.z0 = z, .dr = kDistinct * util::magnitude(z), .dth = kDistinct});
  const AnalyticFn ya = [&](cd v) {
    return scaled(net.admittance(util::divide(1.0, v), p.t, true));
  };
  const AnalyticFn da = [&](cd v) { return positive_det(net, util::divide(1.0, v)); };
  // On so small a sector Y_1 ~ (z - z0)^W(Y_1): it has a zero there only when
  // it winds positive, and a pole (a short-circuit mode at the same place)
  // cancels none of det A_1's zeros.
  return winding_of(da, s, kSamples).zeros - std::max(winding_of(ya, s, kSamples).zeros, 0);
}

/// Takes out of `c` the zeros of det A_1 in s that det A_g1 shares,
/// at Y_a's delay (a start the terminal does not see in s) and at Y_b's (its
/// image in s): n_ga and n_gb then count Y_1's poles only, and the moment D's
/// zeros only.
void drop_shared(LoopNetwork& net, const PllTerminal& p, const Sector& s, cd rot,
                 std::span<const cd> starts, LoopCounts& c) {
  for (std::size_t i = 0; i < starts.size(); ++i) {  // bounded: the starts
    const bool in_a = inside(s, starts[i]);
    const bool in_b = inside(s, starts[i] * rot);
    if ((!in_a && !in_b) || seen_by_y1(net, p, starts, i)) {
      continue;
    }
    const int k = shared_order(net, p, starts[i]);
    if (k > 0 && ((in_a && c.n_ga < k) || (in_b && c.n_gb < k))) {
      throw SolverError(std::format(
          "refine sizing: the start z = ({:.9g}, {:.9g}) the terminal does not see shares {} "
          "zeros with det A_g1, more than det A_g1 holds on the sector ({} and {})",
          starts[i].real(), starts[i].imag(), k, c.n_ga, c.n_gb));
    }
    if (in_a) {
      c.n_ga -= k;
      c.zero_sum -= static_cast<double>(k) * starts[i];
    }
    if (in_b) {
      c.n_gb -= k;
      c.zero_sum -= static_cast<double>(k) * starts[i] * rot;
    }
  }
}

/// Why a Newton root is not accepted as the one zero about it.
enum class Uncertified { None, NoNewton, NotAdmissible, Count };

struct CertifiedRoot {
  Uncertified why = Uncertified::None;
  cd z{};
  int count = 0;
};

/// Newton on `form` from z_start, and the count on the
/// sector about the root of half extents twice the distance to z_start. A
/// start on the root leaves no distance to double; the floor is the
/// distinctness radius, a million times Newton's error kNewtonTol |z|, so the
/// sector still holds the root with room and no other root, which lies
/// farther than kDistinct |z| from it.
CertifiedRoot certified_root(LoopNetwork& net, const PllTerminal& p, const LoopForm& form,
                             cd z_start, std::span<const cd> excluded) {
  const std::optional<cd> z = try_newton(net, form, p.t, z_start, {});
  if (!z) {
    return {.why = Uncertified::NoNewton};
  }
  const double d =
      std::max(kLimitMargin * util::magnitude(*z - z_start), kDistinct * util::magnitude(*z));
  const LoopSector q{.z0 = *z, .dr = d, .dth = d / util::magnitude(*z)};
  if (!admissible(q, excluded)) {
    return {.why = Uncertified::NotAdmissible, .z = *z};
  }
  const LoopCounts c = count_loop(net, form, p.t, sector_of(q));
  const int n = c.m() + c.w_g;
  return {.why = n == 1 ? Uncertified::None : Uncertified::Count, .z = *z, .count = n};
}

}  // namespace

LoopForm discrete_form(const PllTerminal& p) {
  return [p](cd z) {
    const cd w = util::divide(1.0, z);
    const LoopModel::PllTerms t = p.store->pll_terms(p.local, w);
    return LoopTerms{.w_a = w, .w_b = t.w_b, .p_a = t.p_a, .p_b = t.p_b};
  };
}

LoopForm continuous_form(const PllTerminal& p, double h_s) {
  return [p, h_s](cd z) {
    const LoopModel::ContinuousPll c = p.store->pll_continuous(p.local, bilinear_mode(z, h_s));
    return LoopTerms{.w_a = util::divide(1.0, z),
                     .w_b = util::divide(1.0, bilinear_zero(c.s_b, h_s)),
                     .p_a = c.p_a,
                     .p_b = c.p_b};
  };
}

cd loop_characteristic(LoopNetwork& net, const LoopForm& form, std::size_t t, cd z) {
  const LoopTerms q = form(z);
  const cd y_a = net.admittance(q.w_a, t, true);
  const cd y_b = net.admittance(q.w_b, t, true);
  return (y_a * y_b) - (q.p_a * y_b) - (q.p_b * y_a);
}

LoopCounts count_loop(LoopNetwork& net, const LoopForm& form, std::size_t t, const Sector& s) {
  // Y_1 at terminal t by the bits of w, kept from g's evaluations
  // for Y_a's and Y_b's counts, which read the same delays at the same
  // points first. Within g, ya and yb nothing refreshes the kept pivots, so
  // each value is what a new factorisation at that w would give. Bounded:
  // two entries per call of g, whose count stops at mode_count's
  // kMaxEvaluations; freed on return.
  using Bits = std::pair<std::uint64_t, std::uint64_t>;
  std::map<Bits, cd> kept;
  const auto bits = [](cd w) {
    return Bits{std::bit_cast<std::uint64_t>(w.real()), std::bit_cast<std::uint64_t>(w.imag())};
  };
  const auto y1_kept = [&](cd w) {
    const cd v = net.admittance(w, t, true);
    kept.emplace(bits(w), v);
    return v;
  };
  const auto y1_read = [&](cd w) {
    if (const auto it = kept.find(bits(w)); it != kept.end()) {
      return it->second;
    }
    return net.admittance(w, t, true);
  };
  const AnalyticFn g = [&](cd z) {
    const LoopTerms q = form(z);
    const cd y_a = y1_kept(q.w_a);
    const cd y_b = y1_kept(q.w_b);
    return scaled(1.0 - util::divide(q.p_a, y_a) - util::divide(q.p_b, y_b));
  };
  const AnalyticFn ya = [&](cd z) { return scaled(y1_read(form(z).w_a)); };
  const AnalyticFn yb = [&](cd z) { return scaled(y1_read(form(z).w_b)); };
  const AnalyticFn da = [&](cd z) { return positive_det(net, form(z).w_a); };
  const AnalyticFn db = [&](cd z) { return positive_det(net, form(z).w_b); };
  LoopCounts out;
  int w_da = 0;
  int w_db = 0;
  const std::array<std::pair<const AnalyticFn*, int*>, 5> counts{
      {{&g, &out.w_g}, {&ya, &out.w_ya}, {&yb, &out.w_yb}, {&da, &w_da}, {&db, &w_db}}};
  // g's moment is D's zeros less Y_a Y_b's, and det A_1's at Y_a's
  // and Y_b's delays are Y_a Y_b's zeros (with any zero det A_g1 shares, a
  // mode the terminal does not see, which makes M too large and ends
  // loudly), so g's and det A_1's moments sum to D's zeros.
  // A cluster's sector is thin (its radial extent a small part of
  // its arcs), and on 4 cells per arc two zeros near an arc in one cell turn
  // it a whole revolution between near-equal ends; no cell is longer than the
  // radial extent.
  const std::array<std::size_t, 4> cells = cells_no_longer_than_shortest_edge(s, kSamples);
  for (const auto& [fn, into] : counts) {
    const SectorCount c = winding_of(*fn, s, cells);
    *into = c.zeros;
    out.evaluations += c.evaluations;
    if (fn != &ya && fn != &yb) {
      out.zero_sum += moment_sum(c);
    }
  }
  out.n_ga = w_da - out.w_ya;
  out.n_gb = w_db - out.w_yb;
  return out;
}

Sector sector_of(const LoopSector& q) {
  const double r0 = util::magnitude(q.z0);
  double th = util::full_angle(q.z0.imag(), q.z0.real());
  if (th - q.dth <= -std::numbers::pi) {
    th += 2.0 * std::numbers::pi;
  }
  return {
      .theta_a_rad = th - q.dth, .theta_b_rad = th + q.dth, .r_in = r0 - q.dr, .r_out = r0 + q.dr};
}

bool admissible(const LoopSector& q, std::span<const cd> excluded) {
  const double r0 = util::magnitude(q.z0);
  if (!(q.dr > 0.0 && q.dth > 0.0 && r0 - q.dr > kInnerArc && r0 + q.dr < kOuterArc &&
        2.0 * q.dth < std::numbers::pi)) {
    return false;
  }
  // q meets p's box only when both its radial and its angular
  // intervals overlap the box's.
  return std::ranges::all_of(excluded, [&](cd p) {
    const double m = util::magnitude(p);
    return std::abs(m - r0) > q.dr + kBoxBeta ||
           std::abs(arg_from(p, q.z0)) > q.dth + (kBoxBeta / m);
  });
}

namespace {

/// Newton on det A_1 (the full network's determinant without the
/// sequence split) from z0; no value when it does not converge in kNewtonCap.
std::optional<cd> newton_on_positive_det(LoopNetwork& net, cd z0) {
  const int sequence = net.has_phase_triples() && net.circulant_at(util::divide(1.0, z0)) ? 1 : -1;
  const auto f = [&](cd z) {
    net.set_sequence(sequence);
    const ScaledComplex d = net.counted(util::divide(1.0, z));
    net.set_sequence(-1);
    return d;
  };
  cd z = z0;
  for (int it = 1; it <= kNewtonCap; ++it) {  // bounded: kNewtonCap
    // f / f' from the central difference, each value over f(z) (the
    // determinant leaves double's range as a plain value).
    const double h = kDiffStep * util::magnitude(z);
    const ScaledComplex at = f(z);
    const cd step = util::divide(2.0 * h, ratio(f(z + h), at) - ratio(f(z - h), at));
    if (!util::finite(step)) {
      return std::nullopt;
    }
    z -= step;
    if (util::magnitude(step) <= kNewtonTol * util::magnitude(z)) {
      return z;
    }
  }
  return std::nullopt;
}

/// The distance from start i to the nearest other start and to z = +-1;
/// SolverError when two starts coincide.
double start_gap(std::span<const cd> starts, std::size_t i) {
  const cd z = starts[i];
  double gap = std::min(util::magnitude(z - 1.0), util::magnitude(z + 1.0));
  for (std::size_t j = 0; j < starts.size(); ++j) {
    gap = j != i ? std::min(gap, util::magnitude(starts[j] - z)) : gap;
  }
  if (!(gap > 0.0)) {
    throw SolverError(std::format("refine sizing: two starts coincide at z = ({:.9g}, {:.9g})",
                                  z.real(), z.imag()));
  }
  return gap;
}

}  // namespace

int positive_zeros(LoopNetwork& net, const LoopSector& q) {
  const AnalyticFn d = [&](cd z) { return positive_det(net, util::divide(1.0, z)); };
  return winding_of(d, sector_of(q), kSamples).zeros;
}

bool seen_by_y1(LoopNetwork& net, const PllTerminal& p, std::span<const cd> starts, std::size_t i) {
  const cd z = starts[i];
  const double gap = start_gap(starts, i);
  // Within kDistinct |z| of the start, the radius shared_order reads
  // a shared zero on, so a pole of Y_1 beside the zero (a short-circuit mode
  // farther than that) no longer hides it.
  const double d = std::min(kResidueFraction * gap, kDistinct * util::magnitude(z));
  const AnalyticFn ya = [&](cd w) {
    return scaled(net.admittance(util::divide(1.0, w), p.t, true));
  };
  return winding_of(ya, sector_of({.z0 = z, .dr = d, .dth = d / util::magnitude(z)}), kSamples)
             .zeros > 0;
}

std::vector<char> visible_starts(LoopNetwork& net, const PllTerminal& p, std::span<const cd> starts,
                                 std::span<const LoopSector> sectors, std::span<const char> known) {
  std::vector<char> out(known.begin(), known.end());
  for (std::size_t j = 0; j < starts.size(); ++j) {  // bounded: the starts
    if (out[j] != kUntested) {
      continue;
    }
    const cd z = starts[j];
    const auto holds = [&](const LoopSector& q) {
      const Sector s = sector_of(q);
      return inside(s, z) || inside(s, z * (discrete_form(p)(q.z0).w_b * q.z0));
    };
    if (std::ranges::none_of(sectors, holds)) {
      continue;
    }
    out[j] = seen_by_y1(net, p, starts, j) ? kSeen : kUnseen;
  }
  return out;
}

std::vector<std::size_t> points_in(const PllTerminal& p, const LoopSector& q,
                                   std::span<const cd> starts, std::span<const char> visible,
                                   std::size_t roots) {
  const cd rot = discrete_form(p)(q.z0).w_b * q.z0;
  const Sector s = sector_of(q);
  std::vector<std::size_t> out;
  for (std::size_t j = 0; j < starts.size(); ++j) {  // bounded: the starts
    for (std::size_t image = 0; image < 2 && visible[j] != 0; ++image) {
      if (inside(s, image == 0 ? starts[j] : starts[j] * rot)) {
        out.push_back((2 * j) + image);
      }
    }
  }
  if (out.size() != roots) {
    throw SolverError(std::format(
        "refine sizing: the cluster about z = ({:.9g}, {:.9g}) holds {} zeros of Y_a Y_b the "
        "terminal sees against its {} roots",
        q.z0.real(), q.z0.imag(), out.size(), roots));
  }
  return out;
}

MemberRoots member_roots(LoopNetwork& net, const PllTerminal& p, cd z0, std::span<const cd> starts,
                         std::span<const cd> at, std::span<const char> known,
                         std::span<const std::size_t> points, std::span<cd> y) {
  MemberRoots out;
  std::vector<cd> about{z0};
  for (std::size_t i = 0; i < about.size(); ++i) {  // bounded: z0 and one per point's start
    const LoopMode lm = loop_mode(net, p, about[i], starts, y);
    const std::vector<char> visible =
        visible_starts(net, p, at, std::span<const LoopSector>(&lm.sector, 1), known);
    for (const cd z : lm.roots) {
      if (std::ranges::none_of(out.roots, [&](cd x) {
            return util::magnitude(x - z) <= kDistinct * util::magnitude(z);
          })) {
        out.roots.push_back(z);
      }
    }
    for (const std::size_t c : points_in(p, lm.sector, at, visible, lm.roots.size())) {
      if (std::ranges::find(out.points, c) == out.points.end()) {
        out.points.push_back(c);
      }
    }
    for (const std::size_t c : points) {
      const cd start = at[c / 2];
      if (std::ranges::find(out.points, c) == out.points.end() &&
          std::ranges::find(about, start) == about.end()) {
        about.push_back(start);
      }
    }
  }
  return out;
}

std::vector<cd> level_starts(LoopNetwork& net, std::span<const cd> predicted) {
  std::vector<cd> out(predicted.begin(), predicted.end());
  for (std::size_t i = 0; i < predicted.size(); ++i) {  // bounded: the starts
    const double reach = kResidueFraction * start_gap(predicted, i);
    const std::optional<cd> z = newton_on_positive_det(net, predicted[i]);
    if (z && util::magnitude(*z - predicted[i]) <= reach) {
      out[i] = *z;
    }
  }
  return out;
}

cd positive_zero(LoopNetwork& net, cd z0) {
  if (const std::optional<cd> z = newton_on_positive_det(net, z0)) {
    return *z;
  }
  throw SolverError(std::format(
      "refine sizing: Newton on det A_1 from z = ({:.9g}, {:.9g}) did not converge in {} "
      "iterations",
      z0.real(), z0.imag(), kNewtonCap));
}

cd loop_root(LoopNetwork& net, const PllTerminal& p, cd z0) {
  const std::optional<cd> r = try_newton(net, discrete_form(p), p.t, z0, {});
  if (!r) {
    throw SolverError(std::format(
        "refine sizing: Newton on D_k from z = ({:.9g}, {:.9g}) did not converge in {} iterations",
        z0.real(), z0.imag(), kNewtonCap));
  }
  return *r;
}

LoopSector loop_sector(LoopNetwork& net, const PllTerminal& p, cd z0, std::span<const cd> starts,
                       std::span<cd> y) {
  const cd rot = discrete_form(p)(z0).w_b * z0;
  std::vector<Pair> pairs{pair_of(net, p, z0, rot, starts, y)};
  std::vector<char> taken = taken_at(z0, starts);
  take_members(net, p, rot, starts, 0, taken, pairs, y);
  const LoopSector q = grown(rot, pairs, 0);
  if (!admissible(q, discrete_excluded(p, rot))) {
    refuse(z0, q, nullptr, "is not admissible at its first sector");
  }
  return q;
}

LoopMode loop_mode(LoopNetwork& net, const PllTerminal& p, cd z0, std::span<const cd> starts,
                   std::span<cd> y) {
  const cd rot = discrete_form(p)(z0).w_b * z0;  // e^{2 j phi}: w_b / w at w = 1 / z0
  const std::vector<cd> excluded = discrete_excluded(p, rot);
  std::vector<Pair> pairs{pair_of(net, p, z0, rot, starts, y)};
  std::vector<char> taken = taken_at(z0, starts);
  take_members(net, p, rot, starts, 0, taken, pairs, y);
  LoopMode out{.roots = {},
               .root = {},
               .local = pairs.front().d,
               .sector = grown(rot, pairs, 0),
               .counts = {},
               .growths = 0,
               .rouche = 0.0};
  if (!admissible(out.sector, excluded)) {
    refuse(z0, out.sector, nullptr, "is not admissible at its first sector");
  }
  grow_until_counted(net, p, rot, excluded, starts, taken, pairs, out, y);
  const Sector s = sector_of(out.sector);
  drop_shared(net, p, s, rot, starts, out.counts);
  out.roots = assign(net, p, s, rot, pairs, out.counts);
  out.rouche = rouche_maximum(net, discrete_form(p), p.t, s);
  if (out.roots.empty() || std::cmp_not_equal(out.roots.size(), out.counts.m())) {
    refuse(z0, out.sector, &out.counts,
           std::format("reaches {} distinct roots of D_k against the count", out.roots.size()));
  }
  const cd near =
      z0 + (util::magnitude(out.local[0]) <= util::magnitude(out.local[1]) ? out.local[0]
                                                                           : out.local[1]);
  out.root =
      *std::ranges::min_element(out.roots, {}, [&](cd r) { return util::magnitude(r - near); });
  return out;
}

std::optional<cd> continued_root(LoopNetwork& net, const PllTerminal& p, cd z_from) {
  const LoopForm form = discrete_form(p);
  const cd rot = form(z_from).w_b * z_from;
  const CertifiedRoot r = certified_root(net, p, form, z_from, discrete_excluded(p, rot));
  if (r.why != Uncertified::None) {
    return std::nullopt;
  }
  return r.z;
}

cd damper_free_root(LoopNetwork& net, const PllTerminal& p, cd z, const GainScale& set_scale) {
  double scale = 1.0;
  double step = 1.0;
  cd at = z;
  for (int k = 0; scale > 0.0; ++k) {  // bounded: kMaxGainSteps
    if (k == kMaxGainSteps || step < kMinGainStep) {
      const cd s = bilinear_mode(z, net.h_s());
      throw SolverError(std::format(
          "refine sizing: the root at s = ({:.6g}, {:.6g}) 1/s is not continued to the loop "
          "without dampers: gain scale {:.6g} left after {} steps, step {:.3g}",
          s.real(), s.imag(), scale, k, step));
    }
    const double next = std::max(0.0, scale - step);
    set_scale(next);
    if (const std::optional<cd> r = continued_root(net, p, at)) {
      at = *r;
      scale = next;
      step = std::min(2.0 * step, scale);
    } else {
      step *= 0.5;
    }
  }
  return at;
}

cd plant_limit(LoopNetwork& net, const PllTerminal& p, cd s_start) {
  const double h = net.h_s();
  const LoopForm form = continuous_form(p, h);
  const cd z_start = bilinear_zero(s_start, h);
  std::vector<cd> excluded{
      cd{1.0, 0.0}, cd{-1.0, 0.0},
      bilinear_zero(s_start - p.store->pll_continuous(p.local, s_start).s_b, h)};
  for (const cd pole : p.store->pll_poles(p.local)) {
    excluded.push_back(bilinear_zero(pole, h));
  }
  const CertifiedRoot r = certified_root(net, p, form, z_start, excluded);
  if (r.why == Uncertified::NoNewton) {
    throw SolverError(std::format(
        "refine sizing: Newton on the plant's D_c from s = ({:.6g}, {:.6g}) 1/s did not converge "
        "in {} iterations",
        s_start.real(), s_start.imag(), kNewtonCap));
  }
  const cd s_inf = bilinear_mode(r.z, h);
  if (r.why == Uncertified::NotAdmissible) {
    throw SolverError(std::format(
        "refine sizing: the plant's root at s = ({:.6g}, {:.6g}) 1/s has no admissible sector of "
        "twice its distance to the start",
        s_inf.real(), s_inf.imag()));
  }
  if (r.why == Uncertified::Count) {
    throw SolverError(std::format(
        "refine sizing: the plant's D_c has {} zeros about its root at s = ({:.6g}, {:.6g}) 1/s "
        "within twice its distance to the start, not one",
        r.count, s_inf.real(), s_inf.imag()));
  }
  return s_inf;
}

}  // namespace dommel::emt::detail
