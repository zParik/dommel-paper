#include "emt/mode_count.hpp"

#include "dommel/errors.hpp"

#include "util/elementary.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <numbers>
#include <string>

namespace dommel::emt::detail {

using cd = std::complex<double>;

namespace {

/// The cell rule's eta.
constexpr double kEta = 0.5;
/// Bisections of one initial cell before its floor: 2^-40 of the cell,
/// about 1e-12 of an edge, far below any mode a sector is sized for.
constexpr int kMaxDepth = 40;
/// Calls of F one count may make (a bound on the loop; a resolved zero
/// near the boundary costs a few dozen).
constexpr std::size_t kMaxEvaluations = std::size_t{1} << 20U;
/// Terms of the atanh series in log_near_one: with |q - 1| <= 1/2, v = (q - 1) /
/// (q + 1) has |v| <= 1/3, so the k-th term is below 3^-(2k + 1) / (2k + 1) and
/// 20 terms leave an error below 1e-20, far under double rounding.
constexpr int kLogTerms = 20;
/// rounds of the deflated count. A round's misread is a small part
/// of the order it reads (24 of 423 on WECC 240), so the order settles in two.
constexpr int kMaxBoxRounds = 4;

/// One edge of the boundary, traversed from t = 0 to t = 1: an arc of
/// radius r0 from th0 to th1, or a radial segment at th0 from r0 to r1.
struct Edge {
  bool arc;
  double r0, r1, th0, th1;
};

cd point(const Edge& e, double t) {
  if (e.arc) {
    const double th = e.th0 + (t * (e.th1 - e.th0));
    return {e.r0 * util::cosine(th), e.r0 * util::sine(th)};
  }
  const double r = e.r0 + (t * (e.r1 - e.r0));
  return {r * util::cosine(e.th0), r * util::sine(e.th0)};
}

/// The cell rule |F_b - F_a| <= eta min(|F_a|, |F_b|) on q = F_b / F_a.
/// Mantissas lie in [1/2, sqrt 2) in modulus, so an exponent gap above 2
/// puts |q| outside [2/3, 2], which the rule never accepts.
bool accepted(const ScaledComplex& a, const ScaledComplex& b) {
  const int gap = b.e - a.e;
  if (gap > 2 || gap < -2) {
    return false;
  }
  const cd q = ratio(b, a);
  const double q2 = util::norm2(q);
  return util::norm2(q - 1.0) <= kEta * kEta * (q2 < 1.0 ? q2 : 1.0);
}

/// The segment's signed crossing of the negative real axis, with
/// the closed upper half plane as "upper".
int crossing(const ScaledComplex& a, const ScaledComplex& b) {
  const bool up_a = a.m.imag() >= 0.0;
  const bool up_b = b.m.imag() >= 0.0;
  if (up_a == up_b) {
    return 0;
  }
  const double c = (a.m.real() * b.m.imag()) - (b.m.real() * a.m.imag());
  if (up_a) {
    return c > 0.0 ? 1 : 0;
  }
  return c < 0.0 ? -1 : 0;
}

struct Cell {
  double t0, t1;
  ScaledComplex f0, f1;
  int depth;
};

class Counter {
 public:
  Counter(const AnalyticFn& f, const Sector& s) : f_(f), s_(s) {}

  ScaledComplex eval(cd z) {
    if (++evaluations_ > kMaxEvaluations) {
      fail(z, "more calls of the counted function than the bound");
    }
    const ScaledComplex v = f_(z);
    if (is_zero(v)) {
      fail(z, "a zero on the boundary");
    }
    return v;
  }

  /// The edge's crossings, from n initial cells between its end values.
  int edge(const Edge& e, std::size_t n, ScaledComplex first, ScaledComplex last) {
    int turns = 0;
    ScaledComplex prev = first;
    for (std::size_t i = 0; i < n; ++i) {
      const double t1 = static_cast<double>(i + 1) / static_cast<double>(n);
      const ScaledComplex next = i + 1 == n ? last : eval(point(e, t1));
      turns += cell(e, {.t0 = static_cast<double>(i) / static_cast<double>(n),
                        .t1 = t1,
                        .f0 = prev,
                        .f1 = next,
                        .depth = 0});
      prev = next;
    }
    return turns;
  }

  [[nodiscard]] std::size_t evaluations() const {
    return evaluations_;
  }
  [[nodiscard]] cd moment() const {
    return moment_;
  }

  [[noreturn]] void fail(cd z, const std::string& why) const {
    throw SolverError(std::format(
        "refine sizing: sector [{:.6g}, {:.6g}] rad, |z| in [{:.9g}, {:.9g}]: {} at z = ({:.9g}, "
        "{:.9g})",
        s_.theta_a_rad, s_.theta_b_rad, s_.r_in, s_.r_out, why, z.real(), z.imag()));
  }

 private:
  /// Depth-first bisection of one cell; the crossings add in any order.
  int cell(const Edge& e, const Cell& start) {
    int turns = 0;
    std::size_t top = 0;
    stack_.at(top++) = start;
    while (top > 0) {  // bounded: kMaxDepth levels, kMaxEvaluations calls
      const Cell c = stack_.at(--top);
      if (accepted(c.f0, c.f1)) {
        turns += crossing(c.f0, c.f1);
        // The moment of the cell, z at the chord's middle times its log step.
        moment_ += 0.5 * (point(e, c.t0) + point(e, c.t1)) * log_near_one(ratio(c.f1, c.f0));
        continue;
      }
      const double tm = 0.5 * (c.t0 + c.t1);
      if (c.depth >= kMaxDepth) {
        fail(point(e, tm), "a floor cell fails the cell rule (a zero within it)");
      }
      const ScaledComplex fm = eval(point(e, tm));
      stack_.at(top++) = {.t0 = tm, .t1 = c.t1, .f0 = fm, .f1 = c.f1, .depth = c.depth + 1};
      stack_.at(top++) = {.t0 = c.t0, .t1 = tm, .f0 = c.f0, .f1 = fm, .depth = c.depth + 1};
    }
    return turns;
  }

  const AnalyticFn& f_;
  const Sector& s_;
  std::size_t evaluations_ = 0;
  cd moment_{};
  std::array<Cell, (2 * kMaxDepth) + 2> stack_{};
};

}  // namespace

cd log_near_one(cd q) {
  const cd v = util::divide(q - 1.0, q + 1.0);
  const cd v2 = v * v;
  cd power = v;
  cd sum{};
  for (int k = 0; k < kLogTerms; ++k) {
    sum += power / static_cast<double>((2 * k) + 1);
    power *= v2;
  }
  return 2.0 * sum;
}

cd zero_mean(const SectorCount& c) {
  if (c.zeros <= 0) {
    throw Error("zero_mean: needs a count above 0");
  }
  // moment / (2 pi j n) = -j moment / (2 pi n).
  const double scale = 1.0 / (2.0 * std::numbers::pi * static_cast<double>(c.zeros));
  return {c.moment.imag() * scale, -c.moment.real() * scale};
}

bool inside(const Sector& s, std::complex<double> z) {
  const double r2 = util::norm2(z);
  if (r2 < s.r_in * s.r_in || r2 > s.r_out * s.r_out) {
    return false;
  }
  const double ca = util::cosine(s.theta_a_rad);
  const double sa = util::sine(s.theta_a_rad);
  const double cb = util::cosine(s.theta_b_rad);
  const double sb = util::sine(s.theta_b_rad);
  return (ca * z.imag()) - (sa * z.real()) >= 0.0 && (z.real() * sb) - (z.imag() * cb) >= 0.0;
}

SectorCount winding_of(const AnalyticFn& f, const Sector& s, std::size_t samples_per_edge) {
  return winding_of(f, s,
                    std::array<std::size_t, 4>{samples_per_edge, samples_per_edge, samples_per_edge,
                                               samples_per_edge});
}

SectorCount winding_of(const AnalyticFn& f, const Sector& s,
                       const std::array<std::size_t, 4>& samples_per_edge) {
  if (!(s.theta_a_rad > -std::numbers::pi && s.theta_a_rad < s.theta_b_rad &&
        s.theta_b_rad - s.theta_a_rad < std::numbers::pi &&
        s.theta_b_rad < 2.0 * std::numbers::pi && s.r_in > 0.0 && s.r_in < s.r_out &&
        std::isfinite(s.r_out)) ||
      std::ranges::min(samples_per_edge) < 2) {
    throw Error(
        "count_zeros: a sector needs -pi < theta_a < theta_b < 2 pi, a width below pi, 0 < r_in < "
        "r_out and at least "
        "two samples per edge");
  }
  Counter k(f, s);
  const std::array<Edge, 4> edges = {
      Edge{.arc = true, .r0 = s.r_out, .r1 = s.r_out, .th0 = s.theta_a_rad, .th1 = s.theta_b_rad},
      Edge{.arc = false, .r0 = s.r_out, .r1 = s.r_in, .th0 = s.theta_b_rad, .th1 = s.theta_b_rad},
      Edge{.arc = true, .r0 = s.r_in, .r1 = s.r_in, .th0 = s.theta_b_rad, .th1 = s.theta_a_rad},
      Edge{.arc = false, .r0 = s.r_in, .r1 = s.r_out, .th0 = s.theta_a_rad, .th1 = s.theta_a_rad}};
  std::array<ScaledComplex, 4> corner{};
  for (std::size_t i = 0; i < 4; ++i) {
    corner.at(i) = k.eval(point(edges.at(i), 0.0));
  }
  int winding = 0;
  for (std::size_t i = 0; i < 4; ++i) {
    winding += k.edge(edges.at(i), samples_per_edge.at(i), corner.at(i), corner.at((i + 1) % 4));
  }
  return {.zeros = winding, .evaluations = k.evaluations(), .moment = k.moment()};
}

std::array<std::size_t, 4> cells_no_longer_than_shortest_edge(const Sector& s,
                                                              std::size_t samples_per_edge) {
  const double width_rad = s.theta_b_rad - s.theta_a_rad;
  const double ray = s.r_out - s.r_in;
  const std::array<double, 4> length{s.r_out * width_rad, ray, s.r_in * width_rad, ray};
  const double shortest = std::ranges::min(length);
  if (!(shortest > 0.0)) {
    throw Error("cells_no_longer_than_shortest_edge: a sector needs edges of positive length");
  }
  std::array<std::size_t, 4> out{};
  for (std::size_t i = 0; i < 4; ++i) {
    const double cells = std::ceil(length.at(i) / shortest);
    if (!(cells <= static_cast<double>(kMaxEvaluations))) {
      throw SolverError(std::format(
          "refine sizing: sector [{:.6g}, {:.6g}] rad, |z| in [{:.9g}, {:.9g}] is too thin for "
          "cells no longer than its shortest edge within the bound of {} calls",
          s.theta_a_rad, s.theta_b_rad, s.r_in, s.r_out, kMaxEvaluations));
    }
    out.at(i) = std::max(samples_per_edge, static_cast<std::size_t>(cells));
  }
  return out;
}

BoxOrder box_order(const DeflatedFn& f, const Sector& s, std::size_t samples_per_edge,
                   std::size_t confirm_samples) {
  BoxOrder out;
  out.first = winding_of([&f](cd z) { return f(z, 0); }, s, samples_per_edge).zeros;
  out.order = out.first;
  for (; out.rounds < kMaxBoxRounds; ++out.rounds) {  // bounded: kMaxBoxRounds
    const int j = out.order;
    const int left = winding_of([&f, j](cd z) { return f(z, j); }, s, confirm_samples).zeros;
    if (left == 0) {
      return out;
    }
    out.order += left;
  }
  throw SolverError(std::format(
      "refine sizing: sector [{:.6g}, {:.6g}] rad, |z| in [{:.9g}, {:.9g}]: the order read on the "
      "box does not settle in {} rounds (first {}, last {})",
      s.theta_a_rad, s.theta_b_rad, s.r_in, s.r_out, kMaxBoxRounds, out.first, out.order));
}

SectorCount count_zeros(const AnalyticFn& f, const Sector& s, std::size_t samples_per_edge) {
  const SectorCount c = winding_of(f, s, samples_per_edge);
  if (c.zeros < 0) {
    Counter k(f, s);
    k.fail(cd{s.r_out * util::cosine(s.theta_a_rad), s.r_out * util::sine(s.theta_a_rad)},
           std::format("a negative winding {} (a pole inside)", c.zeros));
  }
  return c;
}

}  // namespace dommel::emt::detail
