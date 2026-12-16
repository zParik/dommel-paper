#include "dommel/waveform.hpp"

#include "dommel/errors.hpp"

#include "emt/grid_time.hpp"
#include "util/elementary.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <numbers>
#include <string>

namespace dommel {

namespace {

// Helper to build a std::visit overload set from a list of lambdas.
template <class... Ts>
struct Overloaded : Ts... {
  using Ts::operator()...;
};
template <class... Ts>
Overloaded(Ts...) -> Overloaded<Ts...>;

double evaluate_pwl(const Pwl& p, double t) {
  const auto& pts = p.points;
  // First point whose time is strictly greater than t.
  auto it = std::ranges::upper_bound(pts, t, {}, &std::pair<double, double>::first);
  if (it == pts.begin()) {
    return pts.front().second;  // before the first point: hold the first value
  }
  if (it == pts.end()) {
    return pts.back().second;  // after the last point: hold the last value
  }
  const auto prev = std::prev(it);
  const double t0 = prev->first;
  const double t1 = it->first;
  const double y0 = prev->second;
  const double y1 = it->second;
  return y0 + (y1 - y0) * (t - t0) / (t1 - t0);
}

// Left limit at t: first point whose time is >= t, so a vertical pair at t
// resolves to its first (pre-jump) value. A point exactly at t returns its
// value as stored (not re-interpolated, which could round it by an ulp and
// make a continuous PWL look discontinuous there).
double evaluate_pwl_left(const Pwl& p, double t) {
  const auto& pts = p.points;
  auto it = std::ranges::lower_bound(pts, t, {}, &std::pair<double, double>::first);
  if (it == pts.begin()) {
    return pts.front().second;
  }
  if (it == pts.end()) {
    return pts.back().second;
  }
  if (it->first == t) {
    return it->second;
  }
  const auto prev = std::prev(it);
  const double t0 = prev->first;
  const double t1 = it->first;
  const double y0 = prev->second;
  const double y1 = it->second;
  return y0 + (y1 - y0) * (t - t0) / (t1 - t0);
}

}  // namespace

double evaluate_left(const Waveform& w, double t, BeforeStart before) {
  if (t <= 0.0 && before == BeforeStart::Zero) {
    return 0.0;
  }
  // The formula's own left limit (for t <= 0 only under BeforeStart::Formula).
  return std::visit(
      Overloaded{
          [](const Dc& d) { return d.value; },
          [t](const Step& s) { return t > s.t0 ? s.amplitude : 0.0; },
          [t](const Sine& s) {
            return s.amplitude * util::sine(2.0 * std::numbers::pi * s.freq_hz * t + s.phase_rad) +
                   s.offset;
          },
          [t](const Ramp& r) { return t > r.t0 ? r.slope * (t - r.t0) : 0.0; },
          [t](const Pwl& p) { return evaluate_pwl_left(p, t); },
      },
      w);
}

double evaluate(const Waveform& w, double t) {
  return std::visit(
      Overloaded{
          [](const Dc& d) { return d.value; },
          [t](const Step& s) { return t >= s.t0 ? s.amplitude : 0.0; },
          [t](const Sine& s) {
            return s.amplitude * util::sine(2.0 * std::numbers::pi * s.freq_hz * t + s.phase_rad) +
                   s.offset;
          },
          [t](const Ramp& r) { return t >= r.t0 ? r.slope * (t - r.t0) : 0.0; },
          [t](const Pwl& p) { return evaluate_pwl(p, t); },
      },
      w);
}

std::vector<double> discontinuities(const Waveform& w, double t_end, BeforeStart before) {
  std::vector<double> result;
  auto add = [&result, t_end](double t) {
    if (t >= 0.0 && t <= t_end) {
      result.push_back(t);
    }
  };
  // t = 0 is a jump exactly when the value there differs from the left
  // limit under `before`. From the zero state (BeforeStart::Zero) that is
  // whenever the value is nonzero (a Step or Ramp with t0 < 0, a Sine with a
  // nonzero phase or offset, a PWL whose value at 0 -- held from its first
  // point if that is later -- is nonzero). When the formula already ran
  // before 0 (BeforeStart::Formula) it is only a Step with t0 == 0 or a PWL
  // vertical pair at 0 (the latter also listed by the PWL scan below).
  if (evaluate(w, 0.0) != evaluate_left(w, 0.0, before)) {
    add(0.0);
  }
  std::visit(Overloaded{
                 [](const Dc&) {},
                 [&](const Step& s) {
                   if (s.amplitude != 0.0 && s.t0 > 0.0) {
                     add(s.t0);
                   }
                 },
                 [](const Sine&) {},
                 [](const Ramp&) {},
                 [&](const Pwl& p) {
                   // Only interior vertical pairs: the value is held before the
                   // first point, so the first point itself is no jump.
                   const auto& pts = p.points;
                   for (std::size_t i = 1; i < pts.size(); ++i) {
                     if (pts.at(i).first == pts.at(i - 1).first) {
                       add(pts.at(i).first);
                     }
                   }
                 },
             },
             w);
  emt::detail::sorted_unique(result);
  return result;
}

void validate(const Waveform& w, std::string_view owner) {
  auto finite = [owner](double value, std::string_view what) {
    if (!std::isfinite(value)) {
      throw NetlistError(std::string(owner) + ": waveform " + std::string(what) +
                         " must be finite");
    }
  };
  std::visit(Overloaded{
                 [&](const Dc& d) { finite(d.value, "value"); },
                 [&](const Step& s) {
                   finite(s.amplitude, "amplitude");
                   finite(s.t0, "t0");
                 },
                 [&](const Sine& s) {
                   finite(s.amplitude, "amplitude");
                   finite(s.freq_hz, "freq_hz");
                   finite(s.phase_rad, "phase_rad");
                   finite(s.offset, "offset");
                 },
                 [&](const Ramp& r) {
                   finite(r.slope, "slope");
                   finite(r.t0, "t0");
                 },
                 [&](const Pwl& p) {
                   const auto& pts = p.points;
                   if (pts.empty()) {
                     throw NetlistError(std::string(owner) +
                                        ": PWL waveform must have at least one point");
                   }
                   // Checked first: a NaN time never compares equal, so the
                   // repeated-time scan below would not advance past it.
                   for (const auto& [t, value] : pts) {
                     finite(t, "PWL time");
                     finite(value, "PWL value");
                   }
                   for (std::size_t i = 1; i < pts.size(); ++i) {
                     if (pts.at(i).first < pts.at(i - 1).first) {
                       throw NetlistError(std::string(owner) +
                                          ": PWL waveform times must be nondecreasing");
                     }
                   }
                   std::size_t i = 0;
                   while (i < pts.size()) {
                     std::size_t j = i;
                     while (j < pts.size() && pts.at(j).first == pts.at(i).first) {
                       ++j;
                     }
                     if (j - i > 2) {
                       throw NetlistError(std::string(owner) +
                                          ": PWL waveform time repeated more than twice");
                     }
                     i = j;
                   }
                 },
             },
             w);
}

}  // namespace dommel
