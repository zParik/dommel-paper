#include "control/wecc_blocks.hpp"

#include "dommel/errors.hpp"

#include "emt/grid_time.hpp"
#include "stl/operators.hpp"
#include "util/finite_checks.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <span>
#include <string>
#include <string_view>

namespace dommel::control::wecc {

namespace {

[[noreturn]] void fail(std::string_view model, const std::string& reason) {
  throw NetlistError(std::string(model) + ": " + reason);
}

}  // namespace

void throw_nan_step_bounds() {
  throw Error(
      "wecc: a NaN rate-limit bound over a step (an infinite rate times a step of "
      "zero length outside step_limits)");
}

double ramp_step(double y, double u, const Limits& rate, double dt_s) {
  return y + clamp(u - y, require_step_bounds(step_limits(rate, dt_s)));
}

void require_within(double v, const NamedRange& r, std::string_view model, std::string_view what) {
  if (!(v >= r.lo - kLimitTolPu && v <= r.hi + kLimitTolPu)) {
    throw SolverError(std::format("{}: {} is {}, outside [{}, {}] = [{}, {}]", model, what, v,
                                  r.lo_name, r.hi_name, r.lo, r.hi));
  }
}

void require_finite(double v, std::string_view model, std::string_view name) {
  if (!std::isfinite(v)) {
    fail(model, std::format("{} must be finite, got {}", name, v));
  }
}

void require_all_finite(std::span<const NamedValue> fields, std::string_view model) {
  for (const NamedValue& f : fields) {
    require_finite(f.value, model, f.name);
  }
}

void require_nonnegative(double v, std::string_view model, std::string_view name) {
  if (!util::is_nonnegative_finite(v)) {
    fail(model, std::format("{} must be >= 0, got {}", name, v));
  }
}

void require_positive(double v, std::string_view model, std::string_view name) {
  if (!util::is_positive_finite(v)) {
    fail(model, std::format("{} must be > 0, got {}", name, v));
  }
}

void require_below(double lo, double hi, std::string_view model, std::string_view lo_name,
                   std::string_view hi_name) {
  if (!(lo < hi)) {
    fail(model, std::format("{} must be below {}, got {} and {}", lo_name, hi_name, lo, hi));
  }
}

void require_deadband(double d1, double d2, std::string_view model, std::string_view d1_name,
                      std::string_view d2_name) {
  if (!(d1 <= 0.0) || !(d2 >= 0.0)) {
    fail(model,
         std::format("{} must be <= 0 and {} >= 0, got {} and {}", d1_name, d2_name, d1, d2));
  }
}

// The table code indexes below `size`, which require_vdl bounded by the
// array's extent.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

double vdl_value(const VdlCurve& c, double x) {
  const auto& pt = c.points;
  if (x <= pt[0][0]) {
    return pt[0][1];
  }
  for (std::size_t k = 0; k + 1 < c.size; ++k) {
    if (x < pt[k + 1][0]) {
      const double slope = (pt[k + 1][1] - pt[k][1]) / (pt[k + 1][0] - pt[k][0]);
      return pt[k][1] + (slope * (x - pt[k][0]));
    }
  }
  return pt[c.size - 1][1];  // x >= v_m
}

void require_vdl(const VdlCurve& c, bool nonnegative_current, std::string_view model,
                 std::string_view name) {
  if (c.size < 2 || c.size > kVdlMaxPoints) {
    fail(model, std::format("{} needs 2 to {} points, got {}", name, kVdlMaxPoints, c.size));
  }
  for (std::size_t k = 0; k < c.size; ++k) {
    const double v = c.points[k][0];
    const double i = c.points[k][1];
    if (!std::isfinite(v) || !std::isfinite(i)) {
      fail(model, std::format("{} point {} must be finite, got ({}, {})", name, k + 1, v, i));
    }
    if (k > 0 && !(c.points[k - 1][0] < v)) {
      fail(model, std::format("{} point {}: voltage {} must exceed the previous point's {}", name,
                              k + 1, v, c.points[k - 1][0]));
    }
    if (nonnegative_current && i < 0.0) {
      fail(model, std::format("{} point {}: current must be >= 0, got {}", name, k + 1, i));
    }
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

double deadline(double start_s, double t_s, double h_s) {
  return start_s + (static_cast<double>(stl::duration_samples(t_s, h_s)) * h_s);
}

bool reached(double t_s, double deadline_s, double h_s) {
  const double tolerance =
      std::max(emt::detail::kOffGridToleranceOfStep * h_s,
               emt::detail::kOffGridToleranceUlps * emt::detail::ulp(deadline_s));
  return t_s >= deadline_s - tolerance;
}

}  // namespace dommel::control::wecc
