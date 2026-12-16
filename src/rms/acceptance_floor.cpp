#include "rms/acceptance_floor.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

namespace dommel::rms::detail {

// Spans the caller sized together are indexed with operator[].
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

double max_row_terms(const Network& net) {
  std::vector<std::size_t> per_row(net.size(), 0);
  for (std::size_t e = 0; e < net.entry_count(); ++e) {
    ++per_row[static_cast<std::size_t>(net.entry(e).row)];
  }
  const std::size_t most = per_row.empty() ? 0 : std::ranges::max(per_row);
  return (2.0 * static_cast<double>(most)) + 2.0;
}

void row_weights(const Network& net, std::span<const Complex> v_pu, std::span<const Complex> i_pu,
                 std::span<const double> noise_pu, double row_terms, std::span<double> g) {
  const std::size_t n = v_pu.size();
  const emt::detail::CscPattern& p = net.pattern();
  const std::span<const double> y = net.values();
  std::ranges::fill(g, 0.0);
  for (std::size_t c = 0; c < 2 * n; ++c) {
    const double xc = std::abs(c < n ? v_pu[c].real() : v_pu[c - n].imag());
    const auto end = static_cast<std::size_t>(p.col_ptr[c + 1]);
    for (auto k = static_cast<std::size_t>(p.col_ptr[c]); k < end; ++k) {
      g[static_cast<std::size_t>(p.row_idx[k])] += std::abs(y[k]) * xc;
    }
  }
  const double gamma = 2.0 * row_terms * kUnitRoundoff;
  for (std::size_t i = 0; i < n; ++i) {
    g[i] = (gamma * (g[i] + std::abs(i_pu[i].real()))) + noise_pu[i];
    g[i + n] = (gamma * (g[i + n] + std::abs(i_pu[i].imag()))) + noise_pu[i];
  }
}

namespace {

/// x <- diag(s) J^{-T} x, the matrix B whose 1-norm is estimated.
void apply_b(emt::detail::SparseLu& lu, std::span<const double> s, std::span<double> x) {
  lu.solve_transposed(x);
  for (std::size_t i = 0; i < x.size(); ++i) {
    x[i] *= s[i];
  }
}

/// x <- B^T x = J^{-1} diag(s) x.
void apply_bt(emt::detail::SparseLu& lu, std::span<const double> s, std::span<double> x) {
  for (std::size_t i = 0; i < x.size(); ++i) {
    x[i] *= s[i];
  }
  lu.solve(x);
}

double norm1(std::span<const double> x) {
  double sum = 0.0;
  for (const double xi : x) {
    sum += std::abs(xi);
  }
  return sum;
}

/// The first index of the largest |x_i| (BLAS IDAMAX).
std::size_t argmax_abs(std::span<const double> x) {
  std::size_t j = 0;
  for (std::size_t i = 1; i < x.size(); ++i) {
    if (std::abs(x[i]) > std::abs(x[j])) {
      j = i;
    }
  }
  return j;
}

/// sign(v) (+1 at 0, DLACN2's rule) into `sign`; returns whether it was
/// already `sign` (DLACN2's repeated sign vector).
bool take_signs(std::span<const double> v, std::span<double> sign) {
  bool repeated = true;
  for (std::size_t i = 0; i < v.size(); ++i) {
    const double si = v[i] >= 0.0 ? 1.0 : -1.0;
    repeated = repeated && si == sign[i];
    sign[i] = si;
  }
  return repeated;
}

/// DLACN2's final stage: x_i = (-1)^i (1 + i / (n - 1)) for i = 0 .. n - 1,
/// whose 2 ||B x||_1 / (3 n) bounds the estimate from below for matrices
/// the iteration misjudges.
double alternating_estimate(emt::detail::SparseLu& lu, std::span<const double> s,
                            std::span<double> x) {
  const auto n = static_cast<double>(x.size());
  double alt = 1.0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    x[i] = alt * (1.0 + (static_cast<double>(i) / (n - 1.0)));
    alt = -alt;
  }
  apply_b(lu, s, x);
  return 2.0 * norm1(x) / (3.0 * n);
}

}  // namespace

double inverse_norm_estimate(emt::detail::SparseLu& lu, std::span<const double> s,
                             std::span<double> x, std::span<double> v, std::span<double> sign) {
  const auto n = static_cast<double>(x.size());
  std::ranges::fill(x, 1.0 / n);
  apply_b(lu, s, x);
  double est = norm1(x);
  (void)take_signs(x, sign);
  std::ranges::copy(sign, x.begin());
  apply_bt(lu, s, x);
  std::size_t j = argmax_abs(x);
  // DLACN2's main loop, iterations 2 .. kNormEstimateIterations.
  for (int iter = 2;; ++iter) {
    std::ranges::fill(x, 0.0);
    x[j] = 1.0;
    apply_b(lu, s, x);
    std::ranges::copy(x, v.begin());
    const double est_old = est;
    est = norm1(v);
    if (take_signs(v, sign) || est <= est_old) {
      // Both are norms ||B e_j||_1, lower bounds of ||B||_1; DLACN2 keeps
      // the last, the larger is as valid.
      est = std::max(est, est_old);
      break;
    }
    std::ranges::copy(sign, x.begin());
    apply_bt(lu, s, x);
    const std::size_t j_last = j;
    j = argmax_abs(x);
    if (x[j_last] == std::abs(x[j]) || iter >= kNormEstimateIterations) {
      break;
    }
  }
  return std::max(est, alternating_estimate(lu, s, x));
}

double weight_ratio(std::span<const double> g, std::span<const double> s) {
  double ratio = 0.0;
  for (std::size_t q = 0; q < g.size(); ++q) {
    if (s[q] > 0.0) {
      ratio = std::max(ratio, g[q] / s[q]);
    } else if (g[q] > 0.0) {
      return std::numeric_limits<double>::infinity();
    }
  }
  return ratio;
}

double residual_bound_pu(double jacobian_norm, double row_terms, std::span<const Complex> v_pu) {
  double v_max = 0.0;
  for (const Complex& v : v_pu) {
    v_max = std::max({v_max, std::abs(v.real()), std::abs(v.imag())});
  }
  return (kJacobianRelErr * jacobian_norm * kNewtonTolPu) +
         (2.0 * row_terms * kUnitRoundoff * jacobian_norm * v_max);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

}  // namespace dommel::rms::detail
