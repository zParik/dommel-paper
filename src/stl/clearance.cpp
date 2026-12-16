#include "stl/clearance.hpp"

#include "emt/grid_time.hpp"
#include "protection/transducer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::stl {

std::size_t Clearance::bytes(std::size_t n_w, std::size_t n_f, std::size_t n_r) {
  return static_cast<std::size_t>(protection::AngleTrend::bytes(n_w)) +
         ((n_f + n_r + 1) * sizeof(double)) + ((n_w + 1) * sizeof(std::uint8_t));
}

std::optional<ClearanceUnits> clearance_units(double clearance_s, double h_s, std::size_t per_h) {
  const std::optional<std::size_t> n_x = emt::detail::whole_multiple(clearance_s, h_s);
  if (per_h == 0 || !n_x || *n_x % per_h != 0) {
    return std::nullopt;
  }
  return ClearanceUnits{.n_x = *n_x, .units = *n_x / per_h};
}

double Clearance::tolerance_rad(double f0_hz, double t_r_s) {
  const double t_f_s = static_cast<double>(protection::kFrequencyWindowCycles) / f0_hz;
  return std::numbers::pi * t_f_s * t_r_s * kRfeLimitHzPerS / 2.0;
}

void Clearance::reset(ClearanceSetup setup) {
  setup_ = std::move(setup);
  trend_.reset(setup_.n_w);
  const double span_s = static_cast<double>(setup_.n_r) * setup_.step_s;
  // The transducer's own 1 / (2 pi T_f) and the quotient's span,
  // so that the signed sum is r minus the trend's RoCoF in r's arithmetic.
  scale_ = protection::WindowAngleFrequency(setup_.f0_hz).hz_per_rad() / span_s;
  e_tol_ = tolerance_rad(setup_.f0_hz, span_s);
  d_.assign(setup_.n_f + setup_.n_r + 1, kNotEvaluated);
  scored_.assign(setup_.n_w + 1, 0);
  searches_.assign(setup_.faults.size(), ClearanceSearch{});
  last_j_ = 0;
  started_ = false;
  last_residual_.reset();
  last_bound_.reset();
  counts_ = {};
  e_max_rest_rad_ = 0.0;
  e_max_rest_at_ = 0;
  rest_not_evaluated_ = 0;
  largest_ = {};
  bounded_ = 0;
  not_bounded_ = 0;
}

// Per-sample code below indexes with operator[]: every index is a position
// modulo a size reset() fixed, or a fault below the count it fixed.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

bool Clearance::scored(std::size_t j) const {
  if (j < setup_.first || j > setup_.last) {
    return false;
  }
  return std::ranges::none_of(setup_.excluded,
                              [j](const Tree::Interval& i) { return j >= i.lo && j <= i.hi; });
}

std::optional<std::size_t> Clearance::span_of(std::size_t node) const {
  for (std::size_t i = 0; i < setup_.faults.size(); ++i) {
    const ClearanceFault& f = setup_.faults[i];
    const std::size_t lo = f.k_c + setup_.n_c;
    if (f.cleared && node > lo && node <= lo + setup_.n_f) {
      return i;
    }
  }
  return std::nullopt;
}

// A common-grid node of the record's range whose window reads no input of
// a fault's own span (t_on - W, t_c + T_c] and lies past its search span.
bool Clearance::counted_elsewhere(std::size_t node) const {
  if (node < setup_.first || node > setup_.last) {
    return false;
  }
  return std::ranges::none_of(setup_.faults, [&](const ClearanceFault& f) {
    const bool after_onset = node + setup_.n_w > f.k_on;
    return after_onset && (!f.cleared || node <= f.k_c + setup_.n_c + setup_.n_f);
  });
}

// The read set of the edge's first changed input sample e + 1: node k reads
// Phi_k .. Phi_{k + n_W} and Phi_i the input i - N_c .. i, so k reads e + 1
// when k + n_W >= e + 1 and k <= e + 1 + N_c (written without a
// subtraction, so a node near t = 0 needs no clamp).
bool Clearance::in_edge_class(std::size_t node) const {
  return std::ranges::any_of(setup_.attack_edges, [&](std::size_t e) {
    const std::size_t changed = e + 1;
    return node + setup_.n_w >= changed && node <= changed + setup_.n_c;
  });
}

void Clearance::count(double e, std::size_t node, bool in_span) {
  if (!(e > e_tol_)) {
    return;
  }
  if (in_edge_class(node)) {
    ++counts_.edge;
  } else if (in_span) {
    ++counts_.span;
  } else {
    ++counts_.rest;
  }
}

void Clearance::evaluate(std::size_t node) {
  const std::optional<std::size_t> span = span_of(node);
  const std::size_t slot = node % d_.size();
  if (!span && node % setup_.stride != 0) {
    d_[slot] = kNotEvaluated;
    last_residual_.reset();
    return;
  }
  last_residual_ = trend_.residual();
  d_[slot] = last_residual_ ? *last_residual_ : kNotEvaluated;
  if (span) {
    ClearanceSearch& s = searches_[*span];
    if (!last_residual_) {
      ++s.not_evaluated;
      return;
    }
    const double e = std::abs(*last_residual_);
    if (e > s.e_max_rad) {
      s.e_max_rad = e;
      s.e_max_at = node;
    }
    if (e > e_tol_) {
      s.tau_last = node;
    }
    count(e, node, true);
    return;
  }
  if (!counted_elsewhere(node)) {
    return;
  }
  if (!last_residual_) {
    ++rest_not_evaluated_;
    return;
  }
  const double e = std::abs(*last_residual_);
  if (e > e_max_rest_rad_) {
    e_max_rest_rad_ = e;
    e_max_rest_at_ = node;
  }
  count(e, node, false);
}

// The leak identity at the scored instant
// t, from its four nodes' d.
void Clearance::bound(std::size_t t) {
  last_bound_.reset();
  if (scored_[t % scored_.size()] == 0) {
    return;
  }
  const std::size_t back = setup_.n_f + setup_.n_r;
  if (t < back) {
    ++not_bounded_;
    return;
  }
  const double d0 = d_[t % d_.size()];
  const double d1 = d_[(t - setup_.n_f) % d_.size()];
  const double d2 = d_[(t - setup_.n_r) % d_.size()];
  const double d3 = d_[(t - back) % d_.size()];
  if (std::isnan(d0) || std::isnan(d1) || std::isnan(d2) || std::isnan(d3)) {
    ++not_bounded_;
    return;
  }
  const LeakBound b{
      .instant = t,
      .bound_hz_per_s = (((std::abs(d0) + std::abs(d1)) + std::abs(d2)) + std::abs(d3)) * scale_,
      .signed_hz_per_s = (((d0 - d1) - d2) + d3) * scale_};
  last_bound_ = b;
  ++bounded_;
  if (bounded_ == 1 || b.bound_hz_per_s > largest_.bound_hz_per_s) {
    largest_ = b;
  }
}

void Clearance::sample(std::size_t j, double d_psi_rad, bool formed, bool r_formed) {
  if (j == 0) {
    trend_.fill(formed);
  } else {
    trend_.push(d_psi_rad, formed);
  }
  scored_[j % scored_.size()] = (r_formed && scored(j)) ? 1 : 0;
  last_j_ = j;
  started_ = true;
  if (j < setup_.n_w) {
    last_residual_.reset();
    last_bound_.reset();
    return;
  }
  const std::size_t node = j - setup_.n_w;
  evaluate(node);
  bound(node);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

ClearanceSearch Clearance::search(std::size_t i) const {
  ClearanceSearch s = searches_.at(i);
  const ClearanceFault& f = setup_.faults.at(i);
  if (!f.cleared) {
    return s;
  }
  const std::size_t lo = f.k_c + setup_.n_c;
  const std::size_t hi = lo + setup_.n_f;
  // The nodes after the last one sample() evaluated, j - n_W.
  const std::size_t done = (started_ && last_j_ >= setup_.n_w) ? last_j_ - setup_.n_w : 0;
  const bool none_done = !started_ || last_j_ < setup_.n_w;
  const std::size_t from = none_done ? lo : std::max(lo, done);
  if (hi > from) {
    s.not_evaluated += hi - from;
  }
  return s;
}

std::optional<std::size_t> Clearance::clearance_steps(std::size_t i) const {
  const ClearanceFault& f = setup_.faults.at(i);
  const ClearanceSearch s = search(i);
  if (!f.cleared || s.not_evaluated != 0) {
    return std::nullopt;
  }
  if (!s.tau_last) {
    return 1;
  }
  return ((*s.tau_last - (f.k_c + setup_.n_c)) / setup_.samples_per_h) + 1;
}

std::string Clearance::fault_note(std::string_view label, std::size_t i) const {
  const ClearanceFault& f = setup_.faults.at(i);
  const double s = setup_.step_s;
  const std::string head =
      std::format("{}: the clearance criterion for the fault cleared at t_c = {:.15g} s", label,
                  emt::detail::grid_time(f.k_c, s));
  if (!f.cleared) {
    return std::format("{}: not cleared within the run, so no search span", head);
  }
  const ClearanceSearch r = search(i);
  const std::string last =
      r.tau_last ? std::format("tau_last = {:.15g} s", emt::detail::grid_time(*r.tau_last, s))
                 : std::string("no node above e_tol in the search span");
  const std::optional<std::size_t> m = clearance_steps(i);
  const std::size_t per_h = setup_.samples_per_h;
  const std::size_t cap = setup_.n_f / per_h;
  const double h_s = emt::detail::grid_time(per_h, s);
  std::string t_x;
  if (!m) {
    t_x = std::format(
        "T_x undetermined: {} nodes of the search span not evaluated (a masked or ambiguous "
        "increment in the window, or within W of the run's end)",
        r.not_evaluated);
  } else if (*m > cap) {
    t_x = std::format("T_x = {} H of {:.15g} s breaks the cap T_x,max = T_f = {} H", *m, h_s, cap);
  } else {
    t_x = std::format("T_x = {} H of {:.15g} s = {:.15g} s", *m, h_s,
                      emt::detail::grid_time(*m * per_h, s));
  }
  return std::format(
      "{}: search span ({:.15g}, {:.15g}] s, {}, {}; largest e there {:.6g} rad at {:.15g} s", head,
      emt::detail::grid_time(f.k_c + setup_.n_c, s),
      emt::detail::grid_time(f.k_c + setup_.n_c + setup_.n_f, s), last, t_x, r.e_max_rad,
      emt::detail::grid_time(r.e_max_at, s));
}

std::vector<std::string> Clearance::notes(std::string_view label) const {
  std::vector<std::string> out;
  out.reserve(setup_.faults.size() + 1);
  for (std::size_t i = 0; i < setup_.faults.size(); ++i) {
    out.push_back(fault_note(label, i));
  }
  const double s = setup_.step_s;
  // The forward cubic over W samples,
  // e_tol.
  out.push_back(std::format(
      "{}: the clearance criterion found e above e_tol at {} nodes of "
      "the search spans, {} in the read set [e + s - W, e + s + T_c] of a perturbation window's "
      "edge e and {} at the other common-grid nodes of the range, which leave out each fault's "
      "own (t_on - W, t_c + T_c] (largest e there {:.6g} rad at {:.15g} s; {} nodes there not "
      "evaluated); the bound on the instant's slope is at most {:.6g} Hz/s, at {:.15g} s, over the "
      "{} "
      "scored instants whose four nodes were evaluated ({} scored instants not bounded)",
      label, counts_.span, counts_.edge, counts_.rest, e_max_rest_rad_,
      emt::detail::grid_time(e_max_rest_at_, s), rest_not_evaluated_, largest_.bound_hz_per_s,
      emt::detail::grid_time(largest_.instant, s), bounded_, not_bounded_));
  return out;
}

}  // namespace dommel::stl
