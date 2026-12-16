#include "emt/refine_policy.hpp"

#include "dommel/errors.hpp"

#include "emt/grid_time.hpp"
#include "emt/refine_rectified.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>

namespace dommel::emt::detail {

using cd = std::complex<double>;

double power_by_squaring(double x, std::size_t n) {
  double out = 1.0;
  double sq = x;
  while (n > 0) {  // bounded: one pass per bit of n
    if ((n & 1U) != 0) {
      out *= sq;
    }
    sq *= sq;
    n >>= 1U;
  }
  return out;
}

namespace {

/// The decay search's ceiling: 2^40 steps, beyond any run's length.
constexpr int kMaxDoublings = 40;
/// The largest ratio the rule looks for before it calls a mode
/// unresolvable (r_need beyond r_cap is routed).
constexpr unsigned kMaxRatio = 1U << 20U;
/// 2^41: twice the decay search's ceiling of 2^40 steps.
constexpr double kTwoPow41 = 2199023255552.0;
/// Bisection steps of the low-frequency bound (a bound on the loop; 200
/// halvings take any double interval to its last bit).
constexpr int kBisections = 200;

/// |z(h / r)|^r: the decay per h step of mode s run at h / r.
double decay_per_step(cd s, double h_s, unsigned r) {
  const double z_abs = util::magnitude(bilinear_zero(s, h_s / static_cast<double>(r)));
  return power_by_squaring(z_abs, r);
}

/// eps(x) <= x^2 / 12 at x = w h / r.
double eps_bound(double w_rad_s, double h_s, unsigned r) {
  const double x = w_rad_s * h_s / static_cast<double>(r);
  return x * x / 12.0;
}

struct Need {
  unsigned r = 1;
  std::size_t n_eta = 0;
  bool undamped = false;  // no ratio gives a finite N_eta
};

/// The smallest power-of-two r meeting the drift and phase bounds
/// for one mode, and its N_eta at that r; r = kMaxRatio when none does;
/// undamped when no r gives a finite N_eta (the ring outlives 2^40 steps, so
/// the mode's probes stay undecided to the run's end).
Need need_of(const ExcitedMode& m, double h_s, const PolicyConstants& k) {
  const double gamma = m.ga_over_b / k.eta;
  const double w = 2.0 * std::numbers::pi * m.mode.f_hz;
  // Every ratio decays per h by at most sigma h, and N_eta >= (1 - 1/Gamma)
  // zeta / (1 - zeta) (ln x >= 1 - 1/x, -ln zeta <= (1 - zeta) / zeta); below
  // this sigma h the ring outlives 2^40 steps, and |z(h/r)| would round to 1
  // or to 1 - ulp, whose powers would fake a decay.
  if (m.mode.sigma_1_s * h_s * kTwoPow41 < 1.0 - (1.0 / gamma)) {
    return {.r = 1, .n_eta = 0, .undamped = true};
  }
  bool finite = false;
  for (unsigned r = 1; r < kMaxRatio; r *= 2U) {  // bounded: 20 doublings
    const std::size_t n = steps_to_decay(decay_per_step(m.mode.s, h_s, r), gamma);
    if (n == std::numeric_limits<std::size_t>::max()) {
      continue;
    }
    finite = true;
    const bool s1 = drift_rad(w, h_s, n, r) <= k.phi_a_rad;
    const bool s3 =
        m.ga_over_b * eps_bound(w, h_s, r) * w / (std::numbers::e * m.mode.sigma_1_s) <= k.beta;
    if (s1 && s3) {
      return {.r = r, .n_eta = n, .undamped = false};
    }
  }
  return finite ? Need{.r = kMaxRatio, .n_eta = 0, .undamped = false}
                : Need{.r = 1, .n_eta = 0, .undamped = true};
}

/// rho_r, the largest |z(h / r)| among the mode and its pairs' near
/// members, and zeta = rho_r^r, the envelope's decay per h step.
struct SecularDecay {
  double rho = 0.0;
  double zeta = 0.0;
};

SecularDecay secular_decay(const ExcitedMode& m, double h_s, unsigned r) {
  const double h_r = h_s / static_cast<double>(r);
  double rho = util::magnitude(bilinear_zero(m.mode.s, h_r));
  for (const cd s : m.convolved) {
    rho = std::max(rho, util::magnitude(bilinear_zero(s, h_r)));
  }
  return {.rho = rho, .zeta = power_by_squaring(rho, r)};
}

/// sigma* = min(sigma_k, -Re s_n) over the pairs [1/s].
double secular_sigma(const ExcitedMode& m) {
  double sigma = m.mode.sigma_1_s;
  for (const cd s : m.convolved) {
    sigma = std::min(sigma, -s.real());
  }
  return sigma;
}

/// need_of with the secular term: the horizon of steps_to_decay_secular
/// at the envelope's decay, the drift bound at w* and the phase bound with the
/// secular peak 4 b eps w / (e^2 sigma^2).
Need need_of_secular(const ExcitedMode& m, double h_s, const PolicyConstants& k) {
  const double w = convolved_frequency_rad_s(m.mode, m.convolved);
  const double sigma = secular_sigma(m);
  const double gamma = m.ga_over_b / k.eta;
  // need_of's guard on the pure part alone: the secular term only lengthens N.
  if (!(sigma > 0.0) || sigma * h_s * kTwoPow41 < 1.0 - (1.0 / gamma)) {
    return {.r = 1, .n_eta = 0, .undamped = true};
  }
  constexpr double kE = std::numbers::e;
  const double s3_gain =
      (m.ga_over_b / (kE * sigma)) + (4.0 * m.gt_over_b / (kE * kE * sigma * sigma));
  bool finite = false;
  for (unsigned r = 1; r < kMaxRatio; r *= 2U) {  // bounded: 20 doublings
    const SecularDecay d = secular_decay(m, h_s, r);
    const std::size_t n = steps_to_decay_secular(d.zeta, d.rho, gamma, m.gt_over_b * h_s / k.eta);
    if (n == std::numeric_limits<std::size_t>::max()) {
      continue;
    }
    finite = true;
    const bool s1 = drift_rad(w, h_s, n, r) <= k.phi_a_rad;
    const bool s3 = s3_gain * eps_bound(w, h_s, r) * w <= k.beta;
    if (s1 && s3) {
      return {.r = r, .n_eta = n, .undamped = false};
    }
  }
  return finite ? Need{.r = kMaxRatio, .n_eta = 0, .undamped = false}
                : Need{.r = 1, .n_eta = 0, .undamped = true};
}

/// The share of eta b_acc the birth deficit may take at r > 1; the
/// stretch after the window takes the rest, so neither term is sized to
/// zero at the other's cost and r is at most one doubling above the birth
/// term's own need.
constexpr double kBirthShare = 0.5;

/// The smallest power-of-two r whose birth deficit stays within
/// kBirthShare eta (eta at r = 1, where no window follows and no stretch
/// differs from the run's), and the window N after which the stretch
/// stays within what is left of eta, by repeated squaring of the energy's
/// decay |z(h / r)|^(2 r) per h step.
/// bias_need on a mode with a pair in the convolution form: r
/// by the convolved birth term P x_r^2 <= kBirthShare eta at w*, N by the
/// horizon of steps_to_decay_secular on the tail (sqrt(P) + sqrt(S) N h /
/// rho_r) zeta^N, both at the envelope's decay.
Need bias_need_convolved(const ExcitedMode& m, double h_s, const PolicyConstants& k) {
  const double p = m.bias_coeff_over_b;
  const double w = convolved_frequency_rad_s(m.mode, m.convolved);
  if (p * convolved_birth_error(w, h_s, 1) <= k.eta) {
    return {.r = 1, .n_eta = 0, .undamped = false};
  }
  const double sigma = secular_sigma(m);
  for (unsigned r = 2; r < kMaxRatio; r *= 2U) {  // bounded: 20 doublings
    const double birth = p * convolved_birth_error(w, h_s, r);
    if (birth > kBirthShare * k.eta) {
      continue;
    }
    const double scale = std::sqrt(convolved_stretch_coefficient(w, h_s, r) / (k.eta - birth));
    const double gamma_a = std::sqrt(p) * scale;
    const double gamma_b = std::sqrt(m.bias_secular_over_b) * scale * h_s;
    // need_of's guard at sigma*: below it the envelope outlives 2^40 steps.
    if (!(sigma > 0.0) || sigma * h_s * kTwoPow41 < 1.0 - (1.0 / gamma_a)) {
      return {.r = 1, .n_eta = 0, .undamped = true};
    }
    const SecularDecay d = secular_decay(m, h_s, r);
    const std::size_t n = steps_to_decay_secular(d.zeta, d.rho, gamma_a, gamma_b);
    if (n == std::numeric_limits<std::size_t>::max()) {
      return {.r = 1, .n_eta = 0, .undamped = true};
    }
    return {.r = r, .n_eta = n, .undamped = false};
  }
  return {.r = kMaxRatio, .n_eta = 0, .undamped = false};
}

Need bias_need(const ExcitedMode& m, double h_s, const PolicyConstants& k) {
  if (!m.convolved.empty()) {
    return bias_need_convolved(m, h_s, k);
  }
  const double c = m.bias_coeff_over_b;
  const double w = 2.0 * std::numbers::pi * std::abs(m.mode.f_hz);
  if (c * birth_error(w, h_s, 1, k.event_step) <= k.eta) {
    return {.r = 1, .n_eta = 0, .undamped = false};
  }
  for (unsigned r = 2; r < kMaxRatio; r *= 2U) {  // bounded: 20 doublings
    const double birth = c * birth_error(w, h_s, r, k.event_step);
    if (birth > kBirthShare * k.eta) {
      continue;
    }
    const double gamma = c * stretch_coefficient(w, h_s, r, k.event_step) / (k.eta - birth);
    // As in need_of, for the energy's rate 2 sigma: below it the ring
    // outlives 2^40 steps and the powers of 1 - ulp would fake a decay.
    if (2.0 * m.mode.sigma_1_s * h_s * kTwoPow41 < 1.0 - (1.0 / gamma)) {
      return {.r = 1, .n_eta = 0, .undamped = true};
    }
    const double zeta = decay_per_step(m.mode.s, h_s, r);
    const std::size_t n = steps_to_decay(zeta * zeta, gamma);
    if (n == std::numeric_limits<std::size_t>::max()) {
      return {.r = 1, .n_eta = 0, .undamped = true};
    }
    return {.r = r, .n_eta = n, .undamped = false};
  }
  return {.r = kMaxRatio, .n_eta = 0, .undamped = false};
}

/// The prefix rule's key: the larger of
/// the mode's two errors over b_acc, the envelope's peak and the bias's error
/// at h, so the prefix's sum bounds both.
double prefix_key(const ExcitedMode& m, double h_s, EventStep step) {
  return std::max(peak_over_b(m, h_s), bias_over_b(m, h_s, step));
}

/// One ring at ratio r. The ring the run holds at h / r is
/// s_r, its limit s_inf; the run's phase drifts from the plant's at most by
/// the trapezoid's warp eps(w h / r) w plus |Im (s_r - s_inf)| and its decay
/// by |Re (s_r - s_inf)|, both over its N_eta(r) steps of h.
struct RingNeed {
  std::size_t n = 0;
  bool pass = false;
};

RingNeed ring_need(const ExcitedMode& m, cd s_r, cd s_inf, double h_s, unsigned r,
                   const PolicyConstants& k) {
  const double gamma = m.ga_over_b / k.eta;
  const double z_abs = util::magnitude(bilinear_zero(s_r, h_s / static_cast<double>(r)));
  const std::size_t n = steps_to_decay(power_by_squaring(z_abs, r), gamma);
  if (n == std::numeric_limits<std::size_t>::max()) {
    return {.n = n, .pass = false};
  }
  const double w = std::abs(s_r.imag());
  const double rate = (eps_bound(w, h_s, r) * w) + std::abs(s_r.imag() - s_inf.imag()) +
                      std::abs(s_r.real() - s_inf.real());
  const bool s1 = rate * static_cast<double>(n) * h_s <= k.phi_a_rad;
  const bool s3 =
      m.ga_over_b * eps_bound(w, h_s, r) * w / (std::numbers::e * -s_r.real()) <= k.beta;
  return {.n = n, .pass = s1 && s3 && s_r.real() < 0.0};
}

/// need_of for an entry the PLL paths move: every one of its rings
/// meets the drift and phase bounds at r, read at h / r from its
/// levels up to r_cap and beyond r_cap from its limit s_inf (chosen: no window
/// runs there, and D_k tends to the plant's loop as the step falls).
Need need_of_rings(const ExcitedMode& m, double h_s, const PolicyConstants& k) {
  bool finite = false;
  for (unsigned r = 1; r < kMaxRatio; r *= 2U) {  // bounded: 20 doublings
    std::vector<cd> at(m.rings.size());
    for (std::size_t i = 0; i < at.size(); ++i) {
      at[i] = r == 1 ? m.rings[i].s_h : m.rings[i].s_inf;
    }
    if (r > 1 && r <= k.r_cap) {
      at = m.levels(r);
    }
    std::size_t n_max = 0;
    bool all = true;
    for (std::size_t i = 0; i < at.size() && all; ++i) {
      const RingNeed q = ring_need(m, at[i], m.rings[i].s_inf, h_s, r, k);
      finite = finite || q.n != std::numeric_limits<std::size_t>::max();
      all = q.pass;
      n_max = std::max(n_max, q.n);
    }
    if (all) {
      return {.r = r, .n_eta = n_max, .undamped = false};
    }
  }
  return finite ? Need{.r = kMaxRatio, .n_eta = 0, .undamped = false}
                : Need{.r = 1, .n_eta = 0, .undamped = true};
}

/// Whether a moved entry can fail the drift bound at r = 1 over the whole run,
/// by the drift rate of ring_need over run_steps.
bool rings_need_sizing(const ExcitedMode& m, double h_s, std::size_t run_steps,
                       const PolicyConstants& k) {
  return std::ranges::any_of(m.rings, [&](const LoopRing& g) {
    const double w = std::abs(g.s_h.imag());
    const double rate = (eps_bound(w, h_s, 1) * w) + std::abs(g.s_h.imag() - g.s_inf.imag()) +
                        std::abs(g.s_h.real() - g.s_inf.real());
    return rate * static_cast<double>(run_steps) * h_s > k.phi_a_rad;
  });
}

/// The indices of the modes the rule sizes: all but the largest prefix of
/// the smallest keys whose sum stays within eta, sorted
/// by prefix_key with the index as the tie-break.
std::vector<std::size_t> sized_modes(std::span<const ExcitedMode> modes, double h_s, double eta,
                                     EventStep step, std::size_t& unrefined) {
  std::vector<std::size_t> idx;
  std::vector<double> key(modes.size(), 0.0);
  for (std::size_t i = 0; i < modes.size(); ++i) {
    if (!modes[i].mode.conjugate && modes[i].mode.f_hz > 0.0) {
      idx.push_back(i);
      key[i] = prefix_key(modes[i], h_s, step);
    }
  }
  std::ranges::sort(idx, [&](std::size_t a, std::size_t b) {
    return key[a] < key[b] || (key[a] == key[b] && a < b);
  });
  double sum = 0.0;
  std::size_t p = 0;
  while (p < idx.size() && sum + key[idx[p]] <= eta) {  // bounded by the count
    sum += key[idx[p]];
    ++p;
  }
  unrefined = p;
  return {idx.begin() + static_cast<std::ptrdiff_t>(p), idx.end()};
}

/// The largest power of two r with window (r - 1) <= kappa run_steps.
unsigned r_kappa(std::size_t window, std::size_t run_steps, double kappa) {
  unsigned r = 1;
  const double budget = kappa * static_cast<double>(run_steps);
  while (r < kMaxRatio &&
         static_cast<double>(window) * static_cast<double>((2U * r) - 1U) <= budget) {
    r *= 2U;
  }
  return r;
}

/// A window of the replay with its events and the ratio in force at each
/// event's step.
struct ReplayWindow {
  RefineWindow span;
  std::vector<std::size_t> members;
  std::vector<unsigned> r_entry;
};

/// The schedule's windows before the kappa cap: an event inside an
/// open window extends it and raises its ratio, never lowering it.
std::vector<ReplayWindow> replay_windows(std::span<const ScheduledPolicy> events,
                                         std::size_t run_steps) {
  std::vector<ReplayWindow> out;
  for (std::size_t i = 0; i < events.size(); ++i) {  // bounded by the schedule's length
    const ScheduledPolicy& e = events[i];
    if (i > 0 && e.step < events[i - 1].step) {
      throw Error("merge_windows: the events must be sorted by step");
    }
    const unsigned r = e.policy.window_steps > 0 ? e.policy.r : 1U;
    const std::size_t end = std::min(e.step + e.policy.window_steps, run_steps);
    if (!out.empty() && e.step < out.back().span.end) {
      ReplayWindow& w = out.back();
      w.span.end = std::max(w.span.end, end);
      w.span.r = std::max(w.span.r, r);
      w.members.push_back(i);
      w.r_entry.push_back(w.span.r);
    } else if (r > 1U && end > e.step) {
      out.push_back(
          {.span = {.start = e.step, .end = end, .r = r}, .members = {i}, .r_entry = {r}});
    }
  }
  return out;
}

double extra_solves(std::span<const ReplayWindow> w, unsigned cap) {
  double sum = 0.0;
  for (const ReplayWindow& x : w) {
    sum += static_cast<double>(x.span.end - x.span.start) *
           static_cast<double>(std::min(x.span.r, cap) - 1U);
  }
  return sum;
}

/// The largest power of two r_c <= r_cap whose capped windows cost at most
/// kappa run_steps extra solves over the run.
unsigned kappa_cap(std::span<const ReplayWindow> w, std::size_t run_steps,
                   const PolicyConstants& k) {
  const double budget = k.kappa * static_cast<double>(run_steps);
  unsigned cap = 1U;
  while (cap < k.r_cap && extra_solves(w, 2U * cap) <= budget) {  // bounded: log2 r_cap
    cap *= 2U;
  }
  return cap;
}

/// The smallest m with r 2^m >= r_need (doubling; bounded by r_need's bits).
int m_star_of(unsigned r, unsigned r_need) {
  int m = 0;
  while ((r << static_cast<unsigned>(m)) < r_need) {  // bounded: r_need < 2^20
    ++m;
  }
  return m;
}

}  // namespace

std::size_t steps_to_decay(double z_abs, double gamma) {
  if (!(gamma > 1.0)) {
    return 0;
  }
  if (!(z_abs < 1.0)) {
    return std::numeric_limits<std::size_t>::max();
  }
  std::size_t hi = 1;
  for (int d = 0; power_by_squaring(z_abs, hi) * gamma > 1.0; ++d) {  // bounded: kMaxDoublings
    if (d >= kMaxDoublings) {
      return std::numeric_limits<std::size_t>::max();
    }
    hi *= 2U;
  }
  std::size_t lo = hi / 2U;  // fails (or 0)
  while (hi - lo > 1U) {     // bounded: log2(hi) halvings
    const std::size_t mid = lo + ((hi - lo) / 2U);
    if (power_by_squaring(z_abs, mid) * gamma <= 1.0) {
      hi = mid;
    } else {
      lo = mid;
    }
  }
  return hi;
}

double drift_rad(double w_rad_s, double h_s, std::size_t n_steps, unsigned r) {
  return eps_bound(w_rad_s, h_s, r) * w_rad_s * static_cast<double>(n_steps) * h_s;
}

namespace {

/// Whether a mode is marked to the run's end, never sized; sigma
/// covers a mode the PLL paths moved, whose z is the network's.
bool is_undamped(const ExcitedMode& m, double h_s, EventStep step) {
  return !m.mode.conjugate && prefix_key(m, h_s, step) > 0.0 &&
         (!(util::magnitude(m.mode.z) < 1.0) || !(m.mode.sigma_1_s > 0.0));
}

/// The ratio the drift and phase bounds ask for, or none when the
/// mode is undamped (marked in size_event) or the drift bound holds at r = 1
/// over the whole run.
std::optional<Need> need_of_excited(const ExcitedMode& m, double h_s, std::size_t run_steps,
                                    const PolicyConstants& k) {
  const bool moved = !m.rings.empty();
  const bool secular = !m.convolved.empty();
  if (moved && secular) {
    throw Error("size_event: a moved entry with a pair in the convolution form");
  }
  const bool can_fail =
      moved ? rings_need_sizing(m, h_s, run_steps, k)
            : needs_sizing_rad(convolved_frequency_rad_s(m.mode, m.convolved), h_s, run_steps, k);
  if (!(m.mode.sigma_1_s > 0.0) || !can_fail) {
    return std::nullopt;
  }
  return moved     ? need_of_rings(m, h_s, k)
         : secular ? need_of_secular(m, h_s, k)
                   : need_of(m, h_s, k);
}

}  // namespace

EventPolicy size_event(std::span<const ExcitedMode> modes, double h_s, std::size_t run_steps,
                       const PolicyConstants& k) {
  EventPolicy out;
  out.undamped = std::ranges::any_of(
      modes, [h_s, &k](const ExcitedMode& m) { return is_undamped(m, h_s, k.event_step); });
  const auto take = [&out](const Need& need, std::size_t window) {
    out.undamped = out.undamped || need.undamped;
    out.r_need = std::max(out.r_need, need.r);
    if (need.r > 1U) {
      out.window_steps = std::max(out.window_steps, window);
    }
  };
  for (const std::size_t i : sized_modes(modes, h_s, k.eta, k.event_step, out.unrefined)) {
    const ExcitedMode& m = modes[i];
    if (const std::optional<Need> found = need_of_excited(m, h_s, run_steps, k)) {
      take(*found, found->n_eta + m.read_steps);
    }
    // Sized when the bias's error at h exceeds eta; undamped modes
    // are marked above.
    if (m.mode.sigma_1_s > 0.0 && bias_over_b(m, h_s, k.event_step) > k.eta) {
      const Need need = bias_need(m, h_s, k);
      take(need, need.n_eta);
    }
  }
  out.r = std::min({out.r_need, k.r_cap, r_kappa(out.window_steps, run_steps, k.kappa)});
  out.m_star = m_star_of(out.r, out.r_need);
  if (out.r == 1U) {
    out.window_steps = 0;
  }
  // The samples are decidable from level m* + 2.
  out.decidable = !out.undamped && out.m_star + 2 <= k.m_max;
  return out;
}

double bias_over_b(const ExcitedMode& m, double h_s, EventStep step) {
  if (m.bias_coeff_over_b == 0.0) {
    return 0.0;
  }
  if (!m.convolved.empty()) {  // the convolution form's bias
    return m.bias_coeff_over_b *
           convolved_birth_error(convolved_frequency_rad_s(m.mode, m.convolved), h_s, 1);
  }
  return m.bias_coeff_over_b *
         birth_error(2.0 * std::numbers::pi * std::abs(m.mode.f_hz), h_s, 1, step);
}

bool excited_by_sizing(const Mode& m) {
  return !m.conjugate && m.f_hz > 0.0;
}

bool needs_sizing(const Mode& m, double h_s, std::size_t run_steps, const PolicyConstants& k) {
  return needs_sizing_rad(2.0 * std::numbers::pi * std::abs(m.f_hz), h_s, run_steps, k);
}

bool needs_sizing_rad(double w_rad_s, double h_s, std::size_t run_steps, const PolicyConstants& k) {
  // A mode whose drift over the whole run at h stays within phi_A
  // fails the drift bound nowhere, so it needs neither a window nor its
  // amplitude.
  return drift_rad(w_rad_s, h_s, run_steps, 1) > k.phi_a_rad;
}

double convolved_frequency_rad_s(const Mode& m, std::span<const cd> near) {
  double w = 2.0 * std::numbers::pi * std::abs(m.f_hz);
  for (const cd s : near) {
    w = std::max(w, std::abs(s.imag()));
  }
  return w;
}

double peak_over_b(const ExcitedMode& m, double h_s) {
  if (m.convolved.empty()) {
    return m.ga_over_b;
  }
  // sup_N N h zeta^N / rho <= h / (e (-ln zeta) rho) <= h / (e (1 - zeta) rho),
  // over every ratio need_of_secular tries.
  double t_peak = 0.0;
  for (unsigned r = 1; r < kMaxRatio; r *= 2U) {  // bounded: 20 doublings
    const SecularDecay d = secular_decay(m, h_s, r);
    if (!(d.zeta < 1.0)) {
      return std::numeric_limits<double>::infinity();
    }
    t_peak = std::max(t_peak, h_s / (std::numbers::e * (1.0 - d.zeta) * d.rho));
  }
  return m.ga_over_b + (m.gt_over_b * t_peak);
}

std::size_t steps_to_decay_secular(double zeta, double rho, double gamma_a, double gamma_b) {
  constexpr auto kNone = std::numeric_limits<std::size_t>::max();
  if (!(zeta < 1.0)) {
    return kNone;
  }
  if (!(rho > 0.0)) {
    throw Error("steps_to_decay_secular: the envelope needs |z| > 0");
  }
  const double one_minus = 1.0 - zeta;
  if (gamma_a + (gamma_b / (std::numbers::e * one_minus * rho)) <= 1.0) {
    return 0;
  }
  // Both terms decrease from n0 = ceil(1 / (1 - zeta)) on.
  const double n0_d = std::ceil(1.0 / one_minus);
  if (!(n0_d < kTwoPow41)) {
    return kNone;
  }
  const auto f = [&](std::size_t n) {
    const double p = power_by_squaring(zeta, n);
    return (gamma_a * p) + (gamma_b * static_cast<double>(n) * p / rho);
  };
  std::size_t lo = static_cast<std::size_t>(n0_d);
  if (f(lo) <= 1.0) {
    return lo;
  }
  std::size_t hi = lo;
  while (f(hi) > 1.0) {  // bounded: hi doubles up to 2^41
    lo = hi;
    hi *= 2U;
    if (!(static_cast<double>(hi) < kTwoPow41)) {
      return kNone;
    }
  }
  while (hi - lo > 1U) {  // bounded: log2(hi) halvings; f(lo) > 1 >= f(hi)
    const std::size_t mid = lo + ((hi - lo) / 2U);
    if (f(mid) <= 1.0) {
      hi = mid;
    } else {
      lo = mid;
    }
  }
  return hi;
}

double low_frequency_bound_hz(double h_s, std::size_t run_steps, const PolicyConstants& k) {
  // (w h)^2 / 12 w T_run = phi_A / 100 by bisection on w in (0, pi / h).
  const double t_run = static_cast<double>(run_steps) * h_s;
  if (!(h_s > 0.0 && t_run > 0.0)) {
    throw Error("low_frequency_bound_hz: needs a step and a run length");
  }
  double lo = 0.0;
  double hi = std::numbers::pi / h_s;
  for (int i = 0; i < kBisections; ++i) {
    const double w = 0.5 * (lo + hi);
    if (eps_bound(w, h_s, 1) * w * t_run <= k.phi_a_rad / 100.0) {
      lo = w;
    } else {
      hi = w;
    }
  }
  return lo / (2.0 * std::numbers::pi);
}

ScheduleWindows merge_windows(std::span<const ScheduledPolicy> events, std::size_t run_steps,
                              const PolicyConstants& k) {
  std::vector<ReplayWindow> w = replay_windows(events, run_steps);
  const unsigned cap = std::min(kappa_cap(w, run_steps, k), k.window_cap);
  ScheduleWindows out;
  out.r_at_event.assign(events.size(), 1U);
  for (ReplayWindow& x : w) {
    x.span.r = std::min(x.span.r, cap);
    for (std::size_t m = 0; m < x.members.size(); ++m) {
      const unsigned r_m = std::min(x.r_entry[m], cap);
      out.r_at_event[x.members[m]] = r_m;
      // The topology entered here is in force only
      // until the next member's event, which changes the topology, and every
      // raise of the ratio happens at such an event; so it runs at its entry
      // ratio alone.
      if (r_m > 1U) {
        out.in_force.emplace_back(events[x.members[m]].topology, r_m);
      }
    }
    // A window capped to r = 1 is kept; the loop runs it at h.
    out.windows.push_back(x.span);
  }
  sorted_unique(out.in_force);
  for (std::size_t i = 0; i < events.size(); ++i) {
    const EventPolicy& p = events[i].policy;
    out.m_star.push_back(m_star_of(out.r_at_event[i], p.r_need));
    out.decidable.push_back(static_cast<char>(!p.undamped && out.m_star.back() + 2 <= k.m_max));
  }
  return out;
}

}  // namespace dommel::emt::detail
