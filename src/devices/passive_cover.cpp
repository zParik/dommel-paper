#include "devices/passive_cover.hpp"

#include "util/elementary.hpp"

#include <cmath>

namespace dommel::devices {

using cd = std::complex<double>;
using three_phase::Vec3;

namespace {

// The linear programme's optimum at mu = 0.05 with 24 taps
// (rated change 9.0569e-7 at 50 us), as the doubles a revised simplex
// returned.
constexpr std::array<double, kCoverTaps> kLpTaps = {
    0.13216497805929026,     -0.1432051366638506,     -0.088250596454873598,
    0.19865990184998994,     -0.12001952546603892,    -0.016838921900717022,
    0.074940098963927282,    -0.050363660775155888,   0.014419280255464356,
    -0.0030435482091714849,  -8.1006160559343818e-05, 0.0079355821769079571,
    -0.012644658893065087,   0.008815615550750857,    -0.0035293134396095259,
    0.0021399011209651932,   -0.0010908327168422933,  -0.0014578523017242809,
    0.0029067241891170921,   -0.0019355515855708858,  0.00074618382978960257,
    -0.00059960504736511749, 0.00043866783340491518,  -0.00010672421505566673};

// The programme held its cover on 2000 points only; between them Re Y_p
// dips to -1.62e-6 G_d.
// Adding delta (1 - w^2) (a_0 + delta, a_2 - delta) keeps
// Y_p(1) = Y_p(-1) = 0 and adds delta (1 - cos 2 t) >= 0 to Re Y_p; with
// 1e-5 the same test finds no point below rounding, and the rated slope
// sum k a_k moves by 2 delta.
constexpr double kPassivityShift = 1e-5;

constexpr std::array<double, kCoverTaps> shifted(std::array<double, kCoverTaps> a) {
  a.at(0) += kPassivityShift;
  a.at(2) -= kPassivityShift;
  return a;
}

}  // namespace

const std::array<double, kCoverTaps> kCoverTapsA = shifted(kLpTaps);

void PassiveCover::rest(const std::array<cd, 3>& v_v, double tan_half) {
  const cd back = three_phase::back_turn(tan_half);
  std::array<cd, 3> ph = v_v;
  for (Vec3& sample : w_) {
    for (std::size_t j = 0; j < 3; ++j) {
      sample.at(j) = ph.at(j).real();
      ph.at(j) *= back;
    }
  }
  half_open_ = false;
}

Vec3 PassiveCover::explicit_current_a(double g_s, bool initial) const {
  // Tap k reads w_[k - 1], the grid sample k steps before the target time;
  // the row-0 solve reproduces t = 0 from w_[k] = v(-k h).
  const std::size_t shift = initial ? 0 : 1;
  Vec3 e{};
  for (std::size_t k = 1; k < kCoverTaps; ++k) {
    for (std::size_t j = 0; j < 3; ++j) {
      e.at(j) += kCoverTapsA.at(k) * w_.at(k - shift).at(j);
    }
  }
  return three_phase::plane_scaled(e, g_s);
}

void PassiveCover::push(const Vec3& v_v) {
  for (std::size_t k = kCoverTaps - 1; k > 0; --k) {
    w_.at(k) = w_.at(k - 1);
  }
  w_.front() = v_v;
}

void PassiveCover::refill(double phi_b) {
  // The window from the restart's grid sample turned back by w_b h per
  // tap, so the cover sees no step from the event's rated voltage change.
  cd vs{};
  for (std::size_t j = 0; j < 3; ++j) {
    vs += w_.front().at(j) * std::conj(three_phase::phase_rotation(j));
  }
  vs *= 2.0 / 3.0;
  const cd back{util::cosine(phi_b), -util::sine(phi_b)};
  for (std::size_t k = 1; k < kCoverTaps; ++k) {
    vs *= back;
    for (std::size_t j = 0; j < 3; ++j) {
      w_.at(k).at(j) = (vs * three_phase::phase_rotation(j)).real();
    }
  }
}

Vec3 PassiveCover::pairing_term(double g_s) const {
  // B = sum_k a_k (-1)^k sum_{i<k} (-1)^i v~_{r-i}.
  Vec3 b{};
  for (std::size_t k = 1; k < kCoverTaps; ++k) {
    const double sk = (k % 2 == 0) ? 1.0 : -1.0;
    for (std::size_t i = 0; i < k; ++i) {
      const double si = (i % 2 == 0) ? 1.0 : -1.0;
      for (std::size_t j = 0; j < 3; ++j) {
        b.at(j) += kCoverTapsA.at(k) * sk * si * w_.at(i).at(j);
      }
    }
  }
  return three_phase::plane_scaled(b, g_s);
}

std::optional<Vec3> PassiveCover::update(const Vec3& v_v, const Vec3& explicit_a, double g_s,
                                         bool half_step, double phi_b) {
  if (!half_step) {
    push(v_v);
    return std::nullopt;
  }
  // The current Y_p drew in this solve: the stamped tap's and the explicit ones'.
  const Vec3 imp = three_phase::plane_scaled(v_v, kCoverTapsA.front() * g_s);
  Vec3 s{};
  for (std::size_t j = 0; j < 3; ++j) {
    s.at(j) = imp.at(j) + explicit_a.at(j);
  }
  if (!half_open_) {
    s1_a_ = s;  // off the grid: not a sample of the window
    half_open_ = true;
    return std::nullopt;
  }
  half_open_ = false;
  push(v_v);  // the second half step ends on the grid
  refill(phi_b);
  const Vec3 b = pairing_term(g_s);
  Vec3 dx{};
  for (std::size_t j = 0; j < 3; ++j) {
    dx.at(j) = -(s.at(j) + (s.at(j) - s1_a_.at(j))) - (2.0 * b.at(j));
  }
  return dx;
}

cd PassiveCover::admittance_at_delay(cd w) {
  cd y{};
  cd r{1.0, 0.0};
  for (const double a : kCoverTapsA) {
    y += a * r;
    r *= w;
  }
  return y;
}

}  // namespace dommel::devices
