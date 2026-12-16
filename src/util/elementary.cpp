#include "util/elementary.hpp"

#include "dommel/errors.hpp"

#include <array>
#include <bit>
#include <cfloat>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <string>
#include <string_view>

namespace dommel::util {

// The error bounds of the functions need every operation rounded once to
// double, which a wider evaluation format breaks.
static_assert(FLT_EVAL_METHOD == 0, "util elementary functions need doubles evaluated as doubles");

namespace {

/// 1.5 2^52: (v + kRound) - kRound is v rounded to the nearest integer
/// (ties to even) for |v| < 2^51 under round-to-nearest.
constexpr double kRound = 6755399441055744.0;

/// fl(2 / pi).
constexpr double kTwoOverPi = 0x1.45f306dc9c883p-1;
/// pi / 2 = kPio2A + kPio2B + kPio2C to within 2^-111 (derived from pi to 80
/// digits): A has 29 significant bits and B 25, so k A and k B are exact
/// for |k| < 2^24.
constexpr double kPio2A = 0x1.921fb54000000p+0;
constexpr double kPio2B = 0x1.10b4610000000p-30;
constexpr double kPio2C = 0x1.a62633145c06ep-58;

/// sin r = r + r z S(z), S(z) = s_1 + z (s_2 + ... + z s_10), z = r r,
/// s_k = fl((-1)^k / (2k + 1)!); cos r = 1 + z C(z), C(z) = c_1 + ... + z
/// c_11, c_k = fl((-1)^k / (2k)!). Truncation at |r| <= pi / 4 below 1e-24
/// relative.
constexpr std::size_t kSinTerms = 10;
constexpr std::size_t kCosTerms = 11;

constexpr double factorial(std::size_t n) {
  double f = 1.0;
  for (std::size_t i = 2; i <= n; ++i) {
    f *= static_cast<double>(i);  // exact to 18!; 19! to 22! within 4 u
  }
  return f;
}

constexpr std::array<double, kSinTerms> kSin = [] {
  std::array<double, kSinTerms> c{};
  for (std::size_t k = 1; k <= kSinTerms; ++k) {
    c.at(k - 1) = (k % 2 == 1 ? -1.0 : 1.0) / factorial((2 * k) + 1);
  }
  return c;
}();

constexpr std::array<double, kCosTerms> kCos = [] {
  std::array<double, kCosTerms> c{};
  for (std::size_t k = 1; k <= kCosTerms; ++k) {
    c.at(k - 1) = (k % 2 == 1 ? -1.0 : 1.0) / factorial(2 * k);
  }
  return c;
}();

template <std::size_t N>
double horner(const std::array<double, N>& c, double z) {
  double t = c.back();
  for (std::size_t i = N - 1; i-- > 0;) {
    t = c.at(i) + (z * t);
  }
  return t;
}

/// ln 2 = kLn2A + kLn2B to within 2^-87; kLn2A has 33 significant bits, so
/// k kLn2A is exact for |k| < 2^20.
constexpr double kLn2A = 0x1.62e42fee00000p-1;
constexpr double kLn2B = 0x1.a39ef35793c76p-33;
/// fl(1 / ln 2).
constexpr double kLog2E = 0x1.71547652b82fep+0;
/// e^r = 1 + r (1 + r (1/2 + ... + r / 13!)), |r| <= ln 2 / 2 + tiny;
/// truncation below 4.2e-18 relative.
constexpr std::size_t kExpTerms = 13;
constexpr std::array<double, kExpTerms> kExp = [] {
  std::array<double, kExpTerms> c{};
  for (std::size_t k = 1; k <= kExpTerms; ++k) {
    c.at(k - 1) = 1.0 / factorial(k);
  }
  return c;
}();

/// Above it e^x overflows (the largest x whose exponential rounds below
/// DBL_MAX is 709.782712893384); below kExpZero e^x rounds to +0.
constexpr double kExpOverflow = 709.782712893384;
constexpr double kExpZero = -745.1332191019412;

/// ln x = e ln 2 + 2 atanh(s), s = (m - 1) / (m + 1), m in [sqrt(1/2),
/// sqrt(2)): 2 atanh s = 2 s (1 + z (a_1 + z (a_2 + ... + z a_10))),
/// z = s s, a_k = fl(1 / (2k + 1)); |s| <= 0.1716.
constexpr std::size_t kLogTerms = 10;
constexpr std::array<double, kLogTerms> kLog = [] {
  std::array<double, kLogTerms> c{};
  for (std::size_t k = 1; k <= kLogTerms; ++k) {
    c.at(k - 1) = 1.0 / static_cast<double>((2 * k) + 1);
  }
  return c;
}();
/// fl(sqrt(1 / 2)).
constexpr double kSqrtHalf = 0x1.6a09e667f3bcdp-1;
/// fl(ln 10) and fl(1 / ln 10).
constexpr double kLn10 = 0x1.26bb1bbb55516p+1;
constexpr double kInvLn10 = 0x1.bcb7b1526e50ep-2;
/// radius's scale below kRadiusMin, and its inverse: powers of two.
constexpr double kRadiusUp = 0x1p+600;
constexpr double kRadiusDown = 0x1p-600;

/// 2^k for k in [-1022, 1023], from its bits.
double pow2(int k) {
  return std::bit_cast<double>(static_cast<std::uint64_t>(k + 1023) << 52);
}

}  // namespace

SinCos sincos(double x) {
  if (std::isnan(x)) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    return {.sin = nan, .cos = nan};
  }
  if (!(std::abs(x) <= kMaxSinCosArgument)) {
    throw SolverError(std::format(
        "util::sincos: argument {} rad outside [-2^24, 2^24], where the range reduction stays "
        "exact",
        x));
  }
  if (x == 0.0) {
    return {.sin = x, .cos = 1.0};  // keeps the sign of a zero
  }
  const double k = ((x * kTwoOverPi) + kRound) - kRound;
  const double r = ((x - (k * kPio2A)) - (k * kPio2B)) - (k * kPio2C);
  const double z = r * r;
  const double ps = r + ((r * z) * horner(kSin, z));
  const double pc = 1.0 + (z * horner(kCos, z));
  const double q4 = k * 0.25;
  const double qf = q4 - ((q4 + kRound) - kRound);
  if (qf == 0.0) {
    return {.sin = ps, .cos = pc};
  }
  if (qf == 0.25) {
    return {.sin = pc, .cos = -ps};
  }
  if (qf == -0.25) {
    return {.sin = -pc, .cos = ps};
  }
  return {.sin = -ps, .cos = -pc};
}

double sine(double x) {
  return sincos(x).sin;
}

double cosine(double x) {
  return sincos(x).cos;
}

double tangent(double x) {
  const SinCos sc = sincos(x);
  return sc.sin / sc.cos;
}

double exponential(double x) {
  if (std::isnan(x)) {
    return x;
  }
  if (x > kExpOverflow) {
    return std::numeric_limits<double>::infinity();
  }
  if (x < kExpZero) {
    return 0.0;
  }
  const double k = ((x * kLog2E) + kRound) - kRound;
  const double r = (x - (k * kLn2A)) - (k * kLn2B);
  const double p = 1.0 + (r * horner(kExp, r));
  const int n = static_cast<int>(k);
  if (n > 1023) {
    return (p * pow2(1023)) * 2.0;
  }
  if (n < -1022) {
    return (p * pow2(n + 600)) * pow2(-600);
  }
  return p * pow2(n);
}

double logarithm(double x) {
  if (std::isnan(x) || x < 0.0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (x == 0.0) {
    return -std::numeric_limits<double>::infinity();
  }
  if (std::isinf(x)) {
    return x;
  }
  int e = 0;
  double m = std::frexp(x, &e);  // exact: x = m 2^e, m in [1/2, 1)
  if (m < kSqrtHalf) {
    m *= 2.0;  // exact
    e -= 1;
  }
  const double s = (m - 1.0) / (m + 1.0);
  const double z = s * s;
  const double t = (2.0 * s) * (z * horner(kLog, z));
  const double ln_m = (2.0 * s) + t;
  const double k = static_cast<double>(e);
  return ((k * kLn2A) + ((k * kLn2B) + ln_m));
}

void require_angle_range(std::string_view who, std::string_view what, double w_rad_s,
                         double t_end_s, double offset_bound_rad) {
  const double reach_rad = (std::abs(w_rad_s) * t_end_s) + offset_bound_rad;
  if (!(reach_rad <= kMaxSinCosArgument)) {
    throw NetlistError(std::format(
        "{}: the run ends at t = {} s, where its {} w t + offset reaches {} rad (w = {} rad/s, "
        "|offset| up to {} rad at t = 0), past util::sincos's range of 2^24 = {} rad"
        "; at this w a run may last {} s",
        who, t_end_s, what, reach_rad, w_rad_s, offset_bound_rad, kMaxSinCosArgument,
        (kMaxSinCosArgument - offset_bound_rad) / std::abs(w_rad_s)));
  }
}

void throw_angle_range(std::string_view who, std::string_view what, double theta_rad,
                       double w_rad_s, double t_s) {
  const double wt_rad = w_rad_s * t_s;
  const std::string cause =
      std::abs(wt_rad) <= kMaxSinCosArgument
          ? std::format(
                "w t is {} rad, inside the range, so the offset of {} rad carried it "
                "out: the angle has slipped or diverged",
                wt_rad, theta_rad - wt_rad)
          : std::format("w t alone is {} rad: the run is longer than the range allows", wt_rad);
  throw SolverError(
      std::format("{}: the {} is {} rad at t = {} s, past util::sincos's range of 2^24 = {} rad"
                  "; {}",
                  who, what, theta_rad, t_s, kMaxSinCosArgument, cause));
}

double power_of_ten(double y) {
  return exponential(y * kLn10);
}

double log_ten(double x) {
  return logarithm(x) * kInvLn10;
}

std::complex<double> polar(double r, double theta) {
  const SinCos sc = sincos(theta);
  return {r * sc.cos, r * sc.sin};
}

double radius(double a, double b) {
  const double ma = std::abs(a);
  const double mb = std::abs(b);
  if (std::isinf(ma) || std::isinf(mb)) {
    return std::numeric_limits<double>::infinity();
  }
  if (std::isnan(ma) || std::isnan(mb)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double m = ma < mb ? mb : ma;
  if (m > kRadiusMax) {
    throw SolverError(std::format(
        "util::radius: the larger component {} lies above 2^500, where a a + b b may overflow"
        "; no physical quantity of the engine gets there",
        m));
  }
  if (m != 0.0 && m < kRadiusMin) {
    // Both components times 2^600, exact (subnormals included), put
    // m in [2^-474, 2^100), inside the guard; the result times 2^-600 is
    // exact unless it is subnormal, where it rounds once.
    const double as = a * kRadiusUp;
    const double bs = b * kRadiusUp;
    return std::sqrt((as * as) + (bs * bs)) * kRadiusDown;
  }
  return std::sqrt((a * a) + (b * b));
}

}  // namespace dommel::util
