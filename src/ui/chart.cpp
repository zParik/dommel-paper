#include "ui/chart.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

namespace dommel::ui {

namespace {

constexpr std::array<std::string_view, 8> kBlocks = {"▁", "▂", "▃", "▄", "▅", "▆", "▇", "█"};
constexpr std::size_t kDotsPerCellX = 2;
constexpr std::size_t kDotsPerCellY = 4;

// Braille dot bits (Unicode block 2800): column 0 holds dots 1, 2, 3, 7 from
// the top, column 1 holds dots 4, 5, 6, 8.
constexpr std::array<std::array<std::uint8_t, kDotsPerCellY>, kDotsPerCellX> kDotBit = {
    {{0x01, 0x02, 0x04, 0x40}, {0x08, 0x10, 0x20, 0x80}}};

/// Min, max and last over the buckets [first, last) of a series, skipping
/// empty (NaN) buckets. `any` is false when all are empty.
struct Span {
  double lo = 0.0;
  double hi = 0.0;
  bool any = false;
};

Span span_of(std::span<const ScanBucket> buckets, std::size_t first, std::size_t last) {
  Span s;
  for (std::size_t i = first; i < last; ++i) {
    const ScanBucket& b = buckets[i];
    if (std::isnan(b.lo)) {
      continue;
    }
    s.lo = s.any ? std::min(s.lo, b.lo) : b.lo;
    s.hi = s.any ? std::max(s.hi, b.hi) : b.hi;
    s.any = true;
  }
  return s;
}

/// The bucket range of output cell `i` of `n`; never empty for n <= size.
std::pair<std::size_t, std::size_t> range_of(std::size_t i, std::size_t n, std::size_t size) {
  const std::size_t first = i * size / n;
  const std::size_t last = std::max(first + 1, (i + 1) * size / n);
  return {std::min(first, size - 1), std::min(last, size)};
}

}  // namespace

std::string sparkline(std::span<const ScanBucket> buckets, double lo, double hi,
                      std::size_t width) {
  std::string line;
  if (buckets.empty() || width == 0) {
    return line;
  }
  for (std::size_t i = 0; i < width; ++i) {
    const auto [first, last] = range_of(i, width, buckets.size());
    const Span s = span_of(buckets, first, last);
    if (!s.any) {
      line += ' ';
      continue;
    }
    if (!(hi > lo)) {
      line += kBlocks[3];
      continue;
    }
    const double mid = 0.5 * (s.lo + s.hi);
    const double level = (mid - lo) / (hi - lo) * static_cast<double>(kBlocks.size());
    const auto index =
        static_cast<std::size_t>(std::clamp(level, 0.0, static_cast<double>(kBlocks.size() - 1)));
    line += kBlocks[index];
  }
  return line;
}

BrailleGrid braille_chart(std::span<const SignalSummary* const> signals, std::size_t cols,
                          std::size_t rows) {
  if (cols == 0 || rows == 0) {
    throw std::invalid_argument("braille_chart: size must be positive");
  }
  BrailleGrid grid;
  grid.cols = cols;
  grid.rows = rows;
  grid.bits.assign(cols * rows, 0);
  grid.series.assign(cols * rows, 0);
  double lo = std::numeric_limits<double>::infinity();
  double hi = -std::numeric_limits<double>::infinity();
  for (const SignalSummary* s : signals) {
    if (!s->buckets.empty() && std::isfinite(s->min)) {
      lo = std::min(lo, s->min);
      hi = std::max(hi, s->max);
    }
  }
  if (!(hi >= lo)) {
    return grid;
  }
  if (hi == lo) {
    lo -= 0.5;
    hi += 0.5;
  }
  grid.lo = lo;
  grid.hi = hi;
  const std::size_t dots_x = cols * kDotsPerCellX;
  const std::size_t dots_y = rows * kDotsPerCellY;
  const auto dot_row = [&](double v) {
    const double frac = (hi - v) / (hi - lo);
    return static_cast<std::size_t>(
        std::clamp(frac * static_cast<double>(dots_y), 0.0, static_cast<double>(dots_y - 1)));
  };
  for (std::size_t k = 0; k < signals.size(); ++k) {
    const std::span<const ScanBucket> buckets = signals[k]->buckets;
    if (buckets.empty()) {
      continue;
    }
    for (std::size_t x = 0; x < dots_x; ++x) {
      const auto [first, last] = range_of(x, dots_x, buckets.size());
      const Span s = span_of(buckets, first, last);
      if (!s.any) {
        continue;
      }
      for (std::size_t y = dot_row(s.hi); y <= dot_row(s.lo); ++y) {
        const std::size_t cell = (y / kDotsPerCellY) * cols + x / kDotsPerCellX;
        grid.bits[cell] |= kDotBit[x % kDotsPerCellX][y % kDotsPerCellY];
        grid.series[cell] = static_cast<std::uint8_t>(k);
      }
    }
  }
  return grid;
}

std::string braille_glyph(std::uint8_t mask) {
  constexpr char32_t kBrailleBase = 0x2800;  // Unicode block "Braille Patterns".
  const char32_t cp = kBrailleBase + mask;
  // Three-byte UTF-8 form of a code point in U+0800..U+FFFF.
  std::string out(3, '\0');
  out[0] = static_cast<char>(0xE0 | (cp >> 12));
  out[1] = static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
  out[2] = static_cast<char>(0x80 | (cp & 0x3F));
  return out;
}

Token series_token(std::size_t series) {
  constexpr std::array<Token, 4> kOrder = {Token::Accent, Token::Rose, Token::Amber, Token::Ok};
  return kOrder[series % kOrder.size()];
}

std::string short_number(double value) {
  if (std::isnan(value)) {
    return "nan";
  }
  if (std::isinf(value)) {
    return value > 0 ? "inf" : "-inf";
  }
  const double a = std::fabs(value);
  if (a == 0.0) {
    return "0";
  }
  if (a >= 1e-3 && a < 1e4) {
    return std::format("{:.4g}", value);
  }
  return std::format("{:.2e}", value);
}

}  // namespace dommel::ui
