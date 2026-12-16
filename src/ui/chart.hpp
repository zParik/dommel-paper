#pragma once

#include "ui/csv_scan.hpp"
#include "ui/style.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace dommel::ui {

/// A line of block glyphs (U+2581 to U+2588) drawn from `buckets`, `width`
/// cells wide. Eight levels between `lo` and `hi`; a flat signal draws the
/// middle level. Cells that hold no finite value draw a space.
[[nodiscard]] std::string sparkline(std::span<const ScanBucket> buckets, double lo, double hi,
                                    std::size_t width);

/// The braille cells of a chart: `rows` x `cols` cells of 2 x 4 dots each.
/// `bits` holds the dot mask of a cell (U+2800 plus the mask is its glyph);
/// `series` the index of the last signal that set a dot in it.
struct BrailleGrid {
  std::size_t cols = 0;
  std::size_t rows = 0;
  std::vector<std::uint8_t> bits;
  std::vector<std::uint8_t> series;
  double lo = 0.0;  ///< Value at the bottom edge.
  double hi = 0.0;  ///< Value at the top edge.
};

/// Draws each signal as a vertical stroke per dot column from the bucket's
/// minimum to its maximum, so a spike narrower than a dot column stays
/// visible. All signals share one value range, the extremes of the drawn
/// signals. Throws std::invalid_argument for a zero size.
[[nodiscard]] BrailleGrid braille_chart(std::span<const SignalSummary* const> signals,
                                        std::size_t cols, std::size_t rows);

/// The UTF-8 glyph of the braille mask.
[[nodiscard]] std::string braille_glyph(std::uint8_t mask);

/// The series colour: teal first, then rose, amber, green.
[[nodiscard]] Token series_token(std::size_t series);

/// `value` in at most 7 characters: fixed for 0.001 <= |v| < 10000,
/// scientific otherwise.
[[nodiscard]] std::string short_number(double value);

}  // namespace dommel::ui
