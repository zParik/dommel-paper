#pragma once

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// The number of glyphs in UTF-8 `text`: bytes that are not continuation
/// bytes. Every glyph the UI prints is one column wide.
[[nodiscard]] std::size_t glyph_count(std::string_view text);

/// `text` as it fits in `width` columns: unchanged when it fits, otherwise
/// cut on the right with a trailing ellipsis (U+2026) inside the width.
/// `width` 0 gives an empty string.
[[nodiscard]] std::string ellipsize(std::string_view text, std::size_t width);

/// A simulated span for people: "12 s", "1.5 ms", "60 us" (3 significant
/// figures).
[[nodiscard]] std::string sim_seconds_text(double s);

/// How a run's simulated time compares with its wall time:
/// "12 s simulated in 1.2 s wall (10x faster than real time)", the ratio
/// to 2 significant figures, "slower than real time" below 1x, and no
/// ratio when the wall time is under kMinTimedWallS (too short to time).
[[nodiscard]] std::string run_time_text(double sim_s, double wall_s);

/// The running line's "t 6.42 of 12 s simulated, 0.6 s wall".
[[nodiscard]] std::string running_time_text(double t_s, double t_end_s, double wall_s);

/// Wall times below this are too short to compare with real time [s].
inline constexpr double kMinTimedWallS = 0.05;

/// `text` broken into lines of at most `width` glyphs, at spaces where a
/// line has one and inside a word longer than the width; nothing is
/// dropped. Newlines in `text` start new lines.
[[nodiscard]] std::vector<std::string> wrap(std::string_view text, std::size_t width);

}  // namespace dommel::ui
