#pragma once

#include "ui/style.hpp"

#include <iosfwd>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// Columns of the figure (figlet "slant", text "Dommel").
inline constexpr int kBannerWidth = 43;

/// The front position at which every column is lit and no column is hot: the
/// final frame of the animation and the static banner.
[[nodiscard]] double banner_final_front();

/// The front's position [columns] `t_s` seconds into the animation: -band at
/// 0 and the final front at the end, with an exponential ease-out.
[[nodiscard]] double banner_front_at(double t_s);

/// The whole animation lasts this long [s]; a frame is drawn every
/// kBannerFrameS.
inline constexpr double kBannerTotalS = 0.72;
inline constexpr double kBannerFrameS = 0.024;

/// The braille voltage trace under the word, up to `front`, as plain text (3
/// rows of kBannerWidth cells, blank where nothing is drawn yet): the steady
/// sine, the fault sag, the clearing spike with its ring-down and the recovered
/// sine of the launch banner.
[[nodiscard]] std::vector<std::string> banner_trace_text(double front);

/// The frame for a front position, one string per row, each starting with the
/// one-column margin and carrying the colours of `paint`: the 5 figure rows,
/// then the 3 trace rows. With `Depth::None` only the 5 figure rows, as text.
/// A pure function of its arguments.
[[nodiscard]] std::vector<std::string> banner_frame(const Painter& paint, double front);

/// The static banner: a blank line, the final frame, the line
/// `v<version>  EMT/RMS simulation for inverter-dominated grids`, a blank
/// line. Without colour the figure and that line as text, no escape byte.
void print_banner(std::ostream& out, const Painter& paint, std::string_view version);

/// The banner with the front sweeping across it, redrawn in place about every
/// kBannerFrameS, ending on exactly the static banner. Any key pressed on
/// stdin skips to the final frame. The cursor is hidden meanwhile and always
/// restored (normal return, exception, SIGINT or SIGTERM); stdin leaves raw
/// mode and typed keys are flushed. Returns false, drawing nothing, when
/// stdin is not a terminal. Call it only for an interactive coloured
/// terminal.
[[nodiscard]] bool play_banner(std::ostream& out, const Painter& paint, std::string_view version);

/// The one-line header of a `run`: name and version, no figure.
void print_header(std::ostream& out, const Painter& paint, std::string_view version);

}  // namespace dommel::ui
