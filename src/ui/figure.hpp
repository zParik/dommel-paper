#pragma once
// A figure of several plots, one per group, stacked in one SVG
//. Each
// panel is the PlotSpec the terminal view builds for the group, on one data
// column per px.
#include "ui/live_plots.hpp"
#include "ui/svg.hpp"

#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::ui {

/// The size of one panel of a figure.
inline constexpr SvgBox kPanelBox{.width_px = 1200.0, .height_px = 420.0};

/// The PlotSpec of `g` for an SVG panel `width_px` wide, with the context
/// `c` (bands, marks, window, preferred lines).
[[nodiscard]] PlotSpec svg_plot_spec(const Group& g, const PaneContext& c, double width_px);

/// The file name a saved plot gets: its probe kind with characters outside
/// [A-Za-z0-9_-] as '_', and the window in ms when one is set
/// ("vt_fund_min.svg", "vt_1000-1500ms.svg").
[[nodiscard]] std::string figure_file_name(std::string_view kind,
                                           std::optional<std::pair<double, double>> window_s);

/// The panels of `specs` stacked top to bottom in one `<svg>` element.
[[nodiscard]] std::string stack_svg(std::span<const PlotSpec> specs, Theme theme, SvgBox panel);

}  // namespace dommel::ui
