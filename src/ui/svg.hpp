#pragma once
// SVG output of the graph generator:
// the print palette, text escaping, a well-formedness check, and the plot
// renderer that draws the terminal's PlotSpec as vector lines and real text.
// Pure: strings in, strings out.
#include "ui/plot.hpp"
#include "ui/style.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>

namespace dommel::ui {

/// Light is for print and files (the default); Dark is the screen palette.
enum class Theme : std::uint8_t { Light, Dark };

/// The colour roles of the files (spec, "Look").
enum class Paint : std::uint8_t {
  Ground,
  Panel,
  Text,
  Dim,
  Rule,
  Line1,
  Line2,
  Line3,
  Line4,
  Event,
  Error
};
inline constexpr std::size_t kPaints = 11;

[[nodiscard]] Rgb paint_rgb(Theme theme, Paint paint);
/// "#rrggbb".
[[nodiscard]] std::string paint_hex(Theme theme, Paint paint);
/// The paint of a terminal colour token as the files draw it: the plot line
/// tokens map to Line1..Line4, Amber to Event, Dim to Dim, the rest to Text.
[[nodiscard]] Paint token_paint(Token token);

/// `text` with &, <, >, " and ' replaced by their XML entities.
[[nodiscard]] std::string xml_escape(std::string_view text);

/// Empty when `doc` is well-formed: one root element, every tag closed in
/// order, attribute values quoted and unique per tag, no bare '<' in text and
/// every '&' starting a known entity or a character reference. An XML
/// declaration, comments and `<!DOCTYPE html>` are accepted before the root.
/// Otherwise the first problem and its byte offset.
[[nodiscard]] std::optional<std::string> xml_problem(std::string_view doc);

/// The size of an SVG plot in px.
struct SvgBox {
  double width_px = 1200.0;
  double height_px = 600.0;
};
/// The data columns of an SVG plot `width_px` wide: one per px of the plot
/// area. Build the PlotSpec with this many columns.
[[nodiscard]] std::size_t svg_plot_columns(double width_px);
/// The frame of an SVG plot `width_px` wide: at least 6 y ticks and 8 x
/// ticks, and event lines merged per px column of the plot area.
[[nodiscard]] PlotFrame svg_plot_frame(const PlotSpec& spec, double width_px);

/// The plot as one `<svg>` element (no XML declaration), to embed in HTML.
[[nodiscard]] std::string render_plot_svg(const PlotSpec& spec, Theme theme, SvgBox box);
/// The plot as a standalone SVG file: an XML declaration and the element.
[[nodiscard]] std::string svg_file(std::string_view svg_element);

/// Shared by the plot and the diagram renderers.
namespace svg {
/// A number as the files write it: fixed, two decimals.
[[nodiscard]] std::string num(double v);
/// `<text>` at (x, y) with the given anchor ("start", "middle", "end"),
/// size, paint and family ("mono" or "sans"), the text escaped.
[[nodiscard]] std::string text(double x, double y, std::string_view anchor, double size_px,
                               std::string_view fill, std::string_view family,
                               std::string_view body, std::string_view extra = {});
[[nodiscard]] std::string line(double x0, double y0, double x1, double y1, std::string_view stroke,
                               double width_px, std::string_view extra = {});
/// The opening tag of a standalone `<svg>` of `box`, with the ground filled.
[[nodiscard]] std::string open(SvgBox box, std::string_view ground, std::string_view label);
inline constexpr std::string_view kMono =
    "ui-monospace, 'SF Mono', 'DejaVu Sans Mono', Menlo, Consolas, monospace";
inline constexpr std::string_view kSans =
    "system-ui, -apple-system, 'Segoe UI', 'DejaVu Sans', sans-serif";
/// Advance of one glyph of the monospace stack at 1 px font size (0.6 em,
/// the advance of DejaVu Sans Mono and Menlo), for laying out legends.
inline constexpr double kMonoAdvanceEm = 0.6;
}  // namespace svg

}  // namespace dommel::ui
