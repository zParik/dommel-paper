#include "ui/figure.hpp"

#include <cctype>
#include <format>
#include <stdexcept>

namespace dommel::ui {

PlotSpec svg_plot_spec(const Group& g, const PaneContext& c, double width_px) {
  return build_plot_columns(g, c, svg_plot_columns(width_px));
}

std::string stack_svg(std::span<const PlotSpec> specs, Theme theme, SvgBox panel) {
  if (specs.empty()) {
    throw std::invalid_argument("stack_svg: no plots");
  }
  if (specs.size() == 1) {
    return render_plot_svg(specs.front(), theme, panel);
  }
  const SvgBox all{.width_px = panel.width_px,
                   .height_px = panel.height_px * static_cast<double>(specs.size())};
  std::string out =
      svg::open(all, paint_hex(theme, Paint::Ground), std::format("{} plots", specs.size()));
  for (std::size_t i = 0; i < specs.size(); ++i) {
    out += std::format("<g transform=\"translate(0,{})\">",
                       svg::num(panel.height_px * static_cast<double>(i)));
    out += render_plot_svg(specs[i], theme, panel);
    out += "</g>";
  }
  return out + "</svg>\n";
}

std::string figure_file_name(std::string_view kind,
                             std::optional<std::pair<double, double>> window_s) {
  std::string name;
  for (const char ch : kind) {
    const bool keep = std::isalnum(static_cast<unsigned char>(ch)) != 0 || ch == '_' || ch == '-';
    name += keep ? ch : '_';
  }
  if (name.empty()) {
    name = "plot";
  }
  if (window_s) {
    constexpr double kMsPerS = 1000.0;
    name += std::format("_{:.0f}-{:.0f}ms", window_s->first * kMsPerS, window_s->second * kMsPerS);
  }
  return name + ".svg";
}

}  // namespace dommel::ui
