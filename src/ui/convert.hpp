#pragma once
// PDF and PNG output by an SVG converter found at run time
//. No
// converter is a build dependency: without one on PATH the export refuses.
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// The output kinds the exports write, from the --out extension.
enum class FigureFormat : std::uint8_t { Svg, Pdf, Png };

/// The format of `out` from its extension (.svg, .pdf, .png, any case), or
/// nothing for another extension.
[[nodiscard]] std::optional<FigureFormat> figure_format(const std::filesystem::path& out);

/// The first converter on `path_env` (a PATH value) that can write `format`:
/// rsvg-convert, then inkscape. Nothing when neither is there.
[[nodiscard]] std::optional<std::filesystem::path> find_converter(std::string_view path_env);

/// The arguments that make `converter` turn `svg` into `out` in `format`.
[[nodiscard]] std::vector<std::string> converter_args(const std::filesystem::path& converter,
                                                      FigureFormat format,
                                                      const std::filesystem::path& svg,
                                                      const std::filesystem::path& out);

/// Writes `svg_text` to `out` as `format`: directly for SVG; for PDF and
/// PNG through a temporary SVG beside `out` and the converter found on
/// PATH, which is named in `note` ("converted with /usr/bin/rsvg-convert").
/// Throws std::runtime_error when no converter is found (naming both), when
/// the converter fails (with its exit status), or when a file cannot be
/// written. The temporary file is removed on every path.
void write_figure(std::string_view svg_text, const std::filesystem::path& out, FigureFormat format,
                  std::string& note);

}  // namespace dommel::ui
