#include "ui/text.hpp"

#include <algorithm>
#include <cmath>
#include <format>

namespace dommel::ui {

namespace {

bool starts_glyph(char c) {
  return (static_cast<unsigned char>(c) & 0xC0U) != 0x80U;
}

}  // namespace

std::size_t glyph_count(std::string_view text) {
  std::size_t n = 0;
  for (const char c : text) {
    n += starts_glyph(c) ? 1U : 0U;
  }
  return n;
}

std::string ellipsize(std::string_view text, std::size_t width) {
  if (width == 0) {
    return {};
  }
  if (glyph_count(text) <= width) {
    return std::string(text);
  }
  std::string out;
  std::size_t kept = 0;
  for (const char c : text) {
    if (starts_glyph(c)) {
      if (kept + 1 == width) {
        break;
      }
      ++kept;
    }
    out += c;
  }
  return out + "\xe2\x80\xa6";
}

namespace {

// The byte offset after the first `glyphs` glyphs of `text`.
std::size_t bytes_of_glyphs(std::string_view text, std::size_t glyphs) {
  std::size_t seen = 0;
  for (std::size_t i = 0; i < text.size(); ++i) {
    if (starts_glyph(text[i])) {
      if (seen == glyphs) {
        return i;
      }
      ++seen;
    }
  }
  return text.size();
}

void wrap_line(std::string_view line, std::size_t width, std::vector<std::string>& out) {
  while (glyph_count(line) > width) {
    const std::size_t limit = bytes_of_glyphs(line, width);
    std::size_t cut = line.rfind(' ', limit);
    const bool at_space = cut != std::string_view::npos && cut > 0;
    if (!at_space) {
      cut = limit;
    }
    out.emplace_back(line.substr(0, cut));
    line.remove_prefix(at_space ? cut + 1 : cut);
  }
  out.emplace_back(line);
}

}  // namespace

std::vector<std::string> wrap(std::string_view text, std::size_t width) {
  std::vector<std::string> out;
  if (width == 0) {
    return out;
  }
  for (std::size_t at = text.find('\n'); at != std::string_view::npos; at = text.find('\n')) {
    wrap_line(text.substr(0, at), width, out);
    text.remove_prefix(at + 1);
  }
  wrap_line(text, width, out);
  return out;
}

namespace {

// `v` (> 0) rounded to 2 significant figures, in plain notation: "10",
// "7.1", "120", "0.25".
std::string two_figures(double v) {
  const int digits = static_cast<int>(std::floor(std::log10(v)));
  const double unit = std::pow(10.0, digits - 1);
  const double rounded = std::round(v / unit) * unit;
  const int decimals = std::max(0, 1 - static_cast<int>(std::floor(std::log10(rounded))));
  return std::format("{:.{}f}", rounded, decimals);
}

std::string wall_text(double wall_s) {
  return wall_s < kMinTimedWallS ? std::format("{:.3f} s", wall_s)
                                 : std::format("{:.1f} s", wall_s);
}

}  // namespace

std::string sim_seconds_text(double s) {
  constexpr double kMilli = 1e-3;
  constexpr double kMicro = 1e-6;
  if (s >= 1.0 || s == 0.0) {
    return std::format("{:.3g} s", s);
  }
  return s >= kMilli ? std::format("{:.3g} ms", s / kMilli) : std::format("{:.3g} us", s / kMicro);
}

std::string run_time_text(double sim_s, double wall_s) {
  std::string out =
      std::format("{} simulated in {} wall", sim_seconds_text(sim_s), wall_text(wall_s));
  if (wall_s >= kMinTimedWallS && sim_s > 0.0) {
    const double ratio = sim_s / wall_s;
    out += ratio >= 1.0 ? std::format(" ({}x faster than real time)", two_figures(ratio))
                        : std::format(" ({}x slower than real time)", two_figures(1.0 / ratio));
  }
  return out;
}

std::string running_time_text(double t_s, double t_end_s, double wall_s) {
  return std::format("t {:.2f} of {} simulated, {} wall", t_s, sim_seconds_text(t_end_s),
                     wall_text(wall_s));
}

}  // namespace dommel::ui
