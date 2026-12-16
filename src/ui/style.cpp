#include "ui/style.hpp"

#ifndef _WIN32
#include <sys/ioctl.h>
#include <unistd.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <format>

namespace dommel::ui {

namespace {

constexpr int kFallbackWidth = 80;
constexpr std::string_view kReset = "\x1b[0m";

// Colors: truecolor value and the nearest xterm-256 index,
// checked against nearest_index256 by a test.
constexpr std::array<TokenColor, static_cast<std::size_t>(Token::Count)> kTokens = {{
    {{0xf4, 0xee, 0xf0}, 255},  // Text, white rose
    {{0xb9, 0xa2, 0xaa}, 145},  // Dim
    {{0x7f, 0xd8, 0xd8}, 116},  // Accent, ice teal
    {{0x4f, 0xb0, 0xb3}, 73},   // AccentDeep
    {{0xe9, 0x8b, 0xa0}, 175},  // Rose
    {{0xe8, 0xc2, 0x7a}, 180},  // Amber
    {{0x8f, 0xd9, 0xa8}, 115},  // Ok
    {{0xff, 0x7b, 0x8f}, 210},  // Error
    {{0xb0, 0x64, 0x7a}, 132},  // Rule
}};

// The levels of the xterm 6x6x6 colour cube.
constexpr std::array<int, 6> kCubeLevels = {0, 95, 135, 175, 215, 255};

double linear(std::uint8_t channel) {
  const double c = channel / 255.0;
  // WCAG 2.x relative luminance, sRGB transfer function.
  constexpr double kKnee = 0.03928;
  return c <= kKnee ? c / 12.92 : std::pow((c + 0.055) / 1.055, 2.4);
}

double luminance(Rgb c) {
  return 0.2126 * linear(c.r) + 0.7152 * linear(c.g) + 0.0722 * linear(c.b);
}

int distance2(Rgb a, int r, int g, int b) {
  const int dr = a.r - r;
  const int dg = a.g - g;
  const int db = a.b - b;
  return dr * dr + dg * dg + db * db;
}

}  // namespace

Depth choose_depth(UiChoice choice, const Environment& env) {
  if (choice == UiChoice::Plain) {
    return Depth::None;
  }
  if (choice == UiChoice::Auto) {
    const bool terminal = env.stdout_is_terminal && env.stderr_is_terminal;
    if (!terminal || !env.no_color.empty() || env.term == "dumb" || env.term.empty()) {
      return Depth::None;
    }
  }
  if (env.colorterm == "truecolor" || env.colorterm == "24bit") {
    return Depth::TrueColor;
  }
  return Depth::Ansi256;
}

const TokenColor& token_color(Token token) {
  return kTokens.at(static_cast<std::size_t>(token));
}

std::uint8_t nearest_index256(Rgb rgb) {
  int best = 16;
  int best_d = distance2(rgb, 0, 0, 0);
  for (int r = 0; r < 6; ++r) {
    for (int g = 0; g < 6; ++g) {
      for (int b = 0; b < 6; ++b) {
        const int d = distance2(rgb, kCubeLevels.at(static_cast<std::size_t>(r)),
                                kCubeLevels.at(static_cast<std::size_t>(g)),
                                kCubeLevels.at(static_cast<std::size_t>(b)));
        if (d < best_d) {
          best_d = d;
          best = 16 + 36 * r + 6 * g + b;
        }
      }
    }
  }
  // The grey ramp, indices 232 to 255: level 8 + 10 k.
  constexpr int kRampSteps = 24;
  constexpr int kRampBase = 8;
  constexpr int kRampStride = 10;
  for (int k = 0; k < kRampSteps; ++k) {
    const int v = kRampBase + kRampStride * k;
    const int d = distance2(rgb, v, v, v);
    if (d < best_d) {
      best_d = d;
      best = 232 + k;
    }
  }
  return static_cast<std::uint8_t>(best);
}

Rgb mix(Rgb a, Rgb b, double t) {
  const double u = std::clamp(t, 0.0, 1.0);
  const auto lerp = [u](std::uint8_t x, std::uint8_t y) {
    return static_cast<std::uint8_t>(std::lround(x + (y - x) * u));
  };
  return {lerp(a.r, b.r), lerp(a.g, b.g), lerp(a.b, b.b)};
}

double contrast_ratio(Rgb a, Rgb b) {
  const double la = luminance(a);
  const double lb = luminance(b);
  const double hi = std::max(la, lb);
  const double lo = std::min(la, lb);
  constexpr double kFlare = 0.05;  // WCAG 2.x contrast ratio offset.
  return (hi + kFlare) / (lo + kFlare);
}

#ifndef _WIN32
int terminal_width() {
  winsize ws{};
  if (::ioctl(STDOUT_FILENO, TIOCGWINSZ, &ws) == 0 && ws.ws_col > 0) {
    return ws.ws_col;
  }
  return kFallbackWidth;
}

bool is_terminal(Stream stream) {
  switch (stream) {
    case Stream::In:
      return ::isatty(STDIN_FILENO) != 0;
    case Stream::Out:
      return ::isatty(STDOUT_FILENO) != 0;
    case Stream::Err:
      return ::isatty(STDERR_FILENO) != 0;
  }
  return false;
}
#else
// The terminal UI is POSIX only: a Windows build always prints plain.
int terminal_width() {
  return kFallbackWidth;
}

bool is_terminal(Stream /*stream*/) {
  return false;
}
#endif

std::string Painter::fg_rgb(Rgb rgb, std::string_view text) const {
  switch (depth_) {
    case Depth::None:
      return std::string(text);
    case Depth::Ansi256:
      return std::format("\x1b[38;5;{}m{}{}", nearest_index256(rgb), text, kReset);
    case Depth::TrueColor:
      return std::format("\x1b[38;2;{};{};{}m{}{}", rgb.r, rgb.g, rgb.b, text, kReset);
  }
  return std::string(text);
}

std::string Painter::fg(Token token, std::string_view text) const {
  const TokenColor& c = token_color(token);
  if (depth_ == Depth::Ansi256) {
    return std::format("\x1b[38;5;{}m{}{}", c.index256, text, kReset);
  }
  return fg_rgb(c.rgb, text);
}

std::string Painter::bold(std::string_view text) const {
  if (depth_ == Depth::None) {
    return std::string(text);
  }
  return std::format("\x1b[1m{}{}", text, kReset);
}

}  // namespace dommel::ui
