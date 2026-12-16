#pragma once

#include <cstdint>
#include <string>
#include <string_view>

namespace dommel::ui {

/// How many colours the terminal takes. `None` is the plain mode: no escape
/// sequence of any kind leaves the program.
enum class Depth : std::uint8_t { None, Ansi256, TrueColor };

/// What `--ui` asked for.
enum class UiChoice : std::uint8_t { Auto, Plain, Pretty, Static };

/// The facts the mode depends on, read from the process by the caller so the
/// decision itself is a pure function.
struct Environment {
  bool stdout_is_terminal = false;
  bool stderr_is_terminal = false;
  std::string_view no_color;   ///< $NO_COLOR, empty when unset or empty.
  std::string_view term;       ///< $TERM, empty when unset.
  std::string_view colorterm;  ///< $COLORTERM, empty when unset.
};

/// The colour depth for the environment. `Pretty` and `Static` force colour
/// (tests; `Static` also keeps the launch banner from moving);
/// `Auto` needs both streams on a terminal, no NO_COLOR and TERM other than
/// `dumb`; `Plain` is `Depth::None` always.
[[nodiscard]] Depth choose_depth(UiChoice choice, const Environment& env);

/// The colour tokens. Each carries its truecolor value and the
/// nearest xterm-256 index, so the two depths show the same design.
enum class Token : std::uint8_t {
  Text,
  Dim,
  Accent,
  AccentDeep,
  Rose,
  Amber,
  Ok,
  Error,
  Rule,
  Count
};

struct Rgb {
  std::uint8_t r;
  std::uint8_t g;
  std::uint8_t b;
};

struct TokenColor {
  Rgb rgb;
  std::uint8_t index256;
};

[[nodiscard]] const TokenColor& token_color(Token token);

/// Wraps text in the escape sequences of one depth. With `Depth::None` every
/// method returns its input unchanged.
class Painter {
 public:
  explicit Painter(Depth depth) : depth_(depth) {}

  [[nodiscard]] Depth depth() const {
    return depth_;
  }
  [[nodiscard]] bool colour() const {
    return depth_ != Depth::None;
  }
  /// Foreground colour of `token` around `text`, reset after.
  [[nodiscard]] std::string fg(Token token, std::string_view text) const;
  /// Foreground colour from an arbitrary rgb (the banner gradient).
  [[nodiscard]] std::string fg_rgb(Rgb rgb, std::string_view text) const;
  [[nodiscard]] std::string bold(std::string_view text) const;

 private:
  Depth depth_;
};

/// The xterm-256 index nearest to `rgb` (6x6x6 cube and grey ramp).
[[nodiscard]] std::uint8_t nearest_index256(Rgb rgb);

/// Linear interpolation of two colours, `t` in [0, 1].
[[nodiscard]] Rgb mix(Rgb a, Rgb b, double t);

/// WCAG 2.x contrast ratio of two colours.
[[nodiscard]] double contrast_ratio(Rgb a, Rgb b);

/// The terminal's width in columns from the TIOCGWINSZ of stdout, or the
/// 80-column fallback when it is not a terminal.
[[nodiscard]] int terminal_width();

/// The process's own standard streams.
enum class Stream : std::uint8_t { In, Out, Err };

/// Whether the process's stdin, stdout or stderr is a terminal (always false on
/// Windows, where the UI is not built).
[[nodiscard]] bool is_terminal(Stream stream);

}  // namespace dommel::ui
