#pragma once
// Escape sequences the view writes itself. Copy to the terminal's clipboard
// with OSC 52: ESC ] 52 ; c ; <base64> BEL, which
// kitty, foot, wezterm, alacritty, iTerm2 and tmux (set-clipboard on)
// accept. The text is cut at whole lines to kMaxCopyBytes so a pasted
// table never ends mid-row.

#include <cstddef>
#include <string>
#include <string_view>

namespace dommel::ui {

/// The most text one copy sends [bytes]: 100 kB, under the payload limits
/// terminals apply to OSC 52 (kitty's default read/write limit is larger;
/// tmux passes up to its own buffer size).
inline constexpr std::size_t kMaxCopyBytes = 100'000;

/// Standard base64 (RFC 4648, section 4) with padding.
[[nodiscard]] std::string base64(std::string_view bytes);
/// The bytes of a base64 text (the inverse of base64(); throws
/// std::invalid_argument on a character outside the alphabet).
[[nodiscard]] std::string unbase64(std::string_view text);

/// One copy: the escape sequence and what it holds.
struct Copy {
  std::string sequence;     ///< ESC ] 52 ; c ; <base64> BEL
  std::string text;         ///< the text sent (the cut text when cut)
  std::size_t lines = 0;    ///< lines sent
  std::size_t dropped = 0;  ///< lines left out by the cap
};

/// The OSC 52 copy of `text`, cut at a line end to at most `cap` bytes.
[[nodiscard]] Copy osc52(std::string_view text, std::size_t cap = kMaxCopyBytes);

/// False when the terminal is known not to take OSC 52: no terminal on
/// stdout or TERM unset, empty or "dumb".
[[nodiscard]] bool osc52_possible(std::string_view term, bool stdout_is_tty);

/// The DEC private modes FTXUI turns on for mouse tracking
/// (ScreenInteractive::Install: 1000 VT200, 1003 any event, 1015 urxvt,
/// 1006 SGR), set (`on`) or reset, in the order FTXUI sets them. Resetting
/// them hands the mouse back to the terminal, whose own drag-select then
/// works.
[[nodiscard]] std::string mouse_modes(bool on);

/// The footer's report of a copy: "copied: <first 40 chars>" or "copied
/// first N lines of M: ..." when cut.
[[nodiscard]] std::string copy_report(const Copy& c);

}  // namespace dommel::ui
