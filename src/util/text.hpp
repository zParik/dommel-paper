#pragma once

// Whitespace trimming and whole-token number parsing for the readers of text
// files. Whitespace is space, tab, CR and LF, so a line ended by CR LF reads
// as one ended by LF.

#include <charconv>
#include <optional>
#include <string_view>
#include <system_error>
#include <type_traits>

namespace dommel::util {

inline constexpr std::string_view kWhitespace = " \t\r\n";

/// `s` without leading and trailing whitespace.
[[nodiscard]] inline std::string_view trim(std::string_view s) noexcept {
  const auto begin = s.find_first_not_of(kWhitespace);
  if (begin == std::string_view::npos) {
    return {};
  }
  const auto end = s.find_last_not_of(kWhitespace);
  return s.substr(begin, end - begin + 1);
}

/// `s` without trailing whitespace (a sysfs or procfs value ends in LF).
[[nodiscard]] inline std::string_view trim_end(std::string_view s) noexcept {
  const auto end = s.find_last_not_of(kWhitespace);
  return end == std::string_view::npos ? std::string_view{} : s.substr(0, end + 1);
}

/// The number `text` spells, all of it: no leading space, no trailing
/// characters, not empty; nullopt otherwise. std::from_chars' grammar, so a
/// leading '+' is refused and floating-point types read "nan" and "inf".
template <class T>
[[nodiscard]] std::optional<T> parse_whole(std::string_view text, int base = 10) {
  T value{};
  const char* const last = text.data() + text.size();
  const auto [end, ec] = [&] {
    if constexpr (std::is_integral_v<T>) {
      return std::from_chars(text.data(), last, value, base);
    } else {
      return std::from_chars(text.data(), last, value);
    }
  }();
  if (text.empty() || ec != std::errc{} || end != last) {
    return std::nullopt;
  }
  return value;
}

}  // namespace dommel::util
