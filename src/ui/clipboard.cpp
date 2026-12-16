#include "ui/clipboard.hpp"

#include "ui/text.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <format>
#include <stdexcept>

namespace dommel::ui {

namespace {

constexpr std::string_view kAlphabet =
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
constexpr std::size_t kReportChars = 40;
constexpr unsigned kSextet = 0x3FU;
constexpr unsigned kByte = 0xFFU;

std::uint32_t sextet_of(char c) {
  const std::size_t at = kAlphabet.find(c);
  if (at == std::string_view::npos) {
    throw std::invalid_argument(std::format("unbase64: '{}' is not a base64 character", c));
  }
  return static_cast<std::uint32_t>(at);
}

std::size_t count_lines(std::string_view s) {
  if (s.empty()) {
    return 0;
  }
  return static_cast<std::size_t>(std::ranges::count(s, '\n')) + (s.ends_with('\n') ? 0 : 1);
}

}  // namespace

std::string base64(std::string_view bytes) {
  std::string out;
  out.reserve(((bytes.size() + 2) / 3) * 4);
  for (std::size_t i = 0; i < bytes.size(); i += 3) {
    const std::size_t n = std::min<std::size_t>(3, bytes.size() - i);
    std::uint32_t v = 0;
    for (std::size_t k = 0; k < 3; ++k) {
      v = (v << 8U) | (k < n ? static_cast<std::uint8_t>(bytes[i + k]) : 0U);
    }
    for (std::size_t k = 0; k < 4; ++k) {
      out += k <= n ? kAlphabet[(v >> (18U - (6U * k))) & kSextet] : '=';
    }
  }
  return out;
}

std::string unbase64(std::string_view text) {
  if (text.size() % 4 != 0) {
    throw std::invalid_argument("unbase64: the length is not a multiple of 4");
  }
  std::string out;
  for (std::size_t i = 0; i < text.size(); i += 4) {
    std::uint32_t v = 0;
    std::size_t pad = 0;
    for (std::size_t k = 0; k < 4; ++k) {
      const char c = text[i + k];
      pad += c == '=' ? 1 : 0;
      v = (v << 6U) | (c == '=' ? 0U : sextet_of(c));
    }
    if (pad > 2) {
      throw std::invalid_argument("unbase64: more than two padding characters in a group");
    }
    for (std::size_t k = 0; k < 3 - pad; ++k) {
      out += static_cast<char>((v >> (16U - (8U * k))) & kByte);
    }
  }
  return out;
}

Copy osc52(std::string_view text, std::size_t cap) {
  std::string_view sent = text;
  if (sent.size() > cap) {
    const std::size_t end = text.rfind('\n', cap);
    sent = end == std::string_view::npos ? text.substr(0, 0) : text.substr(0, end + 1);
  }
  Copy c;
  c.text = std::string(sent);
  c.lines = count_lines(sent);
  c.dropped = count_lines(text) - c.lines;
  c.sequence = "\x1b]52;c;" + base64(sent) + "\x07";
  return c;
}

bool osc52_possible(std::string_view term, bool stdout_is_tty) {
  return stdout_is_tty && !term.empty() && term != "dumb";
}

std::string mouse_modes(bool on) {
  constexpr std::array<std::string_view, 4> kModes = {"1000", "1003", "1015", "1006"};
  std::string out;
  for (const std::string_view m : kModes) {
    out += std::format("\x1b[?{}{}", m, on ? 'h' : 'l');
  }
  return out;
}

std::string copy_report(const Copy& c) {
  std::string head = c.text.substr(0, c.text.find('\n'));
  head = ellipsize(head, kReportChars);
  if (c.dropped > 0) {
    return std::format("copied first {} lines of {} (the {} kB cap): {}", c.lines,
                       c.lines + c.dropped, kMaxCopyBytes / 1000, head);
  }
  return "copied: " + head;
}

}  // namespace dommel::ui
