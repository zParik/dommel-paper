#include "ui/summary.hpp"

#include <algorithm>
#include <format>
#include <fstream>
#include <ostream>
#include <vector>

namespace dommel::ui {

namespace {

constexpr std::size_t kMinBoxWidth = 40;
constexpr std::size_t kMaxBoxWidth = 100;
constexpr std::uint64_t kKiB = 1024;

std::size_t glyphs(std::string_view text) {
  std::size_t n = 0;
  for (const char c : text) {
    n += (static_cast<unsigned char>(c) & 0xC0) != 0x80 ? 1 : 0;
  }
  return n;
}

/// `text` cut to `width` glyphs, with a trailing tilde when it was longer.
std::string fit(std::string_view text, std::size_t width) {
  if (glyphs(text) <= width) {
    return std::string(text);
  }
  std::string out;
  std::size_t n = 0;
  for (const char c : text) {
    if ((static_cast<unsigned char>(c) & 0xC0) != 0x80) {
      if (n + 1 == width) {
        return out + "~";
      }
      ++n;
    }
    out += c;
  }
  return out;
}

bool is_key_value(std::string_view line) {
  const std::size_t colon = line.find(": ");
  if (colon == std::string_view::npos || colon == 0 || line.starts_with("dommel:")) {
    return false;
  }
  return std::ranges::none_of(line.substr(0, colon), [](char c) { return c == ' '; });
}

/// `text` broken at spaces into lines of at most `width` glyphs; a word longer
/// than a line stays whole and is cut by fit() when drawn.
std::vector<std::string> wrap(std::string_view text, std::size_t width) {
  std::vector<std::string> lines;
  std::string current;
  while (!text.empty()) {
    const std::size_t space = text.find(' ');
    const std::string_view word = text.substr(0, space);
    text = space == std::string_view::npos ? std::string_view{} : text.substr(space + 1);
    if (!current.empty() && glyphs(current) + 1 + glyphs(word) > width) {
      lines.push_back(std::move(current));
      current.clear();
    }
    current += current.empty() ? "" : " ";
    current += word;
  }
  if (!current.empty()) {
    lines.push_back(std::move(current));
  }
  return lines;
}

std::string_view strip_prefix(std::string_view line, std::string_view prefix) {
  return line.substr(prefix.size());
}

}  // namespace

std::optional<std::uint64_t> peak_resident_bytes() {
  std::ifstream status("/proc/self/status");
  std::string line;
  while (std::getline(status, line)) {
    if (line.starts_with("VmHWM:")) {
      return std::stoull(line.substr(6)) * kKiB;  // The kernel reports kB (1024 bytes).
    }
  }
  return std::nullopt;
}

std::string bytes_text(std::uint64_t bytes) {
  constexpr double kUnit = 1024.0;
  const auto value = static_cast<double>(bytes);
  if (value >= kUnit * kUnit * kUnit) {
    return std::format("{:.1f} GiB", value / (kUnit * kUnit * kUnit));
  }
  if (value >= kUnit * kUnit) {
    return std::format("{:.1f} MiB", value / (kUnit * kUnit));
  }
  return std::format("{:.1f} KiB", value / kUnit);
}

SummaryContent parse_summary(std::string_view captured) {
  SummaryContent content;
  while (!captured.empty()) {
    const std::size_t eol = captured.find('\n');
    const std::string_view line = captured.substr(0, eol);
    captured = eol == std::string_view::npos ? std::string_view{} : captured.substr(eol + 1);
    if (line.empty()) {
      continue;
    }
    if (line.starts_with("dommel: warning: ")) {
      content.warnings.emplace_back("warning: " +
                                    std::string(strip_prefix(line, "dommel: warning: ")));
    } else if (line.starts_with("dommel: note: ")) {
      content.warnings.emplace_back("note: " + std::string(strip_prefix(line, "dommel: note: ")));
    } else if (line.starts_with("dommel: error: ")) {
      content.errors.emplace_back(strip_prefix(line, "dommel: error: "));
    } else if (is_key_value(line)) {
      const std::size_t colon = line.find(": ");
      content.rows.emplace_back(std::string(line.substr(0, colon)),
                                std::string(line.substr(colon + 2)));
    } else {
      content.other.emplace_back(line);
    }
  }
  return content;
}

void print_summary_box(std::ostream& out, const Painter& paint, std::string_view title, bool ok,
                       const SummaryContent& content, std::size_t width) {
  const std::size_t box_w = std::clamp(width, kMinBoxWidth, kMaxBoxWidth);
  const std::size_t inner = box_w - 4;  // Border and one space of padding each side.
  std::size_t key_w = 0;
  for (const auto& [key, value] : content.rows) {
    key_w = std::max(key_w, glyphs(key));
  }
  key_w = std::min(key_w, inner / 2);
  const auto line = [&](const std::string& styled, std::size_t shown) {
    out << paint.fg(Token::Rule, "│") << ' ' << styled << std::string(inner - shown, ' ') << ' '
        << paint.fg(Token::Rule, "│") << '\n';
  };
  const auto rule = [&](std::string_view left, std::string_view right) {
    std::string bar;
    for (std::size_t i = 0; i + 2 < box_w; ++i) {
      bar += "─";
    }
    out << paint.fg(Token::Rule, std::string(left) + bar + std::string(right)) << '\n';
  };
  rule("╭", "╮");
  const std::string head = fit(title, inner - 2);
  line(paint.fg(ok ? Token::Ok : Token::Error, ok ? "✓ " : "✗ ") +
           paint.fg(Token::Rose, paint.bold(head)),
       glyphs(head) + 2);
  rule("├", "┤");
  for (const auto& [key, value] : content.rows) {
    const std::string k = fit(key, key_w);
    const std::string v = fit(value, inner - key_w - 2);
    line(paint.fg(Token::Dim, k) + std::string(key_w - glyphs(k) + 2, ' ') +
             paint.fg(Token::Text, v),
         key_w + 2 + glyphs(v));
  }
  const auto section = [&](const std::vector<std::string>& lines, Token token) {
    if (lines.empty()) {
      return;
    }
    rule("├", "┤");
    for (const std::string& text : lines) {
      for (const std::string& piece : wrap(text, inner)) {
        const std::string t = fit(piece, inner);
        line(paint.fg(token, t), glyphs(t));
      }
    }
  };
  section(content.warnings, Token::Amber);
  section(content.errors, Token::Error);
  section(content.other, Token::Dim);
  rule("╰", "╯");
}

}  // namespace dommel::ui
