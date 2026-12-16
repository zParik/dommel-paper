#include "ui/run_dir.hpp"

#include <charconv>
#include <cstdint>
#include <format>
#include <fstream>
#include <stdexcept>
#include <system_error>

namespace dommel::ui {

namespace {

constexpr int kHexBase = 16;
constexpr unsigned kAsciiEnd = 0x80;
constexpr std::size_t kUnicodeDigits = 4;

// The JSON string starting at s[pos] == '"', decoded; nothing when it is
// malformed or uses an escape this reader does not decode.
std::optional<std::string> json_string_at(std::string_view s, std::size_t pos) {
  std::string out;
  for (std::size_t i = pos + 1; i < s.size(); ++i) {
    const char c = s[i];
    if (c == '"') {
      return out;
    }
    if (c != '\\') {
      out += c;
      continue;
    }
    if (++i >= s.size()) {
      return std::nullopt;
    }
    switch (s[i]) {
      case '"':
      case '\\':
      case '/':
        out += s[i];
        break;
      case 'n':
        out += '\n';
        break;
      case 't':
        out += '\t';
        break;
      case 'u': {
        if (i + kUnicodeDigits >= s.size()) {
          return std::nullopt;
        }
        unsigned code = 0;
        const std::string_view hex = s.substr(i + 1, kUnicodeDigits);
        const auto [end, ec] = std::from_chars(hex.data(), hex.data() + hex.size(), code, kHexBase);
        if (ec != std::errc{} || end != hex.data() + hex.size() || code >= kAsciiEnd) {
          return std::nullopt;
        }
        out += static_cast<char>(code);
        i += kUnicodeDigits;
        break;
      }
      default:
        return std::nullopt;
    }
  }
  return std::nullopt;
}

}  // namespace

RunPaths run_paths(const std::filesystem::path& arg) {
  std::error_code ec;
  if (std::filesystem::is_directory(arg, ec)) {
    const std::filesystem::path csv = arg / "run.csv";
    if (!std::filesystem::is_regular_file(csv, ec)) {
      throw std::runtime_error(std::format(
          "{} holds no run.csv (press w in dommel tui after a run to write one)", arg.string()));
    }
    return {.dir = arg, .csv = csv};
  }
  if (std::filesystem::is_regular_file(arg, ec)) {
    return {.dir = arg.has_parent_path() ? arg.parent_path() : std::filesystem::path("."),
            .csv = arg};
  }
  throw std::runtime_error(std::format("{}: no such run CSV or run directory", arg.string()));
}

std::optional<std::string> json_string_field(std::string_view json, std::string_view key) {
  const std::string needle = std::format("\"{}\"", key);
  std::size_t at = json.find(needle);
  while (at != std::string_view::npos) {
    std::size_t p = at + needle.size();
    while (p < json.size() && (json[p] == ' ' || json[p] == '\n' || json[p] == '\t')) {
      ++p;
    }
    if (p < json.size() && json[p] == ':') {
      ++p;
      while (p < json.size() && (json[p] == ' ' || json[p] == '\n' || json[p] == '\t')) {
        ++p;
      }
      return p < json.size() && json[p] == '"' ? json_string_at(json, p) : std::nullopt;
    }
    at = json.find(needle, at + 1);
  }
  return std::nullopt;
}

std::string read_text(const std::filesystem::path& path, std::size_t cap_bytes) {
  std::error_code ec;
  const std::uintmax_t size = std::filesystem::file_size(path, ec);
  if (ec) {
    throw std::runtime_error(std::format("cannot read {}: {}", path.string(), ec.message()));
  }
  if (size > cap_bytes) {
    throw std::runtime_error(std::format("{} is {} bytes, over the {} byte limit for this file",
                                         path.string(), size, cap_bytes));
  }
  std::ifstream f(path, std::ios::binary);
  std::string text(static_cast<std::size_t>(size), '\0');
  f.read(text.data(), static_cast<std::streamsize>(size));
  if (!f) {
    throw std::runtime_error(std::format("cannot read {}", path.string()));
  }
  return text;
}

}  // namespace dommel::ui
