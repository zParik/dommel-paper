#include "emt/probe_spec.hpp"

#include "util/text.hpp"

#include <algorithm>
#include <cctype>
#include <optional>
#include <string_view>

namespace dommel::emt::detail {

namespace {

bool kind_char(char ch) {
  return (ch >= 'a' && ch <= 'z') || (ch >= '0' && ch <= '9') || ch == '_';
}

/// "<kind>(...)" with at least one character each side of the '(' at
/// `open`, closed by ')' at the end, the kind starting with a lower-case
/// letter.
bool has_call_shape(std::string_view spec, std::size_t open) {
  return open != std::string_view::npos && open != 0 && spec.size() >= open + 3 &&
         spec.back() == ')' && spec.front() >= 'a' && spec.front() <= 'z';
}

/// The name is never empty, never contains a nested '(' or ')' (e.g.
/// "v(a(b))") and is never padded with whitespace.
bool valid_name(std::string_view inner) {
  return inner.find_first_of("()") == std::string_view::npos &&
         std::isspace(static_cast<unsigned char>(inner.front())) == 0 &&
         std::isspace(static_cast<unsigned char>(inner.back())) == 0;
}

}  // namespace

std::optional<int> parse_bus_number(std::string_view text) {
  const bool canonical = !text.empty() && std::ranges::all_of(text, [](char ch) {
    return ch >= '0' && ch <= '9';
  }) && (text.size() == 1 || text.front() != '0');
  if (!canonical) {
    return std::nullopt;
  }
  return util::parse_whole<int>(text);
}

std::optional<ProbeSpec> split_probe_spec(std::string_view spec) {
  const auto open = spec.find('(');
  if (!has_call_shape(spec, open)) {
    return std::nullopt;
  }
  const std::string_view kind = spec.substr(0, open);
  const std::string_view inner = spec.substr(open + 1, spec.size() - open - 2);
  if (!std::ranges::all_of(kind, kind_char) || !valid_name(inner)) {
    return std::nullopt;
  }
  return ProbeSpec{.kind = kind, .name = inner};
}

}  // namespace dommel::emt::detail
