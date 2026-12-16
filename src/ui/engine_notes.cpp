#include "ui/engine_notes.hpp"

#include <charconv>
#include <format>
#include <vector>

namespace dommel::ui {

namespace {

std::optional<double> number(std::string_view s) {
  double v = 0.0;
  const auto [end, ec] = std::from_chars(s.data(), s.data() + s.size(), v);
  if (ec != std::errc{} || end != s.data() + s.size()) {
    return std::nullopt;
  }
  return v;
}

// `s` without `prefix`, or nullopt when it does not start with it.
std::optional<std::string_view> after(std::string_view s, std::string_view prefix) {
  if (!s.starts_with(prefix)) {
    return std::nullopt;
  }
  return s.substr(prefix.size());
}

std::vector<std::string_view> split(std::string_view s, std::string_view sep) {
  std::vector<std::string_view> out;
  for (std::size_t at = s.find(sep); at != std::string_view::npos; at = s.find(sep)) {
    out.push_back(s.substr(0, at));
    s.remove_prefix(at + sep.size());
  }
  out.push_back(s);
  return out;
}

std::string_view tap_outcome(std::string_view status) {
  if (status == "in_band") {
    return "the controlled voltage is in its band";
  }
  if (status == "moved") {
    return "the tap moved to bring the voltage into its band";
  }
  if (status == "at_limit") {
    return "the tap is at its end position";
  }
  if (status == "out_of_band") {
    return "the tap could not bring the voltage into its band";
  }
  if (status == "inactive") {
    return "the tap control is off";
  }
  return {};
}

// "tap_control: transformer F-T 'id' (source): status, position p of 0..n,
// ratio r, bus b at v pu (band lo..hi)".
std::optional<std::string> tap_note(std::string_view rest) {
  const std::size_t open = rest.find(" (");
  const std::size_t close = rest.find("): ");
  if (open == std::string_view::npos || close == std::string_view::npos || close < open) {
    return std::nullopt;
  }
  const std::string_view name = rest.substr(0, open);
  const std::vector<std::string_view> parts = split(rest.substr(close + 3), ", ");
  constexpr std::size_t kParts = 4;
  if (parts.size() != kParts) {
    return std::nullopt;
  }
  const std::string_view outcome = tap_outcome(parts[0]);
  const std::optional<std::string_view> position = after(parts[1], "position ");
  const std::optional<std::string_view> bus = after(parts[3], "bus ");
  if (outcome.empty() || !position || !bus) {
    return std::nullopt;
  }
  const std::size_t at = bus->find(" at ");
  const std::size_t pu = bus->find(" pu (band ");
  if (at == std::string_view::npos || pu == std::string_view::npos || !bus->ends_with(")")) {
    return std::nullopt;
  }
  const std::optional<double> v = number(bus->substr(at + 4, pu - at - 4));
  const std::string_view band = bus->substr(pu + 10, bus->size() - pu - 11);
  const std::size_t dots = band.find("..");
  const std::optional<double> lo = number(band.substr(0, dots));
  const std::optional<double> hi =
      dots == std::string_view::npos ? std::nullopt : number(band.substr(dots + 2));
  if (!v || !lo || !hi) {
    return std::nullopt;
  }
  return std::format(
      "Transformer {}: {} (tap position {}); bus {} at {:.3f} pu, band {:.3g} to "
      "{:.3g} pu",
      name, outcome, *position, bus->substr(0, at), *v, *lo, *hi);
}

// "dommel: note: event E at Ts snapped to Gs".
std::optional<std::string> snapped_note(std::string_view rest) {
  const std::size_t at = rest.find(" at ");
  const std::size_t to = rest.find("s snapped to ");
  if (at == std::string_view::npos || to == std::string_view::npos || !rest.ends_with("s")) {
    return std::nullopt;
  }
  const std::optional<double> t = number(rest.substr(at + 4, to - at - 4));
  const std::optional<double> g = number(rest.substr(to + 13, rest.size() - to - 14));
  if (!t || !g) {
    return std::nullopt;
  }
  return std::format("Event {} at {:.6g} s moved to the time step at {:.6g} s", rest.substr(0, at),
                     *t, *g);
}

// "q_limit: WHO held at its maximum Q Mvar".
std::optional<std::string> q_limit_note(std::string_view rest) {
  const std::size_t held = rest.find(" held at its ");
  if (held == std::string_view::npos || !rest.ends_with(" Mvar")) {
    return std::nullopt;
  }
  const std::string_view tail = rest.substr(held + 13, rest.size() - held - 18);
  const std::size_t space = tail.find(' ');
  const std::optional<double> q =
      space == std::string_view::npos ? std::nullopt : number(tail.substr(space + 1));
  if (!q) {
    return std::nullopt;
  }
  return std::format("The power flow held {} at its reactive {} limit, {:.1f} Mvar",
                     rest.substr(0, held), tail.substr(0, space), *q);
}

}  // namespace

std::optional<std::string> plain_note(std::string_view line) {
  if (const auto rest = after(line, "tap_control: transformer ")) {
    return tap_note(*rest);
  }
  if (const auto rest = after(line, "dommel: note: event ")) {
    return snapped_note(*rest);
  }
  if (const auto rest = after(line, "q_limit: ")) {
    return q_limit_note(*rest);
  }
  // report_q_limits' warning: "generator 'id' at bus b: Q q Mvar is above
  // its maximum m Mvar" reads as it is; other warnings stay in the log.
  if (const auto rest = after(line, "dommel: warning: generator '")) {
    if (rest->find(" Mvar is ") != std::string_view::npos) {
      return "Warning: generator '" + std::string(*rest);
    }
  }
  return std::nullopt;
}

}  // namespace dommel::ui
