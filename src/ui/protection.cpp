#include "ui/protection.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <format>
#include <ranges>
#include <utility>

namespace dommel::ui {

namespace {

struct Code {
  std::string_view engine;
  std::string_view ansi;
  ElementKind kind;
};

// The engine's element codes (src/protection/relay.cpp): a generator relay
// names its elements by ANSI device number, an inverter relay by the
// PRC-029 letters; both map to the ANSI number (C37.2: 27 undervoltage, 59
// overvoltage, 81U/81O under- and overfrequency, 81R rate of change).
constexpr std::array<Code, 8> kCodes = {{
    {"27", "27", ElementKind::Undervoltage},
    {"UV", "27", ElementKind::Undervoltage},
    {"59", "59", ElementKind::Overvoltage},
    {"OV", "59", ElementKind::Overvoltage},
    {"81U", "81U", ElementKind::Underfrequency},
    {"UF", "81U", ElementKind::Underfrequency},
    {"81O", "81O", ElementKind::Overfrequency},
    {"OF", "81O", ElementKind::Overfrequency},
}};

constexpr double kNominalPu = 1.0;
constexpr double kNominalRocofHzPerS = 0.0;
constexpr double kSig3Plain = 1000.0;  // from here sig3 prints whole numbers
// Ranks before every scored element: a tripped one, then one never scored.
constexpr double kRankTripped = -2.0;
constexpr double kRankUnscored = -1.0;

std::vector<std::string_view> words_of(std::string_view s) {
  std::vector<std::string_view> out;
  for (const auto w : std::views::split(s, ' ')) {
    if (!w.empty()) {
      out.emplace_back(w.begin(), w.end());
    }
  }
  return out;
}

std::optional<double> number(std::string_view s) {
  double v = 0.0;
  const auto [end, ec] = std::from_chars(s.data(), s.data() + s.size(), v);
  if (ec != std::errc{} || end != s.data() + s.size()) {
    return std::nullopt;
  }
  return v;
}

bool is_comparison(std::string_view s) {
  return s == "<" || s == "<=" || s == ">" || s == ">=";
}

const Code* code_of(std::string_view s) {
  const auto* it = std::ranges::find(kCodes, s, &Code::engine);
  return it == kCodes.end() ? nullptr : &*it;
}

// "<code> <cmp> <pickup> <unit> for <delay> s", with "curve <i>" after the
// code for a curve point.
std::optional<ElementInfo> parse_timed(const std::vector<std::string_view>& w) {
  constexpr std::size_t kPlain = 7;
  constexpr std::size_t kCurve = 9;
  const bool curve = w.size() == kCurve && w[1] == "curve";
  if (w.size() != kPlain && !curve) {
    return std::nullopt;
  }
  const std::size_t at = curve ? 2 : 0;  // the words before the comparison, past the code
  const Code* c = code_of(w[0]);
  const std::optional<double> pickup = number(w[at + 2]);
  const std::optional<double> delay = number(w[at + 5]);
  if (c == nullptr || !is_comparison(w[at + 1]) || !pickup || w[at + 4] != "for" || !delay ||
      w[at + 6] != "s") {
    return std::nullopt;
  }
  return ElementInfo{.kind = c->kind,
                     .ansi = std::string(c->ansi),
                     .curve = curve ? std::optional<std::string>(std::string(w[2])) : std::nullopt,
                     .comparison = std::string(w[at + 1]),
                     .pickup = *pickup,
                     .unit = std::string(w[at + 3]),
                     .delay_s = *delay};
}

std::string_view kind_words(ElementKind k) {
  switch (k) {
    case ElementKind::Undervoltage:
      return "undervoltage";
    case ElementKind::Overvoltage:
      return "overvoltage";
    case ElementKind::Underfrequency:
      return "underfrequency";
    case ElementKind::Overfrequency:
      return "overfrequency";
    case ElementKind::Rocof:
      return "rate of change of frequency";
  }
  return "element";
}

std::string_view comparison_glyph(std::string_view c) {
  if (c == "<=") {
    return "≤";
  }
  if (c == ">=") {
    return "≥";
  }
  return c;
}

double nominal_of(std::string_view unit, double f_nominal_hz) {
  if (unit == "Hz") {
    return f_nominal_hz;
  }
  if (unit == "Hz/s") {
    return kNominalRocofHzPerS;
  }
  return kNominalPu;
}

// An element named by the engine without a setting in its name: the
// inverter's own DC-link protection.
std::string other_words(std::string_view name) {
  return name == "dc_uv" ? std::string("DC-link undervoltage (the inverter's own trip)")
                         : std::string(name);
}

ProtectionElement element_row(const LiveTripMargin& m, double f_nominal_hz) {
  const std::optional<ElementInfo> info = parse_element(m.element);
  ProtectionElement e{.element = info ? element_words(*info) : other_words(m.element),
                      .setting = info ? setting_words(*info) : std::string(),
                      .margin = {},
                      .when = {},
                      .tripped = m.tripped,
                      .headroom = 0.0};
  if (m.tripped) {
    e.margin = "TRIPPED";
    e.headroom = kRankTripped;
  } else if (!m.scored) {
    e.margin = "not scored: the relay tripped on another element first";
    e.headroom = kRankUnscored;
  } else {
    e.margin = m.tie ? std::string("at its setting (a tie, no trip)")
                     : std::format("{} {} from tripping", sig3(m.margin), m.unit);
    e.when = "at " + seconds3(m.t_s);
    const double band = info ? std::abs(info->pickup - nominal_of(info->unit, f_nominal_hz)) : 0.0;
    e.headroom = band > 0.0 ? m.margin / band : m.margin;
  }
  return e;
}

void add_trips(std::vector<ProtectionDevice>& devices, const LiveProtection& p) {
  for (const LiveTrip& t : p.trips) {
    auto it = std::ranges::find(devices, t.device, &ProtectionDevice::device);
    if (it == devices.end()) {
      devices.push_back({.device = t.device, .trip_t_s = std::nullopt, .elements = {}});
      it = devices.end() - 1;
    }
    it->trip_t_s = it->trip_t_s ? std::min(*it->trip_t_s, t.t_s) : t.t_s;
    for (const std::string& name : t.elements) {
      const std::optional<ElementInfo> info = parse_element(name);
      const std::string words = info ? element_words(*info) : other_words(name);
      auto e = std::ranges::find(it->elements, words, &ProtectionElement::element);
      if (e == it->elements.end()) {
        it->elements.push_back({.element = words,
                                .setting = info ? setting_words(*info) : std::string(),
                                .margin = "TRIPPED",
                                .when = {},
                                .tripped = true,
                                .headroom = kRankTripped});
        e = it->elements.end() - 1;
      }
      e->when = "at " + seconds3(t.t_s) +
                (t.after_the_run ? std::string(" (after the run; nothing applied)") : "");
    }
  }
}

}  // namespace

std::optional<ElementInfo> parse_element(std::string_view name) {
  const std::vector<std::string_view> w = words_of(name);
  constexpr std::size_t kRocofWords = 4;
  if (w.size() == kRocofWords && w[0] == "RoCoF") {
    const std::optional<double> pickup = number(w[2]);
    if (!is_comparison(w[1]) || !pickup || w[3] != "Hz/s") {
      return std::nullopt;
    }
    return ElementInfo{.kind = ElementKind::Rocof,
                       .ansi = "81R",
                       .curve = std::nullopt,
                       .comparison = std::string(w[1]),
                       .pickup = *pickup,
                       .unit = "Hz/s",
                       .delay_s = 0.0};
  }
  return parse_timed(w);
}

std::string element_words(const ElementInfo& e) {
  std::string out = e.ansi + " " + std::string(kind_words(e.kind));
  if (e.curve) {
    out += *e.curve == "closing" ? ", curve closing point" : ", curve point " + *e.curve;
  }
  return out;
}

std::string setting_words(const ElementInfo& e) {
  // The pickup to four significant figures keeps a curve point's 57.95 Hz
  // apart from its neighbours (57.90, 58.00); the delay to three.
  std::string out = std::format("{} {:.4g} {}", comparison_glyph(e.comparison), e.pickup, e.unit);
  if (e.kind != ElementKind::Rocof) {
    out += e.delay_s > 0.0 ? std::format(" for {:.3g} s", e.delay_s) : std::string(" instantly");
  }
  return out;
}

std::string sig3(double v) {
  if (std::abs(v) >= kSig3Plain) {
    return std::format("{:.0f}", v);
  }
  return std::format("{:.3g}", v);
}

std::string seconds3(double t_s) {
  return std::format("{:.3f} s", t_s);
}

std::vector<ProtectionDevice> protection_devices(const LiveProtection& p, double f_nominal_hz) {
  std::vector<ProtectionDevice> devices;
  for (const LiveTripMargin& m : p.margins) {
    auto it = std::ranges::find(devices, m.device, &ProtectionDevice::device);
    if (it == devices.end()) {
      devices.push_back({.device = m.device, .trip_t_s = std::nullopt, .elements = {}});
      it = devices.end() - 1;
    }
    it->elements.push_back(element_row(m, f_nominal_hz));
  }
  add_trips(devices, p);
  for (ProtectionDevice& d : devices) {
    std::ranges::stable_sort(d.elements, {}, &ProtectionElement::headroom);
  }
  std::ranges::stable_sort(devices, [](const ProtectionDevice& a, const ProtectionDevice& b) {
    if (a.trip_t_s.has_value() != b.trip_t_s.has_value()) {
      return a.trip_t_s.has_value();
    }
    if (a.trip_t_s) {
      return *a.trip_t_s < *b.trip_t_s;
    }
    const double ha = a.elements.empty() ? 0.0 : a.elements.front().headroom;
    const double hb = b.elements.empty() ? 0.0 : b.elements.front().headroom;
    return ha < hb;
  });
  return devices;
}

std::string protection_summary(const std::vector<ProtectionDevice>& devices) {
  if (devices.empty()) {
    return "Protection: the case has no relays";
  }
  const auto tripped = static_cast<std::size_t>(std::ranges::count_if(
      devices, [](const ProtectionDevice& d) { return d.trip_t_s.has_value(); }));
  std::string out = std::format("Protection: {} of {} relays tripped", tripped, devices.size());
  if (tripped > 0) {
    const ProtectionDevice& first = devices.front();
    out += std::format("; first {} at {}", first.device, seconds3(*first.trip_t_s));
    if (!first.elements.empty()) {
      out += " on " + first.elements.front().element;
    }
  }
  const auto closest = std::ranges::find_if(devices, [](const ProtectionDevice& d) {
    return !d.trip_t_s.has_value() && !d.elements.empty();
  });
  if (closest != devices.end()) {
    const ProtectionElement& e = closest->elements.front();
    out += std::format("; closest {} {}, {}", closest->device, e.element, e.margin);
    if (!e.when.empty()) {
      out += " " + e.when;
    }
  }
  return out;
}

std::vector<std::string> protection_lines(const std::vector<ProtectionDevice>& devices,
                                          const std::set<std::string>& expanded, std::size_t cursor,
                                          std::size_t rows) {
  const auto row = [](char mark, std::string_view device, const ProtectionElement& e,
                      std::string_view more) {
    return std::format("{} {:<10} {:<40} {:<22} {:<26} {}{}", mark, device, e.element, e.setting,
                       e.margin, e.when, more);
  };
  std::vector<std::string> body;
  std::size_t cursor_line = 0;
  for (std::size_t k = 0; k < devices.size(); ++k) {
    const ProtectionDevice& d = devices[k];
    if (d.elements.empty()) {
      continue;
    }
    const bool open = expanded.contains(d.device);
    const std::size_t more = d.elements.size() - 1;
    if (k == cursor) {
      cursor_line = body.size();
    }
    body.push_back(
        row(k == cursor ? '>' : ' ', d.device, d.elements.front(),
            more == 0 || open ? std::string() : std::format("  (+{} elements, enter)", more)));
    for (std::size_t i = 1; open && i < d.elements.size(); ++i) {
      body.push_back(row(' ', "", d.elements[i], ""));
    }
  }
  std::vector<std::string> out = {
      protection_summary(devices),
      std::format("  {:<10} {:<40} {:<22} {:<26} {}", "relay", "element (binding first)", "setting",
                  "margin to trip", "closest approach")};
  const std::size_t room = rows > out.size() ? rows - out.size() : 0;
  const std::size_t first = cursor_line >= room ? cursor_line + 1 - room : 0;
  for (std::size_t i = first; i < body.size() && i < first + room; ++i) {
    out.push_back(body[i]);
  }
  return out;
}

std::string protection_tsv(const std::vector<ProtectionDevice>& devices) {
  std::string out = "relay\telement\tsetting\tmargin to trip\tclosest approach\n";
  for (const ProtectionDevice& d : devices) {
    for (const ProtectionElement& e : d.elements) {
      out += std::format("{}\t{}\t{}\t{}\t{}\n", d.device, e.element, e.setting, e.margin, e.when);
    }
  }
  return out;
}

std::string protection_sentence(const ProtectionDevice& d) {
  if (d.elements.empty()) {
    return d.device + ": no elements";
  }
  const ProtectionElement& e = d.elements.front();
  std::string out = d.device + ": " + e.element;
  if (!e.setting.empty()) {
    out += " (" + e.setting + ")";
  }
  out += ", " + e.margin;
  if (!e.when.empty()) {
    out += " " + e.when;
  }
  return out;
}

}  // namespace dommel::ui
