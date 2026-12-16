#include "ui/diagram.hpp"

#include "ui/text.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <set>
#include <span>
#include <stdexcept>

namespace dommel::ui {

namespace {

// SVG geometry [px] (spec, "Level of detail").
constexpr double kWidthPx = 1200.0;
constexpr double kMinHeightPx = 400.0;
constexpr double kMaxHeightPx = 1200.0;
constexpr double kSidePx = 48.0;
constexpr double kTopPx = 64.0;
constexpr double kBottomPx = 96.0;
constexpr double kBusRadiusDetailPx = 6.0;
constexpr double kBusRadiusPx = 4.0;
constexpr double kLabelPx = 11.0;
constexpr double kTitlePx = 16.0;
constexpr double kSmallPx = 12.0;
constexpr std::size_t kExtremeLabels = 3;  // spec: the three buses with the extreme value
constexpr std::size_t kScaleSteps = 9;     // discrete swatches of the voltage legend

struct Mapper {
  double x0 = 0.0;
  double y0 = 0.0;
  double scale = 1.0;
  double off_x = 0.0;
  double off_y = 0.0;
  [[nodiscard]] double px(double x) const {
    return off_x + ((x - x0) * scale);
  }
  [[nodiscard]] double py(double y) const {
    return off_y + ((y - y0) * scale);
  }
};

struct Extent {
  double x0 = 0.0;
  double x1 = 1.0;
  double y0 = 0.0;
  double y1 = 1.0;
};

Extent extent(const Layout& l) {
  if (l.x.empty()) {
    return {};
  }
  const auto [xa, xb] = std::ranges::minmax_element(l.x);
  const auto [ya, yb] = std::ranges::minmax_element(l.y);
  return {.x0 = *xa, .x1 = *xb, .y0 = *ya, .y1 = *yb};
}

void check(const DiagramView& v) {
  if (v.net == nullptr || v.layout == nullptr || v.layout->x.size() != v.net->buses.size() ||
      v.layout->y.size() != v.net->buses.size()) {
    throw std::invalid_argument("diagram: the layout does not place every bus of the network");
  }
  if (v.colour == DiagramColour::Voltage && v.vm_pu.size() != v.net->buses.size()) {
    throw std::invalid_argument("diagram: voltage colour needs one value slot per bus");
  }
  if (v.colour == DiagramColour::State && v.states.size() != v.net->devices.size()) {
    throw std::invalid_argument("diagram: state colour needs one state slot per device");
  }
}

std::string hex(Rgb c) {
  return std::format("#{:02x}{:02x}{:02x}", c.r, c.g, c.b);
}

// Diverging scale: rose below 1 pu, teal above, the dim text colour at 1.
Rgb voltage_rgb(double v, double h, Theme theme) {
  const double f = std::clamp(std::abs(v - 1.0) / h, 0.0, 1.0);
  const Rgb mid = paint_rgb(theme, Paint::Dim);
  return mix(mid, paint_rgb(theme, v < 1.0 ? Paint::Line1 : Paint::Line2), f);
}

Paint state_paint(InverterState s) {
  switch (s) {
    case InverterState::Tripped:
    case InverterState::Blocked:
      return Paint::Error;
    case InverterState::Dip:
    case InverterState::Recover:
      return Paint::Line1;
    case InverterState::CurrentLimited:
    case InverterState::Limited:
      return Paint::Event;
    case InverterState::Normal:
      return Paint::Line2;
    case InverterState::NotRecorded:
      return Paint::Dim;
  }
  return Paint::Dim;
}

std::vector<std::size_t> degrees(const Network& net) {
  std::vector<std::size_t> d(net.buses.size(), 0);
  for (const NetBranch& b : net.branches) {
    ++d[net.index_of(b.from)];
    ++d[net.index_of(b.to)];
  }
  return d;
}

bool contains(const std::vector<std::string>& names, const std::string& n) {
  return std::ranges::find(names, n) != names.end();
}

bool branch_opened(const DiagramMarks& m, const NetBranch& b) {
  return std::ranges::any_of(m.opened, [&](const std::pair<int, int>& e) {
    return (e.first == b.from && e.second == b.to) || (e.first == b.to && e.second == b.from);
  });
}

struct Box {
  double x0, y0, x1, y1;
  [[nodiscard]] bool overlaps(const Box& o) const {
    return x0 < o.x1 && o.x0 < x1 && y0 < o.y1 && o.y0 < y1;
  }
};

std::string svg_circle(double x, double y, double r, std::string_view fill, std::string_view stroke,
                       double width, std::string_view extra = {}) {
  return std::format(
      R"(<circle cx="{}" cy="{}" r="{}" fill="{}" stroke="{}" stroke-width="{}"{}/>)", svg::num(x),
      svg::num(y), svg::num(r), fill, stroke, svg::num(width), extra);
}

std::string svg_rect(double x, double y, double w, double h, std::string_view fill,
                     std::string_view stroke, double width) {
  return std::format(
      R"(<rect x="{}" y="{}" width="{}" height="{}" fill="{}" stroke="{}" stroke-width="{}"/>)",
      svg::num(x), svg::num(y), svg::num(w), svg::num(h), fill, stroke, svg::num(width));
}

std::string svg_cross(double x, double y, double r, std::string_view stroke) {
  return svg::line(x - r, y - r, x + r, y + r, stroke, 2.0) +
         svg::line(x - r, y + r, x + r, y - r, stroke, 2.0);
}

std::string svg_diamond(double x, double y, double r, std::string_view fill) {
  return std::format(R"(<path d="M{} {}L{} {}L{} {}L{} {}Z" fill="{}"/>)", svg::num(x),
                     svg::num(y - r), svg::num(x + r), svg::num(y), svg::num(x), svg::num(y + r),
                     svg::num(x - r), svg::num(y), fill);
}

struct SvgScene {
  const DiagramView& v;
  Theme theme;
  Mapper map;
  double height_px = kMinHeightPx;
  double bus_r = kBusRadiusPx;
  bool detail = false;
  double h = 0.0;  // voltage half-width
  [[nodiscard]] std::string paint(Paint p) const {
    return paint_hex(theme, p);
  }
  [[nodiscard]] double bx(std::size_t i) const {
    return map.px(v.layout->x[i]);
  }
  [[nodiscard]] double by(std::size_t i) const {
    return map.py(v.layout->y[i]);
  }
};

SvgScene make_scene(const DiagramView& v, Theme theme) {
  SvgScene s{.v = v, .theme = theme, .map = {}};
  s.detail = v.net->buses.size() <= kDetailBuses;
  s.bus_r = s.detail ? kBusRadiusDetailPx : kBusRadiusPx;
  const Extent e = extent(*v.layout);
  const double dx = std::max(e.x1 - e.x0, 1e-9);
  const double dy = std::max(e.y1 - e.y0, 1e-9);
  const double inner_w = kWidthPx - (2.0 * kSidePx);
  s.height_px = std::clamp((inner_w * dy / dx) + kTopPx + kBottomPx, kMinHeightPx, kMaxHeightPx);
  const double inner_h = s.height_px - kTopPx - kBottomPx;
  const double scale = std::min(inner_w / dx, inner_h / dy);
  s.map = {.x0 = e.x0,
           .y0 = e.y0,
           .scale = scale,
           .off_x = kSidePx + ((inner_w - (dx * scale)) / 2.0),
           .off_y = kTopPx + ((inner_h - (dy * scale)) / 2.0)};
  if (v.colour == DiagramColour::Voltage) {
    s.h = voltage_half_width(v.vm_pu);
  }
  return s;
}

std::string draw_branches(const SvgScene& s) {
  std::string out = "<g>";
  const Network& net = *s.v.net;
  for (const NetBranch& b : net.branches) {
    const std::size_t i = net.index_of(b.from);
    const std::size_t j = net.index_of(b.to);
    const bool open = branch_opened(s.v.marks, b);
    out += svg::line(s.bx(i), s.by(i), s.bx(j), s.by(j), s.paint(open ? Paint::Error : Paint::Rule),
                     open ? 2.0 : 1.5, open ? R"(stroke-dasharray="6 4")" : "");
    if (b.transformer) {
      // Two touching circles at the midpoint: the one-line transformer symbol.
      const double mx = (s.bx(i) + s.bx(j)) / 2.0;
      const double my = (s.by(i) + s.by(j)) / 2.0;
      const double len = std::max(std::hypot(s.bx(j) - s.bx(i), s.by(j) - s.by(i)), 1e-9);
      const double r = 4.0;
      const double ux = (s.bx(j) - s.bx(i)) / len * r * 0.6;
      const double uy = (s.by(j) - s.by(i)) / len * r * 0.6;
      out += svg_circle(mx - ux, my - uy, r, s.paint(Paint::Ground), s.paint(Paint::Dim), 1.2);
      out += svg_circle(mx + ux, my + uy, r, "none", s.paint(Paint::Dim), 1.2);
    }
  }
  return out + "</g>";
}

std::string bus_fill(const SvgScene& s, std::size_t i, bool& hollow) {
  hollow = false;
  if (s.v.colour == DiagramColour::Voltage) {
    if (!s.v.vm_pu[i]) {
      hollow = true;
      return s.paint(Paint::Ground);
    }
    return hex(voltage_rgb(*s.v.vm_pu[i], s.h, s.theme));
  }
  return s.paint(Paint::Text);
}

std::string draw_devices(const SvgScene& s) {
  std::string out = "<g>";
  const Network& net = *s.v.net;
  std::map<int, int> slot;
  for (std::size_t d = 0; d < net.devices.size(); ++d) {
    const NetDevice& dev = net.devices[d];
    const std::size_t i = net.index_of(dev.bus);
    const double x = s.bx(i);
    const double y = s.by(i);
    std::string fill = s.paint(Paint::Ground);
    if (s.v.colour == DiagramColour::State && s.v.states[d]) {
      fill = s.paint(state_paint(*s.v.states[d]));
    }
    double gx = x;
    double gy = y;
    if (s.detail) {
      if (dev.kind == DeviceKind::Load) {
        const int k = slot[dev.bus]++;
        gx = x - 12.0 - (10.0 * k);
        gy = y + 14.0;
        out += svg::line(x, y, gx, gy - 4.0, s.paint(Paint::Dim), 1.0);
        out += std::format(R"(<path d="M{} {}L{} {}L{} {}Z" fill="{}"/>)", svg::num(gx - 4.0),
                           svg::num(gy - 4.0), svg::num(gx + 4.0), svg::num(gy - 4.0), svg::num(gx),
                           svg::num(gy + 3.0), s.paint(Paint::Dim));
        continue;
      }
      const int k = slot[dev.bus]++;
      gx = x + 14.0 + (14.0 * k);
      gy = y - 14.0;
      out += svg::line(x, y, gx, gy, s.paint(Paint::Dim), 1.0);
      if (dev.kind == DeviceKind::Machine) {
        out += svg_circle(gx, gy, 6.0, fill, s.paint(Paint::Text), 1.2);
      } else {
        out += svg_rect(gx - 5.5, gy - 5.5, 11.0, 11.0, fill, s.paint(Paint::Text), 1.2);
      }
    } else if (dev.kind == DeviceKind::Machine) {
      out += svg_circle(x, y, s.bus_r + 3.0, "none", s.paint(Paint::Text), 1.0);
    } else if (dev.kind == DeviceKind::Inverter) {
      const double r = s.bus_r + 3.0;
      out +=
          svg_rect(x - r, y - r, 2.0 * r, 2.0 * r,
                   s.v.colour == DiagramColour::State ? fill : "none", s.paint(Paint::Text), 1.0);
    }
    if (contains(s.v.marks.tripped, dev.name)) {
      out += svg_cross(gx, gy, 7.0, s.paint(Paint::Error));
    }
    if (contains(s.v.marks.attacked, dev.name)) {
      out += svg_diamond(gx + 9.0, gy - 9.0, 5.0, s.paint(Paint::Line1));
    }
  }
  return out + "</g>";
}

std::string draw_buses(const SvgScene& s) {
  std::string out = "<g>";
  const Network& net = *s.v.net;
  for (std::size_t i = 0; i < net.buses.size(); ++i) {
    bool hollow = false;
    const std::string fill = bus_fill(s, i, hollow);
    out += svg_circle(s.bx(i), s.by(i), s.bus_r, fill, s.paint(hollow ? Paint::Dim : Paint::Ground),
                      hollow ? 1.5 : 1.0);
  }
  for (const auto& [bus, label] : s.v.marks.faults) {
    const std::size_t i = net.index_of(bus);
    out += svg_circle(s.bx(i), s.by(i), s.bus_r + 7.0, "none", s.paint(Paint::Event), 2.5);
  }
  return out + "</g>";
}

std::string draw_labels(const SvgScene& s) {
  std::string out = "<g>";
  const Network& net = *s.v.net;
  std::vector<Box> taken;
  for (std::size_t i = 0; i < net.buses.size(); ++i) {
    const double r = s.bus_r + 2.0;
    taken.push_back({s.bx(i) - r, s.by(i) - r, s.bx(i) + r, s.by(i) + r});
  }
  std::size_t placed = 0;
  const std::size_t cap = s.detail ? net.buses.size() : kDetailBuses;
  for (const std::size_t i : label_priority(s.v)) {
    if (placed >= cap) {
      break;
    }
    std::string text = std::to_string(net.buses[i].number);
    for (const auto& [bus, label] : s.v.marks.faults) {
      if (bus == net.buses[i].number) {
        text += "  " + label;
      }
    }
    const double w = static_cast<double>(glyph_count(text)) * kLabelPx * svg::kMonoAdvanceEm;
    const double x = s.bx(i) + s.bus_r + 3.0;
    const double y = s.by(i) + s.bus_r + kLabelPx;
    const Box box{x, y - kLabelPx, x + w, y + 2.0};
    const bool own = std::ranges::any_of(taken, [&](const Box& b) { return b.overlaps(box); });
    if (own && !s.detail) {
      continue;
    }
    taken.push_back(box);
    ++placed;
    out += svg::text(x, y, "start", kLabelPx, s.paint(Paint::Text), svg::kMono, text);
  }
  return out + "</g>";
}

std::string draw_legend(const SvgScene& s) {
  const double y = s.height_px - kBottomPx + 36.0;
  double x = kSidePx;
  std::string out = "<g>";
  const std::string dim = s.paint(Paint::Dim);
  const std::string text = s.paint(Paint::Text);
  if (s.v.colour == DiagramColour::Voltage) {
    out += svg::text(x, y - 12.0, "start", kSmallPx, dim, svg::kSans, "bus voltage at t [pu]");
    constexpr double kSwatch = 22.0;
    for (std::size_t k = 0; k < kScaleSteps; ++k) {
      const double v =
          1.0 - s.h + (2.0 * s.h * static_cast<double>(k) / static_cast<double>(kScaleSteps - 1));
      out += svg_rect(x + (kSwatch * static_cast<double>(k)), y, kSwatch, 12.0,
                      hex(voltage_rgb(v, s.h, s.theme)), "none", 0.0);
    }
    const double w = kSwatch * static_cast<double>(kScaleSteps);
    out += svg::text(x, y + 28.0, "start", kSmallPx, text, svg::kMono,
                     std::format("{:.4g}", 1.0 - s.h));
    out += svg::text(x + (w / 2.0), y + 28.0, "middle", kSmallPx, text, svg::kMono, "1");
    out += svg::text(x + w, y + 28.0, "end", kSmallPx, text, svg::kMono,
                     std::format("{:.4g}", 1.0 + s.h));
    x += w + 32.0;
    if (std::ranges::any_of(s.v.vm_pu, [](const auto& v) { return !v; })) {
      out += svg_circle(x + 6.0, y + 6.0, 5.0, s.paint(Paint::Ground), dim, 1.5);
      out += svg::text(x + 16.0, y + 10.0, "start", kSmallPx, text, svg::kSans, "not recorded");
      x += 120.0;
    }
  }
  if (s.v.colour == DiagramColour::State) {
    std::set<InverterState> seen;
    for (const auto& st : s.v.states) {
      if (st) {
        seen.insert(*st);
      }
    }
    for (const InverterState st : seen) {
      out += svg_rect(x, y, 11.0, 11.0, s.paint(state_paint(st)), text, 1.0);
      const std::string word(state_word(st));
      out += svg::text(x + 16.0, y + 10.0, "start", kSmallPx, text, svg::kSans, word);
      x += 28.0 + (static_cast<double>(word.size()) * kSmallPx * svg::kMonoAdvanceEm);
    }
  }
  const auto item = [&](std::string glyph, std::string_view word) {
    out += glyph;
    out += svg::text(x + 16.0, y + 10.0, "start", kSmallPx, text, svg::kSans, word);
    x += 28.0 + (static_cast<double>(word.size()) * kSmallPx * svg::kMonoAdvanceEm);
  };
  const auto has = [&](DeviceKind k) {
    return std::ranges::any_of(s.v.net->devices, [k](const NetDevice& d) { return d.kind == k; });
  };
  if (has(DeviceKind::Machine)) {
    item(svg_circle(x + 6.0, y + 6.0, 6.0, "none", text, 1.2), "machine");
  }
  if (has(DeviceKind::Inverter)) {
    item(svg_rect(x, y, 11.0, 11.0, "none", text, 1.2), "inverter");
  }
  if (s.detail && has(DeviceKind::Load)) {
    item(std::format(R"(<path d="M{} {}L{} {}L{} {}Z" fill="{}"/>)", svg::num(x + 2.0),
                     svg::num(y + 2.0), svg::num(x + 10.0), svg::num(y + 2.0), svg::num(x + 6.0),
                     svg::num(y + 9.0), dim),
         "load");
  }
  if (!s.v.marks.faults.empty()) {
    item(svg_circle(x + 6.0, y + 6.0, 6.0, "none", s.paint(Paint::Event), 2.5), "fault");
  }
  if (!s.v.marks.tripped.empty()) {
    item(svg_cross(x + 6.0, y + 6.0, 5.0, s.paint(Paint::Error)), "tripped");
  }
  if (!s.v.marks.opened.empty()) {
    item(svg::line(x, y + 6.0, x + 12.0, y + 6.0, s.paint(Paint::Error), 2.0,
                   R"(stroke-dasharray="4 3")"),
         "opened");
  }
  if (!s.v.marks.attacked.empty()) {
    item(svg_diamond(x + 6.0, y + 6.0, 6.0, s.paint(Paint::Line1)), "attacked");
  }
  return out + "</g>";
}

std::string title_text(const DiagramView& v) {
  std::string t = v.title;
  if (v.t_s) {
    t += std::format("   t = {:.3f} s", *v.t_s);
  }
  return t;
}

// Terminal rendering: a braille dot grid with one token per cell.
class TextGrid {
 public:
  TextGrid(std::size_t cols, std::size_t rows)
      : cols_(cols),
        rows_(rows),
        dots_(cols * rows, 0),
        tokens_(cols * rows, Token::Dim),
        text_(cols * rows) {}
  [[nodiscard]] std::size_t dots_x() const {
    return cols_ * 2;
  }
  [[nodiscard]] std::size_t dots_y() const {
    return rows_ * 4;
  }
  void dot(long x, long y, Token token, bool strong) {
    if (x < 0 || y < 0 || static_cast<std::size_t>(x) >= dots_x() ||
        static_cast<std::size_t>(y) >= dots_y()) {
      return;
    }
    constexpr std::array<std::array<std::uint8_t, 4>, 2> kBit = {
        {{0x01, 0x02, 0x04, 0x40}, {0x08, 0x10, 0x20, 0x80}}};
    const auto ux = static_cast<std::size_t>(x);
    const auto uy = static_cast<std::size_t>(y);
    const std::size_t c = ((uy / 4) * cols_) + (ux / 2);
    dots_[c] |= kBit.at(ux % 2).at(uy % 4);
    if (strong || tokens_[c] == Token::Dim) {
      tokens_[c] = token;
    }
  }
  void segment(double x0, double y0, double x1, double y1, Token token) {
    const double n = std::ceil(std::max(std::abs(x1 - x0), std::abs(y1 - y0)));
    const auto steps = static_cast<long>(n);
    for (long k = 0; k <= steps; ++k) {
      const double f = steps == 0 ? 0.0 : static_cast<double>(k) / static_cast<double>(steps);
      dot(std::lround(x0 + ((x1 - x0) * f)), std::lround(y0 + ((y1 - y0) * f)), token, false);
    }
  }
  // Writes `s` at cell (col, row) if every cell it needs, and one on each
  // side, is free of dots and text.
  bool label(std::size_t col, std::size_t row, const std::string& s, Token token) {
    const std::size_t n = s.size();
    if (row >= rows_ || col + n >= cols_ || col == 0) {
      return false;
    }
    for (std::size_t k = col - 1; k <= col + n; ++k) {
      const std::size_t c = (row * cols_) + k;
      if (dots_[c] != 0 || !text_[c].empty()) {
        return false;
      }
    }
    for (std::size_t k = 0; k < n; ++k) {
      const std::size_t c = (row * cols_) + col + k;
      text_[c] = std::string(1, s[k]);
      tokens_[c] = token;
    }
    return true;
  }
  [[nodiscard]] StyledLine row(std::size_t r) const {
    StyledLine line;
    for (std::size_t k = 0; k < cols_; ++k) {
      const std::size_t c = (r * cols_) + k;
      std::string glyph = text_[c];
      if (glyph.empty()) {
        glyph = dots_[c] == 0 ? std::string(" ") : braille_glyph(dots_[c]);
      }
      if (!line.empty() && line.back().token == tokens_[c]) {
        line.back().text += glyph;
      } else {
        line.push_back({.text = glyph, .token = tokens_[c]});
      }
    }
    return line;
  }

 private:
  static std::string braille_glyph(std::uint8_t dots) {
    const char32_t cp = 0x2800U + dots;
    std::string out;
    out += static_cast<char>(0xE0U | ((cp >> 12U) & 0x0FU));
    out += static_cast<char>(0x80U | ((cp >> 6U) & 0x3FU));
    out += static_cast<char>(0x80U | (cp & 0x3FU));
    return out;
  }
  std::size_t cols_;
  std::size_t rows_;
  std::vector<std::uint8_t> dots_;
  std::vector<Token> tokens_;
  std::vector<std::string> text_;
};

Token bus_token(const DiagramView& v, std::size_t i, double h) {
  if (v.colour == DiagramColour::Voltage) {
    if (!v.vm_pu[i]) {
      return Token::Dim;
    }
    const double dv = *v.vm_pu[i] - 1.0;
    if (std::abs(dv) <= h / 3.0) {
      return Token::Text;
    }
    return dv < 0.0 ? Token::Rose : Token::Accent;
  }
  return Token::Text;
}

StyledLine text_legend(const DiagramView& v, double h, std::size_t width) {
  StyledLine line;
  if (v.colour == DiagramColour::Voltage) {
    line.push_back({.text = std::string("vt [pu]: "), .token = Token::Dim});
    line.push_back({.text = std::format("below {:.4g} ", 1.0 - (h / 3.0)), .token = Token::Rose});
    line.push_back({.text = "near 1 ", .token = Token::Text});
    line.push_back({.text = std::format("above {:.4g}", 1.0 + (h / 3.0)), .token = Token::Accent});
    line.push_back({.text = "  not recorded dim   ", .token = Token::Dim});
  }
  if (!v.marks.faults.empty()) {
    line.push_back({.text = "fault ", .token = Token::Amber});
  }
  if (!v.marks.tripped.empty() || !v.marks.opened.empty()) {
    line.push_back({.text = "tripped/opened ", .token = Token::Error});
  }
  if (!v.marks.attacked.empty()) {
    line.push_back({.text = "attacked", .token = Token::Rose});
  }
  return fit(std::move(line), width);
}

}  // namespace

double voltage_half_width(const std::vector<std::optional<double>>& vm_pu) {
  double h = 0.0;
  for (const auto& v : vm_pu) {
    if (v) {
      h = std::max(h, std::abs(*v - 1.0));
    }
  }
  constexpr double kFloor = 0.01;
  if (h <= 0.0) {
    return kFloor;
  }
  const double p = std::pow(10.0, std::floor(std::log10(h)));
  for (const double m : {1.0, 2.0, 5.0, 10.0}) {
    if (m * p >= h) {
      return m * p;
    }
  }
  return 10.0 * p;
}

std::vector<std::size_t> label_priority(const DiagramView& view) {
  const Network& net = *view.net;
  const std::size_t n = net.buses.size();
  std::vector<int> rank(n, 5);
  const std::vector<std::size_t> deg = degrees(net);
  for (const NetDevice& d : net.devices) {
    const std::size_t i = net.index_of(d.bus);
    if (d.kind != DeviceKind::Load) {
      rank[i] = std::min(rank[i], 4);
    }
    if (contains(view.marks.tripped, d.name) || contains(view.marks.attacked, d.name)) {
      rank[i] = std::min(rank[i], 1);
    }
  }
  if (view.colour == DiagramColour::Voltage) {
    std::vector<std::size_t> rec;
    for (std::size_t i = 0; i < n; ++i) {
      if (view.vm_pu[i]) {
        rec.push_back(i);
      }
    }
    std::ranges::stable_sort(rec, std::greater<>{},
                             [&](std::size_t i) { return std::abs(*view.vm_pu[i] - 1.0); });
    for (std::size_t k = 0; k < rec.size() && k < kExtremeLabels; ++k) {
      rank[rec[k]] = std::min(rank[rec[k]], 2);
    }
  }
  for (const auto& [bus, label] : view.marks.faults) {
    rank[net.index_of(bus)] = 0;
  }
  std::vector<std::size_t> order(n);
  for (std::size_t i = 0; i < n; ++i) {
    order[i] = i;
  }
  std::ranges::sort(order, [&](std::size_t a, std::size_t b) {
    if (rank[a] != rank[b]) {
      return rank[a] < rank[b];
    }
    if (deg[a] != deg[b]) {
      return deg[a] > deg[b];
    }
    return net.buses[a].number < net.buses[b].number;
  });
  return order;
}

std::string render_diagram_svg(const DiagramView& view, Theme theme) {
  check(view);
  const SvgScene s = make_scene(view, theme);
  std::string out = svg::open({.width_px = kWidthPx, .height_px = s.height_px},
                              s.paint(Paint::Ground), view.title);
  out += svg::text(kSidePx, 32.0, "start", kTitlePx, s.paint(Paint::Text), svg::kSans,
                   title_text(view), R"(font-weight="600")");
  out += draw_branches(s);
  out += draw_buses(s);
  out += draw_devices(s);
  out += draw_labels(s);
  out += draw_legend(s);
  return out + "</svg>";
}

std::vector<StyledLine> render_diagram_text(const DiagramView& view, std::size_t width,
                                            std::size_t rows, DiagramViewport port) {
  check(view);
  std::vector<StyledLine> out;
  out.push_back(fit({{.text = title_text(view), .token = Token::Accent, .bold = true}}, width));
  constexpr std::size_t kChromeRows = 2;  // title and legend
  if (rows <= kChromeRows + 1 || width < 4) {
    return out;
  }
  const std::size_t grid_rows = rows - kChromeRows;
  TextGrid g(width, grid_rows);
  const Extent e = extent(*view.layout);
  const double dx = std::max(e.x1 - e.x0, 1e-9);
  const double dy = std::max(e.y1 - e.y0, 1e-9);
  const double zoom = std::max(port.zoom, 1e-3);
  // A braille dot is about twice as tall as wide on a terminal cell (2 x 4
  // dots in a 1:2 cell), so one layout unit takes the same dots both ways.
  const double usable_x = static_cast<double>(g.dots_x() - 2);
  const double usable_y = static_cast<double>(g.dots_y() - 2);
  const double scale = std::min(usable_x / dx, usable_y / dy) * zoom;
  const double cx = e.x0 + (port.cx * dx);
  const double cy = e.y0 + (port.cy * dy);
  const auto px = [&](double x) { return (usable_x / 2.0) + 1.0 + ((x - cx) * scale); };
  const auto py = [&](double y) { return (usable_y / 2.0) + 1.0 + ((y - cy) * scale); };
  const Network& net = *view.net;
  for (const NetBranch& b : net.branches) {
    const std::size_t i = net.index_of(b.from);
    const std::size_t j = net.index_of(b.to);
    g.segment(px(view.layout->x[i]), py(view.layout->y[i]), px(view.layout->x[j]),
              py(view.layout->y[j]), branch_opened(view.marks, b) ? Token::Error : Token::Dim);
  }
  const double h = view.colour == DiagramColour::Voltage ? voltage_half_width(view.vm_pu) : 1.0;
  for (std::size_t i = 0; i < net.buses.size(); ++i) {
    const long x = std::lround(px(view.layout->x[i]));
    const long y = std::lround(py(view.layout->y[i]));
    const Token t = bus_token(view, i, h);
    for (long ox = 0; ox <= 1; ++ox) {
      for (long oy = 0; oy <= 1; ++oy) {
        g.dot(x + ox, y + oy, t, true);
      }
    }
  }
  for (const auto& [bus, label] : view.marks.faults) {
    const std::size_t i = net.index_of(bus);
    const long x = std::lround(px(view.layout->x[i]));
    const long y = std::lround(py(view.layout->y[i]));
    for (long k = -2; k <= 3; ++k) {
      g.dot(x + k, y - 2, Token::Amber, true);
      g.dot(x + k, y + 3, Token::Amber, true);
      g.dot(x - 2, y + k, Token::Amber, true);
      g.dot(x + 3, y + k, Token::Amber, true);
    }
  }
  for (const std::size_t i : label_priority(view)) {
    const double x = px(view.layout->x[i]);
    const double y = py(view.layout->y[i]);
    if (x < 0.0 || y < 0.0) {
      continue;
    }
    const std::size_t col = static_cast<std::size_t>(x / 2.0) + 2;
    const std::size_t row = static_cast<std::size_t>(y / 4.0);
    const bool fault = std::ranges::any_of(
        view.marks.faults, [&](const auto& f) { return f.first == net.buses[i].number; });
    (void)g.label(col, row, std::to_string(net.buses[i].number),
                  fault ? Token::Amber : Token::Text);
  }
  for (std::size_t r = 0; r < grid_rows; ++r) {
    out.push_back(g.row(r));
  }
  out.push_back(text_legend(view, h, width));
  return out;
}

void colour_view(DiagramView& view, double t_s, const ColumnValue& value) {
  view.t_s = t_s;
  const Network& net = *view.net;
  view.vm_pu.assign(net.buses.size(), std::nullopt);
  for (std::size_t i = 0; i < net.buses.size(); ++i) {
    view.vm_pu[i] = value(std::format("vt({})", net.buses[i].number));
  }
  struct Ctx {
    const ColumnValue* value;
    const std::string* name;
  };
  const ModeLookup lookup = [](const void* p, std::string_view kind) -> std::optional<double> {
    const auto* c = static_cast<const Ctx*>(p);
    return (*c->value)(std::format("{}({})", kind, *c->name));
  };
  view.states.assign(net.devices.size(), std::nullopt);
  for (std::size_t d = 0; d < net.devices.size(); ++d) {
    if (net.devices[d].kind != DeviceKind::Inverter) {
      continue;
    }
    const Ctx ctx{.value = &value, .name = &net.devices[d].name};
    // The model is read from the columns present: GFL-AVG records rt_mode.
    const bool gfl = value(std::format("rt_mode({})", net.devices[d].name)).has_value();
    view.states[d] =
        derive_state(gfl ? InverterModel::GflAvg : InverterModel::Wecc, true, &ctx, lookup);
  }
}

}  // namespace dommel::ui
