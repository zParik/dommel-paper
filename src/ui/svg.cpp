#include "ui/svg.hpp"

#include "ui/text.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <format>
#include <stdexcept>
#include <vector>

namespace dommel::ui {

namespace {

// The look table: index 0 dark (the screen palette), index 1
// light (print), in Paint order.
constexpr std::array<std::array<Rgb, kPaints>, 2> kPalette = {{
    {{{0x1a, 0x0b, 0x10},
      {0x24, 0x10, 0x1a},
      {0xf4, 0xee, 0xf0},
      {0xb9, 0xa2, 0xaa},
      {0xb0, 0x64, 0x7a},
      {0xe9, 0x8b, 0xa0},
      {0x7f, 0xd8, 0xd8},
      {0xe8, 0xc2, 0x7a},
      {0x4f, 0xb0, 0xb3},
      {0xe8, 0xc2, 0x7a},
      {0xff, 0x7b, 0x8f}}},
    {{{0xfb, 0xf8, 0xf9},
      {0xf3, 0xec, 0xef},
      {0x1a, 0x0b, 0x10},
      {0x5e, 0x46, 0x50},
      {0xb8, 0xa3, 0xab},
      {0xa3, 0x38, 0x5a},
      {0x17, 0x76, 0x7a},
      {0x8a, 0x5a, 0x00},
      {0x3b, 0x5f, 0x9e},
      {0x8a, 0x5a, 0x00},
      {0xb3, 0x26, 0x1e}}},
}};

// Plot margins [px]: y tick labels on the left, band labels and the time
// axis title on the right, the title on top, and below the x labels, the
// caption and two legend rows.
constexpr double kLeftPx = 72.0;
constexpr double kRightPx = 136.0;
constexpr double kTopPx = 44.0;
constexpr double kBottomPx = 112.0;
constexpr std::size_t kSvgYTicks = 6;  // a plot needs at least 3; a figure has room for more
constexpr std::size_t kSvgXTicks = 8;
constexpr double kLabelPx = 12.0;
constexpr double kTitlePx = 15.0;
constexpr double kLinePx = 1.5;
// A column whose min and max are this close draws no vertical segment.
constexpr double kMinSegmentPx = 0.5;

bool is_name_char(char c) {
  return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_' || c == ':' || c == '-' ||
         c == '.';
}

// The well-formedness check of xml_problem, one pass over the document.
class XmlCheck {
 public:
  explicit XmlCheck(std::string_view doc) : d_(doc) {}

  std::optional<std::string> run() {
    while (i_ < d_.size()) {
      std::optional<std::string> p = d_[i_] != '<' ? text() : markup();
      if (p) {
        return p;
      }
    }
    if (!open_.empty()) {
      return fail(std::format("element <{}> is not closed", open_.back()));
    }
    if (!root_seen_) {
      return fail("no root element");
    }
    return std::nullopt;
  }

 private:
  std::string_view d_;
  std::size_t i_ = 0;
  std::vector<std::string_view> open_;
  bool root_seen_ = false;

  [[nodiscard]] std::string fail(std::string_view why) const {
    return std::format("byte {}: {}", i_, why);
  }
  [[nodiscard]] bool starts(std::string_view s) const {
    return d_.substr(i_).starts_with(s);
  }
  std::optional<std::string> skip_past(std::string_view end, std::string_view what) {
    const std::size_t k = d_.find(end, i_);
    if (k == std::string_view::npos) {
      return fail(std::format("unterminated {}", what));
    }
    i_ = k + end.size();
    return std::nullopt;
  }
  void skip_space() {
    while (i_ < d_.size() && std::isspace(static_cast<unsigned char>(d_[i_])) != 0) {
      ++i_;
    }
  }
  std::string_view name() {
    const std::size_t from = i_;
    while (i_ < d_.size() && is_name_char(d_[i_])) {
      ++i_;
    }
    return d_.substr(from, i_ - from);
  }

  // Every '&' in `s` (at byte `at` of the document) starts an entity.
  [[nodiscard]] std::optional<std::string> entities(std::string_view s, std::size_t at) const {
    constexpr std::array<std::string_view, 5> kNamed = {"amp;", "lt;", "gt;", "quot;", "apos;"};
    for (std::size_t k = s.find('&'); k != std::string_view::npos; k = s.find('&', k + 1)) {
      const std::string_view rest = s.substr(k + 1);
      const bool named =
          std::ranges::any_of(kNamed, [&](std::string_view e) { return rest.starts_with(e); });
      std::size_t n = rest.starts_with("#x") ? 2 : (rest.starts_with('#') ? 1 : 0);
      const std::size_t digits = n;
      while (n > 0 && n < rest.size() && std::isxdigit(static_cast<unsigned char>(rest[n])) != 0) {
        ++n;
      }
      const bool numeric = digits > 0 && n > digits && n < rest.size() && rest[n] == ';';
      if (!named && !numeric) {
        return std::format("byte {}: '&' does not start an entity", at + k);
      }
    }
    return std::nullopt;
  }

  std::optional<std::string> text() {
    const std::size_t from = i_;
    const std::size_t k = d_.find('<', i_);
    i_ = k == std::string_view::npos ? d_.size() : k;
    const std::string_view t = d_.substr(from, i_ - from);
    if (open_.empty() && !std::ranges::all_of(t, [](char c) {
          return std::isspace(static_cast<unsigned char>(c)) != 0;
        })) {
      return std::format("byte {}: text outside the root element", from);
    }
    return entities(t, from);
  }

  std::optional<std::string> markup() {
    if (starts("<?")) {
      return root_seen_ ? fail("a processing instruction after the root element")
                        : skip_past("?>", "processing instruction");
    }
    if (starts("<!--")) {
      return skip_past("-->", "comment");
    }
    if (starts("<!DOCTYPE")) {
      return root_seen_ ? fail("a DOCTYPE after the root element") : skip_past(">", "DOCTYPE");
    }
    return starts("</") ? close_tag() : open_tag();
  }

  std::optional<std::string> close_tag() {
    i_ += 2;
    const std::string_view n = name();
    skip_space();
    if (i_ >= d_.size() || d_[i_] != '>') {
      return fail("a closing tag without '>'");
    }
    if (open_.empty() || open_.back() != n) {
      return fail(std::format("</{}> does not close <{}>", n, open_.empty() ? "" : open_.back()));
    }
    open_.pop_back();
    ++i_;
    return std::nullopt;
  }

  std::optional<std::string> attribute(std::vector<std::string_view>& seen) {
    const std::string_view n = name();
    if (n.empty()) {
      return fail("an attribute without a name");
    }
    if (std::ranges::find(seen, n) != seen.end()) {
      return fail(std::format("attribute {} twice", n));
    }
    seen.push_back(n);
    skip_space();
    if (i_ >= d_.size() || d_[i_] != '=') {
      return fail(std::format("attribute {} without '='", n));
    }
    ++i_;
    skip_space();
    if (i_ >= d_.size() || (d_[i_] != '"' && d_[i_] != '\'')) {
      return fail(std::format("attribute {} without a quoted value", n));
    }
    const char q = d_[i_++];
    const std::size_t end = d_.find(q, i_);
    if (end == std::string_view::npos) {
      return fail(std::format("attribute {} value not closed", n));
    }
    const std::string_view v = d_.substr(i_, end - i_);
    if (v.find('<') != std::string_view::npos) {
      return fail(std::format("'<' in the value of attribute {}", n));
    }
    std::optional<std::string> p = entities(v, i_);
    i_ = end + 1;
    return p;
  }

  std::optional<std::string> open_tag() {
    ++i_;
    const std::string_view n = name();
    if (n.empty()) {
      return fail("a tag without a name");
    }
    if (open_.empty() && root_seen_) {
      return fail(std::format("a second root element <{}>", n));
    }
    root_seen_ = true;
    std::vector<std::string_view> seen;
    while (true) {
      const std::size_t before = i_;
      skip_space();
      if (starts("/>")) {
        i_ += 2;
        return std::nullopt;
      }
      if (starts(">")) {
        ++i_;
        open_.push_back(n);
        return std::nullopt;
      }
      if (i_ >= d_.size()) {
        return fail(std::format("tag <{}> not closed", n));
      }
      if (i_ == before) {
        return fail(std::format("no space before an attribute of <{}>", n));
      }
      if (std::optional<std::string> p = attribute(seen)) {
        return p;
      }
    }
  }
};

// The plot area and its scales.
struct Area {
  double x0 = 0.0;
  double y0 = 0.0;
  double x1 = 0.0;
  double y1 = 0.0;
  double lo = 0.0;
  double hi = 1.0;
  double t0 = 0.0;
  double t1 = 1.0;
  std::size_t columns = 1;
  [[nodiscard]] double y(double v) const {
    return y1 - ((v - lo) / (hi - lo) * (y1 - y0));
  }
  [[nodiscard]] double x_of_t(double t) const {
    return x0 + ((t - t0) / (t1 - t0) * (x1 - x0));
  }
  [[nodiscard]] double x_of_column(double c) const {
    return x0 + ((c + 0.5) * (x1 - x0) / static_cast<double>(columns));
  }
};

std::string axes(const PlotFrame& f, const Area& a, Theme theme) {
  const std::string rule = paint_hex(theme, Paint::Rule);
  const std::string dim = paint_hex(theme, Paint::Dim);
  std::string out = "<g class=\"axes\">";
  for (std::size_t i = 0; i < f.y_ticks.size(); ++i) {
    const double y = a.y(f.y_ticks[i]);
    out += svg::line(a.x0, y, a.x1, y, rule, 1.0, "stroke-opacity=\"0.45\"");
    out += svg::text(a.x0 - 8.0, y + 4.0, "end", kLabelPx, dim, "mono", f.y_labels[i]);
  }
  for (std::size_t i = 0; i < f.x_ticks.size(); ++i) {
    const double x = a.x_of_t(f.x_ticks[i]);
    out += svg::line(x, a.y1, x, a.y1 + 5.0, rule, 1.0);
    out += svg::text(x, a.y1 + 20.0, "middle", kLabelPx, dim, "mono", f.x_labels[i]);
  }
  out += svg::text(a.x1 + 8.0, a.y1 + 20.0, "start", kLabelPx, dim, "mono", "t [s]");
  out += std::format(
      "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" fill=\"none\" stroke=\"{}\"/>",
      svg::num(a.x0), svg::num(a.y0), svg::num(a.x1 - a.x0), svg::num(a.y1 - a.y0), rule);
  return out + "</g>";
}

// The rest of a group as a filled min..max area, one polygon per run of
// columns with data.
std::string group_area(std::span<const Bucket> cols, const Area& a, Theme theme) {
  std::string d;
  std::size_t c = 0;
  while (c < cols.size()) {
    if (!cols[c].any) {
      ++c;
      continue;
    }
    std::size_t end = c;
    while (end < cols.size() && cols[end].any) {
      ++end;
    }
    for (std::size_t k = c; k < end; ++k) {
      d += std::format("{}{},{}", k == c ? "M" : "L",
                       svg::num(a.x_of_column(static_cast<double>(k))), svg::num(a.y(cols[k].max)));
    }
    for (std::size_t k = end; k > c; --k) {
      d += std::format("L{},{}", svg::num(a.x_of_column(static_cast<double>(k - 1))),
                       svg::num(a.y(cols[k - 1].min)));
    }
    d += "Z";
    c = end;
  }
  if (d.empty()) {
    return {};
  }
  return std::format("<path class=\"group\" d=\"{}\" fill=\"{}\" fill-opacity=\"0.22\"/>", d,
                     paint_hex(theme, Paint::Dim));
}

// One line: a polyline through the column midpoints and a vertical
// segment from min to max where a column holds a swing.
std::string data_line(const PlotLine& l, const Area& a, Theme theme) {
  std::string d;
  bool joined = false;
  for (std::size_t c = 0; c < l.columns.size(); ++c) {
    const Bucket& b = l.columns[c];
    if (!b.any) {
      joined = false;
      continue;
    }
    const double x = a.x_of_column(static_cast<double>(c));
    d += std::format("{}{},{}", joined ? "L" : "M", svg::num(x),
                     svg::num(a.y(0.5 * (b.min + b.max))));
    joined = true;
  }
  for (std::size_t c = 0; c < l.columns.size(); ++c) {
    const Bucket& b = l.columns[c];
    if (b.any && a.y(b.min) - a.y(b.max) >= kMinSegmentPx) {
      const double x = a.x_of_column(static_cast<double>(c));
      d += std::format("M{},{}L{},{}", svg::num(x), svg::num(a.y(b.max)), svg::num(x),
                       svg::num(a.y(b.min)));
    }
  }
  if (d.empty()) {
    return {};
  }
  return std::format(
      "<path class=\"line\" d=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"{}\" "
      "stroke-linejoin=\"round\" stroke-linecap=\"round\"/>",
      d, paint_hex(theme, token_paint(l.token)), svg::num(kLinePx));
}

std::string bands_and_marks(const PlotSpec& spec, const PlotFrame& f, const Area& a, Theme theme) {
  const std::string text = paint_hex(theme, Paint::Text);
  const std::string event = paint_hex(theme, Paint::Event);
  std::string out;
  for (const PlotBand& b : spec.bands) {
    const double y = a.y(b.level);
    out += svg::line(a.x0, y, a.x1, y, text, 1.0, "stroke-dasharray=\"6 4\"");
    out += svg::text(a.x1 + 8.0, y + 4.0, "start", kLabelPx, text, "mono", b.label);
  }
  const auto x_of_dot = [&](std::size_t dot) {
    return a.x0 +
           ((static_cast<double>(dot) + 0.5) * (a.x1 - a.x0) / static_cast<double>(a.columns));
  };
  for (const MarkLine& e : f.events) {
    const double x = x_of_dot(e.dot_x);
    out += svg::line(x, a.y0, x, a.y1, event, 1.25, "stroke-dasharray=\"4 3\"");
  }
  for (const PlotMark& m : spec.marks) {
    const double end_s = m.t_s + m.duration_s;
    if (!m.now && m.duration_s > 0.0 && end_s >= spec.t0_s && end_s <= spec.t1_s) {
      const double x = a.x_of_t(end_s);
      out += svg::line(x, a.y0, x, a.y1, event, 1.0, "stroke-dasharray=\"2 3\"");
    } else if (m.now && m.t_s >= spec.t0_s && m.t_s <= spec.t1_s) {
      const double x = a.x_of_t(m.t_s);
      out += svg::line(x, a.y0, x, a.y1, paint_hex(theme, Paint::Dim), 1.0,
                       "stroke-dasharray=\"2 4\"");
    }
  }
  if (spec.cursor_t_s) {
    const double x = a.x_of_t(*spec.cursor_t_s);
    out +=
        svg::line(x, a.y0, x, a.y1, paint_hex(theme, Paint::Dim), 1.0, "stroke-dasharray=\"2 4\"");
  }
  return out;
}

// The caption (event labels, then the plot's own caption) and the legend, as
// the terminal writes them.
std::string caption_and_legend(const PlotSpec& spec, const PlotFrame& f, const Area& a, Theme theme,
                               double width_px) {
  std::string caption;
  for (const MarkLine& e : f.events) {
    caption += (caption.empty() ? "| " : "   | ") + e.label;
  }
  if (!spec.caption.empty()) {
    caption += (caption.empty() ? "" : "   ") + spec.caption;
  }
  std::string out;
  if (!caption.empty()) {
    out += svg::text(a.x0, a.y1 + 44.0, "start", kLabelPx, paint_hex(theme, Paint::Event), "mono",
                     caption);
  }
  struct Item {
    std::string text;
    Paint paint;
    bool area;
  };
  std::vector<Item> items;
  for (std::size_t i = 0; i < spec.lines.size(); ++i) {
    std::string t = spec.lines[i].legend;
    if (spec.cursor_t_s && i < spec.cursor_values.size()) {
      t += " = " + spec.cursor_values[i];
    }
    items.push_back({.text = t, .paint = token_paint(spec.lines[i].token), .area = false});
  }
  if (!spec.group_legend.empty()) {
    std::string t = spec.group_legend;
    if (t.starts_with(": ")) {
      t.erase(0, 2);
    }
    items.push_back({.text = t, .paint = Paint::Dim, .area = true});
  }
  if (!spec.bands.empty()) {
    items.push_back({.text = std::format("{} requirement band{}", spec.bands.size(),
                                         spec.bands.size() == 1 ? "" : "s"),
                     .paint = Paint::Text,
                     .area = false});
  }
  if (!f.events.empty()) {
    items.push_back({.text = "event", .paint = Paint::Event, .area = false});
  }
  constexpr double kSwatchPx = 18.0;
  constexpr double kGapPx = 22.0;
  constexpr double kRowPx = 18.0;
  double x = a.x0;
  double y = a.y1 + 68.0;
  for (const Item& it : items) {
    const double w = kSwatchPx + 6.0 +
                     (static_cast<double>(glyph_count(it.text)) * kLabelPx * svg::kMonoAdvanceEm);
    if (x > a.x0 && x + w > width_px - 16.0) {
      x = a.x0;
      y += kRowPx;
    }
    const std::string hex = paint_hex(theme, it.paint);
    out += it.area ? std::format(
                         "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"8\" fill=\"{}\" "
                         "fill-opacity=\"0.35\"/>",
                         svg::num(x), svg::num(y - 8.0), svg::num(kSwatchPx), hex)
                   : svg::line(x, y - 4.0, x + kSwatchPx, y - 4.0, hex, 2.0,
                               it.paint == Paint::Event || it.paint == Paint::Text
                                   ? "stroke-dasharray=\"4 3\""
                                   : "");
    out += svg::text(x + kSwatchPx + 6.0, y, "start", kLabelPx, paint_hex(theme, Paint::Text),
                     "mono", it.text);
    x += w + kGapPx;
  }
  return out;
}

}  // namespace

Rgb paint_rgb(Theme theme, Paint paint) {
  return kPalette.at(theme == Theme::Light ? 1 : 0).at(static_cast<std::size_t>(paint));
}

std::string paint_hex(Theme theme, Paint paint) {
  const Rgb c = paint_rgb(theme, paint);
  return std::format("#{:02x}{:02x}{:02x}", c.r, c.g, c.b);
}

Paint token_paint(Token token) {
  switch (token) {
    case Token::Rose:
      return Paint::Line1;
    case Token::Accent:
      return Paint::Line2;
    case Token::Amber:
      return Paint::Line3;
    case Token::AccentDeep:
      return Paint::Line4;
    case Token::Dim:
      return Paint::Dim;
    case Token::Error:
      return Paint::Error;
    default:
      return Paint::Text;
  }
}

std::string xml_escape(std::string_view text) {
  std::string out;
  out.reserve(text.size());
  for (const char c : text) {
    switch (c) {
      case '&':
        out += "&amp;";
        break;
      case '<':
        out += "&lt;";
        break;
      case '>':
        out += "&gt;";
        break;
      case '"':
        out += "&quot;";
        break;
      case '\'':
        out += "&apos;";
        break;
      default:
        out += c;
    }
  }
  return out;
}

std::optional<std::string> xml_problem(std::string_view doc) {
  return XmlCheck(doc).run();
}

std::size_t svg_plot_columns(double width_px) {
  const double w = std::floor(width_px - kLeftPx - kRightPx);
  if (!(w >= 1.0)) {
    throw std::invalid_argument(
        std::format("svg_plot_columns: a plot {} px wide leaves no plot area (margins {} px)",
                    width_px, kLeftPx + kRightPx));
  }
  return static_cast<std::size_t>(w);
}

PlotFrame svg_plot_frame(const PlotSpec& spec, double width_px) {
  return plot_frame(spec, kSvgYTicks, kSvgXTicks, svg_plot_columns(width_px));
}

std::string render_plot_svg(const PlotSpec& spec, Theme theme, SvgBox box) {
  if (!(box.height_px > kTopPx + kBottomPx + 1.0)) {
    throw std::invalid_argument(
        std::format("render_plot_svg: a plot {} px high leaves no plot area", box.height_px));
  }
  const PlotFrame f = svg_plot_frame(spec, box.width_px);
  const Area a{.x0 = kLeftPx,
               .y0 = kTopPx,
               .x1 = kLeftPx + static_cast<double>(svg_plot_columns(box.width_px)),
               .y1 = box.height_px - kBottomPx,
               .lo = f.y_lo,
               .hi = f.y_hi,
               .t0 = spec.t0_s,
               .t1 = spec.t1_s,
               .columns = svg_plot_columns(box.width_px)};
  std::string out = svg::open(box, paint_hex(theme, Paint::Ground), spec.title);
  out += svg::text(a.x0, 26.0, "start", kTitlePx, paint_hex(theme, Paint::Text), "sans", spec.title,
                   "font-weight=\"600\"");
  out += axes(f, a, theme);
  out += group_area(spec.group, a, theme);
  out += bands_and_marks(spec, f, a, theme);
  for (const PlotLine& l : spec.lines) {
    out += data_line(l, a, theme);
  }
  out += caption_and_legend(spec, f, a, theme, box.width_px);
  return out + "</svg>\n";
}

std::string svg_file(std::string_view svg_element) {
  return "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n" + std::string(svg_element);
}

namespace svg {

std::string num(double v) {
  const std::string s = std::format("{:.2f}", v);
  return s == "-0.00" ? std::string("0.00") : s;
}

std::string text(double x, double y, std::string_view anchor, double size_px, std::string_view fill,
                 std::string_view family, std::string_view body, std::string_view extra) {
  return std::format(
      "<text x=\"{}\" y=\"{}\" text-anchor=\"{}\" font-size=\"{}\" fill=\"{}\" "
      "font-family=\"{}\"{}{}>{}</text>",
      num(x), num(y), anchor, num(size_px), fill, family == "mono" ? kMono : kSans,
      extra.empty() ? "" : " ", extra, xml_escape(body));
}

std::string line(double x0, double y0, double x1, double y1, std::string_view stroke,
                 double width_px, std::string_view extra) {
  return std::format(
      "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"{}\"{}{}/>",
      num(x0), num(y0), num(x1), num(y1), stroke, num(width_px), extra.empty() ? "" : " ", extra);
}

std::string open(SvgBox box, std::string_view ground, std::string_view label) {
  return std::format(
      "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{0}\" height=\"{1}\" "
      "viewBox=\"0 0 {0} {1}\" role=\"img\" aria-label=\"{2}\" "
      "style=\"font-variant-numeric: tabular-nums; white-space: pre\">"
      "<rect width=\"{0}\" height=\"{1}\" fill=\"{3}\"/>",
      num(box.width_px), num(box.height_px), xml_escape(label), ground);
}

}  // namespace svg

}  // namespace dommel::ui
