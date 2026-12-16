#include "ui/plot.hpp"

#include "ui/text.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace dommel::ui {

namespace {

constexpr std::size_t kGutter = 8;            // "  1.005 " then the axis glyph
constexpr std::size_t kMargin = 15;           // the widest band label, "0.25 pu 0.32 s" + space
constexpr std::size_t kFixedRows = 5;         // title, x axis, x labels, caption, legend
constexpr double kHeadroom = 0.05;            // rule P6: 5 % of the data range on each side
constexpr std::size_t kColumnsPerXTick = 16;  // a time label every 16 cells or more
constexpr std::size_t kRowsPerYTick = 3;      // a y label every 3 cell rows or more
constexpr std::size_t kMinTicks = 3;          // at least three labelled ticks

std::size_t x_ticks_for(std::size_t cells) {
  return std::max(kMinTicks, cells / kColumnsPerXTick);
}

// Braille dots of one cell (Unicode U+2800 block): column c in {0, 1}, row r
// in {0..3} from the top.
constexpr std::uint8_t kDot[2][4] = {{0x01, 0x02, 0x04, 0x40}, {0x08, 0x10, 0x20, 0x80}};

std::string braille(std::uint8_t dots) {
  const char32_t cp = 0x2800U + dots;
  std::string out;
  out += static_cast<char>(0xE0U | (cp >> 12U));
  out += static_cast<char>(0x80U | ((cp >> 6U) & 0x3FU));
  out += static_cast<char>(0x80U | (cp & 0x3FU));
  return out;
}

// A layer of the dot area, in drawing priority (later wins a cell's colour).
enum class Layer : std::uint8_t { None, Group, Mark, Band, Line };

struct Cell {
  std::uint8_t dots = 0;
  Layer layer = Layer::None;
  Token token = Token::Dim;
};

class DotGrid {
 public:
  DotGrid(std::size_t cells_x, std::size_t cells_y)
      : cx_(cells_x), cy_(cells_y), cells_(cells_x * cells_y) {}
  [[nodiscard]] std::size_t dots_x() const {
    return 2 * cx_;
  }
  [[nodiscard]] std::size_t dots_y() const {
    return 4 * cy_;
  }
  void set(std::size_t x, std::size_t y, Layer layer, Token token) {
    if (x >= dots_x() || y >= dots_y()) {
      return;
    }
    Cell& c = cells_[((y / 4) * cx_) + (x / 2)];
    c.dots = static_cast<std::uint8_t>(c.dots | kDot[x % 2][y % 4]);
    if (layer >= c.layer) {
      c.layer = layer;
      c.token = token;
    }
  }
  void span(std::size_t x, std::size_t y_lo, std::size_t y_hi, Layer layer, Token token) {
    for (std::size_t y = y_lo; y <= y_hi; ++y) {
      set(x, y, layer, token);
    }
  }
  [[nodiscard]] const Cell& at(std::size_t col, std::size_t row) const {
    return cells_[(row * cx_) + col];
  }

 private:
  std::size_t cx_;
  std::size_t cy_;
  std::vector<Cell> cells_;
};

struct YScale {
  double lo = 0.0;
  double hi = 1.0;
  std::size_t dots = 4;
  // The dot row of value v, 0 at the top, clamped into the area.
  [[nodiscard]] std::size_t row(double v) const {
    const double f = (hi - v) / (hi - lo);
    const double r = std::round(f * static_cast<double>(dots - 1));
    return static_cast<std::size_t>(std::clamp(r, 0.0, static_cast<double>(dots - 1)));
  }
};

// Rule P6: the extent of every drawn bucket and band level, widened by 5 %
// of the range on each side (or by max(5 % of |hi|, 0.05) for a flat range).
std::pair<double, double> y_range(const PlotSpec& spec) {
  double lo = std::numeric_limits<double>::infinity();
  double hi = -lo;
  const auto take = [&](const Bucket& b) {
    if (b.any) {
      lo = std::min(lo, b.min);
      hi = std::max(hi, b.max);
    }
  };
  for (const PlotLine& l : spec.lines) {
    std::ranges::for_each(l.columns, take);
  }
  std::ranges::for_each(spec.group, take);
  for (const PlotBand& b : spec.bands) {
    lo = std::min(lo, b.level);
    hi = std::max(hi, b.level);
  }
  if (!std::isfinite(lo) || !std::isfinite(hi)) {
    lo = 0.0;
    hi = 1.0;
  }
  if (hi - lo <= 0.0) {
    const double pad = std::max(std::abs(hi) * kHeadroom, kHeadroom);
    lo -= pad;
    hi += pad;
  } else {
    const double pad = (hi - lo) * kHeadroom;
    lo -= pad;
    hi += pad;
  }
  return {lo, hi};
}

std::size_t dot_x(double t, double t0, double t1, std::size_t dots) {
  const double f = (t - t0) / (t1 - t0);
  const double x = std::floor(f * static_cast<double>(dots));
  return static_cast<std::size_t>(std::clamp(x, 0.0, static_cast<double>(dots - 1)));
}

void draw_columns(DotGrid& g, const YScale& y, std::span<const Bucket> cols, Layer layer,
                  Token token, bool fill) {
  std::optional<Bucket> prev;
  for (std::size_t x = 0; x < cols.size() && x < g.dots_x(); ++x) {
    const Bucket& b = cols[x];
    if (!b.any) {
      prev.reset();
      continue;
    }
    double lo = b.min;
    double hi = b.max;
    if (prev && !fill) {
      // Join the previous column, so a line has no gaps between columns.
      lo = std::min(lo, prev->max);
      hi = std::max(hi, prev->min);
    }
    g.span(x, y.row(hi), y.row(lo), layer, token);
    prev = b;
  }
}

void draw_band(DotGrid& g, const YScale& y, double level) {
  const std::size_t r = y.row(level);
  for (std::size_t x = 0; x < g.dots_x(); x += 2) {
    g.set(x, r, Layer::Band, Token::Text);
  }
}

void draw_mark(DotGrid& g, std::size_t x, bool now) {
  for (std::size_t r = 0; r < g.dots_y(); r += now ? 3 : 2) {
    g.set(x, r, Layer::Mark, now ? Token::Dim : Token::Amber);
  }
}

std::string pad_left(const std::string& s, std::size_t width) {
  const std::size_t n = glyph_count(s);
  return n >= width ? s : std::string(width - n, ' ') + s;
}

std::string pad_right(const std::string& s, std::size_t width) {
  const std::size_t n = glyph_count(s);
  return n >= width ? ellipsize(s, width) : s + std::string(width - n, ' ');
}

// The band label of each cell row (the right margin), and the tick of each
// row (the gutter).
std::vector<std::string> row_labels(std::size_t rows, std::span<const double> values,
                                    const YScale& y, std::span<const std::string> labels) {
  std::vector<std::string> out(rows);
  for (std::size_t i = 0; i < values.size(); ++i) {
    std::string& slot = out[y.row(values[i]) / 4];
    if (slot.empty()) {
      slot = labels[i];
    }
  }
  return out;
}

StyledLine dot_row(const DotGrid& g, std::size_t row, std::size_t cells) {
  StyledLine line;
  for (std::size_t c = 0; c < cells; ++c) {
    const Cell& cell = g.at(c, row);
    const std::string glyph = cell.dots == 0 ? std::string(" ") : braille(cell.dots);
    const Token token = cell.dots == 0 ? Token::Dim : cell.token;
    if (!line.empty() && line.back().token == token) {
      line.back().text += glyph;
    } else {
      line.push_back({.text = glyph, .token = token});
    }
  }
  return line;
}

StyledLine x_labels(const PlotSpec& spec, const PlotFrame& f, std::size_t cells,
                    std::size_t width) {
  std::string row(cells + kGutter, ' ');
  for (std::size_t i = 0; i < f.x_ticks.size(); ++i) {
    const std::size_t col = kGutter + (dot_x(f.x_ticks[i], spec.t0_s, spec.t1_s, 2 * cells) / 2);
    const std::string& label = f.x_labels[i];
    if (col + label.size() <= row.size()) {
      row.replace(col, label.size(), label);
    }
  }
  return {{.text = pad_right(row + " t [s]", width), .token = Token::Dim}};
}

StyledLine x_axis(const PlotSpec& spec, const PlotFrame& f, std::size_t cells) {
  std::string row(cells, '-');
  for (const double t : f.x_ticks) {
    row[dot_x(t, spec.t0_s, spec.t1_s, 2 * cells) / 2] = '+';
  }
  return {{.text = std::string(kGutter - 1, ' ') + "+" + row, .token = Token::Dim}};
}

}  // namespace

std::string cursor_readout(const PlotSpec& spec) {
  if (!spec.cursor_t_s) {
    return {};
  }
  std::string out = std::format("{} at t = {:.3f} s:", spec.title, *spec.cursor_t_s);
  // A cursor value is "<element> <value>" ("bus 16 0.91234"), or
  // "<element> -" before the run reached the cursor.
  for (std::size_t i = 0; i < spec.cursor_values.size(); ++i) {
    const std::string& v = spec.cursor_values[i];
    out += std::format("{} {}{}", i == 0 ? "" : ",", v, v.ends_with(" -") ? "" : " " + spec.unit);
  }
  return out;
}

namespace {

StyledLine legend_line(const PlotSpec& spec, std::size_t width) {
  StyledLine line{{.text = "legend ", .token = Token::Dim}};
  for (std::size_t i = 0; i < spec.lines.size(); ++i) {
    std::string text = spec.lines[i].legend;
    if (spec.cursor_t_s && i < spec.cursor_values.size()) {
      text += " = " + spec.cursor_values[i];
    }
    line.push_back({.text = text + "   ", .token = spec.lines[i].token});
  }
  if (!spec.group_legend.empty()) {
    line.push_back({.text = spec.group_legend + "   ", .token = Token::Dim});
  }
  if (!spec.bands.empty()) {
    line.push_back({.text = std::format(". {} requirement band{}   ", spec.bands.size(),
                                        spec.bands.size() == 1 ? "" : "s"),
                    .token = Token::Text});
  }
  if (!spec.marks.empty()) {
    line.push_back({.text = "| event", .token = Token::Amber});
  }
  if (spec.cursor_t_s) {
    line.push_back(
        {.text = std::format("   cursor t = {:.3f} s", *spec.cursor_t_s), .token = Token::Accent});
  }
  // Cut the line to the width, keeping its spans.
  StyledLine out;
  std::size_t used = 0;
  for (Span& s : line) {
    const std::size_t n = glyph_count(s.text);
    if (used + n > width) {
      s.text = ellipsize(s.text, width - used);
      out.push_back(std::move(s));
      break;
    }
    used += n;
    out.push_back(std::move(s));
  }
  return out;
}

}  // namespace

BucketFold::BucketFold(SeriesView series, double t0_s, double t1_s)
    : series_(series), t0_s_(t0_s), t1_s_(t1_s), buckets_(kPlotBuckets) {
  if (!(t1_s > t0_s)) {
    throw std::invalid_argument(
        std::format("BucketFold: an empty time window [{}, {}] s", t0_s, t1_s));
  }
}

double BucketFold::time_of(std::size_t r) const {
  return series_.time != nullptr ? series_.time[r] : static_cast<double>(r) * series_.row_step_s;
}

void BucketFold::fold(std::size_t rows) {
  if (series_.data == nullptr) {
    return;
  }
  for (std::size_t r = folded_; r < rows; ++r) {
    const std::size_t at = r * series_.stride;
    if (series_.states != nullptr && (series_.states[at] & series_.present_bit) == 0) {
      continue;
    }
    add(time_of(r), series_.data[at]);
  }
  folded_ = std::max(folded_, rows);
}

void BucketFold::add(double t, double v) {
  if (t < t0_s_ || t > t1_s_) {
    return;
  }
  const double f = std::floor((t - t0_s_) / (t1_s_ - t0_s_) * static_cast<double>(kPlotBuckets));
  const auto b =
      static_cast<std::size_t>(std::clamp(f, 0.0, static_cast<double>(kPlotBuckets - 1)));
  Bucket& k = buckets_[b];
  if (!k.any || v < k.min) {
    k.min = v;
    k.t_min_s = t;
  }
  if (!k.any || v > k.max) {
    k.max = v;
    k.t_max_s = t;
  }
  k.any = true;
}

std::optional<double> BucketFold::value_at(double t_s) const {
  if (series_.data == nullptr || folded_ == 0) {
    return std::nullopt;
  }
  std::size_t lo = 0;
  std::size_t hi = folded_;
  while (hi - lo > 1) {  // binary search: rows are in time order
    const std::size_t mid = lo + ((hi - lo) / 2);
    (time_of(mid) <= t_s ? lo : hi) = mid;
  }
  return series_.data[lo * series_.stride];
}

std::optional<Bucket> extent(std::span<const Bucket> buckets) {
  std::optional<Bucket> out;
  for (const Bucket& b : buckets) {
    if (!b.any) {
      continue;
    }
    if (!out) {
      out = b;
    } else {
      out->min = std::min(out->min, b.min);
      out->max = std::max(out->max, b.max);
    }
  }
  return out;
}

std::vector<Bucket> to_columns(std::span<const Bucket> buckets, std::size_t columns) {
  std::vector<Bucket> out(columns);
  if (columns == 0 || buckets.empty()) {
    return out;
  }
  for (std::size_t b = 0; b < buckets.size(); ++b) {
    if (!buckets[b].any) {
      continue;
    }
    const std::size_t c = b * columns / buckets.size();
    Bucket& k = out[c];
    k.min = k.any ? std::min(k.min, buckets[b].min) : buckets[b].min;
    k.max = k.any ? std::max(k.max, buckets[b].max) : buckets[b].max;
    k.any = true;
  }
  return out;
}

std::vector<double> nice_ticks(double lo, double hi, std::size_t min_ticks) {
  if (!(hi > lo) || min_ticks < 2) {
    return {lo};
  }
  constexpr std::array<double, 4> kMantissa = {5.0, 2.5, 2.0, 1.0};
  double step = std::pow(10.0, std::ceil(std::log10(hi - lo)));
  // Shrink the step through 5, 2.5, 2, 1 times a power of ten until the
  // range holds min_ticks ticks; at most 4 steps per decade and 30 decades.
  for (int guard = 0; guard < 120; ++guard) {
    const double first = std::ceil(lo / step) * step;
    // A step wider than the range can put the first tick above hi: zero ticks, not a
    // negative count converted to an unsigned type.
    const double ticks_in_range = std::floor((hi - first) / step + 1e-9) + 1.0;
    if (ticks_in_range >= static_cast<double>(min_ticks)) {
      break;
    }
    const double decade = std::pow(10.0, std::floor(std::log10(step) + 1e-12));
    const double m = step / decade;
    double next = decade * kMantissa[0] / 10.0;
    for (const double k : kMantissa) {
      if (k < m - 1e-9) {
        next = decade * k;
        break;
      }
    }
    step = next;
  }
  std::vector<double> out;
  const double first = std::ceil(lo / step - 1e-9) * step;
  for (double t = first; t <= hi + (step * 1e-9); t += step) {
    out.push_back(std::abs(t) < step * 1e-9 ? 0.0 : t);
    if (out.size() > 64) {
      break;
    }
  }
  return out;
}

std::string tick_label(double v, double step) {
  // step = m 10^k with m in {1, 2, 2.5, 5}: -k decimals, one more for 2.5.
  const double k = std::floor(std::log10(step) + 1e-9);
  const double m = step / std::pow(10.0, k);
  const int decimals = std::clamp(static_cast<int>(-k) + (std::abs(m - 2.5) < 1e-6 ? 1 : 0), 0, 9);
  std::string s = std::format("{:.{}f}", v, decimals);
  if (s.find('.') != std::string::npos) {
    while (s.ends_with('0')) {
      s.pop_back();
    }
    if (s.ends_with('.')) {
      s.pop_back();
    }
  }
  return s == "-0" ? "0" : s;
}

std::string plain_text(const StyledLine& line) {
  std::string out;
  for (const Span& s : line) {
    out += s.text;
  }
  return out;
}

std::size_t width_of(const StyledLine& line) {
  std::size_t n = 0;
  for (const Span& s : line) {
    n += glyph_count(s.text);
  }
  return n;
}

std::size_t dot_columns(std::size_t width) {
  return width > kGutter + kMargin + 1 ? 2 * (width - kGutter - kMargin) : 0;
}

StyledLine fit(StyledLine line, std::size_t width) {
  StyledLine out;
  std::size_t used = 0;
  for (Span& s : line) {
    if (used == width) {
      break;
    }
    const std::size_t n = glyph_count(s.text);
    if (used + n > width) {
      s.text = ellipsize(s.text, width - used);
      used = width;
      out.push_back(std::move(s));
      break;
    }
    used += n;
    out.push_back(std::move(s));
  }
  if (used < width) {
    out.push_back({.text = std::string(width - used, ' '), .token = Token::Text});
  }
  return out;
}

PlotFrame plot_frame(const PlotSpec& spec, std::size_t y_ticks, std::size_t x_ticks,
                     std::size_t dots_x) {
  PlotFrame f;
  std::tie(f.y_lo, f.y_hi) = y_range(spec);
  const auto label = [](std::span<const double> ticks) {
    const double step = ticks.size() > 1 ? ticks[1] - ticks[0] : 1.0;
    std::vector<std::string> out;
    out.reserve(ticks.size());
    for (const double t : ticks) {
      out.push_back(tick_label(t, step));
    }
    return out;
  };
  f.y_ticks = nice_ticks(f.y_lo, f.y_hi, y_ticks);
  f.y_labels = label(f.y_ticks);
  f.x_ticks = nice_ticks(spec.t0_s, spec.t1_s, x_ticks);
  f.x_labels = label(f.x_ticks);
  f.events = mark_lines(spec.marks, spec.t0_s, spec.t1_s, dots_x);
  return f;
}

std::vector<StyledLine> render_plot(const PlotSpec& spec, std::size_t width, std::size_t rows) {
  std::vector<StyledLine> out;
  out.push_back({{.text = pad_right(spec.title, width), .token = Token::Accent, .bold = true}});
  if (rows <= kFixedRows || dot_columns(width) == 0) {
    return out;
  }
  const std::size_t cells = (width - kGutter - kMargin);
  const std::size_t cell_rows = rows - kFixedRows;
  DotGrid g(cells, cell_rows);
  const PlotFrame f = plot_frame(spec, std::max(kMinTicks, cell_rows / kRowsPerYTick),
                                 x_ticks_for(cells), g.dots_x());
  const YScale y{.lo = f.y_lo, .hi = f.y_hi, .dots = g.dots_y()};
  draw_columns(g, y, spec.group, Layer::Group, Token::Dim, true);
  for (const PlotBand& b : spec.bands) {
    draw_band(g, y, b.level);
  }
  for (const MarkLine& e : f.events) {
    draw_mark(g, e.dot_x, false);
  }
  for (const PlotMark& m : spec.marks) {
    const double end_s = m.t_s + m.duration_s;
    const bool end_apart = m.duration_s > 0.0 && end_s <= spec.t1_s &&
                           dot_x(end_s, spec.t0_s, spec.t1_s, g.dots_x()) / 2 !=
                               dot_x(m.t_s, spec.t0_s, spec.t1_s, g.dots_x()) / 2;
    if (m.now && m.t_s >= spec.t0_s && m.t_s <= spec.t1_s) {
      draw_mark(g, dot_x(m.t_s, spec.t0_s, spec.t1_s, g.dots_x()), true);
    } else if (!m.now && end_apart && end_s >= spec.t0_s) {
      // The end of a fault or an attack window several cells after its
      // start gets its own line; its label is the start's.
      draw_mark(g, dot_x(end_s, spec.t0_s, spec.t1_s, g.dots_x()), false);
    }
  }
  if (spec.cursor_t_s) {
    draw_mark(g, dot_x(*spec.cursor_t_s, spec.t0_s, spec.t1_s, g.dots_x()), true);
  }
  for (const PlotLine& l : spec.lines) {
    draw_columns(g, y, l.columns, Layer::Line, l.token, false);
  }
  const std::vector<std::string> gutter = row_labels(cell_rows, f.y_ticks, y, f.y_labels);
  std::vector<double> levels;
  std::vector<std::string> band_text;
  for (const PlotBand& b : spec.bands) {
    levels.push_back(b.level);
    band_text.push_back(b.label);
  }
  const std::vector<std::string> margin = row_labels(cell_rows, levels, y, band_text);
  for (std::size_t r = 0; r < cell_rows; ++r) {
    StyledLine line;
    line.push_back({.text = pad_left(gutter[r], kGutter - 2) + (gutter[r].empty() ? " |" : " +"),
                    .token = Token::Dim});
    for (Span& s : dot_row(g, r, cells)) {
      line.push_back(std::move(s));
    }
    line.push_back({.text = " " + pad_right(margin[r], kMargin - 1), .token = Token::Text});
    out.push_back(std::move(line));
  }
  out.push_back(x_axis(spec, f, cells));
  out.push_back(x_labels(spec, f, cells, width));
  std::string caption;
  for (const MarkLine& e : f.events) {
    caption += (caption.empty() ? "| " : "   | ") + e.label;
  }
  if (!spec.caption.empty()) {
    caption += (caption.empty() ? "" : "   ") + spec.caption;
  }
  out.push_back(
      {{.text = pad_right(std::string(kGutter, ' ') + caption, width), .token = Token::Amber}});
  out.push_back(legend_line(spec, width));
  return out;
}

std::vector<MarkLine> mark_lines(std::span<const PlotMark> marks, double t0_s, double t1_s,
                                 std::size_t dots_x) {
  std::vector<const PlotMark*> in;
  for (const PlotMark& m : marks) {
    if (!m.now && m.t_s >= t0_s && m.t_s <= t1_s) {
      in.push_back(&m);
    }
  }
  std::ranges::stable_sort(in, {}, &PlotMark::t_s);
  std::vector<MarkLine> out;
  double first_s = 0.0;
  std::size_t count = 0;
  const auto close_group = [&](double last_s) {
    if (count > 1) {
      out.back().label += std::format(" ({})", duration_text(last_s - first_s));
    }
  };
  double last_s = 0.0;
  for (const PlotMark* m : in) {
    const std::size_t x = dot_x(m->t_s, t0_s, t1_s, dots_x);
    if (!out.empty() && x / 2 == out.back().dot_x / 2) {
      out.back().label += "; " + m->label;
      ++count;
    } else {
      close_group(last_s);
      out.push_back({.dot_x = x, .label = m->label});
      first_s = m->t_s;
      count = 1;
    }
    last_s = m->t_s;
  }
  close_group(last_s);
  return out;
}

std::string duration_text(double s) {
  return s < 1.0 ? std::format("{:.3g} ms", s * 1e3) : std::format("{:.4g} s", s);
}

}  // namespace dommel::ui
