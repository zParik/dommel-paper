#pragma once
// Plots for the terminal view: a series
// is folded into a fixed number of time buckets that keep each bucket's
// minimum and maximum (peak detection), so a 20 ms dip in a 12 s run is never
// lost between dot columns; the buckets are drawn as braille dots with
// requirement bands, event marks, axes with ticks and units, and a legend.
// Pure: the output is styled text a view turns into widgets.
#include "ui/style.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace dommel::ui {

/// Buckets per series over the visible time window: 1024 covers the 460 dot
/// columns of a 230-column terminal with room to spare (spec, "Memory").
inline constexpr std::size_t kPlotBuckets = 1024;
/// Series one screen holds buckets for: a 240-bus preset fits (spec: 256).
inline constexpr std::size_t kMaxPlotSeries = 256;
/// Lines drawn per plot (rule P4); the rest of a group is a min..max band.
inline constexpr std::size_t kMaxPlotLines = 4;

/// One series as stored by the run: value of row r at data[r * stride],
/// its time time[r] (or r * row_step_s when time is null), present unless
/// states[r * stride] lacks the present bit (trace signals; null: always).
struct SeriesView {
  const double* data = nullptr;
  std::size_t stride = 1;
  const double* time = nullptr;
  double row_step_s = 0.0;
  const std::uint8_t* states = nullptr;
  std::uint8_t present_bit = 1;
};

struct Bucket {
  double min = 0.0;
  double max = 0.0;
  double t_min_s = 0.0;  ///< time of the first sample at min
  double t_max_s = 0.0;  ///< time of the first sample at max
  bool any = false;
};

/// The peak-detect buckets of one series over [t0_s, t1_s], folded
/// incrementally as rows arrive: fold(rows) reads only rows not read
/// before, so a frame costs the new rows, not the whole run.
class BucketFold {
 public:
  BucketFold() = default;
  BucketFold(SeriesView series, double t0_s, double t1_s);
  /// Folds rows [folded(), rows) into the buckets.
  void fold(std::size_t rows);
  [[nodiscard]] std::size_t folded() const {
    return folded_;
  }
  [[nodiscard]] std::span<const Bucket> buckets() const {
    return buckets_;
  }
  [[nodiscard]] double t0_s() const {
    return t0_s_;
  }
  [[nodiscard]] double t1_s() const {
    return t1_s_;
  }
  /// Folds one sample at time `t` (outside the window: ignored). A fold
  /// built without a series (a CSV read row by row) is filled this way.
  void add(double t, double v);
  /// The value at the last folded row at or before `t_s` (cursor readout).
  [[nodiscard]] std::optional<double> value_at(double t_s) const;

 private:
  [[nodiscard]] double time_of(std::size_t r) const;
  SeriesView series_;
  double t0_s_ = 0.0;
  double t1_s_ = 1.0;
  std::size_t folded_ = 0;
  std::vector<Bucket> buckets_;
};

/// The minimum and maximum of `buckets` with data (none when empty).
[[nodiscard]] std::optional<Bucket> extent(std::span<const Bucket> buckets);
/// `buckets` merged into `columns` columns, each the min and max of the
/// buckets it covers.
[[nodiscard]] std::vector<Bucket> to_columns(std::span<const Bucket> buckets, std::size_t columns);

/// Round tick values covering [lo, hi]: steps of 1, 2, 2.5 or 5 times a power
/// of ten, at least `min_ticks` of them where the range allows.
[[nodiscard]] std::vector<double> nice_ticks(double lo, double hi, std::size_t min_ticks);
/// A tick label: the shortest decimal form of `v` at the tick step's
/// precision ("0.25", "12", "1.005").
[[nodiscard]] std::string tick_label(double v, double step);

/// A run of text in one colour token (dim, bold or inverted when set).
struct Span {
  std::string text;
  Token token = Token::Text;
  bool bold = false;
};
using StyledLine = std::vector<Span>;
[[nodiscard]] std::string plain_text(const StyledLine& line);
[[nodiscard]] std::size_t width_of(const StyledLine& line);
/// `line` cut to `width` glyphs (the cut span ends in an ellipsis) or padded
/// with spaces to exactly `width`.
[[nodiscard]] StyledLine fit(StyledLine line, std::size_t width);

/// What one plot draws.
struct PlotLine {
  std::vector<Bucket> columns;  ///< One per dot column, from to_columns().
  Token token = Token::Text;
  std::string legend;
};
struct PlotBand {
  double level = 0.0;
  std::string label;  ///< "0.9 pu 6 s", written in the right margin.
};
struct PlotMark {
  double t_s = 0.0;
  double duration_s = 0.0;
  std::string label;
  bool now = false;  ///< The simulation-time cursor of a running run.
};
struct PlotSpec {
  std::string title;
  std::string unit;
  std::vector<PlotLine> lines;       ///< At most kMaxPlotLines, drawn in order.
  std::vector<Bucket> group;         ///< The rest of the group, min..max per column.
  std::string group_legend;          ///< ": 38 other buses, min..max"
  std::vector<PlotBand> bands;       ///< Only over the scored signal.
  std::vector<PlotMark> marks;       ///< Rule P3.
  std::optional<double> cursor_t_s;  ///< Rule P8.
  std::vector<std::string> cursor_values;
  double t0_s = 0.0;
  double t1_s = 1.0;
  std::string caption;  ///< A line under the axis (events, binding window, a note).
};

/// The plot as `rows` lines of `width` columns: a title line, the dot area
/// with its y gutter and right margin, the x axis, tick labels, the caption
/// and the legend. Data columns = width - gutter - margin; each holds two
/// dot columns.
/// The time cursor's readout as one line of text (`y` on a plot): the
/// plot's title, the cursor time and each line's value with the unit
/// ("Bus voltage at t = 6.250 s: bus 16 0.91234 pu, bus 39 1.0112 pu"); empty
/// without a cursor.
[[nodiscard]] std::string cursor_readout(const PlotSpec& spec);

[[nodiscard]] std::vector<StyledLine> render_plot(const PlotSpec& spec, std::size_t width,
                                                  std::size_t rows);
/// The dot columns render_plot() gives a plot of `width` columns.
[[nodiscard]] std::size_t dot_columns(std::size_t width);

/// One drawn event line (rule P3): the marks whose start falls in one cell
/// share it and one label; more than one mark adds the time from the first
/// to the last start ("; ", then "(50 ms)").
struct MarkLine {
  std::size_t dot_x = 0;
  std::string label;
};
/// The event lines of the marks inside [t0_s, t1_s] on `dots_x` dot
/// columns (two per cell), in time order; `now` marks are not events.
[[nodiscard]] std::vector<MarkLine> mark_lines(std::span<const PlotMark> marks, double t0_s,
                                               double t1_s, std::size_t dots_x);
/// The axes of one plot, computed once for both renderers (the terminal's
/// render_plot and the SVG's render_plot_svg): the y range of rule P6, the y
/// and x ticks with their labels (at least `y_ticks` and `x_ticks`; at least
/// three labelled ticks) and the labelled event lines on `dots_x` columns.
struct PlotFrame {
  double y_lo = 0.0;
  double y_hi = 1.0;
  std::vector<double> y_ticks;
  std::vector<std::string> y_labels;
  std::vector<double> x_ticks;
  std::vector<std::string> x_labels;
  std::vector<MarkLine> events;
};
[[nodiscard]] PlotFrame plot_frame(const PlotSpec& spec, std::size_t y_ticks, std::size_t x_ticks,
                                   std::size_t dots_x);
/// A duration as read on a plot: "83.3 ms" below 1 s, "2 s" from 1 s.
[[nodiscard]] std::string duration_text(double s);

}  // namespace dommel::ui
