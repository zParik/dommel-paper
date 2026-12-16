#pragma once
// What the terminal view plots from a run's live feed
//: groups of series of one
// quantity and one unit, each series folded into peak-detect buckets as the
// run publishes rows, and the plots, legends and facts built from them.
// Reads only rows below the counts the run published;
// allocates only when a group is first shown or the
// time window changes.
#include "dommel/live_feed.hpp"

#include "ui/plot.hpp"
#include "ui/run_state.hpp"
#include "ui/verdict.hpp"

#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace dommel::ui {

/// One plotted element of a group: its name ("16", "39_G") and its fold.
struct GroupSeries {
  std::string element;
  SeriesView view;
  BucketFold fold;
};

/// A quantity of many elements on one axis: recorded columns of one probe
/// kind, or a specification's monitor signals of one rule from a live trace.
struct Group {
  static constexpr std::size_t kNoTrace = static_cast<std::size_t>(-1);
  std::string title;             ///< "Bus voltage", "Bus voltage, fundamental"
  std::string kind;              ///< the probe kind: "vt", "vt_fund_min", "speed"
  std::string unit;              ///< "pu"; "unit not listed" when the probe table has none
  std::string element_word;      ///< "buses", "machines", "devices"
  std::size_t trace = kNoTrace;  ///< The trace whose row count bounds the rows.
  std::size_t spec = kNoTrace;   ///< The specification a trace group scores.
  LiveTraceRule rule = LiveTraceRule::Other;
  std::vector<std::size_t> signals;  ///< Trace signal per series (trace groups).
  std::vector<GroupSeries> series;
  std::size_t omitted = 0;  ///< Elements past kMaxPlotSeries, named in the title.
};

/// The probe kinds of a preset key `1` to `5`, one plot each.
[[nodiscard]] std::vector<std::string> preset_kinds(int preset);
/// The preset's name for the key bar: "Frequency", "Bus voltages", ...
[[nodiscard]] std::string preset_name(int preset);

/// Every recorded column kind of `layout` as a group (no folds yet).
[[nodiscard]] std::vector<Group> column_groups(const LiveLayout& layout);
/// The groups of specification `spec`'s monitor signals in a live trace,
/// one per rule (an envelope's vt_fund_min and vt_fund_max; the frequency
/// band's f_meas), empty when the run has no trace.
[[nodiscard]] std::vector<Group> trace_groups(const LiveLayout& layout, std::size_t spec);

/// Creates the folds of `g` over [t0_s, t1_s] (from row 0): when first shown
/// and after the window changes.
void reset_folds(Group& g, const LiveLayout& layout, double t0_s, double t1_s);
/// Folds the rows the run published since the last call.
void fold_published(Group& g, const LiveFeed& feed);

/// Rows of a group's series as CSV text (`Y` on a plot).
struct WindowCsv {
  std::string text;        ///< "t [s],<element> [unit],..." then one line per row
  std::size_t rows = 0;    ///< rows in `text`
  std::size_t in_all = 0;  ///< rows the window holds
};

/// Series `series` of `g` over the first `rows` rows that fall in [t0_s,
/// t1_s], one CSV line per row (a trace signal's absent sample is an empty
/// cell), stopping before `cap` bytes; `in_all` counts every row in the
/// window.
[[nodiscard]] WindowCsv window_csv(const Group& g, std::span<const std::size_t> series,
                                   std::size_t rows, double t0_s, double t1_s, std::size_t cap);

/// The series of `g` a plot draws as lines (rule P4): every series of a
/// group of at most kMaxPlotLines, else the two most relevant: `prefer`
/// first (the binding and next formula's elements), then the largest swing.
struct LinePick {
  std::size_t index;
  std::string why;  ///< "(worst margin)", "(largest swing)", "(second)"
};
[[nodiscard]] std::vector<LinePick> pick_lines(const Group& g, std::span<const std::string> prefer,
                                               std::span<const std::string> prefer_why);

/// What a plot pane shows beyond its group: the bands it may draw (only on the
/// scored signal), the marks, the window, the cursor, a note.
struct PaneContext {
  std::vector<LiveBand> bands;
  std::vector<std::string> prefer;
  std::vector<std::string> prefer_why;
  std::vector<LiveMark> marks;
  std::optional<double> now_s;
  std::optional<double> cursor_s;
  double t0_s = 0.0;
  double t1_s = 1.0;
  std::string title_suffix;  ///< "(the signal the requirement scores)"
  std::string note;          ///< A caption line under the legend.
};

[[nodiscard]] PlotSpec build_plot(const Group& g, const PaneContext& c, std::size_t width);
/// The same plot on `columns` data columns (the SVG renderer's pixel
/// columns); build_plot is this with dot_columns(width).
[[nodiscard]] PlotSpec build_plot_columns(const Group& g, const PaneContext& c,
                                          std::size_t columns);

/// The facts strip of a case without specifications: per group, the
/// extreme with its element and time and the value at the end.
[[nodiscard]] StyledLine fact_line(const Group& g, double t_end_s);

/// "vt(16)" to {"vt", "16"}; nullopt for a name that is not kind(element).
struct ProbeName {
  std::string kind;
  std::string element;
};
/// A time as the screen writes it, with its unit, to the millisecond:
/// "5.000 s", "5.083 s".
[[nodiscard]] std::string time_text(double t_s);
/// An event's label as the plot writes it (rule P3).
[[nodiscard]] std::string mark_text(const LiveMark& m);

[[nodiscard]] std::optional<ProbeName> split_probe_name(std::string_view name);

}  // namespace dommel::ui
