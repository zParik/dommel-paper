#pragma once
// The full-screen view's layout: header, requirements strip, hero plot, second plot (and
// a third with the log at 230x60 and up), status line, key bar, and the
// overlays drawn over them. Pure: styled lines of exactly the screen's size,
// turned into FTXUI elements at the end, so tests read the text.
#include "dommel/live_feed.hpp"

#include "ui/plot.hpp"
#include "ui/tui_model.hpp"
#include "ui/verdict.hpp"
#include <ftxui/dom/elements.hpp>

#include <cstddef>
#include <span>
#include <string>
#include <vector>

namespace dommel::ui {

/// Where each region goes for a screen size. rows of a plot include its
/// title, axes, caption and legend (render_plot's line count).
struct ScreenGeometry {
  bool fits = false;           ///< false below kMinColumns x kMinRows
  std::size_t strip_rows = 0;  ///< text rows inside the strip's border
  std::size_t hero_rows = 0;
  std::size_t lower_rows = 0;  ///< the second plot (and the third beside it)
  std::size_t log_rows = 0;    ///< 0 below 230x60
  std::size_t plot_width = 0;  ///< inside the border
  std::size_t lower_width = 0;
  bool third = false;
};

[[nodiscard]] ScreenGeometry screen_geometry(std::size_t width, std::size_t height);

/// One row of the case picker as shown: the row and its counts.
struct PickerRow {
  CaseRow row;
  CaseFacts facts;
};

/// What the session hands the view for one frame.
struct ScreenInputs {
  const TuiModel* model = nullptr;
  const LiveLayout* layout = nullptr;  ///< null before the first run
  std::span<const LiveFormulaScore> scores;
  std::span<const SpecVerdict> verdicts;
  std::span<const SpecVerdict> baseline_verdicts;  ///< an attacked run's baseline (else empty)
  const std::vector<double>* bounds = nullptr;
  std::string case_label;  ///< "ieee39/fault_b16_tr_scored.toml"
  CaseFacts case_facts;    ///< of the selected case, for the idle strip
  double t_s = 0.0;        ///< simulation time reached
  double t_end_s = 0.0;
  double wall_s = 0.0;                    ///< wall time of the run so far (or in all)
  double eta_s = -1.0;                    ///< negative: no estimate yet
  bool preparing = false;                 ///< the run has not finished prepare()
  std::vector<PlotSpec> plots;            ///< hero, second, third
  std::vector<StyledLine> facts;          ///< the strip of a case without a specification
  std::vector<PickerRow> picker;          ///< the case picker's rows (overlay open)
  std::vector<std::string> signal_rows;   ///< the signal picker's rows
  std::vector<std::string> verdict_rows;  ///< `v`: every formula, worst first
  std::string overlay_title;              ///< `a`, `i` and `p`: the title of the open overlay
  std::vector<StyledLine> overlay_lines;  ///< `n`: the network, drawn
  std::vector<std::string> overlay_rows;  ///< `a`, `i` and `p`: its rows, those that fit
  std::string protection_summary;  ///< "Protection: 0 of 30 relays tripped; ..." (else empty)
};

/// The whole screen, `height` lines of exactly `width` glyphs.
[[nodiscard]] std::vector<StyledLine> compose_screen(const ScreenInputs& in, std::size_t width,
                                                     std::size_t height);

/// The header's right end: the state word and the progress or the count
/// ("RUNNING  t 6.42 of 12 s simulated, 3.7 s wall  53%  ~1.7 s left", "FINISHED  12 s
/// simulated in 2.1 s wall (5.7x faster than real time)");
/// `compact` keeps the state word, the percentage and the count only.
[[nodiscard]] std::string header_state(const ScreenInputs& in, bool compact);

/// The rows of the engine log overlay that fit `rows` lines, kept around
/// the list cursor, the cursor's line marked.
[[nodiscard]] std::vector<std::string> log_rows(const TuiModel& m, std::size_t rows);

/// The styled lines as an FTXUI element with the colours of the design tokens.
[[nodiscard]] ftxui::Element to_element(const std::vector<StyledLine>& lines);

}  // namespace dommel::ui
