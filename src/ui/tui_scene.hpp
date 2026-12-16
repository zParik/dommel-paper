#pragma once
// What the terminal view shows from a run's live feed, frame by frame: the
// scores read from the feed's triple buffer, the verdicts, the hero plot's
// group (the signal the binding requirement scores), the second and third
// panes' presets or chosen signals, the facts of a case without a
// specification, and the screen inputs. No terminal and no thread: the session
// calls update() on its tick and compose_screen() on the result, and tests do
// the same with a fixture feed.
#include "dommel/cyber/params.hpp"
#include "dommel/live_feed.hpp"

#include "ui/diagram.hpp"
#include "ui/fleet.hpp"
#include "ui/live_plots.hpp"
#include "ui/protection.hpp"
#include "ui/svg.hpp"
#include "ui/tui_model.hpp"
#include "ui/tui_view.hpp"
#include "ui/verdict.hpp"

#include <cstddef>
#include <filesystem>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace dommel::ui {

/// The run's clock, as the session measures it.
struct RunClock {
  double t_s = 0.0;  ///< simulation time reached
  double t_end_s = 0.0;
  double wall_s = 0.0;
  double eta_s = -1.0;
  bool preparing = false;  ///< prepare() has not returned yet
};

class TuiScene {
 public:
  /// Drops the previous run's groups and reads `feed` from now on (null:
  /// no run yet).
  void attach(LiveFeed* feed);
  /// Reads the newest scores and the rows published since the last call,
  /// and rebuilds the groups when the layout appeared, the window or the
  /// binding requirement changed. Allocates only on those rebuilds.
  void update(TuiModel& m);
  [[nodiscard]] ScreenInputs inputs(const TuiModel& m, std::size_t width, std::size_t height,
                                    const RunClock& clock) const;
  /// The run's layout, or before a run publishes one the selected case's
  /// preview (its specifications, bands, events and end time).
  [[nodiscard]] const LiveLayout* layout() const {
    const LiveLayout* run = feed_ == nullptr ? nullptr : feed_->layout();
    return run != nullptr ? run : (preview_ ? &*preview_ : nullptr);
  }
  /// The hero plot's group (null before a run has rows to show).
  [[nodiscard]] const Group* hero() const {
    return hero_ ? &*hero_ : nullptr;
  }
  [[nodiscard]] const std::vector<Group>& lower() const {
    return lower_;
  }
  /// Why the selected case has no preview (it did not read), else empty.
  /// The selected case's inverters and own [[perturbation]] records (read
  /// with its preview).
  [[nodiscard]] const std::vector<InverterInfo>& inverters() const {
    return inverters_;
  }
  [[nodiscard]] const std::vector<cyber::Params>& case_attacks() const {
    return case_attacks_;
  }
  /// The fleet table at the latest published row, every inverter (unsorted).
  [[nodiscard]] std::vector<FleetRow> fleet_rows(bool emt) const;
  /// The fleet overlay's rows: the summary, the header, and the rows of
  /// the sorted, filtered table that fit `rows` lines around the cursor.
  [[nodiscard]] std::vector<std::string> fleet_lines(const TuiModel& m, std::size_t width,
                                                     std::size_t rows) const;
  /// The fleet table as TSV with a header row (sorted and filtered as shown).
  [[nodiscard]] std::string fleet_tsv(const TuiModel& m) const;
  /// The relays' outcome, worst first (empty before a run publishes it).
  [[nodiscard]] const std::vector<ProtectionDevice>& protection() const {
    return protection_;
  }
  /// The protection overlay's rows that fit `rows` lines.
  [[nodiscard]] std::vector<std::string> protection_rows(const TuiModel& m, std::size_t rows) const;
  /// The hero plot's series in the visible window as CSV, at most `cap`
  /// bytes of rows, and the rows the window holds in all.
  [[nodiscard]] WindowCsv hero_csv(const TuiModel& m, std::size_t cap) const;
  /// The hero plot in the visible window as an SVG element (`g`), with the
  /// baseline line of an attacked run; nothing before a run has rows.
  [[nodiscard]] std::optional<std::string> hero_svg(const TuiModel& m, Theme theme) const;
  /// The run directory's tables `w` writes beside run.csv: every formula
  /// (smallest margin first, unscored last) with its specification's
  /// verdict, and the case's events and attack windows.
  [[nodiscard]] std::string requirements_tsv() const;
  [[nodiscard]] std::string events_tsv() const;
  /// Where network layouts are cached (<out>/layout).
  void set_layout_dir(std::filesystem::path dir) {
    layout_dir_ = std::move(dir);
  }
  /// The Network screen (`n`): its title and `rows` lines of `width`
  /// columns, coloured by vt at the view's time when the run recorded it.
  [[nodiscard]] std::string network_title(const TuiModel& m) const;
  [[nodiscard]] std::vector<StyledLine> network_lines(const TuiModel& m, std::size_t width,
                                                      std::size_t rows) const;
  /// The inverter under the fleet cursor (sorted and filtered as shown).
  [[nodiscard]] std::optional<std::size_t> fleet_pick(const TuiModel& m) const;
  /// The baseline run's feed for an attacked run (null otherwise): its
  /// scores are shown beside the attacked run's.
  void attach_baseline(LiveFeed* feed) {
    baseline_ = feed;
  }
  [[nodiscard]] const std::string& preview_error() const {
    return preview_error_;
  }
  [[nodiscard]] const std::vector<SpecVerdict>& verdicts() const {
    return verdicts_;
  }
  /// The recorded columns in the signal picker's order (by kind, then
  /// element), with their unit.
  [[nodiscard]] std::vector<std::pair<std::string, std::string>> signal_list() const;
  /// The window `z` steps to: the full run, the event window or the
  /// binding window (spec rule P7).
  [[nodiscard]] std::optional<std::pair<double, double>> zoom_window(int step) const;
  [[nodiscard]] double t_end_s() const;

 private:
  void rebuild(const TuiModel& m);
  [[nodiscard]] std::size_t hero_spec() const;
  void build_hero(const LiveLayout& l, const TuiModel& m);
  [[nodiscard]] std::size_t binding_group(const LiveLayout& l, std::span<const Group> traced) const;
  /// The binding specification and the side of the signal its worst
  /// formula reads: the hero is rebuilt when either changes.
  [[nodiscard]] std::pair<std::size_t, LiveTraceRule> hero_key(const LiveLayout& l) const;
  void build_lower(const LiveLayout& l, const TuiModel& m);
  [[nodiscard]] PaneContext context(const TuiModel& m, std::optional<double> now_s) const;
  [[nodiscard]] PaneContext hero_context(const TuiModel& m, std::optional<double> now_s) const;
  [[nodiscard]] std::vector<std::string> verdict_rows() const;

  void load_preview(const TuiModel& m);
  void build_network_layout();
  [[nodiscard]] PlotSpec empty_hero(const TuiModel& m, std::size_t width) const;
  void build_ghost();
  void add_ghost(PlotSpec& p, std::size_t columns) const;
  [[nodiscard]] std::string vterm_spark(const std::string& name, std::size_t cells) const;

  LiveFeed* feed_ = nullptr;
  std::optional<LiveLayout> preview_;
  double f_nominal_hz_ = 0.0;  ///< the selected case's network frequency (its preview)
  std::vector<ProtectionDevice> protection_;
  std::optional<Group> ghost_;  ///< the baseline's group of the hero's quantity
  std::vector<InverterInfo> inverters_;
  std::vector<cyber::Params> case_attacks_;
  LiveFeed* baseline_ = nullptr;
  std::vector<LiveFormulaScore> baseline_scores_;
  std::vector<SpecVerdict> baseline_verdicts_;
  std::filesystem::path preview_path_;
  std::string preview_error_;
  std::optional<Network> network_;        ///< the selected case's network (its preview)
  DiagramMarks network_marks_;            ///< its faults, trips, openings and attacks
  std::optional<Layout> network_layout_;  ///< built when the Network screen first opens
  std::string network_note_;              ///< why there is no layout, or where it came from
  std::filesystem::path layout_dir_ = "dommel-out/layout";
  bool built_ = false;
  LiveScores scores_;
  std::vector<SpecVerdict> verdicts_;
  const LiveLayout* judged_ = nullptr;  ///< the layout verdicts_ belongs to (update())
  std::vector<Group> columns_;          ///< every recorded column, grouped by kind
  std::optional<Group> hero_;
  std::vector<Group> lower_;  ///< second (and third) pane
  std::size_t hero_spec_ = SpecVerdict::kNone;
  std::pair<std::size_t, LiveTraceRule> hero_key_{SpecVerdict::kNone, LiveTraceRule::Other};
  bool hero_traced_ = false;  ///< the hero reads the monitor's trace
  std::pair<double, double> window_{0.0, 1.0};
  int preset_ = 0;
  std::vector<std::string> chosen_;
  /// Each case file's counts, read once (bounded by kMaxCases files).
  mutable std::map<std::filesystem::path, CaseFacts> facts_;
  [[nodiscard]] const CaseFacts& facts_of(const std::filesystem::path& p) const;
};

}  // namespace dommel::ui
