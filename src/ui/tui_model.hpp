#pragma once
// The full-screen view's own state:
// the case list and its filter, the run options, the run state, the open
// overlay, the second pane's preset, the time window and cursor, the log.
// Pure: no terminal, no thread, no engine; tested without a screen.
#include "ui/ring.hpp"
#include "ui/run_state.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// Lines the engine log overlay keeps: a 39-bus run with relays prints
/// about 400 summary lines, a 240-bus one about 2000.
inline constexpr std::size_t kLogLines = 4000;
/// Plain sentences the notes pane keeps (the newest are shown).
inline constexpr std::size_t kNoteLines = 200;
inline constexpr std::size_t kMaxCases = 512;   ///< Case files listed from `cases/`.
inline constexpr std::size_t kMinColumns = 80;  ///< Smaller screens show a message instead.
inline constexpr std::size_t kMinRows = 24;
inline constexpr std::size_t kMaxFilter = 40;  ///< Characters of a picker's filter.
inline constexpr int kPresets = 5;             ///< Preset keys `1` to `5`.

/// The Network screen's largest zoom: a sixteenth of the layout's width and
/// height on screen.
inline constexpr double kMaxNetworkZoom = 16.0;

enum class Overlay : std::uint8_t {
  None,
  Cases,
  Signals,
  Help,
  Verdicts,
  Log,
  Attacks,
  Fleet,
  Protection,
  Network
};

/// One line of the case picker: a folder header, or a case under it.
struct CaseRow {
  std::string text;            ///< Folder name, or the file name without `.toml`.
  bool header = false;         ///< A folder header: not selectable.
  std::size_t case_index = 0;  ///< Index into cases() (cases only).
};

/// What a case file holds, for the picker (read from its TOML, not run).
struct CaseFacts {
  std::size_t events = 0;
  std::size_t specifications = 0;
  std::size_t probes = 0;
  std::size_t perturbations = 0;
  std::optional<double> t_end_s;  ///< [simulation] t_end, when the file states it
};

class TuiModel {
 public:
  explicit TuiModel(std::vector<std::filesystem::path> cases);

  [[nodiscard]] const std::vector<std::filesystem::path>& cases() const {
    return cases_;
  }
  [[nodiscard]] std::size_t selected_case() const {
    return selected_case_;
  }
  /// Selects `index` (the picker's enter; refuses an index out of range).
  void select_case(std::size_t index);
  /// The picker's rows: folder headers and the cases matching the filter.
  [[nodiscard]] std::vector<CaseRow> case_rows() const;
  /// The picker's cursor (a case row; moved by up and down over cases).
  [[nodiscard]] std::size_t picker_cursor() const {
    return picker_cursor_;
  }
  void move_picker(int delta);
  [[nodiscard]] const std::string& filter() const {
    return filter_;
  }
  /// Appends a printable character to the open picker's filter, or deletes
  /// the last one for '\b'. Characters past kMaxFilter are ignored.
  void type_filter(char c);
  void clear_filter();

  // Run options, changed in the case picker (f, b, d).
  [[nodiscard]] bool rms() const {
    return rms_;
  }
  void toggle_fidelity() {
    rms_ = !rms_;
  }
  [[nodiscard]] std::string_view backend() const;
  void cycle_backend();
  [[nodiscard]] bool cda() const {
    return cda_;
  }
  void toggle_cda() {
    cda_ = !cda_;
  }
  /// `dommel run` arguments for the selected case and the options; empty
  /// with no case. The run keeps its result in memory: no --out.
  [[nodiscard]] std::vector<std::string> run_arguments() const;

  [[nodiscard]] RunState state() const {
    return state_;
  }
  void begin_run();
  /// Ends the run in `state` (Finished, Cancelled or Failed); `err_text` is
  /// the run's stderr, whose first `dommel: error: ` line becomes error().
  void end_run(RunState state, std::string_view err_text, double t_s);
  [[nodiscard]] const std::string& error() const {
    return error_;
  }
  /// The simulation time the run ended at (cancelled or failed).
  [[nodiscard]] double end_t_s() const {
    return end_t_s_;
  }

  [[nodiscard]] Overlay overlay() const {
    return overlay_;
  }
  /// Opens `o` (or closes it when it is open); a new overlay clears the
  /// filter.
  void toggle_overlay(Overlay o);

  [[nodiscard]] int preset() const {
    return preset_;
  }
  void set_preset(int preset);

  /// The time window of the plots: the full run unless zoomed.
  [[nodiscard]] std::optional<std::pair<double, double>> window() const {
    return window_;
  }
  void set_window(std::optional<std::pair<double, double>> w) {
    window_ = w;
  }
  /// `z` cycles full run, event window, binding window (the view resolves
  /// the last two; this counts the presses).
  [[nodiscard]] int zoom_step() const {
    return zoom_step_;
  }
  void next_zoom() {
    zoom_step_ = (zoom_step_ + 1) % 3;
  }
  void reset_zoom() {
    zoom_step_ = 0;
    window_.reset();
  }

  [[nodiscard]] std::optional<double> cursor_s() const {
    return cursor_s_;
  }
  void set_cursor(std::optional<double> t_s) {
    cursor_s_ = t_s;
  }

  void push_log(std::string line);
  [[nodiscard]] const Ring<std::string>& log() const {
    return log_;
  }
  /// Plain sentences for the panels (engine_notes.hpp), newest last.
  [[nodiscard]] const Ring<std::string>& notes() const {
    return notes_;
  }
  /// Whether the failure box is up: from a failed run's end until Esc.
  [[nodiscard]] bool failure_open() const {
    return failure_open_;
  }
  void close_failure() {
    failure_open_ = false;
  }
  /// Whether the view takes the mouse (key `m`); off, the terminal's own
  /// drag-select works.
  [[nodiscard]] bool mouse_on() const {
    return mouse_on_;
  }
  void toggle_mouse() {
    mouse_on_ = !mouse_on_;
  }
  /// The protection panel's expanded relays (Enter toggles one).
  [[nodiscard]] const std::set<std::string>& expanded() const {
    return expanded_;
  }
  void toggle_expanded(const std::string& device) {
    if (!expanded_.erase(device)) {
      expanded_.insert(device);
    }
  }
  [[nodiscard]] const std::string& status() const {
    return status_;
  }
  void set_status(std::string s) {
    status_ = std::move(s);
  }

  /// Signal picker: the recorded columns chosen for the second pane.
  [[nodiscard]] const std::vector<std::string>& chosen() const {
    return chosen_;
  }
  void toggle_chosen(const std::string& column);
  void clear_chosen() {
    chosen_.clear();
  }
  [[nodiscard]] std::size_t signal_cursor() const {
    return signal_cursor_;
  }
  void move_signal_cursor(int delta, std::size_t count);

  /// The fleet table's and the attack list's cursor (one at a time is open).
  [[nodiscard]] std::size_t list_cursor() const {
    return list_cursor_;
  }
  void move_list_cursor(int delta, std::size_t count);
  /// The fleet table's sort column (0: worst first; `<` and `>` move it).
  [[nodiscard]] int fleet_sort() const {
    return fleet_sort_;
  }
  void next_fleet_sort(int delta, int count) {
    fleet_sort_ = ((fleet_sort_ + delta) % count + count) % count;
  }
  /// The Network screen's view (`n`): zoom (1 shows the whole network,
  /// at most kMaxNetworkZoom), centre in layout fractions, and the time the
  /// buses are coloured at (nothing: the end of the run).
  struct NetworkView {
    double zoom = 1.0;
    double cx = 0.5;
    double cy = 0.5;
    std::optional<double> t_s;
  };
  [[nodiscard]] const NetworkView& network_view() const {
    return network_view_;
  }
  /// Pans by `dx`, `dy` tenths of the visible width and height.
  void pan_network(int dx, int dy);
  /// Multiplies the zoom by `factor`, clamped to [1, kMaxNetworkZoom].
  void zoom_network(double factor);
  /// Moves the time slider by `delta_s`, clamped to [0, t_end_s].
  void slide_network_time(double delta_s, double t_end_s);
  void reset_network_view() {
    network_view_ = {};
  }
  /// `/` in the fleet table: typed characters go to the filter until enter.
  [[nodiscard]] bool filtering() const {
    return filtering_;
  }
  void set_filtering(bool on) {
    filtering_ = on;
  }

 private:
  [[nodiscard]] bool matches(std::size_t case_index) const;

  std::vector<std::filesystem::path> cases_;
  std::size_t selected_case_ = 0;
  std::size_t picker_cursor_ = 0;
  std::string filter_;
  bool rms_ = false;
  std::size_t backend_ = 0;
  bool cda_ = true;
  RunState state_ = RunState::Idle;
  std::string error_;
  double end_t_s_ = 0.0;
  Overlay overlay_ = Overlay::None;
  int preset_ = 3;
  std::optional<std::pair<double, double>> window_;
  int zoom_step_ = 0;
  std::optional<double> cursor_s_;
  Ring<std::string> log_{kLogLines};
  Ring<std::string> notes_{kNoteLines};
  bool failure_open_ = false;
  bool mouse_on_ = true;
  std::set<std::string> expanded_;
  std::string status_;
  std::vector<std::string> chosen_;
  std::size_t signal_cursor_ = 0;
  std::size_t list_cursor_ = 0;
  int fleet_sort_ = 0;
  NetworkView network_view_;
  bool filtering_ = false;
};

/// Whether `path` is a case `dommel run` takes: a TOML file under 16 MiB
/// with a `[simulation]` table.
[[nodiscard]] bool is_runnable_case(const std::filesystem::path& path);

/// The runnable `.toml` files under `root` (is_runnable_case), sorted, at most
/// kMaxCases; `truncated` is set when more existed.
[[nodiscard]] std::vector<std::filesystem::path> list_cases(const std::filesystem::path& root,
                                                            bool& truncated);

/// The counts the picker shows for a case file (Error-free: a file that does
/// not parse gives zeros, and is_runnable_case left it out already).
[[nodiscard]] CaseFacts read_case_facts(const std::filesystem::path& path);

/// The directory `w` writes into: `<out>/<case stem>/`, `out` being --out
/// or `dommel-out` under the current directory.
[[nodiscard]] std::filesystem::path run_output_dir(const std::filesystem::path& out,
                                                   const std::filesystem::path& case_path);

}  // namespace dommel::ui
