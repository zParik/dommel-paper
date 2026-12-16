#include "ui/tui.hpp"

#include "dommel/cli.hpp"
#include "dommel/live_feed.hpp"

#include "ui/attacks.hpp"
#include "ui/batch.hpp"
#include "ui/batch_job.hpp"
#include "ui/batch_run.hpp"
#include "ui/clipboard.hpp"
#include "ui/convert.hpp"
#include "ui/csv_scan.hpp"
#include "ui/figure.hpp"
#include "ui/fleet.hpp"
#include "ui/live.hpp"
#include "ui/report_cmd.hpp"
#include "ui/style.hpp"
#include "ui/tui_model.hpp"
#include "ui/tui_scene.hpp"
#include "ui/tui_view.hpp"
#include <ftxui/component/component.hpp>
#include <ftxui/component/event.hpp>
#include <ftxui/component/mouse.hpp>
#include <ftxui/component/screen_interactive.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <mutex>
#include <optional>
#include <sstream>
#include <string>
#include <system_error>
#include <thread>
#include <utility>
#include <vector>

namespace dommel::ui {

namespace {

using Clock = std::chrono::steady_clock;

constexpr auto kTick = std::chrono::milliseconds(50);  // 20 Hz redraw while a run is live.
constexpr double kPanFraction = 0.1;      // `<-`/`->` move the window by a tenth of its span
constexpr double kZoomFactor = 0.5;       // `+` halves the span, `-` doubles it
constexpr double kCursorFraction = 0.01;  // `<-`/`->` move the cursor by 1 % of the span
constexpr auto kFlash = std::chrono::seconds(2);  // a copy's footer report stays this long

/// What the worker hands to the UI thread when the run ends.
struct Outcome {
  std::mutex mutex;
  bool ready = false;
  int status = 0;
  std::string log_text;
};

/// One run of `args` publishing into `feed`; its stderr goes to `err`.
int run_one(const std::vector<std::string>& args, Progress& progress, LiveFeed& feed,
            const cli::ObservedExtras* extras, std::ostream& err) {
  std::ostringstream out;
  try {
    const std::vector<std::string_view> views(args.begin(), args.end());
    return cli::run_observed(views, out, err, progress, &feed, extras);
  } catch (const std::exception& e) {
    err << "dommel: error: " << e.what() << '\n';
    return 1;
  }
}

/// The worker body: the run, publishing into `feed`; with `baseline`, the
/// case as written runs first into it (spec B, attacked against baseline).
/// Never throws.
void work(std::vector<std::string> args, Progress& progress, LiveFeed& feed, LiveFeed* baseline,
          const cli::ObservedExtras& extras, Outcome& outcome, std::atomic<bool>& done_flag,
          const std::function<void()>& wake) {
  std::ostringstream err;
  int status = 0;
  if (baseline != nullptr) {
    err << "baseline: the case as written\n";
    cli::ObservedExtras probes_only;
    probes_only.probes = extras.probes;
    status = run_one(args, progress, *baseline, &probes_only, err);
    if (status == 0 && !progress.cancel.load()) {
      err << "attacked: the case with the view's attack records\n";
      progress.steps_done.store(0);
      progress.phase.store(Phase::Preparing);
    }
  }
  if (status == 0 && !progress.cancel.load()) {
    status = run_one(args, progress, feed, &extras, err);
  }
  {
    const std::scoped_lock lock(outcome.mutex);
    outcome.status = status;
    outcome.log_text = err.str();
    outcome.ready = true;
  }
  done_flag.store(true);
  wake();
}

/// The UI's side of one session: owns the model, the scene, the worker and
/// the ticker.
class Session {
 public:
  Session(TuiModel model, ftxui::ScreenInteractive& screen, std::filesystem::path out_dir,
          std::optional<std::filesystem::path> attacks_file)
      : model_(std::move(model)),
        screen_(screen),
        out_dir_(std::move(out_dir)),
        attacks_file_(std::move(attacks_file)) {
    scene_.set_layout_dir(out_dir_ / "layout");
    ticker_ = std::thread([this] {
      while (!quit_.load()) {
        std::this_thread::sleep_for(kTick);
        if (running_.load() || flash_pending_.load()) {
          screen_.PostEvent(ftxui::Event::Custom);
        }
      }
    });
  }
  Session(const Session&) = delete;
  Session& operator=(const Session&) = delete;
  Session(Session&&) = delete;
  Session& operator=(Session&&) = delete;
  ~Session() {
    quit_.store(true);
    cancel_and_join();
    if (ticker_.joinable()) {
      ticker_.join();
    }
  }

  [[nodiscard]] ftxui::Element render(int columns, int rows) {
    poll();
    if (flash_pending_.load() && Clock::now() >= flash_until_) {
      flash_pending_.store(false);
      if (model_.status() == flash_text_) {
        model_.set_status("");
      }
    }
    width_ = static_cast<std::size_t>(std::max(columns, 0));
    height_ = static_cast<std::size_t>(std::max(rows, 0));
    if (batch_open_) {
      return to_element(batch_lines());
    }
    // A case named on the command line runs once the screen is up (a task
    // posted before the loop starts is not run by every FTXUI version).
    if (std::exchange(autorun_, false)) {
      start_run();
      scene_.update(model_);
    }
    ScreenInputs in = scene_.inputs(model_, width_, height_, clock());
    if (model_.overlay() == Overlay::Attacks) {
      attack_overlay(in);
    }
    return to_element(compose_screen(in, width_, height_));
  }

  void run_on_first_frame() {
    autorun_ = true;
  }

  bool on_event(const ftxui::Event& e) {
    if (e == ftxui::Event::Custom) {
      return true;
    }
    if (e == ftxui::Event::CtrlC) {
      on_ctrl_c();
      return true;
    }
    if (batch_open_) {
      return on_batch_key(e);
    }
    if (e.is_mouse()) {
      return on_mouse(e);
    }
    if (model_.overlay() == Overlay::Cases) {
      return on_picker_key(e);
    }
    if (model_.overlay() == Overlay::Signals) {
      return on_signal_key(e);
    }
    if (model_.overlay() == Overlay::Attacks) {
      return form_ ? on_form_key(e) : on_attack_key(e);
    }
    if (model_.overlay() == Overlay::Fleet) {
      return on_fleet_key(e);
    }
    if (model_.overlay() == Overlay::Network) {
      return on_network_key(e);
    }
    if (model_.overlay() == Overlay::Verdicts || model_.overlay() == Overlay::Log ||
        model_.overlay() == Overlay::Protection) {
      return on_list_key(e);
    }
    return on_key(e);
  }

  /// Turns the terminal's mouse reporting on or off (key `m`). FTXUI keeps
  /// the option for its next install (after Ctrl+Z); the modes are written
  /// now so the change is immediate.
  void toggle_mouse() {
    model_.toggle_mouse();
    screen_.TrackMouse(model_.mouse_on());
    std::cout << mouse_modes(model_.mouse_on()) << std::flush;
  }

 private:
  [[nodiscard]] RunClock clock() const {
    RunClock c;
    const std::size_t total = progress_.steps_total.load();
    const std::size_t done = progress_.steps_done.load();
    c.t_end_s = progress_.t_end_s.load();
    c.t_s = total == 0 ? 0.0 : c.t_end_s * static_cast<double>(done) / static_cast<double>(total);
    c.wall_s =
        std::chrono::duration<double>((running_.load() ? Clock::now() : ended_) - started_).count();
    c.preparing = running_.load() && progress_.phase.load() == Phase::Preparing;
    if (running_.load() && done > 0 && done < total) {
      c.eta_s = c.wall_s * static_cast<double>(total - done) / static_cast<double>(done);
    }
    return c;
  }

  bool on_key(const ftxui::Event& e) {
    if (e == ftxui::Event::Character('q')) {
      cancel_and_join();
      screen_.ExitLoopClosure()();
      return true;
    }
    if (e == ftxui::Event::Escape) {
      if (model_.failure_open()) {
        model_.close_failure();
      } else {
        model_.toggle_overlay(Overlay::None);
      }
      return true;
    }
    if (e.is_character() && e.character().size() == 1) {
      return on_char(e.character().front());
    }
    if (e == ftxui::Event::ArrowLeft || e == ftxui::Event::ArrowRight) {
      move_window_or_cursor(e == ftxui::Event::ArrowLeft ? -1.0 : 1.0);
      return true;
    }
    return false;
  }

  bool on_char(char c) {
    switch (c) {
      case 'r':
        start_run();
        return true;
      case 'c':
        progress_.cancel.store(true);
        return true;
      case 'o':
        model_.toggle_overlay(Overlay::Cases);
        return true;
      case 's':
        model_.toggle_overlay(Overlay::Signals);
        return true;
      case 'v':
        model_.toggle_overlay(Overlay::Verdicts);
        return true;
      case 'l':
        model_.toggle_overlay(Overlay::Log);
        return true;
      case 'a':
        sync_case_attacks();
        model_.toggle_overlay(Overlay::Attacks);
        return true;
      case 'i':
        model_.toggle_overlay(Overlay::Fleet);
        return true;
      case 'p':
        model_.toggle_overlay(Overlay::Protection);
        return true;
      case 'y':
      case 'Y':
        copy(c == 'Y' ? pane_text() : focused_text());
        return true;
      case 'm':
        toggle_mouse();
        return true;
      case 'b':
        if (model_.state() != RunState::Running) {
          batch_open_ = true;
          batch_filter_.clear();
          batch_cursor_ = 0;
        }
        return true;
      case '?':
        model_.toggle_overlay(Overlay::Help);
        return true;
      case 'z':
        model_.next_zoom();
        model_.set_window(scene_.zoom_window(model_.zoom_step()));
        return true;
      case 't':
        toggle_cursor();
        return true;
      case 'n':
        model_.toggle_overlay(Overlay::Network);
        return true;
      case 'w':
        write_run();
        return true;
      case 'g':
        save_plot();
        return true;
      case '+':
      case '-':
        zoom(c == '+' ? kZoomFactor : 1.0 / kZoomFactor);
        return true;
      default:
        break;
    }
    if (c >= '1' && c < '1' + kPresets) {
      model_.clear_chosen();
      model_.set_preset(c - '0');
      return true;
    }
    return false;
  }

  bool on_picker_key(const ftxui::Event& e) {
    if (e == ftxui::Event::Escape) {
      model_.toggle_overlay(Overlay::None);
    } else if (e == ftxui::Event::ArrowDown) {
      model_.move_picker(1);
    } else if (e == ftxui::Event::ArrowUp) {
      model_.move_picker(-1);
    } else if (e == ftxui::Event::Return) {
      model_.select_case(model_.picker_cursor());
      model_.toggle_overlay(Overlay::None);
      start_run();
    } else if (e == ftxui::Event::Backspace) {
      model_.type_filter('\b');
    } else if (e == ftxui::Event::Tab) {
      model_.toggle_fidelity();
    } else if (e == ftxui::Event::F2) {
      model_.cycle_backend();
    } else if (e == ftxui::Event::F3) {
      model_.toggle_cda();
    } else if (e.is_character() && e.character().size() == 1) {
      model_.type_filter(e.character().front());
    } else {
      return false;
    }
    return true;
  }

  bool on_signal_key(const ftxui::Event& e) {
    const std::vector<std::pair<std::string, std::string>> list = scene_.signal_list();
    if (e == ftxui::Event::Escape || e == ftxui::Event::Return) {
      model_.toggle_overlay(Overlay::None);
    } else if (e == ftxui::Event::ArrowDown) {
      model_.move_signal_cursor(1, list.size());
    } else if (e == ftxui::Event::ArrowUp) {
      model_.move_signal_cursor(-1, list.size());
    } else if (e == ftxui::Event::Character(' ') && model_.signal_cursor() < list.size()) {
      model_.toggle_chosen(list[model_.signal_cursor()].first);
    } else {
      return false;
    }
    return true;
  }

  bool on_mouse(ftxui::Event e) {
    const ftxui::Mouse& m = e.mouse();
    if (m.button == ftxui::Mouse::WheelUp || m.button == ftxui::Mouse::WheelDown) {
      zoom(m.button == ftxui::Mouse::WheelUp ? kZoomFactor : 1.0 / kZoomFactor);
      return true;
    }
    return false;
  }

  [[nodiscard]] std::pair<double, double> window() const {
    const double t_end = std::max(scene_.t_end_s(), progress_.t_end_s.load());
    return model_.window().value_or(std::pair{0.0, t_end > 0.0 ? t_end : 1.0});
  }

  void zoom(double factor) {
    const auto [lo, hi] = window();
    const double t_end = std::max(scene_.t_end_s(), hi);
    const double centre = model_.cursor_s().value_or(0.5 * (lo + hi));
    const double half = 0.5 * (hi - lo) * factor;
    const double a = std::max(0.0, centre - half);
    const double b = std::min(t_end, centre + half);
    if (b > a) {
      model_.set_window(std::pair{a, b});
    }
  }

  void move_window_or_cursor(double sign) {
    const auto [lo, hi] = window();
    if (model_.cursor_s()) {
      model_.set_cursor(
          std::clamp(*model_.cursor_s() + (sign * kCursorFraction * (hi - lo)), lo, hi));
      return;
    }
    const double t_end = std::max(scene_.t_end_s(), hi);
    const double shift = std::clamp(sign * kPanFraction * (hi - lo), -lo, t_end - hi);
    model_.set_window(std::pair{lo + shift, hi + shift});
  }

  void toggle_cursor() {
    if (model_.cursor_s()) {
      model_.set_cursor(std::nullopt);
      return;
    }
    const auto [lo, hi] = window();
    model_.set_cursor(0.5 * (lo + hi));
  }

  void write_run() {
    if (model_.state() == RunState::Running || model_.state() == RunState::Idle || !feed_) {
      model_.set_status("w: no finished run to write");
      return;
    }
    const std::filesystem::path dir =
        run_output_dir(out_dir_, model_.cases().at(model_.selected_case()));
    try {
      feed_->write_run(dir);
      write_report_inputs(dir);
      const std::string html = build_report(dir, out_dir_ / "layout");
      write_text_file(dir / "report.html", html);
      model_.set_status("wrote run.csv, manifest.json, the tables and report.html to " +
                        dir.string());
    } catch (const std::exception& ex) {
      model_.set_status(std::string("w failed: ") + ex.what());
    }
  }

  /// The tables the report reads, beside run.csv, and the binding plot.
  void write_report_inputs(const std::filesystem::path& dir) const {
    write_text_file(dir / "requirements.tsv", scene_.requirements_tsv());
    write_text_file(dir / "protection.tsv", protection_tsv(scene_.protection()));
    write_text_file(dir / "fleet.tsv", scene_.fleet_tsv(model_));
    write_text_file(dir / "events.tsv", scene_.events_tsv());
    std::error_code ec;
    std::filesystem::remove(dir / "binding.svg", ec);
    if (const std::optional<std::string> svg = scene_.hero_svg(model_, Theme::Light)) {
      write_text_file(dir / "binding.svg", svg_file(*svg));
    }
  }

  static void write_text_file(const std::filesystem::path& path, std::string_view text) {
    std::ofstream f(path, std::ios::binary);
    f << text;
    if (!f) {
      throw std::runtime_error("failed writing " + path.string());
    }
  }

  /// `g`: the hero plot as SVG under <out>/<case>/plots/, named by its
  /// probe kind and window, in the light print palette.
  void save_plot() {
    const Group* hero = scene_.hero();
    const std::optional<std::string> svg = scene_.hero_svg(model_, Theme::Light);
    if (hero == nullptr || !svg) {
      model_.set_status("g: no plot to save yet");
      return;
    }
    const std::filesystem::path dir =
        run_output_dir(out_dir_, model_.cases().at(model_.selected_case())) / "plots";
    const std::filesystem::path file = dir / figure_file_name(hero->kind, model_.window());
    try {
      std::filesystem::create_directories(dir);
      std::string note;
      write_figure(svg_file(*svg), file, FigureFormat::Svg, note);
      model_.set_status("wrote " + file.string());
    } catch (const std::exception& ex) {
      model_.set_status(std::string("g failed: ") + ex.what());
    }
  }

  void start_run() {
    if (model_.state() == RunState::Running || model_.cases().empty()) {
      return;
    }
    cancel_and_join();
    std::vector<std::string> args = model_.run_arguments();
    model_.begin_run();
    model_.push_log("$ dommel run " + model_.cases().at(model_.selected_case()).string());
    progress_.cancel.store(false);
    progress_.steps_done.store(0);
    progress_.steps_total.store(0);
    progress_.phase.store(Phase::Preparing);
    {
      const std::scoped_lock lock(outcome_.mutex);
      outcome_.ready = false;
    }
    // The previous run's feed goes with the scene's view of it; a new feed
    // per run, since a feed's layout is published once.
    scene_.attach(nullptr);
    scene_.attach_baseline(nullptr);
    feed_ = std::make_unique<LiveFeed>();
    sync_case_attacks();
    extras_ = cli::ObservedExtras{};
    extras_.attacks = attacks_.added_on();
    extras_.attacks_off = attacks_.case_off();
    for (const InverterInfo& inv : scene_.inverters()) {
      for (std::string& probe : fleet_probes(inv, !model_.rms())) {
        extras_.probes.push_back(std::move(probe));
      }
    }
    baseline_feed_.reset();
    if (attacks_.changes_the_case()) {
      baseline_feed_ = std::make_unique<LiveFeed>();
    }
    scene_.attach(feed_.get());
    scene_.attach_baseline(baseline_feed_.get());
    done_.store(false);
    started_ = Clock::now();
    running_.store(true);
    worker_ = std::thread(work, std::move(args), std::ref(progress_), std::ref(*feed_),
                          baseline_feed_.get(), std::cref(extras_), std::ref(outcome_),
                          std::ref(done_), [this] { screen_.PostEvent(ftxui::Event::Custom); });
  }

  /// The attack list holds the selected case's own records (read with its
  /// preview), then --attacks' records the first time.
  void sync_case_attacks() {
    scene_.update(model_);
    const std::filesystem::path& p = model_.cases().empty()
                                         ? std::filesystem::path()
                                         : model_.cases().at(model_.selected_case());
    if (p == attacks_case_) {
      return;
    }
    attacks_case_ = p;
    attacks_.set_case_records(scene_.case_attacks());
    if (attacks_file_) {
      try {
        attacks_.load(*attacks_file_);
        model_.set_status("loaded " + attacks_file_->string());
      } catch (const std::exception& ex) {
        model_.set_status(std::string("--attacks: ") + ex.what());
      }
    }
  }

  [[nodiscard]] std::filesystem::path attacks_path() const {
    return run_output_dir(out_dir_, attacks_case_) / "attacks.toml";
  }

  void attack_overlay(ScreenInputs& in) const {
    if (form_) {
      in.overlay_title = "Attack record (tab/up/down move, enter adds, esc cancels)";
      for (std::size_t k = 0; k < kAttackFields; ++k) {
        in.overlay_rows.push_back(std::format("{} {:<18} {}{}", k == form_->field ? '>' : ' ',
                                              field_label(static_cast<AttackField>(k)),
                                              form_->text.at(k), k == form_->field ? "_" : ""));
      }
      if (!form_->error.empty()) {
        in.overlay_rows.emplace_back("");
        in.overlay_rows.push_back("refused: " + form_->error);
      }
      return;
    }
    in.overlay_title =
        "Attacks, simulation only (space on/off, n new, e edit, x remove, "
        "S save, L load, esc closes)";
    const std::vector<std::string> rows = attack_rows(attacks_);
    for (std::size_t k = 0; k < rows.size(); ++k) {
      in.overlay_rows.push_back((k == model_.list_cursor() ? "> " : "  ") + rows[k]);
    }
    if (rows.empty()) {
      in.overlay_rows.emplace_back("no records: n composes one, L loads " +
                                   attacks_path().string());
    }
    in.overlay_rows.emplace_back("");
    in.overlay_rows.push_back(attacks_.changes_the_case()
                                  ? "r runs the case as written (baseline), then with these"
                                  : "r runs the case as written");
  }

  bool on_attack_key(const ftxui::Event& e) {
    const std::size_t n = attacks_.entries().size();
    if (e == ftxui::Event::Escape) {
      model_.toggle_overlay(Overlay::None);
    } else if (e == ftxui::Event::ArrowDown || e == ftxui::Event::ArrowUp) {
      model_.move_list_cursor(e == ftxui::Event::ArrowDown ? 1 : -1, n);
    } else if (e.is_character()) {
      attack_char(e.character().front(), n);
    }
    return true;
  }

  void attack_char(char c, std::size_t n) {
    const std::size_t at = model_.list_cursor();
    try {
      if (c == ' ' && at < n) {
        attacks_.toggle(at);
      } else if (c == 'x' && at < n) {
        attacks_.remove(at);
        model_.move_list_cursor(0, attacks_.entries().size());
      } else if (c == 'n') {
        form_ = AttackForm{};
        form_->text.at(static_cast<std::size_t>(AttackField::Class)) = "bias";
      } else if (c == 'e' && at < n) {
        form_ = form_of(attacks_.entries().at(at).record);
        form_->editing = at;
      } else if (c == 'S') {
        attacks_.save(attacks_path());
        model_.set_status("saved " + attacks_path().string());
      } else if (c == 'L') {
        attacks_.load(attacks_path());
        model_.set_status("loaded " + attacks_path().string());
      } else if (c == 'r') {
        model_.toggle_overlay(Overlay::None);
        start_run();
      }
    } catch (const std::exception& ex) {
      model_.set_status(ex.what());
    }
  }

  bool on_form_key(const ftxui::Event& e) {
    AttackForm& f = *form_;
    std::string& text = f.text.at(f.field);
    if (e == ftxui::Event::Escape) {
      form_.reset();
    } else if (e == ftxui::Event::Tab || e == ftxui::Event::ArrowDown) {
      f.field = (f.field + 1) % kAttackFields;
    } else if (e == ftxui::Event::TabReverse || e == ftxui::Event::ArrowUp) {
      f.field = (f.field + kAttackFields - 1) % kAttackFields;
    } else if (e == ftxui::Event::Backspace) {
      if (!text.empty()) {
        text.pop_back();
      }
    } else if (e == ftxui::Event::Return) {
      commit_form();
    } else if (e.is_character() && text.size() < kMaxFieldChars) {
      text += e.character();
    }
    return true;
  }

  void commit_form() {
    AttackForm& f = *form_;
    std::optional<cyber::Params> p = record_of(f, f.error);
    if (!p) {
      return;
    }
    try {
      attacks_.put(std::move(*p), f.editing);
      form_.reset();
    } catch (const std::exception& ex) {
      f.error = ex.what();
    }
  }

  /// Ctrl+C: cancels a running run (or batch) as `c` does; quits when
  /// nothing runs. The terminal is restored by the loop's exit either way.
  void on_ctrl_c() {
    if (running_.load()) {
      progress_.cancel.store(true);
      model_.set_status("cancelling at the next chunk end; Ctrl+C again when stopped quits");
      return;
    }
    if (batch_ && !batch_->state().done.load()) {
      batch_->state().request_stop();
      return;
    }
    cancel_and_join();
    screen_.ExitLoopClosure()();
  }

  /// The Network screen: arrows pan, + and - zoom, [ and ] move the time
  /// the buses are coloured at by a hundredth of the run, 0 resets.
  bool on_network_key(const ftxui::Event& e) {
    constexpr double kZoomStep = 1.5;
    constexpr double kSlideSteps = 100.0;
    const LiveLayout* l = scene_.layout();
    const double t_end = l == nullptr ? 0.0 : l->t_end_s;
    if (e == ftxui::Event::ArrowLeft || e == ftxui::Event::ArrowRight) {
      model_.pan_network(e == ftxui::Event::ArrowLeft ? -1 : 1, 0);
    } else if (e == ftxui::Event::ArrowUp || e == ftxui::Event::ArrowDown) {
      model_.pan_network(0, e == ftxui::Event::ArrowUp ? -1 : 1);
    } else if (e == ftxui::Event::Character('+') || e == ftxui::Event::Character('-')) {
      model_.zoom_network(e == ftxui::Event::Character('+') ? kZoomStep : 1.0 / kZoomStep);
    } else if (e == ftxui::Event::Character('[') || e == ftxui::Event::Character(']')) {
      const double step = t_end / kSlideSteps;
      model_.slide_network_time(e == ftxui::Event::Character('[') ? -step : step, t_end);
    } else if (e == ftxui::Event::Character('0')) {
      model_.reset_network_view();
    } else {
      return on_key(e);
    }
    return true;
  }

  /// The verdicts, engine log and relays overlays: up/down move the
  /// cursor, y and Y copy, Enter expands a relay, Esc closes.
  bool on_list_key(const ftxui::Event& e) {
    const Overlay o = model_.overlay();
    const std::size_t n = o == Overlay::Log          ? model_.log().size()
                          : o == Overlay::Protection ? scene_.protection().size()
                                                     : verdict_rows().size();
    if (e == ftxui::Event::ArrowDown || e == ftxui::Event::ArrowUp) {
      model_.move_list_cursor(e == ftxui::Event::ArrowDown ? 1 : -1, n);
    } else if (e == ftxui::Event::PageDown || e == ftxui::Event::PageUp) {
      constexpr int kPage = 20;
      model_.move_list_cursor(e == ftxui::Event::PageDown ? kPage : -kPage, n);
    } else if (e == ftxui::Event::Return && o == Overlay::Protection && model_.list_cursor() < n) {
      model_.toggle_expanded(scene_.protection()[model_.list_cursor()].device);
    } else {
      return on_key(e);
    }
    return true;
  }

  [[nodiscard]] std::vector<std::string> verdict_rows() const {
    return scene_.inputs(model_, width_, height_, clock()).verdict_rows;
  }

  /// `y`: the focused item as text (empty: nothing to copy).
  [[nodiscard]] std::string focused_text() const {
    const std::size_t at = model_.list_cursor();
    switch (model_.overlay()) {
      case Overlay::Log:
        return at < model_.log().size() ? model_.log().at(at) : std::string();
      case Overlay::Protection:
        return at < scene_.protection().size() ? protection_sentence(scene_.protection()[at])
                                               : std::string();
      case Overlay::Fleet:
        return tsv_row(scene_.fleet_tsv(model_), at + 1);
      case Overlay::Verdicts: {
        const std::vector<std::string> rows = verdict_rows();
        return at < rows.size() ? rows[at] : std::string();
      }
      default:
        break;
    }
    if (model_.failure_open()) {
      return model_.error();
    }
    const ScreenInputs in = scene_.inputs(model_, width_, height_, clock());
    if (!in.plots.empty() && in.plots.front().cursor_t_s) {
      return cursor_readout(in.plots.front());
    }
    return in.verdict_rows.empty() ? in.protection_summary : in.verdict_rows.front();
  }

  /// `Y`: the whole focused pane as text.
  [[nodiscard]] std::string pane_text() const {
    switch (model_.overlay()) {
      case Overlay::Log: {
        std::string out;
        for (std::size_t i = 0; i < model_.log().size(); ++i) {
          out += model_.log().at(i) + '\n';
        }
        return out;
      }
      case Overlay::Protection:
        return protection_tsv(scene_.protection());
      case Overlay::Fleet:
        return scene_.fleet_tsv(model_);
      case Overlay::Verdicts: {
        std::string out;
        for (const std::string& r : verdict_rows()) {
          out += r + '\n';
        }
        return out;
      }
      default:
        return scene_.hero_csv(model_, kMaxCopyBytes).text;
    }
  }

  static std::string tsv_row(const std::string& tsv, std::size_t row) {
    std::istringstream in(tsv);
    std::string line;
    for (std::size_t i = 0; std::getline(in, line); ++i) {
      if (i == row) {
        return line;
      }
    }
    return {};
  }

  /// Sends `text` to the terminal's clipboard and reports it in the footer
  /// for kFlash.
  void copy(const std::string& text) {
    const char* term = std::getenv("TERM");  // NOLINT(concurrency-mt-unsafe): no thread sets it.
    if (!osc52_possible(term == nullptr ? "" : term, is_terminal(Stream::Out))) {
      flash("copy failed: terminal does not accept OSC 52");
      return;
    }
    if (text.empty()) {
      flash("nothing to copy here");
      return;
    }
    const Copy c = osc52(text);
    std::cout << c.sequence << std::flush;
    flash(copy_report(c));
  }

  void flash(std::string text) {
    flash_text_ = text;
    model_.set_status(std::move(text));
    flash_until_ = Clock::now() + kFlash;
    flash_pending_.store(true);
  }

  bool on_fleet_key(const ftxui::Event& e) {
    const std::size_t n = scene_.inverters().size();
    if (model_.filtering()) {
      if (e == ftxui::Event::Return || e == ftxui::Event::Escape) {
        model_.set_filtering(false);
      } else if (e == ftxui::Event::Backspace) {
        model_.type_filter('\b');
      } else if (e.is_character()) {
        model_.type_filter(e.character().front());
      }
      return true;
    }
    if (e == ftxui::Event::Escape) {
      model_.toggle_overlay(Overlay::None);
    } else if (e == ftxui::Event::ArrowDown || e == ftxui::Event::ArrowUp) {
      model_.move_list_cursor(e == ftxui::Event::ArrowDown ? 1 : -1, n);
    } else if (e == ftxui::Event::Return) {
      if (const std::optional<std::size_t> i = scene_.fleet_pick(model_)) {
        const InverterInfo& inv = scene_.inverters().at(*i);
        model_.toggle_overlay(Overlay::None);
        model_.clear_chosen();
        model_.toggle_chosen("vterm(" + inv.name + ")");
        model_.set_status(inv.name + " (" + inv.model_label + "): terminal voltage below");
      }
    } else if (e == ftxui::Event::Character('<') || e == ftxui::Event::Character('>')) {
      model_.next_fleet_sort(e == ftxui::Event::Character('>') ? 1 : -1, kFleetSorts);
    } else if (e == ftxui::Event::Character('/')) {
      model_.set_filtering(true);
    } else if (e == ftxui::Event::Character('y') || e == ftxui::Event::Character('Y')) {
      copy(e == ftxui::Event::Character('Y') ? pane_text() : focused_text());
    } else if (e == ftxui::Event::Character('q')) {
      return on_key(e);
    }
    return true;
  }

  /// The Batch screen's set: the picker's cases matching its own filter.
  [[nodiscard]] std::vector<BatchCase> batch_set() const {
    std::vector<BatchCase> out;
    for (const std::filesystem::path& p : model_.cases()) {
      std::string name = p.lexically_relative("cases").generic_string();
      if (name.empty() || name.starts_with("..")) {
        name = p.generic_string();
      }
      if (batch_filter_.empty() || glob_match(batch_filter_, name)) {
        out.push_back({.path = p, .name = std::move(name)});
      }
    }
    return out;
  }

  [[nodiscard]] std::vector<StyledLine> batch_lines() const {
    std::vector<BatchRow> rows;
    std::string title;
    std::string keys;
    if (batch_) {
      rows = batch_->state().snapshot();
      const bool done = batch_->state().done.load();
      title = std::format(" Dommel batch  {} cases  {}   {}", rows.size(),
                          done                              ? "DONE"
                          : batch_->state().stop.load() > 0 ? "STOPPING after the running case"
                                                            : "RUNNING",
                          batch_->dir().string());
      keys = done ? " up/down move  esc back"
                  : " up/down move  esc stop after the running case "
                    "(twice: terminate it)";
    } else {
      for (const BatchCase& c : batch_set()) {
        rows.push_back({.case_name = c.name, .fidelity = model_.rms() ? "RMS" : "EMT"});
      }
      title = std::format(" Dommel batch  {} cases  filter: {}{}   (timings are indicative)",
                          rows.size(), batch_filter_.empty() ? "none" : batch_filter_,
                          batch_typing_ ? "_" : "");
      keys = " / filter (* and ?)  r run them, one at a time  esc back";
    }
    return batch_screen(rows, title, width_, height_, batch_cursor_, keys);
  }

  bool on_batch_key(const ftxui::Event& e) {
    if (batch_typing_) {
      if (e == ftxui::Event::Return || e == ftxui::Event::Escape) {
        batch_typing_ = false;
      } else if (e == ftxui::Event::Backspace) {
        if (!batch_filter_.empty()) {
          batch_filter_.pop_back();
        }
      } else if (e.is_character() && batch_filter_.size() < kMaxFilter) {
        batch_filter_ += e.character();
      }
      return true;
    }
    const std::size_t n = batch_ ? batch_->size() : batch_set().size();
    if (e == ftxui::Event::ArrowDown || e == ftxui::Event::ArrowUp) {
      const bool down = e == ftxui::Event::ArrowDown;
      batch_cursor_ = down ? std::min(batch_cursor_ + 1, n == 0 ? 0 : n - 1)
                           : (batch_cursor_ == 0 ? 0 : batch_cursor_ - 1);
    } else if (e == ftxui::Event::Escape) {
      if (batch_ && !batch_->state().done.load()) {
        batch_->state().request_stop();
      } else {
        batch_.reset();
        batch_open_ = false;
      }
    } else if (batch_ && (e == ftxui::Event::Character('y') || e == ftxui::Event::Character('Y'))) {
      // y: the row under the cursor; Y: every row, as summary.tsv holds them.
      const std::vector<BatchRow> rows = batch_->state().snapshot();
      copy(e == ftxui::Event::Character('Y') ? summary_tsv(rows)
           : batch_cursor_ < rows.size()     ? summary_tsv_row(rows[batch_cursor_])
                                             : std::string());
    } else if (!batch_ && e == ftxui::Event::Character('/')) {
      batch_typing_ = true;
    } else if (!batch_ && e == ftxui::Event::Character('r') && n > 0) {
      start_batch();
    } else if (e == ftxui::Event::Character('q') && (!batch_ || batch_->state().done.load())) {
      return on_key(e);
    }
    return true;
  }

  void start_batch() {
    BatchOptions o;
    try {
      o.program = self_program();
    } catch (const std::exception& ex) {
      model_.set_status(std::string("batch: ") + ex.what());
      return;
    }
    o.before_case = {"run"};
    std::vector<std::string> args = model_.run_arguments();
    o.after_case.assign(args.begin() + (args.empty() ? 0 : 1), args.end());
    o.fidelity = model_.rms() ? "RMS" : "EMT";
    o.jobs = 1;
    try {
      batch_ = std::make_unique<BatchJob>(
          batch_set(), std::move(o), out_dir_,
          [this](const BatchRow&) { screen_.PostEvent(ftxui::Event::Custom); },
          [this] { screen_.PostEvent(ftxui::Event::Custom); });
    } catch (const std::exception& ex) {
      model_.set_status(std::string("batch: ") + ex.what());
    }
    batch_cursor_ = 0;
  }

  void cancel_and_join() {
    progress_.cancel.store(true);
    if (worker_.joinable()) {
      worker_.join();
    }
  }

  void poll() {
    scene_.update(model_);
    if (!scene_.preview_error().empty() && model_.status().empty()) {
      model_.set_status("the case does not read: " + scene_.preview_error());
    }
    if (model_.state() == RunState::Running && done_.load()) {
      finish();
      scene_.update(model_);
    }
  }

  void finish() {
    worker_.join();
    running_.store(false);
    ended_ = Clock::now();
    const std::scoped_lock lock(outcome_.mutex);
    const RunState state = outcome_.status != 0      ? RunState::Failed
                           : progress_.cancel.load() ? RunState::Cancelled
                                                     : RunState::Finished;
    // end_run logs every line and takes the first error line as the reason.
    model_.end_run(state, outcome_.log_text, clock().t_s);
  }

  TuiModel model_;
  ftxui::ScreenInteractive& screen_;
  std::filesystem::path out_dir_;
  TuiScene scene_;
  std::unique_ptr<LiveFeed> feed_;
  std::unique_ptr<LiveFeed> baseline_feed_;
  bool autorun_ = false;
  bool batch_open_ = false;  ///< the Batch screen replaces the main one
  bool batch_typing_ = false;
  std::string batch_filter_;
  std::size_t batch_cursor_ = 0;
  std::unique_ptr<BatchJob> batch_;  ///< the batch run (null before `r` on the screen)
  cli::ObservedExtras extras_;       ///< read by the worker; replaced only between runs
  AttackList attacks_;
  std::filesystem::path attacks_case_;                 ///< the case attacks_ holds the records of
  std::optional<AttackForm> form_;                     ///< the attack editor, when open
  std::optional<std::filesystem::path> attacks_file_;  ///< --attacks, loaded once
  Progress progress_;
  Outcome outcome_;
  std::string flash_text_;
  Clock::time_point flash_until_;
  std::atomic<bool> flash_pending_{false};
  std::thread worker_;
  std::thread ticker_;
  std::atomic<bool> quit_{false};
  std::atomic<bool> running_{false};
  std::atomic<bool> done_{false};
  Clock::time_point started_;
  Clock::time_point ended_;
  std::size_t width_ = 0;
  std::size_t height_ = 0;
};

const char* env_value(const char* name) {
  return std::getenv(name);  // NOLINT(concurrency-mt-unsafe): read once before any thread starts.
}

}  // namespace

bool full_screen_ok() {
  const char* no_color = env_value("NO_COLOR");
  const char* term = env_value("TERM");
  return is_terminal(Stream::Out) && (no_color == nullptr || *no_color == '\0') &&
         (term != nullptr && std::string_view(term) != "dumb");
}

int tui_command(std::span<const std::string_view> args, std::ostream& err) {
  std::filesystem::path out_dir = "dommel-out";
  std::optional<std::filesystem::path> attacks_file;
  std::vector<std::string_view> files;
  for (std::size_t i = 0; i < args.size(); ++i) {
    if (args[i] == "--out") {
      if (i + 1 >= args.size()) {
        err << "dommel: error: tui: --out needs a directory\n";
        return 2;
      }
      out_dir = std::string(args[++i]);
    } else if (args[i] == "--attacks") {
      if (i + 1 >= args.size()) {
        err << "dommel: error: tui: --attacks needs a file\n";
        return 2;
      }
      attacks_file = std::filesystem::path(std::string(args[++i]));
    } else {
      files.push_back(args[i]);
    }
  }
  if (files.size() > 1) {
    err << "dommel: error: tui takes at most one case file\n";
    return 2;
  }
  if (!full_screen_ok()) {
    err << "dommel: error: tui needs a terminal on stdout, with NO_COLOR unset and TERM not dumb; "
           "use `dommel run` and `dommel show` for plain output\n";
    return 2;
  }
  bool truncated = false;
  std::vector<std::filesystem::path> cases = list_cases("cases", truncated);
  std::size_t selected = 0;
  if (!files.empty()) {
    const std::filesystem::path given(std::string(files.front()));
    const auto at = std::ranges::find(cases, given);
    if (at == cases.end()) {
      cases.insert(cases.begin(), given);
    } else {
      selected = static_cast<std::size_t>(at - cases.begin());
    }
  }
  ftxui::ScreenInteractive screen = ftxui::ScreenInteractive::Fullscreen();
  // Ctrl+C reaches the session, which cancels a run before it quits.
  screen.ForceHandleCtrlC(false);
  TuiModel model(std::move(cases));
  if (!model.cases().empty()) {
    model.select_case(selected);
  }
  Session session(std::move(model), screen, out_dir, attacks_file);
  if (!files.empty()) {
    session.run_on_first_frame();
  }
  auto view = ftxui::Renderer(
      [&] { return session.render(ftxui::Terminal::Size().dimx, ftxui::Terminal::Size().dimy); });
  view = ftxui::CatchEvent(view, [&](const ftxui::Event& e) { return session.on_event(e); });
  screen.Loop(view);
  return 0;
}

}  // namespace dommel::ui
