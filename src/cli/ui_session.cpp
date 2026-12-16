#include "cli/ui_session.hpp"

#include "dommel/version.hpp"

#include "ui/banner.hpp"
#include "ui/summary.hpp"
#include "ui/text.hpp"

#include <algorithm>
#include <ostream>

namespace dommel::cli {

UiSession::UiSession(std::ostream& real_err, ui::Depth depth)
    : real_err_(real_err),
      paint_(depth),
      buf_(real_err, kMaxHeldDiagnosticBytes),
      captured_(&buf_) {}

void UiSession::set_case(std::string_view case_path) {
  case_path_ = case_path;
}

void UiSession::engage(double t_end_s) {
  if (engaged_ || released_) {
    return;
  }
  engaged_ = true;
  progress_.t_end_s.store(t_end_s);
  ui::print_header(real_err_, paint_, version());
  display_.emplace(real_err_, paint_, progress_);
}

void UiSession::release() {
  display_.reset();
  released_ = true;
  buf_.release();
}

void UiSession::finish(int exit_code) {
  display_.reset();
  if (released_) {
    return;
  }
  if (!engaged_) {
    buf_.release();
    return;
  }
  ui::SummaryContent content = ui::parse_summary(buf_.held());
  // The headline row: simulated time against wall time (the run's own
  // wall_time_s row stays below it, with the engine's precision).
  const auto wall = std::ranges::find(content.rows, std::string("wall_time_s"),
                                      &std::pair<std::string, std::string>::first);
  const std::size_t total = progress_.steps_total.load();
  if (wall != content.rows.end() && total > 0) {
    const double sim_s = progress_.t_end_s.load() *
                         static_cast<double>(progress_.steps_done.load()) /
                         static_cast<double>(total);
    content.rows.insert(content.rows.begin(),
                        {"time", ui::run_time_text(sim_s, std::stod(wall->second))});
  }
  if (const auto peak = ui::peak_resident_bytes()) {
    content.rows.emplace_back("peak_memory", ui::bytes_text(*peak));
  }
  const bool ok = exit_code == 0 && content.errors.empty();
  ui::print_summary_box(real_err_, paint_, "run " + case_path_, ok, content,
                        static_cast<std::size_t>(std::max(ui::terminal_width(), 1)));
}

}  // namespace dommel::cli
