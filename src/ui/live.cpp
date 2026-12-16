#include "ui/live.hpp"

#include "ui/chart.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <ostream>

namespace dommel::ui {

namespace {

constexpr std::array<std::string_view, 10> kSpinner = {"⠋", "⠙", "⠹", "⠸", "⠼",
                                                       "⠴", "⠦", "⠧", "⠇", "⠏"};
constexpr auto kFramePeriod = std::chrono::milliseconds(100);
constexpr std::size_t kBarWidth = 24;
// Width of the text around the bar: spinner, phase, percent, times, rate.
constexpr std::size_t kMinLineWidth = 70;

std::string bar(const Painter& paint, double fraction, std::size_t width) {
  const double clamped = std::clamp(fraction, 0.0, 1.0);
  const auto filled = static_cast<std::size_t>(clamped * static_cast<double>(width));
  std::string filled_part;
  std::string rest_part;
  for (std::size_t i = 0; i < width; ++i) {
    (i < filled ? filled_part : rest_part) += i < filled ? "█" : "░";
  }
  return paint.fg(Token::Accent, filled_part) + paint.fg(Token::Rule, rest_part);
}

std::string clock_text(double seconds) {
  if (seconds < 0.0 || !std::isfinite(seconds)) {
    return "--";
  }
  if (seconds < 60.0) {
    return std::format("{:.1f}s", seconds);
  }
  const auto whole = static_cast<long long>(seconds);
  return std::format("{}m{:02}s", whole / 60, whole % 60);
}

std::string rate_text(double rate) {
  if (rate < 0.0) {
    return "-- steps/s";
  }
  if (rate >= 1e6) {
    return std::format("{:.2f} M steps/s", rate / 1e6);
  }
  if (rate >= 1e3) {
    return std::format("{:.1f} k steps/s", rate / 1e3);
  }
  return std::format("{:.0f} steps/s", rate);
}

}  // namespace

std::size_t next_chunk(std::size_t chunk, double took_s, double target_s, std::size_t remaining) {
  std::size_t next = chunk;
  if (took_s > 0.0 && std::isfinite(took_s)) {
    const double scaled = static_cast<double>(chunk) * target_s / took_s;
    const double capped = std::min(scaled, 2.0 * static_cast<double>(chunk));
    next = static_cast<std::size_t>(std::max(capped, 1.0));
  } else {
    next = chunk * 2;
  }
  return std::clamp<std::size_t>(next, 1, std::max<std::size_t>(remaining, 1));
}

std::string status_line(const Painter& paint, Phase phase, std::size_t frame, double elapsed_s,
                        std::size_t steps_done, std::size_t steps_total, double t_end_s,
                        double rate_steps_s, std::size_t width) {
  const std::string_view glyph = kSpinner[frame % kSpinner.size()];
  if (phase != Phase::Running || steps_total == 0) {
    const std::string_view what = phase == Phase::Done ? "finishing" : "preparing";
    return paint.fg(Token::Accent, glyph) + ' ' + paint.fg(Token::Text, what) + ' ' +
           paint.fg(Token::Dim, clock_text(elapsed_s));
  }
  const double fraction = static_cast<double>(steps_done) / static_cast<double>(steps_total);
  const double eta_s =
      rate_steps_s > 0.0 ? static_cast<double>(steps_total - steps_done) / rate_steps_s : -1.0;
  // Spinner, space, bar, space and "100%" take 8 glyphs besides the bar; a narrow terminal
  // gets a shorter bar so the line never wraps.
  const std::size_t bar_width = std::clamp<std::size_t>(width > 8 ? width - 8 : 4, 4, kBarWidth);
  std::string line = paint.fg(Token::Accent, glyph) + ' ' + bar(paint, fraction, bar_width) + ' ' +
                     paint.fg(Token::Text, std::format("{:3.0f}%", 100.0 * fraction));
  if (width >= kMinLineWidth) {
    line += paint.fg(Token::Dim, std::format("  t {:.4g}/{:.4g} s  {}  left {}", fraction * t_end_s,
                                             t_end_s, rate_text(rate_steps_s), clock_text(eta_s)));
  }
  return line;
}

LiveDisplay::LiveDisplay(std::ostream& err, const Painter& paint, const Progress& progress)
    : err_(err), paint_(paint), progress_(progress), thread_([this] { loop(); }) {}

LiveDisplay::~LiveDisplay() {
  stop_.store(true);
  thread_.join();
}

void LiveDisplay::loop() {
  using Clock = std::chrono::steady_clock;
  constexpr char kClearLine[] = "\r\x1b[2K";
  const auto t0 = Clock::now();
  auto last_time = t0;
  std::size_t last_steps = 0;
  double rate = -1.0;
  for (std::size_t frame = 0; !stop_.load(); ++frame) {
    const auto now = Clock::now();
    const std::size_t steps = progress_.steps_done.load();
    const double dt_s = std::chrono::duration<double>(now - last_time).count();
    if (dt_s >= 0.5 && steps >= last_steps) {
      rate = static_cast<double>(steps - last_steps) / dt_s;
      last_time = now;
      last_steps = steps;
    }
    const double elapsed_s = std::chrono::duration<double>(now - t0).count();
    err_ << kClearLine
         << status_line(paint_, progress_.phase.load(), frame, elapsed_s, steps,
                        progress_.steps_total.load(), progress_.t_end_s.load(), rate,
                        static_cast<std::size_t>(std::max(terminal_width(), 1)))
         << std::flush;
    std::this_thread::sleep_for(kFramePeriod);
  }
  err_ << kClearLine << std::flush;
}

}  // namespace dommel::ui
