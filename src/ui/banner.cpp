#include "ui/banner.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <csignal>
#include <cstddef>
#include <numbers>
#include <ostream>
#include <string>

#ifndef _WIN32
#include <sys/select.h>
#include <termios.h>
#include <unistd.h>
#endif

namespace dommel::ui {

namespace {

// figlet 2.2.5, font "slant", text "Dommel", trailing blanks removed. Kept as
// literal text: figlet is a build-time convenience, not a dependency.
constexpr std::array<std::string_view, 5> kFigure = {
    R"(    ____                                 __)",
    R"(   / __ \____  ____ ___  ____ ___  ___  / /)",
    R"(  / / / / __ \/ __ `__ \/ __ `__ \/ _ \/ /)",
    R"( / /_/ / /_/ / / / / / / / / / / /  __/ /)",
    R"(/_____/\____/_/ /_/ /_/_/ /_/ /_/\___/_/)",
};
static_assert(kFigure.front().size() == static_cast<std::size_t>(kBannerWidth));

constexpr std::string_view kTagline = "EMT/RMS simulation for inverter-dominated grids";

constexpr int kTraceRows = 3;  // braille rows: 12 dots tall
constexpr int kTraceDots = 4 * kTraceRows;
constexpr double kBandColumns = 4.0;  // width of the hot front
constexpr double kDimShare = 0.30;    // the unlit word: 30 % of its colour over the ground
constexpr double kEaseRate = 10.0;    // exponential ease-out: 2^-10 left at the end
constexpr double kHotPower = 2.0;     // the front's brightness falls off as hot^2

// The surface the word starts dim against.
constexpr Rgb kGround{0x1a, 0x0b, 0x10};

// The phase voltage drawn under the word, x in [0, 1], value in [-1, 1]:
// 3.5 cycles of a steady sine at 0.55, a fault sag to 0.10 between kFault and
// kClear, then a recovery to 1.0 of the sine with a decaying ring-down.
constexpr double kCycles = 3.5;
constexpr double kSteadyAmp = 0.55;
constexpr double kSagAmp = 0.10;
constexpr double kFaultAt = 0.27;
constexpr double kClearAt = 0.41;
constexpr double kRecoverTau = 0.09;
constexpr double kRingCyclesPerCycle = 4.0;

double voltage(double x) {
  constexpr double kTwoPi = 2.0 * std::numbers::pi;
  const double base = std::sin(kTwoPi * kCycles * x);
  if (x < kFaultAt) {
    return kSteadyAmp * base;
  }
  if (x < kClearAt) {
    return kSagAmp * base;
  }
  const double s = x - kClearAt;
  const double recover = kSteadyAmp - 0.45 * std::exp(-s / (2.0 * kRecoverTau));
  const double ring = kSteadyAmp * std::exp(-s / kRecoverTau) *
                      std::cos(kTwoPi * kCycles * kRingCyclesPerCycle * s);
  return std::clamp(recover * base + ring, -1.0, 1.0);
}

int dot_level(int sample) {
  const double x = static_cast<double>(sample) / (2.0 * kBannerWidth);
  return static_cast<int>(std::lround((1.0 - (voltage(x) + 1.0) / 2.0) * (kTraceDots - 1)));
}

// Braille dot bits of the left and right dot columns, top row first.
constexpr std::array<std::array<unsigned, 4>, 2> kDotBit = {
    {{0x01U, 0x02U, 0x04U, 0x40U}, {0x08U, 0x10U, 0x20U, 0x80U}}};

// One 3-row braille cell stack per column; bit patterns, 0 where nothing is drawn.
std::array<std::array<unsigned, kTraceRows>, kBannerWidth> trace_cells(double front) {
  std::array<std::array<unsigned, kTraceRows>, kBannerWidth> cells{};
  for (int c = 0; c < kBannerWidth; ++c) {
    for (int k = 0; k < 2; ++k) {
      const int i = 2 * c + k;
      if (static_cast<double>(i) / 2.0 > front) {
        continue;
      }
      // Join this sample to the one before it so the trace reads as a line.
      const int now = dot_level(i);
      const int before = i > 0 ? dot_level(i - 1) : now;
      const int lo = std::min(now, before + (before < now ? 1 : 0));
      const int hi = std::max(now, before - (before > now ? 1 : 0));
      for (int l = lo; l <= hi; ++l) {
        cells.at(static_cast<std::size_t>(c)).at(static_cast<std::size_t>(l / 4)) |=
            kDotBit.at(static_cast<std::size_t>(k)).at(static_cast<std::size_t>(l % 4));
      }
    }
  }
  return cells;
}

std::string braille_glyph(unsigned bits) {
  const char32_t cp = 0x2800U + bits;
  std::string out;
  out += static_cast<char>(0xE0U | (cp >> 12U));
  out += static_cast<char>(0x80U | ((cp >> 6U) & 0x3FU));
  out += static_cast<char>(0x80U | (cp & 0x3FU));
  return out;
}

double hot_share(double front, int column) {
  const double h = std::clamp(1.0 - std::abs(front - column) / kBandColumns, 0.0, 1.0);
  return std::pow(h, kHotPower);
}

std::string figure_row(const Painter& paint, std::string_view line, double front) {
  std::string out;
  for (std::size_t c = 0; c < line.size(); ++c) {
    const int column = static_cast<int>(c);
    const std::string_view ch = line.substr(c, 1);
    if (ch == " ") {
      out += ch;
      continue;
    }
    const Rgb lit = mix(token_color(Token::Rose).rgb, token_color(Token::Accent).rgb,
                        static_cast<double>(column) / kBannerWidth);
    const Rgb base = front - column > 0.0 ? lit : mix(kGround, lit, kDimShare);
    out += paint.fg_rgb(mix(base, token_color(Token::Text).rgb, hot_share(front, column)), ch);
  }
  return out;
}

std::vector<std::string> trace_rows(const Painter& paint, double front) {
  const auto cells = trace_cells(front);
  std::vector<std::string> rows(kTraceRows);
  for (int c = 0; c < kBannerWidth; ++c) {
    const Rgb along = mix(token_color(Token::AccentDeep).rgb, token_color(Token::Accent).rgb,
                          static_cast<double>(c) / kBannerWidth);
    const Rgb colour = mix(along, token_color(Token::Text).rgb, hot_share(front, c));
    for (std::size_t r = 0; r < kTraceRows; ++r) {
      const unsigned bits = cells.at(static_cast<std::size_t>(c)).at(r);
      rows.at(r) += bits == 0 ? std::string(" ") : paint.fg_rgb(colour, braille_glyph(bits));
    }
  }
  return rows;
}

std::string tagline(const Painter& paint, std::string_view version) {
  return paint.fg(Token::Text, std::string("v").append(version)) + "  " +
         paint.fg(Token::Dim, kTagline);
}

}  // namespace

double banner_final_front() {
  return kBannerWidth + 3.0 * kBandColumns;
}

double banner_front_at(double t_s) {
  const double t = std::clamp(t_s, 0.0, kBannerTotalS);
  const double eased = 1.0 - std::pow(2.0, -kEaseRate * t / kBannerTotalS);
  return -kBandColumns + eased * (kBannerWidth + 2.0 * kBandColumns);
}

std::vector<std::string> banner_trace_text(double front) {
  const auto cells = trace_cells(front);
  std::vector<std::string> rows(kTraceRows);
  for (int c = 0; c < kBannerWidth; ++c) {
    for (std::size_t r = 0; r < kTraceRows; ++r) {
      const unsigned bits = cells.at(static_cast<std::size_t>(c)).at(r);
      rows.at(r) += bits == 0 ? std::string(" ") : braille_glyph(bits);
    }
  }
  return rows;
}

std::vector<std::string> banner_frame(const Painter& paint, double front) {
  std::vector<std::string> rows;
  for (const std::string_view line : kFigure) {
    rows.push_back(' ' + figure_row(paint, line, front));
  }
  if (paint.colour()) {
    for (const std::string& row : trace_rows(paint, front)) {
      rows.push_back(' ' + row);
    }
  }
  return rows;
}

void print_banner(std::ostream& out, const Painter& paint, std::string_view version) {
  out << '\n';
  for (const std::string& row : banner_frame(paint, banner_final_front())) {
    out << row << '\n';
  }
  out << ' ' << tagline(paint, version) << "\n\n";
}

void print_header(std::ostream& out, const Painter& paint, std::string_view version) {
  out << paint.fg(Token::Accent, paint.bold("dommel")) << ' ' << paint.fg(Token::Dim, version)
      << '\n';
}

#ifndef _WIN32
namespace {

constexpr std::string_view kHideCursor = "\x1b[?25l";
constexpr std::string_view kShowCursor = "\x1b[?25h";

// The terminal state to put back from a signal handler, which can reach only
// file-scope data. Set before the handlers are installed and valid while they are.
termios g_saved_termios{};
volatile std::sig_atomic_t g_raw_mode_on = 0;

void restore_terminal_now() {
  if (g_raw_mode_on != 0) {
    (void)::tcflush(STDIN_FILENO, TCIFLUSH);
    (void)::tcsetattr(STDIN_FILENO, TCSANOW, &g_saved_termios);
  }
  (void)!::write(STDOUT_FILENO, kShowCursor.data(), kShowCursor.size());
}

void on_fatal_signal(int sig) {
  restore_terminal_now();
  std::signal(sig, SIG_DFL);
  std::raise(sig);
}

/// Hides the cursor and puts stdin in non-canonical no-echo mode; the
/// destructor undoes both, whatever leaves the scope.
class TerminalGuard {
 public:
  TerminalGuard() {
    if (::tcgetattr(STDIN_FILENO, &g_saved_termios) == 0) {
      termios raw = g_saved_termios;
      raw.c_lflag &= ~static_cast<tcflag_t>(ICANON | ECHO);
      (void)::tcsetattr(STDIN_FILENO, TCSANOW, &raw);
      g_raw_mode_on = 1;
    }
    previous_int_ = std::signal(SIGINT, on_fatal_signal);
    previous_term_ = std::signal(SIGTERM, on_fatal_signal);
  }
  TerminalGuard(const TerminalGuard&) = delete;
  TerminalGuard& operator=(const TerminalGuard&) = delete;
  ~TerminalGuard() {
    std::signal(SIGINT, previous_int_);
    std::signal(SIGTERM, previous_term_);
    restore_terminal_now();
    g_raw_mode_on = 0;
  }

 private:
  void (*previous_int_)(int) = SIG_DFL;
  void (*previous_term_)(int) = SIG_DFL;
};

bool key_pressed(double wait_s) {
  fd_set set;
  FD_ZERO(&set);
  FD_SET(STDIN_FILENO, &set);
  constexpr double kMicro = 1e6;
  timeval tv{0, static_cast<suseconds_t>(wait_s * kMicro)};
  return ::select(STDIN_FILENO + 1, &set, nullptr, nullptr, &tv) > 0;
}

void draw_frame(std::ostream& out, const Painter& paint, double front, bool first) {
  const std::vector<std::string> rows = banner_frame(paint, front);
  if (!first) {
    out << "\x1b[" << rows.size() << 'F';
  }
  for (const std::string& row : rows) {
    out << row << "\x1b[0m\x1b[K\n";
  }
  out.flush();
}

}  // namespace

bool play_banner(std::ostream& out, const Painter& paint, std::string_view version) {
  if (::isatty(STDIN_FILENO) == 0) {
    return false;
  }
  const TerminalGuard guard;
  out << '\n' << kHideCursor;
  bool first = true;
  bool skipped = false;
  // Frames are counted, not summed, so the loop ends after a fixed number of steps.
  const auto frames = static_cast<int>(kBannerTotalS / kBannerFrameS);
  for (int i = 0; i <= frames && !skipped; ++i) {
    draw_frame(out, paint, banner_front_at(i * kBannerFrameS), first);
    first = false;
    skipped = key_pressed(kBannerFrameS);
  }
  draw_frame(out, paint, banner_final_front(), first);
  out << ' ' << tagline(paint, version) << "\n\n";
  out.flush();
  return true;
}
#else
bool play_banner(std::ostream& /*out*/, const Painter& /*paint*/, std::string_view /*version*/) {
  return false;
}
#endif

}  // namespace dommel::ui
