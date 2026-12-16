#pragma once

#include "ui/deferred.hpp"
#include "ui/live.hpp"
#include "ui/style.hpp"

#include <cstddef>
#include <iosfwd>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <string_view>

namespace dommel::cli {

/// The most diagnostic text a pretty run holds before it passes the rest
/// through unboxed: a run writes a few dozen lines (warnings, notes, the
/// summary), so 1 MiB is far above any real run and still bounded.
inline constexpr std::size_t kMaxHeldDiagnosticBytes = 1U << 20;

/// The pretty view of one `dommel run` on a terminal: the plain command runs
/// unchanged but writes its diagnostics to `err()`, a buffer; `engage()`
/// shows the header and the live status line when the time loop starts;
/// `finish()` ends the display and draws the summary box from the buffered
/// lines. A run that must stay plain (a real-time session) calls
/// `release()`, which writes the buffer to the real stream and lets every
/// later line through at once. Exactly what the plain run would have written
/// still leaves, in the same order, either as the box or as lines.
class UiSession {
 public:
  UiSession(std::ostream& real_err, ui::Depth depth);
  UiSession(const UiSession&) = delete;
  UiSession& operator=(const UiSession&) = delete;
  ~UiSession() = default;

  /// Where the plain command writes its diagnostics.
  [[nodiscard]] std::ostream& err() {
    return captured_;
  }
  [[nodiscard]] ui::Progress& progress() {
    return progress_;
  }

  /// The title of the box: the command line's case.
  void set_case(std::string_view case_path);

  /// Starts the header and the status line. Called once, when the loop starts.
  void engage(double t_end_s);

  /// Passes everything through unboxed from now on.
  void release();

  /// Ends the display, then draws the box (or nothing more when released).
  void finish(int exit_code);

 private:
  std::ostream& real_err_;
  ui::Painter paint_;
  ui::DeferredBuf buf_;
  std::ostream captured_;
  ui::Progress progress_;
  std::optional<ui::LiveDisplay> display_;
  std::string case_path_;
  bool engaged_ = false;
  bool released_ = false;
};

}  // namespace dommel::cli
