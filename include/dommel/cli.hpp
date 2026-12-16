#pragma once

#include "dommel/cyber/params.hpp"

#include <ostream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel {
class LiveFeed;
}

namespace dommel::ui {
struct Progress;
}

namespace dommel::cli {

/// Runs the command line `args` (args[0] is the program name). Writes normal
/// output to `out`, diagnostics to `err`. Returns the process exit code:
/// 0 success, 1 model or solver error (NetlistError, SolverError, other
/// dommel::Error), 2 usage error (unknown command or option, missing
/// argument, unreadable file path), 3 a `run` or `replay` that completed,
/// every output written, with a controller's requests unanswered, and
/// 128 + n a real-time `run` or a `replay` that signal n (SIGINT, SIGTERM)
/// stopped, after it wrote the rows and result files it had.
[[nodiscard]] int run(std::span<const std::string_view> args, std::ostream& out, std::ostream& err);

/// `dommel run` with the arguments that follow `run` in `run_args`, for the
/// full-screen view: the loop takes the same steps in chunks of advance(),
/// publishes its step count to `progress` after each and stops at the end of
/// the chunk in which `progress.cancel` is set, leaving the rows it has. Plain
/// output, no UI of its own; the exit codes of run(). With `feed`, the run
/// also publishes its rows, monitor traces and scores so far after each chunk
/// (include/dommel/live_feed.hpp).
/// What the full-screen view adds to a grid case it runs, in memory: the
/// attack records composed or loaded in the view (after the case's own and
/// --attacks', names unique; they act only inside the simulation), and the
/// probes its inverter fleet view reads (those the case declares already
/// are not added twice).
struct ObservedExtras {
  std::vector<cyber::Params> attacks;
  /// Names of the case's own [[perturbation]] records the run leaves out.
  std::vector<std::string> attacks_off;
  std::vector<std::string> probes;
};

[[nodiscard]] int run_observed(std::span<const std::string_view> run_args, std::ostream& out,
                               std::ostream& err, ui::Progress& progress, LiveFeed* feed = nullptr,
                               const ObservedExtras* extras = nullptr);

}  // namespace dommel::cli
