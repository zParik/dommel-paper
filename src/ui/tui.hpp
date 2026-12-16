#pragma once

#include <iosfwd>
#include <span>
#include <string_view>

namespace dommel::ui {

/// `dommel tui [case.toml]`: the full-screen view. Without an argument it
/// lists the `.toml` files under `cases/` of the working directory. A run
/// executes `dommel run` through cli::run_observed on a worker thread (the
/// loop in chunks of advance(), cancelled with Esc at a chunk boundary) and
/// writes its CSV to `<case stem>.dommel-tui.csv` in the working directory.
///
/// Returns 0 on a normal exit and 2 on a usage error or when stdout is not a
/// terminal, `NO_COLOR` is set or `TERM` is `dumb` (message on `err`): the
/// full-screen view has no plain mode.
[[nodiscard]] int tui_command(std::span<const std::string_view> args, std::ostream& err);

/// Whether stdout is a terminal with NO_COLOR unset and TERM not dumb: the
/// condition for a full-screen view.
[[nodiscard]] bool full_screen_ok();

}  // namespace dommel::ui
