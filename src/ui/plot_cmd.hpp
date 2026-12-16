#pragma once
// `dommel plot`: a run's recorded columns as an SVG (or PDF or PNG) figure,
// drawn by the terminal view's plot model
//.
#include "dommel/live_feed.hpp"

#include <filesystem>
#include <iosfwd>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// The probe kinds of a named preset: frequency (speed, freq), voltage (vt),
/// machines (speed, angle), power (pe, qe), inverters (ip, iq), the same as
/// the terminal view's keys 1 to 5. Nothing for another name.
[[nodiscard]] std::vector<std::string> named_preset(std::string_view name);

/// The event and attack marks of the case a run directory's manifest.json
/// names, or an empty list with `note` saying why there are none (no
/// manifest, no case field, the case no longer reads).
[[nodiscard]] std::vector<LiveMark> run_marks(const std::filesystem::path& run_dir,
                                              std::string& note);

/// `dommel plot <run.csv | run-dir> [--signals <glob>[,<glob>...]]
/// [--preset frequency|voltage|machines|power|inverters] [--t0 <s>] [--t1 <s>]
/// [--theme light|dark] --out <fig.svg|fig.pdf|fig.png>`. Returns 0, or 2
/// after a usage error or a failure (message on `err`).
[[nodiscard]] int plot_command(std::span<const std::string_view> args, std::ostream& out,
                               std::ostream& err);

}  // namespace dommel::ui
