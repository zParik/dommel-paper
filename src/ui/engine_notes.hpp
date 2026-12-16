#pragma once
// Plain sentences for the engine's summary lines that the view shows in a
// panel.
// The raw line stays in the engine log overlay; a line of no known form has
// no sentence and shows only there. The forms are the engine's own
// (src/cli/cli.cpp: report_tap_controls, report_q_limits,
// report_snapped_events); a test pins each one.

#include <optional>
#include <string>
#include <string_view>

namespace dommel::ui {

/// The sentence for one engine stderr line, or nullopt when the line is not
/// one a panel shows.
[[nodiscard]] std::optional<std::string> plain_note(std::string_view line);

}  // namespace dommel::ui
