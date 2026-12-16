#pragma once
// The network diagram of a case file: its Network, its layout (from the
// cache under the output directory or computed), its marks, and the run's
// values at a time. Reads the case through the engine's reader, so it
// lives in dommel_tui, not in the engine-free dommel_ui.
#include "dommel/io/grid_case.hpp"

#include "ui/diagram.hpp"
#include "ui/run_table.hpp"

#include <filesystem>
#include <optional>
#include <ostream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// The case's in-service network: buses, branches, machines, inverters, loads.
[[nodiscard]] Network network_of(const io::GridCase& gc);

/// The case's own marks: bus faults with their window, generator trips,
/// branch openings, and the [[perturbation]] targets.
[[nodiscard]] DiagramMarks case_marks(const io::GridCase& gc);

/// The layout of `net`: read from `cache_dir`/<sha256 of topology_text>.csv
/// when present, else computed and written there (a cache_dir that cannot be
/// created is reported in `note` and the layout is still returned).
[[nodiscard]] Layout cached_layout(const Network& net, const std::filesystem::path& cache_dir,
                                   std::string& note);

/// Fills `view`'s colour slots from the run table at the row nearest to
/// `t_s`: vt(<bus>) for Voltage, the fleet state of each inverter for State.
void colour_from_run(DiagramView& view, const RunTable& run, double t_s);

/// `dommel diagram <case.toml> [--run <run-dir> --t <s>] [--colour voltage|state|none]
/// [--layout <csv>] [--theme light|dark] --out <file.svg|.pdf|.png>`.
/// Returns 0, or 2 after a usage error or a failure (message on `err`).
[[nodiscard]] int diagram_command(std::span<const std::string_view> args, std::ostream& out,
                                  std::ostream& err);

}  // namespace dommel::ui
