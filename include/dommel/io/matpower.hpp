#pragma once

#include "dommel/grid/case.hpp"

#include <filesystem>
#include <string>
#include <string_view>

namespace dommel::io {

/// Reads a MATPOWER case file (format version 2: `mpc.baseMVA`, `mpc.bus`,
/// `mpc.gen`, `mpc.branch`) into a per-unit `grid::Case`. Other top-level
/// fields (`mpc.version`, `mpc.gencost`, `mpc.bus_name`, ...) are skipped
/// without being interpreted. `f_hz` is fixed at 60 (MATPOWER case files do
/// not carry a frequency). Throws `NetlistError` with message
/// "<file>:<line>: <reason>" for any malformed record, a missing
/// `mpc.baseMVA`, or a branch with a nonzero phase-shift angle
/// ("phase-shifting transformers are not supported").
///
/// The scanner is line-oriented, not a MATLAB expression parser: it
/// supports exactly one matrix row per physical line, each ending in its
/// own `;` (the layout every MATPOWER-distributed case file uses). It does
/// **not** support MATLAB's `...` line-continuation syntax, and it does
/// **not** support multiple `;`-separated rows packed onto one physical
/// line -- both are rejected with a `NetlistError` (naming the offending
/// line) rather than silently misparsed into the wrong row count or wrong
/// field values.
grid::Case read_matpower(const std::filesystem::path& path);

/// Parses MATPOWER case text held in memory. `source_name` labels the
/// document in error messages ("<source_name>:<line>: <reason>") in place
/// of a file path.
grid::Case parse_matpower(std::string_view text, std::string_view source_name = "<string>");

}  // namespace dommel::io
