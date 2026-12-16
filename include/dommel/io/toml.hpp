#pragma once

#include "dommel/emt/simulator.hpp"
#include "dommel/netlist.hpp"

#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::io {

/// A parsed simulation case: the netlist, its run options, the probe specs
/// to record (e.g. "v(c)", "i(L)"), in the order they appeared in the
/// `[output]` section's `probes` array, and the `[simulation]` table's
/// `steady_state_hz`: when set, the run starts from
/// `emt::Simulator::set_steady_state(*steady_state_hz)`; when absent, from
/// the zero state.
struct Case {
  Netlist netlist;
  emt::Options options;
  std::vector<std::string> probes;
  std::optional<double> steady_state_hz;
};

/// Reads and parses a TOML case file (schema: `[simulation]`, `[[element]]`,
/// `[output]`; the reader's tests and the example cases pin the exact
/// shape). Throws `NetlistError` with message "<file>:<line>: <reason>" for
/// any syntax error, unknown key, wrong-typed value or invalid netlist
/// parameter.
Case read_toml(const std::filesystem::path& path);

/// Parses TOML case text held in memory. `source_name` labels the document
/// in error messages (as "<source_name>:<line>: <reason>") in place of a
/// file path.
Case parse_toml(std::string_view text, std::string_view source_name = "<string>");

}  // namespace dommel::io
