#pragma once
// The inverter fleet view's model: one row per inverter of the run, its state
// derived only from the mode columns the engine records, its values at the
// latest published row. Pure: no terminal, no engine.
#include "dommel/live_feed.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// The inverter models the engine builds (grid::Dynamics::ibrs, ::gfls).
enum class InverterModel : std::uint8_t { Wecc, GflAvg };

/// One inverter of the case: its device name `"<bus>_<id>"`, bus and model.
struct InverterInfo {
  std::string name = {};
  int bus = 0;
  InverterModel model = InverterModel::Wecc;
  std::string model_label = {};  ///< "WECC REGC_A/REEC_B", "GFL-AVG"
};

/// States in the order of the display table (worst first); a display order,
/// not a threshold.
enum class InverterState : std::uint8_t {
  Tripped,
  Blocked,
  Dip,
  Recover,
  CurrentLimited,
  Limited,
  Normal,
  NotRecorded,
};

[[nodiscard]] std::string_view state_word(InverterState s);

/// The mode probe kinds of `model` the state reads:
/// WECC ilim, reec_lim, regc_lim, repc_lim, reec_dip, reec_blk, reec_hold;
/// GFL-AVG rt_mode and dc_trip, and gfl_ilim at EMT only.
[[nodiscard]] std::vector<std::string_view> mode_kinds(InverterModel model, bool emt);

/// The value of mode probe `kind` at the latest row, or nothing when the
/// run did not record it.
using ModeLookup = std::optional<double> (*)(const void* ctx, std::string_view kind);

/// The state of one inverter from its recorded mode values (the display
/// table): the first that holds of tripped, blocked, dip, recover,
/// current-limited, limited; normal when every mode column of its model is
/// recorded and 0; not recorded when one is missing (`missing` names it).
[[nodiscard]] InverterState derive_state(InverterModel model, bool emt, const void* ctx,
                                         ModeLookup lookup, std::string* missing = nullptr);

/// One table row.
struct FleetRow {
  std::size_t inverter = 0;  ///< index into the inverter list
  InverterState state = InverterState::NotRecorded;
  std::string missing = {};  ///< the first mode column not recorded
  std::optional<double> p_pu = {};
  std::optional<double> q_pu = {};
  std::optional<double> v_pu = {};
};

/// The summary line: "91 inverters: 84 normal, 5 current-limited,
/// 2 tripped" (states of count 0 left out), in state order.
[[nodiscard]] std::string fleet_summary(std::span<const FleetRow> rows);

enum class FleetSort : std::uint8_t { Worst, Name, Bus, P, Q, V };
inline constexpr int kFleetSorts = 6;

/// The rows matching `filter` (a substring of the name or the bus, case
/// ignored), sorted by `sort`; Worst is the state order, then the lowest
/// terminal voltage, then the name.
[[nodiscard]] std::vector<FleetRow> sorted_rows(std::vector<FleetRow> rows,
                                                std::span<const InverterInfo> inverters,
                                                FleetSort sort, std::string_view filter);

/// The probes the fleet view adds to a run for `inv`: pe, qe, vterm and the
/// mode kinds of its model, as "<kind>(<name>)".
[[nodiscard]] std::vector<std::string> fleet_probes(const InverterInfo& inv, bool emt);

}  // namespace dommel::ui
