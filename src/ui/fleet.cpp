#include "ui/fleet.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <format>
#include <stdexcept>
#include <utility>

namespace dommel::ui {

namespace {

constexpr std::array<std::string_view, 7> kWeccModes = {
    "ilim", "reec_lim", "regc_lim", "repc_lim", "reec_dip", "reec_blk", "reec_hold"};
constexpr std::string_view kGflRtMode = "rt_mode";
constexpr std::string_view kGflDcTrip = "dc_trip";
constexpr std::string_view kGflIlim = "gfl_ilim";
// rt_mode's values (GFL-AVG probes): 0 normal, 1 dip,
// 2 recover.
constexpr double kRtDip = 1.0;
constexpr double kRtRecover = 2.0;

bool on(const void* ctx, ModeLookup lookup, std::string_view kind) {
  const std::optional<double> v = lookup(ctx, kind);
  return v && *v != 0.0;
}

InverterState wecc_state(const void* ctx, ModeLookup lookup) {
  if (on(ctx, lookup, "reec_blk")) {
    return InverterState::Blocked;
  }
  if (on(ctx, lookup, "reec_dip")) {
    return InverterState::Dip;
  }
  if (on(ctx, lookup, "ilim")) {
    return InverterState::CurrentLimited;
  }
  for (const std::string_view k : {"reec_lim", "regc_lim", "repc_lim", "reec_hold"}) {
    if (on(ctx, lookup, k)) {
      return InverterState::Limited;
    }
  }
  return InverterState::Normal;
}

InverterState gfl_state(bool emt, const void* ctx, ModeLookup lookup) {
  if (on(ctx, lookup, kGflDcTrip)) {
    return InverterState::Tripped;
  }
  const std::optional<double> mode = lookup(ctx, kGflRtMode);
  if (mode && *mode == kRtDip) {
    return InverterState::Dip;
  }
  if (mode && *mode == kRtRecover) {
    return InverterState::Recover;
  }
  if (emt && on(ctx, lookup, kGflIlim)) {
    return InverterState::CurrentLimited;
  }
  return InverterState::Normal;
}

std::string lowered(std::string_view s) {
  std::string out(s);
  std::ranges::transform(out, out.begin(),
                         [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return out;
}

// Missing values sort last in either direction.
bool less_opt(const std::optional<double>& a, const std::optional<double>& b) {
  if (a && b) {
    return *a < *b;
  }
  return a.has_value() && !b.has_value();
}

}  // namespace

std::string_view state_word(InverterState s) {
  switch (s) {
    case InverterState::Tripped:
      return "tripped";
    case InverterState::Blocked:
      return "blocked";
    case InverterState::Dip:
      return "dip";
    case InverterState::Recover:
      return "recover";
    case InverterState::CurrentLimited:
      return "current-limited";
    case InverterState::Limited:
      return "limited";
    case InverterState::Normal:
      return "normal";
    case InverterState::NotRecorded:
      return "not recorded";
  }
  throw std::logic_error("state_word: state out of range");
}

std::vector<std::string_view> mode_kinds(InverterModel model, bool emt) {
  if (model == InverterModel::Wecc) {
    return {kWeccModes.begin(), kWeccModes.end()};
  }
  std::vector<std::string_view> out = {kGflRtMode, kGflDcTrip};
  if (emt) {
    out.push_back(kGflIlim);
  }
  return out;
}

InverterState derive_state(InverterModel model, bool emt, const void* ctx, ModeLookup lookup,
                           std::string* missing) {
  // A state that a recorded flag sets holds even when another column is
  // missing; only "normal" needs every column.
  const InverterState s =
      model == InverterModel::Wecc ? wecc_state(ctx, lookup) : gfl_state(emt, ctx, lookup);
  if (s != InverterState::Normal) {
    return s;
  }
  for (const std::string_view k : mode_kinds(model, emt)) {
    if (!lookup(ctx, k)) {
      if (missing != nullptr) {
        *missing = std::string(k);
      }
      return InverterState::NotRecorded;
    }
  }
  return InverterState::Normal;
}

std::string fleet_summary(std::span<const FleetRow> rows) {
  std::string out = std::format("{} inverters", rows.size());
  std::string sep = ": ";
  for (int s = 0; s <= static_cast<int>(InverterState::NotRecorded); ++s) {
    const auto state = static_cast<InverterState>(s);
    const auto n = std::ranges::count(rows, state, &FleetRow::state);
    if (n > 0) {
      out += std::format("{}{} {}", sep, n, state_word(state));
      sep = ", ";
    }
  }
  return out;
}

std::vector<FleetRow> sorted_rows(std::vector<FleetRow> rows,
                                  std::span<const InverterInfo> inverters, FleetSort sort,
                                  std::string_view filter) {
  const std::string want = lowered(filter);
  if (!want.empty()) {
    std::erase_if(rows, [&](const FleetRow& r) {
      const InverterInfo& inv = inverters[r.inverter];
      return lowered(inv.name).find(want) == std::string::npos &&
             std::to_string(inv.bus).find(want) == std::string::npos;
    });
  }
  const auto name_of = [&](const FleetRow& r) -> const std::string& {
    return inverters[r.inverter].name;
  };
  std::ranges::stable_sort(rows, [&](const FleetRow& a, const FleetRow& b) {
    switch (sort) {
      case FleetSort::Worst:
        if (a.state != b.state) {
          return a.state < b.state;
        }
        if (a.v_pu != b.v_pu) {
          return less_opt(a.v_pu, b.v_pu);
        }
        return name_of(a) < name_of(b);
      case FleetSort::Name:
        return name_of(a) < name_of(b);
      case FleetSort::Bus:
        return inverters[a.inverter].bus < inverters[b.inverter].bus;
      case FleetSort::P:
        return less_opt(a.p_pu, b.p_pu);
      case FleetSort::Q:
        return less_opt(a.q_pu, b.q_pu);
      case FleetSort::V:
        return less_opt(a.v_pu, b.v_pu);
    }
    return false;
  });
  return rows;
}

std::vector<std::string> fleet_probes(const InverterInfo& inv, bool emt) {
  std::vector<std::string> out;
  for (const std::string_view k : {"pe", "qe", "vterm"}) {
    out.push_back(std::format("{}({})", k, inv.name));
  }
  for (const std::string_view k : mode_kinds(inv.model, emt)) {
    out.push_back(std::format("{}({})", k, inv.name));
  }
  return out;
}

}  // namespace dommel::ui
