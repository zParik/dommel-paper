#include "dommel/protection/params.hpp"

#include "dommel/errors.hpp"
#include "dommel/stl/params.hpp"

#include "util/finite_checks.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::protection {

namespace {

constexpr std::array<std::pair<std::string_view, RelayKind>, 2> kKinds = {{
    {"generator", RelayKind::Generator},
    {"inverter", RelayKind::Inverter},
}};

void check_finite(const RelayParams& p, const std::optional<double>& v, std::string_view field) {
  if (v && !std::isfinite(*v)) {
    refuse(p, std::format("'{}' must be finite, got {}", field, *v));
  }
}

/// Row i of a pickup array and its delay array: the pickup positive and
/// finite, the delay finite and >= 0, and no earlier row (pickup, delay)
/// equal to it.
void check_row(const RelayParams& p, const std::vector<double>& pickup,
               const std::vector<double>& delay, std::size_t i, std::string_view pickup_field,
               std::string_view delay_field) {
  const double v = pickup.at(i);
  const double t = delay.at(i);
  if (!util::is_positive_finite(v)) {
    refuse(p, std::format("'{}' entries must be positive and finite, got {}", pickup_field, v));
  }
  if (!util::is_nonnegative_finite(t)) {
    refuse(p, std::format("'{}' entries must be finite and >= 0, got {}", delay_field, t));
  }
  for (std::size_t k = 0; k < i; ++k) {
    if (pickup.at(k) == v && delay.at(k) == t) {
      refuse(p, std::format("the row {} / {} s of '{}' and '{}' is listed twice", v, t,
                            pickup_field, delay_field));
    }
  }
}

/// A pickup array and its delay array: given together, nonempty, of one
/// length, and each row as check_row requires.
void check_rows(const RelayParams& p, const std::optional<std::vector<double>>& pickup,
                const std::optional<std::vector<double>>& delay, std::string_view pickup_field,
                std::string_view delay_field) {
  if (pickup.has_value() != delay.has_value()) {
    refuse(p, std::format("'{}' and '{}' are given together or not at all", pickup_field,
                          delay_field));
  }
  if (!pickup) {
    return;
  }
  if (pickup->empty() || pickup->size() != delay->size()) {
    refuse(p, std::format("'{}' and '{}' must be nonempty and of one length, got {} and {}",
                          pickup_field, delay_field, pickup->size(), delay->size()));
  }
  for (std::size_t i = 0; i < pickup->size(); ++i) {
    check_row(p, *pickup, *delay, i, pickup_field, delay_field);
  }
}

void check_kind_fields(const RelayParams& p) {
  if (p.kind == RelayKind::Generator && p.rocof_max_hz_per_s) {
    refuse(p,
           "a generator relay takes no 'rocof_max_hz_per_s' (PRC-024-3 has no RoCoF element; "
           "the RoCoF element is the inverter's, PRC-029-1 R3)");
  }
  if (p.kind == RelayKind::Generator && p.rocof_signal) {
    refuse(p,
           "a generator relay takes no 'rocof_signal' (PRC-024-3 has no RoCoF element; the RoCoF "
           "element is the inverter's, PRC-029-1 R3)");
  }
  if (p.clearance_s && p.rocof_signal != RocofSignal::BusFrequency) {
    refuse(p,
           "'clearance_s' is the clearance's end of a RoCoF element on f_bus; it needs "
           "rocof_signal = \"f_bus\"");
  }
  check_finite(p, p.clearance_s, "clearance_s");
  if (p.kind == RelayKind::Inverter && p.curve_kappa) {
    refuse(p,
           "an inverter relay takes no 'curve_kappa' (the curve elements are the generator's, "
           "PRC-024-3 Attachment 1)");
  }
  check_finite(p, p.rocof_max_hz_per_s, "rocof_max_hz_per_s");
  if (p.rocof_max_hz_per_s && !(*p.rocof_max_hz_per_s > 0.0)) {
    refuse(p, std::format("'rocof_max_hz_per_s' must be positive, got {}", *p.rocof_max_hz_per_s));
  }
  check_finite(p, p.curve_kappa, "curve_kappa");
  if (p.curve_kappa && !(*p.curve_kappa > 1.0)) {
    refuse(p, std::format("'curve_kappa' must be above 1 (the curve time grows by kappa from one "
                          "pickup to the next), got {}",
                          *p.curve_kappa));
  }
}

}  // namespace

std::string_view to_string(RelayKind k) {
  for (const auto& [name, value] : kKinds) {
    if (value == k) {
      return name;
    }
  }
  throw Error("protection::to_string: relay kind out of range");
}

std::string_view to_string(RocofSignal s) {
  return s == RocofSignal::BusFrequency ? "f_bus" : "f_meas";
}

std::optional<RelayKind> relay_kind_named(std::string_view name) {
  for (const auto& [spelling, value] : kKinds) {
    if (spelling == name) {
      return value;
    }
  }
  return std::nullopt;
}

void refuse(const RelayParams& p, std::string_view rule) {
  const std::string prefix = p.origin.empty() ? std::string() : p.origin + ": ";
  throw NetlistError(prefix + "relay on '" + p.device + "': " + std::string(rule));
}

void validate(const RelayParams& p) {
  if (p.device.empty()) {
    refuse(p, "a relay needs 'device', the relayed machine or inverter \"<bus>_<id>\"");
  }
  if (p.bus <= 0) {
    refuse(p, std::format("'bus' must be a positive bus number (the measurement location"
                          "), got {}",
                          p.bus));
  }
  check_finite(p, p.breaker_time_s, "breaker_time_s");
  if (p.breaker_time_s && *p.breaker_time_s < 0.0) {
    refuse(p, std::format("'breaker_time_s' must be >= 0, got {}", *p.breaker_time_s));
  }
  check_rows(p, p.under_pu, p.under_s, "under_pu", "under_s");
  check_rows(p, p.over_pu, p.over_s, "over_pu", "over_s");
  check_rows(p, p.f_under_hz, p.f_under_s, "f_under_hz", "f_under_s");
  check_rows(p, p.f_over_hz, p.f_over_s, "f_over_hz", "f_over_s");
  check_kind_fields(p);
  for (const stl::Fault& f : p.faults) {
    if (!util::is_nonnegative_finite(f.t_on_s) || std::isnan(f.t_off_s) || f.t_off_s < f.t_on_s) {
      refuse(p, std::format("a fault needs 0 <= t_on <= t_off, t_on finite, got [{}, {}] s",
                            f.t_on_s, f.t_off_s));
    }
  }
}

}  // namespace dommel::protection
