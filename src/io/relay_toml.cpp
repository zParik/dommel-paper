#include "io/relay_toml.hpp"

#include "dommel/protection/params.hpp"

#include "io/toml_fields.hpp"
#include <toml++/toml.hpp>

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::io::detail {

namespace {

constexpr Choices<protection::RelayKind, 2> kKinds = {{
    {"generator", protection::RelayKind::Generator},
    {"inverter", protection::RelayKind::Inverter},
}};
/// The RoCoF element's signal.
constexpr Choices<protection::RocofSignal, 2> kRocofSignals = {{
    {"f_meas", protection::RocofSignal::DeviceFrequency},
    {"f_bus", protection::RocofSignal::BusFrequency},
}};

std::optional<std::vector<double>> numbers_opt(Fields& f, const toml::table& t,
                                               std::string_view key) {
  if (!t.contains(key)) {
    return std::nullopt;
  }
  return f.number_array(key);
}

}  // namespace

protection::RelayParams read_relay(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "relay");
  protection::RelayParams p;
  p.origin = source_origin(t.source(), source_name);
  p.device = f.string("device");
  f.set_context("relay on '" + p.device + "'");
  p.kind = f.choice("kind", kKinds);
  p.bus = f.int32("bus");
  p.breaker_time_s = f.number_opt("breaker_time_s");
  p.under_pu = numbers_opt(f, t, "under_pu");
  p.under_s = numbers_opt(f, t, "under_s");
  p.over_pu = numbers_opt(f, t, "over_pu");
  p.over_s = numbers_opt(f, t, "over_s");
  p.f_under_hz = numbers_opt(f, t, "f_under_hz");
  p.f_under_s = numbers_opt(f, t, "f_under_s");
  p.f_over_hz = numbers_opt(f, t, "f_over_hz");
  p.f_over_s = numbers_opt(f, t, "f_over_s");
  p.rocof_max_hz_per_s = f.number_opt("rocof_max_hz_per_s");
  if (t.contains("rocof_signal")) {
    p.rocof_signal = f.choice("rocof_signal", kRocofSignals);
  }
  p.clearance_s = f.number_opt("clearance_s");
  p.curve_kappa = f.number_opt("curve_kappa");
  f.finish();
  protection::validate(p);
  return p;
}

std::optional<GeneratorName> generator_named(std::string_view device) {
  const std::size_t cut = device.find('_');
  const std::string_view bus =
      cut == std::string_view::npos ? std::string_view() : device.substr(0, cut);
  const bool digits =
      !bus.empty() && bus.size() <= 9 && bus.front() != '0' &&
      std::ranges::all_of(bus, [](char c) { return std::isdigit(static_cast<unsigned char>(c)); });
  if (!digits || cut + 1 >= device.size()) {
    return std::nullopt;
  }
  int number = 0;
  for (const char c : bus) {
    number = (number * 10) + (c - '0');
  }
  return GeneratorName{.bus = number, .id = std::string(device.substr(cut + 1))};
}

GeneratorName generator_of(const protection::RelayParams& p) {
  std::optional<GeneratorName> g = generator_named(p.device);
  if (!g) {
    protection::refuse(p,
                       "'device' must name a generator as \"<bus>_<id>\" (the builders' device "
                       "name, e.g. \"2_1\")");
  }
  return std::move(*g);
}

}  // namespace dommel::io::detail
