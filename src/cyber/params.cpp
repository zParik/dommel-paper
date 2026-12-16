#include "dommel/cyber/params.hpp"

#include "dommel/errors.hpp"

#include "cyber/signals.hpp"

#include <array>
#include <cstddef>
#include <format>
#include <optional>
#include <string_view>

namespace dommel::cyber {

std::string_view to_string(Class c) {
  switch (c) {
    case Class::Bias:
      return "bias";
    case Class::Ramp:
      return "ramp";
    case Class::Replay:
      return "replay";
    case Class::SetPoint:
      return "set_point";
    case Class::Parameter:
      return "parameter";
    case Class::Delay:
      return "delay";
  }
  throw Error("cyber::to_string: unreachable Class value");
}

std::string_view to_string(Signal s) {
  static constexpr auto kNames = std::to_array<std::string_view>(
      {"vt",        "p",        "q",          "freq",     "pref",       "qext",
       "ipcmd",     "iqcmd",    "plant_pref", "qref",     "vt_exc",     "efd",
       "vref",      "gov_pref", "gfl_vdc",    "gfl_ip",   "gfl_iq",     "gfl_vd",
       "gfl_vq",    "gfl_p",    "gfl_q",      "gfl_vm",   "gfl_pll_vq", "gfl_ipcmd",
       "gfl_iqcmd", "gfl_md",   "gfl_mq",     "gfl_pref", "gfl_qref",   "gfl_vdc_ref"});
  static_assert(kNames.size() == kSignalCount);
  const auto i = static_cast<std::size_t>(s);
  if (i >= kNames.size()) {
    throw Error("cyber::to_string: unreachable Signal value");
  }
  return kNames.at(i);
}

std::optional<Class> class_named(std::string_view name) {
  for (std::size_t i = 0; i <= static_cast<std::size_t>(Class::Delay); ++i) {
    const auto c = static_cast<Class>(i);
    if (to_string(c) == name) {
      return c;
    }
  }
  return std::nullopt;
}

std::optional<Signal> signal_named(std::string_view name) {
  for (std::size_t i = 0; i < kSignalCount; ++i) {
    const auto s = static_cast<Signal>(i);
    if (to_string(s) == name) {
      return s;
    }
  }
  return std::nullopt;
}

std::string describe(const Params& p) {
  const std::string what =
      p.signal ? std::string(to_string(*p.signal)) : p.parameter.value_or(std::string());
  if (p.cls == Class::Delay) {
    if (!p.tau_s) {
      throw Error("cyber::describe: delay perturbation '" + p.name + "' has no tau");
    }
    return std::format("{} {} {} {} s", to_string(p.cls), what, p.device, *p.tau_s);
  }
  return std::format("{} {} {} {:+}", to_string(p.cls), what, p.device, p.magnitude);
}

}  // namespace dommel::cyber
