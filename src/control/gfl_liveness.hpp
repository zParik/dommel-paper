#pragma once

// The attack surface of one GFL-AVG inverter:
// the controller settings a parameter change may name, each with the rule
// that says when it is dead (no step of the chain, the PLL or the delay
// ring reads it under the record's modes), the fields that are refused as
// plant or as bases, and the signals a tap may act on with their own dead
// rules. One table beside the chain (src/control/gfl_chain.hpp), as
// control/wecc_liveness.hpp is beside the WECC chain;
// the injector layer (src/cyber/target.hpp) refuses with the reasons given
// here, and a unit test checks the table against the chain's own step.

#include "dommel/control/params.hpp"

#include "control/wecc_liveness.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>

namespace dommel::control {

/// How a change of the field acts: on that field alone, or (current.lf_est)
/// as the controller's estimate of L_f, which scales Kpc and
/// Xh together.
enum class GflFieldKind : std::uint8_t { Plain, LfEstimate };

struct GflField {
  std::string_view name;  ///< the member path: "current.kpc", "rt.vrt2", "pll.kp"
  FieldRole role;
  GflFieldKind kind;
  /// The field in `p`, or null when its block is absent from `p` (then
  /// dead() names that first).
  double* (*ref)(GflParams& p);
  /// Empty when the field is live under `p`; else why it is dead.
  std::optional<std::string> (*dead)(const GflParams& p);
};

/// Every controller setting that a parameter change can name.
[[nodiscard]] std::span<const GflField> gfl_fields();
/// The field named `name`, or nullptr.
[[nodiscard]] const GflField* find_gfl_field(std::string_view name);
/// Whether `f` is a field of the fast loop (current.*: the current PI, its
/// measurement and feedforward lags, the decoupling), which only EMT steps:
/// the RMS form holds it at its quasi-steady state i = i* and runs no
/// recursion of it
/// (the rule per fidelity).
[[nodiscard]] bool is_fast_loop(const GflField& f);
/// Why `name` is not a channel when it names a plant value or a base of the
/// record; empty for any other name.
[[nodiscard]] std::optional<std::string> gfl_non_channel(std::string_view name);
/// The value of `f` in `p` (for lf_est: Xh). `Error` when `f`'s block is
/// absent from `p`.
[[nodiscard]] double gfl_field_value(const GflField& f, const GflParams& p);
/// `p` with field `f` multiplied by `factor` (for lf_est, Kpc and Xh both).
/// `Error` when `f`'s block is absent from `p`.
[[nodiscard]] GflParams scaled_gfl_field(const GflField& f, const GflParams& p, double factor);

/// The chain's signals a tap can act on, the index of each
/// in the inverter's tap span. gfl_pll_vq is the PLL's input, which the
/// store applies; the chain applies the rest.
enum class GflSignal : std::uint8_t {
  Vdc,
  Ip,
  Iq,
  Vd,
  Vq,
  P,
  Q,
  Vm,
  PllVq,
  Ipcmd,
  Iqcmd,
  Md,
  Mq,
  Pref,
  Qref,
  VdcRef
};
inline constexpr std::size_t kGflSignals = static_cast<std::size_t>(GflSignal::VdcRef) + 1;

/// The index of `s` in a tap span or in GflChainState::x.
[[nodiscard]] constexpr std::size_t gfl_index(GflSignal s) {
  return static_cast<std::size_t>(s);
}

/// Whether `s` is a reference (P_ref, Q_ref, V_dc,ref), which takes an
/// offset only.
[[nodiscard]] constexpr bool is_reference(GflSignal s) {
  return s == GflSignal::Pref || s == GflSignal::Qref || s == GflSignal::VdcRef;
}

/// Empty when the chain's step (or the PLL, for gfl_pll_vq) reads `s` under
/// `p`'s modes; else why it does not.
[[nodiscard]] std::optional<std::string> dead_gfl_signal(GflSignal s, const GflParams& p);

}  // namespace dommel::control
