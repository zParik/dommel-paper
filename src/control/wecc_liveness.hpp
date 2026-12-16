#pragma once

// The real-valued parameters of one WECC inverter (REGC_A, REEC_B, REEC_D's
// added fields, REPC_A, the measurement lag and the PLL;
// include/dommel/control/params.hpp) and, for each, whether a change of it
// reaches the inverter's output current under that inverter's flags and
// parameters. The liveness rule is derived from each block's step
// (src/control/regc_a.cpp, reec_b.cpp, reec_d.cpp, repc_a.cpp;
// src/devices/wecc_chain.cpp) and kept here, in
// one place beside the blocks. A dead field changes nothing at any state, so
// a parameter change of it would be an axis searched in vain; the injector
// layer (src/cyber/target.hpp) refuses it with the reason given here. A unit
// test checks the table against the blocks' own steps. The rules for the
// chain's taps live here too and share the field gates' predicates.

#include "dommel/control/params.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <variant>

namespace dommel::control {

/// How a field enters its block: a pole's time constant (a lag, a filter, a
/// lead-lag's denominator), a zero's (a lead-lag's numerator), or anything
/// else (a gain, a limit, a threshold, a rate). The liveness rule bounds the
/// first two.
enum class FieldRole : std::uint8_t { Pole, Zero, Other };

/// The operating facts a liveness decision may need besides the record: the
/// sign of REGC_A's initial reactive current, which chooses which of its
/// recovery rate limits acts (src/control/regc_a.cpp, iq_spec).
struct InverterStart {
  double iq0_pu = 0.0;
};

/// Where a field sits: a member of one of the blocks' records or of the
/// inverter's own record (tvm_s).
using FieldMember =
    std::variant<double RegcAParams::*, double ReecBParams::*, double ReecDParams::*,
                 double RepcAParams::*, double PllParams::*, double WeccIbrParams::*>;

struct WeccField {
  std::string_view name;  ///< the member path in WeccIbrParams: "reec.kqv", "tvm_s"
  FieldRole role;
  FieldMember member;
  /// Empty when the field is live under `p`; else why it is dead. A field of
  /// an absent block is dead for that reason first.
  std::optional<std::string> (*dead)(const WeccIbrParams& p, InverterStart start);
};

/// Every real-valued field of a WECC inverter that a parameter change can
/// name (the mbase, voltage and frequency ratings are not parameters of the
/// controls and are not listed).
[[nodiscard]] std::span<const WeccField> wecc_fields();

/// The field named `name`, or nullptr.
[[nodiscard]] const WeccField* find_wecc_field(std::string_view name);

/// The value of `f` in `p`, and `p` with it set to `value`. `Error` for a
/// REPC_A field of an inverter without REPC_A (dead() names that first).
[[nodiscard]] double field_value(const WeccField& f, const WeccIbrParams& p);
void set_field(const WeccField& f, WeccIbrParams& p, double value);

/// The chain's signals a tap can act on, in cyber::Signal's order.
/// The index of each in the chain's tap span (devices::WeccChain::step).
enum class ChainSignal : std::uint8_t { Vt, P, Q, Freq, Pref, Qext, Ipcmd, Iqcmd, PlantPref, Qref };
inline constexpr std::size_t kChainSignals = static_cast<std::size_t>(ChainSignal::Qref) + 1;

/// Empty when the chain's step reads `s` on a path that reaches the output
/// current under `p`'s flags; else why it does not. The rules share their
/// predicates with the field table's.
[[nodiscard]] std::optional<std::string> dead_chain_signal(ChainSignal s, const WeccIbrParams& p);

/// The deadband rule of an additive offset:
/// an offset m on `s` with m in [lo, hi] (a
/// bias, or a ramp, whose values run from 0 to its end value) when every
/// live reader of `s` is one deadband of REPC_A, that the
/// offset shifts by g m with g lo and g hi inside the band (a set-point on
/// a reference is the offset r + m too). The band holds
/// 0 and is convex, so it holds every offset of the range: at the steady
/// state the tap acts on nothing. Then the reason, naming the band; empty
/// otherwise, and when `s` is dead by dead_chain_signal (refused by that
/// rule's own reason) or has another reader. A delay and a replay are not
/// offsets of a size, and this rule does not judge them.
[[nodiscard]] std::optional<std::string> offset_held_by_deadband(ChainSignal s,
                                                                 const WeccIbrParams& p, double lo,
                                                                 double hi);

}  // namespace dommel::control
