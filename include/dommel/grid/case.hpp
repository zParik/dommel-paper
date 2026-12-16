#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace dommel::grid {

/// MATPOWER/PSS-E bus type codes (the values match both formats directly).
enum class BusType : std::uint8_t { PQ = 1, PV = 2, Slack = 3, Isolated = 4 };

/// A network bus, per unit on `Case::base_mva`.
///
/// `pd`/`qd` are an **informational copy** of the source file's bus-level
/// load (e.g. a MATPOWER bus row's `Pd`/`Qd` columns): every reader also
/// emits an equivalent entry in `Case::loads`, which is the single
/// authoritative load source for every consumer (power flow, the
/// three-phase builder, ...). `pd`/`qd` exist so the original source
/// values stay inspectable, but must never be added to a bus's power
/// injection -- doing so would double the load, since `Case::loads`
/// already carries it.
///
/// `gs`/`bs` are the bus's fixed shunt (admittance to ground) and have no
/// counterpart elsewhere in `Case`: they are read directly off `Bus` by
/// every consumer.
struct Bus {
  int number;
  std::string name;
  BusType type;
  double base_kv;
  double vm;
  double va_deg;
  double pd;
  double qd;
  double gs;
  double bs;
};

/// A generator attached to a bus. `mbase` is the machine's own MVA base
/// (not divided by `Case::base_mva`); `pg`/`qg` are per unit on
/// `Case::base_mva`, and so are `qmax`/`qmin`, the reactive output limits
/// (MATPOWER `QMAX`/`QMIN`, PSS/E `QT`/`QB`; `qmax == qmin` is a fixed-output
/// generator, PSS/E-30.1 POM section 4.1.1.4). `grid::validate` requires
/// `qmax >= qmin`.
///
/// `reg_bus` is the bus whose voltage the generator regulates (PSS/E IREG):
/// 0 for its own bus. `wind_mode` is PSS/E's wind control mode WMOD, 0 for a
/// conventional machine. Both are recorded, not interpreted: a case whose
/// operating point is its own stored state does
/// not re-solve them, and `pf::solve` refuses an in-service generator with
/// a remote `reg_bus` or a nonzero `wind_mode` at a voltage-controlled bus,
/// since it models neither.
struct Generator {
  int bus;
  std::string id;
  double pg;
  double qg;
  double qmax;
  double qmin;
  double vg;
  double mbase;
  bool in_service;
  int reg_bus = 0;
  int wind_mode = 0;
};

/// A branch (line or two-winding transformer), per unit on `Case::base_mva`.
/// `tap == 1` with `is_transformer == false` for an ordinary line; a
/// transformer keeps `is_transformer == true` even when its tap ratio is
/// exactly 1 (a source ratio of exactly 0 is what marks "not a
/// transformer").
struct Branch {
  int from;
  int to;
  std::string id;
  double r;
  double x;
  double b;
  double tap;
  bool in_service;
  bool is_transformer;
};

/// A ZIP load: constant power (`p`, `q`), constant current (`ip`, `iq`) and
/// constant admittance (`yp`, `yq`) components, all power consumed by the
/// load (positive = the load draws P or Q from the bus), per unit on the
/// system base `Case::base_mva`, at 1 pu voltage. A source format that only carries
/// constant power (MATPOWER) leaves `ip`, `iq`, `yp`, `yq` at zero.
///
/// `Case::loads` is the single authoritative source of load for every
/// consumer of a `Case`: see the comment on `Bus::pd`/`Bus::qd`.
struct Load {
  int bus;
  std::string id;
  double p;
  double q;
  double ip;
  double iq;
  double yp;
  double yq;
  bool in_service;
};

/// How far, in `Branch::tap` units, a ratio may lie from a tap position and
/// still be that position: half a unit of the fifth decimal PSS/E RAW writes
/// ratios with (cases/ieee39/39bus.raw's 0.97143 is 1.4e-6 from its grid
/// position 0.8 + 3 (0.4 / 7)).
inline constexpr double kTapGridTol = 5e-6;

/// An enabled automatic voltage control of a two-winding transformer's
/// winding-1 ratio (PSS/E `COD1 = 1`). Only
/// winding 1 (the branch's `from` side) is adjustable, so the control moves
/// `Branch::tap` over the `positions` evenly spaced ratios from `tap_lo` to
/// `tap_hi` (in `Branch::tap` units: `RMI1 / WINDV2` and `RMA1 / WINDV2`)
/// to hold the voltage of bus `controlled_bus` inside `[vm_lo, vm_hi]` pu.
/// `position0` is the case ratio's 0-based position on that grid.
/// `on_winding1_side` records which side of the transformer the controlled
/// bus is on (PSS/E `CONT1`'s side semantics): raising the ratio raises the
/// voltage on the winding-1 side and lowers it on the winding-2 side.
/// `source` is `"<file>:<line>"` of the record that enabled the control,
/// for error messages.
struct TapControl {
  std::size_t branch;
  int controlled_bus;
  bool on_winding1_side;
  double vm_lo;
  double vm_hi;
  double tap_lo;
  double tap_hi;
  int positions;
  int position0;
  std::string source;
};

/// A power-flow case, entirely in per unit on `base_mva`.
struct Case {
  double base_mva = 100.0;
  double f_hz = 60.0;
  std::vector<Bus> buses;
  std::vector<Generator> generators;
  std::vector<Branch> branches;
  /// The single authoritative load source (see `Bus::pd`/`Bus::qd`'s
  /// comment). Bus shunts (`Bus::gs`/`Bus::bs`) are not loads and are not
  /// duplicated here.
  std::vector<Load> loads;
  /// Enabled transformer voltage controls; whether the power flow acts on
  /// them is a solve option (`pf::Options::tap_adjustment`).
  std::vector<TapControl> tap_controls;

  /// Index of the bus numbered `number` into `buses`. Throws `NetlistError`
  /// if no such bus exists.
  [[nodiscard]] std::size_t bus_index(int number) const;
};

/// Whether `branch` is part of the network equations: in service, with
/// neither end bus isolated (`BusType::Isolated`). An in-service branch to
/// an isolated bus is out of service in effect (MATPOWER's convention), in
/// the power flow and the three-phase builder alike. Throws `NetlistError`
/// if an end bus is not in `c`.
[[nodiscard]] bool branch_active(const Case& c, const Branch& branch);

/// Validates a case's structure: bus numbers are unique; every
/// generator/branch/load bus reference resolves to a bus in the case;
/// every bus's base kV is positive and every numeric field is finite; and,
/// treating active branches (`branch_active`: in service, neither end bus
/// isolated) as edges over the buses, every connected
/// component (island) that contains at least one non-isolated bus has
/// exactly one slack bus. Each tap control must name a transformer branch
/// and an existing controlled bus, with `vm_lo < vm_hi`, `tap_lo < tap_hi`,
/// `positions` in [2, 9999], `position0` one of them and the transformer's
/// `Branch::tap` within `kTapGridTol` of that position's ratio; a control on an
/// active transformer must control a non-isolated bus in the transformer's
/// island; a branch carries at most one control, and controls of one bus
/// share one band. Throws `NetlistError` describing the first violation
/// found.
void validate(const Case& case_to_check);

}  // namespace dommel::grid
