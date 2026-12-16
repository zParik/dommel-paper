#pragma once

#include "dommel/control/params.hpp"

#include <optional>
#include <string>
#include <vector>

namespace dommel::grid {

/// A GENROU machine record (PSS/E GENROU; see src/devices/genrou.hpp), per
/// unit on the machine base. `bus`/`id` name the case generator it models
/// (machine name "<bus>_<id>"). `mbase` [MVA] is the machine base; absent,
/// the case generator's own `Generator::mbase` (e.g. the PSS/E RAW MBASE)
/// is used. H [MW s/MVA]; D pu power per pu speed deviation; time
/// constants [s]; S10, S12 the saturation factors S(1.0), S(1.2).
struct MachineDynamics {
  int bus = 0;
  std::string id;
  std::optional<double> mbase;
  double H = 0.0, D = 0.0, Ra = 0.0, Xd = 0.0, Xq = 0.0, Xdp = 0.0, Xqp = 0.0, Xdpp = 0.0, Xl = 0.0,
         Td0p = 0.0, Td0pp = 0.0, Tq0p = 0.0, Tq0pp = 0.0, S10 = 0.0, S12 = 0.0;
};

/// A SEXS exciter on the machine `bus`/`id`.
struct ExciterDynamics {
  int bus = 0;
  std::string id;
  control::SexsParams sexs;
};

/// A governor (control::GovernorParams) on the machine `bus`/`id`.
struct GovernorDynamics {
  int bus = 0;
  std::string id;
  control::GovernorParams params;
};

/// An IEEEST stabiliser on the machine `bus`/`id` (its output feeds that
/// machine's SEXS exciter, which must exist).
struct StabiliserDynamics {
  int bus = 0;
  std::string id;
  control::IeeestParams ieeest;
};

/// A WECC generic inverter on the generator `bus`/`id` (REGC_A, REEC_B or
/// REEC_D, optional REPC_A, PLL; src/devices/wecc_ibr.hpp). `mbase` [MVA] absent:
/// the case generator's own MBASE. Per unit on that base. `tvm` [s], the
/// terminal-voltage measurement lag (control::WeccIbrParams::tvm_s), absent:
/// none.
struct IbrDynamics {
  int bus = 0;
  std::string id;
  std::optional<double> mbase;
  std::optional<double> tvm;
  control::RegcAParams regc;
  control::ReecBParams reec;                   // REEC_B, or REEC_D's shared parameters
  std::optional<control::ReecDParams> reec_d;  // present: [ibr.reec_d]
  std::optional<control::RepcAParams> repc;
  control::PllParams pll;
};

/// A GFL-AVG inverter on the generator `bus`/`id`,
/// from an [[ibr_gfl]] record. `mbase` [MVA] absent: the case generator's
/// own MBASE. `origin` is the record's "<file>:<line>" (empty for a record
/// built in code); who() begins every refusal of the record.
struct GflDynamics {
  int bus = 0;
  std::string id;
  std::string origin;
  std::optional<double> mbase;
  control::GflParams params;

  [[nodiscard]] std::string who() const {
    return (origin.empty() ? std::string() : origin + ": ") + "ibr_gfl at bus " +
           std::to_string(bus) + " id '" + id + "'";
  }
};

/// The dynamic data of a grid case (a dynamics.toml): at most one record of
/// each role per machine; every control record's machine has a machine
/// record (io::read_dynamics checks both). A generator has a [[machine]]
/// record, an [[ibr]] record or an [[ibr_gfl]] record, never two of them.
struct Dynamics {
  std::vector<MachineDynamics> machines;
  std::vector<ExciterDynamics> exciters;
  std::vector<GovernorDynamics> governors;
  std::vector<StabiliserDynamics> stabilisers;
  std::vector<IbrDynamics> ibrs;
  std::vector<GflDynamics> gfls;
};

}  // namespace dommel::grid
