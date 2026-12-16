#pragma once

#include "dommel/build/three_phase.hpp"
#include "dommel/build/tile.hpp"
#include "dommel/cyber/params.hpp"
#include "dommel/emt/simulator.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/pf/power_flow.hpp"
#include "dommel/protection/params.hpp"
#include "dommel/rms/simulator.hpp"
#include "dommel/rt/config.hpp"
#include "dommel/stl/params.hpp"

#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::io {

/// A grid case file (case.toml): the network and dynamics it names, run
/// options, power-flow options, builder options (loads, events) and probes.
struct GridCase {
  grid::Case network;
  /// Absent when `[case]` has no `dynamics` (generators are then built as
  /// ideal sources).
  std::optional<grid::Dynamics> dynamics;
  emt::Options options;
  /// From `[rms]`: the options of a run at RMS fidelity,
  /// its own `dt` and `stator_dc_terms` with the
  /// `[simulation]` table's `t_end`, `backend`, `cda` and `record_every`,
  /// so one case carries both fidelities. Absent when the case has no such
  /// table; `dommel run --fidelity rms` then refuses the case.
  std::optional<rms::Options> rms;
  /// From `[power_flow]`; defaults when the table is absent.
  pf::Options power_flow;
  /// From `[power_flow]`'s `operating_point = "case"`: the case's operating
  /// point is its own stored state (pf::case_state),
  /// not solved again, and the stored state's largest residual may not
  /// exceed this value [pu on the system base] (`max_mismatch_pu`,
  /// required then). Absent: pf::solve finds the operating point.
  std::optional<double> case_state_max_mismatch_pu;
  /// From `[power_flow.print_precision]` with `operating_point = "case"`:
  /// the network file's printed precision, which sets each bus's residual
  /// bound (pf::Solution::residual_bound_pu) and from it a governor's
  /// initial tolerance below its lower limit.
  /// Absent: no bound, and no tolerance.
  std::optional<pf::PrintPrecision> case_state_print;
  build::Options build;
  std::vector<std::string> probes;
  /// From `[realtime]`; absent when the case has no such table.
  std::optional<rt::RealtimeConfig> realtime;
  /// One per `[[external]]` table, in file order; its record (exports and
  /// imports) is the entry of `build.externals` at the same index.
  std::vector<rt::ExternalSpec> externals;
  /// One per `[[perturbation]]` table, in file order: the injectors
  /// io::make_simulator and io::make_rms_simulator add to the run.
  /// Each record's `origin` is its table's
  /// "<file>:<line>", which begins every refusal of it, the ones the
  /// simulators' prepare() raises included.
  std::vector<cyber::Params> perturbations;
  /// One per `[[specification]]` table, in file order: the monitors
  /// io::make_simulator and io::make_rms_simulator add to the run,
  /// each with its table's origin. Their
  /// `faults` are filled from `build.events` when the simulator is made.
  std::vector<stl::Params> specifications;
  /// One per `[[relay]]` table, in file order: the relays io::make_simulator
  /// and io::make_rms_simulator add to the run,
  /// each with its table's origin; each device is also an entry of
  /// `build.relayed`, so the builder gives it its breaker. Their `faults` are
  /// filled from `build.events` when the simulator is made.
  std::vector<protection::RelayParams> relays;
  /// "<file>:<line>" of the `[simulation]` table, which every grid case
  /// has: where a refusal of the case's steps as a whole points when no
  /// record of the case is to blame (io::paired_step on a case without
  /// `[rms]`). Empty for a GridCase built in code.
  std::string simulation_origin;
  /// From `[tiling]`; absent when the case has no such table. `network`,
  /// `dynamics`, events and probes stay those of the base case: the
  /// pipeline (io::prepare_grid_case, io::apply_tiling) tiles them.
  std::optional<build::TileSpec> tiling;
  /// The `[tiling]` io::apply_tiling applied: `network` and `dynamics` are
  /// then the tiled ones. Kept for the run manifest, which must record a
  /// size the command line chose (`dommel run --tiling`).
  std::optional<build::TileSpec> applied_tiling;
  /// The files the case was read from, in the order a config hash covers
  /// them: the case file itself (read_grid_case only), the network, the
  /// dynamics when named, then each `[[external]]` table's
  /// `controller_files` in file order. Paths as resolved, not
  /// canonicalised.
  std::vector<std::filesystem::path> source_files;
};

/// Reads a grid case file. Schema (every key strict: unknown keys, wrong
/// types and missing required keys are errors):
///
///   [case]
///   network  = "ieee9.raw"      # required; .raw (PSS/E) or .m (MATPOWER),
///                               # relative to the case file's directory
///   dynamics = "dynamics.toml"  # optional; same directory rule
///   loads_as_zip = false        # optional (build::Options::loads_as_zip)
///   f_hz = 50.0                 # optional; overrides the network file's
///                               # frequency (a PSS/E RAW file's BASFRQ;
///                               # MATPOWER has no frequency field and is
///                               # read as 60 Hz); finite and positive
///   [power_flow]                # optional
///   tap_adjustment = "lock"     # "lock" | "adjust"; required by pf::solve
///                               # when the network has enabled tap
///                               # controls (PSS/E COD1 = 1)
///   enforce_q_limits = false    # optional (pf::Options::enforce_q_limits)
///   operating_point = "solve"   # optional: "solve" (default, pf::solve)
///                               # or "case" (the network file's stored
///                               # solved state),
///                               # which requires max_mismatch_pu, a
///                               # positive bound on its residual [pu]
///   [power_flow.print_precision] # optional, with "case" only: vm_pu,
///                               # va_deg, power_pu, shunt_pu, branch_rel, each required,
///                               # positive (pf::PrintPrecision)
///   [simulation]                # required: dt, t_end; optional backend
///   dt = 50e-6                  # ("auto" | "eigen" | "klu"), cda
///   t_end = 6.0
///   record_every = 1            # optional, default 1; required with a
///                               # paced [realtime]: 0 = initial row only,
///                               # N = every Nth step
///   refine = "off"              # optional, "off" | "auto" (Options::refine)
///   [rms]                       # optional: a run at RMS fidelity
///   dt = 4.1666666666666666e-3  # required [s]: positive, finite, at most
///                               # rms::kMaxRmsStepS; t_end, backend,
///                               # cda, record_every are [simulation]'s
///   [[event]]                   # zero or more
///   type = "bus_fault"          # bus, t, r_pu, and exactly one of
///   bus = 7                     # duration [s] or cycles (duration =
///   t = 1.0                     # cycles / network f_hz)
///   duration = 0.0833333333333
///   r_pu = 1e-4
///   # type = "branch_open" | "branch_close": from, to, id (string), t
///   # type = "gen_trip": bus, id (string), t
///   [output]                    # optional
///   probes = ["speed(1_1)", "vt(7)"]
///   [realtime]                  # optional
///   mode = "paced"              # "lockstep" | "paced"; required
///   scheduling = "fifo"         # paced only, required: "normal" | "fifo"
///   priority = 80               # with "fifo" only, required: 1..99
///   cpu = 8                     # paced only, required
///   io_cpu = 9                  # paced only, optional: the I/O thread's
///                               # CPU (absent: the process's mask)
///   wait = "busy"               # paced only, required: "busy" | "sleep"
///   miss_policy = "abort"       # paced only, required: "abort" |
///                               # "catch_up" | "hold"
///   max_misses = 0              # paced only, required; 0 with "abort"
///   lock_memory = true          # paced only, required
///   trace_solves = 0            # paced only, required
///   allow_unthrottled_cpu = true  # with "fifo" only, optional opt-in
///   reply_timeout_s = 1.0       # see rt::RealtimeConfig; required iff
///                               # the case has [[external]] tables
///   [tiling]                    # optional
///   rows = 2                    # required, >= 1
///   cols = 2                    # required, >= 1
///   interface_buses = [37, 36, 32, 39]  # required: up, right, down,
///                               # left; PV or slack buses of the network
///                               # with an in-service generator
///   [[external]]                # zero or more; needs [realtime]
///   name = "exc"                # required, unique; [A-Za-z0-9_-]
///   transport = "shm"           # required: "shm" | "udp"
///   endpoint = "/dommel_exc"    # required; shm: "/<name>"; udp: the
///                               # controller's "a.b.c.d:port"
///   bind = "127.0.0.1:47111"    # udp only, required: Dommel's address
///   allow_non_loopback = false  # udp only, optional opt-in (hard
///                               # constraint 2)
///   export = ["vterm(30_G)"]    # required: device probes, 1..15
///   import = [{ signal = "efd", machine = "30_G" }]  # required, 0..16
///   controller_files = []       # required: files the controller reads
///                               # (case-relative; hashed into the run
///                               # manifest's config_hash)
///   [[perturbation]]            # zero or more (the
///   name = "b"                  # table of keys per class): required,
///                               # unique; [A-Za-z0-9_-]
///   class = "bias"              # "bias" | "ramp" | "replay" | "set_point" |
///                               # "parameter" | "delay"
///   device = "3_1"              # a machine or inverter, "<bus>_<id>"
///   signal = "pref"             # every class but parameter (cyber::Signal)
///   t0 = 0.5                    # [s] >= 0
///   duration = 0.2              # [s] > 0
///   magnitude = 0.02            # every class but delay
///   # parameter = "reec.kqv"    # parameter only; tau [s] delay only;
///   # source_start, source_length [s] replay only; rise [s] optional,
///   # bias, set_point and ramp only (the trapezoid window)
///   [[specification]]           # zero or more (the
///   name = "band"               # table of keys per template); needs [rms]
///   template = "frequency_band" # (its dt is the common grid): required,
///                               # unique; [A-Za-z0-9_-]; "frequency_band" |
///                               # "rocof" | "envelope" | "damping"
///   # t_a_s, t_b_s [s]; machines, inverters (names; default all); buses
///   # (envelope: required; damping vt_fund: default every [[ibr]] bus);
///   # f_lo_hz, f_hi_hz; rocof_max_hz_per_s, t_r_s, clearance_s (a rocof
///   # record with buses: required); under_pu, under_s,
///   # over_pu, over_s; signal ("speed_coi" | "vt_fund"), zeta_min,
///   # f_m_hz, t_w_s, eps_hz | eps_pu, t_ref_s; resolution ("common" |
///   # "native": rocof, envelope) (stl::Params)
///   [[relay]]                   # zero or more (the relay
///   device = "2_1"              # table); needs [rms] (its dt is the common
///   kind = "generator"          # grid): a relayed generator "<bus>_<id>";
///   bus = 7                     # "generator" | "inverter"; the measured bus
///                               # (the high side)
///   # breaker_time_s [s] (default 0); under_pu, under_s, over_pu, over_s,
///   # f_under_hz, f_under_s, f_over_hz, f_over_s (pickups and delays,
///   # default the PRC-024-3 or PRC-029-1 table rows); rocof_max_hz_per_s
///   # (an inverter's); curve_kappa (a generator's) (protection::RelayParams)
///
/// A `[[perturbation]]` table in a case with a `[realtime]` or an
/// `[[external]]` table is refused; every
/// other refusal of a record is the injector layer's (cyber::validate here,
/// the grid and device checks at prepare()), with the record's origin. A
/// `[[specification]]` table is refused by stl::validate here and by the
/// monitors' run checks at prepare(), each message beginning with the
/// table's "<file>:<line>". A `[[relay]]` table is refused, each message
/// beginning with its "<file>:<line>", by protection::validate, for a device
/// that is no in-service generator of the network or has a scheduled
/// gen_trip, for a second relay on one device, in a case without `[rms]` or
/// whose EMT step and `[rms]` dt are not whole cycles with M = H / dt an
/// integer, and in a case with `[realtime]` or `[[external]]`;
/// what needs the run (the device's kind,
/// the bus, the memory bound) at prepare().
///
/// Throws `NetlistError` "<file>:<line>: <reason>" for any of those errors,
/// an `[rms]` table the RMS solver's option rules refuse (the solver's own
/// text at the table's line), an `[rms]` table with `freq_filter_s`, which
/// no inverter reads since it steps its PLL,
/// an unknown event type, a network file of another extension, and any
/// error reading the network or dynamics file (which carries that file's
/// own "<file>:<line>:").
GridCase read_grid_case(const std::filesystem::path& path);

/// Parses grid case text held in memory; `source_name` labels it in errors
/// and relative `network`/`dynamics` paths resolve against `base_dir`.
GridCase parse_grid_case(std::string_view text, const std::filesystem::path& base_dir,
                         std::string_view source_name = "<string>");

/// Reads a dynamics file (dynamics.toml): arrays of tables
///
///   [[machine]]    model = "GENROU", bus, id (string), [mbase], H, D, Ra,
///                  Xd, Xq, Xdp, Xqp, Xdpp, Xl, Td0p, Td0pp, Tq0p, Tq0pp,
///                  S10, S12
///   [[exciter]]    model = "SEXS", bus, id, TA_TB (the ratio TA/TB), TB,
///                  K, TE, EMIN, EMAX, [TR] (an input transducer lag, s;
///                  absent: 0, none)
///   [[governor]]   model = "GAST", bus, id, R, T1, T2, T3, AT, KT, VMAX,
///                  VMIN, DTURB
///                  | model = "TGOV1", bus, id, R, T1, VMAX, VMIN, T2, T3,
///                  DT
///                  | model = "HYGOV", bus, id, R, r, Tr, Tf, Tg, VELM,
///                  GMAX, GMIN, TW, At, Dturb, qNL (case-sensitive: R the
///                  permanent, r the temporary droop)
///   [[stabiliser]] model = "IEEEST", bus, id, A1..A6, T1..T6, KS, LSMAX,
///                  LSMIN, VCU, VCL
///
/// Every parameter is required (only `mbase` is optional: absent, the case
/// generator's MBASE is used) and is a number. Throws `NetlistError`
/// "<file>:<line>: <reason>" for an unknown model name, an unknown or
/// missing key, a wrong type, two records of one role for the same bus and
/// id, or a control record whose bus and id have no `[[machine]]` record.
grid::Dynamics read_dynamics(const std::filesystem::path& path);

/// Parses dynamics text held in memory (`source_name` labels errors).
grid::Dynamics parse_dynamics(std::string_view text, std::string_view source_name = "<string>");

}  // namespace dommel::io
