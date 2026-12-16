#pragma once

// The solved case as CSV files (`dommel tile`): the hand-off to other tools
// (a ParaEMT converter, a DPsim harness), so they run the same topology at
// the same operating point. Internal, with its format in the CLI reference.

#include "dommel/io/grid_case.hpp"
#include "dommel/io/pipeline.hpp"

#include <filesystem>

namespace dommel::io {

/// Writes `p.solved` (the solved, possibly tiled, case) and the dynamics of
/// `gc` (the same case, after io::apply_tiling) to `dir`, which is created
/// if missing, one file per record kind:
///
///   case.csv        base_mva,f_hz
///   buses.csv       number,name,type,base_kv,vm,va_deg
///   shunts.csv      bus,gs,bs                 (buses with a fixed shunt)
///   generators.csv  bus,id,pg,qg,vg,mbase,in_service
///   branches.csv    from,to,id,r,x,b,tap,is_transformer,in_service
///   loads.csv       bus,id,p,q,ip,iq,yp,yq,in_service
///
/// and, when `gc` has dynamics, machines.csv, exciters.csv, governors.csv
/// and stabilisers.csv with `bus,id` (and `model` for the controls) and
/// every parameter under its dynamics.toml key: a machine's absent `mbase`
/// and the keys a governor's model does not have are empty fields.
///
/// Rows follow the case's own order. Numbers are per unit on the case base
/// (dynamics on the machine base), angles in degrees, `type` the bus type
/// code (1 PQ, 2 PV, 3 slack, 4 isolated), flags 1 or 0, every number
/// printed "{:.17g}" (round-trips exactly). Names and ids are written
/// unquoted: one holding a comma, a double quote or a line break throws
/// `NetlistError`. Throws `Error` when a file cannot be written.
void write_case_inventory(const std::filesystem::path& dir, const PreparedCase& p,
                          const GridCase& gc);

}  // namespace dommel::io
