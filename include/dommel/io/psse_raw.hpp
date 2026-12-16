#pragma once

#include "dommel/grid/case.hpp"

#include <filesystem>
#include <string>
#include <string_view>

namespace dommel::io {

/// Reads a PSS/E RAW case file (revision 33 or 34) into a per-unit
/// `grid::Case`: the case identification record (`SBASE` -> `base_mva`,
/// `BASFRQ` -> `f_hz`), then bus, load, fixed shunt, generator,
/// non-transformer branch and two-winding transformer records.
///
/// After transformer data, every remaining section up to the file's
/// terminating `Q` record is read generically, by its own terminator (RAW
/// v33 and v34 do not order these sections the same way, and this reader
/// assumes nothing beyond "zero or more self-terminated sections, then
/// `Q`"). Area interchange, zone, owner and inter-area transfer are
/// administrative/topology metadata with no electrical parameters
/// `grid::Case` needs, and are ignored even when non-empty. Every other
/// trailing section -- switched shunt, FACTS, two-terminal DC, multi-
/// terminal DC, VSC DC, impedance correction, induction machine, GNE, or
/// anything unrecognized -- is rejected if it has even one record:
/// silently skipping data is a defect, not a feature (this reader
/// used to skip all of these unconditionally, which was wrong).
///
/// `grid::Bus::pd`/`qd` are the informational sum of that bus's
/// `Case::loads` entries' `p`/`q` (RAW carries no bus-level load field the
/// way MATPOWER does -- see `grid::Bus::pd`/`qd`'s own doc comment for why
/// they must never be added to a power injection); `gs`/`bs` are the sum,
/// per unit on `base_mva`, of every shunt admittance at that bus: its
/// in-service fixed-shunt records' `GL`/`BL` (MW/Mvar, divided by
/// `base_mva`), the end shunts `GI`/`BI` (from bus) and `GJ`/`BJ` (to bus)
/// of its in-service lines, and the magnetizing admittance `MAG1`/`MAG2`
/// of the in-service transformers whose winding 1 (`I`) it is (all three
/// already pu on the system base). A load's `p`/`q`/`ip`/`iq`/`yp` are
/// PSS/E's `PL`/`QL`/`IP`/`IQ`/`YP` and `yq` is `-YQ` (each MW/Mvar "at 1 pu
/// voltage", matching `grid::Load`'s own unit convention), divided by
/// `base_mva`: PSS/E's YQ is negative for an inductive load (the reactive
/// power the admittance generates; PSS/E Program Operation Manual, "Load
/// Data"), `grid::Load::yq` is the reactive power it consumes.
///
/// A two-winding transformer is supported only with `CW = CZ = CM = 1`
/// (impedance already per unit on system MVA base, tap ratios already per
/// unit of each winding's own bus base kV): its tap is `WINDV1 / WINDV2`,
/// `R1-2`/`X1-2` map straight to `Branch::r`/`x` (`Branch::b` is 0; the
/// magnetizing admittance is a shunt at the winding-1 bus, above), and
/// `Branch::from`/`to` are its `I`/`J` (the tap side is `from`, matching
/// `pf::solve`'s from-side-tap convention). An enabled winding-1 voltage
/// control (`COD1 = 1`) becomes a `grid::TapControl` (`CONT1`, `RMA1`/`RMI1`
/// divided by `WINDV2`, `VMA1`/`VMI1`, `NTP1`; fields a short record omits
/// take the POM defaults); `COD1 = 0` and a negative `COD1` (a control the
/// case suppresses) leave the ratio fixed.
///
/// Throws `NetlistError` ("<file>:<line>: <reason>") for: a revision other
/// than 33 or 34; a generator whose `IREG` is neither 0 nor its own bus
/// (remote voltage regulation is not supported); a malformed record (too
/// few columns, a non-numeric field, an invalid bus type); a two-winding
/// transformer whose `CW`, `CZ` or `CM` is not 1; a nonzero transformer phase shift (`ANG1 != 0`,
/// "phase-shifting transformers are not supported", matching
/// `read_matpower`'s wording for the same restriction); a three-winding
/// transformer ("three-winding transformers are not supported"); an
/// enabled `COD1` other than 1 (reactive power, active power, dc line or
/// asymmetric control); an enabled voltage control with `CONT1 = 0` or an
/// unknown `CONT1` bus, `RMA1 <= RMI1`, `VMA1 <= VMI1`, `NTP1` outside
/// [2, 9999], `TAB1 != 0`, `CR1`/`CX1 != 0`, or a `WINDV1` more than 5e-6
/// from every tap position; a
/// non-empty forbidden trailing section ("<section> data is not
/// supported", naming the section lowercased -- e.g. "switched shunt data
/// is not supported" -- and the line of its first record); or a file that
/// ends before a section terminator or the final `Q` record.
///
/// Comments (an unquoted `/` to end of line, and any `@!` header line) are
/// ignored; quoted string fields (bus/load/generator/branch/transformer
/// IDs) have their surrounding quotes and interior padding trimmed.
grid::Case read_psse_raw(const std::filesystem::path& path);

/// Parses PSS/E RAW case text held in memory. `source_name` labels the
/// document in error messages ("<source_name>:<line>: <reason>") in place
/// of a file path.
grid::Case parse_psse_raw(std::string_view text, std::string_view source_name = "<string>");

}  // namespace dommel::io
