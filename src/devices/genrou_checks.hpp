#pragma once

// The checks of one GENROU record (PSS/E round rotor, Xq'' = Xd''): every
// parameter's domain, the reactance and time-constant orderings the rotor
// model needs, and the saturation fit's condition. Netlist::add_genrou runs
// them when an EMT machine is added and the RMS machine store
// (src/rms/genrou_rms.hpp) when it is built, so a record one fidelity
// refuses the other refuses with the same message (one model definition at
// both fidelities).

#include "dommel/netlist.hpp"

#include <string>

namespace dommel::devices {

/// Throws `NetlistError` naming the machine `name` and the rule: mbase_mva,
/// vbase_kv, f_hz, H, the reactances, the time constants and
/// `sys_base_mva` finite and positive; D, Ra, S10, S12 finite and
/// nonnegative; 0 < Xl < Xdpp <= Xdp <= Xd; Xdpp <= Xqp <= Xq; Td0pp < Td0p
/// and Tq0pp < Tq0p; S12 >= 1.2 S10 when S10 > 0.
void check_genrou_params(const GenrouParams& p, double sys_base_mva, const std::string& name);

}  // namespace dommel::devices
