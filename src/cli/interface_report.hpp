#pragma once

// The inverter_interface and refinement lines of an EMT run
// (src/cli/refine_report.cpp), declared for the CLI's tests.

#include "dommel/emt/refine.hpp"
#include "dommel/result.hpp"

#include <ostream>
#include <span>

namespace dommel::cli::detail {

/// One line per WECC inverter of an EMT run: its step, its terminal's c, the
/// damper the certificate left it with and, when a certificate of the
/// initial topology counted U_0 > 0 without the damper, that count with the
/// open-loop zeros p it holds.
void report_interfaces(std::ostream& err, std::span<const InterfaceReport> interfaces);

/// With Options::refine = Auto: one
/// refine_topology line per post-event topology (the search's cost), one
/// refine_event line per scheduled event (its policy, with "decidable" for
/// m* + 2 <= m_max and nothing undamped), one refine_window line per window
/// and one refine_policy summary line. Nothing for a null policy.
void report_refine(std::ostream& err, const emt::RefinePolicy* p);

}  // namespace dommel::cli::detail
