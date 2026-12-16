#pragma once

#include "dommel/result.hpp"

namespace dommel::emt {

/// The EMT engine records into the shared `dommel::Result`, the same type the
/// RMS engine fills, so one CSV format and one `dommel compare` serve both
/// fidelities.
using Result = dommel::Result;

}  // namespace dommel::emt
