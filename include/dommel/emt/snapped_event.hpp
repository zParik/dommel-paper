#pragma once

#include <string>

namespace dommel::emt {

/// An event (source discontinuity or switch toggle) whose requested time is
/// off the step grid (by more than max(1e-9 dt, 4 ulp(requested time))) and
/// was snapped to the nearest grid time. Both engines report it (the EMT
/// and the RMS Simulator::snapped_events()), so it lives in a header of its
/// own that neither engine's simulator header has to bring in.
struct SnappedEvent {
  std::string element;  // name of the source or switch
  double requested;     // requested event time [s]
  double grid;          // grid time k*dt the event was applied at [s]
};

}  // namespace dommel::emt
