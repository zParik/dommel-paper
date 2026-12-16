#pragma once

// The trip step of every device of a store, the one definition the four
// stores that can trip a device share (the EMT GENROU and WECC inverter
// stores, src/devices/genrou.hpp and wecc_ibr.hpp, and their RMS
// counterparts, src/rms/genrou_rms.hpp and wecc_ibr_rms.hpp): a scheduled
// trip's time snapped on the grid at prepare() (snap, which every
// prepare() calls, so a run-time trip of an earlier run is cleared), a
// relay's run-time trip step (set), and the
// test each store's on_event makes (due).

#include "dommel/errors.hpp"

#include "emt/grid_time.hpp"

#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <vector>

namespace dommel::devices {

class TripSteps {
 public:
  /// No device has a trip step (a store's constructor).
  void clear(std::size_t devices) {
    step_.assign(devices, kNoTrip);
  }
  /// Every device's trip step from `time_of(d)` (an optional trip time [s])
  /// snapped on the grid of `h` (emt::detail::snap_step), or none; returns
  /// the steps below `n_steps`, the store's event steps. May allocate:
  /// called by prepare() through each store's event_steps.
  template <class TimeOf>
  std::vector<std::size_t> snap(std::size_t devices, const TimeOf& time_of, double h,
                                std::size_t n_steps) {
    clear(devices);
    std::vector<std::size_t> steps;
    for (std::size_t d = 0; d < devices; ++d) {
      if (const std::optional<double> t = time_of(d)) {
        step_.at(d) = emt::detail::snap_step(*t, h);
        if (step_.at(d) < n_steps) {
          steps.push_back(step_.at(d));
        }
      }
    }
    return steps;
  }
  /// A relay's run-time trip: step k becomes device d's trip step. Error
  /// naming `device` when d has a trip step already (each relayed device
  /// trips at most once). Allocation-free
  /// unless it throws.
  void set(std::size_t d, std::size_t k, const std::string& device) {
    if (step_.at(d) != kNoTrip) {
      throw Error(device + ": the device has a trip step already, " + std::to_string(step_.at(d)) +
                  " (each relayed device trips at most once)");
    }
    step_.at(d) = k;
  }
  /// Device d's trip step, at a stable address until the next snap() (the
  /// monitors read it at every sample);
  /// kNoTrip while it has none.
  [[nodiscard]] const std::size_t* step(std::size_t d) const {
    return &step_.at(d);
  }
  static constexpr std::size_t kNoTrip = std::numeric_limits<std::size_t>::max();
  /// Whether `step` is device d's trip step.
  [[nodiscard]] bool due(std::size_t d, std::size_t step) const {
    return step_.at(d) == step;
  }

 private:
  std::vector<std::size_t> step_;
};

}  // namespace dommel::devices
