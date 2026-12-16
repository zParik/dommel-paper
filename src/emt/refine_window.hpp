#pragma once

// Event-local step refinement in the time loop:
// the window state machine that follows the policy prepare() sized,
// and the step-dependent parameters of the circuit at each ratio.

#include "dommel/emt/refine.hpp"

#include <cstddef>
#include <memory>
#include <span>
#include <utility>
#include <vector>

namespace dommel {
class Netlist;
}

namespace dommel::emt::detail {

struct Circuit;
class DeviceStore;

/// The ratio in force at one step and whether it changed there.
struct WindowStep {
  unsigned r = 1;
  bool changed = false;
  bool fine = false;  // inside a window (true at r = 1 too when one is in force)
};

/// The policy's windows replayed step by step. Allocates at
/// construction only.
class WindowCursor {
 public:
  explicit WindowCursor(const RefinePolicy& p);
  /// The step at k; called once per step with k increasing. Error when k
  /// does not increase or a ratio would fall inside a window.
  WindowStep at(std::size_t k);
  /// Every ratio the cursor can put in force, ascending, 1 excluded.
  [[nodiscard]] std::vector<unsigned> ratios() const;

 private:
  /// The ratio of the event at step k, 0 when no sized event is at k.
  unsigned event_ratio(std::size_t k);

  std::vector<RefineWindow> windows_;
  std::vector<std::pair<std::size_t, unsigned>> events_;  // (step, r), by step
  std::size_t next_window_ = 0;
  std::size_t next_event_ = 0;
  std::size_t end_ = 0;
  unsigned r_ = 1;
  bool fine_ = false;
  std::size_t last_k_ = 0;
  bool started_ = false;
};

/// One ratio's step-dependent circuit parameters.
struct StepSet {
  unsigned r = 1;
  double h_s = 0.0;
  double h_companion_s = 0.0;  // the companions' step (Circuit::h_companion)
  std::vector<double> inductor_g, capacitor_g, transformer_lh, transformer_g, coupled_g;
  std::vector<double> base;  // the values without any switch's contribution
};

/// The set of `c` as built (its own step).
[[nodiscard]] StepSet capture_step_set(const Circuit& c, unsigned r);

/// The companions' step of a solve of step
/// h_s, (2 / w0) tan(w0 h_s / 2) under the exact prewarp (w0_rad_s > 0),
/// else h_s. Error unless 0 < w0 h_s < pi when prewarped.
[[nodiscard]] double companion_step(double h_s, double w0_rad_s);

/// Sets every device to step h_s and, under the exact prewarp
/// (w0_rad_s > 0), its companions to companion_step(h_s, w0_rad_s).
void set_device_steps(std::span<const std::unique_ptr<DeviceStore>> devices, double h_s,
                      double w0_rad_s);

/// The set at h / r: `devices` set to h / r, the circuit of `net` built on
/// it (companions at companion_step(h / r, w0_rad_s)), the devices set back
/// to c.h. Error when its pattern differs from `c`'s. Allocates; prepare()
/// only.
[[nodiscard]] StepSet build_step_set(const Netlist& net, const Circuit& c,
                                     std::span<const std::unique_ptr<DeviceStore>> devices,
                                     unsigned r, double w0_rad_s = 0.0);

/// Error naming the vector when one of `s`'s holds another number of
/// entries than `c`'s (install_step_set copies over the run's own vectors, so
/// a short one would leave h's values behind silently).
void check_step_set(const StepSet& s, const Circuit& c);
/// Installs `s` into `c` and its devices: the parameters and base values
/// copied, the switches restamped, c.h and each device's step set, then
/// each device told of the change (DeviceStore::step_changed). Does not
/// allocate; the caller refactorises.
void install_step_set(const StepSet& s, Circuit& c, double w0_rad_s,
                      std::span<const std::unique_ptr<DeviceStore>> devices);

}  // namespace dommel::emt::detail
