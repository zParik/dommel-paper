#pragma once

// The alternate models of a store's parameter changes,
// one owner for every inverter store that takes them: the WECC
// inverter's chains at both fidelities (devices::AlternateChains,
// wecc_chain.hpp) and the GFL-AVG inverter's controllers
// (devices::GflAlternates, gfl_avg.hpp).
// Each alternate is built at prepare() from the changed record, with the
// changed record's PLL beside it (a `pll.kp` or `pll.ki` change acts
// through it), and listed under its inverter; the bank switches it on for
// the solves of its window through the switch add() returns, whose address
// is stable for the owner's lifetime. now() and pll_now() pick the model and
// the PLL an inverter steps.

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/pll.hpp"

#include <cstddef>
#include <deque>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::devices {

template <class Model>
class AlternateList {
 public:
  /// prepare() starts over: every alternate dropped, `inverters` empty
  /// lists.
  void clear(std::size_t inverters) {
    all_.clear();
    of_.assign(inverters, {});
  }

  /// Lists `model` and `pll` (built at `f_hz`) under inverter `m`, with
  /// `base` the inverter's own PLL gains; returns their switch, off, and
  /// their weight, 1.
  struct Switch {
    bool* on = nullptr;
    double* weight = nullptr;
  };
  [[nodiscard]] Switch add(std::size_t m, Model model, control::Pll pll, double f_hz,
                           control::PllParams base) {
    all_.push_back({.model = std::move(model),
                    .pll = pll,
                    .base_gains = base,
                    .f_hz = f_hz,
                    .on = false,
                    .weight = 1.0});
    of_.at(m).push_back(&all_.back());
    return {.on = &all_.back().on, .weight = &all_.back().weight};
  }

  /// The model inverter `m` (named `inverter`) steps now: its one alternate
  /// that is on, else `base`. Per-solve code: a scan of the inverter's
  /// list. `Error` naming the inverter when two alternates are on at once:
  /// the bank's one-parameter-channel rule (check_overlaps) makes that
  /// impossible, so it is asserted here, not settled by the list's order.
  [[nodiscard]] const Model& now(std::size_t m, const Model& base,
                                 std::string_view inverter) const {
    const Alternate* on = on_now(m, inverter);
    return on != nullptr ? on->model : base;
  }

  /// The PLL inverter `m` steps now: the one of its alternate that is on,
  /// else `base`; the same scan and the same Error as now(). An alternate
  /// whose weight w is below 1 (a PLL-gain trapezoid)
  /// steps the gains base + w (changed - base), built per solve (a value of
  /// two doubles and the speed, no allocation).
  [[nodiscard]] control::Pll pll_now(std::size_t m, const control::Pll& base,
                                     std::string_view inverter) const {
    const Alternate* on = on_now(m, inverter);
    if (on == nullptr) {
      return base;
    }
    if (on->weight == 1.0) {
      return on->pll;
    }
    // The trapezoid's gains, base + w (changed - base); w
    // is the injector's, bit-equal at the common instants of both fidelities.
    const control::PllParams changed = on->pll.params();
    const control::PllParams g{
        .kp = on->base_gains.kp + (on->weight * (changed.kp - on->base_gains.kp)),
        .ki = on->base_gains.ki + (on->weight * (changed.ki - on->base_gains.ki))};
    return {g, on->f_hz};
  }

  /// Whether inverter `m` has an alternate (a parameter change installed on
  /// it). Unchecked: `m` is below the inverters of clear().
  [[nodiscard]] bool any(std::size_t m) const {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
    return !of_[m].empty();
  }

 private:
  struct Alternate {
    Model model;
    control::Pll pll;
    control::PllParams base_gains;
    double f_hz = 0.0;
    bool on = false;
    double weight = 1.0;
  };

  /// The alternate of inverter `m` that is on, or null; Error naming
  /// `inverter` when two are.
  [[nodiscard]] const Alternate* on_now(std::size_t m, std::string_view inverter) const {
    const Alternate* on = nullptr;
    // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
    for (const Alternate* a : of_[m]) {
      if (!a->on) {
        continue;
      }
      if (on != nullptr) {
        throw Error(std::string(inverter) +
                    ": two parameter changes' alternate chains are on for one solve; the bank "
                    "allows one parameter change per inverter at any instant");
      }
      on = a;
    }
    return on;
  }

  std::deque<Alternate> all_;                      // stable addresses: the bank holds &on
  std::vector<std::vector<const Alternate*>> of_;  // per inverter, resolved at add()
};

}  // namespace dommel::devices
