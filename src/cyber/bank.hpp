#pragma once

// The injector bank of one run:
// the injectors of the run's perturbations, their histories,
// where each one's tap sits in a device store, and its two probe values.
// The engine drives it:
//
//   add()                  before prepare(): the records, validated;
//   snap(grid)             prepare(): the injectors snapped on the run's
//                          grid, overlaps refused, the breakpoint steps
//                          returned for the engine's event list;
//   check_bytes(), install() prepare(), after the stores' initialisation:
//                          the bank's memory bound, then each injector
//                          bound to the slots its device store exposes;
//   start()                prepare(): histories allocated, sample 0 pushed,
//                          the probes at row 0;
//   before_solve(p2)       every solve: each tap from the solve's target
//                          index in half steps and the accepted history;
//   after_solve(p2)        every solve: the probes; after a solve with an
//                          on-grid target (even p2), the history's sample.
//
// The per-solve calls allocate nothing and make no virtual call: each tap
// is a write through a pointer resolved at prepare(). An injector that
// installs nothing gets no tap, no history and no alternate model;
// its probes read 0.0 and the signal before the tap.

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"

#include "cyber/history.hpp"
#include "cyber/injector.hpp"
#include "cyber/tap.hpp"
#include "emt/grid_time.hpp"

#include <cstddef>
#include <cstdint>
#include <deque>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::cyber {

/// Where a device store exposes one injector: for a signal class the
/// tap slot the bank writes before each solve (null for an injector that
/// installs nothing) and the signal before its tap after each solve; for a
/// parameter change the switch of its alternate model (null when nothing is
/// installed) and the field's base value, which inj_x reports.
struct Binding {
  Tap* tap = nullptr;
  const double* x = nullptr;
  bool* alternate = nullptr;
  /// A PLL-gain change with a rise: the weight its alternate PLL
  /// interpolates by; null for the rectangle.
  double* weight = nullptr;
  double base = 0.0;
};

class Bank {
 public:
  /// Adds `p` after cyber::validate(p). `NetlistError` for a name another
  /// perturbation of the bank has, and for a perturbation past
  /// kMaxInjectors, naming the count and the limit.
  void add(Params p);

  [[nodiscard]] bool empty() const {
    return params_.empty();
  }
  [[nodiscard]] std::size_t size() const {
    return params_.size();
  }

  /// The inj(<name>) and inj_x(<name>) values of perturbation `name`,
  /// valid at one address for the bank's lifetime; null when the
  /// bank has no perturbation of that name.
  [[nodiscard]] const double* inj(std::string_view name) const;
  [[nodiscard]] const double* inj_x(std::string_view name) const;

  /// The injectors on `g` (each Injector's refusals), check_overlaps, and
  /// their breakpoint steps, sorted and unique. Allocates: prepare() only.
  [[nodiscard]] std::vector<std::size_t> snap(const Grid& g);

  /// Injector i of the last snap().
  [[nodiscard]] const Injector& injector(std::size_t i) const {
    return injectors_.at(i);
  }

  /// check_bank_bytes on the injectors of the last snap() and
  /// `alternate_bytes`, the bytes of the alternate model the device store
  /// would build for each of them, in its order; before any of them is
  /// allocated.
  void check_bytes(std::span<const std::size_t> alternate_bytes) const;

  /// Injector i acts through `b` from start() on. `Error` when `b` lacks a
  /// slot its injector needs.
  void install(std::size_t i, Binding b);

  /// Each installed injector's history (make_history) with sample 0, the
  /// signal's value at row 0, and the probes of row 0. Allocates: prepare()
  /// only, after every install().
  void start();

  /// Each installed tap for the solve with target `p2` (half steps of the
  /// run's step), and each parameter change's switch.
  void before_solve(std::int64_t p2);

  /// Each installed tap and parameter switch at the right limit t_k^+ of
  /// grid step `k` (Injector::tap_right, parameter_weight_right), for the
  /// devices' zero-length step of a control-only event step.
  /// No probe and no history:
  /// the next before_solve() writes the solve's own taps. Allocation-free.
  void before_right_limit(std::size_t k);

  /// The probes of the solve with target `p2`, and, for an on-grid target
  /// (even p2), each history's sample p2 / 2: the signal before its tap.
  void after_solve(std::int64_t p2);

  /// The snapped windows of the last snap(), in the order of add().
  [[nodiscard]] std::vector<SnappedWindow> windows() const;

 private:
  struct Probes {
    double inj = 0.0;
    double inj_x = 0.0;
  };

  [[nodiscard]] double signal(std::size_t i) const;

  std::vector<Params> params_;
  std::deque<Probes> probes_;  // one per perturbation, stable for the probes
  std::vector<Injector> injectors_;
  std::vector<Binding> bindings_;
  std::vector<History> histories_;
  std::vector<Tap> taps_;  // each injector's tap of the pending solve
  double snap_s_ = 0.0;
};

/// The value the probe `spec` of perturbation `name` reads, for
/// either engine: its inj value, or its inj_x value when `input` is set.
/// `NetlistError` "probe <spec>: no perturbation '<name>' (add_perturbation()
/// first)" when the bank has no perturbation of that name.
[[nodiscard]] const double* probe_target(const Bank& bank, std::string_view spec, bool input,
                                         std::string_view name);

/// The breakpoint steps of a bank, each sorted and unique, split for selective
/// event stepping: `network` those of
/// injectors whose jump reaches a network stamp with no state between (a
/// store's breakpoint_reaches_network), `control_only` the rest. A step may be
/// in both; the engines read the network list first. An injector that a store
/// says acts on nothing at its edges (breakpoint_acts false) has none.
struct Breakpoints {
  std::vector<std::size_t> control_only;
  std::vector<std::size_t> network;
};

/// prepare()'s snap of `bank` for either engine: every store's
/// injectors removed (clear_injectors), then for a bank that is not empty
/// `grid` set to the run's grid (make_grid of `dt_s`, `n_steps` and a paired
/// run's `common_dt_s`) and the injectors snapped on it. Returns their
/// breakpoint steps split as Breakpoints says; none for an empty bank, which
/// leaves `grid` as it was. `stores` as for bind_bank. Allocates: prepare()
/// only.
template <class Stores>
[[nodiscard]] Breakpoints snap_bank(Bank& bank, Grid& grid, const Stores& stores, double dt_s,
                                    std::size_t n_steps, std::optional<double> common_dt_s) {
  for (const auto& d : stores) {
    d->clear_injectors();
  }
  if (bank.empty()) {
    return {};
  }
  grid = make_grid(dt_s, n_steps, common_dt_s);
  (void)bank.snap(grid);
  Breakpoints out;
  for (std::size_t i = 0; i < bank.size(); ++i) {
    const Injector& inj = bank.injector(i);
    bool network = false;
    bool acts = true;
    for (const auto& d : stores) {
      network = network || d->breakpoint_reaches_network(inj.params());
      acts = acts && d->breakpoint_acts(inj.params());
    }
    if (acts) {
      inj.append_breakpoints(network ? out.network : out.control_only);
    }
  }
  emt::detail::sorted_unique(out.control_only);
  emt::detail::sorted_unique(out.network);
  return out;
}

/// The store's binding of injector `inj` (bind_injector), with a
/// `NetlistError` the store raises while it builds what the injector needs
/// (an alternate chain whose changed parameters its blocks refuse) turned
/// into a refusal of the injector, so it names the record's origin.
template <class Store>
Binding bind_one(Store& store, const Injector& inj) {
  try {
    return store.bind_injector(inj.params(), !inj.installs_nothing());
  } catch (const NetlistError& e) {
    refuse(inj.params(), e.what());
  }
}

/// prepare()'s binding of `bank` to the device stores of either engine,
/// after their initialise(): the store that owns each
/// injector's device, found by its injector_bytes (which runs the device's
/// checks), `NetlistError` naming the device when no store owns it; the
/// bank's bytes checked before any history or alternate model exists; each
/// injector installed through bind_one; then start(). `stores` is a range
/// of unique_ptr to a store with the injector hooks of src/emt/device.hpp or
/// src/rms/device.hpp. Allocates: prepare() only.
template <class Stores>
void bind_bank(Bank& bank, const Grid& grid, const Stores& stores) {
  if (bank.empty()) {
    return;
  }
  using Store = typename Stores::value_type::element_type;
  std::vector<Store*> owner(bank.size(), nullptr);
  std::vector<std::size_t> alternate_bytes(bank.size(), 0);
  for (std::size_t i = 0; i < bank.size(); ++i) {
    const Params& p = bank.injector(i).params();
    for (const auto& d : stores) {
      if (const std::optional<std::size_t> bytes = d->injector_bytes(p, grid)) {
        owner.at(i) = d.get();
        alternate_bytes.at(i) = *bytes;
        break;
      }
    }
    if (owner.at(i) == nullptr) {
      refuse(p, "no machine or inverter '" + p.device + "' in the run");
    }
  }
  bank.check_bytes(alternate_bytes);
  for (std::size_t i = 0; i < bank.size(); ++i) {
    bank.install(i, bind_one(*owner.at(i), bank.injector(i)));
  }
  bank.start();
}

}  // namespace dommel::cyber
