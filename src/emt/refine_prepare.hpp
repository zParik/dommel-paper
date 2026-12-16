#pragma once

// The certificate and refinement pipeline of Simulator::prepare():
// The damper certificate on the initial topology and on each
// scheduled switch state, the sizing that follows it, the windows' damper
// gains and the step sets of the time loop. It reads the run's network,
// circuit, devices and options through the references of RefineContext and
// owns the state the certificate and the sizing leave for the time loop.

#include "dommel/emt/refine.hpp"
#include "dommel/emt/simulator.hpp"
#include "dommel/netlist.hpp"
#include "dommel/protection/params.hpp"

#include "cyber/bank.hpp"
#include "emt/circuit.hpp"
#include "emt/device.hpp"
#include "emt/loop_network.hpp"
#include "emt/refine_sizing.hpp"
#include "emt/refine_window.hpp"
#include "emt/run_record.hpp"
#include "emt/sparse_lu.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace dommel::emt::detail {

/// What the pipeline reads of the Simulator's state, by reference: the
/// referents outlive it and are never moved.
struct RefineContext {
  const Netlist& net;
  const Options& opt;
  std::vector<std::unique_ptr<DeviceStore>>& devices;
  Circuit& circuit;
  const std::unique_ptr<SparseLu>& lu;
  const std::function<void(std::span<double>)>& solve_in_place;
  const bool& damper_certificate;
  const bool& solve_phasors;
  const double& frequency_hz;
  const std::size_t& n_steps;
  const std::vector<PhasorStamp>& phasor_stamps;
  const std::vector<protection::RelayParams>& relay_params;
  const cyber::Bank& bank;
  const EventCursor& events;
  const EventCursor& breakpoints;
  const std::optional<std::pair<double, unsigned>>& forced_window;
  /// The buses the specifications' vt_fund reads (Simulator::Impl).
  std::function<std::vector<ScoredBus>()> scored_buses;
  /// The exact prewarp's w0 [rad/s], 0 without it (Simulator::Impl).
  std::function<double()> prewarp_w0;
};

class RefinePrepare : private RefineContext {
 public:
  explicit RefinePrepare(const RefineContext& context);
  RefinePrepare(const RefinePrepare&) = delete;
  RefinePrepare& operator=(const RefinePrepare&) = delete;
  RefinePrepare(RefinePrepare&&) = delete;
  RefinePrepare& operator=(RefinePrepare&&) = delete;
  ~RefinePrepare();

  /// The damper certificate's network, built at prepare() (null without a
  /// terminal to certify), and the stores with a loop model in store order
  /// (DeviceStore::loop_model) with each one's first terminal in it.
  std::unique_ptr<LoopNetwork> loop_network;
  std::vector<LoopModel*> loop_models;
  std::vector<std::size_t> loop_first;
  /// Every scheduled switch event step with the states it leaves, from the
  /// circuit prepare() built (scheduled_switch_states, taken once).
  std::vector<std::pair<std::size_t, std::vector<char>>> switch_states;
  /// Every scheduled event step of the loop network, the switch states and
  /// each store's scheduled loop state it reaches, and the first entry not
  /// yet passed (certify_event).
  std::vector<std::pair<std::size_t, std::vector<char>>> scheduled_states;
  std::size_t scheduled_cursor = 0;
  /// Options::refine = Auto: what prepare() sized.
  std::optional<RefinePolicy> refine;
  /// The loop's window cursor and step sets ([0] the run's own at h,
  /// then one per ratio the policy can put in force), when a window exists.
  std::optional<WindowCursor> refine_cursor;
  std::vector<StepSet> step_sets;
  unsigned refine_r = 1;  // the ratio installed
  /// The initial switch states and every distinct state the schedule
  /// reaches, and the pivot-sequence slot of each (step set, topology) at
  /// set * topologies.size() + topology: the step set's own, or one of the
  /// topology's own where the step set's fails the backward-error bound.
  std::vector<std::vector<char>> topologies;
  std::vector<std::size_t> topology_slot;

  /// Every loop model's certified terminals in store order, and each
  /// model's first index among them.
  struct CertifiedTerms {
    std::vector<std::array<int, 3>> terms;
    std::vector<std::size_t> first;
  };
  [[nodiscard]] CertifiedTerms certified_terms() const;

  bool certify_dampers();
  void certify_event(std::size_t k);
  void certify_windows();
  void at_level(std::size_t k, std::span<const char> closed, unsigned r,
                const std::function<void(LoopNetwork&)>& use);
  void prepare_refine_policy();
  /// The switch states the schedule leaves at event step k.
  static const std::vector<char>& replay_state(
      std::span<const std::pair<std::size_t, std::vector<char>>> replay, std::size_t k);
  [[nodiscard]] const StepSet& step_set(unsigned r) const;
  [[nodiscard]] std::size_t step_set_index(unsigned r) const;
  [[nodiscard]] std::size_t sequence_slot(std::span<const char> closed) const;

 private:
  [[nodiscard]] std::vector<std::pair<std::size_t, std::vector<char>>> replay_steps() const;
  [[nodiscard]] std::vector<char> replay_key(std::size_t k, const std::vector<char>& closed) const;
  void set_replay_step(std::optional<std::size_t> k);
  bool certify_stores(std::size_t event_step, std::size_t topology);
  void refuse_refine_inputs() const;
  void refuse_fixed_options() const;
  void fix_windows();
  void refuse_unsized_devices() const;
  void refuse_unsized_events(const std::string& pre, const std::string& doc) const;
  void force_window();
  void prepare_refine_loop();
  void choose_sequences();
};

}  // namespace dommel::emt::detail
