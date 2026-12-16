#pragma once

// The stator DC model's network: the case's R-L element
// network with every capacitor open, every inductor's DC current a state.
// At each switching event: the carried state at t_k-, the cut-set
// flux-conserving jump from the event-time network's dV, the loop basis of
// the new topology, its modes and the state's coordinates in them. Every
// buffer is sized at construction for every element an event can switch
// (n_s inductors), so an event allocates nothing.
// Owned by the Simulator beside the event-time network; the GENROU store
// reads each machine's share of every mode. Internal to src/rms.

#include "rms/dc_elements.hpp"
#include "rms/device.hpp"
#include "rms/network.hpp"
#include "rms/stator_dc.hpp"
#include "rms/system.hpp"

#include <complex>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace dommel::rms::detail {

class EventNetwork;  // src/rms/switching_network.hpp

class DcNetwork {
 public:
  /// An inductor's presence after an event: out of service (an opened
  /// branch, a tripped machine; the stores' dc_presence writes it), in the
  /// DC network, or in service in a part that holds no in-service machine
  /// (apart: its DC is dropped while the part stays apart).
  static constexpr std::uint8_t kAbsent = 0;
  static constexpr std::uint8_t kPresent = 1;
  static constexpr std::uint8_t kApart = 2;

  /// The element list (elements_of) and every buffer sized for it (bytes()).
  DcNetwork(const Network& net, std::span<const std::unique_ptr<DeviceStore>> stores);

  /// The network's elements (Network::dc_elements, its NetlistErrors
  /// propagate) and then each store's (DeviceStore::dc_elements), in that
  /// order.
  [[nodiscard]] static DcElements elements_of(const Network& net,
                                              std::span<const std::unique_ptr<DeviceStore>> stores);
  /// The bytes the buffers of a network of `slots` slots and `inductors`
  /// inductors hold (n_s = `inductors`, N = `slots`): per inductor its
  /// ends, ratio, R, X, fundamental admittance, branch, owner and device,
  /// two flags, the jumped state, its coordinate, a mode's decay and a
  /// loop's row (130 n_s), and two entries of the incidence lists (16
  /// n_s); per slot the conductances, the forest's order, tree element and
  /// flag and the lists' offsets (41 N + 8); the loop basis N and W (16
  /// n_s^2) and DcModes at n_s (56 n_s^2 + 8 n_s): 72 n_s^2 + 154 n_s + 41
  /// N + 8.
  [[nodiscard]] static std::size_t bytes(std::size_t slots, std::size_t inductors);
  /// The bytes the buffers hold (their capacities).
  [[nodiscard]] std::size_t buffer_bytes() const;

  /// n_s.
  [[nodiscard]] std::size_t inductors() const {
    return from_.size();
  }
  /// The element of device `device` of store `owner`; std::logic_error
  /// when it has none.
  [[nodiscard]] std::size_t element_of(const DeviceStore* owner, std::size_t device) const;

  /// Takes the event at step `k` of `net` (after solve_event on `ev`):
  /// the state carried to t_s from the last event, the
  /// presence of every element after the event (`ev`'s open branches and the stores' dc_presence
  /// absent, the parts that hold no in-service machine apart), the active
  /// faults' conductances, the jump from `ev`'s dV with the accepted
  /// voltages `v_pu` (V_k), the loop basis, the modes and the state's
  /// coefficients. SolverError from DcModes (prefixed with the instant).
  void on_event(const Network& net, const EventNetwork& ev,
                std::span<const ScheduledChange> changes, std::size_t k,
                std::span<const std::unique_ptr<DeviceStore>> stores, std::span<const Complex> v_pu,
                double t_s);

  /// w_b = 2 pi Network::f_hz() [rad/s], the one source of the base
  /// frequency in the modes' rates lambda_k + j w_b and in their weights.
  [[nodiscard]] double wb_rad_s() const {
    return wb_rad_s_;
  }
  /// n_loop of the last event (0 before the first).
  [[nodiscard]] std::size_t modes() const {
    return modes_.size();
  }
  /// The last event's rates lambda_k [1/s].
  [[nodiscard]] std::span<const double> lambda() const {
    return modes_.lambdas();
  }
  /// W_ek c_k: inductor e's DC in mode k at the last event's t_e+ [pu,
  /// system base, network frame].
  [[nodiscard]] Complex share(std::size_t e, std::size_t k) const;
  /// x_e(t_e+) = sum_k W_ek c_k, for the tests.
  [[nodiscard]] Complex dc_pu(std::size_t e) const;
  /// x_e(t), the state carried from the last event to `t_s` [pu, system base,
  /// network frame], for the tests.
  [[nodiscard]] Complex dc_pu(std::size_t e, double t_s) const;
  /// x0_e, the state before the projection of the last event (the jumped DC),
  /// for the tests.
  [[nodiscard]] Complex jumped_pu(std::size_t e) const {
    return x0_.at(e);
  }
  /// Whether inductor e is in the network after the last event.
  [[nodiscard]] bool present(std::size_t e) const {
    return present_.at(e) == kPresent;
  }
  /// Whether inductor e is in service after the last event (present, or
  /// apart in a part without a machine).
  [[nodiscard]] bool in_service(std::size_t e) const {
    return present_.at(e) != kAbsent;
  }
  /// The ends, ratio, R and X of inductor e (DcElements::Inductor's).
  [[nodiscard]] DcElements::Inductor inductor(std::size_t e) const;
  /// The conductance at slot s after the last event [pu].
  [[nodiscard]] double conductance(int slot) const {
    return g_.at(static_cast<std::size_t>(slot));
  }

 private:
  void build_incidence(std::size_t slots);
  void carry(double t_s);
  void set_presence(const EventNetwork& ev, std::span<const std::unique_ptr<DeviceStore>> stores);
  void set_conductances(const Network& net, std::span<const ScheduledChange> changes,
                        std::size_t k);
  void jump(std::span<const Complex> dv, std::span<const Complex> v_pu);
  [[nodiscard]] Complex incidence_product(std::size_t e, std::span<const Complex> v) const;
  [[nodiscard]] double coefficient(std::size_t e, std::size_t slot) const;
  [[nodiscard]] bool reference(int end) const;
  [[nodiscard]] bool open_end(int end, std::size_t e) const;
  void reach(int end, std::size_t e);
  [[nodiscard]] int other_end(std::size_t e, std::size_t s) const;
  void forest();
  std::size_t loop_basis();
  void loop_vector(std::size_t f, std::size_t column);
  void form_matrices(std::size_t loops);
  void coordinates(std::size_t loops);

  // Per inductor (n_s): the element list, its fundamental admittance y_e =
  // 1 / (r_e + j x_e), its owner, and the flags and vectors of an event.
  std::vector<int> from_, to_;
  std::vector<double> ratio_, r_, x_;
  std::vector<Complex> y_;
  std::vector<std::size_t> branch_;
  std::vector<const DeviceStore*> owner_;
  std::vector<std::size_t> device_;
  std::vector<std::uint8_t> present_, was_present_;  // kAbsent, kPresent or kApart
  std::vector<Complex> x0_, c_;                      // the jumped state; the coordinates c_k
  std::vector<Complex> decay_;                       // per mode, the carry's factor
  std::vector<double> u_;  // per loop, a resistive node's incidence row of N
  // Per slot (N): the base and the event's conductances, the forest.
  std::vector<double> g_base_, g_;
  std::vector<std::size_t> order_, tree_;
  std::vector<std::uint8_t> reached_;
  // The incidence lists: the inductors at slot s are adj_[adj_ptr_[s] ..
  // adj_ptr_[s + 1]).
  std::vector<std::size_t> adj_ptr_, adj_;
  // The loop basis N and W = N V (n_s x n_s row-major, columns below n_loop).
  std::vector<double> basis_, w_;
  DcModes modes_;
  std::size_t reached_count_ = 0;
  double wb_rad_s_;  // w_b of the network's frequency
  double t_e_ = 0.0;
  bool has_state_ = false;
};

}  // namespace dommel::rms::detail
