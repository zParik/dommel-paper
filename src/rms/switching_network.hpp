#pragma once

// The event-time network of the stator DC model:
// at each switching event the
// frozen-source change dV of M_new dV = (M_old - M_new) V_k - I_rem on the
// full N x N matrix of the network after the event, factored afresh by the
// dense LU of src/rms/dense_lu.hpp, with the parts of the network that hold
// no in-service machine (found by topology: a union-find over the built
// branches left closed) set to the identity. Every buffer is sized at
// construction (prepare()), so an event allocates nothing. Internal to src/rms.

#include "rms/device.hpp"
#include "rms/network.hpp"
#include "rms/system.hpp"

#include <complex>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace dommel::rms::detail {

/// The pivot of column k of the event-time matrix is refused as singular when its |p| is at most
/// this times the largest |entry| of column k of the assembled matrix. For a matrix that is
/// singular in exact arithmetic, partial pivoting computes a pivot of the
/// size of its backward error, about n u g ||M|| (Higham, Accuracy and
/// Stability of Numerical Algorithms, 2nd ed., chapter 9; u = 2^-53, g the
/// growth factor): 1.1e-13 ||M|| at n = 1000 and g = 1, 1e-12 at g = 10.
/// The scale is the column's own, not the whole matrix's: every update of
/// an entry of column j adds l u_kj with |l| <= 1 and u_kj itself an entry
/// of column j, so the entries of a column and their rounding stay of the
/// order of that column's own largest entry times its growth, whatever the
/// other columns hold. A bolted fault's 1 / r_pu raises only its own
/// column's threshold (measured: against the whole matrix's largest entry,
/// a fault of 1e-15 pu at bus 5 of the 9-bus case refused the regular pivot
/// 24.9 of bus 1). A regular matrix's smallest pivot is of the order of its
/// column's scale over cond (a heuristic, not a bound), so columns
/// conditioned below about 1e12 pass. After the identity rule every factored part holds an
/// in-service machine's y_m, so the matrix is singular only at an exact 60 Hz resonance of charging
/// against inductance.
inline constexpr double kSingularPivotTol = 1e-12;

class EventNetwork {
 public:
  /// Sizes every buffer for `net`'s N slots and branches (bytes()) and
  /// takes the stores' admittances at the switching instant that Y_aug
  /// does not hold (DeviceStore::switching_admittances: a ZIP load's rated
  /// admittance), constant over the run.
  EventNetwork(const Network& net, std::span<const std::unique_ptr<DeviceStore>> stores);

  /// The bytes the buffers of a network of `slots` slots and `branches`
  /// case branches hold: the matrix and its factors in place (16 N^2), the
  /// row swaps and the union-find's parents (8 N each), five complex
  /// vectors (Y_old V_k, Y_new V_k, I_rem, dV and the stores' switching
  /// admittances, 80 N), the ports per slot and per component (4 N each),
  /// one open flag per branch and a pivot threshold per column (8 N): 16
  /// N^2 + 112 N + B.
  [[nodiscard]] static std::size_t bytes(std::size_t slots, std::size_t branches);
  /// The bytes the buffers hold (their capacities).
  [[nodiscard]] std::size_t buffer_bytes() const;

  /// Y_old V_k, from `net`'s values before the event's apply().
  void hold_pre_event(const Network& net, std::span<const Complex> v_pu);
  /// The topology before the event's changes: every built branch closed,
  /// no port, no removed injection.
  void reset_topology();
  /// Change `sc`, active at the event: a BranchOpen opens its branch; a
  /// BusFault or a GenTrip changes no connectivity (the fault acts on a
  /// diagonal, the store's ports say a trip).
  void apply_change(const ScheduledChange& sc);
  /// The in-service ports per slot, for DeviceStore::switching_ports.
  [[nodiscard]] std::span<std::uint32_t> ports() {
    return ports_;
  }
  /// I_rem per slot, for DeviceStore::removed_injections.
  [[nodiscard]] std::span<Complex> removed() {
    return removed_;
  }
  /// I_rem of the last event step, for the tests.
  [[nodiscard]] std::span<const Complex> removed() const {
    return removed_;
  }
  /// The components, the matrix of `net`'s current values plus the
  /// stores' switching admittances with the free parts set to the
  /// identity, its LU, and dV for the voltages `v_pu` at row k.
  /// SolverError at a singular pivot (kSingularPivotTol), naming the bus
  /// and `t_s`.
  void factor_and_solve(const Network& net, std::span<const Complex> v_pu, double t_s);

  /// dV per slot (0 in the free parts).
  [[nodiscard]] std::span<const Complex> dv() const {
    return dv_;
  }
  /// Whether `slot`'s part after the event holds an in-service machine (a
  /// port of switching_ports).
  [[nodiscard]] bool holds_machine(int slot) const;
  /// Whether the event leaves case branch `branch` open.
  [[nodiscard]] bool branch_open(std::size_t branch) const {
    return open_.at(branch) != 0;
  }
  /// The root slot of `slot`'s component (the lowest slot in it).
  [[nodiscard]] std::size_t component(int slot) const;
  /// max |U| / max |A| of the last factor_and_solve (the growth factor of
  /// its elimination, the g of the backward error), for the tests.
  [[nodiscard]] double growth_factor() const;

 private:
  [[nodiscard]] std::size_t find(std::size_t slot) const;
  void join_components(const Network& net);
  void assemble(const Network& net, std::span<const Complex> v_pu);
  void free_to_identity();
  void column_thresholds();

  std::size_t n_;
  std::vector<Complex> m_;  // N x N row-major: the matrix, then its LU
  std::vector<std::size_t> perm_, parent_;
  std::vector<Complex> y_old_v_, y_new_v_, removed_, dv_, y60_;
  std::vector<std::uint32_t> ports_, comp_ports_;
  std::vector<std::uint8_t> open_;
  std::vector<double> col_min_;  // per column: the pivot threshold |p|^2
  double max_entry_ = 0.0;       // the assembled matrix's largest |entry|
};

/// At event step `k` (after the event's apply() and every store's on_event):
/// the topology from the changes of `changes` active at k, the
/// stores' in-service ports and removed injections, then
/// factor_and_solve. The Simulator's event step and the event-time
/// benchmark both run it, each followed by DcNetwork::on_event.
void solve_event(EventNetwork& ev, const Network& net, std::span<const ScheduledChange> changes,
                 std::size_t k, std::span<const std::unique_ptr<DeviceStore>> stores,
                 std::span<const Complex> v_pu, double t_s);

/// The stator DC model's buffers of a case with `slots` slots, `branches`
/// case branches, `machines` GENROU machines and `inductors` DC inductors:
/// EventNetwork::bytes, DcNetwork::bytes and GenrouRmsStore::dc_bytes.
struct StatorDcBytes {
  std::size_t event_network;
  std::size_t dc_network;
  std::size_t machines;
  [[nodiscard]] std::size_t total() const {
    return event_network + dc_network + machines;
  }
};

[[nodiscard]] StatorDcBytes stator_dc_bytes(std::size_t slots, std::size_t branches,
                                            std::size_t machines, std::size_t inductors);

/// NetlistError naming the need, its parts and `limit_bytes` (and `[rms]
/// stator_dc_terms = false`, the way to run such a case) when `need`
/// exceeds it; prepare() passes kMaxStatorDcBytes before it sizes any of
/// the parts.
void check_stator_dc_bytes(const StatorDcBytes& need, std::size_t slots, std::size_t machines,
                           std::size_t inductors, std::size_t limit_bytes);

}  // namespace dommel::rms::detail
