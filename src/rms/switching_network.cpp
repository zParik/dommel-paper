#include "rms/switching_network.hpp"

#include "dommel/errors.hpp"

#include "rms/dc_network.hpp"
#include "rms/dense_lu.hpp"
#include "rms/genrou_rms.hpp"
#include "util/held_bytes.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace dommel::rms::detail {

EventNetwork::EventNetwork(const Network& net, std::span<const std::unique_ptr<DeviceStore>> stores)
    : n_(net.size()),
      m_(n_ * n_),
      perm_(n_),
      parent_(n_),
      y_old_v_(n_),
      y_new_v_(n_),
      removed_(n_),
      dv_(n_),
      y60_(n_),
      ports_(n_),
      comp_ports_(n_),
      open_(net.branch_count()),
      col_min_(n_) {
  for (const auto& s : stores) {
    s->switching_admittances(y60_);
  }
}

std::size_t EventNetwork::bytes(std::size_t slots, std::size_t branches) {
  const std::size_t n = slots;
  return (n * n * sizeof(Complex)) + (2 * n * sizeof(std::size_t)) + (5 * n * sizeof(Complex)) +
         (2 * n * sizeof(std::uint32_t)) + (branches * sizeof(std::uint8_t)) + (n * sizeof(double));
}

namespace {

using util::held_bytes;

}  // namespace

std::size_t EventNetwork::buffer_bytes() const {
  return held_bytes(m_) + held_bytes(perm_) + held_bytes(parent_) + held_bytes(y_old_v_) +
         held_bytes(y_new_v_) + held_bytes(removed_) + held_bytes(dv_) + held_bytes(y60_) +
         held_bytes(ports_) + held_bytes(comp_ports_) + held_bytes(open_) + held_bytes(col_min_);
}

void EventNetwork::hold_pre_event(const Network& net, std::span<const Complex> v_pu) {
  net.multiply(v_pu, y_old_v_);
}

// Every per-slot buffer has N entries and every flag of open_ one per case
// branch, from construction.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void EventNetwork::reset_topology() {
  std::ranges::fill(open_, std::uint8_t{0});
  std::ranges::fill(ports_, 0U);
  std::ranges::fill(removed_, Complex{});
}

void EventNetwork::apply_change(const ScheduledChange& sc) {
  if (sc.kind == TimedChange::Kind::BranchOpen) {
    open_.at(sc.branch) = 1;
  }
}

/// The root of `slot`: every parent is at most its child (union by the
/// smaller root), so the walk ends within `slot` steps.
std::size_t EventNetwork::find(std::size_t slot) const {
  while (parent_[slot] != slot) {
    slot = parent_[slot];
  }
  return slot;
}

/// The union-find over the built branches that are closed after the event
/// (S1: by branch, so parallel circuits count one by one), in branch
/// order, then every parent set to its root and the ports summed per
/// root.
void EventNetwork::join_components(const Network& net) {
  for (std::size_t s = 0; s < n_; ++s) {
    parent_[s] = s;
  }
  for (std::size_t k = 0; k < open_.size(); ++k) {
    const auto [from, to] = net.branch_slots(k);
    if (from < 0 || open_[k] != 0) {
      continue;
    }
    const std::size_t a = find(static_cast<std::size_t>(from));
    const std::size_t b = find(static_cast<std::size_t>(to));
    parent_[std::max(a, b)] = std::min(a, b);
  }
  std::ranges::fill(comp_ports_, 0U);
  for (std::size_t s = 0; s < n_; ++s) {
    parent_[s] = parent_[parent_[s]];  // parent_[s] < s is a root already
    comp_ports_[parent_[s]] += ports_[s];
  }
}

/// M_new from `net`'s current values plus the stores' switching
/// admittances on the diagonal (the same before and after the instant, so
/// they cancel from the right side) and the right side (Y_old
/// - Y_new) V_k - I_rem into dv_.
void EventNetwork::assemble(const Network& net, std::span<const Complex> v_pu) {
  std::ranges::fill(m_, Complex{});
  const std::span<const Complex> values = net.current();
  for (std::size_t e = 0; e < values.size(); ++e) {
    const Network::Entry en = net.entry(e);
    m_[(static_cast<std::size_t>(en.row) * n_) + static_cast<std::size_t>(en.col)] = values[e];
  }
  for (std::size_t s = 0; s < n_; ++s) {
    m_[(s * n_) + s] += y60_[s];
  }
  net.multiply(v_pu, y_new_v_);
  for (std::size_t s = 0; s < n_; ++s) {
    dv_[s] = y_old_v_[s] - y_new_v_[s] - removed_[s];
  }
}

/// The rows and columns of every slot of a part with no in-service
/// machine set to the identity and its right side to 0. The matrix is block
/// diagonal by components, so the machines' blocks are unchanged.
void EventNetwork::free_to_identity() {
  for (std::size_t s = 0; s < n_; ++s) {
    if (comp_ports_[parent_[s]] != 0) {
      continue;
    }
    for (std::size_t j = 0; j < n_; ++j) {
      m_[(s * n_) + j] = Complex{};
      m_[(j * n_) + s] = Complex{};
    }
    m_[(s * n_) + s] = Complex{1.0, 0.0};
    dv_[s] = Complex{};
  }
}

void EventNetwork::factor_and_solve(const Network& net, std::span<const Complex> v_pu, double t_s) {
  join_components(net);
  assemble(net, v_pu);
  free_to_identity();
  column_thresholds();
  if (const std::optional<DenseLuRefusal> refused = dense_lu_factor(m_, n_, n_, perm_, col_min_)) {
    const std::size_t k = refused->column;
    throw SolverError(std::format(
        "rms: the stator DC model at t = {} s: the post-event network is singular at bus {} "
        "(pivot |{:.3g}| against its column's largest entry {:.3g}: a part that holds a machine "
        "is resonant at 60 Hz)",
        t_s, net.bus_number(static_cast<int>(k)), std::sqrt(refused->pivot_norm2),
        std::sqrt(col_min_[k]) / kSingularPivotTol));
  }
  dense_lu_solve(m_, n_, n_, perm_, dv_);
}

/// kSingularPivotTol^2 times the largest |entry|^2 of each column of the
/// assembled matrix (col_min_), and the largest of all (max_entry_).
void EventNetwork::column_thresholds() {
  std::ranges::fill(col_min_, 0.0);
  for (std::size_t i = 0; i < n_; ++i) {
    for (std::size_t j = 0; j < n_; ++j) {
      col_min_[j] = std::max(col_min_[j], util::norm2(m_[(i * n_) + j]));
    }
  }
  max_entry_ = 0.0;
  for (double& c : col_min_) {
    max_entry_ = std::max(max_entry_, std::sqrt(c));
    c *= kSingularPivotTol * kSingularPivotTol;
  }
}

double EventNetwork::growth_factor() const {
  double u = 0.0;
  for (std::size_t i = 0; i < n_; ++i) {
    for (std::size_t j = i; j < n_; ++j) {
      u = std::max(u, util::magnitude(m_[(i * n_) + j]));
    }
  }
  return u / max_entry_;
}

bool EventNetwork::holds_machine(int slot) const {
  return comp_ports_[parent_.at(static_cast<std::size_t>(slot))] != 0;
}

std::size_t EventNetwork::component(int slot) const {
  return parent_.at(static_cast<std::size_t>(slot));
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void solve_event(EventNetwork& ev, const Network& net, std::span<const ScheduledChange> changes,
                 std::size_t k, std::span<const std::unique_ptr<DeviceStore>> stores,
                 std::span<const Complex> v_pu, double t_s) {
  ev.reset_topology();
  for (const ScheduledChange& sc : changes) {
    if (active_at(sc, k)) {
      ev.apply_change(sc);
    }
  }
  for (const auto& s : stores) {
    s->switching_ports(ev.ports());
    s->removed_injections(k, ev.removed());
  }
  ev.factor_and_solve(net, v_pu, t_s);
}

StatorDcBytes stator_dc_bytes(std::size_t slots, std::size_t branches, std::size_t machines,
                              std::size_t inductors) {
  return {.event_network = EventNetwork::bytes(slots, branches),
          .dc_network = DcNetwork::bytes(slots, inductors),
          .machines = GenrouRmsStore::dc_bytes(machines, inductors)};
}

void check_stator_dc_bytes(const StatorDcBytes& need, std::size_t slots, std::size_t machines,
                           std::size_t inductors, std::size_t limit_bytes) {
  if (need.total() > limit_bytes) {
    throw NetlistError(std::format(
        "rms: stator_dc_terms needs {} B: {} B for the event-time network of {} buses "
        "(EventNetwork::bytes, 16 N^2 for its dense matrix), {} B for the DC network of {} "
        "inductors (DcNetwork::bytes, 72 n_s^2 for its loop basis and modes) and {} B for the DC "
        "buffers of {} machines (GenrouRmsStore::dc_bytes); the "
        "limit is kMaxStatorDcBytes = {} B. Run the case with [rms] stator_dc_terms = false",
        need.total(), need.event_network, slots, need.dc_network, inductors, need.machines,
        machines, limit_bytes));
  }
}

}  // namespace dommel::rms::detail
