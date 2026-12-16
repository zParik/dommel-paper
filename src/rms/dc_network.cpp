#include "rms/dc_network.hpp"

#include "dommel/errors.hpp"

#include "rms/switching_network.hpp"
#include "util/held_bytes.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <format>
#include <memory>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace dommel::rms::detail {

namespace {

/// A slot index of a non-ground end.
std::size_t slot_index(int end) {
  return static_cast<std::size_t>(end);
}

/// No tree element (tree_ of a node the forest has not reached).
constexpr std::size_t kNoElement = static_cast<std::size_t>(-1);

}  // namespace

DcElements DcNetwork::elements_of(const Network& net,
                                  std::span<const std::unique_ptr<DeviceStore>> stores) {
  DcElements out;
  net.dc_elements(out);
  for (const auto& s : stores) {
    s->dc_elements(out);
  }
  return out;
}

DcNetwork::DcNetwork(const Network& net, std::span<const std::unique_ptr<DeviceStore>> stores)
    : modes_(0), wb_rad_s_(2.0 * std::numbers::pi * net.f_hz()) {
  const DcElements el = elements_of(net, stores);
  const std::size_t n = el.inductors.size();
  const std::size_t slots = net.size();
  from_.resize(n);
  to_.resize(n);
  ratio_.resize(n);
  r_.resize(n);
  x_.resize(n);
  y_.resize(n);
  branch_.resize(n);
  owner_.resize(n);
  device_.resize(n);
  for (std::size_t e = 0; e < n; ++e) {
    const DcElements::Inductor& l = el.inductors.at(e);
    from_.at(e) = l.from;
    to_.at(e) = l.to;
    ratio_.at(e) = l.ratio;
    r_.at(e) = l.r_pu;
    x_.at(e) = l.x_pu;
    y_.at(e) = util::divide(Complex{1.0, 0.0}, Complex{l.r_pu, l.x_pu});
    branch_.at(e) = l.branch;
    owner_.at(e) = l.owner;
    device_.at(e) = l.device;
  }
  present_.assign(n, kPresent);  // the topology at prepare: every element in service
  was_present_.assign(n, kPresent);
  x0_.assign(n, Complex{});
  c_.assign(n, Complex{});
  decay_.assign(n, Complex{});
  u_.assign(n, 0.0);
  g_base_.assign(slots, 0.0);
  for (const DcElements::Conductance& g : el.conductances) {
    g_base_.at(slot_index(g.slot)) += g.g_pu;
  }
  g_ = g_base_;
  order_.assign(slots, 0);
  tree_.assign(slots, kNoElement);
  reached_.assign(slots, 0);
  build_incidence(slots);
  basis_.assign(n * n, 0.0);
  w_.assign(n * n, 0.0);
  modes_ = DcModes(n);
}

std::size_t DcNetwork::bytes(std::size_t slots, std::size_t inductors) {
  const std::size_t n = inductors;
  const std::size_t per_inductor = (2 * sizeof(int)) + (3 * sizeof(double)) + sizeof(Complex) +
                                   sizeof(std::size_t) + sizeof(const DeviceStore*) +
                                   sizeof(std::size_t) + 2 + (3 * sizeof(Complex)) +
                                   sizeof(double) + (2 * sizeof(std::size_t));
  const std::size_t per_slot =
      (2 * sizeof(double)) + (2 * sizeof(std::size_t)) + 1 + sizeof(std::size_t);
  return (n * per_inductor) + (slots * per_slot) + sizeof(std::size_t) +
         (2 * n * n * sizeof(double)) + DcModes::bytes_for(n);
}

std::size_t DcNetwork::buffer_bytes() const {
  using util::held_bytes;
  return held_bytes(from_) + held_bytes(to_) + held_bytes(ratio_) + held_bytes(r_) +
         held_bytes(x_) + held_bytes(y_) + held_bytes(branch_) + held_bytes(owner_) +
         held_bytes(device_) + held_bytes(present_) + held_bytes(was_present_) + held_bytes(x0_) +
         held_bytes(c_) + held_bytes(decay_) + held_bytes(u_) + held_bytes(g_base_) +
         held_bytes(g_) + held_bytes(order_) + held_bytes(tree_) + held_bytes(reached_) +
         held_bytes(adj_ptr_) + held_bytes(adj_) + held_bytes(basis_) + held_bytes(w_) +
         modes_.bytes();
}

std::size_t DcNetwork::element_of(const DeviceStore* owner, std::size_t device) const {
  for (std::size_t e = 0; e < owner_.size(); ++e) {
    if (owner_.at(e) == owner && device_.at(e) == device) {
      return e;
    }
  }
  throw std::logic_error(
      std::format("DcNetwork: no element of device {} of the store asked for", device));
}

DcElements::Inductor DcNetwork::inductor(std::size_t e) const {
  return {.from = from_.at(e),
          .to = to_.at(e),
          .ratio = ratio_.at(e),
          .r_pu = r_.at(e),
          .x_pu = x_.at(e),
          .branch = branch_.at(e),
          .owner = owner_.at(e),
          .device = device_.at(e)};
}

// Every per-inductor buffer has n_s entries, every per-slot one N, the
// matrices n_s x n_s, from construction; slots come from the element list.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

/// The inductors at each slot, in element order (a CSR over slots).
void DcNetwork::build_incidence(std::size_t slots) {
  adj_ptr_.assign(slots + 1, 0);
  for (std::size_t e = 0; e < from_.size(); ++e) {
    for (const int end : {from_[e], to_[e]}) {
      if (end != kGround) {
        ++adj_ptr_[slot_index(end) + 1];
      }
    }
  }
  for (std::size_t s = 0; s < slots; ++s) {
    adj_ptr_[s + 1] += adj_ptr_[s];
  }
  adj_.assign(2 * from_.size(), 0);  // two ends an element at most (bytes()'s count)
  std::vector<std::size_t> fill(adj_ptr_.begin(), adj_ptr_.end() - 1);
  for (std::size_t e = 0; e < from_.size(); ++e) {
    for (const int end : {from_[e], to_[e]}) {
      if (end != kGround) {
        adj_[fill[slot_index(end)]++] = e;
      }
    }
  }
}

Complex DcNetwork::share(std::size_t e, std::size_t k) const {
  if (k >= modes_.size()) {
    throw std::logic_error(std::format("DcNetwork: mode {} of {}", k, modes_.size()));
  }
  return w_.at((e * from_.size()) + k) * c_[k];
}

Complex DcNetwork::dc_pu(std::size_t e) const {
  Complex sum{};
  for (std::size_t k = 0; k < modes_.size(); ++k) {
    sum += share(e, k);
  }
  return sum;
}

Complex DcNetwork::dc_pu(std::size_t e, double t_s) const {
  Complex sum{};
  for (std::size_t k = 0; k < modes_.size(); ++k) {
    sum += util::multiply(share(e, k), decay_factor({modes_.lambda(k), wb_rad_s_}, t_s - t_e_));
  }
  return sum;
}

/// Every inductor's DC at t_s from the last event's coordinates,
/// in closed form (one exp, cos and sin per mode); 0 before the first event.
void DcNetwork::carry(double t_s) {
  const std::size_t n = from_.size(), m = modes_.size();
  std::ranges::fill(x0_, Complex{});
  if (!has_state_) {
    return;
  }
  for (std::size_t k = 0; k < m; ++k) {
    decay_[k] = util::multiply(c_[k], decay_factor({modes_.lambda(k), wb_rad_s_}, t_s - t_e_));
  }
  for (std::size_t e = 0; e < n; ++e) {
    Complex sum{};
    for (std::size_t k = 0; k < m; ++k) {
      sum += w_[(e * n) + k] * decay_[k];
    }
    x0_[e] = sum;
  }
}

/// Every element present but an opened branch's and a store's
/// device out of service (absent), and the elements of a part that holds
/// no in-service machine (apart: in service, but they reach no machine, so
/// their DC is dropped).
void DcNetwork::set_presence(const EventNetwork& ev,
                             std::span<const std::unique_ptr<DeviceStore>> stores) {
  std::ranges::copy(present_, was_present_.begin());
  std::ranges::fill(present_, kPresent);
  for (const auto& s : stores) {
    s->dc_presence(present_);
  }
  for (std::size_t e = 0; e < from_.size(); ++e) {
    if (present_[e] == kAbsent) {
      continue;
    }
    if (branch_[e] != kNoBranch && ev.branch_open(branch_[e])) {
      present_[e] = kAbsent;
    } else if (!ev.holds_machine(from_[e] != kGround ? from_[e] : to_[e])) {
      present_[e] = kApart;
    }
  }
}

/// The base conductances plus every fault active at step k (1 / r_pu at
/// its slot, the change's own value).
void DcNetwork::set_conductances(const Network& net, std::span<const ScheduledChange> changes,
                                 std::size_t k) {
  std::ranges::copy(g_base_, g_.begin());
  for (const ScheduledChange& sc : changes) {
    if (sc.kind == TimedChange::Kind::BusFault && active_at(sc, k)) {
      const Change::Term& t = sc.change.terms.at(0);
      g_.at(static_cast<std::size_t>(net.entry(t.entry).row)) += t.y_pu.real();
    }
  }
}

/// (A^T v)_e = ratio_e v_from - v_to, a ground end at 0.
Complex DcNetwork::incidence_product(std::size_t e, std::span<const Complex> v) const {
  Complex out{};
  if (from_[e] != kGround) {
    out += ratio_[e] * v[slot_index(from_[e])];
  }
  if (to_[e] != kGround) {
    out -= v[slot_index(to_[e])];
  }
  return out;
}

/// A_se: ratio_e at e's from end, -1 at its to end.
double DcNetwork::coefficient(std::size_t e, std::size_t slot) const {
  return from_[e] != kGround && slot_index(from_[e]) == slot ? ratio_[e] : -1.0;
}

/// The cut-set jump of every present inductor from the carried
/// state x0_ (x(t_k-)), before the projection: x_e - y_e (A^T dV)_e for
/// one in service before (present, or apart with its DC held at 0: it
/// kept its total current through the instant), -y_e (A^T V_+)_e for one
/// the event adds, 0 for one absent or apart.
void DcNetwork::jump(std::span<const Complex> dv, std::span<const Complex> v_pu) {
  for (std::size_t e = 0; e < from_.size(); ++e) {
    if (present_[e] != kPresent) {
      x0_[e] = Complex{};
    } else if (was_present_[e] != kAbsent) {
      x0_[e] -= util::multiply(y_[e], incidence_product(e, dv));
    } else {
      x0_[e] = -util::multiply(y_[e], incidence_product(e, v_pu) + incidence_product(e, dv));
    }
  }
}

/// Ground and every resistive slot: the reference the forest grows from.
bool DcNetwork::reference(int end) const {
  return end == kGround || g_[slot_index(end)] != 0.0;
}

/// Whether the forest may take the non-reference end `end` through the
/// present inductor e: not reached yet.
bool DcNetwork::open_end(int end, std::size_t e) const {
  return present_[e] == kPresent && !reference(end) && reached_[slot_index(end)] == 0;
}

/// Slot `end` reached through inductor e, its tree element.
void DcNetwork::reach(int end, std::size_t e) {
  const std::size_t s = slot_index(end);
  reached_[s] = 1;
  tree_[s] = e;
  order_[reached_count_++] = s;
}

/// The end of inductor e other than slot s.
int DcNetwork::other_end(std::size_t e, std::size_t s) const {
  return (from_[e] != kGround && slot_index(from_[e]) == s) ? to_[e] : from_[e];
}

/// The breadth-first forest from the reference (ground and every
/// resistive slot) over the present inductors: order_ the reached
/// non-resistive slots, tree_ the element to each one's parent. First every
/// slot one inductor away from the reference, in element order, then
/// breadth first from those.
void DcNetwork::forest() {
  std::ranges::fill(reached_, std::uint8_t{0});
  std::ranges::fill(tree_, kNoElement);
  reached_count_ = 0;
  for (std::size_t e = 0; e < from_.size(); ++e) {
    for (const auto& [end, other] : {std::pair{from_[e], to_[e]}, std::pair{to_[e], from_[e]}}) {
      if (reference(other) && open_end(end, e)) {
        reach(end, e);
      }
    }
  }
  for (std::size_t i = 0; i < reached_count_; ++i) {
    const std::size_t s = order_[i];
    for (std::size_t p = adj_ptr_[s]; p < adj_ptr_[s + 1]; ++p) {
      const std::size_t e = adj_[p];
      const int other = other_end(e, s);
      if (open_end(other, e)) {
        reach(other, e);
      }
    }
  }
}

/// The loop basis N: one column per present inductor that is no tree
/// element, in element order. std::logic_error for a present inductor at a
/// slot the forest did not reach (a part with no path to the reference,
/// which only a machine-free part can be, and those are apart). Returns
/// n_loop.
std::size_t DcNetwork::loop_basis() {
  std::size_t loops = 0;
  for (std::size_t e = 0; e < from_.size(); ++e) {
    if (present_[e] != kPresent) {
      continue;
    }
    bool tree = false;
    for (const int end : {from_[e], to_[e]}) {
      if (reference(end)) {
        continue;
      }
      if (reached_[slot_index(end)] == 0) {
        throw std::logic_error(
            std::format("DcNetwork: inductor {} reaches slot {}, which has no path to ground or a "
                        "resistance",
                        e, end));
      }
      tree = tree || tree_[slot_index(end)] == e;
    }
    if (!tree) {
      loop_vector(e, loops++);
    }
  }
  return loops;
}

/// Column `column` of N for the co-tree inductor f: x_f = 1, then KCL at
/// every reached slot in reverse breadth-first order solved for its tree
/// element.
void DcNetwork::loop_vector(std::size_t f, std::size_t column) {
  const std::size_t n = from_.size();
  for (std::size_t e = 0; e < n; ++e) {
    basis_[(e * n) + column] = 0.0;
  }
  basis_[(f * n) + column] = 1.0;
  for (std::size_t i = reached_count_; i-- > 0;) {
    const std::size_t s = order_[i];
    const std::size_t t = tree_[s];
    double sum = 0.0;
    for (std::size_t p = adj_ptr_[s]; p < adj_ptr_[s + 1]; ++p) {
      const std::size_t e = adj_[p];
      if (e != t && present_[e] == kPresent) {
        sum += coefficient(e, s) * basis_[(e * n) + column];
      }
    }
    basis_[(t * n) + column] = -sum / coefficient(t, s);
  }
}

/// M_X = N^T X N and M_R = N^T R N + sum over the resistive slots
/// of u u^T / g, u = A_s N, into DcModes' inputs.
void DcNetwork::form_matrices(std::size_t loops) {
  const std::size_t n = from_.size();
  const std::span<double> mx = modes_.reactance(), mr = modes_.resistance();
  for (std::size_t k = 0; k < loops; ++k) {
    for (std::size_t l = k; l < loops; ++l) {
      double sx = 0.0, sr = 0.0;
      for (std::size_t e = 0; e < n; ++e) {
        const double p = basis_[(e * n) + k] * basis_[(e * n) + l];
        sx += x_[e] * p;
        sr += r_[e] * p;
      }
      mx[(k * n) + l] = mx[(l * n) + k] = sx;
      mr[(k * n) + l] = mr[(l * n) + k] = sr;
    }
  }
  for (std::size_t s = 0; s < g_.size(); ++s) {
    if (g_[s] == 0.0) {
      continue;
    }
    std::fill_n(u_.begin(), loops, 0.0);
    for (std::size_t p = adj_ptr_[s]; p < adj_ptr_[s + 1]; ++p) {
      const std::size_t e = adj_[p];
      for (std::size_t k = 0; k < loops; ++k) {
        u_[k] += coefficient(e, s) * basis_[(e * n) + k];
      }
    }
    for (std::size_t k = 0; k < loops; ++k) {
      for (std::size_t l = 0; l < loops; ++l) {
        mr[(k * n) + l] += u_[k] * u_[l] / g_[s];
      }
    }
  }
}

/// W = N V and c = W^T X x0.
void DcNetwork::coordinates(std::size_t loops) {
  const std::size_t n = from_.size();
  for (std::size_t e = 0; e < n; ++e) {
    for (std::size_t k = 0; k < loops; ++k) {
      double sum = 0.0;
      for (std::size_t j = 0; j < loops; ++j) {
        sum += basis_[(e * n) + j] * modes_.v(j, k);
      }
      w_[(e * n) + k] = sum;
    }
  }
  for (std::size_t k = 0; k < loops; ++k) {
    Complex sum{};
    for (std::size_t e = 0; e < n; ++e) {
      sum += (w_[(e * n) + k] * x_[e]) * x0_[e];
    }
    c_[k] = sum;
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void DcNetwork::on_event(const Network& net, const EventNetwork& ev,
                         std::span<const ScheduledChange> changes, std::size_t k,
                         std::span<const std::unique_ptr<DeviceStore>> stores,
                         std::span<const Complex> v_pu, double t_s) {
  carry(t_s);
  set_presence(ev, stores);
  set_conductances(net, changes, k);
  jump(ev.dv(), v_pu);
  forest();
  const std::size_t loops = loop_basis();
  form_matrices(loops);
  try {
    modes_.solve(loops, wb_rad_s_, "the DC network's modes");
  } catch (const SolverError& e) {
    throw SolverError(std::format("rms: the stator DC model at t = {} s: {}", t_s, e.what()));
  }
  coordinates(loops);
  t_e_ = t_s;
  has_state_ = true;
}

}  // namespace dommel::rms::detail
