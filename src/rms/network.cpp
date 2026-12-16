#include "rms/network.hpp"

#include "dommel/errors.hpp"

#include "emt/csc_pattern.hpp"
#include "util/magnitude.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <format>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::rms::detail {

Complex open_from_end_term(const pf::detail::BranchEntries& y, std::string_view label) {
  const double yff_norm = (y.yff.real() * y.yff.real()) + (y.yff.imag() * y.yff.imag());
  if (yff_norm == 0.0) {
    throw NetlistError("branch " + std::string(label) +
                       ": y_ff = 0, so the end its breaker opens has no admittance to eliminate");
  }
  const Complex num = util::multiply(util::multiply(y.ytf, y.yft), std::conj(y.yff));
  return {num.real() / yff_norm, num.imag() / yff_norm};
}

namespace {

bool entry_before(const Network::Entry& a, const Network::Entry& b) {
  return a.row < b.row || (a.row == b.row && a.col < b.col);
}

bool entry_same(const Network::Entry& a, const Network::Entry& b) {
  return a.row == b.row && a.col == b.col;
}

}  // namespace

Network::Network(const grid::Case& c, const pf::Solution& sol, const build::detail::Topology& topo,
                 LoadModel loads)
    : slot_of_(c.buses.size(), -1), number_of_(c.buses.size(), 0), f_hz_(c.f_hz) {
  for (std::size_t b = 0; b < c.buses.size(); ++b) {
    number_of_.at(b) = c.buses.at(b).number;
    if (topo.bus.at(b)) {
      slot_of_.at(b) = static_cast<int>(bus_index_of_.size());
      bus_index_of_.push_back(b);
    }
  }
  const pf::detail::ComplexSparse ybus = pf::detail::build_ybus(c, sol.tap);
  collect_entries(ybus);
  fill_base(ybus);
  if (loads == LoadModel::ConstantImpedance) {
    add_loads(c, sol, topo);
  }
  collect_dc_shunts(c, sol, topo, loads);
  build_pattern();
  map_branches(c, sol, topo);
  values_.assign(pattern_.row_idx.size(), 0.0);
  apply({});
}

/// Every Y_bus entry between two built buses, in slots, plus the diagonal
/// of every built bus (a bus with a generator and no branch has none in
/// Y_bus and still needs its block for the device's injection and the
/// Jacobian's block).
void Network::collect_entries(const pf::detail::ComplexSparse& ybus) {
  for (int i = 0; i < ybus.outerSize(); ++i) {
    for (pf::detail::ComplexSparse::InnerIterator it(ybus, i); it; ++it) {
      const int row = slot_of_.at(static_cast<std::size_t>(it.row()));
      const int col = slot_of_.at(static_cast<std::size_t>(it.col()));
      if (row >= 0 && col >= 0) {
        entries_.push_back({.row = row, .col = col});
      }
    }
  }
  for (std::size_t s = 0; s < size(); ++s) {
    entries_.push_back({.row = static_cast<int>(s), .col = static_cast<int>(s)});
  }
  std::ranges::sort(entries_, entry_before);
  const auto dup = std::ranges::unique(entries_, entry_same);
  entries_.erase(dup.begin(), dup.end());
  base_.assign(entries_.size(), Complex{});
  current_.assign(entries_.size(), Complex{});
}

int Network::bus_index_of_number(int number) const {
  const auto it = std::ranges::find(number_of_, number);
  return it == number_of_.end() ? -1 : static_cast<int>(it - number_of_.begin());
}

std::size_t Network::find_entry(int row, int col) const {
  const Entry key{.row = row, .col = col};
  const auto it = std::ranges::lower_bound(entries_, key, entry_before);
  if (it == entries_.end() || !entry_same(*it, key)) {
    throw Error("rms network: entry (" + std::to_string(row) + ", " + std::to_string(col) +
                ") is not in the pattern");
  }
  return static_cast<std::size_t>(it - entries_.begin());
}

void Network::fill_base(const pf::detail::ComplexSparse& ybus) {
  for (int i = 0; i < ybus.outerSize(); ++i) {
    for (pf::detail::ComplexSparse::InnerIterator it(ybus, i); it; ++it) {
      const int row = slot_of_.at(static_cast<std::size_t>(it.row()));
      const int col = slot_of_.at(static_cast<std::size_t>(it.col()));
      if (row >= 0 && col >= 0) {
        base_.at(find_entry(row, col)) = it.value();
      }
    }
  }
}

/// y_L = conj(S0) / |V0|^2 of every in-service load at a built bus,
/// on its diagonal; the passivity refusal first, as the EMT builder's.
void Network::add_loads(const grid::Case& c, const pf::Solution& sol,
                        const build::detail::Topology& t) {
  for (const grid::Load& load : c.loads) {
    if (!build::detail::load_is_built(c, t, load)) {
      continue;
    }
    const std::size_t b = c.bus_index(load.bus);
    const double v0_pu = sol.vm.at(b);
    build::detail::require_passive_load(load, v0_pu);
    add_diagonal(slot_of_.at(b), build::detail::load_admittance_pu(load, v0_pu));
  }
}

/// dc_elements()'s loads and shunts: the EMT builder's element choices,
/// src/build/three_phase.cpp add_load_branch (z0 = v0^2 / conj(S0): r with
/// P0, x with Q0; an inductor for x > 0, a capacitor for x < 0, a lone
/// resistor for x = 0) and add_fixed_shunt (a resistor for Gs, an inductor
/// for Bs < 0). The load's series z0 is 1 / y_L, the constant-impedance
/// admittance, formed in real arithmetic.
void Network::collect_dc_shunts(const grid::Case& c, const pf::Solution& sol,
                                const build::detail::Topology& t, LoadModel loads) {
  const auto add_inductor = [this](int slot, double r_pu, double x_pu) {
    dc_shunts_.inductors.push_back({.from = slot,
                                    .to = kGround,
                                    .ratio = 1.0,
                                    .r_pu = r_pu,
                                    .x_pu = x_pu,
                                    .branch = kNoBranch,
                                    .owner = nullptr,
                                    .device = 0});
  };
  for (std::size_t b = 0; b < c.buses.size(); ++b) {
    const grid::Bus& bus = c.buses.at(b);
    const int slot = slot_of_.at(b);
    if (slot < 0) {
      continue;
    }
    if (bus.gs != 0.0) {
      dc_shunts_.conductances.push_back({.slot = slot, .g_pu = bus.gs});
    }
    if (bus.bs < 0.0) {
      add_inductor(slot, 0.0, -1.0 / bus.bs);
    }
  }
  if (loads != LoadModel::ConstantImpedance) {
    return;
  }
  for (const grid::Load& load : c.loads) {
    if (!build::detail::load_is_built(c, t, load)) {
      continue;
    }
    const std::size_t b = c.bus_index(load.bus);
    const Complex y = build::detail::load_admittance_pu(load, sol.vm.at(b));
    const double y2 = (y.real() * y.real()) + (y.imag() * y.imag());
    if (y.imag() < 0.0) {  // Q0 > 0: z0 = conj(y) / |y|^2, a series R-L
      add_inductor(slot_of_.at(b), y.real() / y2, -y.imag() / y2);
    } else if (y.imag() == 0.0 && y.real() > 0.0) {
      dc_shunts_.conductances.push_back({.slot = slot_of_.at(b), .g_pu = y.real()});
    }
  }
}

void Network::dc_elements(DcElements& out) const {
  for (std::size_t k = 0; k < branches_.size(); ++k) {
    const BuiltBranch& b = branches_.at(k);
    if (!branch_built_.at(k)) {
      continue;
    }
    if (!(b.x_pu > 0.0) || !(b.r_pu >= 0.0)) {
      throw NetlistError(std::format(
          "rms: stator_dc_terms: branch {} has r = {} pu and x = {} pu; the DC network "
          "holds a branch as a series inductor, so it needs x > 0 "
          "(x <= 0 is a series capacitor, which the EMT builder refuses too) and r >= 0. Run the "
          "case with [rms] stator_dc_terms = false",
          b.label, b.r_pu, b.x_pu));
    }
    out.inductors.push_back({.from = b.from_slot,
                             .to = b.to_slot,
                             .ratio = 1.0 / b.tap,
                             .r_pu = b.r_pu,
                             .x_pu = b.x_pu,
                             .branch = k,
                             .owner = nullptr,
                             .device = 0});
  }
  out.inductors.insert(out.inductors.end(), dc_shunts_.inductors.begin(),
                       dc_shunts_.inductors.end());
  for (const DcElements::Conductance& g : dc_shunts_.conductances) {
    if (!(g.g_pu >= 0.0)) {
      throw NetlistError(std::format(
          "rms: stator_dc_terms: bus {} has a shunt conductance Gs = {} pu; the DC network "
          "holds it as a resistance to ground, and a negative one "
          "can make a DC mode grow, so it needs Gs >= 0 (the EMT builder refuses Gs < 0 "
          "too). Run the case with [rms] stator_dc_terms = false",
          bus_number(g.slot), g.g_pu));
    }
  }
  out.conductances.insert(out.conductances.end(), dc_shunts_.conductances.begin(),
                          dc_shunts_.conductances.end());
}

void Network::add_diagonal(int slot, Complex y_pu) {
  if (sealed_) {
    // Derivation, the handle_event invariant.
    throw std::logic_error("rms network: add_diagonal at slot " + std::to_string(slot) +
                           " after seal(): the base values are fixed from prepare() on");
  }
  base_.at(find_entry(slot, slot)) += y_pu;
}

/// [[G, -B], [B, G]] acting on [Re V; Im V]: complex entry (i, k)
/// gives the real entries (i, k), (i, k + N), (i + N, k), (i + N, k + N).
void Network::build_pattern() {
  const int n = static_cast<int>(size());
  emt::detail::PatternBuilder pb;
  for (const Entry& e : entries_) {
    pb.add(e.row, e.col);
    pb.add(e.row, e.col + n);
    pb.add(e.row + n, e.col);
    pb.add(e.row + n, e.col + n);
  }
  pattern_ = pb.build(2 * n);
  real_slot_.reserve(entries_.size());
  for (const Entry& e : entries_) {
    real_slot_.push_back({emt::detail::find_slot(pattern_, e.row, e.col),
                          emt::detail::find_slot(pattern_, e.row, e.col + n),
                          emt::detail::find_slot(pattern_, e.row + n, e.col),
                          emt::detail::find_slot(pattern_, e.row + n, e.col + n)});
  }
}

/// The entries of every built branch, as build_ybus formed them, and the
/// to-end term an opening leaves, for branch_open_change.
void Network::map_branches(const grid::Case& c, const pf::Solution& sol,
                           const build::detail::Topology& topo) {
  branch_built_ = topo.branch;
  branches_.reserve(c.branches.size());
  for (std::size_t k = 0; k < c.branches.size(); ++k) {
    const grid::Branch& br = c.branches.at(k);
    if (!topo.branch.at(k)) {
      branches_.push_back({.from_slot = -1,
                           .to_slot = -1,
                           .y = {},
                           .open_to_term = {},
                           .r_pu = 0.0,
                           .x_pu = 0.0,
                           .tap = 1.0,
                           .label = {}});
      continue;
    }
    const pf::detail::BranchEntries y = pf::detail::branch_entries(br, sol.tap.at(k));
    std::string label = build::detail::branch_label(br.from, br.to, br.id);
    const Complex open_to = open_from_end_term(y, label);
    branches_.push_back({.from_slot = slot_of_.at(c.bus_index(br.from)),
                         .to_slot = slot_of_.at(c.bus_index(br.to)),
                         .y = y,
                         .open_to_term = open_to,
                         .r_pu = br.r,
                         .x_pu = br.x,
                         .tap = sol.tap.at(k),
                         .label = std::move(label)});
  }
}

std::array<int, 4> Network::diagonal_slots(int slot) const {
  return real_slot_.at(find_entry(slot, slot));
}

Change Network::diagonal_change(int slot, Complex y_pu) const {
  Change ch{.terms = {}, .count = 1};
  ch.terms.at(0) = {.entry = find_entry(slot, slot), .y_pu = y_pu};
  return ch;
}

Change Network::branch_open_change(std::size_t branch) const {
  if (!branch_built_.at(branch)) {
    throw Error("rms network: branch " + std::to_string(branch) + " is not built");
  }
  const BuiltBranch& b = branches_.at(branch);
  return Change{.terms = {{{.entry = find_entry(b.from_slot, b.from_slot), .y_pu = -b.y.yff},
                           {.entry = find_entry(b.from_slot, b.to_slot), .y_pu = -b.y.yft},
                           {.entry = find_entry(b.to_slot, b.from_slot), .y_pu = -b.y.ytf},
                           {.entry = find_entry(b.to_slot, b.to_slot), .y_pu = -b.open_to_term}}},
                .count = 4};
}

// Fixed-size terms and the real slots are indexed with operator[] after the
// bounds were set by construction.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

void Network::apply(std::span<const Change> active) {
  std::ranges::copy(base_, current_.begin());
  for (const Change& ch : active) {
    for (std::size_t t = 0; t < ch.count; ++t) {
      current_[ch.terms[t].entry] += ch.terms[t].y_pu;
    }
  }
  values_from_current();
  ++epoch_;
}

void Network::values_from_current() {
  for (std::size_t e = 0; e < entries_.size(); ++e) {
    const double g = current_[e].real();
    const double b = current_[e].imag();
    const std::array<int, 4>& s = real_slot_[e];
    values_[static_cast<std::size_t>(s[0])] = g;
    values_[static_cast<std::size_t>(s[1])] = -b;
    values_[static_cast<std::size_t>(s[2])] = b;
    values_[static_cast<std::size_t>(s[3])] = g;
  }
}

void Network::multiply(std::span<const Complex> v, std::span<Complex> out) const {
  std::ranges::fill(out, Complex{});
  for (std::size_t e = 0; e < entries_.size(); ++e) {
    const Entry& en = entries_[e];
    out[static_cast<std::size_t>(en.row)] +=
        util::multiply(current_[e], v[static_cast<std::size_t>(en.col)]);
  }
}

double Network::infinity_norm(std::span<const double> values, std::span<double> row_sum) const {
  if (row_sum.empty()) {
    return 0.0;
  }
  std::ranges::fill(row_sum, 0.0);
  const std::size_t n = static_cast<std::size_t>(pattern_.n);
  for (std::size_t col = 0; col < n; ++col) {
    const auto first = static_cast<std::size_t>(pattern_.col_ptr[col]);
    const auto last = static_cast<std::size_t>(pattern_.col_ptr[col + 1]);
    for (std::size_t p = first; p < last; ++p) {
      row_sum[static_cast<std::size_t>(pattern_.row_idx[p])] += std::abs(values[p]);
    }
  }
  return std::ranges::max(row_sum);
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)

}  // namespace dommel::rms::detail
