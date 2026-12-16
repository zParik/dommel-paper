#pragma once

// The RMS network: Y_aug = Y_bus (the
// power flow's, at the solved taps) + the constant-impedance loads (none
// when the loads are ZIP devices) + the device stores' diagonal
// admittances, over the built buses only, with its
// real 2N x 2N form [[G, -B], [B, G]] on a fixed CSC pattern. Events change
// values on entries the pattern already holds: apply()
// recomputes the values from the base and the active changes without
// allocating. Internal to src/rms.

#include "dommel/grid/case.hpp"
#include "dommel/pf/power_flow.hpp"

#include "build/case_topology.hpp"
#include "emt/csc_pattern.hpp"
#include "pf/network.hpp"
#include "rms/dc_elements.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::rms::detail {

using Complex = std::complex<double>;

/// How the in-service loads enter the network: as the constant-impedance
/// admittance on their bus's diagonal, or not
/// at all because every load is a ZIP device whose whole current is an
/// injection (build::Options::loads_as_zip, src/rms/zip_load_rms.hpp).
enum class LoadModel : std::uint8_t { ConstantImpedance, ZipDevice };

/// One change of Y_aug's values on its fixed pattern: `y_pu` added to
/// complex entry `entry` for each of the first `count` terms. Made by
/// Network::diagonal_change (a fault's y_f, a tripped machine's -y_m) and
/// Network::branch_open_change (a from-end breaker), so every entry
/// is one the pattern holds.
struct Change {
  struct Term {
    std::size_t entry;
    Complex y_pu;
  };
  std::array<Term, 4> terms;
  std::size_t count;
};

/// y_tf y_ft / y_ff, the part of a branch's to-end term y_tt that leaves with
/// its from end. Opening the from-end breaker leaves
/// the branch's from node dangling with no other connection, so its KCL row
/// y_ff V_f + y_ft V_t = 0 eliminates V_f and the to bus sees y_tt -
/// y_tf y_ft / y_ff (the Kron reduction of the open end). Real arithmetic
/// on |y_ff|^2 (no complex division, whose result is not the same on every
/// platform; the change is formed once, but it sets every later value). Throws NetlistError naming
/// `label` when y_ff = 0, where the open end has no admittance to
/// eliminate.
[[nodiscard]] Complex open_from_end_term(const pf::detail::BranchEntries& y,
                                         std::string_view label);

class Network {
 public:
  /// (row, col) of a complex entry, in slots.
  struct Entry {
    int row;
    int col;
  };

  /// Y_bus of `c` at `sol.tap` (pf::detail::build_ybus) restricted to the
  /// buses `topo` builds, a diagonal entry for every built bus, plus, with
  /// LoadModel::ConstantImpedance, the constant-impedance admittance of every in-service
  /// load at a built bus at its bus's solved magnitude (build::detail::
  /// require_passive_load first, so a load with P0 < 0 is refused as the
  /// EMT builder refuses it); with LoadModel::ZipDevice the loads add
  /// nothing here. `sol.tap` must be sized to `c.branches` (the caller
  /// checks).
  Network(const grid::Case& c, const pf::Solution& sol, const build::detail::Topology& topo,
          LoadModel loads);

  /// N, the built buses.
  [[nodiscard]] std::size_t size() const {
    return bus_index_of_.size();
  }
  /// The slot of case bus `bus_index`, or -1 when it is not built.
  [[nodiscard]] int slot_of(std::size_t bus_index) const {
    return slot_of_.at(bus_index);
  }
  /// The case bus index of the bus numbered `number`, or -1 when the case
  /// has none (built or not).
  [[nodiscard]] int bus_index_of_number(int number) const;
  [[nodiscard]] std::size_t bus_index_of(int slot) const {
    return bus_index_of_.at(static_cast<std::size_t>(slot));
  }
  /// grid::Bus::number of the bus at `slot`, for messages.
  [[nodiscard]] int bus_number(int slot) const {
    return number_of_.at(bus_index_of(slot));
  }

  /// Adds `y_pu` to the base value of slot `slot`'s diagonal (a device
  /// store's admittance); apply() then carries it. Construction only:
  /// std::logic_error after seal(), since a base value changed then would
  /// reach the solver's values at no step the epoch marks (the handle_event
  /// invariant watches apply() only).
  void add_diagonal(int slot, Complex y_pu);
  /// Fixes the base values: Simulator::prepare() calls it before its first
  /// apply(); add_diagonal refuses from then on.
  void seal() {
    sealed_ = true;
  }

  [[nodiscard]] const emt::detail::CscPattern& pattern() const {
    return pattern_;
  }
  [[nodiscard]] std::size_t entry_count() const {
    return entries_.size();
  }
  [[nodiscard]] Entry entry(std::size_t e) const {
    return entries_.at(e);
  }
  /// The base values (no change applied), aligned with the entries.
  [[nodiscard]] std::span<const Complex> base() const {
    return base_;
  }
  /// The values after the last apply(), aligned with the entries.
  [[nodiscard]] std::span<const Complex> current() const {
    return current_;
  }
  /// The real values after the last apply(), aligned with pattern().
  [[nodiscard]] std::span<const double> values() const {
    return values_;
  }
  /// The four real slots of slot `slot`'s diagonal block: rr, ri, ir, ii
  /// (the entries (s, s), (s, s + N), (s + N, s), (s + N, s + N)).
  [[nodiscard]] std::array<int, 4> diagonal_slots(int slot) const;

  /// The case's branches (Case::branches), built or not.
  [[nodiscard]] std::size_t branch_count() const {
    return branches_.size();
  }
  /// The slots of branch `branch`'s from and to ends; {-1, -1} for a branch
  /// that is not built.
  [[nodiscard]] std::pair<int, int> branch_slots(std::size_t branch) const {
    const BuiltBranch& b = branches_.at(branch);
    return {b.from_slot, b.to_slot};
  }
  /// The case's frequency [Hz], the reference of the network frame.
  [[nodiscard]] double f_hz() const {
    return f_hz_;
  }
  /// Appends the network's own elements of the DC network to `out`,
  /// the EMT build's element choices
  /// (src/build/three_phase.cpp) with every capacitor open: each built
  /// branch's series R + j X behind the ratio 1 / tap at its from end
  /// (its charging out); with LoadModel::ConstantImpedance each built
  /// load's constant-impedance branch, a series R-L to ground for Q0 > 0, a conductance
  /// for Q0 = 0 and P0 > 0, nothing for Q0 < 0 (a series R-C) or no power;
  /// each fixed shunt's Gs as a conductance and Bs < 0 as an inductor of X
  /// = -1 / Bs (Bs > 0 is a capacitor). NetlistError naming the branch for
  /// a built branch with x <= 0 (a series capacitor, which the DC network
  /// cannot hold and the EMT builder refuses) or r < 0, and naming the bus
  /// for Gs < 0 (a negative conductance, which can make a DC mode grow).
  void dc_elements(DcElements& out) const;

  [[nodiscard]] Change diagonal_change(int slot, Complex y_pu) const;
  /// Built branch `branch` (Case::branches index) opened by the EMT
  /// builder's breaker at its from end: -y_ff, -y_ft and -y_tf of
  /// pf::detail::branch_entries at its solved tap, and -open_from_end_term
  /// on the to bus's diagonal, which keeps the open-ended branch. Active
  /// from an open toggle to the close that follows it. Throws Error for a
  /// branch that is not built.
  [[nodiscard]] Change branch_open_change(std::size_t branch) const;
  /// current = base + every change of `active`; values() follows, and
  /// epoch() advances. Allocation-free.
  void apply(std::span<const Change> active);
  /// The count of apply() calls: the network part of a held Jacobian's
  /// key. Every change of values()
  /// goes through apply(), so an unchanged epoch means unchanged values.
  [[nodiscard]] std::uint64_t epoch() const {
    return epoch_;
  }

  /// out = Y_aug v with the current values (N complex each). Allocation-free.
  void multiply(std::span<const Complex> v, std::span<Complex> out) const;
  /// The infinity norm (largest absolute row sum) of a real matrix `values`
  /// on pattern(), through the caller's `row_sum` (2N). Allocation-free.
  [[nodiscard]] double infinity_norm(std::span<const double> values,
                                     std::span<double> row_sum) const;

 private:
  struct BuiltBranch {
    int from_slot;
    int to_slot;
    pf::detail::BranchEntries y;
    Complex open_to_term;  // open_from_end_term(y), formed at construction
    double r_pu;           // the series impedance and the solved tap, for the
    double x_pu;           // DC network (dc_elements)
    double tap;
    std::string label;  // build::detail::branch_label
  };

  [[nodiscard]] std::size_t find_entry(int row, int col) const;
  void collect_entries(const pf::detail::ComplexSparse& ybus);
  void fill_base(const pf::detail::ComplexSparse& ybus);
  void add_loads(const grid::Case& c, const pf::Solution& sol, const build::detail::Topology& t);
  void collect_dc_shunts(const grid::Case& c, const pf::Solution& sol,
                         const build::detail::Topology& t, LoadModel loads);
  void build_pattern();
  void map_branches(const grid::Case& c, const pf::Solution& sol,
                    const build::detail::Topology& topo);
  void values_from_current();

  std::vector<int> slot_of_;               // indexed like Case::buses; -1 unbuilt
  std::vector<int> number_of_;             // indexed like Case::buses (unbuilt too)
  std::vector<std::size_t> bus_index_of_;  // indexed by slot
  std::vector<Entry> entries_;             // sorted by (row, col)
  std::vector<Complex> base_;
  std::vector<Complex> current_;
  std::vector<std::array<int, 4>> real_slot_;  // per entry: rr, ri, ir, ii
  emt::detail::CscPattern pattern_;
  std::vector<double> values_;
  std::vector<BuiltBranch> branches_;  // indexed like Case::branches
  std::vector<bool> branch_built_;
  DcElements dc_shunts_;  // the loads' and fixed shunts' DC elements (dc_elements)
  double f_hz_ = 0.0;
  std::uint64_t epoch_ = 0;
  bool sealed_ = false;  // seal()
};

}  // namespace dommel::rms::detail
