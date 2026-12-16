#pragma once

// The ZIP load in RMS: the EMT device's law (src/devices/zip_law.hpp) at the filtered terminal
// magnitude, as one discrete map from the state at t_n and the terminal
// voltage at t_{n+1} to the state and Norton injection at t_{n+1}.
// The one-cycle unity lag T = 1 / f_hz on |V| is the EMT device's filter,
// stepped with the solver's dt and method (control::wecc::lag_step); the
// drawn current is the EMT device's delivered current (src/devices/
// zip_load.hpp, "Network interface": the rated admittance conj(S0) on the
// terminal voltage plus the correction conj(S(vf)) / vf - conj(S0) vf at
// the filtered magnitude),
//   I_L = (V / |V|) [conj(S0) |V| + conj(S(vf)) / vf - conj(S0) vf],
// on the load's base, zero at or below kZipMinPu as in EMT, and the
// injection into the bus is -I_L S_base / S_sys. Within the filter's time
// constant the load answers a voltage change as an impedance and follows
// the ZIP law only as vf catches up; at vf = |V| the current is conj(S(vf) /
// V). The whole current is an injection: no admittance enters Y_aug, and
// the Jacobian block carries dI_L/dV. Per unit on the load's base
// (ZipLoadParams::base_mva) inside; the injection on the system base at the
// interface. Internal to src/rms.

#include "dommel/grid/case.hpp"
#include "dommel/netlist.hpp"
#include "dommel/pf/power_flow.hpp"

#include "control/wecc_blocks.hpp"
#include "rms/device.hpp"

#include <complex>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::rms::detail {

/// The constants of one RMS ZIP load.
struct ZipLoadRmsConstants {
  /// S_base / S_sys: a load-base current times this is on the system base.
  double base_ratio = 1.0;
  /// The one-cycle unity lag on |V|, T = 1 / f_hz.
  control::wecc::LagSpec filter;
};

[[nodiscard]] ZipLoadRmsConstants zip_load_rms_constants(const ZipLoadParams& p,
                                                         double sys_base_mva);

/// One load's state at an accepted instant (or a candidate). pe and qe are
/// the power of the drawn current, V conj(I_L) = S0 (|V| - vf) |V| + S(vf)
/// |V| / vf, the EMT device's pe and qe (the power of its phase
/// currents); at vf = |V| it is the law's value S(vf) exactly, and both are
/// 0 when the current is 0 (at or below kZipMinPu).
struct ZipLoadRmsState {
  control::wecc::LagState filter;  // the lag on |V|; filter.y is vf
  double vf_pu = 0.0;              // the filtered magnitude, the law's input
  /// The drawn current [pu, load base], network frame, load convention
  /// (out of the bus).
  std::complex<double> i_pu;
  double pe_pu = 0.0;  // Re V conj(I_L) [pu, load base]
  double qe_pu = 0.0;  // Im V conj(I_L) [pu, load base]
};

/// The current drawn at filtered magnitude `vf_pu` and terminal
/// voltage `v_pu`, (V / |V|) [conj(S0) |V| + conj(S(vf)) / vf - conj(S0)
/// vf] [pu, load base] with |V| = util::magnitude and the bracket in real
/// arithmetic; 0 when `vf_pu` (the EMT device's rule) or |V| (this map's
/// divisor) is at or below kZipMinPu.
[[nodiscard]] std::complex<double> zip_drawn_current_pu(const ZipLoadParams& p, double vf_pu,
                                                        std::complex<double> v_pu);

/// The filter at rest at |V_0| and the current it then draws, the
/// power flow's load current at V_0 when the ZIP split came from the load
/// record (build::detail::zip_load_params: S(|V_0|) is the record's own
/// power at V_0 above the break).
[[nodiscard]] ZipLoadRmsState zip_load_rms_initial_state(const ZipLoadParams& p,
                                                         std::complex<double> v_pu);

/// The map of the ZIP load: the filter stepped over `dt_s` under `m` with
/// |V| at the step's end, then the current at the filtered magnitude.
[[nodiscard]] ZipLoadRmsState zip_load_rms_step(const ZipLoadParams& p,
                                                const ZipLoadRmsConstants& k,
                                                const ZipLoadRmsState& s, std::complex<double> v_pu,
                                                double dt_s, control::wecc::Method m);

/// What the builder reads out of a case for one load.
struct ZipLoadRmsRecord {
  /// build::detail::load_name, the EMT builder's device name, so the probe
  /// names of the two fidelities coincide.
  std::string name;
  int slot = -1;
  ZipLoadParams params;
  double sys_base_mva = 0.0;
};

/// The record of `load` of `c` at network slot `slot`: build::detail::
/// zip_load_params on the case base and frequency at the bus's solved
/// magnitude in `sol` (its NetlistError for components that cancel at 1 pu
/// propagates).
[[nodiscard]] ZipLoadRmsRecord zip_load_rms_record(const grid::Case& c, const pf::Solution& sol,
                                                   const grid::Load& load, int slot);

/// Every ZIP load of a case, a structure of arrays. No admittance in Y_aug:
/// the whole current is an injection; the stator DC model takes the
/// EMT device's elements (switching_admittances, dc_elements). Probe
/// targets point into the accepted
/// states, which only initialise() and accept() write; the candidates of
/// step_candidates live in their own array. A load has no event of its
/// own, so on_event does nothing and event_steps is empty.
class ZipLoadRmsStore final : public DeviceStore {
 public:
  /// Allocates everything the store will hold.
  explicit ZipLoadRmsStore(std::vector<ZipLoadRmsRecord> records);

  void initialise(std::span<const std::complex<double>> v_pu) override;
  void step_candidates(std::span<const std::complex<double>> v_pu, double dt_s,
                       control::wecc::Method m, std::span<std::complex<double>> i_pu) override;
  void jacobian_blocks(std::span<const std::complex<double>> v_pu, double dt_s,
                       control::wecc::Method m, std::span<Block2x2> blocks) const override;
  /// terminal_frame_unit of each load's terminal voltage, for the transport of
  /// held blocks. The drawn current is (V / |V|)
  /// times a bracket
  /// of |V| and the filtered magnitude v, so a turn of V turns I alone.
  /// Stale in that frame between full refreshes: the bracket, |V| and v
  /// (the one-cycle filter's state).
  void frame_units(std::span<const std::complex<double>> v_pu,
                   std::span<std::complex<double>> units) const override;
  /// The map has no inner iteration, so it adds no noise.
  void add_map_noise(std::span<double> /*noise_pu*/) const override {}
  void accept() override;
  void on_event(std::size_t step) override;
  /// The EMT device's elements (src/devices/zip_load.cpp: the conductance P0
  /// y0 always, an inductor exactly when Q0 > 0, a capacitor when Q0 < 0) at
  /// 60 Hz: each load's rated admittance Y0 b_L = (P0 - j Q0) b_L at its slot
  /// (b_L = S_L / S_sys; load convention, a shunt on the diagonal), the matrix
  /// of the stator DC jump, in which the load's correction current is a source
  /// held over the instant.
  void switching_admittances(std::span<std::complex<double>> y60_pu) const override;
  /// The same elements in the DC network: the conductance P0 b_L
  /// (when P0 is not zero) and, for Q0 > 0, the inductor of X = 1 / (Q0
  /// b_L), both to ground (a capacitor is open to a DC). NetlistError
  /// naming the load for P0 < 0 (a negative conductance, which can make a
  /// DC mode grow), at prepare with the model on.
  void dc_elements(DcElements& out) const override;
  std::vector<std::size_t> event_steps(double dt_s, std::size_t n_steps) override;
  /// devices::kZipRmsProbeKinds of load `name` (the EMT device's pe, qe and
  /// vf).
  bool probe(std::string_view kind, std::string_view name, const double*& target) override;
  [[nodiscard]] std::size_t size() const override {
    return names_.size();
  }
  [[nodiscard]] int bus_of(std::size_t d) const override {
    return slots_.at(d);
  }

  [[nodiscard]] const ZipLoadParams& params(std::size_t d) const {
    return params_.at(d);
  }
  [[nodiscard]] const ZipLoadRmsConstants& constants(std::size_t d) const {
    return constants_.at(d);
  }
  /// The accepted state of load `d` (after initialise(), then every
  /// accept()).
  [[nodiscard]] const ZipLoadRmsState& state(std::size_t d) const {
    return states_.at(d);
  }
  [[nodiscard]] std::optional<std::size_t> index_of(std::string_view name) const;

 private:
  std::vector<std::string> names_;
  std::vector<int> slots_;
  std::vector<ZipLoadParams> params_;
  std::vector<ZipLoadRmsConstants> constants_;
  std::vector<ZipLoadRmsState> states_;
  std::vector<ZipLoadRmsState> candidates_;
  std::vector<std::complex<double>> candidate_i_sys_pu_;  // the injection of each candidate
};

}  // namespace dommel::rms::detail
