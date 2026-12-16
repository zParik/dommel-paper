#pragma once

// The GFL-AVG inverter in RMS: the quasi-steady state of the EMT device's
// record. The slow part of the same control::GflChain (outer control,
// limiter, ride-through, the DC link and its undervoltage element) and the
// same control::Pll are stepped at the RMS step as one discrete map from the
// state at t_n and the terminal voltage at t_{n+1}, the PLL on its
// end-of-step angle (pll_end_angle, as the WECC inverter's);
// the fast subsystem sits at i = i*,
// with V_conv = V_f + (R_f + j X_f) i algebraic and clamped to M_max
// sqrt(u), and the R_d-C_f shunt's current Y_C(j w_b) V_f taken out of
// the injection. The validity probe is control::gfl_fast_margins
// at the case's EMT step behind the terminal's Thevenin impedance of the RMS
// network, for the record and for every parameter change's set: fast_ok and
// the margins are probes of the set in force. Internal to src/rms.

#include "dommel/control/params.hpp"
#include "dommel/cyber/params.hpp"
#include "dommel/grid/case.hpp"
#include "dommel/grid/dynamics.hpp"
#include "dommel/pf/power_flow.hpp"

#include "control/gfl_chain.hpp"
#include "control/gfl_liveness.hpp"
#include "control/gfl_probe.hpp"
#include "control/pll.hpp"
#include "control/wecc_blocks.hpp"
#include "cyber/injector.hpp"
#include "cyber/tap.hpp"
#include "cyber/tap_table.hpp"
#include "devices/alternate_list.hpp"
#include "devices/trip_steps.hpp"
#include "rms/device.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::rms::detail {

/// The RMS-only probes of a GFL-AVG inverter: fast_ok 1 when the
/// set in force has r < 1, its r, its Kpc margins above and below (multiples
/// of its Kpc) and its T_d margin [s]; 0 for a margin outside its scan.
inline constexpr std::array<std::string_view, 5> kGflRmsProbeKinds = {
    "fast_ok", "fast_r", "fast_kpc_above", "fast_kpc_below", "fast_td_s"};

/// What the builder reads out of a case for one inverter.
struct GflAvgRmsRecord {
  /// build::detail::generator_name, the EMT builder's name.
  std::string name;
  int slot = -1;
  control::GflParams params;
  double mbase_mva = 0.0;  ///< S_b: the record's mbase, else the generator's MBASE
  double f_hz = 0.0;
  std::complex<double> s_pf_pu_sys;  ///< the power-flow P + jQ [pu, system base]
  double sys_base_mva = 0.0;
  std::optional<double> trip_time_s = std::nullopt;  ///< a gen_trip's time
  /// The EMT step the probe evaluates the fast loop at:
  /// the case's [simulation] dt, the step of the run's EMT twin.
  double probe_dt_s = 0.0;
  /// Whether a [[relay]] makes it a relayed device, so that the DC
  /// undervoltage trip can act.
  bool relayed = false;
};

/// The record of generator `gi` of `c` at network slot `slot` from its
/// [[ibr_gfl]] record `rec`.
[[nodiscard]] GflAvgRmsRecord gfl_avg_rms_record(const grid::Case& c, const pf::Solution& sol,
                                                 const grid::GflDynamics& rec, std::size_t gi,
                                                 int slot, std::optional<double> trip_time_s,
                                                 double probe_dt_s, bool relayed);

/// One inverter's state at an accepted instant (or a candidate) and its
/// probe values (pu of the inverter base unless named; pe and qe on the
/// system base, as at EMT).
struct GflAvgRmsState {
  control::GflChainState chain;
  control::Pll::State pll;
  std::complex<double> unit{1.0, 0.0};  ///< e^{j delta_1} of the frame
  std::complex<double> i_dq;            ///< the converter current in the frame
  std::complex<double> i_pu;            ///< the injection i - Y_C V_f [pu], network frame
  double angle_step_rad = 0.0;  ///< the last step of the angle
  bool dc_trip_now = false;     ///< the element completed its count at this step
  double vdc_m_pu = 1.0;        ///< the sample it completed on
  double pe_pu = 0.0, qe_pu = 0.0, vterm_pu = 0.0, ip_pu = 0.0, iq_pu = 0.0;
  double ipcmd_pu = 0.0, iqcmd_pu = 0.0, freq_pu = 1.0, vd_pu = 0.0, vq_pu = 0.0;
  double vdc_pu = 1.0, pconv_pu = 0.0, md_pu = 0.0, mq_pu = 0.0, rt_mode = 0.0, dc_trip = 0.0;
};

/// The slow chain and the fast probe of one parameter set.
struct GflRmsController {
  control::GflChain chain;
  control::GflFastMargins fast;
};

class GflAvgRmsStore final : public DeviceStore {
 public:
  /// Builds every record's chain at the run's RMS step `dt_s` and its PLL
  /// (NetlistErrors naming the inverter).
  GflAvgRmsStore(std::vector<GflAvgRmsRecord> records, double dt_s);

  void initialise(std::span<const std::complex<double>> v_pu) override;
  /// The Thevenin impedance of each terminal from the RMS network (Z_kk
  /// without the device's own shunt, which this store does not stamp), on the
  /// inverter base, and the record's fast probe at its probe step; the check
  /// of the PLL region as for the WECC inverter.
  void check_step(double dt_s, DrivingPointImpedance& z_th) override;
  void step_candidates(std::span<const std::complex<double>> v_pu, double dt_s,
                       control::wecc::Method m, std::span<std::complex<double>> i_pu) override;
  void jacobian_blocks(std::span<const std::complex<double>> v_pu, double dt_s,
                       control::wecc::Method m, std::span<Block2x2> blocks) const override;
  void frame_units(std::span<const std::complex<double>> v_pu,
                   std::span<std::complex<double>> units) const override;
  void add_map_noise(std::span<double> noise_pu) const override;
  /// The candidates become the states; a DC undervoltage decision is held
  /// for internal_trip (a SolverError naming the inverter when it is not
  /// relayed, as at EMT).
  void accept() override;
  void on_event(std::size_t step) override;
  /// Every GFL-AVG injector's breakpoint jumps the injection: at QSS i =
  /// i* follows a command tap or a limit change at once.
  [[nodiscard]] bool breakpoint_reaches_network(const cyber::Params& p) const override;
  /// False for a parameter change of a fast-loop field (current.*,
  /// converter.td_s): the RMS form holds the fast loop at i = i* and reads
  /// those fields only in its fast_* probes, so the change moves no state and
  /// no injection, and its edges take no event step.
  [[nodiscard]] bool breakpoint_acts(const cyber::Params& p) const override;
  void removed_injections(std::size_t step, std::span<std::complex<double>> i_pu) const override;
  [[nodiscard]] std::uint64_t service_changes() const override {
    return service_changes_;
  }
  std::vector<std::size_t> event_steps(double dt_s, std::size_t n_steps) override;
  [[nodiscard]] std::optional<std::size_t> trip_index(std::string_view name) const override {
    return index_of(name);
  }
  void trip_at(std::size_t d, std::size_t k) override;
  [[nodiscard]] const std::size_t* trip_step(std::size_t d) const override {
    return trips_.step(d);
  }
  [[nodiscard]] std::optional<InternalTrip> internal_trip(std::size_t d) const override;
  [[nodiscard]] bool has_internal_trip(std::size_t d) const override {
    return params_.at(d).dc.power.has_value();
  }
  /// devices::kGflAvgProbeKinds, as the EMT store binds them, and
  /// kGflRmsProbeKinds.
  bool probe(std::string_view kind, std::string_view name, const double*& target) override;
  [[nodiscard]] std::size_t size() const override {
    return names_.size();
  }
  [[nodiscard]] int bus_of(std::size_t d) const override {
    return slots_.at(d);
  }
  /// cyber::check_on_gfl at the probe step, then the RMS form's refusals:
  /// the taps inside the fast loop or the PLL's solve have
  /// no tap point at QSS. A parameter change builds its set's chain and its
  /// fast probe.
  [[nodiscard]] std::optional<std::size_t> injector_bytes(const cyber::Params& p,
                                                          const cyber::Grid& g) const override;
  cyber::Binding bind_injector(const cyber::Params& p, bool install) override;
  void clear_injectors() override;

  [[nodiscard]] std::optional<std::size_t> index_of(std::string_view name) const;
  [[nodiscard]] const GflAvgRmsState& state(std::size_t d) const {
    return states_.at(d);
  }
  /// The record's own fast probe (check_step's).
  [[nodiscard]] const control::GflFastMargins& record_fast(std::size_t d) const {
    return base_.at(d).fast;
  }

 private:
  [[nodiscard]] const GflRmsController& now(std::size_t d) const;
  [[nodiscard]] GflAvgRmsState step_one(std::size_t d, std::complex<double> v_pu, double dt_s,
                                        control::wecc::Method m) const;
  void publish_fast(std::size_t d);
  [[nodiscard]] control::GflFastMargins fast_of(std::size_t d, const control::GflParams& p) const;
  /// The PLL region check for the PLL gains
  /// `g` of inverter d at the RMS step and its V_eff,cap: the refusal's text,
  /// or nothing.
  [[nodiscard]] std::optional<std::string> outside_region(std::size_t d,
                                                          const control::PllParams& g) const;

  std::vector<std::string> names_;
  std::vector<int> slots_;
  std::vector<control::GflParams> params_;
  std::vector<double> base_ratio_;  // S_b / S_sys
  std::vector<double> f_hz_;
  std::vector<double> probe_dt_s_;
  std::vector<double> v_eff_cap_pu_;  // check_step's V_eff,cap
  std::vector<std::uint8_t> relayed_;
  std::vector<std::complex<double>> y_c_pu_;     // Y_C(j w_b) on the inverter base
  std::vector<std::complex<double>> z_f_pu_;     // R_f + j X_f
  std::vector<std::complex<double>> z_grid_pu_;  // check_step's Thevenin, inverter base
  bool stepped_ = false;                         // check_step ran
  double dt_s_ = 0.0;
  std::vector<GflRmsController> base_;
  std::vector<control::Pll> plls_;
  std::vector<std::complex<double>> s_pf_pu_sys_;
  std::vector<GflAvgRmsState> states_;
  std::vector<GflAvgRmsState> candidates_;
  std::vector<std::complex<double>> candidate_i_sys_pu_;
  // The fast probe of the set in force, published at every accept().
  struct FastProbes {
    double ok = 0.0, r = 0.0, kpc_above = 0.0, kpc_below = 0.0, td_s = 0.0;
  };
  std::vector<FastProbes> fast_;
  cyber::TapTable<control::kGflSignals> taps_;
  devices::AlternateList<GflRmsController> alt_;
  std::vector<std::optional<double>> trip_time_s_;
  devices::TripSteps trips_;
  std::vector<std::uint8_t> tripped_;
  std::vector<std::uint8_t> trip_asked_;
  std::vector<double> trip_vdc_pu_;
  std::vector<std::complex<double>> removed_i_sys_pu_;
  std::uint64_t service_changes_ = 0;
  bool initialised_ = false;
};

}  // namespace dommel::rms::detail
