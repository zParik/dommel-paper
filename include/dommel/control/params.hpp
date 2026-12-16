#pragma once

// Parameter records of the PSS/E-style control models (src/control/): the
// SEXS exciter, the GAST and TGOV1 governors and the IEEEST stabiliser, per
// unit on the controlled machine's base; and the WECC generic inverter's
// REGC_A, REEC_B, REEC_D, REPC_A and PLL, per unit on the inverter's own MVA base
// (WeccIbrParams::mbase_mva). Time constants in seconds. Public because the
// Netlist's control and device records (Netlist::add_sexs,
// Netlist::add_wecc_ibr etc.) carry them; the models themselves
// (src/control/*.hpp) are internal. See each model's header for its block
// diagram and how each field enters it.

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <variant>

namespace dommel::control {

/// No limit, for blocks constructed without an explicit non-windup bound.
inline constexpr double kNoLower = -std::numeric_limits<double>::infinity();
inline constexpr double kNoUpper = std::numeric_limits<double>::infinity();

/// SEXS (src/control/sexs.hpp). `ta_over_tb` is PSS/E's TA/TB ratio (not TA).
/// `tr` is the time constant of a terminal-voltage transducer ahead of the
/// exciter's input, a unity lag that PSS/E's SEXS does not define; 0 (at or
/// below kZeroTime) is no transducer.
struct SexsParams {
  double ta_over_tb = 0.0;
  double tb = 0.0;
  double k = 1.0;
  double te = 0.0;
  double emin = kNoLower;
  double emax = kNoUpper;
  double tr = 0.0;  ///< input transducer lag [s]; 0: none
};

/// GAST (src/control/gast.hpp). `at` is the ambient-temperature load limit.
struct GastParams {
  double r = 1.0;
  double t1 = 0.0;
  double t2 = 0.0;
  double t3 = 0.0;
  double at = 1.0;
  double kt = 0.0;
  double vmax = kNoUpper;
  double vmin = kNoLower;
  double dturb = 0.0;
};

/// TGOV1 (src/control/tgov1.hpp). `dt` is the turbine damping DT (not a
/// time step). `vmin_tol_pu` [pu of the machine base] is not a model
/// parameter: an initial Pm0 below VMIN by at most this much starts the
/// governor at VMIN, a larger one is refused. 0 (a solved power flow)
/// refuses any Pm0 below VMIN; the builder sets it from the stored state's
/// residual bound, capped at kVminClampMaxPu, when the operating point is a
/// case's stored state.
struct Tgov1Params {
  double r = 1.0;
  double t1 = 0.0;
  double vmax = kNoUpper;
  double vmin = kNoLower;
  double t2 = 0.0;
  double t3 = 0.0;
  double dt = 0.0;
  double vmin_tol_pu = 0.0;
};

/// The largest start clamp below VMIN [pu of
/// the system base], a tenth of the validation's pe tolerance of 1e-3 pu, so that a
/// unit started on the clamp cannot reach that tolerance by it.
inline constexpr double kVminClampMaxPu = 1e-4;

/// HYGOV (src/control/hygov.hpp). PSS/E's record order:
/// `r_perm` is R (permanent droop), `r_temp` r (temporary droop) [pu speed
/// per pu gate]; `tr` Tr, `tf` Tf, `tg` Tg, `tw` TW [s]; `velm` VELM [pu
/// gate/s]; `gmax`, `gmin` the gate limits [pu]; `at` At [pu power on the
/// machine base per pu flow]; `dturb` Dturb; `qnl` qNL, the no-load flow
/// [pu].
struct HygovParams {
  double r_perm = 0.0;
  double r_temp = 0.0;
  double tr = 0.0;
  double tf = 0.0;
  double tg = 0.0;
  double velm = 0.0;
  double gmax = 0.0;
  double gmin = 0.0;
  double tw = 0.0;
  double at = 0.0;
  double dturb = 0.0;
  double qnl = 0.0;
};

/// A machine's governor record: one of the governor models above.
using GovernorParams = std::variant<GastParams, Tgov1Params, HygovParams>;

/// IEEEST (src/control/ieeest.hpp).
struct IeeestParams {
  double a1 = 0.0;
  double a2 = 0.0;
  double a3 = 0.0;
  double a4 = 0.0;
  double a5 = 0.0;
  double a6 = 0.0;
  double t1 = 0.0;
  double t2 = 0.0;
  double t3 = 0.0;
  double t4 = 0.0;
  double t5 = 0.0;
  double t6 = 0.0;
  double ks = 1.0;
  double lsmax = kNoUpper;
  double lsmin = kNoLower;
  double vcu = 0.0;
  double vcl = 0.0;
};

/// REGC_A generator/converter interface (src/control/regc_a.hpp),
/// pu on the inverter's MVA
/// base, time constants [s], rates [pu/s]. Field names are PSS/E's,
/// lowercased.
struct RegcAParams {
  bool lvplsw = true;
  double tg = 0.0;
  double rrpwr = 0.0;
  double brkpt = 0.0;
  double zerox = 0.0;
  double lvpl1 = 0.0;
  double volim = 0.0;
  double lvpnt1 = 0.0;
  double lvpnt0 = 0.0;
  double iolim = 0.0;
  double tfltr = 0.0;
  double khv = 0.0;
  double iqrmax = 0.0;
  double iqrmin = 0.0;
  double accel = 0.0;
};

/// REEC_B electrical controls (src/control/reec_b.hpp). Field
/// names are PSS/E's, lowercased; pu on the inverter's MVA base, times in s.
struct ReecBParams {
  bool pfflag = false;  ///< Q from power factor, also enables the Pe filter
  bool vflag = false;   ///< Q-V control path through the Q PI s2
  bool qflag = false;   ///< Q or voltage control; false: Iq from Qlim
  bool pqflag = false;  ///< P priority (true) or Q priority (false) current limit
  double vdip = 0.0;    ///< lower voltage-dip threshold [pu]
  double vup = 0.0;     ///< upper voltage-dip threshold [pu]
  double trv = 0.0;     ///< terminal voltage filter time constant [s]
  double dbd1 = 0.0;    ///< voltage-error deadband lower edge [pu], <= 0
  double dbd2 = 0.0;    ///< voltage-error deadband upper edge [pu], >= 0
  double kqv = 0.0;     ///< reactive current injection gain [pu current per pu voltage]
  double iqhl = 0.0;    ///< upper limit of the injected reactive current [pu]
  double iqll = 0.0;    ///< lower limit of the injected reactive current [pu]
  double vref0 = 0.0;   ///< voltage reference [pu]; 0 means the initial Vt
  double tp = 0.0;      ///< active power filter time constant [s]
  double qmax = 0.0;    ///< upper limit of the reactive power reference [pu]
  double qmin = 0.0;    ///< lower limit of the reactive power reference [pu]
  double vmax = 0.0;    ///< upper voltage limit of the Q PI and of Vsel [pu]
  double vmin = 0.0;    ///< lower voltage limit of the Q PI and of Vsel [pu]
  double kqp = 0.0;     ///< Q PI proportional gain [pu voltage per pu Q]
  double kqi = 0.0;     ///< Q PI integral gain [pu voltage per pu Q per s]
  double kvp = 0.0;     ///< voltage PI proportional gain [pu current per pu voltage]
  double kvi = 0.0;     ///< voltage PI integral gain [pu current per pu voltage per s]
  double tiq = 0.0;     ///< reactive current lag time constant [s]
  double dpmax = 0.0;   ///< upper rate limit of the active power reference [pu/s]
  double dpmin = 0.0;   ///< lower rate limit of the active power reference [pu/s]
  double pmax = 0.0;    ///< upper limit of the active power order Pord [pu]
  double pmin = 0.0;    ///< lower limit of the active power order Pord [pu]
  double imax = 0.0;    ///< converter current limit [pu]
  double tpord = 0.0;   ///< active power order lag time constant [s]; 0 bypasses
};

/// The most points a REEC_D voltage-dependent current limit table holds
/// (WECC memo Rev27b item 1 p. 8: (vq1, iq1) to (vq10, iq10)).
inline constexpr std::size_t kVdlMaxPoints = 10;

/// A REEC_D VDL table: `size` points (v [pu], i
/// [pu]) in `points`, 2 <= size <= kVdlMaxPoints, v strictly increasing.
struct VdlCurve {
  std::array<std::array<double, 2>, kVdlMaxPoints> points{};
  std::size_t size = 0;
};

/// The parameters REEC_D adds to REEC_B's (WECC memo
/// Rev27b Table 3 lists "only new additional parameters"); the shared ones
/// are the inverter's `ReecBParams`. Pu on the inverter's MVA base, times in
/// s. An absent VDL table is no bound.
struct ReecDParams {
  bool vcmpflag = false;  ///< compensated voltage |Vt - (rc + j Xc) It| (true) or Vt + Kc Qgen
  double rc = 0.0;        ///< compensation resistance [pu]
  double xc = 0.0;        ///< compensation reactance [pu]
  double tr1 = 0.0;       ///< compensated-voltage filter time constant [s]
  double kc = 0.0;        ///< reactive droop gain [pu voltage per pu Q]
  double ke = 0.0;        ///< Ipmin = -Ke Ipmax, 0 <= Ke <= 1
  double vref1 = 0.0;     ///< voltage reference added to Qlim with VFlag = 0 [pu]
  double iqfrz = 0.0;     ///< reactive current held after a dip with Thld < 0 [pu]
  double thld = 0.0;      ///< post-dip reactive current hold [s]; sign selects the value
  double thld2 = 0.0;     ///< post-dip active current hold [s], >= 0
  double vblkl = 0.0;     ///< blocking below this filtered voltage [pu]
  double vblkh = 0.0;     ///< blocking above this filtered voltage [pu]
  double tblk_delay = 0.0;       ///< delay of the release from blocking [s], >= 0
  std::optional<VdlCurve> vdlq;  ///< VDLq(Vt_filt), the reactive current bound
  std::optional<VdlCurve> vdlp;  ///< VDLp(Vt_filt), the active current bound, i >= 0
};

/// REPC_A plant controller on the inverter's own terminal
/// (src/control/repc_a.hpp). `tlag` is PSS/E's Tlag (ParaEMT's
/// sheet calls it Tg). Field names are PSS/E's, lowercased; pu on the
/// inverter's MVA base, times in s.
struct RepcAParams {
  bool refflag = false;    ///< regulate voltage (true) or reactive power (false)
  bool vcompflag = false;  ///< reactive droop (false) or line-drop compensation (true)
  bool fflag = false;      ///< frequency (active power) control enabled
  double tfltr = 0.0;      ///< voltage and Q measurement filter time constant [s]
  double kp = 0.0;         ///< Q/V PI proportional gain [pu per pu]
  double ki = 0.0;         ///< Q/V PI integral gain [pu per pu per s]
  double tft = 0.0;        ///< lead-lag numerator time constant [s]
  double tfv = 0.0;        ///< lead-lag denominator time constant [s]
  double vfrz = 0.0;       ///< voltage below which the Q/V PI is frozen [pu]
  double rc = 0.0;         ///< line-drop compensation resistance [pu]
  double xc = 0.0;         ///< line-drop compensation reactance [pu]
  double kc = 0.0;         ///< reactive current compensation gain [pu voltage per pu Q]
  double emax = 0.0;       ///< upper limit of the error [pu]
  double emin = 0.0;       ///< lower limit of the error [pu]
  double dbd1 = 0.0;       ///< Q/V error deadband lower edge [pu], <= 0
  double dbd2 = 0.0;       ///< Q/V error deadband upper edge [pu], >= 0
  double qmax = 0.0;       ///< upper limit of the Q/V PI output [pu]
  double qmin = 0.0;       ///< lower limit of the Q/V PI output [pu]
  double kpg = 0.0;        ///< active power PI proportional gain [pu per pu]
  double kig = 0.0;        ///< active power PI integral gain [pu per pu per s]
  double tp = 0.0;         ///< active power filter time constant [s]
  double fdbd1 = 0.0;      ///< frequency deadband lower edge [pu of rated frequency], <= 0
  double fdbd2 = 0.0;      ///< frequency deadband upper edge [pu of rated frequency], >= 0
  double femax = 0.0;      ///< upper limit of the active power error [pu]
  double femin = 0.0;      ///< lower limit of the active power error [pu]
  double pmax = 0.0;       ///< upper limit of the active power PI output [pu]
  double pmin = 0.0;       ///< lower limit of the active power PI output [pu]
  double tlag = 0.0;       ///< active power reference lag time constant [s]
  double ddn = 0.0;        ///< down-regulation droop gain [pu power per pu frequency]
  double dup = 0.0;        ///< up-regulation droop gain [pu power per pu frequency]
};

/// Synchronous-reference-frame PLL (src/control/pll.hpp):
/// `kp` [pu frequency per pu voltage], `ki` [pu frequency per pu
/// voltage per s].
struct PllParams {
  double kp = 0.0;  ///< proportional gain [pu frequency per pu voltage]
  double ki = 0.0;  ///< integral gain [pu frequency per pu voltage per s]
};

/// One WECC generic inverter (src/devices/wecc_ibr.hpp): its MVA base,
/// rated line-to-line voltage [kV] and frequency [Hz], and its blocks.
/// Without `repc` the inverter holds Pref and Qext at their initial values
/// (WECC 2012 specification, Tables 1 and 2: REGC_A + REEC_B alone).
/// `tvm_s` is the time constant of a terminal-voltage transducer, a unity lag
/// whose output the blocks take as their terminal voltage;
/// 0, the WECC models alone,
/// is no transducer.
struct WeccIbrParams {
  double mbase_mva = 0.0;
  double vbase_kv = 0.0;
  double f_hz = 0.0;
  RegcAParams regc;
  ReecBParams reec;  ///< REEC_B, or the parameters REEC_D shares with it
  /// Present: the electrical controls are REEC_D,
  /// with `reec` as its shared parameters; absent: REEC_B.
  std::optional<ReecDParams> reec_d;
  std::optional<RepcAParams> repc;
  PllParams pll;
  double tvm_s = 0.0;  ///< terminal-voltage measurement lag [s]; 0: none
};

// ---------------------------------------------------------------------------
// GFL-AVG, the averaged grid-following inverter. Per
// unit on the inverter's MVA base, peak bases; time constants [s].
// ---------------------------------------------------------------------------

/// The LCL filter's converter side and shunt branch: the series R_f,
/// L_f from the converter to the terminal f, and R_d in series with C_f at f.
/// The grid side is the step-up transformer's leakage in the network.
struct GflFilterParams {
  double xf = 0.0;  ///< X_f = w_b L_f [pu], > 0
  double rf = 0.0;  ///< R_f [pu], >= 0
  double bf = 0.0;  ///< B_f = w_b C_f [pu], > 0
  double rd = 0.0;  ///< R_d [pu], > 0
};

/// The converter: its transport delay and the two clamps of the modulator.
struct GflConverterParams {
  double td_s = 0.0;   ///< T_d, the computation and PWM delay [s], >= the EMT step
  double m_max = 0.0;  ///< M_max, the physical limit of |m| [pu], > 0
  double m_set = 0.0;  ///< M_set, the controller's limit of |m| [pu], > 0
};

/// The DC chopper (brake resistor) of the DC link:
/// a resistor switched on by a hysteresis comparator on the measured DC
/// voltage. An absent key takes the default of the chopper's parameter table,
/// which states each value's source.
struct GflChopper {
  double von_pu = 0.0;   ///< V_on, the turn-on level of v_dc / V_dc0 [pu], > V_off
  double voff_pu = 0.0;  ///< V_off, the turn-off level of v_dc / V_dc0 [pu], > 1
  double r_pu = 0.0;     ///< r_ch = R_B S_b / V_dc0^2, the resistor on the DC base [pu], > 0
};

/// Mode "power" of the DC source: p_dc = eta P_av into the DC link,
/// P_av the source's available power (a state),
/// the DC undervoltage trip, whose two settings have no default,
/// and the DC chopper, absent when the record
/// has none.
struct GflDcPower {
  double tdc_s = 0.0;   ///< T_dc = C_dc V_dc0^2 / (2 S_b) [s], > 0
  double eta = 0.0;     ///< the conversion efficiency, in (0, 1]
  double vuv_pu = 0.0;  ///< V_uv, the trip's pickup on v_dc / V_dc0 [pu], in (0, 1)
  double tuv_s = 0.0;   ///< T_uv, the trip's delay [s], >= 0
  std::optional<GflChopper> chopper = std::nullopt;  ///< absent: no chopper
};

/// The DC side: absent `power`, mode "ideal" (u = 1 held).
struct GflDcParams {
  double vdc0_v = 0.0;  ///< V_dc0, the rated DC voltage [V], > 0
  std::optional<GflDcPower> power;
};

/// The inner current loop: the PI in dq, the current measurement lag,
/// the voltage feedforward and the decoupling.
struct GflCurrentParams {
  double kpc = 0.0;    ///< Kpc [pu voltage per pu current], > 0
  double kic = 0.0;    ///< Kic [pu voltage per pu current per s], >= 0
  double tim_s = 0.0;  ///< T_im, the current measurement lag [s], >= 0 (0: none)
  double tff_s = 0.0;  ///< T_ff, the feedforward lag [s], >= 0 (0: none)
  double kff = 0.0;    ///< k_ff, the feedforward gain, in [0, 1]
  double xh = 0.0;     ///< Xh, the decoupling reactance [pu]
};

/// Which current keeps the whole of I_max when the magnitude limit binds
/// (as REEC_B's).
enum class GflPriority : std::uint8_t { P, Q };

/// The current reference limiter: per-axis bounds (absent: none),
/// then the magnitude I_max with P or Q priority.
struct GflLimiterParams {
  double imax = 0.0;  ///< I_max [pu], > 0
  GflPriority priority = GflPriority::Q;
  double id_min = kNoLower;  ///< Idmin [pu]
  double id_max = kNoUpper;  ///< Idmax [pu]
  double iq_min = kNoLower;  ///< Iqmin [pu]
  double iq_max = kNoUpper;  ///< Iqmax [pu]
};

/// The d axis in mode "vdc": Ip* = PI(Kpv, Kiv) on (v_dc,m - V_dc,ref),
/// v_dc,m = sqrt(u) through the lag T_v.
struct GflDcVoltageLoop {
  double kpv = 0.0;   ///< [pu current per pu voltage], >= 0
  double kiv = 0.0;   ///< [pu current per pu voltage per s], >= 0
  double tv_s = 0.0;  ///< T_v [s], >= 0
};

/// The d axis in mode "p": Ip* = PI(Kpp, Kip) on (P_ref - P_m).
struct GflPowerLoop {
  double kpp = 0.0;  ///< [pu current per pu power], >= 0
  double kip = 0.0;  ///< [pu current per pu power per s], >= 0
};

/// The q axis in mode "pf": Q* = P_m tan A*, A* in [A_min, A_max].
struct GflPowerFactorLoop {
  double amin_rad = 0.0;  ///< A_min [rad], above -pi/2
  double amax_rad = 0.0;  ///< A_max [rad], below pi/2
};

/// The q axis in mode "q": Q* = Q_ref, the initial Q held.
struct GflReactivePowerLoop {};

/// The outer control (O-C): one loop per axis, the measurement lags
/// of P_m and Q_m, and the reactive PI Iq* = PI(Kpq, Kiq) on (Q* - Q_m).
struct GflOuterParams {
  std::variant<GflDcVoltageLoop, GflPowerLoop> d;
  std::variant<GflPowerFactorLoop, GflReactivePowerLoop> q;
  double tp_s = 0.0;  ///< T_p, the P_m lag [s], >= 0
  double tq_s = 0.0;  ///< T_q, the Q_m lag [s], >= 0
  double kpq = 0.0;   ///< [pu current per pu power], >= 0
  double kiq = 0.0;   ///< [pu current per pu power per s], >= 0
};

/// The ride-through block: below V_rt1 the outer integrators hold
/// and Iq* = Iq_pre + K_rt (V_pre - V_m); above V_rt2 for T_hold the block
/// releases and Ip* ramps at dIp_max. No defaults: every value is the
/// record's.
struct GflRideThroughParams {
  double vrt1_pu = 0.0;        ///< entry threshold [pu], > 0
  double vrt2_pu = 0.0;        ///< release threshold [pu], > V_rt1
  double thold_s = 0.0;        ///< release time [s], >= 0
  double krt = 0.0;            ///< [pu current per pu voltage], >= 0
  double dip_max_per_s = 0.0;  ///< dIp_max [pu current per s], > 0
};

/// One GFL-AVG inverter's parameters.
/// control::check_gfl_params states every rule, and
/// control::check_gfl_delay the rule T_d >= h.
struct GflParams {
  GflFilterParams filter;
  GflConverterParams converter;
  GflDcParams dc;
  GflCurrentParams current;
  GflLimiterParams limiter;
  GflOuterParams outer;
  std::optional<GflRideThroughParams> ride_through;
  PllParams pll;
};

}  // namespace dommel::control
