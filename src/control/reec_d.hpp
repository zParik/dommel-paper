#pragma once

// REEC_D, the WECC electrical controls that replace REEC_B
// (WECC memo Rev27b section
// 3.1, EPRI 3002027129 section 4.2): REEC_B's paths with the voltage PI on
// the Tr1 lag of the compensated voltage, the dip tested on Vt_filt, the
// voltage-dependent current limits, Ke, blocking with its release delay,
// and the Thld/Iqfrz and Thld2 holds on the step grid. Pure: step()
// returns the next state. Quantities in pu of the inverter's MVA base.

#include "dommel/control/params.hpp"

#include "control/reec_b.hpp"
#include "control/wecc_blocks.hpp"

#include <complex>
#include <cstdint>

namespace dommel::control {

class ReecD {
 public:
  /// REEC_B's inputs plus the terminal voltage and current phasors in the
  /// inverter's frame (v_d + j v_q, Ip - j Iq), which the compensated voltage
  /// uses.
  struct Inputs {
    ReecB::Inputs base;
    std::complex<double> v_pu;
    std::complex<double> i_pu;
  };
  /// The solve's end time and the run's step of record, which the
  /// deadlines count in.
  struct Clock {
    double t_s = 0.0;
    double h_s = 0.0;
  };
  enum class Block : std::uint8_t { Free, Blocked, Releasing };
  struct Hold {
    bool active = false;
    double value_pu = 0.0;  // Iq hold: the held Iqcmd_bl; Ip hold: the held Ipcmd
    double ipmax_pu = 0.0;  // Ip hold only: the held Ipmax
    double deadline_s = 0.0;
  };
  /// What REEC_D keeps beside REEC_B's state (whose s0 to s6, dip, cmd,
  /// ilim and limited mean the same here): s7, the holds, the block
  /// machine, and the last solve's Iqcmd_bl and Ipmax that a hold keeps.
  struct Extra {
    wecc::LagState vcomp;  // s7, QFlag = 1 only
    Hold iq_hold;
    Hold ip_hold;
    Block block = Block::Free;
    double release_s = 0.0;  // the Releasing deadline
    double iqcmd_bl_pu = 0.0;
    double ipmax_pu = 0.0;
  };
  struct State {
    ReecB::State reec;
    Extra extra;
  };
  struct Init {
    State state;
    double pref0_pu = 0.0;
    double qext0_pu = 0.0;
  };

  /// Throws `NetlistError` naming the parameter: REEC_B's refusals on `b`;
  /// any REEC_D parameter not finite; Tr1, Thld2, Tblk_delay < 0; |Thld|,
  /// Thld2 or Tblk_delay above 1e6 s (the count bound of a deadline timer); Ke outside
  /// [0, 1]; vblkl >= vblkh; a VDL table refused by require_vdl.
  ReecD(const ReecBParams& b, const ReecDParams& d);

  /// The initial state from the terminal voltage
  /// Vt0 (the phasor Vt0 + j0 in the frame), P0, Q0, REGC_A's commands at
  /// rest and the current phasor i0 (Ip0 - j Iq0). Throws `SolverError`
  /// naming the violated limit, or an initial voltage in the blocking band.
  [[nodiscard]] Init initialise(double vt0_pu, double p0_pu, double q0_pu, ReecB::Commands cmd0,
                                std::complex<double> i0_pu) const;

  /// One step over dt_s, ending at `at`, on the
  /// inputs of the solve's end.
  [[nodiscard]] State step(const State& s, const Inputs& in, Clock at, double dt_s,
                           wecc::Method m) const;

  [[nodiscard]] const ReecBParams& shared() const {
    return b_;
  }
  [[nodiscard]] const ReecDParams& added() const {
    return d_;
  }

 private:
  struct Limits4 {
    double iqmin = 0.0;
    double iqmax = 0.0;
    double ipmin = 0.0;
    double ipmax = 0.0;
  };
  [[nodiscard]] double compensated(const Inputs& in) const;
  [[nodiscard]] bool in_dip(double vt_filt_pu) const;
  [[nodiscard]] bool in_block_band(double vt_filt_pu) const;
  [[nodiscard]] double iq_bound(double vt_filt_pu, double cap_pu) const;
  [[nodiscard]] double ip_bound(double vt_filt_pu, double cap_pu) const;
  [[nodiscard]] wecc::Limits ip_limits(const Extra& x, double vt_filt_pu, double cap_pu) const;
  [[nodiscard]] wecc::Limits iq_limits_at(const Extra& x, double vt_filt_pu, double cap_pu) const;
  void step_machines(const State& s, State& n, Clock at) const;
  void step_commands(const State& s, State& n, const Inputs& in, double ip_free_pu, double iqinj_pu,
                     double vden_pu, double dt_s, wecc::Method m) const;
  [[nodiscard]] double reactive(const State& s, State& n, const Inputs& in, double vden_pu,
                                wecc::Limits iq, double dt_s, wecc::Method m) const;
  [[nodiscard]] Limits4 limits_at(double vt0_pu, ReecB::Commands c) const;
  [[nodiscard]] double initialise_reactive(State& s, double vc0_pu, double q0_pu, double path0_pu,
                                           double vden_pu, const Limits4& l) const;

  ReecBParams b_;
  ReecDParams d_;
};

}  // namespace dommel::control
