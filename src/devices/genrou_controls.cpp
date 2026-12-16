#include "devices/genrou_controls.hpp"

#include "dommel/control/params.hpp"
#include "dommel/errors.hpp"

#include "control/blocks.hpp"
#include "cyber/tap.hpp"

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <variant>

namespace dommel::devices {

namespace {

using Sig = cyber::MachineSignal;

constexpr std::size_t index(Sig s) {
  return static_cast<std::size_t>(s);
}

/// A governor alternative that holds a model (not the empty one).
template <class T>
concept GovernorModel = !std::same_as<std::remove_cvref_t<T>, std::monostate>;

/// The governor model of a record, one overload per alternative of
/// control::GovernorParams, so a new alternative without one fails to
/// compile.
control::Gast governor_model(const control::GastParams& p) {
  return control::Gast(p);
}
control::Tgov1 governor_model(const control::Tgov1Params& p) {
  return control::Tgov1(p);
}
control::Hygov governor_model(const control::HygovParams& p) {
  return control::Hygov(p);
}

/// The lags of each governor record (GAST's three, TGOV1's valve and the
/// reheat lead-lag's denominator, HYGOV's filter, servo and droop loop),
/// handed to `take`.
template <class Take>
void governor_poles(const control::GastParams& g, const Take& take) {
  for (const double ti : {g.t1, g.t2, g.t3}) {
    take(control::denominator_poles(ti, 0.0));
  }
}
template <class Take>
void governor_poles(const control::Tgov1Params& g, const Take& take) {
  take(control::denominator_poles(g.t1, 0.0));
  take(control::denominator_poles(g.t3, 0.0));
}
template <class Take>
void governor_poles(const control::HygovParams& g, const Take& take) {
  take(control::denominator_poles(g.tf, 0.0));
  take(control::denominator_poles(g.tg, 0.0));
  take(control::Hygov(g).droop_loop_poles());
}

/// The shortest pole of the blocks the records build (src/control/sexs.cpp,
/// gast.cpp, tgov1.cpp, hygov.cpp, ieeest.cpp): denominators only, a bypassed block
/// (T at or below kZeroTime) has none.
double fastest_pole(const std::optional<control::SexsParams>& exciter,
                    const std::optional<control::GovernorParams>& governor,
                    const std::optional<control::IeeestParams>& stabiliser) {
  double t = std::numeric_limits<double>::infinity();
  const auto take = [&t](control::DenominatorPoles d) {
    for (std::size_t i = 0; i < d.count; ++i) {
      t = std::min(t, d.t_s.at(i));
    }
  };
  if (exciter) {
    take(control::denominator_poles(exciter->tb, 0.0));
    take(control::denominator_poles(exciter->te, 0.0));
    take(control::denominator_poles(exciter->tr, 0.0));
  }
  if (governor) {
    std::visit([&take](const auto& g) { governor_poles(g, take); }, *governor);
  }
  if (stabiliser) {
    const control::IeeestParams& p = *stabiliser;
    take(control::denominator_poles(p.a1, p.a2));
    take(control::denominator_poles(p.a3, p.a4));
    for (const double ti : {p.t2, p.t4, p.t6}) {
      take(control::denominator_poles(ti, 0.0));
    }
  }
  return t;
}

}  // namespace

GenrouControls::GenrouControls(const std::optional<control::SexsParams>& exciter,
                               const std::optional<control::GovernorParams>& governor,
                               const std::optional<control::IeeestParams>& stabiliser) {
  if (exciter) {
    exciter_.emplace(*exciter);
  }
  if (governor) {
    governor_ = std::visit([](const auto& p) -> Governor { return governor_model(p); }, *governor);
  }
  if (stabiliser) {
    pss_.emplace(*stabiliser);
  }
  fastest_pole_s_ = fastest_pole(exciter, governor, stabiliser);
}

void GenrouControls::initialise(double vt0_pu, double efd0_pu, double pm0_pu,
                                std::string_view name) {
  try {
    if (pss_) {
      pss_->initialise(vt0_pu);
    }
    if (exciter_) {
      exciter_->initialise(vt0_pu, efd0_pu);
    }
    std::visit(
        [pm0_pu](auto& g) {
          if constexpr (GovernorModel<decltype(g)>) {
            g.initialise(pm0_pu);
          }
        },
        governor_);
  } catch (const SolverError& e) {
    throw SolverError(std::string(name) + ": control initialisation: " + e.what());
  }
}

GenrouControls::Outputs GenrouControls::step(double vt_pu, double dw_pu, double h_s,
                                             control::Rule rule, double efd_hold_pu,
                                             double pm_hold_pu, control::ClampMean mean,
                                             std::span<const cyber::Tap> taps) {
  cyber::require_tap_span(taps, cyber::kMachineSignals, "devices::GenrouControls::step");
  Outputs out{.efd_pu = efd_hold_pu, .pm_pu = pm_hold_pu, .vs_pu = 0.0};
  if (pss_) {
    out.vs_pu = pss_->step(dw_pu, h_s, rule, vt_pu);
  }
  if (exciter_ && !efd_external_) {
    const double vs_excess = mean == control::ClampMean::Exact && pss_ ? pss_->mean_excess() : 0.0;
    out.efd_pu = exciter_->step(cyber::tapped(taps, index(Sig::VtExc), vt_pu), h_s, rule, out.vs_pu,
                                vs_excess, cyber::reference_offset(taps, index(Sig::Vref)));
  }
  if (!pm_external_) {
    const double pref_offset = cyber::reference_offset(taps, index(Sig::GovPref));
    std::visit(
        [&](auto& g) {
          if constexpr (GovernorModel<decltype(g)>) {
            out.pm_pu = g.step(dw_pu, h_s, rule, pref_offset);
          }
        },
        governor_);
  }
  out.x = {vt_pu, out.efd_pu, exciter_ ? exciter_->vref() : 0.0, stored_pref()};
  out.efd_pu = cyber::tapped(taps, index(Sig::Efd), out.efd_pu);
  return out;
}

GenrouControls::Signals GenrouControls::signals_at_rest(double vt0_pu, double efd0_pu) const {
  return {vt0_pu, efd0_pu, exciter_ ? exciter_->vref() : 0.0, stored_pref()};
}

double GenrouControls::stored_pref() const {
  return std::visit(
      [](const auto& g) {
        if constexpr (GovernorModel<decltype(g)>) {
          return g.pref();
        } else {
          return 0.0;
        }
      },
      governor_);
}

double GenrouControls::vref(std::string_view name) const {
  if (!exciter_) {
    throw Error(std::string(name) + ": vref(): the machine has no exciter");
  }
  return exciter_->vref();
}

void GenrouControls::set_vref(double vref_pu, std::string_view name) {
  if (!exciter_) {
    throw Error(std::string(name) + ": set_vref(): the machine has no exciter");
  }
  if (efd_external_) {
    throw Error(std::string(name) +
                ": set_vref(): the field voltage is external (its exciter is not stepped)");
  }
  exciter_->set_vref(vref_pu);
}

double GenrouControls::pref(std::string_view name) const {
  if (!has_governor()) {
    throw Error(std::string(name) + ": pref(): the machine has no governor");
  }
  return stored_pref();
}

void GenrouControls::set_pref(double pref_pu, std::string_view name) {
  if (!has_governor()) {
    throw Error(std::string(name) + ": set_pref(): the machine has no governor");
  }
  if (pm_external_) {
    throw Error(std::string(name) +
                ": set_pref(): the mechanical power is external (its governor is not stepped)");
  }
  std::visit(
      [pref_pu](auto& g) {
        if constexpr (GovernorModel<decltype(g)>) {
          g.set_pref(pref_pu);
        }
      },
      governor_);
}

void GenrouControls::set_external(Input in) {
  (in == Input::Efd ? efd_external_ : pm_external_) = true;
}

}  // namespace dommel::devices
