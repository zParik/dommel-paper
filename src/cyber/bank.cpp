#include "cyber/bank.hpp"

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"

#include "cyber/history.hpp"
#include "cyber/injector.hpp"
#include "cyber/tap.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <format>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::cyber {

void Bank::add(Params p) {
  validate(p);
  if (params_.size() >= kMaxInjectors) {
    refuse(p, "it would be perturbation " + std::to_string(params_.size() + 1) +
                  " of the run, above kMaxInjectors = " + std::to_string(kMaxInjectors) +
                  " (src/cyber/injector.hpp)");
  }
  check_name_unused(params_, p);
  params_.push_back(std::move(p));
  probes_.emplace_back();
}

const double* Bank::inj(std::string_view name) const {
  const auto it = std::ranges::find(params_, name, &Params::name);
  return it == params_.end() ? nullptr
                             : &probes_.at(static_cast<std::size_t>(it - params_.begin())).inj;
}

const double* Bank::inj_x(std::string_view name) const {
  const auto it = std::ranges::find(params_, name, &Params::name);
  return it == params_.end() ? nullptr
                             : &probes_.at(static_cast<std::size_t>(it - params_.begin())).inj_x;
}

const double* probe_target(const Bank& bank, std::string_view spec, bool input,
                           std::string_view name) {
  const double* value = input ? bank.inj_x(name) : bank.inj(name);
  if (value == nullptr) {
    throw NetlistError("probe " + std::string(spec) + ": no perturbation '" + std::string(name) +
                       "' (add_perturbation() first)");
  }
  return value;
}

std::vector<std::size_t> Bank::snap(const Grid& g) {
  injectors_.clear();
  injectors_.reserve(params_.size());
  for (const Params& p : params_) {
    injectors_.emplace_back(p, g);
  }
  check_overlaps(injectors_);
  bindings_.assign(params_.size(), Binding{});
  histories_.assign(params_.size(), History{});
  taps_.assign(params_.size(), Tap{});
  snap_s_ = g.snap_s;
  return breakpoint_steps(injectors_);
}

void Bank::check_bytes(std::span<const std::size_t> alternate_bytes) const {
  check_bank_bytes(injectors_, alternate_bytes);
}

void Bank::install(std::size_t i, Binding b) {
  const Injector& inj = injectors_.at(i);
  const bool parameter = inj.params().cls == Class::Parameter;
  const bool weighted = !inj.installs_nothing() && inj.k_rise() > 0;
  const bool slot_missing =
      parameter
          ? inj.installs_nothing() == (b.alternate != nullptr) || weighted != (b.weight != nullptr)
          : b.x == nullptr || inj.installs_nothing() == (b.tap != nullptr);
  if (slot_missing) {
    throw Error("cyber::Bank::install: perturbation '" + inj.params().name +
                "': the device's binding does not match what the injector installs");
  }
  bindings_.at(i) = b;
}

double Bank::signal(std::size_t i) const {
  const Binding& b = bindings_[i];
  return b.x == nullptr ? b.base : *b.x;
}

void Bank::start() {
  for (std::size_t i = 0; i < injectors_.size(); ++i) {
    const Injector& inj = injectors_[i];
    const double x0 = signal(i);
    if (!inj.installs_nothing() && inj.history_samples() > 0) {
      histories_[i] = inj.make_history();
      histories_[i].push(0, x0);
    }
    taps_[i] = Tap{};
    probes_[i] = {.inj = 0.0, .inj_x = x0};
  }
}

// Per-solve code below indexes the bank's vectors, sized together by snap().
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

void Bank::before_solve(std::int64_t p2) {
  for (std::size_t i = 0; i < injectors_.size(); ++i) {
    const Injector& inj = injectors_[i];
    if (inj.installs_nothing()) {
      continue;
    }
    const Binding& b = bindings_[i];
    if (b.alternate != nullptr) {
      *b.alternate = inj.active(p2);
      if (b.weight != nullptr) {
        *b.weight = inj.parameter_weight(p2);
      }
      continue;
    }
    taps_[i] = inj.tap_at(p2, histories_[i]);
    *b.tap = taps_[i];
  }
}

void Bank::before_right_limit(std::size_t k) {
  const auto p2 = 2 * static_cast<std::int64_t>(k);
  for (std::size_t i = 0; i < injectors_.size(); ++i) {
    const Injector& inj = injectors_[i];
    if (inj.installs_nothing()) {
      continue;
    }
    const Binding& b = bindings_[i];
    if (b.alternate != nullptr) {
      *b.alternate = inj.active_right(p2);
      if (b.weight != nullptr) {
        *b.weight = inj.parameter_weight_right(p2);
      }
      continue;
    }
    *b.tap = inj.tap_right(p2, histories_[i]);
  }
}

void Bank::after_solve(std::int64_t p2) {
  const bool on_grid = p2 % 2 == 0;
  for (std::size_t i = 0; i < injectors_.size(); ++i) {
    const double x = signal(i);
    probes_[i] = {.inj = injectors_[i].probe(p2, taps_[i], x), .inj_x = x};
    if (on_grid && histories_[i].capacity() > 0) {
      histories_[i].push(p2 / 2, x);
    }
  }
}

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

std::vector<SnappedWindow> Bank::windows() const {
  std::vector<SnappedWindow> out;
  out.reserve(injectors_.size());
  for (const Injector& inj : injectors_) {
    out.push_back({.name = inj.params().name,
                   .k_on = inj.k_on(),
                   .k_off = inj.k_off(),
                   .snap_s = snap_s_,
                   .onset_off_grid = inj.onset_off_grid(),
                   .end_off_grid = inj.end_off_grid(),
                   .cut_at_end = inj.cut_at_end(),
                   .no_op = inj.installs_nothing()});
  }
  return out;
}

}  // namespace dommel::cyber
