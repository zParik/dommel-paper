#include "rt/sexs_service.hpp"

#include "dommel/errors.hpp"
#include "dommel/netlist.hpp"

#include "control/blocks.hpp"

#include <algorithm>
#include <string>

namespace dommel::rt {

namespace {

/// "<bus>_<id>": the machine names build::three_phase gives.
template <class Record>
bool of_machine(const Record& r, const std::string& machine) {
  return std::to_string(r.bus) + "_" + r.id == machine;
}

const ExternalIo& find_external(const io::GridCase& gc, std::string_view name) {
  const auto it = std::ranges::find(gc.build.externals, name, &ExternalIo::name);
  if (it == gc.build.externals.end()) {
    throw NetlistError("sexs service: no external '" + std::string(name) + "' in the case");
  }
  return *it;
}

std::optional<std::size_t> position(const ExternalIo& e, const std::string& spec) {
  const auto it = std::ranges::find(e.exports, spec);
  return it == e.exports.end() ? std::nullopt
                               : std::optional(static_cast<std::size_t>(it - e.exports.begin()));
}

std::size_t required(const ExternalIo& e, const std::string& spec) {
  const auto p = position(e, spec);
  if (!p) {
    throw NetlistError("sexs service: external '" + e.name + "' must export " + spec);
  }
  return *p;
}

}  // namespace

SexsService::SexsService(const io::GridCase& gc, std::string_view name) {
  const ExternalIo& ext = find_external(gc, name);
  if (ext.imports.size() != 1 || ext.imports[0].signal != "efd" || !gc.dynamics) {
    throw NetlistError("sexs service: external '" + ext.name + "' must import exactly one efd");
  }
  const std::string& m = ext.imports[0].machine;
  const auto& exciters = gc.dynamics->exciters;
  const auto exc = std::ranges::find_if(exciters, [&](const auto& r) { return of_machine(r, m); });
  if (exc == exciters.end()) {
    throw NetlistError("sexs service: machine " + m + " has no SEXS record");
  }
  const bool has_pss = std::ranges::any_of(gc.dynamics->stabilisers,
                                           [&](const auto& r) { return of_machine(r, m); });
  const std::optional<std::size_t> vs = position(ext, "vs(" + m + ")");
  if (has_pss && !vs) {
    throw NetlistError("sexs service: machine " + m + " has a stabiliser: export vs(" + m + ")");
  }
  vs_ = has_pss ? vs : std::nullopt;  // without a stabiliser the in-process exciter gets vs = 0
  sexs_ = control::Sexs(exc->sexs);
  dt_s_ = gc.options.dt;
  vterm_ = required(ext, "vterm(" + m + ")");
  efd_ = required(ext, "efd(" + m + ")");
  count_ = static_cast<std::uint32_t>(1 + ext.exports.size());
}

// The length checks make every index below in range.
// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)
double SexsService::respond(SolveRule rule, std::span<const double> exports) {
  if (exports.size() + 1 != count_) {
    throw Error("sexs service: " + std::to_string(exports.size()) + " exports, expected " +
                std::to_string(count_ - 1));
  }
  const double vt = exports[vterm_];
  if (rule == SolveRule::Initial) {
    const double efd0 = exports[efd_];
    sexs_.initialise(vt, efd0);  // GenrouStore::initialise_controls does the same
    return efd0;
  }
  const control::Rule step_rule = rule == SolveRule::BackwardEulerHalf
                                      ? control::Rule::BackwardEulerHalf
                                      : control::Rule::Trapezoidal;
  const double vs = vs_ ? exports[*vs_] : 0.0;
  return sexs_.step(vt, dt_s_, step_rule, vs);
}

double SexsService::respond(std::uint64_t seq, std::span<const double> request) {
  if (request.size() != count_) {
    throw Error("sexs service: request " + std::to_string(seq) + " carries " +
                std::to_string(request.size()) + " values, expected " + std::to_string(count_));
  }
  const std::optional<SolveRule> rule = solve_rule(seq, request[0]);
  if (!rule) {
    throw Error("sexs service: request " + std::to_string(seq) + " has rule value " +
                std::to_string(request[0]) +
                (seq == 0 ? ", not 0 (the initial state)" : ", neither 0 nor 1"));
  }
  return respond(*rule, request.subspan(1));
}
// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access)

std::optional<SolveRule> solve_rule(std::uint64_t seq, double code) noexcept {
  if (seq == 0) {
    return code == 0.0 ? std::optional(SolveRule::Initial) : std::nullopt;
  }
  if (code == 0.0) {
    return SolveRule::Trapezoidal;
  }
  return code == 1.0 ? std::optional(SolveRule::BackwardEulerHalf) : std::nullopt;
}

std::uint64_t serve(Client& client, SexsService& service, double timeout_s) {
  std::uint64_t served = 0;
  while (true) {  // until the end-of-run frame; receive() throws after timeout_s of silence
    const Request r = client.receive(timeout_s);
    if (r.end_of_run) {
      return served;
    }
    const double efd = service.respond(r.rule, r.exports);
    client.reply(r.seq, std::span(&efd, 1));
    ++served;
  }
}

}  // namespace dommel::rt
