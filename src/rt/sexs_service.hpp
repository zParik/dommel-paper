#pragma once

// The controller side of an external SEXS exciter:
// Dommel's own control::Sexs, driven by the requests of one [[external]]
// table of a case. Used by rt::serve_sexs (the example controller) and the
// lockstep tests. respond() and serve() allocate only to report an error.

#include "dommel/io/grid_case.hpp"
#include "dommel/rt/client.hpp"

#include "control/sexs.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string_view>

namespace dommel::rt {

class SexsService {
 public:
  /// Reads the SEXS record of the machine whose "efd" external `name`
  /// imports, the step dt of the case, and the positions of vterm(<m>),
  /// efd(<m>) and, when the machine has a stabiliser, vs(<m>) in its
  /// exports. NetlistError: "no external '<name>'", an external whose only
  /// import is not efd (or a case without dynamics), a machine with no SEXS
  /// record, "machine <m> has a stabiliser: export vs(<m>)", or a missing
  /// vterm/efd export.
  SexsService(const io::GridCase& gc, std::string_view name);
  /// The reply to a request with `rule` and `exports`: Initial initialises
  /// the exciter from (vterm, efd) as GenrouStore::initialise_controls does
  /// and returns efd unchanged; the other rules step it over the case's dt.
  /// Error for exports of the wrong length.
  [[nodiscard]] double respond(SolveRule rule, std::span<const double> exports);
  /// The same for request `seq` as the wire carries it, value 0 the rule
  /// code (solve_rule). Error for a request of the wrong length or a code
  /// solve_rule refuses.
  [[nodiscard]] double respond(std::uint64_t seq, std::span<const double> request);
  /// Values per request: the rule and the exports.
  [[nodiscard]] std::uint32_t request_count() const noexcept {
    return count_;
  }

 private:
  control::Sexs sexs_;
  double dt_s_ = 0.0;
  std::size_t vterm_ = 0;
  std::size_t efd_ = 0;
  std::optional<std::size_t> vs_;
  std::uint32_t count_ = 0;
};

/// The rule of request `seq` whose value 0 is `code`:
/// Initial for request 0, which must carry 0;
/// Trapezoidal for 0 and BackwardEulerHalf for 1 on every later request;
/// nullopt otherwise.
[[nodiscard]] std::optional<SolveRule> solve_rule(std::uint64_t seq, double code) noexcept;

/// Answers every request `client` receives with `service` until the
/// end-of-run frame, waiting up to timeout_s for each; returns the number
/// of requests served. No allocation per request.
std::uint64_t serve(Client& client, SexsService& service, double timeout_s);

}  // namespace dommel::rt
