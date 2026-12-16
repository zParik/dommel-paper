#pragma once
// The requirements strip of the terminal view: one verdict word per
// specification from the live scores, by the rules of live verdicts,
// and the header's count.
#include "dommel/live_feed.hpp"

#include "ui/plot.hpp"
#include "ui/run_state.hpp"
#include "ui/style.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

enum class Verdict : std::uint8_t {
  NotRun,
  NoViolationYet,
  Met,
  NotMet,
  /// |margin| within the specification's sampling bound estimate: the time
  /// step could move it across zero (dommel::undecided_at_the_grid).
  Undecided,
  Tie,
  NotScored,
  NotDecided
};

[[nodiscard]] std::string_view verdict_word(Verdict v);
[[nodiscard]] Token verdict_token(Verdict v);

/// One specification's verdict and the formulas that drive it.
struct SpecVerdict {
  static constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
  Verdict verdict = Verdict::NotRun;
  std::size_t worst = kNone;  ///< The formula with the lowest scored rho (layout index).
  std::size_t next = kNone;   ///< The next-lowest one (rule P4's second line).
  double rho = 0.0;           ///< The worst formula's rho.
  std::size_t violated = 0;   ///< Formulas with a scored rho below zero.
  double decided_at_s = 0.0;  ///< The last horizon of its formulas.
  std::vector<std::size_t> violated_formulas;  ///< Layout indices, worst first.
};

/// Marks every finished verdict whose margin lies within its specification's
/// sampling bound estimate (`bounds`, layout order; null before the run
/// published them) Undecided, the CLI's "undecided at the grid".
void apply_grid_bounds(std::vector<SpecVerdict>& verdicts, const std::vector<double>* bounds);

/// The verdict of `layout.specs[spec]` from `scores` (layout formula order)
/// in run state `state`: NOT MET as soon as a scored rho is below zero (a
/// minimum never rises); otherwise NO VIOLATION YET while running, not
/// decided when the run ended early, and MET, TIE or NOT SCORED at the end.
[[nodiscard]] SpecVerdict judge(const LiveLayout& layout, std::size_t spec,
                                std::span<const LiveFormulaScore> scores, RunState state);

/// The header's right end: "1 of 1 requirements NOT MET", "all 2
/// requirements MET", "no requirements in this case".
[[nodiscard]] std::string requirements_count(std::span<const SpecVerdict> verdicts, RunState state);

/// The strip's lines for `width` columns and `rows` rows: one line per
/// specification, or for a single specification the detail lines (the
/// binding formula with its window and binding sample, the other violated
/// formulas, the sampling bound estimate once the run published it).
[[nodiscard]] std::vector<StyledLine> strip_lines(const LiveLayout& layout,
                                                  std::span<const SpecVerdict> verdicts,
                                                  std::span<const LiveFormulaScore> scores,
                                                  const std::vector<double>* bounds, RunState state,
                                                  std::size_t width, std::size_t rows,
                                                  std::span<const SpecVerdict> baseline = {});

/// Signed margin in the specification's unit: "+0.12 pu", "-0.08 pu".
[[nodiscard]] std::string margin_text(double rho, std::string_view unit);

}  // namespace dommel::ui
