#include "ui/verdict.hpp"

#include "dommel/result.hpp"

#include "ui/live_plots.hpp"
#include "ui/text.hpp"

#include <algorithm>
#include <format>
#include <stdexcept>

namespace dommel::ui {

namespace {

constexpr std::size_t kMaxListed = 3;  // violated formulas named on the strip

// "envelope (PRC-029-1 Attachment 1 Table 2, template defaults)"
std::string spec_kind(const LiveSpec& s) {
  return s.source.empty() ? s.kind : std::format("{} ({})", s.kind, s.source);
}

StyledLine summary_line(const LiveLayout& layout, std::size_t i, const SpecVerdict& v,
                        std::span<const LiveFormulaScore> scores,
                        std::span<const SpecVerdict> baseline, const std::vector<double>* bounds) {
  const LiveSpec& s = layout.specs[i];
  StyledLine line{{.text = std::string(verdict_word(v.verdict)),
                   .token = verdict_token(v.verdict),
                   .bold = true},
                  {.text = "  " + s.name, .token = Token::Text}};
  // The kind and its source close the line: on a narrow screen the cut takes
  // them, never the margin or the reason for UNDECIDED (R-RING-300).
  const Span kind{.text = "   " + spec_kind(s), .token = Token::Dim};
  if (v.worst == SpecVerdict::kNone) {
    line.push_back(kind);
    return line;
  }
  const LiveFormulaScore& f = scores[v.worst];
  std::string margin = (v.verdict == Verdict::NoViolationYet ? "  margin so far " : "  margin ") +
                       margin_text(f.rho, s.unit);
  if (v.verdict == Verdict::Undecided && bounds != nullptr && i < bounds->size()) {
    margin += std::format(
        ", within the {:.3g} {} the time step could move it (rerun at a "
        "smaller step to decide)",
        (*bounds)[i], s.unit);
  }
  line.push_back({.text = margin, .token = verdict_token(v.verdict)});
  // An attacked run against its baseline (spec B): the baseline's margin of
  // the same specification and the change.
  if (i < baseline.size() && baseline[i].worst != SpecVerdict::kNone) {
    line.push_back(
        {.text = std::format("  (baseline {}, change {})", margin_text(baseline[i].rho, s.unit),
                             margin_text(f.rho - baseline[i].rho, s.unit)),
         .token = Token::Dim});
  }
  line.push_back(kind);
  return line;
}

StyledLine detail_second(const LiveLayout& layout, const SpecVerdict& v,
                         std::span<const LiveFormulaScore> scores) {
  if (v.worst == SpecVerdict::kNone) {
    return {{.text = "      no formula scored yet", .token = Token::Dim}};
  }
  const LiveFormulaScore& f = scores[v.worst];
  if (v.verdict == Verdict::NoViolationYet) {
    return {
        {.text = std::format("      worst so far: {}   checked through {}",
                             layout.formulas[v.worst].label,
                             time_text(std::max(0.0, f.checked_through_t_s))),
         .token = Token::Text},
        {.text = std::format("   decided at {}", time_text(v.decided_at_s)), .token = Token::Dim}};
  }
  if (v.verdict == Verdict::NotMet) {
    return {{.text = std::format("      failed: {}   window from {}, deepest at {}",
                                 layout.formulas[v.worst].label, time_text(f.t_s),
                                 time_text(f.sample_t_s)),
             .token = Token::Error}};
  }
  return {{.text = std::format("      binding: {}", layout.formulas[v.worst].label),
           .token = Token::Text},
          {.text = std::format("   window from {}, binding sample {}", time_text(f.t_s),
                               time_text(f.sample_t_s)),
           .token = Token::Dim}};
}

StyledLine detail_third(const LiveLayout& layout, std::size_t i, const SpecVerdict& v,
                        const std::vector<double>* bounds) {
  StyledLine line;
  if (v.violated > 1) {
    std::string names;
    for (std::size_t k = 1; k < v.violated_formulas.size() && k <= kMaxListed; ++k) {
      names += (k > 1 ? "; " : "") + layout.formulas[v.violated_formulas[k]].label;
    }
    line.push_back(
        {.text = std::format("      also failed: {} formulas: {}{}", v.violated - 1, names,
                             v.violated - 1 > kMaxListed ? " (v for the list)" : ""),
         .token = Token::Error});
  }
  if (bounds != nullptr && i < bounds->size()) {
    line.push_back(
        // The engine's sampling bound estimate,
        // said for people: how far the time grid could move a margin.
        {.text = std::format("{}the time step could move this margin by up to about {:.3g} {}",
                             line.empty() ? "      " : "   ", (*bounds)[i], layout.specs[i].unit),
         .token = Token::Dim});
  }
  return line;
}

}  // namespace

std::string_view verdict_word(Verdict v) {
  switch (v) {
    case Verdict::NotRun:
      return "not run";
    case Verdict::NoViolationYet:
      return "NO VIOLATION YET";
    case Verdict::Met:
      return "MET";
    case Verdict::NotMet:
      return "NOT MET";
    case Verdict::Undecided:
      return "UNDECIDED";
    case Verdict::Tie:
      return "TIE";
    case Verdict::NotScored:
      return "NOT SCORED";
    case Verdict::NotDecided:
      return "not decided";
  }
  throw std::logic_error("verdict_word: verdict out of range");
}

Token verdict_token(Verdict v) {
  switch (v) {
    case Verdict::Met:
      return Token::Ok;
    case Verdict::NotMet:
      return Token::Error;
    case Verdict::Tie:
    case Verdict::NotScored:
    case Verdict::Undecided:
      return Token::Amber;
    case Verdict::NoViolationYet:
      return Token::Text;
    case Verdict::NotRun:
    case Verdict::NotDecided:
      return Token::Dim;
  }
  throw std::logic_error("verdict_token: verdict out of range");
}

std::string margin_text(double rho, std::string_view unit) {
  return std::format("{:+.3g} {}", rho, unit);
}

void apply_grid_bounds(std::vector<SpecVerdict>& verdicts, const std::vector<double>* bounds) {
  if (bounds == nullptr) {
    return;
  }
  for (std::size_t i = 0; i < verdicts.size() && i < bounds->size(); ++i) {
    SpecVerdict& v = verdicts[i];
    const bool decided =
        v.verdict == Verdict::Met || v.verdict == Verdict::NotMet || v.verdict == Verdict::Tie;
    if (decided && v.worst != SpecVerdict::kNone && undecided_at_the_grid(v.rho, (*bounds)[i])) {
      v.verdict = Verdict::Undecided;
    }
  }
}

SpecVerdict judge(const LiveLayout& layout, std::size_t spec,
                  std::span<const LiveFormulaScore> scores, RunState state) {
  const LiveSpec& s = layout.specs.at(spec);
  if (s.first_formula + s.formulas > scores.size()) {
    throw std::out_of_range(std::format("judge: specification {} reads formulas {} to {} of {}",
                                        s.name, s.first_formula, s.first_formula + s.formulas,
                                        scores.size()));
  }
  SpecVerdict out;
  if (state == RunState::Idle) {
    return out;
  }
  std::vector<std::size_t> scored;
  for (std::size_t f = s.first_formula; f < s.first_formula + s.formulas; ++f) {
    out.decided_at_s = std::max(out.decided_at_s, scores[f].decided_at_t_s);
    if (scores[f].scored) {
      scored.push_back(f);
    }
  }
  std::ranges::sort(scored, [&](std::size_t a, std::size_t b) {
    return scores[a].rho < scores[b].rho || (scores[a].rho == scores[b].rho && a < b);
  });
  for (const std::size_t f : scored) {
    if (scores[f].rho < 0.0) {
      ++out.violated;
      out.violated_formulas.push_back(f);
    }
  }
  if (!scored.empty()) {
    out.worst = scored[0];
    out.rho = scores[scored[0]].rho;
    out.next = scored.size() > 1 ? scored[1] : SpecVerdict::kNone;
  }
  if (out.violated > 0) {
    out.verdict = Verdict::NotMet;  // a negative minimum never rises
  } else if (state == RunState::Running) {
    out.verdict = Verdict::NoViolationYet;
  } else if (state != RunState::Finished) {
    out.verdict = Verdict::NotDecided;
  } else if (scored.empty()) {
    out.verdict = Verdict::NotScored;
  } else {
    out.verdict = out.rho > 0.0 ? Verdict::Met : Verdict::Tie;
  }
  return out;
}

std::string requirements_count(std::span<const SpecVerdict> verdicts, RunState state) {
  if (verdicts.empty()) {
    return "no requirements in this case";
  }
  const std::size_t n = verdicts.size();
  const auto count = [&](Verdict v) {
    return static_cast<std::size_t>(std::ranges::count(verdicts, v, &SpecVerdict::verdict));
  };
  const std::size_t failed = count(Verdict::NotMet);
  if (const std::size_t undecided = count(Verdict::Undecided); undecided > 0) {
    return std::format("{} of {} NOT MET, {} undecided", failed, n, undecided);
  }
  if (failed > 0) {
    return std::format("{} of {} requirements NOT MET", failed, n);
  }
  if (count(Verdict::NotRun) == n) {
    return std::format("{} requirements, not run", n);
  }
  switch (state) {
    case RunState::Idle:
      return std::format("{} requirements, not run", n);
    case RunState::Running:
      return std::format("{} requirements, NO VIOLATION YET", n);
    case RunState::Cancelled:
    case RunState::Failed:
      return std::format("{} requirements, not decided", n);
    case RunState::Finished:
      break;
  }
  const std::size_t met = count(Verdict::Met);
  return met == n ? std::format("all {} requirements MET", n)
                  : std::format("{} of {} requirements MET", met, n);
}

std::vector<StyledLine> strip_lines(const LiveLayout& layout, std::span<const SpecVerdict> verdicts,
                                    std::span<const LiveFormulaScore> scores,
                                    const std::vector<double>* bounds, RunState state,
                                    std::size_t width, std::size_t rows,
                                    std::span<const SpecVerdict> baseline) {
  std::vector<StyledLine> out;
  if (layout.specs.size() == 1 && rows >= 2) {
    out.push_back(fit(summary_line(layout, 0, verdicts[0], scores, baseline, bounds), width));
    if (state != RunState::Idle) {
      out.push_back(fit(detail_second(layout, verdicts[0], scores), width));
      if (rows >= 3) {
        StyledLine third = detail_third(layout, 0, verdicts[0], bounds);
        if (!third.empty()) {
          out.push_back(fit(std::move(third), width));
        }
      }
    }
    return out;
  }
  // Several: one line each, failed first; the rest counted on the last row.
  std::vector<std::size_t> order(layout.specs.size());
  for (std::size_t i = 0; i < order.size(); ++i) {
    order[i] = i;
  }
  std::ranges::stable_sort(order, [&](std::size_t a, std::size_t b) {
    return (verdicts[a].verdict == Verdict::NotMet) > (verdicts[b].verdict == Verdict::NotMet);
  });
  for (std::size_t k = 0; k < order.size() && out.size() < rows; ++k) {
    if (out.size() + 1 == rows && k + 1 < order.size()) {
      out.push_back(
          {{.text = std::format("... {} more requirements (v for the table)", order.size() - k),
            .token = Token::Dim}});
      break;
    }
    out.push_back(
        fit(summary_line(layout, order[k], verdicts[order[k]], scores, baseline, bounds), width));
  }
  return out;
}

}  // namespace dommel::ui
