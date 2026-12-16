#include "cli/live_layout.hpp"

#include "dommel/cyber/params.hpp"
#include "dommel/errors.hpp"
#include "dommel/stl/params.hpp"

#include "stl/monitor.hpp"
#include "stl/specification.hpp"

#include <algorithm>
#include <format>
#include <string_view>
#include <type_traits>
#include <variant>

namespace dommel::cli {

namespace {

/// `levels[i]` with `durations[i]`, the case's arrays or the template's
/// defaults, as "<V> pu <T> s" bands.
void add_level_bands(std::vector<LiveBand>& out, const std::optional<std::vector<double>>& pu,
                     const std::optional<std::vector<double>>& s,
                     std::span<const double> pu_default, std::span<const double> s_default,
                     LiveTraceRule bounds) {
  const std::span<const double> levels = pu ? std::span<const double>(*pu) : pu_default;
  const std::span<const double> durations = s ? std::span<const double>(*s) : s_default;
  if (levels.size() != durations.size()) {
    throw Error(std::format("live layout: {} band levels with {} durations", levels.size(),
                            durations.size()));
  }
  for (std::size_t i = 0; i < levels.size(); ++i) {
    out.push_back({.level = levels[i],
                   .label = std::format("{} pu {} s", levels[i], durations[i]),
                   .bounds = bounds});
  }
}

constexpr std::string_view kCited = "cited: ";

}  // namespace

std::vector<LiveBand> bands_of(const stl::Params& p) {
  std::vector<LiveBand> out;
  switch (p.kind) {
    case stl::Template::Envelope:
      add_level_bands(out, p.under_pu, p.under_s, stl::kUnderPu, stl::kUnderS,
                      LiveTraceRule::EnvelopeMin);
      add_level_bands(out, p.over_pu, p.over_s, stl::kOverPu, stl::kOverS,
                      LiveTraceRule::EnvelopeMax);
      break;
    case stl::Template::FrequencyBand: {
      const double lo = p.f_lo_hz.value_or(stl::kFLoHz);
      const double hi = p.f_hi_hz.value_or(stl::kFHiHz);
      out.push_back({.level = lo, .label = std::format("{} Hz", lo)});
      out.push_back({.level = hi, .label = std::format("{} Hz", hi)});
      break;
    }
    case stl::Template::Rocof:
    case stl::Template::Damping:
      break;
  }
  return out;
}

std::string constants_source(const stl::Params& p) {
  const std::vector<stl::Constant> in_force = stl::constants(p);
  if (std::ranges::any_of(in_force, &stl::Constant::set_by_case)) {
    return "case file";
  }
  for (const stl::Constant& c : in_force) {
    if (c.tag.starts_with(kCited)) {
      return c.tag.substr(kCited.size()) + ", template defaults";
    }
  }
  return "template defaults";
}

std::vector<LiveMark> marks_of(const io::GridCase& gc) {
  std::vector<LiveMark> out;
  for (const build::Event& e : gc.build.events) {
    std::visit(
        [&](const auto& ev) {
          using T = std::decay_t<decltype(ev)>;
          if constexpr (std::is_same_v<T, build::BusFault>) {
            out.push_back({.t_s = ev.t,
                           .duration_s = ev.duration,
                           .label = std::format("fault bus {}", ev.bus)});
          } else if constexpr (std::is_same_v<T, build::GenTrip>) {
            out.push_back({.t_s = ev.t, .label = std::format("trip gen {} {}", ev.bus, ev.id)});
          } else if constexpr (std::is_same_v<T, build::BranchOpen>) {
            out.push_back({.t_s = ev.t, .label = std::format("open {}-{}", ev.from, ev.to)});
          } else {
            out.push_back({.t_s = ev.t, .label = std::format("close {}-{}", ev.from, ev.to)});
          }
        },
        e);
  }
  for (const cyber::Params& p : gc.perturbations) {
    out.push_back(
        {.t_s = p.t0_s, .duration_s = p.duration_s, .label = cyber::describe(p), .attack = true});
  }
  std::ranges::sort(out, {}, &LiveMark::t_s);
  return out;
}

void add_specifications(LiveLayout& layout, std::span<const SpecificationScore> scores,
                        const io::GridCase* gc) {
  if (gc != nullptr && gc->specifications.size() != scores.size()) {
    throw Error(std::format("live layout: {} specification records but {} scores",
                            gc->specifications.size(), scores.size()));
  }
  for (std::size_t i = 0; i < scores.size(); ++i) {
    const SpecificationScore& s = scores[i];
    LiveSpec spec{.name = s.name,
                  .kind = s.kind,
                  .unit = s.unit,
                  .first_formula = layout.formulas.size(),
                  .formulas = s.formulas.size()};
    if (gc != nullptr) {
      spec.bands = bands_of(gc->specifications[i]);
      spec.source = constants_source(gc->specifications[i]);
    }
    for (const FormulaScore& f : s.formulas) {
      layout.formulas.push_back({.label = f.label, .spec = i, .signals = {}});
    }
    layout.specs.push_back(std::move(spec));
  }
}

void add_columns(LiveLayout& layout, const Result& result) {
  layout.time = result.time().data();
  layout.rows_planned = result.time().size();
  for (const std::string& name : result.names()) {
    layout.columns.push_back({.name = name, .data = result.column(name).data()});
  }
}

}  // namespace dommel::cli

namespace dommel::cli {

LiveLayout preview_layout(const io::GridCase& gc) {
  LiveLayout layout;
  layout.fidelity = "EMT";
  layout.t_end_s = gc.options.t_end;
  layout.dt_s = gc.options.dt;
  for (const stl::Params& p : gc.specifications) {
    layout.specs.push_back({.name = p.name,
                            .kind = std::string(stl::to_string(p.kind)),
                            .unit = stl::unit_of(p),
                            .source = constants_source(p),
                            .bands = bands_of(p)});
  }
  layout.marks = marks_of(gc);
  return layout;
}

}  // namespace dommel::cli
