#include "ui/tui_scene.hpp"

#include "dommel/errors.hpp"
#include "dommel/io/grid_case.hpp"

#include "cli/live_layout.hpp"
#include "ui/chart.hpp"
#include "ui/diagram_cmd.hpp"
#include "ui/figure.hpp"
#include "ui/text.hpp"

#include <algorithm>
#include <array>
#include <format>
#include <functional>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>

namespace dommel::ui {
namespace {

constexpr double kEventBeforeS = 0.5;  // spec rule P7: event window, first event - 0.5 s
constexpr double kEventAfterS = 2.0;   // ... to the last event + 2 s

std::string bus_of_formula(const LiveLayout& l, std::size_t f) {
  const LiveFormula& lf = l.formulas.at(f);
  if (lf.trace >= l.traces.size()) {
    return {};
  }
  for (const std::size_t i : lf.signals) {
    const LiveTraceSignal& s = l.traces[lf.trace].signals.at(i);
    if (s.rule != LiveTraceRule::Other) {
      return std::to_string(s.bus);
    }
  }
  return {};
}

// The element (a bus number, a device name) of the signal a formula reads,
// for the legend's binding line: the envelope's bus, or the probe element
// in the formula's first read signal.
std::string element_of_formula(const LiveLayout& l, std::size_t f) {
  std::string bus = bus_of_formula(l, f);
  if (!bus.empty()) {
    return bus;
  }
  const LiveFormula& lf = l.formulas.at(f);
  if (lf.trace < l.traces.size() && !lf.signals.empty()) {
    const std::string& label = l.traces[lf.trace].signals.at(lf.signals.front()).label;
    if (const std::optional<ProbeName> p = split_probe_name(label)) {
      return p->element;
    }
    return label;
  }
  return {};
}

}  // namespace

void TuiScene::attach(LiveFeed* feed) {
  feed_ = feed;
  built_ = false;
  scores_.clear();
  verdicts_.clear();
  judged_ = nullptr;
  columns_.clear();
  hero_.reset();
  lower_.clear();
  hero_spec_ = SpecVerdict::kNone;
  hero_key_ = {SpecVerdict::kNone, LiveTraceRule::Other};
  hero_traced_ = false;
  protection_.clear();
}

const CaseFacts& TuiScene::facts_of(const std::filesystem::path& p) const {
  auto it = facts_.find(p);
  if (it == facts_.end()) {
    it = facts_.emplace(p, read_case_facts(p)).first;
  }
  return it->second;
}

double TuiScene::t_end_s() const {
  const LiveLayout* l = layout();
  return l == nullptr ? 0.0 : l->t_end_s;
}

std::size_t TuiScene::hero_spec() const {
  // The binding requirement: the first NOT MET one, else the one with the
  // least margin, else the first (spec "Screen model": the hero plot shows
  // the signal of the binding requirement).
  std::size_t best = verdicts_.empty() ? SpecVerdict::kNone : 0;
  for (std::size_t s = 0; s < verdicts_.size(); ++s) {
    const SpecVerdict& v = verdicts_[s];
    const SpecVerdict& b = verdicts_[best];
    if (v.worst == SpecVerdict::kNone) {
      continue;
    }
    if (b.worst == SpecVerdict::kNone || v.rho < b.rho) {
      best = s;
    }
  }
  return best;
}

// The group the binding formula reads: for an envelope, its vt_fund_min
// group (an under band) or its vt_fund_max group (an over band); the
// specification's first group before any formula is scored.
std::size_t TuiScene::binding_group(const LiveLayout& l, std::span<const Group> traced) const {
  if (hero_spec_ == SpecVerdict::kNone) {
    return 0;
  }
  const SpecVerdict& v = verdicts_.at(hero_spec_);
  if (v.worst == SpecVerdict::kNone) {
    return 0;
  }
  const LiveFormula& f = l.formulas.at(v.worst);
  for (std::size_t g = 0; g < traced.size(); ++g) {
    if (traced[g].trace == f.trace && std::ranges::any_of(f.signals, [&](std::size_t i) {
          return std::ranges::find(traced[g].signals, i) != traced[g].signals.end();
        })) {
      return g;
    }
  }
  return 0;
}

std::pair<std::size_t, LiveTraceRule> TuiScene::hero_key(const LiveLayout& l) const {
  const std::size_t spec = hero_spec();
  if (spec == SpecVerdict::kNone || spec >= verdicts_.size()) {
    return {spec, LiveTraceRule::Other};
  }
  const SpecVerdict& v = verdicts_.at(spec);
  if (v.worst == SpecVerdict::kNone || l.formulas.at(v.worst).trace == LiveFormula::kNoTrace) {
    return {spec, LiveTraceRule::Other};
  }
  const LiveFormula& f = l.formulas.at(v.worst);
  const LiveTraceView& t = l.traces.at(f.trace);
  return {spec, f.signals.empty() ? LiveTraceRule::Other : t.signals.at(f.signals.front()).rule};
}

void TuiScene::build_hero(const LiveLayout& l, const TuiModel& m) {
  hero_.reset();
  hero_traced_ = false;
  if (hero_spec_ == SpecVerdict::kNone) {
    // No specification: the hero shows the recorded bus voltages, and the
    // strip says the case judges nothing (spec "No specification").
    const auto vt = std::ranges::find(columns_, std::string("vt"), &Group::kind);
    if (vt != columns_.end()) {
      hero_ = *vt;
      reset_folds(*hero_, l, window_.first, window_.second);
    }
    return;
  }
  std::vector<Group> traced = trace_groups(l, hero_spec_);
  const std::size_t pick = binding_group(l, traced);
  if (!traced.empty()) {
    hero_ = std::move(traced.at(pick));
    hero_traced_ = true;
  } else {
    // Fallback without bands: no trace (RMS, or a trace dropped at its size
    // limit). Plot the recorded bus voltages, draw no bands, say why.
    const auto vt = std::ranges::find(columns_, std::string("vt"), &Group::kind);
    if (vt != columns_.end()) {
      hero_ = *vt;
    }
  }
  if (hero_) {
    reset_folds(*hero_, l, window_.first, window_.second);
  }
  build_ghost();
  (void)m;
}

// The baseline's group of the hero's quantity (same trace rule, or same
// probe kind), for the dim ghost line of an attacked run.
void TuiScene::build_ghost() {
  ghost_.reset();
  if (!hero_ || baseline_ == nullptr || baseline_->layout() == nullptr) {
    return;
  }
  const LiveLayout& b = *baseline_->layout();
  std::vector<Group> groups = hero_traced_ ? trace_groups(b, hero_spec_) : column_groups(b);
  const auto same = std::ranges::find_if(
      groups, [&](const Group& g) { return g.kind == hero_->kind && g.rule == hero_->rule; });
  if (same != groups.end()) {
    ghost_ = std::move(*same);
    reset_folds(*ghost_, b, window_.first, window_.second);
  }
}

void TuiScene::build_lower(const LiveLayout& l, const TuiModel& m) {
  lower_.clear();
  std::vector<std::string> kinds;
  if (!m.chosen().empty()) {
    for (const std::string& name : m.chosen()) {
      const std::optional<ProbeName> p = split_probe_name(name);
      const std::string kind = p ? p->kind : name;
      if (std::ranges::find(kinds, kind) == kinds.end()) {
        kinds.push_back(kind);
      }
    }
  } else {
    kinds = preset_kinds(m.preset());
  }
  for (const std::string& kind : kinds) {
    const auto g = std::ranges::find(columns_, kind, &Group::kind);
    if (g == columns_.end()) {
      continue;
    }
    Group copy = *g;
    if (!m.chosen().empty()) {
      std::erase_if(copy.series, [&](const GroupSeries& s) {
        return std::ranges::find(m.chosen(), kind + "(" + s.element + ")") == m.chosen().end();
      });
    }
    reset_folds(copy, l, window_.first, window_.second);
    lower_.push_back(std::move(copy));
  }
}

void TuiScene::rebuild(const TuiModel& m) {
  const LiveLayout& l = *layout();
  columns_ = column_groups(l);
  const std::pair<double, double> full{0.0, std::max(l.t_end_s, l.dt_s)};
  window_ = m.window().value_or(full);
  preset_ = m.preset();
  chosen_ = m.chosen();
  hero_spec_ = hero_spec();
  hero_key_ = hero_key(l);
  build_hero(l, m);
  build_lower(l, m);
}

void TuiScene::load_preview(const TuiModel& m) {
  if (m.cases().empty()) {
    return;
  }
  const std::filesystem::path& p = m.cases().at(m.selected_case());
  if (p == preview_path_) {
    return;
  }
  preview_path_ = p;
  preview_.reset();
  preview_error_.clear();
  inverters_.clear();
  case_attacks_.clear();
  network_.reset();
  network_layout_.reset();
  network_marks_ = {};
  network_note_.clear();
  try {
    const io::GridCase gc = io::read_grid_case(p);
    preview_ = cli::preview_layout(gc);
    network_ = network_of(gc);
    network_marks_ = case_marks(gc);
    f_nominal_hz_ = gc.network.f_hz;
    case_attacks_ = gc.perturbations;
    if (gc.dynamics) {
      for (const grid::IbrDynamics& d : gc.dynamics->ibrs) {
        inverters_.push_back(
            {.name = std::format("{}_{}", d.bus, d.id),
             .bus = d.bus,
             .model = InverterModel::Wecc,
             .model_label = d.reec_d ? "WECC REGC_A/REEC_D" : "WECC REGC_A/REEC_B"});
      }
      for (const grid::GflDynamics& d : gc.dynamics->gfls) {
        inverters_.push_back({.name = std::format("{}_{}", d.bus, d.id),
                              .bus = d.bus,
                              .model = InverterModel::GflAvg,
                              .model_label = "GFL-AVG"});
      }
    }
  } catch (const Error& e) {
    preview_error_ = e.what();
  }
}

PlotSpec TuiScene::empty_hero(const TuiModel& m, std::size_t width) const {
  const LiveLayout& l = *layout();
  PaneContext c = context(m, std::nullopt);
  Group none;
  none.title = "Bus voltage, fundamental";
  none.kind = "vt_fund_min";
  none.unit = "pu";
  none.element_word = "buses";
  if (!l.specs.empty()) {
    for (const LiveBand& b : l.specs.front().bands) {
      if (b.bounds != LiveTraceRule::EnvelopeMax) {
        c.bands.push_back(b);
      }
    }
  }
  c.note = l.specs.empty()
               ? "no data yet: r runs the case"
               : "no data yet: r runs the case; the bands are what it will be judged by";
  PlotSpec p = build_plot(none, c, width);
  if (l.specs.empty() || l.specs.front().kind != "envelope") {
    p.title = "No data yet";
    p.unit.clear();
  }
  return p;
}

void TuiScene::build_network_layout() {
  if (!network_ || network_layout_ || !network_note_.empty()) {
    return;
  }
  try {
    network_layout_ = cached_layout(*network_, layout_dir_, network_note_);
  } catch (const std::exception& e) {
    network_note_ = e.what();
  }
}

std::string TuiScene::network_title(const TuiModel& m) const {
  const TuiModel::NetworkView& v = m.network_view();
  const LiveLayout* l = feed_ == nullptr ? nullptr : feed_->layout();
  std::string t = l == nullptr ? "no run: not coloured"
                               : std::format("vt at t = {:.3f} s", v.t_s.value_or(l->t_end_s));
  return std::format("Network  {}  zoom {:g}x (arrows pan, + - zoom, [ ] time, esc closes)", t,
                     v.zoom);
}

std::vector<StyledLine> TuiScene::network_lines(const TuiModel& m, std::size_t width,
                                                std::size_t rows) const {
  if (!network_ || !network_layout_) {
    return {StyledLine{{.text = network_note_.empty() ? "no network: no case read" : network_note_,
                        .token = Token::Dim}}};
  }
  DiagramView view{.net = &*network_, .layout = &*network_layout_, .marks = network_marks_};
  const LiveLayout* l = feed_ == nullptr ? nullptr : feed_->layout();
  const std::size_t published = feed_ == nullptr ? 0 : feed_->rows();
  if (l != nullptr && l->time != nullptr && published > 0) {
    const double want = m.network_view().t_s.value_or(l->t_end_s);
    const double* end = l->time + published;
    const double* at = std::lower_bound(l->time, end, want);
    const std::size_t r = at == end ? published - 1 : static_cast<std::size_t>(at - l->time);
    std::map<std::string_view, const double*> col;
    for (const LiveColumn& c : l->columns) {
      col.emplace(c.name, c.data);
    }
    colour_view(view, l->time[r], [&](std::string_view name) -> std::optional<double> {
      const auto it = col.find(name);
      return it == col.end() ? std::nullopt : std::optional<double>(it->second[r]);
    });
    view.colour = DiagramColour::Voltage;
  }
  const TuiModel::NetworkView& v = m.network_view();
  return render_diagram_text(view, width, rows, {.zoom = v.zoom, .cx = v.cx, .cy = v.cy});
}

void TuiScene::update(TuiModel& m) {
  load_preview(m);
  if (m.overlay() == Overlay::Network) {
    build_network_layout();
  }
  if (feed_ == nullptr || feed_->layout() == nullptr) {
    verdicts_.clear();
    judged_ = layout();
    if (const LiveLayout* l = judged_) {
      window_ = m.window().value_or(std::pair{0.0, std::max(l->t_end_s, l->dt_s)});
      for (std::size_t s = 0; s < l->specs.size(); ++s) {
        verdicts_.emplace_back();  // Verdict::NotRun
      }
    }
    return;
  }
  const LiveLayout& l = *feed_->layout();
  judged_ = &l;
  const LiveScores& newest = feed_->scores().read().value;
  scores_.assign(newest.begin(), newest.end());
  verdicts_.clear();
  for (std::size_t s = 0; s < l.specs.size(); ++s) {
    verdicts_.push_back(judge(l, s, scores_, m.state()));
  }
  apply_grid_bounds(verdicts_, feed_->bounds());
  const std::pair<double, double> full{0.0, std::max(l.t_end_s, l.dt_s)};
  const bool changed = !built_ || m.window().value_or(full) != window_ || m.preset() != preset_ ||
                       m.chosen() != chosen_ || hero_key(l) != hero_key_;
  if (changed) {
    rebuild(m);
    built_ = true;
  }
  if (hero_) {
    fold_published(*hero_, *feed_);
  }
  if (protection_.empty()) {
    if (const LiveProtection* p = feed_->protection()) {
      protection_ = protection_devices(*p, f_nominal_hz_);
    }
  }
  baseline_verdicts_.clear();
  if (baseline_ != nullptr && baseline_->layout() != nullptr) {
    const LiveScores& b = baseline_->scores().read().value;
    baseline_scores_.assign(b.begin(), b.end());
    for (std::size_t s = 0; s < baseline_->layout()->specs.size(); ++s) {
      baseline_verdicts_.push_back(
          judge(*baseline_->layout(), s, baseline_scores_, RunState::Finished));
    }
    apply_grid_bounds(baseline_verdicts_, baseline_->bounds());
  }
  if (ghost_ && baseline_ != nullptr) {
    fold_published(*ghost_, *baseline_);
  }
  for (Group& g : lower_) {
    fold_published(g, *feed_);
  }
}

PaneContext TuiScene::context(const TuiModel& m, std::optional<double> now_s) const {
  PaneContext c;
  if (const LiveLayout* l = layout()) {
    c.marks = l->marks;
  }
  c.now_s = now_s;
  c.cursor_s = m.cursor_s();
  c.t0_s = window_.first;
  c.t1_s = window_.second;
  return c;
}

PaneContext TuiScene::hero_context(const TuiModel& m, std::optional<double> now_s) const {
  PaneContext c = context(m, now_s);
  const LiveLayout& l = *layout();
  if (hero_spec_ == SpecVerdict::kNone || !hero_) {
    return c;
  }
  const LiveSpec& spec = l.specs.at(hero_spec_);
  const SpecVerdict& v = verdicts_.at(hero_spec_);
  if (hero_traced_) {
    for (const LiveBand& b : spec.bands) {
      if (b.bounds == hero_->rule) {
        c.bands.push_back(b);
      }
    }
    c.title_suffix = "(the signal the requirement scores)";
  } else {
    c.note = l.trace_note.empty()
                 ? "the requirement reads the monitor's own signal; no bands drawn over this one"
                 : l.trace_note + "; no bands drawn over vt";
  }
  const auto why = [&](std::size_t f) {
    if (v.verdict == Verdict::Undecided) {
      return std::string("(undecided at the grid)");
    }
    const bool failed = f < scores_.size() && scores_[f].scored && scores_[f].rho < 0.0;
    return std::string(failed ? "(NOT MET)" : "(least margin)");
  };
  if (v.worst != SpecVerdict::kNone) {
    c.prefer.push_back(element_of_formula(l, v.worst));
    c.prefer_why.push_back(why(v.worst));
  }
  if (v.next != SpecVerdict::kNone) {
    c.prefer.push_back(element_of_formula(l, v.next));
    c.prefer_why.push_back("(second)");
  }
  return c;
}

std::vector<std::string> TuiScene::verdict_rows() const {
  std::vector<std::string> out;
  const LiveLayout* l = layout();
  if (l == nullptr) {
    return out;
  }
  std::vector<std::size_t> order;
  for (std::size_t f = 0; f < scores_.size() && f < l->formulas.size(); ++f) {
    if (scores_[f].scored) {
      order.push_back(f);
    }
  }
  std::ranges::stable_sort(order, {}, [&](std::size_t f) { return scores_[f].rho; });
  for (const std::size_t f : order) {
    const LiveFormulaScore& s = scores_[f];
    const LiveSpec& spec = l->specs.at(l->formulas[f].spec);
    out.push_back(std::format("{:<12} {:<44} {:>12}   window from {}, binding sample {}", spec.name,
                              l->formulas[f].label, margin_text(s.rho, spec.unit), time_text(s.t_s),
                              time_text(s.sample_t_s)));
  }
  return out;
}

std::string TuiScene::requirements_tsv() const {
  std::string out =
      "specification\tformula\tverdict\tmargin\twindow from [s]\tbinding sample [s]\n";
  const LiveLayout* l = layout();
  if (l == nullptr) {
    return out;
  }
  std::vector<std::size_t> order;
  for (std::size_t f = 0; f < scores_.size() && f < l->formulas.size(); ++f) {
    order.push_back(f);
  }
  std::ranges::stable_sort(order, {}, [&](std::size_t f) {
    return scores_[f].scored ? scores_[f].rho : std::numeric_limits<double>::infinity();
  });
  for (const std::size_t f : order) {
    const LiveFormulaScore& s = scores_[f];
    const std::size_t spec_index = l->formulas[f].spec;
    const LiveSpec& spec = l->specs.at(spec_index);
    const std::string_view word =
        spec_index < verdicts_.size() ? verdict_word(verdicts_[spec_index].verdict) : "";
    out += std::format("{}\t{}\t{}\t{}\t{}\t{}\n", spec.name, l->formulas[f].label, word,
                       s.scored ? margin_text(s.rho, spec.unit) : std::string("not scored"),
                       s.scored ? std::format("{:.6g}", s.t_s) : std::string(),
                       s.scored ? std::format("{:.6g}", s.sample_t_s) : std::string());
  }
  return out;
}

std::string TuiScene::events_tsv() const {
  std::string out = "t [s]\tduration [s]\tkind\tdescription\n";
  const LiveLayout* l = layout();
  if (l == nullptr) {
    return out;
  }
  for (const LiveMark& m : l->marks) {
    out += std::format("{:.6g}\t{:.6g}\t{}\t{}\n", m.t_s, m.duration_s,
                       m.attack ? "attack" : "event", m.label);
  }
  return out;
}

std::vector<std::pair<std::string, std::string>> TuiScene::signal_list() const {
  std::vector<std::pair<std::string, std::string>> out;
  for (const Group& g : columns_) {
    for (const GroupSeries& s : g.series) {
      out.emplace_back(g.kind + "(" + s.element + ")", g.unit);
    }
  }
  return out;
}

std::optional<std::pair<double, double>> TuiScene::zoom_window(int step) const {
  const LiveLayout* l = layout();
  if (l == nullptr || step == 0) {
    return std::nullopt;
  }
  const double t_end = std::max(l->t_end_s, l->dt_s);
  if (step == 1 && !l->marks.empty()) {
    double lo = std::numeric_limits<double>::max();
    double hi = 0.0;
    for (const LiveMark& mk : l->marks) {
      lo = std::min(lo, mk.t_s);
      hi = std::max(hi, mk.t_s + mk.duration_s);
    }
    return std::pair{std::max(0.0, lo - kEventBeforeS), std::min(t_end, hi + kEventAfterS)};
  }
  if (step == 2 && hero_spec_ != SpecVerdict::kNone) {
    const SpecVerdict& v = verdicts_.at(hero_spec_);
    if (v.worst != SpecVerdict::kNone && v.worst < scores_.size()) {
      const LiveFormulaScore& s = scores_[v.worst];
      const double lo = std::max(0.0, s.t_s - kEventBeforeS);
      const double hi = std::min(t_end, std::max(s.sample_t_s, s.t_s) + kEventAfterS);
      if (hi > lo) {
        return std::pair{lo, hi};
      }
    }
  }
  return std::nullopt;
}

ScreenInputs TuiScene::inputs(const TuiModel& m, std::size_t width, std::size_t height,
                              const RunClock& clock) const {
  ScreenInputs in;
  in.model = &m;
  // The layout the verdicts were judged against, not layout(): the run
  // thread can publish its layout after the last update(), and a frame
  // drawn then would index verdicts that do not exist yet.
  in.layout = judged_;
  in.scores = scores_;
  in.verdicts = verdicts_;
  in.bounds = feed_ == nullptr ? nullptr : feed_->bounds();
  if (!m.cases().empty()) {
    const std::filesystem::path& p = m.cases().at(m.selected_case());
    in.case_label = p.parent_path().filename().string() + "/" + p.filename().string();
    in.case_facts = facts_of(p);
  }
  in.t_s = clock.t_s;
  in.t_end_s = clock.t_end_s;
  in.wall_s = clock.wall_s;
  in.eta_s = clock.eta_s;
  in.preparing = clock.preparing;
  const ScreenGeometry g = screen_geometry(width, height);
  if (!g.fits || in.layout == nullptr) {
    return in;
  }
  const std::optional<double> now_s =
      m.state() == RunState::Running ? std::optional<double>(clock.t_s) : std::nullopt;
  if (hero_) {
    in.plots.push_back(build_plot(*hero_, hero_context(m, now_s), g.plot_width));
    add_ghost(in.plots.back(), dot_columns(g.plot_width));
  } else {
    in.plots.push_back(empty_hero(m, g.plot_width));
  }
  const std::size_t lower_panes = g.third ? 2 : 1;
  for (std::size_t i = 0; i < lower_panes; ++i) {
    if (i < lower_.size()) {
      in.plots.push_back(build_plot(lower_[i], context(m, now_s), g.lower_width));
    } else {
      in.plots.emplace_back();
    }
  }
  if (in.layout->specs.empty()) {
    for (const Group& grp : lower_) {
      in.facts.push_back(fact_line(grp, in.layout->t_end_s));
    }
    if (hero_) {
      in.facts.insert(in.facts.begin(), fact_line(*hero_, in.layout->t_end_s));
    }
  }
  if (m.overlay() == Overlay::Signals) {
    for (const auto& [name, unit] : signal_list()) {
      const bool on = std::ranges::find(m.chosen(), name) != m.chosen().end();
      in.signal_rows.push_back(std::format("[{}] {:<24} {}", on ? 'x' : ' ', name, unit));
    }
  }
  in.baseline_verdicts = baseline_verdicts_;
  if (m.overlay() == Overlay::Fleet) {
    constexpr std::size_t kOverlayChrome = 8;  // header, borders, status, key bar
    in.overlay_title = "Inverters (state from the recorded mode columns; esc closes)";
    in.overlay_rows = fleet_lines(m, width, height > kOverlayChrome ? height - kOverlayChrome : 1);
  }
  if (m.overlay() == Overlay::Network) {
    constexpr std::size_t kOverlayChrome = 8;  // header, borders, status, key bar
    constexpr std::size_t kBoxCols = 10;       // overlay margins (2 x 4) and border (2)
    in.overlay_title = network_title(m);
    in.overlay_lines = network_lines(m, width > kBoxCols ? width - kBoxCols : 1,
                                     height > kOverlayChrome ? height - kOverlayChrome : 1);
  }
  if (m.overlay() == Overlay::Protection) {
    constexpr std::size_t kOverlayChrome = 8;
    in.overlay_title = "Relays, binding element first (enter expands, y copies, esc closes)";
    in.overlay_rows = protection_rows(m, height > kOverlayChrome ? height - kOverlayChrome : 1);
  }
  if (feed_ != nullptr && feed_->protection() != nullptr) {
    in.protection_summary = protection_summary(protection_);
  }
  if (m.overlay() == Overlay::Verdicts || m.overlay() == Overlay::None) {
    in.verdict_rows = verdict_rows();
  }
  if (m.overlay() == Overlay::Cases) {
    for (const CaseRow& r : m.case_rows()) {
      in.picker.push_back(
          {.row = r, .facts = r.header ? CaseFacts{} : facts_of(m.cases().at(r.case_index))});
    }
  }
  return in;
}

// The baseline of the hero's first line as a dim line under the others
// (spec B: "the baseline draws as a dim ghost trace"); with kMaxPlotLines
// lines drawn it takes the last line's place.
std::optional<std::string> TuiScene::hero_svg(const TuiModel& m, Theme theme) const {
  if (!hero_) {
    return std::nullopt;
  }
  PlotSpec p = svg_plot_spec(*hero_, hero_context(m, std::nullopt), kPanelBox.width_px);
  add_ghost(p, svg_plot_columns(kPanelBox.width_px));
  return render_plot_svg(p, theme, kPanelBox);
}

void TuiScene::add_ghost(PlotSpec& p, std::size_t columns) const {
  if (!ghost_ || !hero_ || p.lines.empty()) {
    return;
  }
  const std::string& first = p.lines.front().legend;
  const auto s = std::ranges::find_if(ghost_->series, [&](const GroupSeries& gs) {
    return first == gs.element || first.starts_with(gs.element + " ") ||
           first.starts_with("bus " + gs.element + " ") || first == "bus " + gs.element;
  });
  if (s == ghost_->series.end()) {
    return;
  }
  PlotLine line{
      .columns = to_columns(s->fold.buckets(), columns), .token = Token::Dim, .legend = "baseline"};
  if (p.lines.size() >= kMaxPlotLines) {
    p.lines.back() = std::move(line);
  } else {
    p.lines.insert(p.lines.begin(), std::move(line));
  }
}

std::vector<FleetRow> TuiScene::fleet_rows(bool emt) const {
  std::vector<FleetRow> rows;
  const LiveLayout* l = feed_ != nullptr ? feed_->layout() : nullptr;
  const std::size_t n = l != nullptr ? feed_->rows() : 0;
  std::map<std::string, const double*, std::less<>> col;
  if (l != nullptr) {
    for (const LiveColumn& c : l->columns) {
      col.emplace(c.name, c.data);
    }
  }
  struct Ctx {
    const std::map<std::string, const double*, std::less<>>* col;
    const std::string* name;
    std::size_t n;
  };
  const ModeLookup lookup = [](const void* p, std::string_view kind) -> std::optional<double> {
    const auto* c = static_cast<const Ctx*>(p);
    const auto it = c->col->find(std::format("{}({})", kind, *c->name));
    if (it == c->col->end() || c->n == 0) {
      return std::nullopt;
    }
    return it->second[c->n - 1];
  };
  for (std::size_t i = 0; i < inverters_.size(); ++i) {
    const InverterInfo& inv = inverters_[i];
    const Ctx ctx{.col = &col, .name = &inv.name, .n = n};
    FleetRow r{.inverter = i};
    r.state = derive_state(inv.model, emt, &ctx, lookup, &r.missing);
    r.p_pu = lookup(&ctx, "pe");
    r.q_pu = lookup(&ctx, "qe");
    r.v_pu = lookup(&ctx, "vterm");
    rows.push_back(std::move(r));
  }
  return rows;
}

std::optional<std::size_t> TuiScene::fleet_pick(const TuiModel& m) const {
  const std::vector<FleetRow> rows = sorted_rows(
      fleet_rows(!m.rms()), inverters_, static_cast<FleetSort>(m.fleet_sort()), m.filter());
  if (m.list_cursor() >= rows.size()) {
    return std::nullopt;
  }
  return rows[m.list_cursor()].inverter;
}

std::vector<std::string> TuiScene::fleet_lines(const TuiModel& m, std::size_t width,
                                               std::size_t rows) const {
  constexpr std::array<std::string_view, kFleetSorts> kSortNames = {"worst", "name", "bus",
                                                                    "P",     "Q",    "V"};
  // The sparkline goes below 100 columns (spec A, "Screen").
  constexpr std::size_t kSparkMinWidth = 100;
  constexpr std::size_t kSparkCells = 24;
  const bool spark = width >= kSparkMinWidth;
  const std::vector<FleetRow> all = fleet_rows(!m.rms());
  const std::vector<FleetRow> shown =
      sorted_rows(all, inverters_, static_cast<FleetSort>(m.fleet_sort()), m.filter());
  std::vector<std::string> out;
  if (inverters_.empty()) {
    out.emplace_back("the case has no inverter");
    return out;
  }
  out.push_back(fleet_summary(all) +
                (feed_ == nullptr || feed_->layout() == nullptr ? "  (r runs the case)" : ""));
  out.push_back(std::format("sort: {}   filter: {}{}",
                            kSortNames.at(static_cast<std::size_t>(m.fleet_sort())), m.filter(),
                            m.filtering() ? "_" : ""));
  out.push_back(std::format("  {:<12} {:>6} {:<19} {:<15} {:>9} {:>9} {:>9}{}", "name", "bus",
                            "model", "state", "P [pu]", "Q [pu]", "V [pu]",
                            spark ? "  V lowest per cell, over the run" : ""));
  const std::size_t body = rows > out.size() ? rows - out.size() : 0;
  const std::size_t first =
      m.list_cursor() >= body ? m.list_cursor() + 1 - body : 0;  // keep the cursor in view
  const auto num = [](const std::optional<double>& v) {
    return v ? std::format("{:9.4f}", *v) : std::string("        -");
  };
  for (std::size_t k = first; k < shown.size() && k < first + body; ++k) {
    const FleetRow& r = shown[k];
    const InverterInfo& inv = inverters_[r.inverter];
    std::string line = std::format(
        "{} {:<12} {:>6} {:<19} {:<15} {} {} {}", k == m.list_cursor() ? '>' : ' ', inv.name,
        inv.bus, inv.model_label, state_word(r.state), num(r.p_pu), num(r.q_pu), num(r.v_pu));
    if (spark) {
      line += "  " + vterm_spark(inv.name, kSparkCells);
    }
    out.push_back(std::move(line));
  }
  return out;
}

// The terminal voltage of `name` over the published rows as a sparkline,
// each cell the lowest value of its rows.
std::string TuiScene::vterm_spark(const std::string& name, std::size_t cells) const {
  const LiveLayout* l = feed_ != nullptr ? feed_->layout() : nullptr;
  if (l == nullptr) {
    return "";
  }
  const auto c = std::ranges::find(l->columns, "vterm(" + name + ")", &LiveColumn::name);
  const std::size_t n = feed_->rows();
  if (c == l->columns.end() || n == 0) {
    return "";
  }
  std::vector<Bucket> b(cells);
  for (std::size_t r = 0; r < n; ++r) {
    Bucket& k = b[std::min(cells - 1, r * cells / std::max<std::size_t>(l->rows_planned, 1))];
    const double v = c->data[r];
    k.min = k.any ? std::min(k.min, v) : v;
    k.max = k.any ? std::max(k.max, v) : v;
    k.any = true;
  }
  const std::optional<Bucket> e = extent(b);
  if (!e) {
    return "";
  }
  std::vector<ScanBucket> drawn;
  for (const Bucket& k : b) {
    // Each cell draws its lowest voltage: a dip that a cell's midpoint
    // would hide is what a ride-through reader looks for.
    drawn.push_back(k.any ? ScanBucket{.lo = k.min, .hi = k.min, .last = k.min}
                          : ScanBucket{.lo = std::numeric_limits<double>::quiet_NaN(),
                                       .hi = std::numeric_limits<double>::quiet_NaN(),
                                       .last = std::numeric_limits<double>::quiet_NaN()});
  }
  return sparkline(drawn, e->min, e->max, cells);
}

std::vector<std::string> TuiScene::protection_rows(const TuiModel& m, std::size_t rows) const {
  if (feed_ == nullptr || feed_->protection() == nullptr) {
    return {m.state() == RunState::Running
                ? "the relays' margins come at the end of the run"
                : "no run yet: r runs the case, then this lists every relay"};
  }
  return protection_lines(protection_, m.expanded(), m.list_cursor(), rows);
}

std::string TuiScene::fleet_tsv(const TuiModel& m) const {
  const std::vector<FleetRow> shown = sorted_rows(
      fleet_rows(!m.rms()), inverters_, static_cast<FleetSort>(m.fleet_sort()), m.filter());
  const auto num = [](const std::optional<double>& v) {
    return v ? std::format("{:.6g}", *v) : std::string();
  };
  std::string out = "name\tbus\tmodel\tstate\tP [pu]\tQ [pu]\tV [pu]\n";
  for (const FleetRow& r : shown) {
    const InverterInfo& inv = inverters_[r.inverter];
    out += std::format("{}\t{}\t{}\t{}\t{}\t{}\t{}\n", inv.name, inv.bus, inv.model_label,
                       state_word(r.state), num(r.p_pu), num(r.q_pu), num(r.v_pu));
  }
  return out;
}

WindowCsv TuiScene::hero_csv(const TuiModel& m, std::size_t cap) const {
  if (!hero_ || feed_ == nullptr) {
    return {};
  }
  const std::size_t rows =
      hero_->trace == Group::kNoTrace ? feed_->rows() : feed_->trace_rows(hero_->trace);
  std::vector<std::size_t> series;
  for (const LinePick& p : pick_lines(*hero_, {}, {})) {
    series.push_back(p.index);
  }
  const std::pair<double, double> w = m.window().value_or(window_);
  return window_csv(*hero_, series, rows, w.first, w.second, cap);
}

}  // namespace dommel::ui
