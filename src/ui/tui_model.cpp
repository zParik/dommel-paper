#include "ui/tui_model.hpp"

#include "ui/engine_notes.hpp"
#include <toml++/toml.hpp>

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <stdexcept>
#include <system_error>
#include <utility>

namespace dommel::ui {

namespace {

constexpr std::array<std::string_view, 3> kBackends = {"auto", "eigen", "klu"};
// A case file larger than this is no hand-written case; the picker skips it
// rather than parse it (a guard on what the TOML reader is handed).
constexpr std::uintmax_t kCaseFileCapBytes = 16ULL * 1024 * 1024;
constexpr std::string_view kErrorPrefix = "dommel: error: ";
constexpr std::string_view kCasesPrefix = "cases/";

std::string lowered(std::string_view text) {
  std::string out(text);
  std::ranges::transform(out, out.begin(),
                         [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return out;
}

// The folder a case is listed under: its parent path without a leading "cases/".
std::string folder_of(const std::filesystem::path& path) {
  std::string parent = path.parent_path().generic_string();
  if (parent.starts_with(kCasesPrefix)) {
    parent.erase(0, kCasesPrefix.size());
  } else if (parent == "cases") {
    parent.clear();
  }
  return parent;
}

std::size_t array_size(const toml::table& doc, std::string_view key) {
  const toml::array* a = doc[key].as_array();
  return a == nullptr ? 0 : a->size();
}

}  // namespace

TuiModel::TuiModel(std::vector<std::filesystem::path> cases) : cases_(std::move(cases)) {
  const std::vector<CaseRow> rows = case_rows();
  const auto first = std::ranges::find(rows, false, &CaseRow::header);
  picker_cursor_ = first == rows.end() ? 0 : first->case_index;
}

void TuiModel::select_case(std::size_t index) {
  if (index >= cases_.size()) {
    throw std::out_of_range("TuiModel::select_case: no case at that index");
  }
  selected_case_ = index;
  picker_cursor_ = index;
  reset_zoom();
  cursor_s_.reset();
  chosen_.clear();
}

bool TuiModel::matches(std::size_t case_index) const {
  if (filter_.empty()) {
    return true;
  }
  const std::filesystem::path& path = cases_.at(case_index);
  const std::string haystack = lowered(folder_of(path) + "/" + path.stem().string());
  return haystack.find(lowered(filter_)) != std::string::npos;
}

std::vector<CaseRow> TuiModel::case_rows() const {
  std::vector<CaseRow> rows;
  std::string folder;
  bool first = true;
  for (std::size_t i = 0; i < cases_.size(); ++i) {
    if (!matches(i)) {
      continue;
    }
    const std::string f = folder_of(cases_.at(i));
    if ((first || f != folder) && !f.empty()) {
      rows.push_back({.text = f, .header = true, .case_index = 0});
    }
    first = false;
    folder = f;
    rows.push_back({.text = cases_.at(i).stem().string(), .header = false, .case_index = i});
  }
  return rows;
}

void TuiModel::move_picker(int delta) {
  std::vector<std::size_t> visible;
  for (std::size_t i = 0; i < cases_.size(); ++i) {
    if (matches(i)) {
      visible.push_back(i);
    }
  }
  if (visible.empty()) {
    return;
  }
  const auto at = std::ranges::find(visible, picker_cursor_);
  const auto here = at == visible.end() ? 0 : static_cast<long long>(at - visible.begin());
  const long long moved =
      std::clamp<long long>(here + delta, 0, static_cast<long long>(visible.size()) - 1);
  picker_cursor_ = visible.at(static_cast<std::size_t>(moved));
}

void TuiModel::type_filter(char c) {
  if (c == '\b') {
    if (!filter_.empty()) {
      filter_.pop_back();
    }
  } else if (std::isprint(static_cast<unsigned char>(c)) != 0 && filter_.size() < kMaxFilter) {
    filter_.push_back(c);
  }
  if (overlay_ == Overlay::Cases && !matches(picker_cursor_)) {
    move_picker(0);
    for (std::size_t i = 0; i < cases_.size(); ++i) {
      if (matches(i)) {
        picker_cursor_ = i;
        break;
      }
    }
  }
}

void TuiModel::clear_filter() {
  filter_.clear();
}

std::string_view TuiModel::backend() const {
  return kBackends.at(backend_);
}

void TuiModel::cycle_backend() {
  backend_ = (backend_ + 1) % kBackends.size();
}

std::vector<std::string> TuiModel::run_arguments() const {
  std::vector<std::string> args;
  if (cases_.empty()) {
    return args;
  }
  args.push_back(cases_.at(selected_case_).string());
  if (rms_) {
    args.emplace_back("--fidelity");
    args.emplace_back("rms");
  }
  if (backend_ != 0) {
    args.emplace_back("--backend");
    args.emplace_back(kBackends.at(backend_));
  }
  if (!cda_) {
    args.emplace_back("--no-cda");
  }
  return args;
}

void TuiModel::begin_run() {
  state_ = RunState::Running;
  error_.clear();
  notes_.clear();
  failure_open_ = false;
  end_t_s_ = 0.0;
}

void TuiModel::end_run(RunState state, std::string_view err_text, double t_s) {
  state_ = state;
  end_t_s_ = t_s;
  std::size_t at = 0;
  // Each line of the run's stderr goes to the log; the first error line is
  // the FAILED header's reason.
  while (at < err_text.size()) {
    const std::size_t nl = err_text.find('\n', at);
    const std::string_view line =
        err_text.substr(at, nl == std::string_view::npos ? std::string_view::npos : nl - at);
    if (!line.empty()) {
      if (error_.empty() && line.starts_with(kErrorPrefix)) {
        error_ = std::string(line.substr(kErrorPrefix.size()));
      }
      if (std::optional<std::string> note = plain_note(line)) {
        notes_.push(std::move(*note));
      }
      push_log(std::string(line));
    }
    if (nl == std::string_view::npos) {
      break;
    }
    at = nl + 1;
  }
  if (state == RunState::Failed && error_.empty()) {
    // A failed run always names its reason; a missing one is the view's
    // own fault, said as such rather than an empty FAILED header.
    error_ =
        "internal error: the run failed but its stderr holds no 'dommel: error:' line (l "
        "shows the engine log)";
  }
  failure_open_ = state == RunState::Failed;
}

void TuiModel::pan_network(int dx, int dy) {
  // A tenth of the visible part per key press.
  constexpr double kPanFraction = 0.1;
  const double step = kPanFraction / network_view_.zoom;
  network_view_.cx = std::clamp(network_view_.cx + (step * dx), 0.0, 1.0);
  network_view_.cy = std::clamp(network_view_.cy + (step * dy), 0.0, 1.0);
}

void TuiModel::zoom_network(double factor) {
  network_view_.zoom = std::clamp(network_view_.zoom * factor, 1.0, kMaxNetworkZoom);
}

void TuiModel::slide_network_time(double delta_s, double t_end_s) {
  const double from = network_view_.t_s.value_or(t_end_s);
  network_view_.t_s = std::clamp(from + delta_s, 0.0, t_end_s);
}

void TuiModel::toggle_overlay(Overlay o) {
  overlay_ = overlay_ == o ? Overlay::None : o;
  filter_.clear();
  filtering_ = false;
  list_cursor_ = 0;
  if (overlay_ == Overlay::Cases) {
    picker_cursor_ = selected_case_;
  }
  if (overlay_ == Overlay::Log && log_.size() > 0) {
    list_cursor_ = log_.size() - 1;  // the newest line, where a failure's reason is
  }
}

void TuiModel::set_preset(int preset) {
  if (preset < 1 || preset > kPresets) {
    throw std::out_of_range("TuiModel::set_preset: presets are 1 to 5");
  }
  preset_ = preset;
  chosen_.clear();
}

void TuiModel::push_log(std::string line) {
  log_.push(std::move(line));
}

void TuiModel::toggle_chosen(const std::string& column) {
  const auto it = std::ranges::find(chosen_, column);
  if (it != chosen_.end()) {
    chosen_.erase(it);
  } else {
    chosen_.push_back(column);
  }
}

void TuiModel::move_signal_cursor(int delta, std::size_t count) {
  if (count == 0) {
    signal_cursor_ = 0;
    return;
  }
  const long long moved = std::clamp<long long>(static_cast<long long>(signal_cursor_) + delta, 0,
                                                static_cast<long long>(count) - 1);
  signal_cursor_ = static_cast<std::size_t>(moved);
}

void TuiModel::move_list_cursor(int delta, std::size_t count) {
  if (count == 0) {
    list_cursor_ = 0;
    return;
  }
  const long long moved = std::clamp<long long>(static_cast<long long>(list_cursor_) + delta, 0,
                                                static_cast<long long>(count) - 1);
  list_cursor_ = static_cast<std::size_t>(moved);
}

bool is_runnable_case(const std::filesystem::path& path) {
  std::error_code ec;
  if (!std::filesystem::is_regular_file(path, ec) ||
      std::filesystem::file_size(path, ec) > kCaseFileCapBytes) {
    return false;
  }
  try {
    const toml::table doc = toml::parse_file(path.string());
    return doc["simulation"].is_table();
  } catch (const toml::parse_error&) {
    return false;
  }
}

std::vector<std::filesystem::path> list_cases(const std::filesystem::path& root, bool& truncated) {
  truncated = false;
  std::vector<std::filesystem::path> found;
  std::error_code ec;
  if (!std::filesystem::is_directory(root, ec)) {
    return found;
  }
  for (std::filesystem::recursive_directory_iterator it(root, ec), end; !ec && it != end;
       it.increment(ec)) {
    if (!it->is_regular_file(ec) || it->path().extension() != ".toml" ||
        !is_runnable_case(it->path())) {
      continue;
    }
    if (found.size() == kMaxCases) {
      truncated = true;
      break;
    }
    found.push_back(it->path());
  }
  std::ranges::sort(found);
  return found;
}

CaseFacts read_case_facts(const std::filesystem::path& path) {
  CaseFacts out;
  std::error_code ec;
  if (!std::filesystem::is_regular_file(path, ec) ||
      std::filesystem::file_size(path, ec) > kCaseFileCapBytes) {
    return out;
  }
  try {
    const toml::table doc = toml::parse_file(path.string());
    out.events = array_size(doc, "event");
    out.specifications = array_size(doc, "specification");
    out.perturbations = array_size(doc, "perturbation");
    if (const toml::array* probes = doc["output"]["probes"].as_array()) {
      out.probes = probes->size();
    }
    out.t_end_s = doc["simulation"]["t_end"].value<double>();
  } catch (const toml::parse_error&) {
    return CaseFacts{};
  }
  return out;
}

std::filesystem::path run_output_dir(const std::filesystem::path& out,
                                     const std::filesystem::path& case_path) {
  return out / case_path.stem();
}

}  // namespace dommel::ui
