#include "ui/attacks.hpp"

#include "dommel/errors.hpp"

#include "cyber/injector.hpp"
#include "io/perturbation_toml.hpp"
#include "ui/live_plots.hpp"

#include <algorithm>
#include <charconv>
#include <format>
#include <fstream>
#include <stdexcept>
#include <system_error>
#include <utility>

namespace dommel::ui {

namespace {

constexpr std::array<std::string_view, kAttackFields> kLabels = {
    "name",      "class",   "device",   "signal",           "t0 [s]",           "duration [s]",
    "magnitude", "tau [s]", "rise [s]", "source_start [s]", "source_length [s]"};

std::string& at(AttackForm& f, AttackField k) {
  return f.text.at(static_cast<std::size_t>(k));
}
const std::string& at(const AttackForm& f, AttackField k) {
  return f.text.at(static_cast<std::size_t>(k));
}

std::string number_text(double v) {
  return std::format("{}", v);
}

// The whole of `text` as a double; nothing when it is not one.
std::optional<double> parse_number(std::string_view text) {
  double v = 0.0;
  const char* end = text.data() + text.size();
  const auto [ptr, ec] = std::from_chars(text.data(), end, v);
  if (ec != std::errc() || ptr != end || text.empty()) {
    return std::nullopt;
  }
  return v;
}

bool read_number(const AttackForm& f, AttackField k, double& out, std::string& error) {
  const std::optional<double> v = parse_number(at(f, k));
  if (!v) {
    error = std::format("{}: '{}' is not a number", field_label(k), at(f, k));
    return false;
  }
  out = *v;
  return true;
}

bool read_optional(const AttackForm& f, AttackField k, std::optional<double>& out,
                   std::string& error) {
  if (at(f, k).empty()) {
    out.reset();
    return true;
  }
  double v = 0.0;
  if (!read_number(f, k, v, error)) {
    return false;
  }
  out = v;
  return true;
}

bool read_identity(const AttackForm& f, cyber::Params& p, std::string& error) {
  p.name = at(f, AttackField::Name);
  if (const std::optional<std::string> why = io::detail::name_refusal(p.name)) {
    error = *why;
    return false;
  }
  p.device = at(f, AttackField::Device);
  const std::optional<cyber::Class> cls = cyber::class_named(at(f, AttackField::Class));
  if (!cls) {
    error = std::format("class: '{}' is not a class", at(f, AttackField::Class));
    return false;
  }
  p.cls = *cls;
  if (p.cls == cyber::Class::Parameter) {
    p.parameter = at(f, AttackField::Signal);
    return true;
  }
  p.signal = cyber::signal_named(at(f, AttackField::Signal));
  if (!p.signal) {
    error = std::format("signal: '{}' is not a signal", at(f, AttackField::Signal));
    return false;
  }
  return true;
}

bool read_numbers(const AttackForm& f, cyber::Params& p, std::string& error) {
  if (!read_number(f, AttackField::T0, p.t0_s, error) ||
      !read_number(f, AttackField::Duration, p.duration_s, error)) {
    return false;
  }
  if (!at(f, AttackField::Magnitude).empty() &&
      !read_number(f, AttackField::Magnitude, p.magnitude, error)) {
    return false;
  }
  std::optional<double> start;
  std::optional<double> length;
  if (!read_optional(f, AttackField::Tau, p.tau_s, error) ||
      !read_optional(f, AttackField::Rise, p.rise_s, error) ||
      !read_optional(f, AttackField::SourceStart, start, error) ||
      !read_optional(f, AttackField::SourceLength, length, error)) {
    return false;
  }
  if (start.has_value() != length.has_value()) {
    error = "source_start and source_length go together";
    return false;
  }
  if (start) {
    p.source = cyber::ReplaySource{.start_s = *start, .length_s = *length};
  }
  return true;
}

}  // namespace

std::string_view field_label(AttackField f) {
  return kLabels.at(static_cast<std::size_t>(f));
}

AttackForm form_of(const cyber::Params& p) {
  AttackForm f;
  at(f, AttackField::Name) = p.name;
  at(f, AttackField::Class) = std::string(cyber::to_string(p.cls));
  at(f, AttackField::Device) = p.device;
  at(f, AttackField::Signal) =
      p.signal ? std::string(cyber::to_string(*p.signal)) : p.parameter.value_or("");
  at(f, AttackField::T0) = number_text(p.t0_s);
  at(f, AttackField::Duration) = number_text(p.duration_s);
  at(f, AttackField::Magnitude) = number_text(p.magnitude);
  at(f, AttackField::Tau) = p.tau_s ? number_text(*p.tau_s) : "";
  at(f, AttackField::Rise) = p.rise_s ? number_text(*p.rise_s) : "";
  at(f, AttackField::SourceStart) = p.source ? number_text(p.source->start_s) : "";
  at(f, AttackField::SourceLength) = p.source ? number_text(p.source->length_s) : "";
  return f;
}

std::optional<cyber::Params> record_of(const AttackForm& form, std::string& error) {
  error.clear();
  cyber::Params p;
  p.origin = "terminal view";
  if (!read_identity(form, p, error) || !read_numbers(form, p, error)) {
    return std::nullopt;
  }
  try {
    cyber::validate(p);
  } catch (const NetlistError& e) {
    error = e.what();
    return std::nullopt;
  }
  return p;
}

void AttackList::set_case_records(std::span<const cyber::Params> records) {
  entries_.clear();
  for (const cyber::Params& p : records) {
    entries_.push_back({.record = p, .on = true, .from_case = true});
  }
}

void AttackList::toggle(std::size_t i) {
  entries_.at(i).on = !entries_.at(i).on;
}

void AttackList::remove(std::size_t i) {
  if (entries_.at(i).from_case || entries_.at(i).replaces) {
    entries_.at(i).on = false;
    return;
  }
  entries_.erase(entries_.begin() + static_cast<std::ptrdiff_t>(i));
}

void AttackList::put(cyber::Params p, std::optional<std::size_t> where) {
  std::vector<cyber::Params> others;
  for (std::size_t i = 0; i < entries_.size(); ++i) {
    if (!where || i != *where) {
      others.push_back(entries_[i].record);
    }
  }
  cyber::check_name_unused(others, p);
  if (where) {
    AttackEntry& e = entries_.at(*where);
    // An edited case record runs in place of the case's own: the case's
    // record is turned off by its name and the edit is added.
    if (e.from_case) {
      e.replaces = e.record.name;
    }
    e.record = std::move(p);
    e.from_case = false;
  } else {
    entries_.push_back({.record = std::move(p), .on = true, .from_case = false});
  }
}

void AttackList::load(const std::filesystem::path& path) {
  std::vector<cyber::Params> loaded = io::read_attack_file(path);
  AttackList trial = *this;
  for (cyber::Params& p : loaded) {
    trial.put(std::move(p), std::nullopt);
  }
  *this = std::move(trial);
}

void AttackList::save(const std::filesystem::path& path) const {
  // The case's own records stay in the case file: a saved scenario adds to
  // the case, as --attacks does, so loading it back never repeats a name.
  const std::vector<cyber::Params> on = added_on();
  if (path.has_parent_path()) {
    std::filesystem::create_directories(path.parent_path());
  }
  std::ofstream out(path, std::ios::binary);
  out << io::attacks_toml(on);
  if (!out) {
    throw Error("cannot write " + path.string());
  }
}

std::vector<cyber::Params> AttackList::added_on() const {
  std::vector<cyber::Params> out;
  for (const AttackEntry& e : entries_) {
    if (e.on && !e.from_case) {
      out.push_back(e.record);
    }
  }
  return out;
}

std::vector<std::string> AttackList::case_off() const {
  std::vector<std::string> out;
  for (const AttackEntry& e : entries_) {
    if (!e.on && e.from_case) {
      out.push_back(e.record.name);
    }
    if (e.replaces) {
      out.push_back(*e.replaces);
    }
  }
  return out;
}

bool AttackList::changes_the_case() const {
  return !added_on().empty() || !case_off().empty();
}

std::string attack_label(const cyber::Params& p) {
  return std::format("{}, {} to {}", cyber::describe(p), time_text(p.t0_s),
                     time_text(p.t0_s + p.duration_s));
}

std::vector<std::string> attack_rows(const AttackList& list) {
  std::vector<std::string> out;
  for (const AttackEntry& e : list.entries()) {
    out.push_back(std::format("[{}] {:<16} {}{}", e.on ? 'x' : ' ', e.record.name,
                              attack_label(e.record),
                              e.from_case  ? "  (case)"
                              : e.replaces ? "  (case, edited)"
                                           : ""));
  }
  return out;
}

}  // namespace dommel::ui
