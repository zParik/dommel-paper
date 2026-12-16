#include "io/perturbation_toml.hpp"

#include "dommel/cyber/params.hpp"

#include "cyber/injector.hpp"
#include "cyber/signals.hpp"
#include "io/capped_file.hpp"
#include "io/toml_fields.hpp"
#include <toml++/toml.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>

namespace dommel::io::detail {

std::optional<std::string> name_refusal(std::string_view name) {
  if (name.empty() || !std::ranges::all_of(name, name_char)) {
    return "perturbation: 'name' must be letters, digits, '_' or '-' (it names the probes "
           "inj(<name>) and inj_x(<name>) and their CSV columns), got \"" +
           std::string(name) + "\"";
  }
  return std::nullopt;
}

namespace {

/// Which of the class-dependent keys a class takes (Params' comment).
struct ClassKeys {
  bool signal = true;
  bool parameter = false;
  bool magnitude = true;
  bool tau = false;
  bool source = false;
  bool rise = false;  ///< optional: a trapezoid window
};

ClassKeys keys_of(cyber::Class c) {
  using cyber::Class;
  return {.signal = c != Class::Parameter,
          .parameter = c == Class::Parameter,
          .magnitude = c != Class::Delay,
          .tau = c == Class::Delay,
          .source = c == Class::Replay,
          .rise = cyber::takes_rise(c)};
}

/// The keys every class takes, then those of `k`, for an error message.
std::string key_list(const ClassKeys& k) {
  std::string list = "name, class, device";
  const std::array<std::pair<bool, std::string_view>, 7> optional = {{
      {k.signal, "signal"},
      {k.parameter, "parameter"},
      {true, "t0, duration"},
      {k.magnitude, "magnitude"},
      {k.tau, "tau"},
      {k.source, "source_start, source_length"},
      {k.rise, "rise (optional)"},
  }};
  for (const auto& [takes, key] : optional) {
    if (takes) {
      list += ", ";
      list += key;
    }
  }
  return list;
}

/// `"a", "b", ...` of the `count` values to_string spells, for an error.
template <class E>
std::string spellings(std::size_t count) {
  std::string list;
  for (std::size_t i = 0; i < count; ++i) {
    list += list.empty() ? "\"" : ", \"";
    list += std::string(cyber::to_string(static_cast<E>(i))) + "\"";
  }
  return list;
}

constexpr std::size_t kClasses = static_cast<std::size_t>(cyber::Class::Delay) + 1;
constexpr std::size_t kSignals = cyber::kSignalCount;

/// The name is part of the probe specs inj(<name>) and inj_x(<name>) and of
/// their CSV column headers, so it may hold no bracket, comma or quote.
void check_name(const toml::table& t, std::string_view source_name, const std::string& name) {
  if (const std::optional<std::string> why = name_refusal(name)) {
    fail(*t.get("name"), source_name, *why);
  }
}

cyber::Class read_class(Fields& f, const toml::table& t, std::string_view source_name,
                        const std::string& context) {
  const std::string value = f.string("class");
  if (const std::optional<cyber::Class> c = cyber::class_named(value)) {
    return *c;
  }
  fail(*t.get("class"), source_name,
       context + ": 'class' must be one of " + spellings<cyber::Class>(kClasses) + ", got \"" +
           value + "\"");
}

cyber::Signal read_signal(Fields& f, const toml::table& t, std::string_view source_name,
                          const std::string& context) {
  const std::string value = f.string("signal");
  if (const std::optional<cyber::Signal> s = cyber::signal_named(value)) {
    return *s;
  }
  fail(*t.get("signal"), source_name,
       context + ": 'signal' must be one of " + spellings<cyber::Signal>(kSignals) + ", got \"" +
           value + "\"");
}

/// A class-dependent key the class does not take is refused by name, not
/// as an unknown key: it is a key of another class.
void refuse_foreign_keys(const toml::table& t, std::string_view source_name, const cyber::Params& p,
                         const ClassKeys& k) {
  const std::array<std::pair<bool, std::string_view>, 7> keys = {{
      {k.signal, "signal"},
      {k.parameter, "parameter"},
      {k.magnitude, "magnitude"},
      {k.tau, "tau"},
      {k.source, "source_start"},
      {k.source, "source_length"},
      {k.rise, "rise"},
  }};
  for (const auto& [takes, key] : keys) {
    if (const toml::node* n = t.get(key); n != nullptr && !takes) {
      fail(*n, source_name,
           "perturbation '" + p.name + "': class " + std::string(cyber::to_string(p.cls)) +
               " takes no '" + std::string(key) + "' (its keys: " + key_list(k) + ")");
    }
  }
}

/// The keys `k` says the class takes, each required.
void read_class_keys(Fields& f, const toml::table& t, std::string_view source_name,
                     const std::string& context, const ClassKeys& k, cyber::Params& p) {
  if (k.signal) {
    p.signal = read_signal(f, t, source_name, context);
  }
  if (k.parameter) {
    p.parameter = f.string("parameter");
  }
  if (k.magnitude) {
    p.magnitude = f.number("magnitude");
  }
  if (k.tau) {
    p.tau_s = f.number("tau");
  }
  if (k.source) {
    p.source = cyber::ReplaySource{.start_s = f.number("source_start"),
                                   .length_s = f.number("source_length")};
  }
  if (k.rise) {
    p.rise_s = f.number_opt("rise");
  }
}

}  // namespace

cyber::Params read_perturbation(const toml::table& t, std::string_view source_name) {
  Fields f(t, source_name, "perturbation");
  cyber::Params p;
  p.origin = source_origin(t.source(), source_name);
  p.name = f.string("name");
  check_name(t, source_name, p.name);
  const std::string context = "perturbation '" + p.name + "'";
  f.set_context(context);
  p.cls = read_class(f, t, source_name, context);
  const ClassKeys k = keys_of(p.cls);
  refuse_foreign_keys(t, source_name, p, k);
  p.device = f.string("device");
  p.t0_s = f.number("t0");
  p.duration_s = f.number("duration");
  read_class_keys(f, t, source_name, context, k, p);
  f.finish();
  // The domains that need no grid or device,
  // stated once in the layer; the message begins with p.origin.
  cyber::validate(p);
  return p;
}

}  // namespace dommel::io::detail

namespace dommel::io {

namespace {

// A TOML basic string: quotes, backslashes and control characters escaped.
std::string toml_string(std::string_view text) {
  std::string out = "\"";
  for (const char c : text) {
    if (c == '"' || c == '\\') {
      out += '\\';
      out += c;
    } else if (static_cast<unsigned char>(c) < 0x20 || c == 0x7f) {
      out += std::format("\\u{:04X}", static_cast<unsigned char>(c));
    } else {
      out += c;
    }
  }
  return out + "\"";
}

// A TOML float that reads back to `v` exactly: std::format's shortest
// round-trip form, with ".0" added where that form reads as an integer.
std::string number(double v) {
  if (!std::isfinite(v)) {
    throw std::invalid_argument("attacks_toml: a record holds a non-finite number");
  }
  std::string s = std::format("{}", v);
  if (s.find_first_of(".e") == std::string::npos) {
    s += ".0";
  }
  return s;
}

}  // namespace

std::vector<cyber::Params> read_attack_file(const std::filesystem::path& path) {
  const std::string path_str = path.string();
  std::vector<cyber::Params> out;
  try {
    const toml::table doc = toml::parse(detail::read_capped(path, detail::kTomlFile), path_str);
    for (const auto& [key, node] : doc) {
      if (key.str() != "perturbation") {
        detail::fail(key, path_str,
                     "an attack file holds only [[perturbation]] tables, not '" +
                         std::string(key.str()) + "'");
      }
    }
    const toml::array* tables = doc["perturbation"].as_array();
    if (tables == nullptr) {
      throw NetlistError(path_str + ": an attack file needs [[perturbation]] tables");
    }
    for (const toml::node& n : *tables) {
      const toml::table* t = n.as_table();
      if (t == nullptr) {
        detail::fail(n, path_str, "perturbation must be a table");
      }
      cyber::Params p = detail::read_perturbation(*t, path_str);
      cyber::check_name_unused(out, p);
      out.push_back(std::move(p));
    }
  } catch (const toml::parse_error& e) {
    throw NetlistError(detail::format_error(e.source(), path_str, e.description()));
  }
  return out;
}

std::string attacks_toml(std::span<const cyber::Params> records) {
  std::string out;
  for (const cyber::Params& p : records) {
    if (const std::optional<std::string> why = detail::name_refusal(p.name)) {
      throw NetlistError(*why);
    }
    out += "[[perturbation]]\n";
    out += "name = " + toml_string(p.name) + "\n";
    out += "class = " + toml_string(cyber::to_string(p.cls)) + "\n";
    out += "device = " + toml_string(p.device) + "\n";
    if (p.signal) {
      out += "signal = " + toml_string(cyber::to_string(*p.signal)) + "\n";
    }
    if (p.parameter) {
      out += "parameter = " + toml_string(*p.parameter) + "\n";
    }
    out += "t0 = " + number(p.t0_s) + "\n";
    out += "duration = " + number(p.duration_s) + "\n";
    if (detail::keys_of(p.cls).magnitude) {
      out += "magnitude = " + number(p.magnitude) + "\n";
    }
    if (p.tau_s) {
      out += "tau = " + number(*p.tau_s) + "\n";
    }
    if (p.source) {
      out += "source_start = " + number(p.source->start_s) + "\n";
      out += "source_length = " + number(p.source->length_s) + "\n";
    }
    if (p.rise_s) {
      out += "rise = " + number(*p.rise_s) + "\n";
    }
    out += "\n";
  }
  return out;
}

}  // namespace dommel::io
