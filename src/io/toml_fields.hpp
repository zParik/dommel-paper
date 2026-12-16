#pragma once

// Shared helpers of the TOML readers (toml_netlist.cpp, grid_case_toml.cpp):
// "<file>:<line>: <reason>" errors and a strict key reader. Internal.

#include "dommel/errors.hpp"

#include "util/enum_names.hpp"
#include <toml++/toml.hpp>

#include <climits>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_set>
#include <utility>
#include <vector>

namespace dommel::io::detail {

/// "<file>:<line>" of `src`, the place every reader error names: the file
/// toml++ recorded, else `source_name`.
inline std::string source_origin(const toml::source_region& src, std::string_view source_name) {
  const std::string file = src.path ? *src.path : std::string(source_name);
  return file + ":" + std::to_string(src.begin.line);
}

inline std::string format_error(const toml::source_region& src, std::string_view source_name,
                                std::string_view reason) {
  return source_origin(src, source_name) + ": " + std::string(reason);
}

/// A letter or digit of ASCII, '_' or '-' (not std::isalnum: the locale
/// must not change what a case file accepts): the characters of a record
/// name that becomes part of a file name or a probe spec.
inline bool name_char(char c) {
  return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_' ||
         c == '-';
}

[[noreturn]] inline void fail(const toml::node& n, std::string_view source_name,
                              std::string_view reason) {
  throw NetlistError(format_error(n.source(), source_name, reason));
}

[[noreturn]] inline void fail(const toml::key& k, std::string_view source_name,
                              std::string_view reason) {
  throw NetlistError(format_error(k.source(), source_name, reason));
}

using util::choice_list;
using util::choice_name;
using util::Choices;
using util::find_choice;

/// Reads keys off a TOML table, tracking which ones were consumed so that
/// finish() can reject anything left over as an unknown key: a typo in a
/// case file (e.g. "resistance" for "r") must not pass silently. Numbers
/// accept both TOML integers and floats (dt = 20 and dt = 20.0 are both a
/// double); every other type is matched exactly, so e.g. an integer is never
/// silently accepted where a boolean is expected.
class Fields {
 public:
  Fields(const toml::table& t, std::string_view source_name, std::string context)
      : t_(&t), source_name_(source_name), context_(std::move(context)) {}

  void set_context(std::string context) {
    context_ = std::move(context);
  }

  [[nodiscard]] double number(std::string_view key) {
    return require<double>(key, "a number");
  }
  [[nodiscard]] double number(std::string_view key, double def) {
    return optional<double>(key, "a number").value_or(def);
  }
  [[nodiscard]] std::optional<double> number_opt(std::string_view key) {
    return optional<double>(key, "a number");
  }
  [[nodiscard]] int integer(std::string_view key) {
    return static_cast<int>(require<std::int64_t>(key, "an integer"));
  }
  /// A TOML integer without narrowing (integer() casts to int): counts and
  /// anything that may exceed 2^31 - 1.
  [[nodiscard]] std::int64_t integer64(std::string_view key) {
    return require<std::int64_t>(key, "an integer");
  }
  /// A nonnegative TOML integer as uint64 (a count); error "<context>: 'key' must be >= 0".
  [[nodiscard]] std::uint64_t count(std::string_view key) {
    const std::int64_t value = integer64(key);
    if (value < 0) {
      fail(*t_->get(key), source_name_, context_ + ": '" + std::string(key) + "' must be >= 0");
    }
    return static_cast<std::uint64_t>(value);
  }
  /// A TOML integer that must fit an int; error "<context>: 'key' does not fit an int".
  [[nodiscard]] int int32(std::string_view key) {
    const std::int64_t value = integer64(key);
    if (value < INT_MIN || value > INT_MAX) {
      fail(*t_->get(key), source_name_,
           context_ + ": '" + std::string(key) + "' does not fit an int");
    }
    return static_cast<int>(value);
  }
  [[nodiscard]] bool boolean(std::string_view key) {
    return require<bool>(key, "a boolean");
  }
  [[nodiscard]] bool boolean(std::string_view key, bool def) {
    return optional<bool>(key, "a boolean").value_or(def);
  }
  [[nodiscard]] std::string string(std::string_view key) {
    return require<std::string>(key, "a string");
  }
  /// String key `key` as one of `choices`; error "<context>: 'key' must be one of \"a\", \"b\", got
  /// \"c\"".
  template <class E, std::size_t N>
  [[nodiscard]] E choice(std::string_view key, const Choices<E, N>& choices) {
    const std::string value = string(key);
    if (const auto e = find_choice(choices, value)) {
      return *e;
    }
    fail(*t_->get(key), source_name_,
         context_ + ": '" + std::string(key) + "' must be one of " + choice_list(choices) +
             ", got \"" + value + "\"");
  }
  [[nodiscard]] std::string string(std::string_view key, std::string def) {
    return optional<std::string>(key, "a string").value_or(std::move(def));
  }

  [[nodiscard]] const toml::table* table_opt(std::string_view key) {
    used_.emplace(key);
    const auto* n = t_->get(key);
    if (n == nullptr) {
      return nullptr;
    }
    const auto* tt = n->as_table();
    if (tt == nullptr) {
      fail(*n, source_name_, context_ + ": '" + std::string(key) + "' must be a table");
    }
    return tt;
  }
  [[nodiscard]] const toml::table& table(std::string_view key) {
    const auto* tt = table_opt(key);
    if (tt == nullptr) {
      missing(key);
    }
    return *tt;
  }

  [[nodiscard]] const toml::array* array_opt(std::string_view key) {
    used_.emplace(key);
    const auto* n = t_->get(key);
    if (n == nullptr) {
      return nullptr;
    }
    const auto* a = n->as_array();
    if (a == nullptr) {
      fail(*n, source_name_, context_ + ": '" + std::string(key) + "' must be an array");
    }
    return a;
  }
  [[nodiscard]] const toml::array& array(std::string_view key) {
    const auto* a = array_opt(key);
    if (a == nullptr) {
      missing(key);
    }
    return *a;
  }

  /// Array of strings, any length (e.g. `[output].probes`).
  [[nodiscard]] std::vector<std::string> string_array(std::string_view key) {
    return string_array_unchecked(array(key), key);
  }

  /// Array of exactly `count` strings: the element `nodes` field.
  [[nodiscard]] std::vector<std::string> node_list(std::string_view key, std::size_t count) {
    const auto& a = array(key);
    if (a.size() != count) {
      fail(a, source_name_,
           context_ + ": '" + std::string(key) + "' must have " + std::to_string(count) +
               " entries, got " + std::to_string(a.size()));
    }
    return string_array_unchecked(a, key);
  }

  /// Array of numbers, required (e.g. a coupled inductor's `l` matrix).
  [[nodiscard]] std::vector<double> number_array(std::string_view key) {
    return number_array_unchecked(array(key), key);
  }
  /// Array of numbers, or `def` if `key` is absent.
  [[nodiscard]] std::vector<double> number_array(std::string_view key, std::vector<double> def) {
    const auto* a = array_opt(key);
    if (a == nullptr) {
      return def;
    }
    return number_array_unchecked(*a, key);
  }

  /// Errors on any key of the wrapped table not consumed by an accessor
  /// above.
  void finish() const {
    for (auto&& [key, value] : *t_) {
      (void)value;
      if (!used_.contains(std::string(key.str()))) {
        fail(key, source_name_, context_ + ": unknown key '" + std::string(key.str()) + "'");
      }
    }
  }

 private:
  template <class T>
  [[nodiscard]] static std::optional<T> raw(const toml::node& n) {
    if constexpr (std::is_same_v<T, double>) {
      return n.value<double>();  // integers are accepted too (dt = 20 == 20.0)
    } else {
      return n.value_exact<T>();  // no cross-type coercion (e.g. int -> bool)
    }
  }

  [[nodiscard]] std::vector<std::string> string_array_unchecked(const toml::array& a,
                                                                std::string_view key) {
    std::vector<std::string> out;
    out.reserve(a.size());
    for (auto&& item : a) {
      const auto v = item.value_exact<std::string>();
      if (!v) {
        fail(item, source_name_, context_ + ": '" + std::string(key) + "' entries must be strings");
      }
      out.push_back(*v);
    }
    return out;
  }

  [[nodiscard]] std::vector<double> number_array_unchecked(const toml::array& a,
                                                           std::string_view key) {
    std::vector<double> out;
    out.reserve(a.size());
    for (auto&& item : a) {
      const auto v = item.value<double>();
      if (!v) {
        fail(item, source_name_, context_ + ": '" + std::string(key) + "' entries must be numbers");
      }
      out.push_back(*v);
    }
    return out;
  }

  template <class T>
  [[nodiscard]] std::optional<T> optional(std::string_view key, std::string_view type_name) {
    used_.emplace(key);
    const auto* n = t_->get(key);
    if (n == nullptr) {
      return std::nullopt;
    }
    auto v = raw<T>(*n);
    if (!v) {
      fail(*n, source_name_,
           context_ + ": '" + std::string(key) + "' must be " + std::string(type_name));
    }
    return v;
  }
  template <class T>
  [[nodiscard]] T require(std::string_view key, std::string_view type_name) {
    auto v = optional<T>(key, type_name);
    if (!v) {
      missing(key);
    }
    return *v;
  }

  [[noreturn]] void missing(std::string_view key) const {
    fail(*t_, source_name_, context_ + ": missing key '" + std::string(key) + "'");
  }

  const toml::table* t_;
  std::string_view source_name_;
  std::string context_;
  std::unordered_set<std::string> used_;
};

}  // namespace dommel::io::detail
