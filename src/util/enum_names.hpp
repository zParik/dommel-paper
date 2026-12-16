#pragma once

// The spelling of enumerations: the table of accepted spellings of an
// enumerated key (TOML, CLI), its lookups in both directions, and the one
// error a switch over every enumerator raises for a value outside the
// enumeration.

#include "dommel/errors.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

namespace dommel::util {

/// The accepted spellings of an enumerated string key and their values.
template <class E, std::size_t N>
using Choices = std::array<std::pair<std::string_view, E>, N>;

/// The value spelled `name`, or nothing.
template <class E, std::size_t N>
[[nodiscard]] std::optional<E> find_choice(const Choices<E, N>& choices, std::string_view name) {
  for (const auto& [spelling, e] : choices) {
    if (name == spelling) {
      return e;
    }
  }
  return std::nullopt;
}

/// The spelling of `e`; Error for a value outside the enumeration.
template <class E, std::size_t N>
[[nodiscard]] std::string_view choice_name(const Choices<E, N>& choices, E e) {
  for (const auto& [spelling, value] : choices) {
    if (value == e) {
      return spelling;
    }
  }
  throw Error("enumerator " + std::to_string(static_cast<int>(e)) + " has no spelling");
}

/// `"a", "b", "c"`, for an error message.
template <class E, std::size_t N>
[[nodiscard]] std::string choice_list(const Choices<E, N>& choices) {
  std::string list;
  for (const auto& choice : choices) {
    list += list.empty() ? "\"" : ", \"";
    list += std::string(choice.first) + "\"";
  }
  return list;
}

/// Error "<module>: <what> outside the enumeration": the end of a switch
/// that names every enumerator, reached only by a value cast from an integer.
[[noreturn]] inline void unreachable_enum(std::string_view module, std::string_view what) {
  throw Error(std::string(module) + ": " + std::string(what) + " outside the enumeration");
}

}  // namespace dommel::util
