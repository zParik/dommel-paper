#pragma once

// The text forms the writers of the result files share (rt_results.cpp, case_inventory.cpp,
// rt/report.cpp): a double that round-trips, a 64-bit hash, a list of strings and a list of numbers
// as toml++ values. Internal.

#include <toml++/toml.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <format>
#include <optional>
#include <span>
#include <string>

namespace dommel::io::detail {

/// `v` with 17 significant digits: the text a double round-trips through.
[[nodiscard]] inline std::string number_text(double v) {
  return std::format("{:.17g}", v);
}

/// number_text(*v), or the empty text when `v` is absent.
[[nodiscard]] inline std::string optional_text(const std::optional<double>& v) {
  return v ? number_text(*v) : std::string{};
}

/// `v` as "0x" and 16 lowercase hex digits (a seed, a config hash).
[[nodiscard]] inline std::string hex64(std::uint64_t v) {
  return std::format("0x{:016x}", v);
}

/// `v` as a TOML array of strings.
[[nodiscard]] inline toml::array string_array(std::span<const std::string> v) {
  toml::array a;
  for (const std::string& s : v) {
    a.push_back(s);
  }
  return a;
}

/// A list of numbers as an inline table keyed by position ("0" to "n - 1"),
/// not a TOML array. toml++ v3.4.0's formatter estimates an array's printed
/// width with static_cast<size_t>(log10(|v|)) for each float in it
/// (toml_formatter.inl, toml_formatter_count_inline_columns, called from
/// print(const array&) only), undefined behaviour for |v| < 0.1, an
/// infinity or a nan, all of which these lists hold (cube points, length
/// scales, -inf start likelihoods). UBSan stopped the sanitizers job on it:
/// "toml_formatter.inl:94:41: runtime error: -2.9232 is outside the range of
/// representable values of type 'unsigned long'". An inline table's values
/// are printed without that estimate.
[[nodiscard]] inline toml::table numbers(std::span<const double> v) {
  toml::table t;
  for (std::size_t i = 0; i < v.size(); ++i) {
    t.insert(std::to_string(i), v[i]);
  }
  t.is_inline(true);
  return t;
}

/// numbers() of the first `n` entries of `a`, a fixed-capacity array holding
/// `n` of them.
template <std::size_t N>
[[nodiscard]] toml::table numbers(const std::array<double, N>& a, std::size_t n) {
  return numbers(std::span<const double>(a.data(), n));
}

}  // namespace dommel::io::detail
