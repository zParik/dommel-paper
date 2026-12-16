#pragma once

// The domain checks of a record's numbers, shared by the Netlist's element
// checks (src/io/netlist.cpp) and the record checks both fidelities run
// (src/devices/genrou_checks.hpp), so each message exists once.

#include "dommel/errors.hpp"

#include <cmath>
#include <complex>
#include <string>
#include <string_view>

namespace dommel::util {

/// Both parts of `z` finite.
[[nodiscard]] inline bool finite(const std::complex<double>& z) noexcept {
  return std::isfinite(z.real()) && std::isfinite(z.imag());
}

/// `value` finite and > 0 (false for NaN).
[[nodiscard]] inline bool is_positive_finite(double value) noexcept {
  return std::isfinite(value) && value > 0.0;
}

/// `value` finite and >= 0 (false for NaN).
[[nodiscard]] inline bool is_nonnegative_finite(double value) noexcept {
  return std::isfinite(value) && value >= 0.0;
}

/// `NetlistError` "<owner>: <what> must be finite and positive" otherwise.
inline void check_positive_finite(double value, const std::string& owner, std::string_view what) {
  if (!is_positive_finite(value)) {
    throw NetlistError(owner + ": " + std::string(what) + " must be finite and positive");
  }
}

/// `NetlistError` "<owner>: <what> must be finite and nonnegative" otherwise.
inline void check_nonnegative_finite(double value, const std::string& owner,
                                     std::string_view what) {
  if (!is_nonnegative_finite(value)) {
    throw NetlistError(owner + ": " + std::string(what) + " must be finite and nonnegative");
  }
}

}  // namespace dommel::util
