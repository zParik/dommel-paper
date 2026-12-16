#pragma once

// One [[perturbation]] table of a grid case (cyber::Params),
// read by the grid case reader
// (grid_case_toml.cpp). Internal.

#include "dommel/cyber/params.hpp"

#include <toml++/toml.hpp>

#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::io::detail {

/// The record of the [[perturbation]] table `t` with its origin, the
/// table's "<file>:<line>". Strict: the keys name, class, device, t0,
/// duration (every class), signal (every class but parameter), parameter
/// (parameter only), magnitude (every class but delay), tau (delay only),
/// source_start and source_length (replay only), each required where its
/// class takes it and refused where it does not; a name of letters, digits,
/// '_' or '-'; then cyber::validate for every value's domain. NetlistError
/// "<file>:<line>: <reason>" at the key, or at the table for a domain.
[[nodiscard]] cyber::Params read_perturbation(const toml::table& t, std::string_view source_name);

/// Why `name` cannot name a perturbation (it names CSV columns), or nothing.
[[nodiscard]] std::optional<std::string> name_refusal(std::string_view name);

}  // namespace dommel::io::detail

namespace dommel::io {

/// The records of an attack scenario file: a TOML file of
/// `[[perturbation]]` tables and nothing else, each read and checked as a
/// case's own (detail::read_perturbation, cyber::validate), names unique.
/// `NetlistError` naming the file and line otherwise.
[[nodiscard]] std::vector<cyber::Params> read_attack_file(const std::filesystem::path& path);

/// `records` as the `[[perturbation]]` tables read_attack_file reads back
/// to the same records: every number written in its shortest round-trip
/// form, every optional key present only when set.
[[nodiscard]] std::string attacks_toml(std::span<const cyber::Params> records);

}  // namespace dommel::io
