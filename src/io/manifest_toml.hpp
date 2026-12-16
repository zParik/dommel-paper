#pragma once

// What the TOML manifests share (io/rt_results.cpp's run manifest and
// io/search_results.cpp's search manifest): counters as TOML integers,
// 64-bit hashes as "0x" and 16 hex digits, the [system] and [build] tables
// of collect_system_facts and build_facts, the file's parse. Internal.

#include <toml++/toml.hpp>

#include <cstdint>
#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <string_view>

namespace dommel::io::detail {

/// A counter as a TOML integer; Error above the int64 range TOML holds.
[[nodiscard]] std::int64_t toml_int(std::uint64_t value, std::string_view key);

/// A table of string facts, one key each.
[[nodiscard]] toml::table string_table(const std::map<std::string, std::string>& facts);

/// The file parsed under the TOML cap (io::detail::kTomlFile); NetlistError
/// "<file>:<line>: <reason>" for a malformed file.
[[nodiscard]] toml::table parse_manifest_file(const std::filesystem::path& path);

/// A hash as the manifests write it: "0x" and 16 lowercase hex digits.
[[nodiscard]] std::optional<std::uint64_t> parse_hash(std::string_view text);

/// [system] and [build] read back: string values, exactly the keys of
/// collect_system_facts and build_facts (NetlistError naming the key and
/// the file otherwise), so a result row never loses its provenance.
[[nodiscard]] std::map<std::string, std::string> read_system_table(const toml::table& t,
                                                                   const std::string& file);
[[nodiscard]] std::map<std::string, std::string> read_build_table(const toml::table& t,
                                                                  const std::string& file);

}  // namespace dommel::io::detail
