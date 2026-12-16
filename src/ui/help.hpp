#pragma once

#include "ui/style.hpp"

#include <iosfwd>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace dommel::ui {

/// One command of the CLI as the help shows it.
struct CommandInfo {
  std::string_view name;
  std::string_view group;
  std::string_view summary;
  bool more = false;  ///< Listed only by `dommel help --all`.
};

/// Every command `dommel` answers, including those the UI layer adds
/// (`show`, `tui`), in display order.
[[nodiscard]] const std::vector<CommandInfo>& command_table();

/// The block of `usage` that belongs to `command`: from its first line (two
/// spaces, then the name) to the line before the next such line or the end
/// of the "Commands:" section. Empty when `usage` has no such block. The
/// text is the one `dommel` prints in plain mode, so the two never drift.
[[nodiscard]] std::string usage_block(std::string_view usage, std::string_view command);

/// The command whose name is nearest to `word` by edit distance, when that
/// distance is at most 2.
[[nodiscard]] std::optional<std::string_view> suggest_command(std::string_view word);

/// `dommel help`: the grouped index of the commands a planner or engineer uses.
/// `all` adds the controller-in-the-loop and research commands below a
/// "More commands" line; the footer names `dommel help --all` otherwise.
void print_help_index(std::ostream& out, const Painter& paint, bool all);

/// `dommel help <command>`: the command's usage block with its options
/// marked. Returns false when the command is unknown.
bool print_help_command(std::ostream& out, const Painter& paint, std::string_view usage,
                        std::string_view command);

}  // namespace dommel::ui
