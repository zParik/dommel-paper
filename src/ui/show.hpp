#pragma once

#include "ui/style.hpp"

#include <iosfwd>
#include <span>
#include <string_view>

namespace dommel::ui {

/// `dommel show <out.csv> [--filter <glob>] [--kind v|i|other] [--plot <name>[,<name>...]]
/// [--width <cols>]`: lists the signals of a result CSV, one line each with
/// minimum, maximum, final value and (in pretty mode) a sparkline, and draws
/// the `--plot` signals as a braille chart. With `Depth::None` it prints a
/// tab-separated table and refuses `--plot`.
///
/// Returns 0, or 2 after a usage error or an unreadable or malformed file
/// (message on `err`).
[[nodiscard]] int show_command(std::span<const std::string_view> args, std::ostream& out,
                               std::ostream& err, const Painter& paint);

}  // namespace dommel::ui
