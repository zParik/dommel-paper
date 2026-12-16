#include "dommel/cli.hpp"

#include "ui/batch_job.hpp"
#include "ui/diagram_cmd.hpp"
#include "ui/plot_cmd.hpp"
#include "ui/report_cmd.hpp"
#include "ui/tui.hpp"

#include <iostream>
#include <span>
#include <string_view>
#include <vector>

int main(int argc, char** argv) {
  std::vector<std::string_view> args(argv, argv + argc);
  // The full-screen view and the batch runner sit above the CLI library (they drive
  // cli::run_observed and `dommel run` children), so they are routed here and not in the
  // table of cli::run.
  constexpr std::string_view kTui = "tui";
  if (args.size() >= 2 && args[1] == kTui) {
    return dommel::ui::tui_command(std::span<const std::string_view>(args).subspan(2), std::cerr);
  }
  constexpr std::string_view kBatch = "batch";
  if (args.size() >= 2 && args[1] == kBatch) {
    return dommel::ui::batch_command(std::span<const std::string_view>(args).subspan(2), std::cout,
                                     std::cerr);
  }
  constexpr std::string_view kPlot = "plot";
  if (args.size() >= 2 && args[1] == kPlot) {
    return dommel::ui::plot_command(std::span<const std::string_view>(args).subspan(2), std::cout,
                                    std::cerr);
  }
  constexpr std::string_view kReport = "report";
  if (args.size() >= 2 && args[1] == kReport) {
    return dommel::ui::report_command(std::span<const std::string_view>(args).subspan(2), std::cout,
                                      std::cerr);
  }
  constexpr std::string_view kDiagram = "diagram";
  if (args.size() >= 2 && args[1] == kDiagram) {
    return dommel::ui::diagram_command(std::span<const std::string_view>(args).subspan(2),
                                       std::cout, std::cerr);
  }
  return dommel::cli::run(args, std::cout, std::cerr);
}
