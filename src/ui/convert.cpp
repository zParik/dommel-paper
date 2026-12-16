#include "ui/convert.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <format>
#include <fstream>
#include <stdexcept>
#include <system_error>

#if defined(__unix__) || defined(__APPLE__)
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

extern char** environ;  // NOLINT(readability-redundant-declaration): POSIX, for posix_spawn.
#define DOMMEL_CONVERT_POSIX 1
#endif

namespace dommel::ui {

namespace {

// rsvg-convert renders SVG 1.1 with librsvg; inkscape is the fallback the
// brief names. Checked in this order.
constexpr std::array<std::string_view, 2> kConverters = {"rsvg-convert", "inkscape"};
// PNG at 2x the SVG's px size, so a 1200 px figure prints sharp at 150 dpi
// on a 16 cm column (2400 px / 16 cm = 381 dpi before scaling).
constexpr std::string_view kPngZoom = "2";

#ifdef DOMMEL_CONVERT_POSIX
constexpr char kPathSeparator = ':';
#else
constexpr char kPathSeparator = ';';
#endif

void write_text(const std::filesystem::path& path, std::string_view text) {
  std::ofstream f(path, std::ios::binary);
  f.write(text.data(), static_cast<std::streamsize>(text.size()));
  if (!f) {
    throw std::runtime_error(std::format("failed writing {}", path.string()));
  }
}

// Removes the temporary SVG however write_figure leaves.
struct TempFile {
  std::filesystem::path path;
  TempFile(const TempFile&) = delete;
  TempFile& operator=(const TempFile&) = delete;
  TempFile(TempFile&&) = delete;
  TempFile& operator=(TempFile&&) = delete;
  explicit TempFile(std::filesystem::path p) : path(std::move(p)) {}
  ~TempFile() {
    std::error_code ec;
    std::filesystem::remove(path, ec);
  }
};

#ifdef DOMMEL_CONVERT_POSIX
int run_program(const std::vector<std::string>& args) {
  std::vector<char*> argv;
  argv.reserve(args.size() + 1);
  for (const std::string& a : args) {
    argv.push_back(const_cast<char*>(a.c_str()));  // NOLINT(cppcoreguidelines-pro-type-const-cast)
  }
  argv.push_back(nullptr);
  pid_t pid = 0;
  const int rc = ::posix_spawn(&pid, argv.front(), nullptr, nullptr, argv.data(), environ);
  if (rc != 0) {
    throw std::runtime_error(
        std::format("could not start {}: {}", args.front(), std::generic_category().message(rc)));
  }
  int status = 0;
  while (::waitpid(pid, &status, 0) < 0) {
    if (errno != EINTR) {
      throw std::runtime_error(std::format("waiting for {} failed", args.front()));
    }
  }
  return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}
#else
int run_program(const std::vector<std::string>& args) {
  throw std::runtime_error(std::format(
      "PDF and PNG output starts {} and needs a POSIX system; write .svg instead", args.front()));
}
#endif

}  // namespace

std::optional<FigureFormat> figure_format(const std::filesystem::path& out) {
  std::string ext = out.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (ext == ".svg") {
    return FigureFormat::Svg;
  }
  if (ext == ".pdf") {
    return FigureFormat::Pdf;
  }
  if (ext == ".png") {
    return FigureFormat::Png;
  }
  return std::nullopt;
}

std::optional<std::filesystem::path> find_converter(std::string_view path_env) {
  for (const std::string_view name : kConverters) {
    std::string_view rest = path_env;
    while (!rest.empty()) {
      const std::size_t sep = rest.find(kPathSeparator);
      const std::string_view dir = rest.substr(0, sep);
      rest = sep == std::string_view::npos ? std::string_view{} : rest.substr(sep + 1);
      if (dir.empty()) {
        continue;
      }
      const std::filesystem::path candidate = std::filesystem::path(dir) / name;
      std::error_code ec;
      if (std::filesystem::is_regular_file(candidate, ec)) {
        return candidate;
      }
    }
  }
  return std::nullopt;
}

std::vector<std::string> converter_args(const std::filesystem::path& converter, FigureFormat format,
                                        const std::filesystem::path& svg,
                                        const std::filesystem::path& out) {
  const bool pdf = format == FigureFormat::Pdf;
  if (converter.filename() == "inkscape") {
    return {converter.string(), svg.string(), std::string("--export-type=") + (pdf ? "pdf" : "png"),
            "--export-filename=" + out.string()};
  }
  std::vector<std::string> a = {converter.string(), "--format", pdf ? "pdf" : "png"};
  if (!pdf) {
    a.insert(a.end(), {"--zoom", std::string(kPngZoom)});
  }
  a.insert(a.end(), {"--output", out.string(), svg.string()});
  return a;
}

void write_figure(std::string_view svg_text, const std::filesystem::path& out, FigureFormat format,
                  std::string& note) {
  note.clear();
  if (format == FigureFormat::Svg) {
    write_text(out, svg_text);
    return;
  }
  const char* path_env = std::getenv("PATH");  // NOLINT(concurrency-mt-unsafe): read once, CLI
  const std::optional<std::filesystem::path> conv =
      find_converter(path_env == nullptr ? "" : path_env);
  if (!conv) {
    throw std::runtime_error(std::format(
        "{} needs rsvg-convert or inkscape on PATH to turn the SVG into {}; neither was found "
        "(write .svg, or install librsvg's rsvg-convert)",
        out.string(), format == FigureFormat::Pdf ? "PDF" : "PNG"));
  }
  const TempFile tmp(out.string() + ".tmp.svg");
  write_text(tmp.path, svg_text);
  const int status = run_program(converter_args(*conv, format, tmp.path, out));
  if (status != 0) {
    throw std::runtime_error(std::format("{} failed with exit status {} writing {}", conv->string(),
                                         status, out.string()));
  }
  note = "converted with " + conv->string();
}

}  // namespace dommel::ui
