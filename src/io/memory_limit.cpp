#include "io/memory_limit.hpp"

#include "dommel/errors.hpp"

#include "io/rt_system.hpp"
#include "util/text.hpp"

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::io {

namespace {

constexpr std::uint64_t kBytesPerKiB = 1024;
constexpr std::string_view kMeminfo = "/proc/meminfo";
constexpr std::string_view kUnifiedPrefix = "0::";  // cgroups(7): the v2 line

}  // namespace

std::uint64_t meminfo_total_bytes(std::string_view meminfo_text) {
  return status_field_kib(meminfo_text, "MemTotal", kMeminfo) * kBytesPerKiB;
}

std::optional<std::string> cgroup_v2_path(std::string_view proc_cgroup_text) {
  std::size_t line = 0;
  while (line < proc_cgroup_text.size()) {  // one line per pass; bounded by the text's length
    const std::size_t end = std::min(proc_cgroup_text.find('\n', line), proc_cgroup_text.size());
    const std::string_view l = proc_cgroup_text.substr(line, end - line);
    if (l.starts_with(kUnifiedPrefix)) {
      return std::string(l.substr(kUnifiedPrefix.size()));
    }
    line = end + 1;
  }
  return std::nullopt;
}

std::optional<std::vector<std::filesystem::path>> cgroup_dirs(const std::filesystem::path& root,
                                                              std::string_view path) {
  const std::filesystem::path relative = std::filesystem::path(path).relative_path();
  if (std::ranges::any_of(relative, [](const auto& c) { return c == ".."; })) {
    return std::nullopt;
  }
  std::vector<std::filesystem::path> dirs{root};
  for (const std::filesystem::path& part : relative) {  // bounded by the path
    dirs.push_back(dirs.back() / part);
  }
  std::ranges::reverse(dirs);
  return dirs;
}

std::optional<std::uint64_t> parse_memory_max(std::string_view text,
                                              const std::filesystem::path& file) {
  const std::string_view v = util::trim_end(text);
  if (v == "max") {
    return std::nullopt;
  }
  const std::optional<std::uint64_t> bytes = util::parse_whole<std::uint64_t>(v);
  if (!bytes) {
    throw Error("memory: " + file.string() + ": expected \"max\" or a byte count, got '" +
                std::string(v) + "'");
  }
  return bytes;
}

#if defined(__linux__)
std::optional<MemoryLimit> cgroup_memory_limit(const std::filesystem::path& root,
                                               std::string_view path) {
  std::optional<MemoryLimit> lowest;
  // From the process's cgroup up to `root`: bounded by the path's depth.
  for (const std::filesystem::path& dir :
       cgroup_dirs(root, path).value_or(std::vector<std::filesystem::path>{root})) {
    const std::filesystem::path file = dir / "memory.max";
    std::error_code ec;
    if (!std::filesystem::exists(file, ec)) {
      continue;
    }
    const std::optional<std::uint64_t> bytes = parse_memory_max(read_text_file(file), file);
    if (bytes && (!lowest || *bytes < lowest->bytes)) {
      const std::filesystem::path cgroup =
          std::filesystem::path("/") / dir.lexically_relative(root);
      lowest = MemoryLimit{.bytes = *bytes,
                           .source = "memory.max of cgroup " +
                                     cgroup.lexically_normal().generic_string() + " (" +
                                     file.string() + ")"};
    }
  }
  return lowest;
}
#endif

std::optional<MemoryLimit> memory_limit() {
#if defined(__linux__)
  MemoryLimit limit{.bytes = meminfo_total_bytes(read_text_file(std::string(kMeminfo))),
                    .source = "MemTotal (/proc/meminfo)"};
  if (const auto path = cgroup_v2_path(read_text_file("/proc/self/cgroup"))) {
    if (auto cgroup = cgroup_memory_limit("/sys/fs/cgroup", *path);
        cgroup && cgroup->bytes < limit.bytes) {
      limit = std::move(*cgroup);
    }
  }
  return limit;
#else
  return std::nullopt;
#endif
}

rt::RunMemoryPlan check_run_memory(rt::RunMemoryPlan plan) {
  plan.resident_bytes = resident_bytes();
  if (const std::optional<MemoryLimit> limit = memory_limit()) {
    rt::check_run_memory(plan, limit->bytes, limit->source);
  }
  return plan;
}

std::uint64_t resident_bytes() {
#if defined(__linux__)
  return status_field_kib(read_text_file("/proc/self/status"), "VmRSS") * kBytesPerKiB;
#else
  return 0;
#endif
}

}  // namespace dommel::io
