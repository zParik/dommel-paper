#include "io/rt_system.hpp"

#include "dommel/errors.hpp"

#include "io/memory_limit.hpp"
#include "util/text.hpp"

#include <algorithm>
#include <charconv>
#include <string>
#include <system_error>

#if defined(__linux__)
#include <fcntl.h>
#include <pthread.h>
#include <sys/resource.h>
#include <unistd.h>

#include <array>
#include <cerrno>
#endif

namespace dommel::io {

namespace {

[[maybe_unused]] constexpr std::uint64_t kBytesPerKiB = 1024;

[[noreturn]] void throw_status_error(std::string_view file, std::string_view key,
                                     std::string_view why) {
  throw Error(std::string(file) + ": '" + std::string(key) + "' " + std::string(why));
}

/// The text after "key:" on the line that starts with it.
std::string_view status_value(std::string_view text, std::string_view key, std::string_view file) {
  std::size_t line = 0;
  while (line < text.size()) {  // one line per pass; bounded by the text's length
    const std::size_t end = std::min(text.find('\n', line), text.size());
    const std::string_view l = text.substr(line, end - line);
    if (l.starts_with(key) && l.substr(key.size()).starts_with(':')) {
      return l.substr(key.size() + 1);
    }
    line = end + 1;
  }
  throw_status_error(file, key, "is missing");
}

}  // namespace

std::uint64_t status_field_kib(std::string_view status_text, std::string_view key,
                               std::string_view file) {
  std::string_view v = status_value(status_text, key, file);
  v.remove_prefix(std::min(v.find_first_not_of(" \t"), v.size()));
  std::uint64_t kib = 0;
  const auto [end, ec] = std::from_chars(v.data(), v.data() + v.size(), kib);
  const std::string_view unit = v.substr(static_cast<std::size_t>(end - v.data()));
  if (ec != std::errc{} || end == v.data() || unit != " kB") {
    throw_status_error(file, key, "is not a size in kB: '" + std::string(v) + "'");
  }
  return kib;
}

#if defined(__linux__)
namespace {

[[noreturn]] void throw_read_error(const std::filesystem::path& path, int err) {
  throw Error("realtime: cannot read " + path.string() + ": " +
              std::system_category().message(err));
}

/// Closes a file descriptor on every exit path.
struct FileDescriptor {
  explicit FileDescriptor(int fd_in) : fd(fd_in) {}
  FileDescriptor(const FileDescriptor&) = delete;
  FileDescriptor& operator=(const FileDescriptor&) = delete;
  FileDescriptor(FileDescriptor&&) = delete;
  FileDescriptor& operator=(FileDescriptor&&) = delete;
  ~FileDescriptor() {
    close(fd);
  }
  int fd;
};

}  // namespace

std::string read_text_file(const std::filesystem::path& path) {
  // open(2) is declared variadic (the mode argument); the call passes none.
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg)
  const FileDescriptor file(open(path.c_str(), O_RDONLY | O_CLOEXEC));
  if (file.fd < 0) {
    throw_read_error(path, errno);
  }
  std::string text;
  std::array<char, 256> chunk{};
  while (true) {  // ends at end of file, on an error, or past kMaxTextFileBytes
    const ssize_t n = read(file.fd, chunk.data(), chunk.size());
    if (n == 0) {
      return text;
    }
    if (n < 0) {
      if (errno == EINTR) {
        continue;
      }
      throw_read_error(path, errno);
    }
    text.append(chunk.data(), static_cast<std::size_t>(n));
    if (text.size() > kMaxTextFileBytes) {
      throw Error("realtime: cannot read " + path.string() + ": more than " +
                  std::to_string(kMaxTextFileBytes) + " bytes, not a kernel parameter file");
    }
  }
}
#endif

#if defined(__linux__)
std::string effective_cpuset(const std::filesystem::path& root, std::string_view path) {
  const auto dirs = cgroup_dirs(root, path);
  if (!dirs) {
    return std::string(kUnknownCpuset);
  }
  for (const std::filesystem::path& dir : *dirs) {  // bounded by the path's depth
    const std::filesystem::path file = dir / "cpuset.cpus.effective";
    std::error_code ec;
    if (std::filesystem::exists(file, ec)) {
      return std::string(util::trim(read_text_file(file)));
    }
  }
  return std::string(kUnknownCpuset);
}
#endif

std::string process_effective_cpuset() {
#if defined(__linux__)
  try {
    const std::optional<std::string> path = cgroup_v2_path(read_text_file("/proc/self/cgroup"));
    return path ? effective_cpuset("/sys/fs/cgroup", *path) : std::string(kUnknownCpuset);
  } catch (const Error& e) {
    return std::string(kUnknownCpuset) + " (" + e.what() + ")";
  }
#else
  return std::string(kUnknownCpuset);
#endif
}

rt::RtThrottleFacts read_rt_throttle_facts() {
#if defined(__linux__)
  return {.runtime_us = read_text_file("/proc/sys/kernel/sched_rt_runtime_us"),
          .period_us = read_text_file("/proc/sys/kernel/sched_rt_period_us"),
          .isolated = read_text_file("/sys/devices/system/cpu/isolated")};
#else
  return {.runtime_us = "unavailable", .period_us = "unavailable", .isolated = "unavailable"};
#endif
}

std::uint64_t memlock_limit_bytes() {
#if defined(__linux__)
  rlimit rl{};
  if (getrlimit(RLIMIT_MEMLOCK, &rl) != 0) {
    throw Error("realtime: getrlimit(RLIMIT_MEMLOCK) failed: " +
                std::system_category().message(errno));
  }
  return rl.rlim_cur == RLIM_INFINITY ? kNoMemlockLimit : static_cast<std::uint64_t>(rl.rlim_cur);
#else
  return kNoMemlockLimit;
#endif
}

std::uint64_t vm_size_bytes() {
#if defined(__linux__)
  return status_field_kib(read_text_file("/proc/self/status"), "VmSize") * kBytesPerKiB;
#else
  return 0;
#endif
}

std::uint64_t default_thread_stack_bytes() {
#if defined(__linux__)
  pthread_attr_t attr{};
  if (const int e = pthread_getattr_default_np(&attr); e != 0) {
    throw Error("realtime: pthread_getattr_default_np failed: " +
                std::system_category().message(e));
  }
  std::size_t stack_bytes = 0;
  std::size_t guard_bytes = 0;
  const int e_stack = pthread_attr_getstacksize(&attr, &stack_bytes);
  const int e_guard = pthread_attr_getguardsize(&attr, &guard_bytes);
  pthread_attr_destroy(&attr);
  if (e_stack != 0 || e_guard != 0) {
    throw Error("realtime: the default thread stack size cannot be read: " +
                std::system_category().message(e_stack != 0 ? e_stack : e_guard));
  }
  return static_cast<std::uint64_t>(stack_bytes) + guard_bytes;
#else
  return 0;
#endif
}

std::uint64_t locked_kib() {
#if defined(__linux__)
  return status_field_kib(read_text_file("/proc/self/status"), "VmLck");
#else
  return 0;
#endif
}

}  // namespace dommel::io
