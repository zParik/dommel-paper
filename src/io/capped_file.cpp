#include "io/capped_file.hpp"

#include "dommel/errors.hpp"

#include <array>
#include <cstddef>
#include <format>
#include <fstream>
#include <ios>
#include <system_error>

namespace dommel::io::detail {

namespace {

[[noreturn]] void throw_too_big(const std::filesystem::path& path, const FileKind& kind,
                                std::uint64_t bytes) {
  throw NetlistError(
      std::format("{}: {} is {} bytes, above {} = {} (the reader holds the whole file in memory)",
                  kind.what, path.string(), bytes, kind.cap_name, kind.cap_bytes));
}

}  // namespace

std::string read_capped(const std::filesystem::path& path, const FileKind& kind) {
  std::error_code ec;
  if (std::filesystem::is_directory(path, ec)) {
    throw NetlistError(std::string(kind.what) + ": cannot read " + path.string() +
                       ": it is a directory");
  }
  const std::uintmax_t size = std::filesystem::file_size(path, ec);
  if (!ec && size > kind.cap_bytes) {
    throw_too_big(path, kind, size);
  }
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    throw NetlistError(std::string(kind.what) + ": cannot read " + path.string());
  }
  std::string text;
  if (!ec) {
    text.reserve(size);
  }
  constexpr std::size_t kChunkBytes = std::size_t{64} * 1024;
  std::array<char, kChunkBytes> chunk{};
  // One chunk per pass; bounded by the cap, checked after every chunk.
  while (in.read(chunk.data(), chunk.size()) || in.gcount() > 0) {
    text.append(chunk.data(), static_cast<std::size_t>(in.gcount()));
    if (text.size() > kind.cap_bytes) {
      throw_too_big(path, kind, text.size());
    }
  }
  if (in.bad()) {
    throw NetlistError(std::string(kind.what) + ": reading " + path.string() + " failed");
  }
  return text;
}

}  // namespace dommel::io::detail
