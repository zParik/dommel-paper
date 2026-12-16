#pragma once

// Whole-file reads with a stated cap per kind of file: a reader that holds a file
// in memory refuses one above its cap, naming the size and the cap, before
// it reads it, and checks the stream's state after. Every cap below is a
// named constant with its derivation: the largest legitimate file of the
// kind measured in this repository and in the reference tools' trees, and the
// margin. A replay log's cap is
// io::kMaxReplayLogBytes (src/io/replay_log.hpp). Internal.

#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>

namespace dommel::io::detail {

/// A kind of file read whole: what the errors call it, its cap [B] and the
/// cap's name.
struct FileKind {
  std::string_view what;
  std::uint64_t cap_bytes;
  std::string_view cap_name;
};

inline constexpr std::uint64_t kMiB = std::uint64_t{1} << 20U;

/// MATPOWER .m and PSS/E .raw networks. Largest measured: 244,705 B
/// (WECC240.raw);
/// case118.m is 33,696 B. 64 MiB is 274 times the largest.
inline constexpr FileKind kNetworkFile{
    .what = "network file", .cap_bytes = 64 * kMiB, .cap_name = "io::detail::kNetworkFile"};

/// The files a config hash covers: the case TOML, its network and dynamics
/// files and the controllers' files. The network file is the largest kind
/// among them,
/// so the cap is the network file's.
/// The running dommel binary, hashed into run manifests: a Debug build
/// measured 177 MB, a Release build 8.8 MB; 512 MiB is a guard,
/// not a size.
inline constexpr FileKind kDommelBinary{
    .what = "dommel binary", .cap_bytes = 512 * kMiB, .cap_name = "io::detail::kDommelBinary"};

inline constexpr FileKind kConfigFile{.what = "config hash",
                                      .cap_bytes = kNetworkFile.cap_bytes,
                                      .cap_name = "io::detail::kConfigFile"};

/// The CSVs `dommel compare` reads. Largest legitimate input measured:
/// 586,728,734 B, Dommel's own every-step run of the 2x2-tiled 39-bus fault
/// (which the CLI reproduces); the largest reference is 10,217,611 B
/// (the ParaEMT reference CSV of the tiled 39-bus fault). ParaEMT's raw
/// outputs (up to 1,128,923,064 B) are reduced by a script before comparison
/// and never compared directly. 2 GiB is 3.66 times the largest and holds a
/// 3x3 tiling of the same run (9/4 of it, 1.32 GB, derived). compare holds
/// the text and then its parsed values (8 B per value against about 20 B of
/// text) for both files.
inline constexpr FileKind kCompareCsv{
    .what = "CSV", .cap_bytes = 2048 * kMiB, .cap_name = "io::detail::kCompareCsv"};

/// The signal maps of `dommel compare`. Largest measured: 16,927 B.
/// 16 MiB is about
/// 990 times that.
inline constexpr FileKind kCompareMap{
    .what = "signal map", .cap_bytes = 16 * kMiB, .cap_name = "io::detail::kCompareMap"};

/// A controller's delay histograms (io::write_delays), derived: at most one
/// row per 1 ns bin of two histograms (2 x 2^20 rows), each at most 40 B
/// ("round_trip," 11, ns 7 digits, ',', count 20 digits, newline), plus a
/// few summary rows: 80 MiB and change. 96 MiB is 1.2 times that; the
/// largest measured file is 106,345 B (a 39-bus udp lockstep test run).
inline constexpr FileKind kDelayHistograms{
    .what = "delay histograms", .cap_bytes = 96 * kMiB, .cap_name = "io::detail::kDelayHistograms"};

/// TOML inputs: case files (plain and grid), dynamics files and run
/// manifests. Largest measured: 35,157 B;
/// 16 MiB is about 477 times that.
inline constexpr FileKind kTomlFile{
    .what = "TOML file", .cap_bytes = 16 * kMiB, .cap_name = "io::detail::kTomlFile"};

/// The whole of `path`. NetlistError "<what>: cannot read <path>" when it
/// cannot be opened or is a directory; "<what>: <path> is <n> bytes, above
/// <cap_name> = <cap> (the reader holds the whole file in memory)" when its
/// size is above the cap, checked before reading and again while reading (a
/// file that grows, or reports no size, stops at the cap); "<what>: reading
/// <path> failed" when the stream reports an error.
[[nodiscard]] std::string read_capped(const std::filesystem::path& path, const FileKind& kind);

}  // namespace dommel::io::detail
