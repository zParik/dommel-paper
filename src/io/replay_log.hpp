#pragma once

// The replay log of a run with external controllers
// and the transport that replays it. Little-endian throughout:
//
//   "DOMMELRL"                       8 bytes
//   u32 version (1), u32 externals n, u64 case config hash (io::config_hash
//   of GridCase::source_files), f64 dt_s (the bits of Simulator::dt()),
//   u32 backend (1 eigen, 2 klu), u32 cda (0 off, 1 on with the CDA pair,
//   2 on with the four-stage event step), f64 t_end_s, u64
//   record_every: the run options a replay must share
//   per external: u32 name length, the name's bytes, u32 import count,
//   u64 controller config hash (0: not reported; rt::reported_config_hash)
//   records: u64 solve, u32 external index, u32 flags (bit 0 kReplayHeld),
//   f64 x that external's import count
//   end record: u64 2^64 - 1, u32 2^32 - 1, u32 0, u64 checksum: FNV-1a 64
//   (io::fnv1a64) over the records' bytes, continued over the header's
//
// A record is written for every import applied, received or held, in
// lockstep and paced runs. Only a run that completes writes the end record,
// so a log without one (a failed run, a crash) is refused.

#include "dommel/emt/event_step.hpp"

#include "io/rt_results.hpp"
#include "io/rt_transport.hpp"
#include "rt/frame.hpp"
#include "rt/replay_record.hpp"
#include "rt/spsc_ring.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <thread>
#include <vector>

namespace dommel::io {

struct ReplayHeader {
  std::uint64_t config_hash = 0;
  double dt_s = 0.0;
  /// The run options a replay must share to give the recorded bytes: the
  /// solver that ran (Simulator::backend_name: "eigen" or "klu"), CDA and
  /// its event step, the end time [s] and the waveform stride. A log
  /// written before the event step was an option holds code 1, the CDA
  /// pair that every such run took.
  std::string backend;
  bool cda = true;
  emt::EventStep event_step = emt::EventStep::FourStage;
  double t_end_s = 0.0;
  std::uint64_t record_every = 1;
  /// Per external, in the external store's order.
  std::vector<std::string> names;
  std::vector<std::uint32_t> import_counts;
  std::vector<std::uint64_t> controller_hashes;
};

/// Writes a log from a ring of records on its own thread: the solve thread
/// only pushes (rt::SpscRing never allocates, blocks or makes a system
/// call), every file operation happens here.
class ReplayWriter {
 public:
  /// The stream buffer [B]: about 40,000 records of one value between
  /// writes. A paced session counts it in its locked-memory plan.
  static constexpr std::size_t kBufferBytes = std::size_t{1} << 20U;

  /// Opens `path` (binary, a 1 MiB buffer), writes the header and starts
  /// the thread. Error "replay log: cannot write <path>" when the file
  /// cannot be opened or written, and for a header whose vectors differ in
  /// length, an import count above rt::kMaxSignals or a dt_s that is not
  /// finite and positive.
  ReplayWriter(std::filesystem::path path, ReplayHeader header,
               rt::SpscRing<rt::ReplayRecord>& ring);
  /// abandon() unless stop() or abandon() ran.
  ~ReplayWriter();
  ReplayWriter(const ReplayWriter&) = delete;
  ReplayWriter& operator=(const ReplayWriter&) = delete;
  ReplayWriter(ReplayWriter&&) = delete;
  ReplayWriter& operator=(ReplayWriter&&) = delete;

  /// External `e`'s controller hash, which stop() writes into the header
  /// (known only after the run for a shared-memory controller). Before
  /// stop(); allocation-free; Error for no external `e`.
  void set_controller_hash(std::size_t e, std::uint64_t hash);
  /// The run completed: drains the ring, writes the end record, rewrites
  /// the header, flushes and joins. Idempotent.
  void stop() noexcept;
  /// The run failed: drains the ring and flushes without the end record,
  /// so the log is refused. Idempotent.
  void abandon() noexcept;
  /// Set after a write failed or a record did not fit the header; the
  /// thread then keeps draining, so a full ring never stops the run. May
  /// be polled at any time; error() (the first failure) only after stop()
  /// or abandon().
  [[nodiscard]] bool failed() const noexcept {
    return failed_.load(std::memory_order_acquire);
  }
  /// The flag failed() reads, for a reader on another thread (the solve
  /// thread checks it at every record it pushes).
  [[nodiscard]] const std::atomic<bool>& failed_flag() const noexcept {
    return failed_;
  }
  [[nodiscard]] const std::string& error() const noexcept {
    return error_;
  }

 private:
  void main() noexcept;
  void drain();
  void write_record(const rt::ReplayRecord& r);
  void write_header();
  [[nodiscard]] std::uint64_t checksum() const;
  void finish(bool complete) noexcept;
  void fail(const std::string& why) noexcept;

  std::filesystem::path path_;
  ReplayHeader header_;
  std::string header_bytes_;                 // as written; the hashes patched in place
  std::vector<std::size_t> hash_at_;         // where each controller hash sits in it
  std::uint64_t records_hash_ = kFnvOffset;  // FNV-1a state over the records written
  rt::SpscRing<rt::ReplayRecord>* ring_;
  std::vector<char> buffer_;  // the stream's buffer; outlives out_
  std::ofstream out_;
  std::atomic<bool> stop_{false};
  std::atomic<bool> complete_{false};
  std::atomic<bool> failed_{false};
  std::string error_;
  std::thread thread_;  // last: starts after every other member exists
};

/// The largest log read_replay_log reads [B]: it holds the whole log in
/// memory, a record taking sizeof(rt::ReplayRecord) = 152 B against 24 B
/// and up on disk, so 256 MiB of log is at most about 3.4 GiB in memory
/// (replay_log_memory_bytes, derived). A gate-length run (1e8 solves)
/// records about 3 GB; replaying one needs a streaming reader, not built.
inline constexpr std::uint64_t kMaxReplayLogBytes = std::uint64_t{256} << 20U;

/// The fewest bytes a record takes on disk: u64 solve, u32 external, u32
/// flags and one f64 value.
inline constexpr std::uint64_t kMinReplayRecordBytes = 8 + 4 + 4 + 8;

/// At most what read_replay_log holds for a log of `file_bytes` (at most
/// kMaxReplayLogBytes; a larger log is refused before it is read) [B],
/// derived: the file's text, and at most file_bytes / kMinReplayRecordBytes
/// records of sizeof(rt::ReplayRecord) in vectors whose capacity may be
/// twice their size while they grow.
[[nodiscard]] constexpr std::uint64_t replay_log_memory_bytes(std::uint64_t file_bytes) noexcept {
  constexpr std::uint64_t kGrowth = 2;
  const std::uint64_t bytes = file_bytes < kMaxReplayLogBytes ? file_bytes : kMaxReplayLogBytes;
  return bytes + (kGrowth * sizeof(rt::ReplayRecord) * (bytes / kMinReplayRecordBytes));
}

struct ReplayLog {
  ReplayHeader header;
  /// The records of each external in solve order: by_external[e][j - 1] is
  /// solve j's.
  std::vector<std::vector<rt::ReplayRecord>> by_external;
};

/// Reads a whole log. NetlistError "<path>: <reason>": "cannot read" it,
/// "is <n> bytes, above io::kMaxReplayLogBytes" (checked before reading),
/// "not a Dommel replay log" (magic or version), "truncated header",
/// "truncated record at byte <n>", "record for external <i> of <n>",
/// "unknown flags 0x<f> at byte <n>", "external '<name>': solve <j>
/// follows <k>" (each external's solves are 1, 2, ...), "no end record:
/// the run that wrote it failed or was cut short", and "data after the
/// end record".
[[nodiscard]] ReplayLog read_replay_log(const std::filesystem::path& path);

/// Plays one external's logged imports back as its controller would have:
/// the reply to request j carries the values of solve j + 1's record. Used
/// by a lockstep session in place of the external's own transport (no
/// hello, no socket); send() and receive() run on the I/O thread.
class ReplayTransport final : public FrameTransport {
 public:
  /// `records` in solve order from solve 1; `request_count` the values of
  /// each request (the rule and the exports).
  ReplayTransport(std::vector<rt::ReplayRecord> records, std::uint32_t request_count);

  /// Takes a request and queues its reply, or takes an end-of-run frame.
  /// Error for a frame that is not a request of request_count values, a
  /// request sent before the previous reply was received, and a request
  /// after the last solve's.
  [[nodiscard]] bool send(std::span<const std::byte> frame) override;
  /// The queued reply, if any.
  [[nodiscard]] std::size_t receive(std::span<std::byte> buffer) override;

 private:
  std::vector<rt::ReplayRecord> records_;
  std::uint32_t request_count_;
  std::optional<rt::Sample> pending_;
};

}  // namespace dommel::io
