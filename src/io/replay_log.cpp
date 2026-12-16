#include "io/replay_log.hpp"

#include "dommel/errors.hpp"

#include "io/capped_file.hpp"
#include "io/rt_results.hpp"
#include "util/finite_checks.hpp"
#include "util/little_endian.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <format>
#include <fstream>
#include <ios>
#include <limits>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace dommel::io {

namespace {

constexpr std::string_view kMagic = "DOMMELRL";
constexpr std::uint32_t kVersion = 1;
/// The end record: no solve has this index, no external this one.
constexpr std::uint64_t kEndSolve = std::numeric_limits<std::uint64_t>::max();
constexpr std::uint32_t kEndExternal = std::numeric_limits<std::uint32_t>::max();
/// Bytes of a record before its values: solve, external, flags.
constexpr std::size_t kRecordHeadBytes = 8 + 4 + 4;
constexpr std::size_t kMaxRecordBytes = kRecordHeadBytes + (8 * rt::kMaxSignals);
/// The end record: its marker fields, then the checksum.
constexpr std::size_t kEndRecordBytes = kRecordHeadBytes + 8;
/// How long the writer sleeps when the ring is empty. The ring is not on a
/// deadline: 65,536 slots (rt::Session) hold 3.3 s of one external at
/// 50 us, 3,000 times this period (derived).
constexpr auto kIdlePoll = std::chrono::milliseconds(1);
/// Bounds on what a header may claim, so a corrupt one cannot ask for an
/// absurd allocation: far above any case (an external's name is a TOML key).
constexpr std::uint32_t kMaxExternals = 4096;
constexpr std::uint32_t kMaxNameBytes = 4096;

std::string chars_of(std::span<const std::byte> bytes) {
  std::string out;
  out.reserve(bytes.size());
  for (const std::byte b : bytes) {
    out.push_back(static_cast<char>(std::to_integer<unsigned char>(b)));
  }
  return out;
}

/// The header's backend codes; nothing else ran.
constexpr std::array<std::string_view, 2> kBackends = {"eigen", "klu"};

/// 1 for eigen, 2 for klu, nothing for any other name.
std::optional<std::uint32_t> backend_code(std::string_view name) {
  const auto* it = std::ranges::find(kBackends, name);
  if (it == kBackends.end()) {
    return std::nullopt;
  }
  return static_cast<std::uint32_t>(it - kBackends.begin()) + 1;
}

/// Little-endian fields appended to a byte buffer.
class Bytes {
 public:
  void u32(std::uint32_t v) {
    std::array<std::byte, 4> b{};
    util::store_le32(b, v);
    append(b);
  }
  void u64(std::uint64_t v) {
    std::array<std::byte, 8> b{};
    util::store_le64(b, v);
    append(b);
  }
  void f64(double v) {
    u64(std::bit_cast<std::uint64_t>(v));
  }
  void text(std::string_view s) {
    append(std::as_bytes(std::span(s.data(), s.size())));
  }
  [[nodiscard]] const std::string& chars() const noexcept {
    return chars_;
  }

 private:
  void append(std::span<const std::byte> b) {
    chars_ += chars_of(b);
  }
  std::string chars_;
};

void check_header(const ReplayHeader& h) {
  if (h.names.size() != h.import_counts.size() || h.names.size() != h.controller_hashes.size()) {
    throw Error(std::format(
        "replay log: the header has {} names, {} import counts and {} controller hashes",
        h.names.size(), h.import_counts.size(), h.controller_hashes.size()));
  }
  for (std::size_t e = 0; e < h.names.size(); ++e) {
    if (h.import_counts[e] > rt::kMaxSignals) {
      throw Error(
          std::format("replay log: external '{}' imports {} values, more than a frame "
                      "carries ({})",
                      h.names[e], h.import_counts[e], rt::kMaxSignals));
    }
  }
  if (!util::is_positive_finite(h.dt_s)) {
    throw Error(std::format("replay log: dt_s must be finite and positive, got {}", h.dt_s));
  }
  if (!backend_code(h.backend)) {
    throw Error("replay log: backend '" + h.backend + "' is not one that ran (eigen or klu)");
  }
}

/// The header's bytes, and in `hash_at` where each external's controller
/// hash sits in them (patched in place when the run ends).
std::string header_bytes(const ReplayHeader& h, std::vector<std::size_t>& hash_at) {
  Bytes b;
  b.text(kMagic);
  b.u32(kVersion);
  b.u32(static_cast<std::uint32_t>(h.names.size()));
  b.u64(h.config_hash);
  b.f64(h.dt_s);
  b.u32(backend_code(h.backend).value_or(0));  // check_header refused any other
  b.u32(!h.cda ? 0 : (h.event_step == emt::EventStep::CdaPair ? 1 : 2));
  b.f64(h.t_end_s);
  b.u64(h.record_every);
  for (std::size_t e = 0; e < h.names.size(); ++e) {
    b.u32(static_cast<std::uint32_t>(h.names[e].size()));
    b.text(h.names[e]);
    b.u32(h.import_counts[e]);
    hash_at.push_back(b.chars().size());
    b.u64(h.controller_hashes[e]);
  }
  return b.chars();
}

}  // namespace

ReplayWriter::ReplayWriter(std::filesystem::path path, ReplayHeader header,
                           rt::SpscRing<rt::ReplayRecord>& ring)
    : path_(std::move(path)), header_(std::move(header)), ring_(&ring), buffer_(kBufferBytes) {
  check_header(header_);
  header_bytes_ = header_bytes(header_, hash_at_);
  // Before open(): libstdc++ and libc++ take a buffer only for an unopened file.
  out_.rdbuf()->pubsetbuf(buffer_.data(), static_cast<std::streamsize>(buffer_.size()));
  out_.open(path_, std::ios::binary | std::ios::trunc);
  write_header();
  if (!out_) {
    throw Error("replay log: cannot write " + path_.string());
  }
  thread_ = std::thread([this] { main(); });
}

ReplayWriter::~ReplayWriter() {
  abandon();
}

void ReplayWriter::set_controller_hash(std::size_t e, std::uint64_t hash) {
  if (e >= hash_at_.size()) {
    throw Error(std::format("replay log: no external {} (the header has {})", e, hash_at_.size()));
  }
  const std::span<std::byte> bytes =
      std::as_writable_bytes(std::span(header_bytes_.data(), header_bytes_.size()));
  util::store_le64(bytes.subspan(hash_at_.at(e)).first<8>(), hash);
}

void ReplayWriter::stop() noexcept {
  complete_.store(true, std::memory_order_release);
  abandon();
}

void ReplayWriter::abandon() noexcept {
  stop_.store(true, std::memory_order_release);
  if (thread_.joinable()) {
    thread_.join();
  }
}

void ReplayWriter::main() noexcept {
  while (true) {  // until stop() or abandon(); every pass empties the ring
    const bool stopping = stop_.load(std::memory_order_acquire);
    drain();
    if (stopping) {
      break;
    }
    std::this_thread::sleep_for(kIdlePoll);
  }
  finish(complete_.load(std::memory_order_acquire));
}

void ReplayWriter::drain() {
  rt::ReplayRecord r;
  while (ring_->try_pop(r)) {  // bounded by what the producer pushed
    try {
      write_record(r);
    } catch (const std::exception& e) {
      fail(e.what());
    }
  }
}

void ReplayWriter::write_record(const rt::ReplayRecord& r) {
  if (r.external >= header_.import_counts.size() ||
      r.count != header_.import_counts.at(r.external)) {
    throw Error(std::format(
        "replay log: record of solve {} for external {} carries {} values, expected {}", r.solve,
        r.external, r.count,
        r.external < header_.import_counts.size() ? header_.import_counts.at(r.external) : 0));
  }
  std::array<char, kMaxRecordBytes> buf{};
  const std::span<std::byte> bytes = std::as_writable_bytes(std::span(buf));
  util::store_le64(bytes.first<8>(), r.solve);
  util::store_le32(bytes.subspan(8).first<4>(), r.external);
  util::store_le32(bytes.subspan(12).first<4>(), r.flags);
  for (std::uint32_t i = 0; i < r.count; ++i) {
    util::store_le64(bytes.subspan(kRecordHeadBytes + (std::size_t{8} * i)).first<8>(),
                     std::bit_cast<std::uint64_t>(r.values.at(i)));
  }
  const std::size_t n = kRecordHeadBytes + (std::size_t{8} * r.count);
  records_hash_ = fnv1a64(bytes.first(n), records_hash_);
  out_.write(buf.data(), static_cast<std::streamsize>(n));
  if (!out_) {
    throw Error("replay log: cannot write " + path_.string());
  }
}

/// FNV-1a 64 over the records, then the final header
/// (an edited log is refused, not replayed to other bytes).
std::uint64_t ReplayWriter::checksum() const {
  return fnv1a64(std::as_bytes(std::span(header_bytes_.data(), header_bytes_.size())),
                 records_hash_);
}

void ReplayWriter::write_header() {
  out_.write(header_bytes_.data(), static_cast<std::streamsize>(header_bytes_.size()));
}

/// The end record and the final header (whose size does not change: only
/// the controller hashes may differ from the first one), then the flush.
/// Allocation-free, like the records.
void ReplayWriter::finish(bool complete) noexcept {
  try {
    if (complete && !failed()) {
      std::array<char, kEndRecordBytes> end{};
      const std::span<std::byte> bytes = std::as_writable_bytes(std::span(end));
      util::store_le64(bytes.first<8>(), kEndSolve);
      util::store_le32(bytes.subspan(8).first<4>(), kEndExternal);
      util::store_le32(bytes.subspan(12).first<4>(), 0);
      util::store_le64(bytes.subspan(kRecordHeadBytes).first<8>(), checksum());
      out_.write(end.data(), static_cast<std::streamsize>(end.size()));
      out_.seekp(0);
      write_header();
    }
    out_.flush();
    if (!out_) {
      throw Error("replay log: cannot write " + path_.string());
    }
  } catch (const std::exception& e) {
    fail(e.what());
  }
}

void ReplayWriter::fail(const std::string& why) noexcept {
  if (failed()) {
    return;  // the first failure is the one to report
  }
  error_ = why;
  failed_.store(true, std::memory_order_release);
}

namespace {

/// Reads little-endian fields from a log's bytes; every read past the end
/// is a NetlistError naming the file and what was cut.
class Cursor {
 public:
  Cursor(std::span<const std::byte> bytes, std::string file)
      : bytes_(bytes), file_(std::move(file)) {}

  [[nodiscard]] bool at_end() const noexcept {
    return at_ == bytes_.size();
  }
  [[nodiscard]] std::size_t offset() const noexcept {
    return at_;
  }
  /// Bytes [from, to) already read.
  [[nodiscard]] std::span<const std::byte> read(std::size_t from, std::size_t to) const {
    return bytes_.subspan(from, to - from);
  }
  [[nodiscard]] std::span<const std::byte> take(std::size_t n, std::string_view what) {
    if (bytes_.size() - at_ < n) {
      fail(std::string(what));
    }
    const std::span<const std::byte> out = bytes_.subspan(at_, n);
    at_ += n;
    return out;
  }
  [[nodiscard]] std::uint32_t u32(std::string_view what) {
    return util::load_le32(take(4, what).first<4>());
  }
  [[nodiscard]] std::uint64_t u64(std::string_view what) {
    return util::load_le64(take(8, what).first<8>());
  }
  [[noreturn]] void fail(const std::string& why) const {
    throw NetlistError(file_ + ": " + why);
  }

 private:
  std::span<const std::byte> bytes_;
  std::string file_;
  std::size_t at_ = 0;
};

constexpr detail::FileKind kReplayLogFile{
    .what = "replay log", .cap_bytes = kMaxReplayLogBytes, .cap_name = "io::kMaxReplayLogBytes"};

void read_run_options(Cursor& c, ReplayHeader& h) {
  constexpr std::string_view kCut = "truncated header";
  const std::uint32_t backend = c.u32(kCut);
  if (backend == 0 || backend > kBackends.size()) {
    c.fail(std::format("unknown backend code {}", backend));
  }
  h.backend = std::string(kBackends.at(backend - 1));
  const std::uint32_t cda = c.u32(kCut);
  if (cda > 2) {
    c.fail(std::format("cda code {} is none of 0, 1 and 2", cda));
  }
  h.cda = cda != 0;
  h.event_step = cda == 2 ? emt::EventStep::FourStage : emt::EventStep::CdaPair;
  h.t_end_s = std::bit_cast<double>(c.u64(kCut));
  h.record_every = c.u64(kCut);
}

ReplayHeader read_header(Cursor& c) {
  constexpr std::string_view kCut = "truncated header";
  const std::span<const std::byte> magic = c.take(kMagic.size(), "not a Dommel replay log");
  if (!std::ranges::equal(magic, std::as_bytes(std::span(kMagic.data(), kMagic.size())))) {
    c.fail("not a Dommel replay log");
  }
  if (const std::uint32_t version = c.u32(kCut); version != kVersion) {
    c.fail(std::format("not a Dommel replay log (version {}, expected {})", version, kVersion));
  }
  const std::uint32_t n = c.u32(kCut);
  if (n > kMaxExternals) {
    c.fail(std::format("the header claims {} externals", n));
  }
  ReplayHeader h;
  h.config_hash = c.u64(kCut);
  h.dt_s = std::bit_cast<double>(c.u64(kCut));
  read_run_options(c, h);
  for (std::uint32_t e = 0; e < n; ++e) {
    const std::uint32_t length = c.u32(kCut);
    if (length > kMaxNameBytes) {
      c.fail(std::format("external {} has a name of {} bytes", e, length));
    }
    const std::span<const std::byte> name = c.take(length, kCut);
    h.names.push_back(chars_of(name));
    h.import_counts.push_back(c.u32(kCut));
    h.controller_hashes.push_back(c.u64(kCut));
    if (h.import_counts.back() > rt::kMaxSignals) {
      c.fail(
          std::format("external '{}' imports {} values", h.names.back(), h.import_counts.back()));
    }
  }
  return h;
}

/// One record at the cursor; false for the end record.
bool read_record(Cursor& c, const ReplayLog& log, rt::ReplayRecord& r) {
  const std::size_t at = c.offset();
  const std::string cut = std::format("truncated record at byte {}", at);
  r.solve = c.u64(cut);
  r.external = c.u32(cut);
  r.flags = c.u32(cut);
  if (r.solve == kEndSolve && r.external == kEndExternal && r.flags == 0) {
    return false;
  }
  const std::size_t n = log.header.names.size();
  if (r.external >= n) {
    c.fail(std::format("record for external {} of {} at byte {}", r.external, n, at));
  }
  if ((r.flags & ~rt::kReplayHeld) != 0) {
    c.fail(std::format("unknown flags 0x{:x} at byte {}", r.flags, at));
  }
  r.count = log.header.import_counts.at(r.external);
  for (std::uint32_t i = 0; i < r.count; ++i) {
    r.values.at(i) = std::bit_cast<double>(c.u64(cut));
  }
  return true;
}

/// The end record's checksum (at the cursor) against the bytes: records
/// [records_at, end_at), then the header [0, records_at).
void check_sum(Cursor& c, std::size_t records_at, std::size_t end_at) {
  const std::uint64_t stored = c.u64(std::format("truncated record at byte {}", end_at));
  const std::uint64_t sum = fnv1a64(c.read(0, records_at), fnv1a64(c.read(records_at, end_at)));
  if (stored != sum) {
    c.fail(
        std::format("checksum 0x{:016x} is not the bytes' 0x{:016x}: the log was altered or "
                    "corrupted",
                    stored, sum));
  }
}

void append_in_order(Cursor& c, ReplayLog& log, const rt::ReplayRecord& r) {
  std::vector<rt::ReplayRecord>& mine = log.by_external.at(r.external);
  const std::uint64_t previous = mine.empty() ? 0 : mine.back().solve;
  if (r.solve != previous + 1) {
    c.fail(std::format("external '{}': solve {} follows {}", log.header.names.at(r.external),
                       r.solve, previous));
  }
  mine.push_back(r);
}

}  // namespace

ReplayLog read_replay_log(const std::filesystem::path& path) {
  const std::string text = detail::read_capped(path, kReplayLogFile);
  Cursor c(std::as_bytes(std::span(text.data(), text.size())), path.string());
  ReplayLog log;
  log.header = read_header(c);
  const std::size_t records_at = c.offset();
  log.by_external.resize(log.header.names.size());
  rt::ReplayRecord r;
  std::size_t end_at = 0;
  while (true) {  // one record per pass; bounded by the file's size
    if (c.at_end()) {
      c.fail("no end record: the run that wrote it failed or was cut short");
    }
    end_at = c.offset();
    if (!read_record(c, log, r)) {
      break;
    }
    append_in_order(c, log, r);
  }
  check_sum(c, records_at, end_at);
  if (!c.at_end()) {
    c.fail(std::format("data after the end record at byte {}", c.offset()));
  }
  return log;
}

ReplayTransport::ReplayTransport(std::vector<rt::ReplayRecord> records, std::uint32_t request_count)
    : records_(std::move(records)), request_count_(request_count) {}

bool ReplayTransport::send(std::span<const std::byte> frame) {
  const rt::Sample request = rt::decode(frame, request_count_);
  if (rt::is_control(request)) {
    return true;  // the end of the run: nothing to answer
  }
  if (pending_) {
    throw Error(std::format("replay: request {} sent before the reply to request {} was received",
                            request.seq, pending_->seq));
  }
  if (request.seq == records_.size()) {
    return true;  // the last solve's request: no solve applies its reply
  }
  if (request.seq > records_.size()) {
    throw Error(std::format("replay: request {} has no logged reply (the log ends at solve {})",
                            request.seq, records_.size()));
  }
  const rt::ReplayRecord& r = records_.at(request.seq);
  if (r.solve != request.seq + 1) {
    throw Error(std::format("replay: record {} is for solve {}, not {}", request.seq, r.solve,
                            request.seq + 1));
  }
  pending_ = rt::Sample{.seq = request.seq, .stamp_ns = 0, .count = r.count, .values = r.values};
  return true;
}

std::size_t ReplayTransport::receive(std::span<std::byte> buffer) {
  detail::check_receive_buffer(buffer.size());
  if (!pending_) {
    return 0;
  }
  const std::size_t n = rt::encode(*pending_, buffer);
  pending_.reset();
  return n;
}

}  // namespace dommel::io
