// Read input and storage.
#pragma once
#include "gz.h"
#include "util.h"

struct Batch {
  std::vector<char> name, seq, qual;       // concatenated records
  std::vector<uint32_t> noff{0}, soff{0};  // record boundaries
  size_t size() const { return soff.size() - 1; }
};

// Parses one FASTQ file on its own thread and hands out batches in file order.
class FastqStream {
 public:
  FastqStream(const std::string& path, size_t batch_reads, size_t batch_bases);
  ~FastqStream();
  bool next(Batch& b);

 private:
  void run();
  void push(Batch& b);
  std::string path_;
  size_t batch_reads_, batch_bases_;
  std::deque<Batch> q_;
  std::mutex m_;
  std::condition_variable cv_;
  bool done_ = false, stop_ = false;
  std::thread th_;
};

// 2-bit packed reads; every read starts on a word so reads can be edited in parallel.
struct ReadStore {
  std::vector<uint64_t> bits;
  std::vector<uint64_t> off;  // word offset of each read
  std::vector<uint32_t> len;
  std::vector<uint64_t> qual;  // quality class per base: <10, <20, <30, >=30
  std::vector<uint64_t> mask;  // one flag per base, word-aligned per read
  std::vector<uint64_t> moff;
  size_t n_pairs = 0;  // reads 2i and 2i+1 are mates for i < n_pairs
  uint64_t bases = 0;

  size_t size() const { return len.size(); }
  void unpack(size_t r, Codes& out) const {
    size_t n = len[r];
    out.resize(n);
    const uint64_t* w = bits.data() + off[r];
    for (size_t i = 0; i < n; ++i) out[i] = (w[i >> 5] >> ((i & 31) * 2)) & 3;
  }
  void set_base(size_t r, size_t i, int c) {
    uint64_t& w = bits[off[r] + (i >> 5)];
    int s = (i & 31) * 2;
    w = (w & ~((uint64_t)3 << s)) | ((uint64_t)c << s);
  }
  int qclass(size_t r, size_t i) const { return (qual[off[r] + (i >> 5)] >> ((i & 31) * 2)) & 3; }
  bool flag(size_t r, size_t i) const { return (mask[moff[r] + (i >> 6)] >> (i & 63)) & 1; }
  void set_flag(size_t r, size_t i, bool v) {
    uint64_t& w = mask[moff[r] + (i >> 6)];
    if (v) w |= (uint64_t)1 << (i & 63);
    else w &= ~((uint64_t)1 << (i & 63));
  }
};

struct Library {
  std::string sample, tech;
  std::vector<std::string> files;
};
std::vector<Library> read_manifest(const std::string& path);

// Load Illumina libraries: trims, merges overlapping mates, packs.
void load_short_reads(const std::vector<Library>& libs, ReadStore& rs);
// Load long-read libraries as they are (low-quality ends trimmed).
void load_long_reads(const std::vector<Library>& libs, ReadStore& rs, std::vector<float>& mean_err);
