// FASTQ parsing, mate merging and packing.
#include "reads.h"

#include <sys/stat.h>

#include <fstream>

const uint8_t BASE_CODE[256] = {
#define N4 4, 4, 4, 4
#define N16 N4, N4, N4, N4
    N16, N16, N16, N16,
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    N16, N16, N16, N16, N16, N16, N16, N16};

FastqStream::FastqStream(const std::string& path, size_t br, size_t bb)
    : path_(path), batch_reads_(br), batch_bases_(bb), th_([this] { run(); }) {}

FastqStream::~FastqStream() {
  {
    std::lock_guard<std::mutex> l(m_);
    stop_ = true;
  }
  cv_.notify_all();
  th_.join();
}

void FastqStream::push(Batch& b) {
  std::unique_lock<std::mutex> l(m_);
  cv_.wait(l, [&] { return q_.size() < 6 || stop_; });
  q_.push_back(std::move(b));
  b = Batch();
  l.unlock();
  cv_.notify_all();
}

bool FastqStream::next(Batch& b) {
  std::unique_lock<std::mutex> l(m_);
  cv_.wait(l, [&] { return !q_.empty() || done_; });
  if (q_.empty()) return false;
  b = std::move(q_.front());
  q_.pop_front();
  l.unlock();
  cv_.notify_all();
  return true;
}

void FastqStream::run() {
  // Decompression runs ahead on its own thread.
  std::deque<std::vector<char>> ready;
  std::mutex m;
  std::condition_variable cv;
  bool ended = false, quit = false;
  std::thread unzip([&] {
    ByteSource src(path_);
    std::vector<char> c;
    while (src.next(c)) {
      std::unique_lock<std::mutex> l(m);
      cv.wait(l, [&] { return ready.size() < 4 || quit; });
      if (quit) return;
      ready.push_back(std::move(c));
      c = std::vector<char>();
      l.unlock();
      cv.notify_all();
    }
    std::lock_guard<std::mutex> l(m);
    ended = true;
    cv.notify_all();
  });
  auto pull = [&](std::vector<char>& c) {
    std::unique_lock<std::mutex> l(m);
    cv.wait(l, [&] { return !ready.empty() || ended; });
    if (ready.empty()) return false;
    c = std::move(ready.front());
    ready.pop_front();
    l.unlock();
    cv.notify_all();
    return true;
  };
  std::vector<char> buf, chunk;
  Batch b;
  size_t pos = 0;
  bool more = true;
  size_t rec = 0;
  while (!stop_) {
    // Locate four lines.
    size_t nl[4], p = pos;
    int got = 0;
    while (got < 4) {
      const char* e = p < buf.size() ? (const char*)memchr(buf.data() + p, '\n', buf.size() - p) : nullptr;
      if (!e) break;
      nl[got++] = e - buf.data();
      p = nl[got - 1] + 1;
    }
    if (got < 4) {
      if (more) {
        buf.erase(buf.begin(), buf.begin() + pos);
        pos = 0;
        more = pull(chunk);
        if (more) buf.insert(buf.end(), chunk.begin(), chunk.end());
        else if (!buf.empty() && buf.back() != '\n') {
          buf.push_back('\n');
        }
        continue;
      }
      for (size_t i = pos; i < buf.size(); ++i)
        if (!isspace((unsigned char)buf[i])) die("truncated FASTQ record in " + path_);
      break;
    }
    if (buf[pos] != '@') die("malformed FASTQ record " + std::to_string(rec) + " in " + path_);
    size_t s0 = nl[0] + 1, s1 = nl[1], q0 = nl[2] + 1, q1 = nl[3];
    if (s1 > s0 && buf[s1 - 1] == '\r') --s1;
    if (q1 > q0 && buf[q1 - 1] == '\r') --q1;
    if (s1 - s0 != q1 - q0) die("FASTQ sequence and quality lengths differ in " + path_);
    size_t n1 = pos + 1;
    while (n1 < nl[0] && !isspace((unsigned char)buf[n1])) ++n1;
    b.name.insert(b.name.end(), buf.begin() + pos + 1, buf.begin() + n1);
    b.noff.push_back(b.name.size());
    b.seq.insert(b.seq.end(), buf.begin() + s0, buf.begin() + s1);
    b.qual.insert(b.qual.end(), buf.begin() + q0, buf.begin() + q1);
    b.soff.push_back(b.seq.size());
    pos = nl[3] + 1;
    ++rec;
    if (b.size() >= batch_reads_ || b.seq.size() >= batch_bases_) push(b);
  }
  {
    std::lock_guard<std::mutex> l(m);
    quit = true;
  }
  cv.notify_all();
  unzip.join();
  if (b.size()) push(b);
  std::lock_guard<std::mutex> l(m_);
  done_ = true;
  cv_.notify_all();
}

std::vector<Library> read_manifest(const std::string& path) {
  std::ifstream in(path);
  if (!in) die("cannot open manifest " + path);
  std::string dir = ".", line;
  size_t slash = path.rfind('/');
  if (slash != std::string::npos) dir = path.substr(0, slash);
  auto split = [](const std::string& s, char d) {
    std::vector<std::string> v;
    size_t a = 0;
    for (;;) {
      size_t b = s.find(d, a);
      v.push_back(s.substr(a, b == std::string::npos ? b : b - a));
      if (b == std::string::npos) break;
      a = b + 1;
    }
    return v;
  };
  auto trim = [](std::string s) {
    while (!s.empty() && isspace((unsigned char)s.back())) s.pop_back();
    size_t i = 0;
    while (i < s.size() && isspace((unsigned char)s[i])) ++i;
    return s.substr(i);
  };
  std::vector<Library> libs;
  int cs = 0, ct = 1, cf = 2;
  bool first = true;
  while (std::getline(in, line)) {
    if (trim(line).empty()) continue;
    auto f = split(line, '\t');
    for (auto& x : f) x = trim(x);
    if (first) {
      first = false;
      bool header = false;
      for (size_t i = 0; i < f.size(); ++i) {
        if (f[i] == "sample") cs = i, header = true;
        if (f[i] == "tech") ct = i, header = true;
        if (f[i] == "files") cf = i, header = true;
      }
      if (header) continue;
    }
    if ((int)f.size() <= std::max(cs, std::max(ct, cf))) die("manifest row has too few columns: " + line);
    Library l;
    l.sample = f[cs];
    l.tech = f[ct];
    for (auto& c : l.tech) c = tolower(c);
    for (auto& x : split(f[cf], ',')) {
      x = trim(x);
      if (x.empty()) continue;
      l.files.push_back(x[0] == '/' ? x : dir + "/" + x);
    }
    if (l.files.empty()) die("manifest row without files: " + line);
    libs.push_back(l);
  }
  if (libs.empty()) die("empty manifest " + path);
  return libs;
}

namespace {
struct Piece {
  Codes s;
  std::vector<uint8_t> q;
};

// Trim read ends to the first/last window of acceptable quality, cut at N.
void clean_read(const char* s, const char* q, size_t n, Piece& p) {
  size_t a = 0, b = n;
  // Files without real qualities use one low placeholder value; ignore it.
  int top = 0;
  for (size_t i = 0; i < n; ++i) top = std::max(top, q[i] - 33);
  const int shift = top < 5 ? 20 : 0;
  auto bad = [&](size_t i) { return BASE_CODE[(uint8_t)s[i]] > 3 || q[i] - 33 + shift < 5; };
  while (b > a && bad(b - 1)) --b;
  while (a < b && bad(a)) ++a;
  // Longest run without N.
  size_t best_a = a, best_b = a, c = a;
  for (size_t i = a; i <= b; ++i)
    if (i == b || BASE_CODE[(uint8_t)s[i]] > 3) {
      if (i - c > best_b - best_a) best_a = c, best_b = i;
      c = i + 1;
    }
  p.s.resize(best_b - best_a);
  p.q.resize(best_b - best_a);
  for (size_t i = best_a; i < best_b; ++i) {
    p.s[i - best_a] = BASE_CODE[(uint8_t)s[i]];
    p.q[i - best_a] = std::max(2, q[i] - 33 + shift);
  }
}

// Enzymatic fragmentation can fold a fragment end back on itself, so that its first bases
// repeat the reverse complement of sequence just inside. Returns the bases to cut at the start.
int foldback_cut(const uint8_t* s, int n) {
  const int SPAN = 90;
  n = std::min(n, SPAN);
  for (int o = 0; o < 3; ++o) {
    const int stem = o ? 8 : 6;
    for (int c = o + 2 * stem - 1; c < n; ++c) {  // s[o + i] pairs with s[c - i]
      int l = 0;
      while (o + l < c - l && s[o + l] + s[c - l] == 3) ++l;
      int cut = c - l + 1;
      if (l >= stem && l >= (cut > 60 ? 8 : cut > 40 ? 7 : stem)) return cut;
    }
  }
  return 0;
}

void cut_front(Piece& p, int n) {
  p.s.erase(p.s.begin(), p.s.begin() + n);
  p.q.erase(p.q.begin(), p.q.begin() + n);
}

void trim_foldbacks(Piece& p, bool both) {
  int a = foldback_cut(p.s.data(), p.s.size());
  if (a) cut_front(p, a);
  if (!both) return;
  Codes r = revcomp(p.s);
  int b = foldback_cut(r.data(), r.size());
  if (b) p.s.resize(p.s.size() - b), p.q.resize(p.q.size() - b);
}

// Try to merge mates. Returns true when they were joined into a.
bool merge_mates(Piece& a, Piece& b) {
  int la = a.s.size(), lb = b.s.size();
  const int MINOV = 17;
  if (la < MINOV || lb < MINOV) return false;
  Codes r = revcomp(b.s);
  uint64_t A[8] = {0}, R[8] = {0};
  if (la > 256 || lb > 256) return false;
  for (int i = 0; i < la; ++i) A[i >> 5] |= (uint64_t)a.s[i] << ((i & 31) * 2);
  for (int i = 0; i < lb; ++i) R[i >> 5] |= (uint64_t)r[i] << ((i & 31) * 2);
  auto word = [](const uint64_t* w, int pos) {
    int i = pos >> 5, s = (pos & 31) * 2;
    uint64_t v = w[i] >> s;
    if (s && i + 1 < 8) v |= w[i + 1] << (64 - s);
    return v;
  };
  int best = 0, best_score = -1000, second = -1000;
  // d = position of r[0] in a's coordinates.
  for (int d = MINOV - lb; d <= la - MINOV; ++d) {
    int i0 = std::max(0, d), j0 = std::max(0, -d);
    int ov = std::min(la - i0, lb - j0);
    if (ov < MINOV) continue;
    int mm = 0, lim = ov / 8;
    for (int o = 0; o < ov && mm <= lim; o += 32) {
      uint64_t x = word(A, i0 + o) ^ word(R, j0 + o);
      x = (x | (x >> 1)) & 0x5555555555555555ULL;
      if (ov - o < 32) x &= ((uint64_t)1 << (2 * (ov - o))) - 1;
      mm += __builtin_popcountll(x);
    }
    if (mm > lim) continue;
    int sc = ov - 5 * mm;
    if (sc > best_score) second = best_score, best_score = sc, best = d;
    else if (sc > second) second = sc;
  }
  if (best_score < MINOV || second > best_score - 8) return false;
  int d = best, end = d + lb;
  int from = std::max(0, 0), to = end;  // fragment spans [0, end) in a's frame
  if (d < 0) from = 0;
  if (to < MINOV) return false;
  Piece m;
  m.s.reserve(to);
  m.q.reserve(to);
  for (int i = from; i < to; ++i) {
    bool ha = i < la, hb = i >= d && i < end;
    int ca = ha ? a.s[i] : 0, qa = ha ? a.q[i] : 0;
    int cb = hb ? r[i - d] : 0, qb = hb ? b.q[lb - 1 - (i - d)] : 0;
    if (ha && hb) {
      if (ca == cb) m.s.push_back(ca), m.q.push_back(std::min(60, qa + qb));
      else if (qa >= qb) m.s.push_back(ca), m.q.push_back(std::max(2, qa - qb));
      else m.s.push_back(cb), m.q.push_back(std::max(2, qb - qa));
    } else if (ha) m.s.push_back(ca), m.q.push_back(qa);
    else m.s.push_back(cb), m.q.push_back(qb);
  }
  a = std::move(m);
  return true;
}

struct Packed {
  std::vector<uint64_t> bits, qual;
  std::vector<uint32_t> len;
  void add(const Piece& p) {
    size_t n = p.s.size(), w = bits.size();
    bits.resize(w + (n + 31) / 32, 0);
    qual.resize(w + (n + 31) / 32, 0);
    for (size_t i = 0; i < n; ++i) {
      bits[w + (i >> 5)] |= (uint64_t)p.s[i] << ((i & 31) * 2);
      int c = p.q[i] < 10 ? 0 : p.q[i] < 20 ? 1 : p.q[i] < 30 ? 2 : 3;
      qual[w + (i >> 5)] |= (uint64_t)c << ((i & 31) * 2);
    }
    len.push_back(n);
  }
};

void append(ReadStore& rs, const Packed& p) {
  size_t w = rs.bits.size(), m = rs.off.empty() ? 0 : rs.moff.back() + (rs.len.back() + 63) / 64;
  rs.bits.insert(rs.bits.end(), p.bits.begin(), p.bits.end());
  rs.qual.insert(rs.qual.end(), p.qual.begin(), p.qual.end());
  for (uint32_t n : p.len) {
    rs.off.push_back(w);
    rs.moff.push_back(m);
    rs.len.push_back(n);
    rs.bases += n;
    w += (n + 31) / 32;
    m += (n + 63) / 64;
  }
}

// Upper estimate of the bases in all files; address space is reserved once so that large
// stores are never copied while growing.
uint64_t guess_bases(const std::vector<Library>& libs) {
  uint64_t n = 0;
  for (auto& l : libs)
    for (auto& f : l.files) {
      struct stat st;
      if (stat(f.c_str(), &st) != 0) die("cannot open " + f);
      bool gz = f.size() > 3 && f.compare(f.size() - 3, 3, ".gz") == 0;
      n += (uint64_t)(st.st_size * (gz ? 1.8 : 0.5));
    }
  return n;
}
}  // namespace

void load_short_reads(const std::vector<Library>& libs, ReadStore& rs) {
  ReadStore singles;
  const uint64_t words = guess_bases(libs) / 32;
  for (ReadStore* x : {&rs, &singles}) x->bits.reserve(words), x->qual.reserve(words);
  uint64_t n_in = 0, n_merged = 0;
  const size_t BR = 1 << 16, SUB = 2048;
  for (auto& lib : libs) {
    for (size_t fi = 0; fi < lib.files.size();) {
      bool paired = fi + 1 < lib.files.size();
      FastqStream s1(lib.files[fi], BR, (size_t)1 << 30);
      std::unique_ptr<FastqStream> s2;
      if (paired) s2.reset(new FastqStream(lib.files[fi + 1], BR, (size_t)1 << 30));
      fi += paired ? 2 : 1;
      Batch b1, b2;
      bool interleaved = false, first = true;
      while (s1.next(b1)) {
        if (paired && (!s2->next(b2) || b2.size() != b1.size())) die("mate files differ in read count");
        if (first && !paired && b1.size() >= 2 && b1.size() % 2 == 0) {
          // One file: interleaved mates share a name up to a /1 or /2 suffix.
          auto nm = [&](size_t i) {
            std::string s(b1.name.data() + b1.noff[i], b1.name.data() + b1.noff[i + 1]);
            if (s.size() > 2 && s[s.size() - 2] == '/') s.resize(s.size() - 2);
            return s;
          };
          interleaved = true;
          for (size_t i = 0; i + 1 < std::min<size_t>(b1.size(), 200); i += 2) interleaved &= nm(i) == nm(i + 1);
        }
        first = false;
        bool pr = paired || interleaved;
        size_t n = interleaved ? b1.size() / 2 : b1.size();
        n_in += pr ? 2 * n : n;
        size_t nsub = (n + SUB - 1) / SUB;
        std::vector<Packed> pp(nsub), sp(nsub);
        std::vector<std::vector<uint32_t>> ins(nsub);
        parallel_blocks(nsub, 1, [&](size_t lo, size_t hi, int) {
          Piece x, y;
          for (size_t k = lo; k < hi; ++k)
            for (size_t i = k * SUB; i < std::min(n, (k + 1) * SUB); ++i) {
              size_t i1 = interleaved ? 2 * i : i;
              clean_read(b1.seq.data() + b1.soff[i1], b1.qual.data() + b1.soff[i1], b1.soff[i1 + 1] - b1.soff[i1], x);
              if (!pr) {
                trim_foldbacks(x, false);
                if (x.s.size() >= 21) sp[k].add(x);
                continue;
              }
              Batch& q = interleaved ? b1 : b2;
              size_t i2 = interleaved ? 2 * i + 1 : i;
              clean_read(q.seq.data() + q.soff[i2], q.qual.data() + q.soff[i2], q.soff[i2 + 1] - q.soff[i2], y);
              if (merge_mates(x, y)) {
                ins[k].push_back(x.s.size());
                trim_foldbacks(x, true);
                if (x.s.size() >= 21) sp[k].add(x);
                continue;
              }
              trim_foldbacks(x, false), trim_foldbacks(y, false);
              if (x.s.size() >= 21 && y.s.size() >= 21) {
                pp[k].add(x);
                pp[k].add(y);
              } else {
                if (x.s.size() >= 21) sp[k].add(x);
                if (y.s.size() >= 21) sp[k].add(y);
              }
            }
        });
        for (size_t k = 0; k < nsub; ++k) {
          append(rs, pp[k]);
          append(singles, sp[k]);
          n_merged += ins[k].size();
        }
      }
      if (paired && s2->next(b2)) die("mate files differ in read count");
    }
  }
  rs.n_pairs = rs.size() / 2;
  size_t w = rs.bits.size(), m = rs.off.empty() ? 0 : rs.moff.back() + (rs.len.back() + 63) / 64;
  rs.bits.insert(rs.bits.end(), singles.bits.begin(), singles.bits.end());
  rs.qual.insert(rs.qual.end(), singles.qual.begin(), singles.qual.end());
  for (size_t i = 0; i < singles.size(); ++i) {
    rs.off.push_back(w + singles.off[i]);
    rs.moff.push_back(m + singles.moff[i]);
    rs.len.push_back(singles.len[i]);
  }
  rs.bases += singles.bases;
  rs.mask.assign(rs.size() ? rs.moff.back() + (rs.len.back() + 63) / 64 : 0, 0);
  LOG("loaded %lu reads, %lu bases kept; %lu merged pairs, %lu open pairs", (unsigned long)n_in,
      (unsigned long)rs.bases, (unsigned long)n_merged, (unsigned long)rs.n_pairs);
}

void load_long_reads(const std::vector<Library>& libs, ReadStore& rs, std::vector<float>& mean_err) {
  rs.bits.reserve(guess_bases(libs) / 32);
  float perr[128];
  for (int i = 0; i < 128; ++i) perr[i] = std::pow(10.0f, -i / 10.0f);
  for (auto& lib : libs)
    for (auto& f : lib.files) {
      FastqStream s(f, 4096, (size_t)64 << 20);
      Batch b;
      while (s.next(b)) {
        size_t n = b.size(), SUB = 128, nsub = (n + SUB - 1) / SUB;
        std::vector<Packed> pp(nsub);
        std::vector<std::vector<float>> er(nsub);
        parallel_blocks(nsub, 1, [&](size_t lo, size_t hi, int) {
          Piece x;
          for (size_t k = lo; k < hi; ++k)
            for (size_t i = k * SUB; i < std::min(n, (k + 1) * SUB); ++i) {
              clean_read(b.seq.data() + b.soff[i], b.qual.data() + b.soff[i], b.soff[i + 1] - b.soff[i], x);
              if (x.s.size() < 50) continue;
              double e = 0;
              for (uint8_t q : x.q) e += perr[std::min<int>(q, 127)];
              pp[k].add(x);
              er[k].push_back(e / x.s.size());
            }
        });
        for (size_t k = 0; k < nsub; ++k) {
          std::vector<uint64_t>().swap(pp[k].qual);  // only the mean error is needed later
          append(rs, pp[k]);
          mean_err.insert(mean_err.end(), er[k].begin(), er[k].end());
        }
      }
    }
  LOG("loaded %lu long reads, %lu bases", (unsigned long)rs.size(), (unsigned long)rs.bases);
}
