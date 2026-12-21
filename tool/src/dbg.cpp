#include "dbg.h"

namespace {
// Records of consecutive k-mers sharing a minimizer:
// u16 bases, u8 flags, [u16 coverage], packed bases.
enum { R_LEFT = 1, R_RIGHT = 2, R_TRUST = 4, R_CONTIG = 8 };

struct PartStore {
  std::vector<std::vector<uint8_t>> chunks;
  std::mutex m;
};

struct Writer {
  std::vector<std::vector<uint8_t>> buf;
  std::vector<PartStore>* parts;
  size_t flush_at;
  size_t from = 0, to = ~(size_t)0;  // partitions handled in this pass
  Writer(std::vector<PartStore>& p, size_t f) : buf(p.size()), parts(&p), flush_at(f) {}
  void flush(size_t i) {
    if (buf[i].empty()) return;
    std::vector<uint8_t> c(buf[i]);
    std::lock_guard<std::mutex> l((*parts)[i].m);
    (*parts)[i].chunks.push_back(std::move(c));
    buf[i].clear();
  }
  void add(size_t p, const uint8_t* s, int n, int flags, int cov) {
    if (p < from || p >= to) return;
    auto& b = buf[p];
    size_t o = b.size();
    int extra = flags & R_CONTIG ? 5 : 3;
    b.resize(o + extra + (n + 3) / 4);
    uint8_t* d = b.data() + o;
    d[0] = n & 255;
    d[1] = n >> 8;
    d[2] = flags;
    if (flags & R_CONTIG) d[3] = cov & 255, d[4] = cov >> 8;
    d += extra;
    int i = 0;
    for (; i + 4 <= n; i += 4) *d++ = s[i] | (s[i + 1] << 2) | (s[i + 2] << 4) | (s[i + 3] << 6);
    if (i < n) {
      int v = 0;
      for (int j = 0; i + j < n; ++j) v |= s[i + j] << (2 * j);
      *d = v;
    }
    if (b.size() >= flush_at) flush(p);
  }
};

// Split a sequence into runs of k-mers with one minimizer (and one trust state).
struct Splitter {
  int k, m;
  std::vector<uint64_t> h;
  Splitter(int k_) : k(k_), m(k_ < 27 ? 13 : std::min(25, k_ / 2 + 2)) {}
  // Calls f(first, last+1, minimizer, trust) for each run of k-mers.
  template <class Trust, class F>
  void runs(const Codes& s, Trust trust, F emit) {
    int n = s.size();
    if (n < k) return;
    int nm = n - m + 1, nk = n - k + 1, win = k - m + 1;
    h.resize(nm);
    uint64_t f = 0, r = 0, mask = ((uint64_t)1 << (2 * m)) - 1;
    for (int i = 0; i < n; ++i) {
      f = ((f << 2) | s[i]) & mask;
      r = (r >> 2) | ((uint64_t)(3 - s[i]) << (2 * (m - 1)));
      if (i >= m - 1) h[i - m + 1] = mix64(std::min(f, r));
    }
    int start = 0, mp = -1, st = 0;
    uint64_t cur = 0;
    for (int i = 0; i < nk; ++i) {
      int last = i + win - 1;
      if (mp < i) {
        mp = i;
        for (int j = i + 1; j <= last; ++j)
          if (h[j] < h[mp]) mp = j;
      } else if (h[last] < h[mp]) mp = last;
      int t = trust(i);
      if (i == 0) cur = h[mp], st = t;
      else if (h[mp] != cur || t != st || i - start > 60000) {
        emit(start, i, cur, st);
        start = i;
        cur = h[mp];
        st = t;
      }
    }
    emit(start, nk, cur, st);
  }
  void write(const Codes& s, int a, int b, uint64_t mz, int st, bool contig, int cov, Writer& w) {
    int n = s.size(), lo = a > 0 ? a - 1 : a, hi = std::min(n, b - 1 + k + 1);
    int fl = (a > 0 ? R_LEFT : 0) | (b - 1 + k < n ? R_RIGHT : 0) | (st ? R_TRUST : 0) | (contig ? R_CONTIG : 0);
    w.add(range_reduce(mix64(mz + 0x51ed270b), w.buf.size()), s.data() + lo, hi - lo, fl, cov);
  }
};

template <int W>
struct Slot {
  Kmer<W> k;
  uint32_t cnt;
  uint16_t ccov;
  uint8_t flags;  // 1 trusted, 2 contig
  uint8_t e[8];
};
}  // namespace

template <int W>
void count_kmers(const CountInput& in, int k, KTable<W>& tab, std::vector<Piece>& pieces) {
  pieces.clear();
  const KmerOps<W> op(k);
  uint64_t bases = 0;
  if (in.reads) {
    if (in.active) {
      for (size_t i = 0; i < in.reads->size(); ++i)
        if ((*in.active)[i]) bases += in.reads->len[i];
    } else bases = in.reads->bases;
  }
  size_t P = std::min<uint64_t>(16384, std::max<uint64_t>(16, bases / 50000));
  struct Out {
    std::vector<Kmer<W>> key;
    std::vector<uint8_t> edge, weak;
    std::vector<uint16_t> cnt;
  };
  std::vector<PartStore> parts(P);
  std::vector<std::unique_ptr<Writer>> wr(g_threads);
  std::vector<Splitter> sp(g_threads, Splitter(k));
  size_t flush_at = std::min<size_t>(8192, std::max<size_t>(1024, ((size_t)1 << 28) / (P * g_threads)));
  for (auto& w : wr) w.reset(new Writer(parts, flush_at));
  // Minimizers met in active reads; contig stretches without any of them are skipped.
  const uint64_t MBITS = (uint64_t)1 << 28;
  BigArray<uint64_t> hot(in.contigs ? MBITS / 64 : 1);
  // Large inputs are counted in several passes over the reads to bound memory.
  const uint64_t budget = 12ull << 30;
  const size_t passes = std::min<uint64_t>(P, 1 + (uint64_t)(bases * (k < 27 ? 2.0 : 1.5)) / budget);
  std::vector<Out> outs(P);
  for (size_t pass = 0; pass < passes; ++pass) {
  for (auto& w : wr) w->from = P * pass / passes, w->to = P * (pass + 1) / passes;
  if (in.reads) {
    const ReadStore& rs = *in.reads;
    parallel_blocks(rs.size(), 4096, [&](size_t lo, size_t hi, int t) {
      Codes s;
      std::vector<int> run;
      int span = in.mask_k ? k - in.mask_k + 1 : k;
      for (size_t r = lo; r < hi; ++r) {
        if ((in.active && !(*in.active)[r]) || (int)rs.len[r] < k) continue;
        rs.unpack(r, s);
        int n = s.size();
        run.assign(n + 1, 0);  // length of the flag run starting at i
        for (int i = n - 1; i >= 0; --i) run[i] = rs.flag(r, i) ? run[i + 1] + 1 : 0;
        sp[t].runs(s, [&](int i) { return run[i] >= span; }, [&](int a, int b, uint64_t mz, int st) {
          sp[t].write(s, a, b, mz, st, false, 0, *wr[t]);
          if (in.contigs) {
            uint64_t x = mz & (MBITS - 1), bit = (uint64_t)1 << (x & 63);
            if (!(__atomic_load_n(&hot[x >> 6], __ATOMIC_RELAXED) & bit))
              __atomic_fetch_or(&hot[x >> 6], bit, __ATOMIC_RELAXED);
          }
        });
      }
    });
  }
  std::vector<std::vector<Piece>> tp(g_threads);
  if (in.contigs)
    parallel_blocks(in.contigs->size(), 64, [&](size_t lo, size_t hi, int t) {
      struct R {
        int a, b;
        uint64_t mz;
        bool hot;
      };
      std::vector<R> rr;
      const int MIN_SKIP = 64;
      for (size_t c = lo; c < hi; ++c) {
        const Contig& x = (*in.contigs)[c];
        if ((int)x.seq.size() < k) continue;
        int cv = std::min(65000, std::max(1, (int)std::lround(x.cov)));
        rr.clear();
        sp[t].runs(x.seq, [](int) { return 1; }, [&](int a, int b, uint64_t mz, int) {
          uint64_t z = mz & (MBITS - 1);
          rr.push_back({a, b, mz, (hot[z >> 6] >> (z & 63) & 1) != 0});
        });
        for (size_t i = 0; i < rr.size();) {
          size_t j = i;
          while (j < rr.size() && !rr[j].hot) ++j;
          if (j > i && rr[j - 1].b - rr[i].a >= MIN_SKIP) {
            if (pass == 0) tp[t].push_back({(uint32_t)c, (uint32_t)rr[i].a, (uint32_t)rr[j - 1].b});
            i = j;
            continue;
          }
          for (j = std::max(j, i + 1); i < j; ++i) sp[t].write(x.seq, rr[i].a, rr[i].b, rr[i].mz, 1, true, cv, *wr[t]);
        }
      }
    });
  if (pass == 0)
    for (auto& v : tp) pieces.insert(pieces.end(), v.begin(), v.end());
  for (auto& w : wr)
    for (size_t p = 0; p < P; ++p) w->flush(p);
  parallel_blocks(P, 1, [&](size_t lo, size_t hi, int) {
    std::vector<Slot<W>> t;
    Codes s;
    for (size_t p = lo; p < hi; ++p) {
      size_t bytes = 0;
      for (auto& c : parts[p].chunks) bytes += c.size();
      if (!bytes) continue;
      uint64_t cap = 1024, n = 0;
      while (cap < bytes) cap *= 2;
      Slot<W> empty;
      memset(&empty, 0, sizeof(empty));
      t.assign(cap, empty);
      auto grow = [&]() {
        std::vector<Slot<W>> o(cap * 2, empty);
        o.swap(t);
        cap *= 2;
        for (auto& x : o)
          if (x.flags | (x.cnt != 0)) {
            uint64_t i = (x.k.hash() * 0x9e3779b97f4a7c15ULL) >> 20 & (cap - 1);
            while (t[i].cnt || t[i].flags) i = (i + 1) & (cap - 1);
            t[i] = x;
          }
      };
      for (auto& c : parts[p].chunks) {
        const uint8_t *d = c.data(), *e = d + c.size();
        while (d < e) {
          int nb = d[0] | (d[1] << 8), fl = d[2], cv = 0;
          d += 3;
          if (fl & R_CONTIG) cv = d[0] | (d[1] << 8), d += 2;
          s.resize(nb + 4);
          for (int i = 0; i < nb; i += 4, ++d) {
            s[i] = *d & 3;
            s[i + 1] = (*d >> 2) & 3;
            s[i + 2] = (*d >> 4) & 3;
            s[i + 3] = *d >> 6;
          }
          int a = fl & R_LEFT ? 1 : 0, b = nb - (fl & R_RIGHT ? 1 : 0);
          Kmer<W> f = KmerOps<W>::zero(), r = f;
          for (int i = a; i < b; ++i) {
            op.push_back(f, s[i]);
            op.push_front(r, 3 - s[i]);
            int st = i - k + 1;
            if (st < a) continue;
            int L = st > 0 ? s[st - 1] : -1, R = i + 1 < nb ? s[i + 1] : -1;
            bool fwd = f < r;
            const Kmer<W>& x = fwd ? f : r;
            int o = fwd ? R : (L < 0 ? -1 : 3 - L), q = fwd ? L : (R < 0 ? -1 : 3 - R);
            uint64_t h = (x.hash() * 0x9e3779b97f4a7c15ULL) >> 20 & (cap - 1);
            while ((t[h].cnt || t[h].flags) && !(t[h].k == x)) h = (h + 1) & (cap - 1);
            Slot<W>& z = t[h];
            if (!z.cnt && !z.flags) {
              z.k = x;
              ++n;
            }
            if (fl & R_CONTIG) {
              z.flags |= 2;
              z.ccov = std::max<int>(z.ccov, cv);
              if (o >= 0) z.e[o] = 255;
              if (q >= 0) z.e[4 + q] = 255;
            } else {
              ++z.cnt;
              if (fl & R_TRUST) z.flags |= 1;
              if (o >= 0 && z.e[o] < 254) ++z.e[o];
              if (q >= 0 && z.e[4 + q] < 254) ++z.e[4 + q];
            }
            if (n * 10 > cap * 6) grow();
          }
        }
        std::vector<uint8_t>().swap(c);
      }
      std::vector<std::vector<uint8_t>>().swap(parts[p].chunks);
      Out& o = outs[p];
      for (auto& z : t) {
        if (!z.cnt && !z.flags) continue;
        bool ok = (int)z.cnt >= in.min_count || (z.flags & 2) || (in.use_trusted && (z.flags & 1));
        if (!ok) continue;
        int em = 0, weak = 0;
        for (int i = 0; i < 8; ++i)
          if (z.e[i]) {
            em |= 1 << i;
            if (z.e[i] < std::max(2, in.min_count)) weak |= 1 << i;
          }
        o.key.push_back(z.k);
        o.edge.push_back(em);
        o.weak.push_back(weak);
        o.cnt.push_back(std::min<uint32_t>(65535, std::max<uint32_t>(z.cnt, z.ccov)));
      }
    }
  });
  }
  wr.clear();
  hot.release();
  uint64_t total = 0;
  for (auto& o : outs) total += o.key.size();
  tab.init(total + 2 * pieces.size());
  parallel_blocks(P, 1, [&](size_t lo, size_t hi, int) {
    for (size_t p = lo; p < hi; ++p) {
      Out& o = outs[p];
      const size_t n = o.key.size(), AHEAD = 12;
      uint64_t home[AHEAD];
      for (size_t i = 0; i < std::min(n, AHEAD); ++i) __builtin_prefetch(&tab.e[home[i] = tab.home(o.key[i])], 1);
      for (size_t i = 0; i < n; ++i) {
        uint64_t x = tab.insert(o.key[i]);
        tab.e[x].edge = o.edge[i];
        tab.e[x].count = o.cnt[i];
        if (i + AHEAD < n) __builtin_prefetch(&tab.e[tab.home(o.key[i + AHEAD])], 1);
      }
    }
  });
  parallel_blocks(pieces.size(), 256, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      const Piece& q = pieces[i];
      const Contig& c = (*in.contigs)[q.contig];
      for (int side = 0; side < 2; ++side) {
        int at = side ? q.end - 1 : q.begin;
        Kmer<W> f = op.from(c.seq.data() + at), r = op.rc(f);
        int nb = side ? (at + k < (int)c.seq.size() ? c.seq[at + k] : -1) : (at > 0 ? c.seq[at - 1] : -1);
        bool fwd = f < r;
        uint64_t x = tab.insert(fwd ? f : r);
        tab.mark(x, E_PIECE);
        tab.e[x].count = std::min(65000.0f, c.cov);
        // Only the edge leaving the piece is recorded.
        tab.e[x].edge = nb < 0 ? 0 : (side == 1) == fwd ? 1 << (fwd ? nb : 3 - nb) : 16 << (fwd ? nb : 3 - nb);
      }
    }
  });
  // Edges seen once may lead to rejected k-mers; drop those and self edges.
  parallel_blocks(P, 1, [&](size_t lo, size_t hi, int) {
    for (size_t p = lo; p < hi; ++p) {
      Out& o = outs[p];
      for (size_t i = 0; i < o.key.size(); ++i) {
        if (!o.edge[i]) continue;
        const Kmer<W> key = o.key[i], rc = op.rc(key);
        int drop = 0;
        for (int b = 0; b < 8; ++b)
          if (o.edge[i] >> b & 1) {
            Kmer<W> f = key, r = rc;
            if (b < 4) op.push_back(f, b), op.push_front(r, 3 - b);
            else op.push_front(f, b - 4), op.push_back(r, 3 - (b - 4));
            // An edge into the k-mer itself (homopolymer or hairpin) would fold the path back.
            const Kmer<W>& to = f < r ? f : r;
            if (to == key || ((o.weak[i] >> b & 1) && tab.find(to) == tab.NPOS)) drop |= 1 << b;
          }
        if (drop) tab.e[tab.find(key)].edge &= ~drop;
      }
      o = Out();
    }
  });
  LOG("  k=%d: %lu read bases, %lu k-mers accepted, %lu contig stretches skipped, %lu passes", k, (unsigned long)bases,
      (unsigned long)total, (unsigned long)pieces.size(), (unsigned long)passes);
}

namespace {
inline uint8_t flip(uint8_t e) {  // edges seen from the other strand
  uint8_t r = 0;
  for (int b = 0; b < 4; ++b) {
    if (e >> b & 1) r |= 1 << (4 + 3 - b);
    if (e >> (4 + b) & 1) r |= 1 << (3 - b);
  }
  return r;
}
}  // namespace

template <int W>
void build_unitigs(KTable<W>& tab, const std::vector<Contig>* contigs, const std::vector<Piece>& pieces, UGraph& g) {
  const KmerOps<W>& op = tab.op;
  const int k = op.k;
  uint8_t FL[256];
  for (int i = 0; i < 256; ++i) FL[i] = flip(i);
  struct Cursor {
    Kmer<W> f, r;
    uint64_t slot;
    bool fwd() const { return f < r; }
  };
  auto edges = [&](const Cursor& c) { return c.fwd() ? tab.e[c.slot].edge : FL[tab.e[c.slot].edge]; };
  // Next k-mer if the path continues without branching.
  auto step = [&](Cursor& c) {
    int e = edges(c) & 15;
    if (!e || (e & (e - 1))) return false;
    int b = __builtin_ctz(e);
    Cursor d = c;
    op.push_back(d.f, b);
    op.push_front(d.r, 3 - b);
    d.slot = tab.find(d.fwd() ? d.f : d.r);
    if (d.slot == tab.NPOS || (tab.e[d.slot].state & E_PIECE)) return false;
    int p = edges(d) >> 4;
    if (p & (p - 1)) return false;
    c = d;
    return true;
  };
  struct U {
    Codes s;
    float cov;
    bool circ;
  };
  std::vector<std::vector<U>> found(g_threads + 1);
  auto multi = [](int m) { return (m & (m - 1)) != 0; };
  // Walk a unitig from its first k-mer. Both ends lead here; the first to finish keeps it.
  auto walk = [&](Cursor c, int t) {
    if (__atomic_load_n(&tab.e[c.slot].state, __ATOMIC_RELAXED) & E_DONE) return;
    Cursor s = c;
    uint64_t sum = tab.e[c.slot].count, n = 1;
    Codes seq(k);
    op.unpack(c.f, seq.data());
    tab.mark(c.slot, E_SEEN);
    while (step(c)) {
      seq.push_back(op.last(c.f));
      sum += tab.e[c.slot].count;
      ++n;
      tab.mark(c.slot, E_SEEN);
    }
    uint64_t a = std::min(s.slot, c.slot), b = std::max(s.slot, c.slot);
    bool first = !(__atomic_fetch_or(&tab.e[a].state, (uint8_t)E_DONE, __ATOMIC_ACQ_REL) & E_DONE);
    if (b != a) tab.mark(b, E_DONE);
    if (!first) return;
    if (c.r < s.f) seq = revcomp(seq);
    found[t].push_back({std::move(seq), (float)((double)sum / n), false});
  };
  parallel_blocks(tab.cap, 1 << 14, [&](size_t lo, size_t hi, int t) {
    for (size_t i = lo; i < hi; ++i) {
      if (!tab.e[i].state || (tab.e[i].state & E_PIECE)) continue;
      int e0 = tab.e[i].edge;
      for (int o = 0; o < 2; ++o) {
        int fwd = (o ? FL[e0] : e0) & 15;
        if (fwd && !multi(fwd)) continue;
        // The path leaving this k-mer in orientation o stops or splits here.
        Kmer<W> key = tab.e[i].key, rc = op.rc(key);
        Cursor c{o ? rc : key, o ? key : rc, i};
        walk(Cursor{c.r, c.f, i}, t);
        for (int b = 0; b < 4; ++b) {
          if (!(fwd >> b & 1)) continue;
          Cursor d = c;
          op.push_back(d.f, b);
          op.push_front(d.r, 3 - b);
          d.slot = tab.find(d.fwd() ? d.f : d.r);
          if (d.slot == tab.NPOS || (tab.e[d.slot].state & E_PIECE) || multi(edges(d) >> 4)) continue;
          walk(d, t);
        }
      }
    }
  });
  // Unitigs that start next to a skipped stretch.
  parallel_blocks(pieces.size(), 256, [&](size_t lo, size_t hi, int t) {
    for (size_t i = lo; i < hi; ++i) {
      const Piece& q = pieces[i];
      const Contig& c = (*contigs)[q.contig];
      for (int side = 0; side < 2; ++side) {
        int at = side ? (int)q.end : (int)q.begin - 1;
        if (at < 0 || at + k > (int)c.seq.size()) continue;
        Cursor d;
        d.f = op.from(c.seq.data() + at);
        d.r = op.rc(d.f);
        if (!side) std::swap(d.f, d.r);
        d.slot = tab.find(d.fwd() ? d.f : d.r);
        if (d.slot == tab.NPOS || (tab.e[d.slot].state & E_PIECE) || multi(edges(d) >> 4)) continue;
        walk(d, t);
      }
      Codes s(c.seq.begin() + q.begin, c.seq.begin() + q.end - 1 + k);
      Kmer<W> f = op.from(s.data()), l = op.rc(op.from(s.data() + s.size() - k));
      if (l < f) s = revcomp(s);
      found[t].push_back({std::move(s), c.cov, false});
    }
  });
  std::vector<std::vector<uint64_t>> rest(g_threads);
  parallel_blocks(tab.cap, 1 << 16, [&](size_t lo, size_t hi, int t) {
    for (size_t i = lo; i < hi; ++i)
      if (tab.e[i].state && !(tab.e[i].state & (E_SEEN | E_PIECE))) rest[t].push_back(i);
  });
  for (auto& v : rest)
    for (uint64_t i : v) {  // cycles without any branching k-mer
      if (tab.e[i].state & E_SEEN) continue;
      Kmer<W> key = tab.e[i].key;
      Cursor c{key, op.rc(key), i}, m = c, s = c;
      uint64_t sum = 0, n = 0;
      do {
        tab.mark(c.slot, E_SEEN);
        sum += tab.e[c.slot].count;
        ++n;
        Kmer<W> cm = tab.e[c.slot].key, mm = tab.e[m.slot].key;
        if (cm < mm) m = c;
        if (!step(c)) break;
      } while (c.slot != s.slot);
      if (!(m.f < m.r)) std::swap(m.f, m.r);  // start where the smallest k-mer is canonical
      Codes seq(k);
      op.unpack(m.f, seq.data());
      c = m;
      for (uint64_t j = 1; j < n; ++j) {
        if (!step(c)) break;
        seq.push_back(op.last(c.f));
      }
      found[g_threads].push_back({std::move(seq), (float)((double)sum / n), true});
    }
  std::vector<U> all;
  for (auto& f : found) {
    std::move(f.begin(), f.end(), std::back_inserter(all));
    std::vector<U>().swap(f);
  }
  parallel_sort(all, [](const U& a, const U& b) {
    if (a.s.size() != b.s.size()) return a.s.size() > b.s.size();
    return a.s < b.s;
  });
  size_t n = all.size();
  g = UGraph();
  g.k = k;
  g.seq.resize(n);
  g.cov.resize(n);
  g.circular.assign(n, 0);
  g.dead.assign(n, 0);
  g.out.assign(2 * n, {NONE, NONE, NONE, NONE});
  BigArray<uint32_t> uid(tab.cap);  // unitig index + 1
  std::vector<Kmer<W>> head(2 * n);  // first k-mer of each oriented unitig
  parallel_blocks(n, 1024, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      g.seq[i] = std::move(all[i].s);
      g.cov[i] = all[i].cov;
      g.circular[i] = all[i].circ;
      head[2 * i] = op.from(g.seq[i].data());
      Kmer<W> l = op.from(g.seq[i].data() + g.seq[i].size() - k);
      head[2 * i + 1] = op.rc(l);
      for (int o = 0; o < 2; ++o) {
        Kmer<W> r = op.rc(head[2 * i + o]);
        uid[tab.find(head[2 * i + o] < r ? head[2 * i + o] : r)] = i + 1;
      }
    }
  });
  parallel_blocks(2 * n, 2048, [&](size_t lo, size_t hi, int) {
    for (size_t v = lo; v < hi; ++v) {
      // The last k-mer of v is the reverse complement of the head of v^1.
      Cursor c;
      c.r = head[v ^ 1];
      c.f = op.rc(c.r);
      c.slot = tab.find(c.fwd() ? c.f : c.r);
      int e = edges(c) & 15;
      for (int b = 0; b < 4; ++b) {
        if (!(e >> b & 1)) continue;
        Cursor d = c;
        op.push_back(d.f, b);
        op.push_front(d.r, 3 - b);
        d.slot = tab.find(d.fwd() ? d.f : d.r);
        if (d.slot == tab.NPOS) continue;
        uint32_t u = uid[d.slot];
        if (!u--) continue;
        if (head[2 * u] == d.f) g.out[v][b] = 2 * u;
        else if (head[2 * u + 1] == d.f) g.out[v][b] = 2 * u + 1;
      }
    }
  });
}

template <int W>
static void make_graph_w(const CountInput& in, int k, UGraph& g) {
  KTable<W> tab(k);
  std::vector<Piece> pieces;
  count_kmers<W>(in, k, tab, pieces);
  build_unitigs<W>(tab, in.contigs, pieces, g);
}

void make_graph(const CountInput& in, int k, UGraph& g) {
  if (k <= 32) make_graph_w<1>(in, k, g);
  else if (k <= 64) make_graph_w<2>(in, k, g);
  else if (k <= 96) make_graph_w<3>(in, k, g);
  else if (k <= 128) make_graph_w<4>(in, k, g);
  else if (k <= 192) make_graph_w<6>(in, k, g);
  else make_graph_w<8>(in, k, g);
}

template void count_kmers<1>(const CountInput&, int, KTable<1>&, std::vector<Piece>&);
template void build_unitigs<1>(KTable<1>&, const std::vector<Contig>*, const std::vector<Piece>&, UGraph&);

void correct_reads(ReadStore& rs, KTable<1>& tab, int k, int min_class, std::vector<uint8_t>& todo) {
  const KmerOps<1>& op = tab.op;
  std::atomic<uint64_t> nfix(0), nmercy(0), nfull(0), nnone(0);
  auto canon = [&](uint64_t f, uint64_t r) {
    Kmer<1> x;
    x.w[0] = std::min(f, r);
    return x;
  };
  const uint64_t mask = op.top_mask;
  const int ts = op.top_shift;
  struct __attribute__((packed)) Add {
    Kmer<1> k;
    uint8_t edge, fresh;
  };
  std::vector<std::deque<Add>> adds(g_threads);
  parallel_blocks(rs.size(), 2048, [&](size_t lo, size_t hi, int t) {
    Codes s;
    std::vector<Kmer<1>> km;
    std::vector<uint64_t> hm;
    std::vector<int> c;       // table count of each k-mer, 0 when absent
    std::vector<uint8_t> hq, ok;
    uint64_t lf = 0, lm = 0, lfull = 0, lnone = 0;
    auto count_at = [&](const Codes& x, int i) {
      uint64_t f = 0, r = 0;
      for (int j = 0; j < k; ++j) {
        f = (f << 2) | x[i + j];
        r = (r >> 2) | ((uint64_t)(3 - x[i + j]) << ts);
      }
      uint64_t p = tab.find(canon(f & mask, r));
      return p == tab.NPOS ? 0 : (int)tab.e[p].count;
    };
    for (size_t rd = lo; rd < hi; ++rd) {
      int n = rs.len[rd], nk = n - k + 1;
      if (nk <= 0 || !todo[rd]) continue;
      rs.unpack(rd, s);
      hq.resize(n);
      for (int i = 0; i < n; ++i) hq[i] = rs.qclass(rd, i) >= min_class;
      c.assign(nk, 0);
      uint64_t f = 0, r = 0;
      km.resize(nk);
      hm.resize(nk);
      for (int i = 0; i < n; ++i) {
        f = ((f << 2) | s[i]) & mask;
        r = (r >> 2) | ((uint64_t)(3 - s[i]) << ts);
        if (i >= k - 1) {
          km[i - k + 1] = canon(f, r);
          __builtin_prefetch(&tab.e[hm[i - k + 1] = tab.home(km[i - k + 1])]);
        }
      }
      for (int i = 0; i < nk; ++i) {
        uint64_t p = tab.find_from(hm[i], km[i]);
        c[i] = p == tab.NPOS ? 0 : tab.e[p].count;
      }
      auto weak = [&](int i, int ref) { return c[i] == 0 || c[i] * 12 < ref; };
      int fixes = 0, max_fix = 2 + n / 15;
      // Rightward sweep, then the mirrored sweep.
      for (int i = 1; i < nk && fixes < max_fix; ++i) {
        if (c[i - 1] == 0 || !weak(i, c[i - 1])) continue;
        int p = i + k - 1, best = -1, bl = 0, second = 0, old = s[p];
        int lim = std::min(nk, i + k);
        for (int b = 0; b < 4; ++b) {
          if (b == old) continue;
          s[p] = b;
          int j = i;
          while (j < lim && j < i + 12) {
            int x = count_at(s, j);
            if (x == 0 || x * 12 < c[i - 1]) break;
            ++j;
          }
          int l = j - i;
          if (l > bl) second = bl, bl = l, best = b;
          else if (l > second) second = l;
        }
        int want = std::min(std::min(12, k), nk - i);
        if (best >= 0 && bl > second && (bl >= want || bl >= 8)) {
          s[p] = best;
          rs.set_base(rd, p, best);
          hq[p] = 1;
          ++fixes;
          for (int j = i; j < lim; ++j) c[j] = count_at(s, j);
        } else s[p] = old;
      }
      for (int i = nk - 2; i >= 0 && fixes < max_fix; --i) {
        if (c[i + 1] == 0 || !weak(i, c[i + 1])) continue;
        int p = i, best = -1, bl = 0, second = 0, old = s[p];
        int lim = std::max(0, i - k + 1);
        for (int b = 0; b < 4; ++b) {
          if (b == old) continue;
          s[p] = b;
          int j = i;
          while (j >= lim && j > i - 12) {
            int x = count_at(s, j);
            if (x == 0 || x * 12 < c[i + 1]) break;
            --j;
          }
          int l = i - j;
          if (l > bl) second = bl, bl = l, best = b;
          else if (l > second) second = l;
        }
        int want = std::min(std::min(12, k), i + 1);
        if (best >= 0 && bl > second && (bl >= want || bl >= 8)) {
          s[p] = best;
          rs.set_base(rd, p, best);
          hq[p] = 1;
          ++fixes;
          for (int j = i; j >= lim; --j) c[j] = count_at(s, j);
        } else s[p] = old;
      }
      lf += fixes;
      const uint64_t lm0 = lm;
      // Trusted k-mers: accepted ones, plus high-quality runs that extend a dead end.
      ok.assign(nk, 0);
      int nok = 0;
      for (int i = 0; i < nk; ++i) nok += ok[i] = c[i] > 0;
      if (nok == nk) ++lfull, todo[rd] = 0;
      if (nok == 0) ++lnone;
      auto dead_end = [&](int i, bool right) {
        uint64_t f = 0, r = 0;
        for (int j = 0; j < k; ++j) {
          f = (f << 2) | s[i + j];
          r = (r >> 2) | ((uint64_t)(3 - s[i + j]) << ts);
        }
        f &= mask;
        uint64_t p = tab.find(canon(f, r));
        uint8_t e = tab.e[p].edge;
        bool fw = f < r;
        return right == fw ? (e & 15) == 0 : (e >> 4) == 0;
      };
      for (int i = 0; i < nk;) {
        if (ok[i]) {
          ++i;
          continue;
        }
        int j = i;
        while (j < nk && !ok[j]) ++j;
        // Weak run [i, j): bases i .. j+k-2.
        int good = 0, a = i, b = j;
        bool la = i > 0 && dead_end(i - 1, true), lb = j < nk && dead_end(j, false);
        if (i > 0 && !la) a = -1;
        if (j < nk && !lb) b = -1;
        if (i == 0 && j == nk) a = -1;  // nothing to attach to
        if (a >= 0 && b >= 0) {
          // Keep the part with good bases that touches an anchored side.
          std::vector<int> bad(1, i - 1);
          bool whole = true;
          for (int q = i; q < j + k - 1; ++q)
            if (!hq[q]) whole = false;
          if (whole) {
            for (int q = i; q < j; ++q) ok[q] = 2;
            good = j - i;
          } else {
            if (i > 0) {
              int q = i;
              while (q < j && hq[q + k - 1]) ok[q++] = 2, ++good;
            }
            if (j < nk) {
              int q = j - 1;
              while (q >= i && !ok[q] && hq[q]) ok[q--] = 2, ++good;
            }
          }
        }
        lm += good;
        i = j;
      }
      for (int i = 0; i < n; ++i) rs.set_flag(rd, i, i < nk && ok[i]);
      if (!fixes && lm == lm0) continue;
      f = r = 0;
      for (int i = 0; i < n; ++i) {
        f = ((f << 2) | s[i]) & mask;
        r = (r >> 2) | ((uint64_t)(3 - s[i]) << ts);
        int j = i - k + 1;
        if (j < 0 || !ok[j]) continue;
        // Record this k-mer when it is new or next to a new or edited one.
        int L = j > 0 && ok[j - 1] ? s[j - 1] : -1, R = j + 1 < nk && ok[j + 1] ? s[i + 1] : -1;
        bool fw = f < r;
        int e = 0;
        if (R >= 0) e |= fw ? 1 << R : 16 << (3 - R);
        if (L >= 0) e |= fw ? 16 << L : 1 << (3 - L);
        if (ok[j] == 2 || e) adds[t].push_back({canon(f, r), (uint8_t)e, (uint8_t)(ok[j] == 2)});
      }
    }
    nfix += lf;
    nmercy += lm;
    nfull += lfull;
    nnone += lnone;
  });
  // Grow the table and add what the reads now support.
  uint64_t fresh = 0, have = 0;
  for (auto& a : adds)
    for (auto& x : a) fresh += x.fresh;
  std::vector<uint64_t> hv(g_threads, 0);
  parallel_blocks(tab.cap, 1 << 16, [&](size_t lo, size_t hi, int t) {
    for (size_t i = lo; i < hi; ++i) hv[t] += tab.e[i].state != 0;
  });
  for (uint64_t x : hv) have += x;
  if ((have + fresh) * 1.25 > tab.cap) {
    BigArray<KEntry<1>> old;
    old.swap(tab.e);
    uint64_t oc = tab.cap;
    tab.init(have + fresh);
    parallel_blocks(oc, 1 << 14, [&](size_t lo, size_t hi, int) {
      for (size_t i = lo; i < hi; ++i)
        if (old[i].state) {
          uint64_t x = tab.insert(old[i].key);
          tab.e[x].edge = old[i].edge;
          tab.e[x].count = old[i].count;
        }
    });
  }
  parallel_blocks(adds.size(), 1, [&](size_t lo, size_t hi, int) {
    for (size_t t = lo; t < hi; ++t)
      for (auto& a : adds[t]) {
        uint64_t x = a.fresh ? tab.insert(a.k) : tab.find(a.k);
        if (x == tab.NPOS) continue;
        if (a.edge) __atomic_fetch_or(&tab.e[x].edge, a.edge, __ATOMIC_RELAXED);
        if (a.fresh) saturating_inc(&tab.e[x].count, (uint16_t)1000);
      }
  });
  parallel_blocks(tab.cap, 1 << 16, [&](size_t lo, size_t hi, int) {  // self edges
    for (size_t i = lo; i < hi; ++i)
      if (tab.e[i].state && tab.e[i].edge) {
        Kmer<1> key = tab.e[i].key, rc = op.rc(key);
        for (int b = 0; b < 8; ++b)
          if (tab.e[i].edge >> b & 1) {
            Kmer<1> f = key, r = rc;
            if (b < 4) op.push_back(f, b), op.push_front(r, 3 - b);
            else op.push_front(f, b - 4), op.push_back(r, 3 - (b - 4));
            if ((f < r ? f : r) == key) tab.e[i].edge &= ~(1 << b);
          }
      }
  });
  LOG("  correction class>=%d: %lu bases changed, %lu rescued k-mers, %lu reads fully supported, %lu without support", min_class,
      (unsigned long)nfix, (unsigned long)nmercy, (unsigned long)nfull, (unsigned long)nnone);
}
