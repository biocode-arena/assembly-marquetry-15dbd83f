// Long-read assembly: depth-limited read selection, minimizer overlaps, string graph, consensus.
#include "longasm.h"

#include "bigarray.h"
#include "strgraph.h"

namespace {
struct Mz {
  uint64_t h;
  uint32_t pos;  // start * 2 + strand
};

// Minimizers of canonical k-mers (k <= 28) over windows of w k-mers.
void minimizers(const Codes& s, int k, int w, std::vector<Mz>& out) {
  out.clear();
  int n = s.size();
  if (n < k) return;
  const uint64_t mask = ((uint64_t)1 << (2 * k)) - 1;
  uint64_t f = 0, r = 0;
  std::vector<Mz> q(w);
  int head = 0, cnt = 0;  // monotone ring buffer
  uint32_t last = ~0u;
  std::vector<int> qi(w);
  for (int i = 0; i < n; ++i) {
    f = ((f << 2) | s[i]) & mask;
    r = (r >> 2) | ((uint64_t)(3 - s[i]) << (2 * (k - 1)));
    int p = i - k + 1;
    if (p < 0) continue;
    uint64_t h = f == r ? ~(uint64_t)0 : mix64(std::min(f, r) * 2 + 1);
    while (cnt && q[(head + cnt - 1) % w].h > h) --cnt;
    if (cnt && qi[head] <= p - w) head = (head + 1) % w, --cnt;
    int t = (head + cnt) % w;
    q[t] = {h, (uint32_t)p * 2 + (f > r)};
    qi[t] = p;
    ++cnt;
    if (p >= w - 1 || (p == n - k && last == ~0u)) {
      const Mz& m = q[head];
      if (m.pos != last && m.h != ~(uint64_t)0) out.push_back(m), last = m.pos;
    }
  }
}

struct Params {
  int k, w;
  int min_len, min_ov, hang;
  double err;     // typical per-read error
  int depth;      // reads kept per genome position
  uint32_t max_occ;
  double div_slack;
};

// Sorted minimizer index over a set of sequences.
struct MzIndex {
  struct E {
    uint64_t h;
    uint32_t id, pos;
  };
  std::vector<E> v;
  std::vector<uint64_t> bucket;
  int bits = 1;
  template <class Get>
  void build(size_t n, int k, int w, uint64_t bases, Get get) {
    std::vector<std::vector<E>> tl(g_threads);
    for (auto& x : tl) x.reserve((size_t)(2.6 * bases / (w + 1) / g_threads) + 1024);
    parallel_blocks(n, 64, [&](size_t lo, size_t hi, int t) {
      Codes s;
      std::vector<Mz> m;
      for (size_t i = lo; i < hi; ++i) {
        get(i, s);
        minimizers(s, k, w, m);
        for (auto& x : m) tl[t].push_back({x.h, (uint32_t)i, x.pos});
      }
    });
    size_t tot = 0;
    for (auto& x : tl) tot += x.size();
    bits = 8;
    while (((uint64_t)1 << bits) < tot && bits < 28) ++bits;
    const size_t P = 256;
    // Partition by the top byte, sort partitions independently.
    std::vector<std::vector<size_t>> cnt(tl.size(), std::vector<size_t>(P + 1, 0));
    parallel_blocks(tl.size(), 1, [&](size_t lo, size_t hi, int) {
      for (size_t t = lo; t < hi; ++t)
        for (auto& x : tl[t]) ++cnt[t][x.h >> 56];
    });
    std::vector<size_t> start(P + 1, 0);
    size_t run = 0;
    for (size_t p = 0; p < P; ++p) {
      start[p] = run;
      for (size_t t = 0; t < tl.size(); ++t) {
        size_t c = cnt[t][p];
        cnt[t][p] = run;
        run += c;
      }
    }
    start[P] = run;
    v.resize(tot);
    parallel_blocks(tl.size(), 1, [&](size_t lo, size_t hi, int) {
      for (size_t t = lo; t < hi; ++t) {
        for (auto& x : tl[t]) v[cnt[t][x.h >> 56]++] = x;
        std::vector<E>().swap(tl[t]);
      }
    });
    bucket.assign(((size_t)1 << bits) + 1, 0);
    parallel_blocks(P, 1, [&](size_t lo, size_t hi, int) {
      for (size_t p = lo; p < hi; ++p) {
        std::sort(v.begin() + start[p], v.begin() + start[p + 1], [](const E& a, const E& b) {
          if (a.h != b.h) return a.h < b.h;
          if (a.id != b.id) return a.id < b.id;
          return a.pos < b.pos;
        });
        size_t b = (size_t)p << (bits - 8), be = (size_t)(p + 1) << (bits - 8), i = start[p];
        for (; b < be; ++b) {
          while (i < start[p + 1] && (v[i].h >> (64 - bits)) < b) ++i;
          bucket[b] = i;
        }
      }
    });
    bucket[(size_t)1 << bits] = tot;
  }
  // Range of entries with this hash; empty when it occurs more than limit times.
  std::pair<size_t, size_t> find(uint64_t h, size_t limit, bool& over) const {
    size_t b = h >> (64 - bits), i = bucket[b], e = bucket[b + 1];
    while (i < e && v[i].h < h) ++i;
    over = i + limit < v.size() && v[i + limit].h == h;
    if (over) return {i, i};
    size_t j = i;
    while (j < v.size() && v[j].h == h) ++j;
    return {i, j};
  }
};

struct Anchor {
  int32_t a, b;
};
struct Chain {
  uint32_t id = 0;
  bool rev = false;
  int n = 0;
  Anchor first{0, 0}, last{0, 0};
  int ia = 0, ib = 0;  // query minimizer ordinals of the two ends
  std::vector<Anchor> anchors;
};

// Finds colinear chains of one query against the index.
class Chainer {
 public:
  Chainer(const MzIndex& ix, const Params& pr, size_t n_targets) : ix_(ix), pr_(pr), slot_(2 * n_targets, NONE_) {}
  // len(id) gives target lengths. Only targets accepted by want(id) are used.
  template <class Len, class Want>
  void run(const std::vector<Mz>& m, bool keep_anchors, Len len, Want want, std::vector<Chain>& out) {
    out.clear();
    hits_.clear();
    touched_.clear();
    count_.clear();
    masked_.assign(m.size() + 1, 0);
    for (size_t i = 0; i < m.size(); ++i) {
      bool over;
      auto r = ix_.find(m[i].h, pr_.max_occ, over);
      masked_[i + 1] = masked_[i] + over;
      for (size_t j = r.first; j < r.second; ++j) {
        const auto& e = ix_.v[j];
        if (!want(e.id)) continue;
        bool rev = (e.pos ^ m[i].pos) & 1;
        int pb = e.pos >> 1;
        if (rev) pb = (int)len(e.id) - pr_.k - pb;
        uint32_t key = 2 * e.id + rev;
        if (slot_[key] == NONE_) slot_[key] = touched_.size(), touched_.push_back(key), count_.push_back(0);
        ++count_[slot_[key]];
        hits_.push_back({slot_[key], (int)i, (int)(m[i].pos >> 1), pb});
      }
    }
    for (uint32_t k : touched_) slot_[k] = NONE_;
    std::vector<size_t> at(count_.size() + 1, 0);
    for (size_t i = 0; i < count_.size(); ++i) at[i + 1] = at[i] + count_[i];
    sorted_.resize(hits_.size());
    {
      std::vector<size_t> w(at.begin(), at.end() - 1);
      for (auto& h : hits_) sorted_[w[h.s]++] = h;
    }
    for (size_t g = 0; g < touched_.size(); ++g) {
      if (count_[g] < 3) continue;
      chain_group(touched_[g], at[g], at[g + 1], keep_anchors, out);
    }
  }
  int usable(int ia, int ib) const {  // informative minimizers between ordinals
    int n = ib - ia + 1;
    return n - (masked_[ib + 1] - masked_[ia]);
  }

 private:
  struct Hit {
    uint32_t s;
    int i, a, b;
  };
  void chain_group(uint32_t key, size_t lo, size_t hi, bool keep, std::vector<Chain>& out) {
    // Greedy extension of a few open chains; long reads are nearly colinear.
    open_.clear();
    for (size_t x = lo, y = lo; x < hi; ++x) {
      if (x == y) {
        // One minimizer with many copies in this target would bury the true chain under new ones.
        while (y < hi && sorted_[y].i == sorted_[x].i) ++y;
        if (y - x > 8) {
          x = y - 1;
          continue;
        }
      }
      const Hit& h = sorted_[x];
      int best = -1, bd = 1 << 30;
      for (int c = (int)open_.size() - 1, tried = 0; c >= 0 && tried < 32; --c, ++tried) {
        Chain& z = open_[c];
        int da = h.a - z.last.a, db = h.b - z.last.b;
        if (da <= 0 || db <= 0) continue;
        int diff = std::abs(da - db), far = std::min(da, db);
        if (diff > 30 + far / 8 || far > 4 * pr_.min_ov + 2000) continue;
        int cost = diff - 2 * std::min(z.n, 15);
        if (cost < bd) bd = cost, best = c;
      }
      if (best < 0) {
        Chain z;
        z.id = key >> 1;
        z.rev = key & 1;
        z.first = {h.a, h.b};
        z.ia = h.i;
        open_.push_back(std::move(z));
        best = open_.size() - 1;
      }
      Chain& z = open_[best];
      z.last = {h.a, h.b};
      z.ib = h.i;
      ++z.n;
      if (keep) z.anchors.push_back(z.last);
      if (best + 1 != (int)open_.size()) std::swap(open_[best], open_.back());
    }
    int b = -1;
    for (int c = 0; c < (int)open_.size(); ++c)
      if (open_[c].n >= 3 && (b < 0 || open_[c].n > open_[b].n)) b = c;
    if (b >= 0) out.push_back(std::move(open_[b]));
  }
  const MzIndex& ix_;
  const Params& pr_;
  std::vector<uint32_t> slot_, touched_, count_;
  std::vector<int> masked_;
  std::vector<Hit> hits_, sorted_;
  std::vector<Chain> open_;
};

// Reads longest first; a read is kept while its genome region is still shallow.
// Base qualities can be missing or too optimistic, so errors are first calibrated on k-mer depths.
std::vector<uint32_t> select_reads(const ReadStore& rs, std::vector<float>& err, Params& pr) {
  const int k = pr.k;
  uint64_t rate = 1;  // one k-mer in rate is used for depth estimates
  uint32_t med = 0;
  {
    std::vector<uint32_t> l(rs.len);
    std::nth_element(l.begin(), l.begin() + l.size() / 2, l.end());
    med = l[l.size() / 2];
    rate = std::max<uint64_t>(1, std::min<uint64_t>(48, med / 60));
  }
  const uint64_t cells = (uint64_t)1 << (rs.bases / rate > ((uint64_t)1 << 27) ? 30 : 27);
  BigArray<uint8_t> all(cells), kept(cells);
  auto bump = [&](BigArray<uint8_t>& t, uint64_t h) {
    for (uint64_t x : {h & (cells - 1), (h >> 32) & (cells - 1)})
      saturating_inc(&t[x], (uint8_t)250);
  };
  auto depth = [&](const BigArray<uint8_t>& t, uint64_t h) {
    return std::min(t[h & (cells - 1)], t[(h >> 32) & (cells - 1)]);
  };
  auto sampled = [&](size_t r, Codes& s, std::vector<uint64_t>& v) {
    rs.unpack(r, s);
    v.clear();
    const uint64_t mask = ((uint64_t)1 << (2 * k)) - 1;
    uint64_t f = 0, q = 0;
    for (int i = 0; i < (int)s.size(); ++i) {
      f = ((f << 2) | s[i]) & mask;
      q = (q >> 2) | ((uint64_t)(3 - s[i]) << (2 * (k - 1)));
      if (i < k - 1) continue;
      uint64_t h = mix64(std::min(f, q) + 0x77);
      if (rate == 1 || h % rate == 0) v.push_back(mix64(h ^ 0x5bd1e995));
    }
  };
  std::vector<std::vector<uint64_t>> picked(rs.size());
  parallel_blocks(rs.size(), 64, [&](size_t lo, size_t hi, int) {
    Codes s;
    std::vector<uint64_t> v;
    for (size_t r = lo; r < hi; ++r) {
      if ((int)rs.len[r] < pr.min_len) continue;
      sampled(r, s, v);
      for (uint64_t h : v) bump(all, h);
      picked[r] = v;
    }
  });
  std::vector<uint32_t> ord;
  for (uint32_t r = 0; r < rs.size(); ++r)
    if ((int)rs.len[r] >= pr.min_len) ord.push_back(r);
  {
    // In a well covered read the share of k-mers that recur gives its true error rate.
    const size_t step = std::max<size_t>(1, ord.size() / 4000), n = ord.empty() ? 0 : (ord.size() - 1) / step + 1;
    std::vector<float> ratio(n, 0);
    parallel_blocks(n, 16, [&](size_t lo, size_t hi, int) {
      std::vector<int> d;
      for (size_t i = lo; i < hi; ++i) {
        const auto& v = picked[ord[i * step]];
        if (v.size() < 50) continue;
        d.clear();
        for (uint64_t h : v) d.push_back(depth(all, h));
        std::nth_element(d.begin(), d.begin() + d.size() / 10, d.end(), std::greater<int>());
        const int top = d[d.size() / 10];
        if (top < 12) continue;
        size_t good = 0;
        for (int x : d) good += x >= top / 4;
        const double e = 1 - std::pow((double)good / d.size(), 1.0 / k);
        ratio[i] = std::max(1e-3, e / std::max(1e-4f, err[ord[i * step]]));
      }
    });
    ratio.erase(std::remove(ratio.begin(), ratio.end(), 0.0f), ratio.end());
    if (ratio.size() >= 50) {
      std::nth_element(ratio.begin(), ratio.begin() + ratio.size() / 2, ratio.end());
      const float f = ratio[ratio.size() / 2];
      if (f > 1.25f) {  // small deviations are left alone
        LOG("errors are about %.1f times those implied by base qualities", f);
        for (float& e : err) e = std::min(0.25f, e * f);
        pr.err = std::min(0.2, pr.err * f);
      }
    }
  }
  // Rank by length, discounted for poor base quality.
  auto rank = [&](uint32_t r) { return rs.len[r] * std::exp(-8.0 * std::min(0.3f, err[r])); };
  std::vector<float> key(rs.size());
  for (uint32_t r : ord) key[r] = rank(r);
  parallel_sort(ord, [&](uint32_t a, uint32_t b) { return key[a] != key[b] ? key[a] > key[b] : a < b; });
  std::vector<uint8_t> take(rs.size(), 0);
  const size_t rounds = 64, step = std::max<size_t>(1, (ord.size() + rounds - 1) / rounds);
  for (size_t b = 0; b < ord.size(); b += step) {
    size_t e = std::min(ord.size(), b + step);
    parallel_blocks(e - b, 32, [&](size_t lo, size_t hi, int) {
      std::vector<int> d;
      for (size_t i = lo; i < hi; ++i) {
        uint32_t r = ord[b + i];
        const auto& v = picked[r];
        if (v.empty()) continue;
        // Error-free k-mers form the top part of the count distribution; use its middle.
        double ok = std::pow(1.0 - std::min(0.25f, err[r]), k);
        size_t at = std::min(v.size() - 1, (size_t)(0.1 * ok * v.size())), low = std::min(v.size() - 1, (size_t)(0.75 * ok * v.size()));
        d.clear();
        for (uint64_t h : v) d.push_back(depth(all, h));
        std::nth_element(d.begin(), d.begin() + at, d.end(), std::greater<int>());
        if (d[at] < 2) continue;  // hardly any part is covered by another read
        d.clear();
        for (uint64_t h : v) d.push_back(depth(kept, h));
        // Judge by the shallower valid k-mers so that strains sharing sequence keep their own depth.
        std::nth_element(d.begin(), d.begin() + low, d.end(), std::greater<int>());
        // Counts miss k-mers with errors in the other reads.
        if (d[low] < std::max(3.0, pr.depth * std::pow(1.0 - pr.err, k))) take[r] = 1;
      }
    });
    parallel_blocks(e - b, 32, [&](size_t lo, size_t hi, int) {
      for (size_t i = lo; i < hi; ++i) {
        auto& v = picked[ord[b + i]];
        if (take[ord[b + i]])
          for (uint64_t h : v) bump(kept, h);
        std::vector<uint64_t>().swap(v);
      }
    });
  }
  std::vector<uint32_t> sel;
  uint64_t bases = 0;
  for (uint32_t r : ord)
    if (take[r]) sel.push_back(r), bases += rs.len[r];
  LOG("kept %lu of %lu reads (%lu bases)", (unsigned long)sel.size(), (unsigned long)rs.size(), (unsigned long)bases);
  return sel;
}

// Global alignment of short stretches between anchors with votes on the target.
struct Pile {
  std::vector<uint16_t> n;  // 5 counters per position: A C G T gap
  struct Ins {
    uint32_t c, p;
    uint8_t len;
    uint32_t s;
    bool operator<(const Ins& o) const {
      if (c != o.c) return c < o.c;
      if (p != o.p) return p < o.p;
      if (len != o.len) return len < o.len;
      return s < o.s;
    }
  };
};

struct Aligner {
  std::vector<int> d;
  std::vector<uint8_t> tb;
  // Calls m(i, j) for aligned pairs, del(j) for target bases without query base, ins(j, i0, n).
  template <class M, class D, class I>
  bool run(const uint8_t* q, int n, const uint8_t* t, int m, M mat, D del, I ins) {
    if (n == m && memcmp(q, t, n) == 0) {
      for (int i = 0; i < n; ++i) mat(i, i);
      return true;
    }
    if ((int64_t)n * m > 16000000) return false;
    int w = m + 1;
    d.resize(2 * w);
    tb.resize((size_t)(n + 1) * w);
    int *p = d.data(), *c = p + w;
    for (int j = 0; j <= m; ++j) p[j] = j, tb[j] = 2;
    for (int i = 1; i <= n; ++i) {
      uint8_t* b = tb.data() + (size_t)i * w;
      c[0] = i;
      b[0] = 1;
      for (int j = 1; j <= m; ++j) {
        int x = p[j - 1] + (q[i - 1] != t[j - 1]), y = p[j] + 1, z = c[j - 1] + 1;
        int v = x;
        uint8_t o = 0;
        if (y < v) v = y, o = 1;
        if (z < v) v = z, o = 2;
        c[j] = v;
        b[j] = o;
      }
      std::swap(p, c);
    }
    int i = n, j = m;
    while (i > 0 || j > 0) {
      uint8_t o = tb[(size_t)i * w + j];
      if (i > 0 && j > 0 && o == 0) mat(--i, --j);
      else if (i > 0 && (o == 1 || j == 0)) {
        int e = i;
        while (i > 0 && (tb[(size_t)i * w + j] == 1 || j == 0)) --i;
        ins(j, i, e - i);
      } else del(--j);
    }
    return true;
  }
};

uint64_t total_bases(const std::vector<Contig>& c) {
  uint64_t n = 0;
  for (auto& x : c) n += x.seq.size();
  return n;
}

// Re-derives contig bases from read pileups. Also returns how many reads span each
// position (with a margin) so that unsupported joins can be cut.
void consensus(const ReadStore& rs, const std::vector<uint32_t>& sel, std::vector<Contig>& c, const Params& pr0,
               bool split) {
  Params pr = pr0;
  pr.w = std::max(5, std::min(pr0.w, 12));
  pr.max_occ = 500;
  MzIndex ix;
  ix.build(c.size(), pr.k, pr.w, total_bases(c), [&](size_t i, Codes& s) { s = c[i].seq; });
  std::vector<uint64_t> off(c.size() + 1, 0);
  for (size_t i = 0; i < c.size(); ++i) off[i + 1] = off[i] + c[i].seq.size();
  BigArray<uint16_t> n(off.back() * 5);
  std::vector<std::vector<Pile::Ins>> ins(g_threads);
  struct Span {
    uint32_t c;
    int a, b;
  };
  std::vector<std::vector<Span>> spans(g_threads);
  const int margin = std::max(10, pr.hang / 2);
  auto vote = [&](uint64_t p, int b) {
    uint16_t& x = n[p * 5 + b];
    saturating_inc(&x, (uint16_t)60000);
  };
  parallel_blocks(sel.size(), 32, [&](size_t lo, size_t hi, int t) {
    Chainer ch(ix, pr, c.size());
    Codes s;
    std::vector<Mz> m;
    std::vector<Chain> cs;
    Aligner al;
    for (size_t x = lo; x < hi; ++x) {
      rs.unpack(sel[x], s);
      minimizers(s, pr.k, pr.w, m);
      ch.run(m, true, [&](uint32_t id) { return c[id].seq.size(); }, [](uint32_t) { return true; }, cs);
      const Chain* b = nullptr;
      for (auto& z : cs)
        if (!b || z.n > b->n || (z.n == b->n && (z.id < b->id || (z.id == b->id && z.rev < b->rev)))) b = &z;
      if (!b || b->last.a - b->first.a < std::min<int>(pr.min_ov, s.size() / 2)) continue;
      const Codes& T = c[b->id].seq;
      const int L = T.size(), Q = s.size(), k = pr.k;
      const uint64_t o = off[b->id];
      // Work on the contig strand so that gaps in repeats of one base land on the same column.
      std::vector<Anchor> an(b->anchors);
      if (b->rev) {
        s = revcomp(s);
        std::reverse(an.begin(), an.end());
        for (auto& h : an) h.a = Q - k - h.a, h.b = L - k - h.b;
      }
      auto& iv = ins[t];
      auto base = [&](int q, int j) { vote(o + j, s[q]); };
      Anchor prev = an[0];
      for (int i = 0; i < k; ++i) base(prev.a + i, prev.b + i);
      for (size_t i = 1; i < an.size(); ++i) {
        Anchor h = an[i];
        int da = h.a - prev.a, db = h.b - prev.b;
        if (da < k || db < k) {
          if (da != db) continue;  // overlapping anchors on another diagonal
          for (int q = k - da; q < k; ++q) base(h.a + q, h.b + q);
          prev = h;
          continue;
        }
        int qa = prev.a + k, ta = prev.b + k;
        al.run(s.data() + qa, h.a - qa, T.data() + ta, h.b - ta, [&](int q, int j) { base(qa + q, ta + j); },
               [&](int j) { vote(o + ta + j, 4); },
               [&](int j, int q, int len) {
                 if (len > 12 || ta + j <= 0) return;
                 uint32_t v = 0;
                 for (int z = 0; z < len; ++z) v = (v << 2) | s[qa + q + z];
                 iv.push_back({b->id, (uint32_t)(ta + j), (uint8_t)len, v});
               });
        for (int q = 0; q < k; ++q) base(h.a + q, h.b + q);
        prev = h;
      }
      spans[t].push_back({b->id, an[0].b, prev.b + k});
    }
  });
  std::vector<Pile::Ins> all;
  for (auto& v : ins) all.insert(all.end(), v.begin(), v.end()), std::vector<Pile::Ins>().swap(v);
  parallel_sort(all, [](const Pile::Ins& a, const Pile::Ins& b) { return a < b; });
  std::vector<std::vector<std::pair<int, int>>> sp(c.size());
  for (auto& v : spans)
    for (auto& z : v) sp[z.c].push_back({z.a, z.b});
  std::vector<std::vector<Contig>> res(c.size());
  std::atomic<size_t> cuts(0), changed(0);
  parallel_blocks(c.size(), 1, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      const Codes& T = c[i].seq;
      const int L = T.size();
      // Depth of reads reaching over each position.
      std::vector<int> d(L + 1, 0);
      double cov = 0;
      for (auto& z : sp[i]) {
        cov += z.second - z.first;
        int a = z.first <= margin ? 0 : z.first + margin, b = z.second >= L - margin ? L : z.second - margin;
        if (b > a) ++d[a], --d[b];
      }
      cov /= std::max(1, L);
      for (int p = 0, s = 0; p < L; ++p) s += d[p], d[p] = s;
      Pile::Ins key{(uint32_t)i, 0, 0, 0};
      auto it = std::lower_bound(all.begin(), all.end(), key);
      Codes o;
      o.reserve(L + L / 50);
      size_t nc = 0;
      // Two reads joined by an overlap both span its middle, so no spanning read means a bad
      // join; at high depth a lone (possibly chimeric) spanning read is not enough either.
      const int low = !split || cov < 6 ? -1 : cov >= 20 ? std::max(1, (int)(cov * 0.06)) : 0;
      auto emit = [&]() {
        if (!o.empty()) res[i].push_back({std::move(o), (float)cov});
        o = Codes();
      };
      for (int p = 0; p < L; ++p) {
        if (split && d[p] <= low && p > 2 * margin && p < L - 2 * margin) {
          // Cut in the middle of the unsupported stretch.
          int q = p;
          while (q < L - 2 * margin && d[q] <= low) ++q;
          int mid = (p + q) / 2;
          for (; p < mid; ++p) o.push_back(T[p]);
          emit();
          ++cuts;
          for (; p < q; ++p) o.push_back(T[p]);
          if (p >= L) break;
        }
        const uint16_t* v = &n[(off[i] + p) * 5];
        int tot = v[0] + v[1] + v[2] + v[3] + v[4];
        // When most reads insert something before this position, the most frequent variant is taken.
        while (it != all.end() && it->c == i && (int)it->p < p) ++it;
        int bi = 0, any = 0;
        const Pile::Ins* bz = nullptr;
        while (it != all.end() && it->c == i && (int)it->p == p) {
          auto e = it;
          int m = 0;
          while (e != all.end() && !(*it < *e)) ++e, ++m;
          any += m;
          if (m > bi) bi = m, bz = &*it;
          it = e;
        }
        if (bz && tot >= 3 && 2 * any > tot) {
          for (int q = bz->len - 1; q >= 0; --q) o.push_back((bz->s >> (2 * q)) & 3);
          ++nc;
        }
        if (tot < 3) {
          o.push_back(T[p]);
          continue;
        }
        int b = T[p];
        for (int x = 0; x < 5; ++x)
          if (v[x] > v[b]) b = x;
        if (b != T[p]) ++nc;
        if (b < 4) o.push_back(b);
      }
      emit();
      changed += nc;
    }
  });
  std::vector<Contig> out;
  for (auto& r : res)
    for (auto& x : r) out.push_back(std::move(x));
  c.swap(out);
  LOG("consensus: %lu positions changed, %lu contigs split, %lu contigs", (unsigned long)changed.load(),
      (unsigned long)cuts.load(), (unsigned long)c.size());
}

// Trim a repeated end of circular molecules and drop contigs covered by others.
void tidy(std::vector<Contig>& c, const Params& pr0) {
  Params pr = pr0;
  pr.w = std::max(5, std::min(pr0.w, 12));
  pr.max_occ = 200;
  parallel_sort(c, [](const Contig& a, const Contig& b) {
    if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
    return a.seq < b.seq;
  });
  std::atomic<size_t> circ(0);
  parallel_blocks(c.size(), 1, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      Codes& s = c[i].seq;
      const int L = s.size();
      if (L < 4 * pr.min_ov) continue;
      // The start of the contig is searched for near its end.
      int tail = std::max(L / 2, L - 60000);
      Codes t(s.begin() + tail, s.end()), h(s.begin(), s.begin() + std::min(L / 2, 60000));
      std::vector<Mz> mt, mh;
      minimizers(t, pr.k, pr.w, mt);
      minimizers(h, pr.k, pr.w, mh);
      std::sort(mt.begin(), mt.end(), [](const Mz& a, const Mz& b) { return a.h != b.h ? a.h < b.h : a.pos < b.pos; });
      // Votes for the shift that aligns the start with a suffix.
      std::vector<std::pair<int, int>> v;
      for (auto& x : mh) {
        auto it = std::lower_bound(mt.begin(), mt.end(), x, [](const Mz& a, const Mz& b) { return a.h < b.h; });
        int r = 0;
        for (; it != mt.end() && it->h == x.h && r < 8; ++it, ++r)
          if (!((it->pos ^ x.pos) & 1)) v.push_back({(int)(it->pos >> 1) - (int)(x.pos >> 1), (int)(x.pos >> 1)});
      }
      std::sort(v.begin(), v.end());
      int best = 0, bs = 0;
      const int tol = 60;
      for (size_t a = 0, b = 0; a < v.size(); ++a) {
        while (v[a].first - v[b].first > tol) ++b;
        if ((int)(a - b + 1) > best) best = a - b + 1, bs = v[(a + b) / 2].first;
      }
      int ov = (int)t.size() - bs;  // the suffix from bs repeats the prefix
      if (bs <= 0 || ov < std::max(100, pr.min_ov / 4)) continue;
      int expect = 0;
      for (auto& x : mh) expect += (int)(x.pos >> 1) < ov;
      if (best >= 5 && best > 0.35 * expect) {
        s.resize(L - ov);
        ++circ;
      }
    }
  });
  MzIndex ix;
  ix.build(c.size(), pr.k, pr.w, total_bases(c), [&](size_t i, Codes& s) { s = c[i].seq; });
  std::vector<uint8_t> drop(c.size(), 0);
  parallel_blocks(c.size(), 8, [&](size_t lo, size_t hi, int) {
    std::vector<Mz> m;
    std::vector<Chain> cs;
    Chainer ch(ix, pr, c.size());
    for (size_t i = lo; i < hi; ++i) {
      if (c[i].seq.size() > 500000) continue;
      minimizers(c[i].seq, pr.k, pr.w, m);
      ch.run(m, false, [&](uint32_t id) { return c[id].seq.size(); }, [&](uint32_t id) { return id < i; }, cs);
      for (auto& z : cs)
        if (z.last.a - z.first.a > 0.9 * c[i].seq.size() && z.n > 0.7 * m.size()) drop[i] = 1;
    }
  });
  size_t k = 0, nd = 0;
  for (size_t i = 0; i < c.size(); ++i) {
    if (drop[i]) {
      ++nd;
      continue;
    }
    if (k != i) c[k] = std::move(c[i]);
    ++k;
  }
  c.resize(k);
  LOG("tidy: %lu circular ends trimmed, %lu redundant contigs dropped", (unsigned long)circ.load(), (unsigned long)nd);
}
}  // namespace

void assemble_long(const std::vector<Library>& libs, bool accurate, std::vector<Contig>& out) {
  ReadStore rs;
  std::vector<float> err;
  load_long_reads(libs, rs, err);
  std::vector<uint64_t>().swap(rs.qual);
  if (rs.size() == 0) return;
  // Scales follow the data: length at which half of the bases are in longer reads.
  uint32_t n50 = 0;
  {
    std::vector<uint32_t> l(rs.len);
    parallel_sort(l, [](uint32_t a, uint32_t b) { return a > b; });
    uint64_t s = 0;
    for (uint32_t x : l) {
      s += x;
      if (2 * s >= rs.bases) {
        n50 = x;
        break;
      }
    }
  }
  std::vector<float> e2(err);
  std::nth_element(e2.begin(), e2.begin() + e2.size() / 2, e2.end());
  Params pr;
  pr.err = std::min(0.2, std::max(0.0005, (double)e2[e2.size() / 2]));
  pr.min_len = std::max<int>(50, std::min<int>(1000, n50 / 5));
  pr.min_ov = std::max<int>(28, std::min<int>(2000, n50 / 6 + 5));
  pr.hang = std::max<int>(8, std::min<int>(1000, n50 / 12));
  auto tune = [&]() {
    if (accurate) pr.k = 21, pr.w = 24, pr.depth = 40, pr.div_slack = 0.004;
    else if (pr.err < 0.03) pr.k = 19, pr.w = 16, pr.depth = 45, pr.div_slack = 0.012;
    else pr.k = 15, pr.w = 9, pr.depth = 50, pr.div_slack = 0.03;
    pr.w = std::max(3, std::min(pr.w, pr.min_ov / 7));
    if (pr.min_ov < 100) pr.k = 17;
    pr.max_occ = 4 * pr.depth + 60;
  };
  tune();
  LOG("N50 %u, median error %.4f: k=%d w=%d min overlap %d hang %d", n50, pr.err, pr.k, pr.w, pr.min_ov, pr.hang);
  std::vector<uint32_t> sel = select_reads(rs, err, pr);
  tune();  // the error estimate may have changed
  const size_t N = sel.size();
  uint64_t kept_bases = 0;
  for (uint32_t r : sel) kept_bases += rs.len[r];
  // Very large inputs get sparser minimizers so that the index stays within memory.
  pr.w = std::max<int>(pr.w, std::min<uint64_t>(pr.min_ov / 12, 2 * kept_bases / 800000000));
  if (!N) return;

  // All-against-all overlaps, each pair once.
  std::vector<std::vector<Overlap>> tl(g_threads);
  {
    MzIndex ix;
    ix.build(N, pr.k, pr.w, kept_bases, [&](size_t i, Codes& s) { rs.unpack(sel[i], s); });
    LOG("index: %lu minimizers", (unsigned long)ix.v.size());
    std::vector<std::unique_ptr<Chainer>> chs(g_threads);
    parallel_blocks(N, 16, [&](size_t lo, size_t hi, int t) {
      if (!chs[t]) chs[t].reset(new Chainer(ix, pr, N));
      Chainer& ch = *chs[t];
      Codes s;
      std::vector<Mz> m;
      std::vector<Chain> cs;
      for (size_t i = lo; i < hi; ++i) {
        rs.unpack(sel[i], s);
        minimizers(s, pr.k, pr.w, m);
        ch.run(m, false, [&](uint32_t id) { return rs.len[sel[id]]; }, [&](uint32_t id) { return id > i; }, cs);
        for (auto& z : cs) {
          int sa = z.last.a + pr.k - z.first.a, sb = z.last.b + pr.k - z.first.b;
          if (std::min(sa, sb) + 2 * pr.w < pr.min_ov) continue;
          int lb = rs.len[sel[z.id]];
          Overlap o;
          o.a = i;
          o.b = z.id;
          o.as = z.first.a;
          o.ae = z.last.a + pr.k;
          o.rev = z.rev;
          o.bs = z.rev ? lb - (z.last.b + pr.k) : z.first.b;
          o.be = z.rev ? lb - z.first.b : z.last.b + pr.k;
          double f = std::min(1.0, (double)z.n / std::max(1, ch.usable(z.ia, z.ib)));
          o.identity = std::pow(f, 1.0 / (pr.k + 4));  // a window also changes when neighbours change
          tl[t].push_back(o);
        }
      }
    });
  }
  std::vector<Overlap> ov;
  for (auto& v : tl) ov.insert(ov.end(), v.begin(), v.end()), std::vector<Overlap>().swap(v);
  parallel_sort(ov, [](const Overlap& x, const Overlap& y) {
    if (x.a != y.a) return x.a < y.a;
    if (x.b != y.b) return x.b < y.b;
    if (x.rev != y.rev) return x.rev < y.rev;
    if (x.as != y.as) return x.as < y.as;
    if (x.bs != y.bs) return x.bs < y.bs;
    return x.ae != y.ae ? x.ae > y.ae : x.be > y.be;
  });
  LOG("%lu overlaps", (unsigned long)ov.size());

  // Per-read identity limits: overlaps clearly worse than a read's better ones join repeats or strains.
  std::vector<uint32_t> deg(N + 1, 0);
  for (auto& o : ov) ++deg[o.a + 1], ++deg[o.b + 1];
  for (size_t i = 0; i < N; ++i) deg[i + 1] += deg[i];
  std::vector<uint32_t> inc(deg[N]);
  {
    std::vector<uint32_t> w(deg.begin(), deg.end() - 1);
    for (size_t i = 0; i < ov.size(); ++i) inc[w[ov[i].a]++] = i, inc[w[ov[i].b]++] = i;
  }
  std::vector<float> floor_id(N, 0);
  std::vector<int> rb(N, 0), re(N, 0);
  std::vector<uint8_t> bad(ov.size(), 0);
  parallel_blocks(N, 256, [&](size_t lo, size_t hi, int) {
    std::vector<float> v;
    for (size_t i = lo; i < hi; ++i) {
      v.clear();
      for (uint32_t x = deg[i]; x < deg[i + 1]; ++x) v.push_back(ov[inc[x]].identity);
      if (v.size() < 4) continue;
      size_t q = v.size() / 4;
      std::nth_element(v.begin(), v.begin() + q, v.end(), std::greater<float>());
      floor_id[i] = 1 - (1.25f * (1 - v[q]) + (float)pr.div_slack);
    }
  });
  parallel_blocks(ov.size(), 1 << 14, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) bad[i] = ov[i].identity < std::min(floor_id[ov[i].a], floor_id[ov[i].b]);
  });
  // Trim reads to their longest part supported by other reads (removes chimeras and bad ends).
  parallel_blocks(N, 256, [&](size_t lo, size_t hi, int) {
    std::vector<std::pair<int, int>> ev;
    for (size_t i = lo; i < hi; ++i) {
      int L = rs.len[sel[i]], edge = pr.hang / 2;
      auto sweep = [&](int need, int& bs, int& be) {
        int d = 0, s = -1;
        bs = be = 0;
        for (auto& e : ev) {
          int was = d;
          d += e.second;
          if (was < need && d >= need) s = e.first;
          if (was >= need && d < need && e.first - s > be - bs) bs = s, be = e.first;
        }
      };
      ev.clear();
      double cov = 0;
      int clash = 0;
      for (uint32_t x = deg[i]; x < deg[i + 1]; ++x) {
        if (bad[inc[x]]) continue;
        const Overlap& o = ov[inc[x]];
        int s = o.a == i ? o.as : o.bs, e = o.a == i ? o.ae : o.be;
        cov += e - s;
        // The partner disagrees when the match stops although both reads go on.
        const bool isa = o.a == i;
        const int pl = rs.len[sel[isa ? o.b : o.a]], ps = isa ? o.bs : o.as, pe = isa ? o.be : o.ae;
        const int left = o.rev ? pl - pe : ps, right = o.rev ? ps : pl - pe;
        clash += (s > pr.hang && left > pr.hang) || (e < L - pr.hang && right > pr.hang);
        s = s <= pr.hang ? 0 : s + edge;
        e = e >= L - pr.hang ? L : e - edge;
        if (e <= s) continue;
        ev.push_back({s, 1});
        ev.push_back({e, -1});
      }
      std::sort(ev.begin(), ev.end(), [](const std::pair<int, int>& a, const std::pair<int, int>& b) {
        return a.first != b.first ? a.first < b.first : a.second > b.second;
      });
      cov /= L;
      // Thin coverage alone is no reason to cut a read: at low depth it may be the only link.
      if (cov < 12 && clash < 2 && !ev.empty()) rb[i] = 0, re[i] = L;
      else sweep(cov >= 12 ? 3 : cov >= 6 ? 2 : 1, rb[i], re[i]);
    }
  });
  std::vector<uint32_t> len(N);
  size_t trimmed = 0, lost = 0;
  for (size_t i = 0; i < N; ++i) {
    len[i] = re[i] - rb[i];
    if ((int)len[i] < pr.min_ov) ++lost;
    else if (len[i] + pr.hang < rs.len[sel[i]]) ++trimmed;
  }
  LOG("%lu reads trimmed, %lu without support", (unsigned long)trimmed, (unsigned long)lost);
  auto clip = [&](Overlap& o) {
    // Restrict to the kept parts, moving the partner coordinate in proportion.
    double r = (double)(o.be - o.bs) / std::max(1, o.ae - o.as);
    int x = std::max(0, rb[o.a] - o.as), y = std::max(0, o.ae - re[o.a]);
    o.as += x, o.ae -= y;
    if (o.rev) o.be -= x * r, o.bs += y * r;
    else o.bs += x * r, o.be -= y * r;
    x = std::max(0, rb[o.b] - o.bs), y = std::max(0, o.be - re[o.b]);
    o.bs += x, o.be -= y;
    if (o.rev) o.ae -= x / r, o.as += y / r;
    else o.as += x / r, o.ae -= y / r;
    o.as -= rb[o.a], o.ae -= rb[o.a], o.bs -= rb[o.b], o.be -= rb[o.b];
    o.as = std::max(0, o.as), o.bs = std::max(0, o.bs);
    o.ae = std::min<int>(len[o.a], o.ae), o.be = std::min<int>(len[o.b], o.be);
    return o.ae - o.as + 2 * pr.w >= pr.min_ov && o.be - o.bs + 2 * pr.w >= pr.min_ov;
  };
  std::vector<uint8_t> contained(N, 0), type(ov.size(), OV_INTERNAL);
  for (size_t i = 0; i < N; ++i) contained[i] = (int)len[i] < pr.min_ov;
  parallel_blocks(ov.size(), 1 << 14, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      if (bad[i] || (int)len[ov[i].a] < pr.min_ov || (int)len[ov[i].b] < pr.min_ov) continue;
      if (!clip(ov[i])) continue;
      type[i] = classify(ov[i], len[ov[i].a], len[ov[i].b], pr.hang, 0.8f);
      if (type[i] == OV_A_IN_B || type[i] == OV_B_IN_A) {
        // The shorter one goes, so that equal copies cannot eliminate each other in a cycle.
        uint32_t a = ov[i].a, b = ov[i].b;
        uint32_t x = len[a] != len[b] ? (len[a] < len[b] ? a : b) : std::max(a, b);
        __atomic_store_n(&contained[x], 1, __ATOMIC_RELAXED);
      }
    }
  });
  StringGraph sg(len);
  size_t nodes = 0;
  for (size_t i = 0; i < N; ++i)
    if (contained[i]) sg.drop_node(i);
    else ++nodes;
  for (size_t i = 0; i < ov.size(); ++i)
    if ((type[i] == OV_A_TO_B || type[i] == OV_B_TO_A) && !contained[ov[i].a] && !contained[ov[i].b])
      sg.add(ov[i], (OvType)type[i]);
  std::vector<Overlap>().swap(ov);
  sg.finish();
  size_t tr = sg.transitive_reduction(pr.hang), tips = 0, bub = 0, weak = 0;
  tips += sg.clip_tips(3);
  for (int r = 0; r < 4; ++r) {
    bub += sg.pop_bubbles(std::max<int>(1000, 8 * n50));
    weak += sg.drop_short_overlaps(0.4f + 0.1f * r, accurate ? 40.f : 12.f);
    tips += sg.clip_tips(3);
  }
  LOG("string graph: %lu reads, %lu transitive edges, %lu tips, %lu bubble parts, %lu short overlaps removed",
      (unsigned long)nodes, (unsigned long)tr, (unsigned long)tips, (unsigned long)bub, (unsigned long)weak);
  auto paths = sg.unitigs();
  std::vector<Contig> draft(paths.size());
  parallel_blocks(paths.size(), 16, [&](size_t lo, size_t hi, int) {
    Codes s;
    for (size_t i = lo; i < hi; ++i) {
      auto& p = paths[i];
      for (size_t j = 0; j < p.v.size(); ++j) {
        uint32_t r = p.v[j] >> 1;
        rs.unpack(sel[r], s);
        Codes x(s.begin() + rb[r], s.begin() + re[r]);
        if (p.v[j] & 1) x = revcomp(x);
        size_t n = j < p.adv.size() ? std::min<size_t>(p.adv[j], x.size()) : x.size();
        draft[i].seq.insert(draft[i].seq.end(), x.begin(), x.begin() + n);
      }
    }
  });
  LOG("layout: %lu paths", (unsigned long)draft.size());
  consensus(rs, sel, draft, pr, true);
  consensus(rs, sel, draft, pr, false);
  tidy(draft, pr);
  // A contig needs more than one read of support.
  for (auto& c : draft)
    if (c.cov > 1.05f || c.seq.size() > 3 * n50) out.push_back(std::move(c));
}
