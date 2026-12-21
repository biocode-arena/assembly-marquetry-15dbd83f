#include "map.h"

namespace {
template <class F>
void seeds(const uint8_t* s, int n, int k, int sample, F f) {
  uint64_t a = 0, b = 0, mask = k == 32 ? ~(uint64_t)0 : ((uint64_t)1 << (2 * k)) - 1;
  int l = 0;
  for (int i = 0; i < n; ++i) {
    if (s[i] > 3) {
      l = 0;
      a = b = 0;
      continue;
    }
    a = ((a << 2) | s[i]) & mask;
    b = (b >> 2) | ((uint64_t)(3 - s[i]) << (2 * (k - 1)));
    if (++l < k) continue;
    uint64_t c = std::min(a, b), h = mix64(c + 0x1234567);
    if (h % sample == 0)
      if (!f(c, h, i - k + 1, a > b)) return;
  }
}
}  // namespace

ContigIndex::ContigIndex(const std::vector<Contig>& c, int seed, int sample, int min_len)
    : c_(c), s_(seed), sample_(sample) {
  uint64_t tot = 0;
  for (auto& x : c)
    if ((int)x.seq.size() >= min_len) tot += x.seq.size();
  cap_ = tot * 2 / sample + 1024;
  key_.reset(cap_);
  cid_.reset(cap_);
  pos_.reset(cap_);
  parallel_blocks(c.size(), 256, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      if ((int)c[i].seq.size() < min_len) continue;
      seeds(c[i].seq.data(), c[i].seq.size(), s_, sample_, [&](uint64_t v, uint64_t h, int p, bool r) {
        uint64_t x = range_reduce(mix64(h), cap_);
        for (;;) {
          uint64_t e = 0;
          if (__atomic_compare_exchange_n(&key_[x], &e, v + 1, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) break;
          if (++x == cap_) x = 0;
        }
        cid_[x] = i;
        pos_[x] = (uint32_t)p * 2 + r;
        return true;
      });
    }
  });
}

Placement ContigIndex::place(const Codes& read, bool full, int pct, int max_tries, uint32_t skip) const {
  Placement best;
  int n = read.size(), tries = 0;
  Codes rc;
  int best_score = -1;
  seeds(read.data(), n, s_, sample_, [&](uint64_t v, uint64_t h, int p, bool r) {
    uint64_t x = range_reduce(mix64(h), cap_);
    // The eight first occurrences by coordinate; table order depends on the threads.
    std::pair<uint32_t, uint32_t> hit[8];
    int hits = 0;
    for (; key_[x]; x = x + 1 == cap_ ? 0 : x + 1) {
      if (key_[x] != v + 1 || cid_[x] == skip) continue;
      std::pair<uint32_t, uint32_t> now(cid_[x], pos_[x]);
      if (hits == 8 && !(now < hit[7])) continue;
      int at = hits < 8 ? hits++ : 7;
      for (; at > 0 && now < hit[at - 1]; --at) hit[at] = hit[at - 1];
      hit[at] = now;
    }
    for (int j = 0; j < hits; ++j) {
      uint32_t c = hit[j].first;
      int cp = hit[j].second >> 1;
      bool rev = (hit[j].second & 1) != r;
      int start = rev ? cp - (n - s_ - p) : cp - p;
      if (best.ok() && best.contig == c && best.pos == start && best.rev == rev) continue;
      const Codes& t = c_[c].seq;
      int a = std::max(0, -start), b = std::min(n, (int)t.size() - start);
      if (full && (a > 0 || b < n)) continue;
      // Of two equal sequences the later one is redundant.
      if (skip != 0xffffffffu && (int)t.size() == n && c > skip) continue;
      if (skip != 0xffffffffu && (int)t.size() < n) continue;
      if (rev && rc.empty()) rc = revcomp(read);
      const uint8_t *q = (rev ? rc.data() : read.data()) + a, *u = t.data() + start + a;
      int m = b - a, mm = 0;
      for (int i = 0; i < m; ++i) mm += q[i] != u[i];
      if (mm * 100 > m * pct) continue;
      int sc = m - 6 * mm;
      // Ties resolve on contig coordinates so the result does not depend on insertion order.
      bool win = sc > best_score;
      if (sc == best_score && best.ok()) {
        best.multi = true;
        bool less = c != best.contig ? c < best.contig : start != best.pos ? start < best.pos : rev < best.rev;
        if (less) {
          best.contig = c, best.pos = start, best.rev = rev, best.mism = mm, best.aligned = m;
        }
      } else if (win) {
        best_score = sc;
        best = Placement{c, start, rev, mm, m, false};
      }
    }
    if (hits) ++tries;
    return !(tries >= max_tries && (best.ok() || tries >= 3 * max_tries));
  });
  return best;
}
