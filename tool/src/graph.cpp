#include "graph.h"

void UGraph::cut(uint32_t v, uint32_t w) {
  for (auto& x : out[v])
    if (x == w) x = NONE;
  for (auto& x : out[w ^ 1])
    if (x == (v ^ 1)) x = NONE;
}

void UGraph::remove(uint32_t u) {
  for (uint32_t v = 2 * u; v < 2 * u + 2; ++v)
    for (uint32_t w : std::array<uint32_t, 4>(out[v]))
      if (w != NONE) cut(v, w);
  dead[u] = 1;
}

void UGraph::compact() {
  const size_t n = size();
  auto next = [&](uint32_t v) -> uint32_t {
    if (deg(v) != 1) return NONE;
    uint32_t w = only(v);
    if ((w >> 1) == (v >> 1) || deg(w ^ 1) != 1) return NONE;
    return w;
  };
  std::vector<uint8_t> seen(n, 0);
  typedef std::vector<uint32_t> Chain;
  const size_t B = 4096;
  std::vector<std::vector<Chain>> found((n + B - 1) / B + 1);
  parallel_blocks(n, B, [&](size_t lo, size_t hi, int) {
    auto& f = found[lo / B];
    for (size_t u = lo; u < hi; ++u) {
      if (dead[u]) continue;
      for (int o = 0; o < 2; ++o) {
        uint32_t v = 2 * u + o;
        if (next(v ^ 1) != NONE) continue;
        Chain c(1, v);
        for (uint32_t w = next(v); w != NONE; w = next(w)) c.push_back(w);
        for (uint32_t w : c) __atomic_store_n(&seen[w >> 1], 1, __ATOMIC_RELAXED);
        if (v <= (c.back() ^ 1)) f.push_back(std::move(c));
      }
    }
  });
  std::vector<uint8_t> ring_flag;
  size_t linear = 0;
  for (auto& f : found) linear += f.size();
  for (size_t u = 0; u < n; ++u) {
    if (dead[u] || seen[u]) continue;
    Chain c;
    for (uint32_t w = 2 * u; w != NONE && !seen[w >> 1]; w = next(w)) {
      seen[w >> 1] = 1;
      c.push_back(w);
    }
    found.back().push_back(std::move(c));
  }
  std::vector<Chain> ch;
  for (auto& f : found) std::move(f.begin(), f.end(), std::back_inserter(ch));
  UGraph g;
  g.k = k;
  size_t m = ch.size();
  g.seq.resize(m);
  g.cov.resize(m);
  g.dead.assign(m, 0);
  g.circular.assign(m, 0);
  g.out.assign(2 * m, {NONE, NONE, NONE, NONE});
  std::vector<uint32_t> head(2 * n, NONE);
  for (size_t i = 0; i < m; ++i) {
    head[ch[i].front()] = 2 * i;
    head[ch[i].back() ^ 1] = 2 * i + 1;
  }
  parallel_blocks(m, 1024, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      const Chain& c = ch[i];
      if (c.size() == 1) {
        g.seq[i] = c[0] & 1 ? revcomp(seq[c[0] >> 1]) : std::move(seq[c[0] >> 1]);
        g.cov[i] = cov[c[0] >> 1];
      } else {
        double s = 0, w = 0;
        Codes q;
        for (uint32_t v : c) {
          double nk = kmers(v >> 1);
          s += nk * cov[v >> 1];
          w += nk;
          Codes x = oriented(v);
          q.insert(q.end(), x.begin() + (q.empty() ? 0 : k - 1), x.end());
        }
        g.seq[i] = std::move(q);
        g.cov[i] = s / w;
      }
      g.circular[i] = i >= linear || (c.size() == 1 && circular[c[0] >> 1]);
      for (int b = 0; b < 4; ++b) {
        uint32_t x = out[c.back()][b], y = out[c.front() ^ 1][b];
        g.out[2 * i][b] = x == NONE ? NONE : head[x];
        g.out[2 * i + 1][b] = y == NONE ? NONE : head[y];
      }
    }
  });
  *this = std::move(g);
}

namespace {
typedef std::vector<uint32_t> Ids;

template <class F>
size_t mark_and_remove(UGraph& g, F pick) {
  std::vector<uint8_t> m(g.size(), 0);
  parallel_blocks(g.size(), 4096, [&](size_t lo, size_t hi, int) {
    for (size_t u = lo; u < hi; ++u)
      if (!g.dead[u]) m[u] = pick((uint32_t)u);
  });
  size_t n = 0;
  for (size_t u = 0; u < g.size(); ++u)
    if (m[u]) g.remove(u), ++n;
  return n;
}

// True when a should win over b.
bool stronger(const UGraph& g, uint32_t a, uint32_t b) {
  if (g.cov[a] != g.cov[b]) return g.cov[a] > g.cov[b];
  if (g.seq[a].size() != g.seq[b].size()) return g.seq[a].size() > g.seq[b].size();
  return a < b;
}

size_t clip_tips(UGraph& g, int max_kmers, double ratio) {
  return mark_and_remove(g, [&](uint32_t u) -> bool {
    int d0 = g.deg(2 * u), d1 = g.deg(2 * u + 1);
    if ((d0 == 0) == (d1 == 0)) return false;
    int nk = g.kmers(u);
    if (nk > 3 * max_kmers) return false;
    uint32_t v = d0 ? 2 * u : 2 * u + 1;
    for (uint32_t w : g.out[v]) {
      if (w == NONE) continue;
      bool beaten = false;
      for (uint32_t x : g.out[w ^ 1]) {
        if (x == NONE || (x >> 1) == u) continue;
        uint32_t a = x >> 1;
        if (nk <= max_kmers ? (ratio <= 1 ? stronger(g, a, u) : g.cov[a] >= ratio * g.cov[u]) : g.cov[a] > 5 * g.cov[u]) beaten = true;
      }
      if (!beaten) return false;
    }
    return true;
  });
}

// Edit distance of a and b within a band, or limit+1.
int banded_edit(const uint8_t* a, int n, const uint8_t* b, int m, int limit) {
  if (std::abs(n - m) > limit) return limit + 1;
  int w = 2 * limit + 1;
  std::vector<int> d(w + 2, limit + 1), e(w + 2, limit + 1);
  for (int j = 0; j <= limit; ++j) d[j + limit] = j;
  for (int i = 1; i <= n; ++i) {
    int best = limit + 1;
    for (int z = 0; z < w; ++z) {
      int j = i + z - limit, v = limit + 1;
      if (j < 0 || j > m) {
        e[z] = v;
        continue;
      }
      if (j == 0) v = i;
      else {
        v = d[z] + (a[i - 1] != b[j - 1]);
        if (z) v = std::min(v, e[z - 1] + 1);
      }
      if (z + 1 < w) v = std::min(v, d[z + 1] + 1);
      e[z] = v;
      best = std::min(best, v);
    }
    std::swap(d, e);
    if (best > limit) return limit + 1;
  }
  return std::min(limit + 1, d[m - n + limit]);
}

size_t pop_bubbles(UGraph& g, int max_len, double ratio) {
  return mark_and_remove(g, [&](uint32_t u) -> bool {
    if (g.deg(2 * u) != 1 || g.deg(2 * u + 1) != 1) return false;
    int nk = g.kmers(u);
    if (nk > max_len) return false;
    uint32_t z = g.only(2 * u), y = g.only(2 * u + 1) ^ 1;  // y -> u -> z
    if ((y >> 1) == u || (z >> 1) == u) return false;
    for (uint32_t x : g.out[y]) {
      if (x == NONE || (x >> 1) == u) continue;
      if (g.deg(x) != 1 || g.deg(x ^ 1) != 1 || g.only(x) != z) continue;
      if (!stronger(g, x >> 1, u) || g.cov[x >> 1] < ratio * g.cov[u]) continue;
      int nx = g.kmers(x >> 1);
      if (std::abs(nx - nk) > std::max(4, nk / 10)) continue;
      if (nk <= g.k + 5 && nx <= g.k + 5) return true;
      Codes a = g.oriented(2 * u), b = g.oriented(x);
      int lim = std::max(4, (int)a.size() / 14);
      if (banded_edit(a.data(), a.size(), b.data(), b.size(), lim) <= lim) return true;
    }
    return false;
  });
}

// Short connections that are weak against the paths they compete with on both sides.
// A read made of two unrelated pieces leaves exactly such a bridge of at most k k-mers.
size_t drop_weak_links(UGraph& g, int max_kmers, float ratio, double bridge) {
  return mark_and_remove(g, [&](uint32_t u) -> bool {
    int nk = g.kmers(u);
    if (nk > max_kmers) return false;
    float side[2] = {0, 0}, alt[2] = {1e9f, 1e9f};
    for (int o = 0; o < 2; ++o)
      for (uint32_t w : g.out[2 * u + o]) {
        if (w == NONE) continue;
        side[o] = std::max(side[o], g.cov[w >> 1]);
        float a = 0;
        for (uint32_t x : g.out[w ^ 1])
          if (x != NONE && (x >> 1) != u) a = std::max(a, g.cov[x >> 1]);
        if (a == 0) return false;  // removal would break a path
        alt[o] = std::min(alt[o], a);
      }
    if (side[0] == 0 || side[1] == 0) return false;
    if (g.cov[u] < ratio * std::min(side[0], side[1])) return true;
    return nk <= g.k && g.cov[u] < 2 && g.cov[u] * bridge <= std::min(alt[0], alt[1]);
  });
}
}  // namespace

void clean_graph(UGraph& g, const CleanOptions& opt) {
  const double tr = opt.final_round ? 1 : 2.5;
  const double br = opt.final_round ? 1 : 2;
  size_t before = g.size(), tips = 0, bub = 0, weak = 0;
  for (int lim = 2; lim < g.k; lim *= 2) {
    size_t t = clip_tips(g, lim, tr);
    tips += t;
    if (t) g.compact();
  }
  for (int round = 0; round < 8; ++round) {
    size_t a = clip_tips(g, g.k, tr);
    if (a) g.compact();
    size_t b = pop_bubbles(g, std::max(200, 3 * g.k), br);
    if (b) g.compact();
    size_t c = drop_weak_links(g, 2 * g.k, 0.12f, 0.9);
    if (c) g.compact();
    tips += a;
    bub += b;
    weak += c;
    if (a + b + c == 0) break;
  }
  LOG("  graph: %lu unitigs -> %lu (tips %lu, bubbles %lu, weak links %lu)", (unsigned long)before,
      (unsigned long)g.size(), (unsigned long)tips, (unsigned long)bub, (unsigned long)weak);
}
