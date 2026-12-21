// Short-read assembly: multi-k de Bruijn graph, then mate-based scaffolding.
#include <malloc.h>

#include "dbg.h"
#include "map.h"
#include "scaffold.h"
#include "short.h"

namespace {
void report(const char* tag, const std::vector<Contig>& c) {
  if (!g_verbose) return;
  std::vector<size_t> l;
  size_t t = 0;
  for (auto& x : c)
    if (x.seq.size() >= 500) l.push_back(x.seq.size()), t += x.seq.size();
  std::sort(l.rbegin(), l.rend());
  size_t a = 0, n50 = 0;
  for (size_t x : l) {
    a += x;
    if (2 * a >= t) {
      n50 = x;
      break;
    }
  }
  LOG("  %s: %lu contigs >=500 bp, %lu bp, N50 %lu, longest %lu", tag, (unsigned long)l.size(), (unsigned long)t,
      (unsigned long)n50, (unsigned long)(l.empty() ? 0 : l[0]));
}
// A closed circle carries its first bases again at the end; keep one copy.
size_t open_circles(std::vector<Contig>& c) {
  std::atomic<size_t> n(0);
  parallel_blocks(c.size(), 64, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      Codes& s = c[i].seq;
      const size_t W = 40, MAXOV = 400;
      if (s.size() < 1000) continue;
      size_t from = std::max(s.size() / 2, s.size() - MAXOV);
      for (size_t p = from; p + W <= s.size(); ++p)
        if (std::equal(s.begin() + p, s.end(), s.begin())) {
          s.resize(p);
          ++n;
          break;
        }
    }
  });
  return n;
}
// Reads lying inside one contig carry no further graph information.
void retire_reads(const ReadStore& rs, const std::vector<Contig>& contigs, int seed, std::vector<uint8_t>& active) {
  ContigIndex ix(contigs, seed, 12, 100);
  std::atomic<uint64_t> left(0);
  parallel_blocks(rs.size(), 4096, [&](size_t lo, size_t hi, int) {
    Codes s;
    uint64_t l = 0;
    for (size_t r = lo; r < hi; ++r) {
      if (!active[r]) continue;
      rs.unpack(r, s);
      if (ix.place(s, true, 3, 3).ok()) active[r] = 0;
      else ++l;
    }
    left += l;
  });
  LOG("  %lu reads stay active", (unsigned long)left.load());
}
// A larger k pays off only with depth to spare and enough fragments longer than k.
bool deep_enough(const ReadStore& rs, const std::vector<Contig>& c, int k, double scale) {
  double bp = 0, cv = 0;
  for (auto& x : c)
    if (x.seq.size() >= 1000) bp += x.seq.size(), cv += x.cov * x.seq.size();
  uint64_t longer = 0;
  for (uint32_t l : rs.len) longer += (int)l > k + 15;
  return bp > 0 && cv / bp * scale >= 20 && longer * 4 > rs.size();
}
}  // namespace

void assemble_short(const std::vector<Library>& libs, std::vector<Contig>& out) {
  ReadStore rs;
  std::vector<Contig> contigs;
  load_short_reads(libs, rs);
  if (rs.size() == 0) return;
  const int k0 = 21;
  uint32_t longest = 0;
  for (uint32_t l : rs.len) longest = std::max(longest, l);
  std::vector<int> ks;
  {
    // The largest k follows the sequenced read length, not the merged fragments.
    std::vector<uint32_t> l(rs.len);
    std::nth_element(l.begin(), l.begin() + l.size() * 4 / 5, l.end());
    uint32_t typical = rs.n_pairs ? rs.len[0] : l[l.size() * 4 / 5];
    for (size_t i = 0; i < std::min<size_t>(2 * rs.n_pairs, 2000); ++i) typical = std::max(typical, rs.len[i]);
    int top = std::max(k0, std::min(211, (int)(typical * 0.85) | 1));
    for (int k : {21, 35, 63, 127})
      if (k < top - 12) ks.push_back(k);
    ks.push_back(top >= 119 && top <= 139 ? 127 : top);
  }
  ks.erase(ks.begin(), std::upper_bound(ks.begin(), ks.end(), k0));
  ks.insert(ks.begin(), k0);
  UGraph g;
  int prev = 0;
  std::vector<uint8_t> active(rs.size(), 1);
  // Number of k-mers the reads hold at size k; k-mer depth shrinks with it.
  auto yield = [&](int k) {
    uint64_t n = 0;
    for (uint32_t l : rs.len) n += (int)l >= k ? l - k + 1 : 0;
    return (double)std::max<uint64_t>(1, n);
  };
  double base_yield = 0;
  for (size_t ki = 0; ki < ks.size(); ++ki) {
    const int k = ks[ki];
    if (prev) {
      const float f = yield(k) / yield(prev);
      const float FLOOR = 14;  // shallow contigs keep their depth: it guards against lone reads
      for (auto& c : contigs) c.cov = c.cov * f >= FLOOR ? c.cov * f : std::min(c.cov, FLOOR);
    }
    if (!prev) base_yield = yield(k);
    if (k > (int)longest) break;
    CountInput in;
    in.reads = &rs;
    in.active = &active;
    in.mask_k = k0;
    in.contigs = prev ? &contigs : nullptr;
    in.prev_k = prev;
    if (k == k0) {
      KTable<1> tab(k0);
      std::vector<Piece> none;
      in.active = nullptr;
      in.use_trusted = false;
      count_kmers<1>(in, k0, tab, none);
      std::vector<uint8_t> todo(rs.size(), 1);
      for (int c = 3; c >= 0; --c) correct_reads(rs, tab, k0, c, todo);
      std::vector<uint64_t>().swap(rs.qual);
      build_unitigs<1>(tab, nullptr, none, g);
    } else make_graph(in, k, g);
    CleanOptions opt;
    opt.final_round = ki + 1 == ks.size();
    if (opt.final_round && k < 160 && deep_enough(rs, contigs, k + 48, base_yield / yield(k))) {
      ks.push_back((k + 48) | 1);
      opt.final_round = false;
    }
    clean_graph(g, opt);
    contigs.clear();
    for (size_t u = 0; u < g.size(); ++u) contigs.push_back({g.seq[u], g.cov[u]});
    prev = k;
    retire_reads(rs, contigs, std::min(k, 31), active);
    report(("k=" + std::to_string(k)).c_str(), contigs);
  }
  std::vector<Contig> keep;
  for (auto& c : contigs)
    if (c.seq.size() >= 60) keep.push_back(std::move(c));
  contigs.swap(keep);
  LOG("%lu circular contigs", (unsigned long)open_circles(contigs));
  GenomeModel gm;
  std::vector<std::vector<int>> starts;
  place_reads(rs, contigs, starts, &gm);
  report("checked", contigs);
  join_overlaps(contigs, prev, &gm, starts);
  report("joined", contigs);
  place_reads(rs, contigs, starts, nullptr);
  scaffold(rs, contigs, &gm, starts);
  report("scaffolds", contigs);
  out.swap(contigs);
}
