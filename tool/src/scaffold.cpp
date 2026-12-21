#include "scaffold.h"

#include "map.h"
#include "strgraph.h"

namespace {
struct EndSeed {
  uint64_t k;
  uint32_t c;
  int32_t p;  // position * 2 + strand
};

const int SEED = 15, MAX_HANG = 40;

// Dovetail overlaps between contig ends, verified without gaps.
std::vector<Overlap> end_overlaps(const std::vector<Contig>& c, int window) {
  uint64_t tot = 0;
  for (auto& x : c) tot += std::min<uint64_t>(x.seq.size(), 2 * window);
  const uint64_t sample = std::max<uint64_t>(1, tot / 60000000);
  std::vector<std::vector<EndSeed>> tl(g_threads);
  parallel_blocks(c.size(), 256, [&](size_t lo, size_t hi, int t) {
    const uint64_t mask = ((uint64_t)1 << (2 * SEED)) - 1;
    for (size_t i = lo; i < hi; ++i) {
      const Codes& s = c[i].seq;
      int n = s.size(), l = 0;
      uint64_t f = 0, r = 0;
      for (int j = 0; j < n; ++j) {
        if (n > 2 * window && j == window) {
          j = n - window;
          l = 0;
        }
        if (s[j] > 3) {
          l = 0;
          continue;
        }
        f = ((f << 2) | s[j]) & mask;
        r = (r >> 2) | ((uint64_t)(3 - s[j]) << (2 * (SEED - 1)));
        if (++l < SEED) continue;
        uint64_t k = std::min(f, r);
        if (sample > 1 && mix64(k) % sample) continue;
        tl[t].push_back({k, (uint32_t)i, (j - SEED + 1) * 2 + (f > r)});
      }
    }
  });
  std::vector<EndSeed> v;
  for (auto& x : tl) v.insert(v.end(), x.begin(), x.end()), std::vector<EndSeed>().swap(x);
  parallel_sort(v, [](const EndSeed& a, const EndSeed& b) {
    if (a.k != b.k) return a.k < b.k;
    if (a.c != b.c) return a.c < b.c;
    return a.p < b.p;
  });
  double ends = 2.0 * c.size();
  int need = std::max(17, (int)std::ceil(std::log(ends * ends) / std::log(4.0)));
  std::vector<std::vector<Overlap>> ol(g_threads);
  std::vector<size_t> cut(1, 0);
  for (size_t i = 0; i < v.size();) {
    size_t j = std::min(v.size(), i + 65536);
    while (j < v.size() && v[j].k == v[j - 1].k) ++j;
    cut.push_back(j);
    i = j;
  }
  parallel_blocks(cut.size() - 1, 1, [&](size_t lo, size_t hi, int t) {
    for (size_t b = lo; b < hi; ++b)
      for (size_t i = cut[b], j; i < cut[b + 1]; i = j) {
        for (j = i + 1; j < cut[b + 1] && v[j].k == v[i].k;) ++j;
        if (j - i < 2 || j - i > 24) continue;
        for (size_t x = i; x < j; ++x)
          for (size_t y = x + 1; y < j; ++y) {
            if (v[x].c == v[y].c) continue;
            const Codes &A = c[v[x].c].seq, &B = c[v[y].c].seq;
            int la = A.size(), lb = B.size(), pa = v[x].p >> 1, pb = v[y].p >> 1;
            bool rev = (v[x].p ^ v[y].p) & 1;
            if (rev) pb = lb - SEED - pb;  // position in the strand that matches A
            int d = pa - pb;               // B starts at d in A's frame
            const int lo = std::max(0, d), hi = std::min(la, d + lb);
            if (hi - lo < need) continue;
            auto eq = [&](int q) { return A[q] == (rev ? 3 - B[lb - 1 - (q - d)] : B[q - d]); };
            // Ungapped extension; a few stray bases at contig ends may stay outside.
            int s = pa, e = pa + SEED, sc = 0, top = 0, mm = 0, tm = 0;
            for (int q = e; q < hi && sc > top - 16; ++q) {
              if (eq(q)) ++sc;
              else sc -= 5, ++tm;
              if (sc > top) top = sc, e = q + 1, mm += tm, tm = 0;
            }
            sc = top = tm = 0;
            for (int q = s - 1; q >= lo && sc > top - 16; --q) {
              if (eq(q)) ++sc;
              else sc -= 5, ++tm;
              if (sc > top) top = sc, s = q, mm += tm, tm = 0;
            }
            const int m = e - s, hang = (s - lo) + (hi - e);
            if (hang > MAX_HANG || (hang > 0 && m < std::max(30, 2 * hang))) continue;
            if (mm > m / 25 + 1 || m - 10 * mm < need) continue;
            Overlap o;
            o.a = v[x].c;
            o.b = v[y].c;
            o.as = s;
            o.ae = e;
            o.rev = rev;
            o.bs = rev ? lb - (e - d) : s - d;
            o.be = rev ? lb - (s - d) : e - d;
            o.identity = 1.0f - (float)mm / m;
            if (!ol[t].empty()) {
              const Overlap& p = ol[t].back();
              if (p.a == o.a && p.b == o.b && p.as == o.as && p.ae == o.ae && p.bs == o.bs && p.rev == o.rev) continue;
            }
            ol[t].push_back(o);
          }
      }
  });
  std::vector<Overlap> r;
  for (auto& x : ol) r.insert(r.end(), x.begin(), x.end());
  parallel_sort(r, [](const Overlap& p, const Overlap& q) {
    if (p.a != q.a) return p.a < q.a;
    if (p.b != q.b) return p.b < q.b;
    if (p.rev != q.rev) return p.rev < q.rev;
    if (p.as != q.as) return p.as < q.as;
    return p.ae != q.ae ? p.ae > q.ae : p.bs < q.bs;  // the longest of these is kept
  });
  r.erase(std::unique(r.begin(), r.end(),
                      [](const Overlap& p, const Overlap& q) {
                        return p.a == q.a && p.b == q.b && p.rev == q.rev && p.as == q.as;
                      }),
          r.end());
  return r;
}

// x ends with a sequence of length len; replace its part after cut by y from tcut on.
void append_overlapping(Codes& x, int len, const Codes& y, int cut, int tcut) {
  x.resize(x.size() - (len - cut));
  x.insert(x.end(), y.begin() + tcut, y.end());
}

// Fills the overlap graph. Short contigs contained in others up to stray ends are dropped.
size_t build_graph(const std::vector<Contig>& c, StringGraph& sg) {
  auto ov = end_overlaps(c, 300);
  std::vector<uint8_t> t(ov.size());
  size_t n = 0;
  for (size_t i = 0; i < ov.size(); ++i) {
    const Overlap& o = ov[i];
    t[i] = classify(o, c[o.a].seq.size(), c[o.b].seq.size(), MAX_HANG, 1);
    uint32_t in = t[i] == OV_A_IN_B ? o.a : t[i] == OV_B_IN_A ? o.b : NONE_;
    if (in != NONE_ && c[in].seq.size() < 500 && !sg.gone(in) && !sg.gone(in == o.a ? o.b : o.a)) sg.drop_node(in), ++n;
  }
  for (size_t i = 0; i < ov.size(); ++i)
    if ((t[i] == OV_A_TO_B || t[i] == OV_B_TO_A) && !sg.gone(ov[i].a) && !sg.gone(ov[i].b)) sg.add(ov[i], (OvType)t[i]);
  sg.finish();
  return n;
}
std::vector<uint32_t> lengths(const std::vector<Contig>& c) {
  std::vector<uint32_t> l;
  for (auto& x : c) l.push_back(x.seq.size());
  return l;
}
}  // namespace

namespace {
const int FLANK = 3000;
double reads_between(const std::vector<int>& s, int a, int b) {
  return std::lower_bound(s.begin(), s.end(), b) - std::lower_bound(s.begin(), s.end(), a);
}
// Flank at the end of an oriented contig.
GenomeModel::Flank end_flank(const GenomeModel& gm, const Contig& c, const std::vector<int>& st, bool at_right) {
  int n = c.seq.size(), a = at_right ? std::max(0, n - FLANK) : 0, b = at_right ? n : std::min(n, FLANK);
  return gm.flank(c.seq, a, b, reads_between(st, a, b));
}
}  // namespace

void place_reads(const ReadStore& rs, std::vector<Contig>& c, std::vector<std::vector<int>>& starts, GenomeModel* gm) {
  const size_t nc = c.size();
  const int ANCHOR = 12;
  struct Hit {
    uint32_t c;
    int a, b;
  };
  std::vector<std::vector<Hit>> hl(g_threads);
  {
    ContigIndex ix(c, 25, 6, 200);
    parallel_blocks(rs.size(), 4096, [&](size_t lo, size_t hi, int t) {
      Codes s;
      for (size_t r = lo; r < hi; ++r) {
        rs.unpack(r, s);
        Placement p = ix.place(s, false, 3, 3);
        if (!p.ok() || p.aligned < 40) continue;
        int a = std::max(0, p.pos);
        hl[t].push_back({p.contig, a, a + p.aligned});
      }
    });
  }
  std::vector<uint64_t> at(nc + 1, 0);
  for (auto& v : hl)
    for (auto& h : v) ++at[h.c + 1];
  for (size_t i = 0; i < nc; ++i) at[i + 1] += at[i];
  std::vector<std::pair<int, int>> iv(at[nc]);
  {
    std::vector<uint64_t> w(at.begin(), at.end() - 1);
    for (auto& v : hl)
      for (auto& h : v) iv[w[h.c]++] = {h.a, h.b};
  }
  hl.clear();
  starts.assign(nc, {});
  parallel_blocks(nc, 64, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      std::sort(iv.begin() + at[i], iv.begin() + at[i + 1]);
      for (uint64_t j = at[i]; j < at[i + 1]; ++j) starts[i].push_back(iv[j].first);
    }
  });
  if (!gm) return;
  const double mean_read = (double)rs.bases / std::max<size_t>(1, rs.size());
  for (size_t i = 0; i < nc; ++i) c[i].cov = starts[i].size() * mean_read / c[i].seq.size();
  gm->fit(c, starts);
  if (!gm->ready()) return;
  const double cut_at = -2.0, mean_len = (double)rs.bases / std::max<size_t>(1, rs.size());
  std::vector<std::vector<int>> cuts(nc);
  std::atomic<size_t> weak(0), ncut(0);
  parallel_blocks(nc, 16, [&](size_t lo, size_t hi, int) {
    std::vector<int> d;
    for (size_t i = lo; i < hi; ++i) {
      int n = c[i].seq.size();
      if (n < 600) continue;
      d.assign(n + 1, 0);
      for (uint64_t j = at[i]; j < at[i + 1]; ++j)
        if (iv[j].second - iv[j].first > 2 * ANCHOR) ++d[iv[j].first + ANCHOR], --d[iv[j].second - ANCHOR];
      for (int p = 0, s = 0; p < n; ++p) s += d[p], d[p] = s;
      int prev = 0;
      for (int p = 250; p < n - 250;) {
        if (d[p] > 1) {
          ++p;
          continue;
        }
        int q = p;
        while (q < n - 250 && d[q] <= 1) ++q;
        ++weak;
        int a = std::max(prev, p - FLANK), b = std::min(n, q + FLANK);
        if (p - a >= 200 && b - q >= 200) {
          double l = reads_between(starts[i], a, p), r = reads_between(starts[i], q, b);
          double s = gm->same(gm->flank(c[i].seq, a, p, l), gm->flank(c[i].seq, q, b, r));
          // Expected number of reads across the junction; at high depth its absence is itself evidence.
          double lam = std::min(l / (p - a), r / (b - q)) * std::max(0.0, mean_len - 2 * ANCHOR);
          s -= std::max(0.0, lam - std::log1p(lam) - 2.5);
          if (s < cut_at) {
            cuts[i].push_back((p + q) / 2);
            prev = (p + q) / 2;
            ++ncut;
          }
        }
        p = q + 1;
      }
    }
  });
  if (ncut.load()) {
    std::vector<Contig> out;
    std::vector<std::vector<int>> st;
    for (size_t i = 0; i < nc; ++i) {
      if (cuts[i].empty()) {
        out.push_back(std::move(c[i]));
        st.push_back(std::move(starts[i]));
        continue;
      }
      cuts[i].push_back(c[i].seq.size());
      int a = 0;
      for (int b : cuts[i]) {
        out.push_back({Codes(c[i].seq.begin() + a, c[i].seq.begin() + b), c[i].cov});
        st.emplace_back();
        for (int x : starts[i])
          if (x >= a && x < b) st.back().push_back(x - a);
        a = b;
      }
    }
    c.swap(out);
    starts.swap(st);
  }
  LOG("join check: %lu stretches held by at most one read, %lu cut", (unsigned long)weak.load(), (unsigned long)ncut.load());
}

namespace {
// Joins free ends that share exactly their last 10 to 16 bases. Such overlaps are too short for
// the graph; they count when the bases carry enough information for the number of ends.
size_t join_short(const std::vector<Contig>& c, StringGraph& sg, const GenomeModel* gm,
                  const std::vector<std::vector<int>>& starts) {
  const double need = 9, weight = 0.5;
  struct End {
    uint64_t key;  // canonical bases * 2 + strand
    uint32_t v;    // oriented contig left at this end
  };
  size_t joined = 0;
  for (int L = 16; L >= 10; --L) {
    std::vector<End> h;
    size_t ends = 0;
    for (uint32_t v = 0; v < sg.e.size(); ++v) {
      if (sg.gone(v >> 1) || sg.degree(v)) continue;
      ++ends;
      const Codes& q = c[v >> 1].seq;
      uint64_t o = 0, r = 0;
      uint64_t tri = 0;  // distinct 3-mers, to skip simple repeats
      bool ok = (int)q.size() > 2 * L;
      for (int i = 0; ok && i < L; ++i) {
        uint8_t b = v & 1 ? 3 - q[L - 1 - i] : q[q.size() - L + i];
        ok = b < 4;
        o = o << 2 | b;
        r |= (uint64_t)(3 - b) << (2 * i);
        if (i > 1) tri |= (uint64_t)1 << (o & 63);
      }
      if (ok && o != r && __builtin_popcountll(tri) > L / 2) h.push_back({std::min(o, r) << 1 | (o < r), v});
    }
    std::sort(h.begin(), h.end(), [](const End& a, const End& b) { return a.key != b.key ? a.key < b.key : a.v < b.v; });
    std::vector<std::pair<uint32_t, uint32_t>> cand;
    for (size_t i = 0, j; i < h.size(); i = j) {
      for (j = i; j < h.size() && h[j].key >> 1 == h[i].key >> 1;) ++j;
      // Exactly two ends, facing each other.
      if (j - i == 2 && h[i].key != h[i + 1].key && h[i].v >> 1 != h[i + 1].v >> 1) cand.push_back({h[i].v, h[i + 1].v ^ 1});
    }
    std::vector<uint8_t> good(cand.size(), 0);
    parallel_blocks(cand.size(), 16, [&](size_t lo, size_t hi, int) {
      for (size_t i = lo; i < hi; ++i) {
        const uint32_t v = cand[i].first, w = cand[i].second;
        const Codes &x = c[v >> 1].seq, &y = c[w >> 1].seq;
        double gc = 1;
        for (uint8_t b : x) gc += b == 1 || b == 2;
        for (uint8_t b : y) gc += b == 1 || b == 2;
        gc = std::min(0.75, std::max(0.25, gc / (x.size() + y.size() + 2)));
        double info = -std::log((double)ends);
        for (int j = 0; j < L; ++j) {
          uint8_t b = v & 1 ? x[j] : x[x.size() - 1 - j];
          info -= std::log((b == 1 || b == 2 ? gc : 1 - gc) / 2);
        }
        if (gm && gm->ready())
          info += weight * std::min(2.0, gm->same(end_flank(*gm, c[v >> 1], starts[v >> 1], !(v & 1)),
                                                  end_flank(*gm, c[w >> 1], starts[w >> 1], w & 1)));
        good[i] = info >= need;
      }
    });
    for (size_t i = 0; i < cand.size(); ++i) {
      if (!good[i]) continue;
      const uint32_t v = cand[i].first, w = cand[i].second;
      const int la = c[v >> 1].seq.size(), lb = c[w >> 1].seq.size();
      Overlap o;
      o.a = v >> 1, o.b = w >> 1;
      o.rev = (v ^ w) & 1;
      o.as = v & 1 ? 0 : la - L, o.ae = o.as + L;
      o.bs = w & 1 ? lb - L : 0, o.be = o.bs + L;
      o.identity = 1;
      sg.add(o, v & 1 ? OV_B_TO_A : OV_A_TO_B);
      ++joined;
    }
  }
  return joined;
}
}  // namespace

void join_overlaps(std::vector<Contig>& c, int k, const GenomeModel* gm, std::vector<std::vector<int>>& starts) {
  size_t before = c.size();
  // Contigs contained in another one with few differences add nothing.
  {
    std::vector<uint8_t> drop(c.size(), 0);
    ContigIndex ix(c, 21, 4, 60);
    parallel_blocks(c.size(), 64, [&](size_t lo, size_t hi, int) {
      for (size_t i = lo; i < hi; ++i) {
        if (c[i].seq.size() < 60) {
          drop[i] = 1;
          continue;
        }
        if (c[i].seq.size() > 1000) continue;
        Placement p = ix.place(c[i].seq, true, 5, 12, (uint32_t)i);
        if (p.ok()) drop[i] = 1;
      }
    });
    size_t m = 0;
    for (size_t i = 0; i < c.size(); ++i)
      if (!drop[i]) {
        if (m != i) c[m] = std::move(c[i]), starts[m] = std::move(starts[i]);
        ++m;
      }
    c.resize(m);
    starts.resize(m);
  }
  size_t kept = c.size();
  StringGraph sg(lengths(c));
  size_t dropped = build_graph(c, sg);
  kept -= dropped;
  size_t tr = sg.transitive_reduction(6);
  if (gm && gm->ready()) {
    // Short exact overlaps of two free ends hardly arise by chance and mark a dip in depth. Long
    // ones that the graph did not use are often repeats, most of all at k - 1 bases and more.
    const int sure_ov = 30;
    const double lim_long = 1.5, lim_deep = 2;
    std::vector<std::vector<uint32_t>> bad(sg.e.size());
    parallel_blocks(sg.e.size(), 256, [&](size_t lo, size_t hi, int) {
      for (size_t v = lo; v < hi; ++v) {
        const SGEdge* x = sg.single(v);
        if (!x || !sg.single(x->to ^ 1) || v > (x->to ^ 1)) continue;
        uint32_t a = v >> 1, b = x->to >> 1;
        if (c[a].seq.size() < 200 || c[b].seq.size() < 200) continue;
        if (x->ov < sure_ov) continue;
        const double lim = x->ov >= k - 1 ? lim_deep : lim_long;
        if (gm->same(end_flank(*gm, c[a], starts[a], !(v & 1)), end_flank(*gm, c[b], starts[b], x->to & 1)) < lim)
          bad[v].push_back(x->to);
      }
    });
    size_t nb = 0;
    for (size_t v = 0; v < bad.size(); ++v)
      for (uint32_t w : bad[v]) sg.del_edge(v, w), ++nb;
    LOG("overlap joins rejected by the genome model: %lu", (unsigned long)nb);
  }
  size_t shorts = join_short(c, sg, gm, starts);
  LOG("%lu joins by overlaps under 17 bases", (unsigned long)shorts);
  auto paths = sg.unitigs();
  std::vector<Contig> out(paths.size());
  parallel_blocks(paths.size(), 256, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      auto& p = paths[i];
      double w = 0, s = 0;
      int prev_len = 0;
      for (size_t j = 0; j < p.v.size(); ++j) {
        Contig& x = c[p.v[j] >> 1];
        const int len = x.seq.size();
        double l = std::max<double>(1, (double)x.seq.size() - k);
        w += l;
        s += l * x.cov;
        if (p.v[j] & 1) x.seq = revcomp(x.seq);
        if (j == 0) out[i].seq = std::move(x.seq);
        else append_overlapping(out[i].seq, prev_len, x.seq, p.cut[j - 1].first, p.cut[j - 1].second);
        prev_len = len;
      }
      out[i].cov = s / w;
    }
  });
  c.swap(out);
  LOG("overlap joining: %lu contigs, %lu after removing contained, %lu transitive edges, %lu after joining",
      (unsigned long)before, (unsigned long)kept, (unsigned long)tr, (unsigned long)c.size());
}

namespace {
struct Link {
  uint32_t a, b;  // oriented: leaving the end of a, entering the start of b
  float gap;
  int n;
  float sd;
};
}  // namespace

void scaffold(const ReadStore& rs, std::vector<Contig>& c, const GenomeModel* gm,
              const std::vector<std::vector<int>>& starts) {
  if (rs.n_pairs < 100) return;
  const size_t nc = c.size();
  ContigIndex ix(c, 25, 4, 100);
  std::vector<Placement> pl(2 * rs.n_pairs);
  parallel_blocks(rs.n_pairs, 1024, [&](size_t lo, size_t hi, int) {
    Codes s;
    for (size_t r = 2 * lo; r < 2 * hi; ++r) {
      rs.unpack(r, s);
      pl[r] = ix.place(s, false, 4, 6);
      if (pl[r].ok() && pl[r].aligned < std::min<int>(40, s.size())) pl[r] = Placement();
    }
  });
  // Insert sizes from pairs inside one contig.
  std::vector<int> ins;
  size_t inverted = 0;
  for (size_t i = 0; i < rs.n_pairs; ++i) {
    const Placement &p = pl[2 * i], &q = pl[2 * i + 1];
    if (!p.ok() || !q.ok() || p.contig != q.contig || p.multi || q.multi) continue;
    if (p.rev == q.rev) {
      ++inverted;
      continue;
    }
    if (c[p.contig].seq.size() < 1500) continue;
    const Placement &f = p.rev ? q : p, &r = p.rev ? p : q;
    int lr = rs.len[p.rev ? 2 * i : 2 * i + 1];
    int d = r.pos + lr - f.pos;
    if (d > 0 && d < 3000) ins.push_back(d);
  }
  if (ins.size() < 50) {
    LOG("scaffolding: too few pairs inside contigs");
    return;
  }
  std::sort(ins.begin(), ins.end());
  double med = ins[ins.size() / 2], mad = 0;
  {
    std::vector<double> dv;
    for (int x : ins) dv.push_back(std::fabs(x - med));
    std::nth_element(dv.begin(), dv.begin() + dv.size() / 2, dv.end());
    mad = dv[dv.size() / 2];
  }
  double mean = 0, sd = 0, cnt = 0;
  double lim = std::max(50.0, 6 * mad);
  for (int x : ins)
    if (std::fabs(x - med) <= lim) mean += x, ++cnt;
  mean /= cnt;
  for (int x : ins)
    if (std::fabs(x - med) <= lim) sd += (x - mean) * (x - mean);
  sd = std::max(10.0, std::sqrt(sd / cnt));
  // Raw links.
  struct Raw {
    uint64_t key;
    float gap;
    bool clean;
  };
  std::vector<Raw> raw;
  size_t cross = 0;
  for (size_t i = 0; i < rs.n_pairs; ++i) {
    const Placement &p = pl[2 * i], &q = pl[2 * i + 1];
    if (!p.ok() || !q.ok() || p.contig == q.contig || p.multi || q.multi) continue;
    ++cross;
    // Read p points out of the end of oriented contig a; q points out of the start of b.
    uint32_t a = 2 * p.contig + p.rev, b = 2 * q.contig + (q.rev ? 0 : 1);
    int La = c[p.contig].seq.size(), Lb = c[q.contig].seq.size(), lp = rs.len[2 * i], lq = rs.len[2 * i + 1];
    int da = p.rev ? p.pos + lp : La - p.pos;
    int db = q.rev ? q.pos + lq : Lb - q.pos;
    // Lone links are trusted only when both reads lie cleanly inside their contigs.
    const int slack = 1000;
    bool clean = p.mism <= 100 && q.mism <= 100 && lp - p.aligned <= slack && lq - q.aligned <= slack;
    float gap = mean - da - db;
    if (gap < -3 * sd - 100 || gap > mean) continue;
    if ((a >> 1) > (b >> 1)) {
      uint32_t t = a ^ 1;
      a = b ^ 1;
      b = t;
    }
    raw.push_back({((uint64_t)a << 32) | b, gap, clean});
  }
  parallel_sort(raw, [](const Raw& x, const Raw& y) { return x.key != y.key ? x.key < y.key : x.gap != y.gap ? x.gap < y.gap : x.clean > y.clean; });
  std::vector<std::vector<Link>> adj(2 * nc);
  size_t bundles = 0, refused = 0;
  const double link1 = 1.5, link2 = 0;
  const int min_links = 1;
  // Overlaps between contigs support single links and fill gaps.
  StringGraph sg(lengths(c));
  build_graph(c, sg);
  auto overlap_of = [&](uint32_t v, uint32_t w) -> const SGEdge* {
    for (auto& x : sg.e[v])
      if (!x.del && x.to == w) return &x;
    return nullptr;
  };
  for (size_t i = 0, j; i < raw.size(); i = j) {
    for (j = i; j < raw.size() && raw[j].key == raw[i].key;) ++j;
    float g = raw[i + (j - i) / 2].gap;
    int n = 0;
    for (size_t x = i; x < j; ++x) n += std::fabs(raw[x].gap - g) <= 4 * sd;
    uint32_t a = raw[i].key >> 32, b = (uint32_t)raw[i].key;
    const SGEdge* o = overlap_of(a, b);
    bool agrees = o && std::fabs(-o->ov - g) <= 4 * sd;
    if (n < min_links && !agrees) continue;
    if (n == 1 && !agrees && !raw[i].clean) continue;
    if (n < 4 && gm && gm->ready()) {
      uint32_t x = a >> 1, y = b >> 1;
      double need = n == 1 ? link1 : link2;
      if (agrees) need -= 2;
      if (gm->same(end_flank(*gm, c[x], starts[x], !(a & 1)), end_flank(*gm, c[y], starts[y], b & 1)) < need) {
        ++refused;
        continue;
      }
    } else if (n == 1) continue;
    ++bundles;
    float e = sd / std::sqrt((float)n);
    if (agrees) g = -o->ov;
    adj[a].push_back({a, b, g, n, e});
    adj[b ^ 1].push_back({b ^ 1, a ^ 1, g, n, e});
  }
  for (auto& v : adj) {
    int mx = 0;
    for (auto& l : v) mx = std::max(mx, l.n);
    v.erase(std::remove_if(v.begin(), v.end(), [&](const Link& l) { return l.n < 0.2 * mx; }), v.end());
    std::sort(v.begin(), v.end(), [](const Link& x, const Link& y) { return x.gap != y.gap ? x.gap < y.gap : x.b < y.b; });
  }
  // The nearest partner is accepted when all others fit behind it.
  std::vector<uint8_t> repeat(nc, 0);
  auto nearest = [&](uint32_t v, bool& conflict) -> const Link* {
    const Link* best = nullptr;
    conflict = false;
    int second = 0;
    for (auto& l : adj[v]) {
      if (repeat[l.b >> 1]) continue;
      if (!best) {
        best = &l;
        continue;
      }
      if (l.gap < best->gap + (float)c[best->b >> 1].seq.size() - 60 - 2 * sd) {
        conflict = true;
        second = std::max(second, l.n);
        if (l.n > best->n) {
          second = std::max(second, best->n);
          best = &l;
        }
      }
    }
    if (conflict && best->n >= 4 * second) conflict = false;
    return best;
  };
  size_t nrep = 0;
  for (int round = 0; round < 2; ++round) {
    std::vector<uint32_t> mark;
    for (uint32_t u = 0; u < nc; ++u) {
      if (repeat[u] || c[u].seq.size() > mean + 200) continue;
      bool x, y;
      nearest(2 * u, x);
      nearest(2 * u + 1, y);
      if (x || y) mark.push_back(u);
    }
    for (uint32_t u : mark) repeat[u] = 1, ++nrep;
    if (mark.empty()) break;
  }
  std::vector<const Link*> nxt(2 * nc, nullptr);
  size_t joins = 0;
  for (uint32_t v = 0; v < 2 * nc; ++v) {
    if (repeat[v >> 1]) continue;
    bool x, y;
    const Link* l = nearest(v, x);
    if (!l || x || (l->b >> 1) == (v >> 1) || sg.gone(v >> 1) || sg.gone(l->b >> 1)) continue;
    const Link* m = nearest(l->b ^ 1, y);
    if (!m || y || m->b != (v ^ 1)) continue;
    nxt[v] = l;
    ++joins;
  }
  // Sequence between a and b through overlapping contigs whose length suits the gap.
  size_t filled = 0, overlapped = 0, gaps = 0;
  auto fill = [&](uint32_t a, uint32_t b, float gap, float err, Codes& s) {
    const Codes B = b & 1 ? revcomp(c[b >> 1].seq) : c[b >> 1].seq;
    if (const SGEdge* o = overlap_of(a, b))
      if (std::fabs(-o->ov - gap) <= 4 * err + 30) {
        append_overlapping(s, c[a >> 1].seq.size(), B, o->cut, o->tcut);
        ++overlapped;
        return;
      }
    // Depth-first search over at most four intermediate contigs.
    struct Step {
      std::vector<std::pair<uint32_t, const SGEdge*>> p;
      int len;  // bases between the end of a and the end of the last contig
    };
    std::vector<Step> st(1), hit;
    st[0].p.push_back({a, nullptr});
    st[0].len = 0;
    int budget = 2000;
    while (!st.empty() && budget-- > 0) {
      Step z = std::move(st.back());
      st.pop_back();
      for (auto& x : sg.e[z.p.back().first]) {
        if (x.del) continue;
        if (x.to == b) {
          int g = z.len - x.ov;
          if (std::fabs(g - gap) <= 4 * err + 30 && z.p.size() > 1) {
            Step h = z;
            h.p.push_back({b, &x});
            h.len = g;
            hit.push_back(std::move(h));
          }
          continue;
        }
        int l = z.len - x.ov + (int)c[x.to >> 1].seq.size();
        if (z.p.size() > 4 || l > gap + 4 * err + 400) continue;
        Step h = z;
        h.p.push_back({x.to, &x});
        h.len = l;
        st.push_back(std::move(h));
      }
    }
    if (!hit.empty()) {
      size_t bi = 0;
      for (size_t i = 1; i < hit.size(); ++i)
        if (std::fabs(hit[i].len - gap) < std::fabs(hit[bi].len - gap)) bi = i;
      for (size_t i = 1; i < hit[bi].p.size(); ++i) {
        uint32_t w = hit[bi].p[i].first;
        const SGEdge* x = hit[bi].p[i].second;
        append_overlapping(s, c[hit[bi].p[i - 1].first >> 1].seq.size(), w & 1 ? revcomp(c[w >> 1].seq) : c[w >> 1].seq,
                           x->cut, x->tcut);
      }
      ++filled;
      return;
    }
    // Short end match at the expected distance.
    int n = s.size(), bo = 0;
    for (int o = std::min(60, (int)(-gap + 3 * err + 10)); o >= std::max(9, (int)(-gap - 3 * err)) && o <= n && o <= (int)B.size(); --o)
      if (std::equal(B.begin(), B.begin() + o, s.end() - o)) {
        bo = o;
        break;
      }
    if (bo) {
      s.insert(s.end(), B.begin() + bo, B.end());
      ++overlapped;
      return;
    }
    s.insert(s.end(), std::max(10, (int)std::lround(gap)), 4);
    s.insert(s.end(), B.begin(), B.end());
    ++gaps;
  };
  std::vector<uint8_t> used(nc, 0);
  std::vector<Contig> out;
  for (int pass = 0; pass < 2; ++pass)
    for (uint32_t u = 0; u < nc; ++u) {
      if (used[u] || sg.gone(u)) continue;
      uint32_t s = NONE_;
      if (pass || !nxt[2 * u + 1]) s = 2 * u;
      else if (!nxt[2 * u]) s = 2 * u + 1;
      if (s == NONE_) continue;
      Contig z;
      double w = 0, cv = 0;
      uint32_t v = s;
      z.seq = v & 1 ? revcomp(c[v >> 1].seq) : c[v >> 1].seq;
      for (;;) {
        used[v >> 1] = 1;
        w += c[v >> 1].seq.size();
        cv += (double)c[v >> 1].seq.size() * c[v >> 1].cov;
        const Link* l = nxt[v];
        if (!l || used[l->b >> 1]) break;
        fill(v, l->b, l->gap, std::max(l->sd, 8.0f), z.seq);
        v = l->b;
      }
      z.cov = cv / w;
      out.push_back(std::move(z));
    }
  c.swap(out);
  LOG("pairs inside contigs: %lu proper, %lu inverted", (unsigned long)ins.size(), (unsigned long)inverted);
  LOG("scaffolding: insert %.0f +- %.0f, %lu cross links, %lu bundles (%lu refused), %lu repeats, %lu joins (%lu overlaps, %lu filled, %lu gaps)",
      mean, sd, (unsigned long)cross, (unsigned long)bundles, (unsigned long)refused, (unsigned long)nrep, (unsigned long)joins / 2,
      (unsigned long)overlapped, (unsigned long)filled, (unsigned long)gaps);
}
