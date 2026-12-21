#include "compo.h"

namespace {
void count5(const Codes& s, int a, int b, std::vector<float>& n) {
  n.assign(GenomeModel::NC, 0);
  int f = 0, r = 0, l = 0;
  for (int i = a; i < b; ++i) {
    if (s[i] > 3) {
      l = 0;
      continue;
    }
    f = ((f << 2) | s[i]) & 1023;
    r = (r >> 2) | ((3 - s[i]) << 8);
    if (++l >= 5) n[f] += 0.5f, n[r] += 0.5f;
  }
}
double lse(const std::vector<double>& v) {
  double m = *std::max_element(v.begin(), v.end()), s = 0;
  for (double x : v) s += std::exp(x - m);
  return m + std::log(s);
}
struct Rng {  // fixed-seed generator so that results are reproducible
  uint64_t s = 0x1234567;
  uint64_t next() { return mix64(s += 0x9e3779b97f4a7c15ULL); }
  size_t below(size_t n) { return range_reduce(next(), n); }
};
}  // namespace

GenomeModel::Flank GenomeModel::flank(const Codes& s, int a, int b, double reads) const {
  Flank f;
  std::vector<float> n;
  a = std::max(a, 0);
  b = std::min<int>(b, s.size());
  count5(s, a, b, n);
  f.ll.resize(k_);
  for (int k = 0; k < k_; ++k) {
    float x = 0;
    const float* p = logp_[k].data();
    for (int i = 0; i < NC; ++i) x += n[i] * p[i];
    f.ll[k] = x;
  }
  f.reads = reads;
  f.len = std::max(1, b - a);
  f.dl.resize(rate_.size());
  const double R = 12;  // extra-Poisson spread
  for (size_t j = 0; j < rate_.size(); ++j) {
    double mu = std::max(1e-9, rate_[j] * f.len);
    f.dl[j] = std::lgamma(reads + R) - std::lgamma(R) - std::lgamma(reads + 1) + R * std::log(R / (R + mu)) +
              reads * std::log(mu / (R + mu));
  }
  return f;
}

void GenomeModel::raw(const Flank& x, const Flank& y, double& comp, double& depth) const {
  std::vector<double> a(k_), b(k_), c(k_);
  const double T = 0.35;  // neighbouring words are not independent
  for (int k = 0; k < k_; ++k) {
    a[k] = std::log(pi_[k]) + T * x.ll[k];
    b[k] = std::log(pi_[k]) + T * y.ll[k];
    c[k] = std::log(pi_[k]) + T * (x.ll[k] + y.ll[k]);
  }
  comp = std::max(-25.0, lse(c) - lse(a) - lse(b));
  size_t J = rate_.size();
  std::vector<double> p(J), q(J), r(J);
  for (size_t j = 0; j < J; ++j) p[j] = x.dl[j], q[j] = y.dl[j], r[j] = p[j] + q[j];
  depth = std::max(-25.0, lse(r) - lse(p) - lse(q) + std::log((double)J));
}

double GenomeModel::same(const Flank& x, const Flank& y) const {
  double c, d;
  raw(x, y, c, d);
  return w0_ + w1_ * c + w2_ * d;
}

void GenomeModel::fit(const std::vector<Contig>& c, const std::vector<std::vector<int>>& starts) {
  ready_ = false;
  // Training sequences: contigs of at least 1 kb, cut into pieces of at most 5 kb.
  struct Seg {
    uint32_t c;
    int a, b;
  };
  std::vector<Seg> seg;
  for (size_t i = 0; i < c.size(); ++i) {
    int n = c[i].seq.size();
    if (n < 1000) continue;
    int m = (n + 4999) / 5000;
    for (int j = 0; j < m; ++j) seg.push_back({(uint32_t)i, (int)((int64_t)n * j / m), (int)((int64_t)n * (j + 1) / m)});
  }
  if (seg.size() < 200) return;
  Rng rng;
  const size_t MAXSEG = 12000;
  if (seg.size() > MAXSEG) {
    for (size_t i = 0; i < MAXSEG; ++i) std::swap(seg[i], seg[i + rng.below(seg.size() - i)]);
    seg.resize(MAXSEG);
  }
  const size_t N = seg.size();
  std::vector<std::vector<float>> n(N);
  parallel_blocks(N, 64, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) count5(c[seg[i].c].seq, seg[i].a, seg[i].b, n[i]);
  });
  k_ = (int)std::min<size_t>(24, std::max<size_t>(4, N / 60));
  // Start from spread-out segments: each new centre is the worst explained of a sample.
  logp_.assign(k_, std::vector<float>(NC));
  pi_.assign(k_, 1.0 / k_);
  std::vector<double> back(NC, 1.0);
  for (auto& x : n)
    for (int i = 0; i < NC; ++i) back[i] += x[i];
  auto set_p = [&](int k, const std::vector<double>& w) {
    // Conditional probability of the last base given the first four, shrunk to the mean.
    for (int h = 0; h < 256; ++h) {
      double bs = back[4 * h] + back[4 * h + 1] + back[4 * h + 2] + back[4 * h + 3], s = 0;
      for (int b = 0; b < 4; ++b) s += w[4 * h + b];
      for (int b = 0; b < 4; ++b)
        logp_[k][4 * h + b] = std::log((w[4 * h + b] + 12 * back[4 * h + b] / bs) / (s + 12));
    }
  };
  std::vector<double> best(N, -1e300);
  size_t pick = 0;
  auto ll = [&](size_t i, int k) {
    float x = 0;
    for (int q = 0; q < NC; ++q) x += n[i][q] * logp_[k][q];
    return (double)x;
  };
  for (size_t i = 1; i < N; ++i)
    if (seg[i].b - seg[i].a > seg[pick].b - seg[pick].a) pick = i;
  for (int k = 0; k < k_; ++k) {
    set_p(k, std::vector<double>(n[pick].begin(), n[pick].end()));
    double worst = 1e300;
    parallel_blocks(N, 256, [&](size_t lo, size_t hi, int) {
      for (size_t i = lo; i < hi; ++i) best[i] = std::max(best[i], ll(i, k));
    });
    for (size_t i = 0; i < N; ++i) {
      double len = seg[i].b - seg[i].a;
      double v = best[i] / len;
      if (len > 1500 && v < worst) worst = v, pick = i;
    }
  }
  std::vector<std::vector<float>> resp(N, std::vector<float>(k_));
  const double T = 0.35;
  for (int it = 0; it < 15; ++it) {
    parallel_blocks(N, 64, [&](size_t lo, size_t hi, int) {
      std::vector<double> v(k_);
      for (size_t i = lo; i < hi; ++i) {
        for (int k = 0; k < k_; ++k) v[k] = std::log(pi_[k]) + T * ll(i, k);
        double z = lse(v);
        for (int k = 0; k < k_; ++k) resp[i][k] = std::exp(v[k] - z);
      }
    });
    parallel_blocks(k_, 1, [&](size_t lo, size_t hi, int) {
      for (size_t k = lo; k < hi; ++k) {
        std::vector<double> w(NC, 0);
        double p = 0;
        for (size_t i = 0; i < N; ++i) {
          float r = resp[i][k];
          if (r < 1e-4f) continue;
          p += r;
          for (int q = 0; q < NC; ++q) w[q] += r * n[i][q];
        }
        pi_[k] = (p + 1) / (N + k_);
        set_p(k, w);
      }
    });
  }
  // Depth classes: length-weighted quantiles of read rate.
  auto reads_in = [&](uint32_t x, int a, int b) {
    auto& s = starts[x];
    return (double)(std::lower_bound(s.begin(), s.end(), b) - std::lower_bound(s.begin(), s.end(), a));
  };
  std::vector<double> rt;
  for (auto& s : seg) rt.push_back((reads_in(s.c, s.a, s.b) + 0.5) / (s.b - s.a));
  std::sort(rt.begin(), rt.end());
  rate_.clear();
  for (int j = 0; j < 32; ++j) rate_.push_back(rt[(size_t)((j + 0.5) / 32 * N)]);
  // Calibrate on adjacent windows of one contig against windows of random contigs.
  std::vector<std::array<double, 3>> ex;
  const int PAIRS = 3000;
  std::vector<std::array<Flank, 3>> fl(PAIRS);
  struct Pick {
    uint32_t c, d;
    int p, l1, l2, q;
  };
  std::vector<Pick> pk;
  std::vector<uint32_t> longc;
  for (size_t i = 0; i < c.size(); ++i)
    if (c[i].seq.size() >= 1500) longc.push_back(i);
  if (longc.size() < 100) return;
  for (int i = 0; i < PAIRS; ++i) {
    Pick z;
    z.c = longc[rng.below(longc.size())];
    z.d = longc[rng.below(longc.size())];
    int L = c[z.c].seq.size(), D = c[z.d].seq.size();
    z.p = 300 + rng.below(L - 600);
    z.l1 = std::min(3000, z.p);
    z.l2 = std::min(3000, L - z.p);
    z.q = rng.below(std::max(1, D - z.l2));
    pk.push_back(z);
  }
  parallel_blocks(PAIRS, 32, [&](size_t lo, size_t hi, int) {
    for (size_t i = lo; i < hi; ++i) {
      auto& z = pk[i];
      fl[i][0] = flank(c[z.c].seq, z.p - z.l1, z.p, reads_in(z.c, z.p - z.l1, z.p));
      fl[i][1] = flank(c[z.c].seq, z.p, z.p + z.l2, reads_in(z.c, z.p, z.p + z.l2));
      int e = std::min<int>(c[z.d].seq.size(), z.q + z.l2);
      fl[i][2] = flank(c[z.d].seq, z.q, e, reads_in(z.d, z.q, e));
    }
  });
  for (int i = 0; i < PAIRS; ++i) {
    double a, b;
    raw(fl[i][0], fl[i][1], a, b);
    ex.push_back({a, b, 1});
    if (pk[i].c == pk[i].d) continue;
    raw(fl[i][0], fl[i][2], a, b);
    ex.push_back({a, b, 0});
  }
  // Logistic regression by damped Newton steps.
  double w[3] = {0, 0.5, 0.5};
  for (int it = 0; it < 25; ++it) {
    double g[3] = {0, -1e-3 * w[1], -1e-3 * w[2]}, H[3][3] = {{1e-3, 0, 0}, {0, 1e-3, 0}, {0, 0, 1e-3}};
    for (auto& e : ex) {
      double x[3] = {1, e[0], e[1]}, p = 1 / (1 + std::exp(-(w[0] + w[1] * x[1] + w[2] * x[2])));
      for (int i = 0; i < 3; ++i) {
        g[i] += (e[2] - p) * x[i];
        for (int j = 0; j < 3; ++j) H[i][j] += p * (1 - p) * x[i] * x[j];
      }
    }
    double A[3][4];
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) A[i][j] = H[i][j];
      A[i][3] = g[i];
    }
    for (int i = 0; i < 3; ++i)
      for (int r = 0; r < 3; ++r)
        if (r != i) {
          double f = A[r][i] / A[i][i];
          for (int j = i; j < 4; ++j) A[r][j] -= f * A[i][j];
        }
    for (int i = 0; i < 3; ++i) w[i] += std::max(-1.0, std::min(1.0, A[i][3] / A[i][i]));
  }
  w0_ = w[0];
  w1_ = std::max(0.0, w[1]);
  w2_ = std::max(0.0, w[2]);
  double tp = 0, tn = 0, np = 0, nn = 0;
  for (auto& e : ex) {
    double s = w0_ + w1_ * e[0] + w2_ * e[1];
    if (e[2] > 0.5) np++, tp += s > 0;
    else nn++, tn += s <= 0;
  }
  ready_ = true;
  LOG("genome model: %d components, weights %.2f %.2f %.2f, neighbours kept %.3f, random pairs split %.3f", k_, w0_, w1_,
      w2_, tp / np, tn / nn);
}
