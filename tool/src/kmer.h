// Fixed-width k-mers of up to 32*W bases; base 0 sits in the most significant used bits.
#pragma once
#include "util.h"

template <int W>
struct Kmer {
  uint64_t w[W];  // w[0] is the least significant word
  bool operator==(const Kmer& o) const {
    for (int i = 0; i < W; ++i)
      if (w[i] != o.w[i]) return false;
    return true;
  }
  bool operator<(const Kmer& o) const {
    for (int i = W - 1; i >= 0; --i)
      if (w[i] != o.w[i]) return w[i] < o.w[i];
    return false;
  }
  uint64_t hash() const {
    uint64_t h = 0x9e3779b97f4a7c15ULL;
    for (int i = 0; i < W; ++i) h = mix64(h ^ w[i]);
    return h;
  }
};

template <int W>
struct KmerOps {
  int k;
  int top_word, top_shift;
  uint64_t top_mask;
  explicit KmerOps(int k_) : k(k_) {
    top_word = (k - 1) / 32;
    top_shift = 2 * ((k - 1) & 31);
    top_mask = top_shift == 62 ? ~(uint64_t)0 : ((uint64_t)1 << (top_shift + 2)) - 1;
  }
  static Kmer<W> zero() {
    Kmer<W> x;
    for (int i = 0; i < W; ++i) x.w[i] = 0;
    return x;
  }
  void push_back(Kmer<W>& x, int c) const {  // drop first base, append c
    for (int i = W - 1; i > 0; --i) x.w[i] = (x.w[i] << 2) | (x.w[i - 1] >> 62);
    x.w[0] = (x.w[0] << 2) | (uint64_t)c;
    x.w[top_word] &= top_mask;
  }
  void push_front(Kmer<W>& x, int c) const {  // drop last base, prepend c
    for (int i = 0; i + 1 < W; ++i) x.w[i] = (x.w[i] >> 2) | (x.w[i + 1] << 62);
    x.w[W - 1] >>= 2;
    x.w[top_word] |= (uint64_t)c << top_shift;
  }
  int first(const Kmer<W>& x) const { return (x.w[top_word] >> top_shift) & 3; }
  static int last(const Kmer<W>& x) { return x.w[0] & 3; }
  static uint64_t rc_word(uint64_t v) {
    v = ~__builtin_bswap64(v);
    v = ((v >> 4) & 0x0f0f0f0f0f0f0f0fULL) | ((v & 0x0f0f0f0f0f0f0f0fULL) << 4);
    return ((v >> 2) & 0x3333333333333333ULL) | ((v & 0x3333333333333333ULL) << 2);
  }
  Kmer<W> rc(const Kmer<W>& x) const {
    Kmer<W> y, r;
    for (int i = 0; i < W; ++i) y.w[i] = rc_word(x.w[W - 1 - i]);
    int sh = 2 * (32 * W - k), ws = sh >> 6, bs = sh & 63;
    for (int i = 0; i < W; ++i) {
      uint64_t lo = i + ws < W ? y.w[i + ws] : 0, hi = i + ws + 1 < W ? y.w[i + ws + 1] : 0;
      r.w[i] = bs ? (lo >> bs) | (hi << (64 - bs)) : lo;
    }
    return r;
  }
  void unpack(Kmer<W> x, uint8_t* s) const {
    for (int j = 0; j < k; ++j) {
      int b = k - 1 - j;
      s[j] = (x.w[b >> 5] >> (2 * (b & 31))) & 3;
    }
  }
  Kmer<W> from(const uint8_t* s) const {
    Kmer<W> x = zero();
    for (int i = 0; i < k; ++i) push_back(x, s[i]);
    return x;
  }
};
