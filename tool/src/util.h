// Shared helpers: threads, timing, hashing, base codes.
#pragma once
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <functional>
#include <memory>
#include <mutex>
#include <numeric>
#include <string>
#include <thread>
#include <vector>

typedef std::vector<uint8_t> Codes;  // one base code (0..3) per byte

extern int g_threads;
extern bool g_verbose;

inline double now_s() {
  using namespace std::chrono;
  static const auto t0 = steady_clock::now();
  return duration<double>(steady_clock::now() - t0).count();
}
#define LOG(...)                                   \
  do {                                             \
    if (g_verbose) {                               \
      fprintf(stderr, "[%7.2f] ", now_s());        \
      fprintf(stderr, __VA_ARGS__);                \
      fputc('\n', stderr);                         \
    }                                              \
  } while (0)

[[noreturn]] inline void die(const std::string& msg) {
  fprintf(stderr, "marquetry: %s\n", msg.c_str());
  exit(1);
}

// Run f(begin, end, thread) over [0, n) in dynamic blocks.
template <class F>
void parallel_blocks(size_t n, size_t block, F f) {
  if (n == 0) return;
  if (block == 0) block = 1;
  int nt = (int)std::min<size_t>(g_threads, (n + block - 1) / block);
  if (nt <= 1) {
    for (size_t b = 0; b < n; b += block) f(b, std::min(n, b + block), 0);
    return;
  }
  std::atomic<size_t> next(0);
  std::vector<std::thread> pool;
  for (int t = 0; t < nt; ++t)
    pool.emplace_back([&, t] {
      for (;;) {
        size_t b = next.fetch_add(block);
        if (b >= n) break;
        f(b, std::min(n, b + block), t);
      }
    });
  for (auto& th : pool) th.join();
}

template <class T, class C>
void parallel_sort(std::vector<T>& v, C cmp) {
  size_t n = v.size();
  if (n < 50000 || g_threads < 2) {
    std::sort(v.begin(), v.end(), cmp);
    return;
  }
  size_t parts = 1;
  while (parts < (size_t)g_threads) parts *= 2;
  std::vector<size_t> cut(parts + 1);
  for (size_t i = 0; i <= parts; ++i) cut[i] = n * i / parts;
  parallel_blocks(parts, 1, [&](size_t b, size_t e, int) {
    for (size_t i = b; i < e; ++i) std::sort(v.begin() + cut[i], v.begin() + cut[i + 1], cmp);
  });
  for (size_t w = 1; w < parts; w *= 2)
    parallel_blocks(parts / (2 * w), 1, [&](size_t b, size_t e, int) {
      for (size_t i = b; i < e; ++i)
        std::inplace_merge(v.begin() + cut[2 * w * i], v.begin() + cut[2 * w * i + w],
                           v.begin() + cut[2 * w * i + 2 * w], cmp);
    });
}

// Concurrent increment that stops exactly at cap, so the result does not depend on timing.
template <class T>
inline void saturating_inc(T* x, T cap) {
  T v = __atomic_load_n(x, __ATOMIC_RELAXED);
  while (v < cap && !__atomic_compare_exchange_n(x, &v, (T)(v + 1), true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
  }
}

inline uint64_t mix64(uint64_t x) {
  x ^= x >> 32;
  x *= 0xd6e8feb86659fd93ULL;
  x ^= x >> 32;
  x *= 0xd6e8feb86659fd93ULL;
  x ^= x >> 32;
  return x;
}

inline uint64_t range_reduce(uint64_t h, uint64_t n) {
  return (uint64_t)(((unsigned __int128)h * n) >> 64);
}

extern const uint8_t BASE_CODE[256];  // A,C,G,T -> 0..3, everything else 4
inline char code_base(int c) { return "ACGTN"[c]; }

inline Codes revcomp(const Codes& s) {
  Codes r(s.size());
  for (size_t i = 0, n = s.size(); i < n; ++i) r[n - 1 - i] = s[i] > 3 ? s[i] : 3 - s[i];
  return r;
}

struct Contig {
  Codes seq;        // 0..3, 4 = gap base
  float cov = 0;    // mean multiplicity
};
