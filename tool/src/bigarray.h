// Zero-initialised anonymous memory with huge pages for large random-access tables.
#pragma once
#include <sys/mman.h>

#include "util.h"

template <class T>
class BigArray {
 public:
  BigArray() {}
  explicit BigArray(size_t n) { reset(n); }
  BigArray(const BigArray&) = delete;
  BigArray& operator=(const BigArray&) = delete;
  ~BigArray() { release(); }
  void reset(size_t n) {
    release();
    n_ = n;
    bytes_ = std::max<size_t>(n * sizeof(T), 64);
    void* p = mmap(nullptr, bytes_, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (p == MAP_FAILED) die("out of memory");
#ifdef MADV_HUGEPAGE
    if (bytes_ > (4u << 20)) madvise(p, bytes_, MADV_HUGEPAGE);
#endif
    p_ = (T*)p;
    // Touch pages in parallel so that placement and faults do not serialise.
    parallel_blocks(bytes_, (size_t)8 << 20, [&](size_t lo, size_t hi, int) {
      for (size_t i = lo; i < hi; i += 4096) ((volatile char*)p_)[i] = 0;
    });
  }
  void release() {
    if (p_) munmap((void*)p_, bytes_);
    p_ = nullptr;
    n_ = bytes_ = 0;
  }
  void swap(BigArray& o) {
    std::swap(p_, o.p_);
    std::swap(n_, o.n_);
    std::swap(bytes_, o.bytes_);
  }
  T& operator[](size_t i) { return p_[i]; }
  const T& operator[](size_t i) const { return p_[i]; }
  T* data() { return p_; }
  size_t size() const { return n_; }

 private:
  T* p_ = nullptr;
  size_t n_ = 0, bytes_ = 0;
};
