// Streaming reader for plain or gzip-compressed files (own DEFLATE decoder).
#pragma once
#include "util.h"

class ByteSource {
 public:
  explicit ByteSource(const std::string& path);
  ~ByteSource();
  // Fill out with the next chunk; returns false at end of input.
  bool next(std::vector<char>& out);

 private:
  struct Impl;
  std::unique_ptr<Impl> p;
};
