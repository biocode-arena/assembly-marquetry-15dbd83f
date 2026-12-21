// Compacted de Bruijn graph and its cleaning operations.
#pragma once
#include <array>

#include "util.h"

const uint32_t NONE = 0xffffffffu;

// Oriented unitig v = 2*u + strand. out[v] lists successors of v; edges overlap by k-1.
struct UGraph {
  int k = 0;
  std::vector<Codes> seq;
  std::vector<float> cov;
  std::vector<std::array<uint32_t, 4>> out;
  std::vector<uint8_t> dead, circular;

  size_t size() const { return seq.size(); }
  int kmers(uint32_t u) const { return (int)seq[u].size() - k + 1; }
  int deg(uint32_t v) const {
    int d = 0;
    for (uint32_t x : out[v]) d += x != NONE;
    return d;
  }
  uint32_t only(uint32_t v) const {
    for (uint32_t x : out[v])
      if (x != NONE) return x;
    return NONE;
  }
  void remove(uint32_t u);
  void cut(uint32_t v, uint32_t w);  // remove edge v->w and its mirror
  Codes oriented(uint32_t v) const { return v & 1 ? revcomp(seq[v >> 1]) : seq[v >> 1]; }
  void compact();  // merge unbranched chains, drop dead unitigs
};

struct CleanOptions {
  bool final_round = false;
};
void clean_graph(UGraph& g, const CleanOptions& opt);
