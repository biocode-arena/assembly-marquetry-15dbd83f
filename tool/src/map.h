// Ungapped placement of short reads on contigs through sampled seed k-mers.
#pragma once
#include "bigarray.h"
#include "reads.h"

struct Placement {
  uint32_t contig = 0xffffffffu;
  int32_t pos = 0;      // contig coordinate of the read's leftmost base in contig frame
  bool rev = false;     // read aligns as its reverse complement
  int mism = 0;
  int aligned = 0;      // overlapping bases
  bool multi = false;   // another equally good placement exists
  bool ok() const { return contig != 0xffffffffu; }
};

class ContigIndex {
 public:
  ContigIndex(const std::vector<Contig>& contigs, int seed, int sample, int min_len);
  // Best placement. With full set, only placements inside a contig are accepted.
  Placement place(const Codes& read, bool full, int max_mism_pct, int max_tries,
                  uint32_t skip = 0xffffffffu) const;

 private:
  const std::vector<Contig>& c_;
  int s_, sample_;
  uint64_t cap_ = 0;
  BigArray<uint64_t> key_;   // seed + 1, 0 when empty
  BigArray<uint32_t> cid_;
  BigArray<uint32_t> pos_;   // position * 2 + strand
};
