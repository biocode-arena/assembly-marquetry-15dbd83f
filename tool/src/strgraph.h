// Overlap (string) graph shared by contig joining and long-read assembly.
#pragma once
#include "util.h"

static const uint32_t NONE_ = 0xffffffffu;

struct Overlap {
  uint32_t a, b;
  int32_t as, ae, bs, be;  // forward-strand coordinates of both sequences
  bool rev;                // b aligns as its reverse complement
  float identity;          // estimated identity of the aligned part
};

enum OvType { OV_INTERNAL, OV_A_IN_B, OV_B_IN_A, OV_A_TO_B, OV_B_TO_A };
// Relation of two sequences under an overlap that may stop up to max_hang short of the ends.
OvType classify(const Overlap& o, int la, int lb, int max_hang, float hang_ratio);

struct SGEdge {
  uint32_t to;
  int32_t adv;  // bases of the source before the target starts
  int32_t ov;   // overlap length
  float id;
  bool del;
  int32_t cut, tcut;  // matching positions in source and target, mid overlap
};

class StringGraph {
 public:
  explicit StringGraph(const std::vector<uint32_t>& lens);
  // Adds the edge and its mirror for a dovetail overlap.
  void add(const Overlap& o, OvType t);
  void finish();  // sort edges, keep the best per target
  size_t transitive_reduction(int fuzz);
  size_t clip_tips(int max_nodes);
  size_t pop_bubbles(int max_span);
  // Removes edges much weaker than the best one; id_weight discounts lower identity.
  size_t drop_short_overlaps(float ratio, float id_weight);
  int degree(uint32_t v) const;
  const SGEdge* single(uint32_t v) const;
  void drop_node(uint32_t n);
  bool gone(uint32_t n) const { return gone_[n]; }

  struct Path {
    std::vector<uint32_t> v;    // oriented nodes
    std::vector<int32_t> adv;   // advance from v[i] to v[i+1]
    std::vector<std::pair<int32_t, int32_t>> cut;  // switch points in v[i] and v[i+1]
    bool circular = false;
  };
  std::vector<Path> unitigs() const;
  std::vector<std::vector<SGEdge>> e;

  void del_edge(uint32_t v, uint32_t w);

 private:
  std::vector<uint32_t> len_;
  std::vector<uint8_t> gone_;
};
