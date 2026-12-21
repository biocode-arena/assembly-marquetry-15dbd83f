// K-mer counting by minimizer partitions and unitig extraction.
#pragma once
#include "bigarray.h"
#include "graph.h"
#include "kmer.h"
#include "reads.h"

// Hash table of the accepted canonical k-mers.
enum { E_READY = 2, E_SEEN = 4, E_DONE = 8, E_PIECE = 16 };
template <int W>
struct __attribute__((packed)) KEntry {
  Kmer<W> key;
  uint16_t count;
  uint8_t edge;   // bits 0-3 successors, 4-7 predecessors (canonical frame)
  uint8_t state;  // 0 empty, 1 being written, E_READY plus flags
};
template <int W>
struct KTable {
  KmerOps<W> op;
  uint64_t cap = 0;
  BigArray<KEntry<W>> e;
  explicit KTable(int k) : op(k) {}
  void init(uint64_t n) {
    cap = std::max<uint64_t>(64, (uint64_t)(n * 1.6) + 16);
    e.reset(cap);
  }
  static const uint64_t NPOS = ~(uint64_t)0;
  static bool same(const KEntry<W>& a, const Kmer<W>& x) { return memcmp(&a, &x, sizeof(x)) == 0; }
  uint64_t home(const Kmer<W>& x) const { return range_reduce(x.hash(), cap); }
  uint64_t find_from(uint64_t i, const Kmer<W>& x) const {
    while (e[i].state) {
      if (same(e[i], x)) return i;
      if (++i == cap) i = 0;
    }
    return NPOS;
  }
  uint64_t find(const Kmer<W>& x) const { return find_from(home(x), x); }
  // Concurrent find-or-insert.
  uint64_t insert(const Kmer<W>& x) {
    uint64_t i = home(x);
    for (;;) {
      uint8_t z = __atomic_load_n(&e[i].state, __ATOMIC_ACQUIRE);
      if (z == 0 && __atomic_compare_exchange_n(&e[i].state, &z, 1, false, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) {
        e[i].key = x;
        __atomic_store_n(&e[i].state, (uint8_t)E_READY, __ATOMIC_RELEASE);
        return i;
      }
      while (z == 1) z = __atomic_load_n(&e[i].state, __ATOMIC_ACQUIRE);
      if (same(e[i], x)) return i;
      if (++i == cap) i = 0;
    }
  }
  void mark(uint64_t i, uint8_t f) { __atomic_fetch_or(&e[i].state, f, __ATOMIC_ACQ_REL); }
};

// Stretch of a contig that no active read touches; carried through without counting.
struct Piece {
  uint32_t contig;
  uint32_t begin, end;  // k-mer range
};

struct CountInput {
  const ReadStore* reads = nullptr;
  const std::vector<uint8_t>* active = nullptr;  // null: every read
  int mask_k = 0;       // read flags mark trusted mask_k-mers; 0: flags mark good bases
  const std::vector<Contig>* contigs = nullptr;
  int prev_k = 0;
  int min_count = 2;    // accept untrusted k-mers seen this often
  bool use_trusted = true;  // accept trusted k-mers seen once
};

template <int W>
void count_kmers(const CountInput& in, int k, KTable<W>& tab, std::vector<Piece>& pieces);
template <int W>
void build_unitigs(KTable<W>& tab, const std::vector<Contig>* contigs, const std::vector<Piece>& pieces, UGraph& g);

// Correct reads against the k-mer table, mark trusted k-mers in the read flags and
// add rescued k-mers to the table.
// Bases of quality class min_class or better may extend dead ends. todo marks reads that
// still have unsupported k-mers.
void correct_reads(ReadStore& rs, KTable<1>& tab, int k, int min_class, std::vector<uint8_t>& todo);

// Count, build and return the graph for any supported k (<= 255).
void make_graph(const CountInput& in, int k, UGraph& g);
