// Unsupervised test of whether two neighbouring sequences come from one genome.
// Everything is estimated from the current assembly at run time.
#pragma once
#include <array>

#include "util.h"

class GenomeModel {
 public:
  static const int NC = 1024;  // 5-mers
  struct Flank {
    std::vector<float> ll;   // composition log likelihood per component
    double reads = 0, len = 0;
    std::vector<float> dl;   // depth log likelihood per depth class
  };
  // starts[c] holds the sorted read positions on contig c.
  void fit(const std::vector<Contig>& c, const std::vector<std::vector<int>>& starts);
  bool ready() const { return ready_; }
  Flank flank(const Codes& s, int a, int b, double reads) const;
  // Log odds that both flanks share a genome, calibrated on the assembly.
  double same(const Flank& x, const Flank& y) const;

 private:
  void raw(const Flank& x, const Flank& y, double& comp, double& depth) const;
  int k_ = 0;
  std::vector<std::vector<float>> logp_;
  std::vector<double> pi_, rate_;
  double w0_ = 0, w1_ = 1, w2_ = 1;
  bool ready_ = false;
};
