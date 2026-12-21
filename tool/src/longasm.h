#pragma once
#include "reads.h"
// Overlap-layout-consensus assembly of single-molecule reads. accurate: HiFi-like input.
void assemble_long(const std::vector<Library>& libs, bool accurate, std::vector<Contig>& out);
