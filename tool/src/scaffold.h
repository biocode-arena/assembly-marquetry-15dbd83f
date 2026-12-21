#pragma once
#include "compo.h"
#include "reads.h"
// Remove contained contigs and merge contigs whose ends overlap unambiguously.
void join_overlaps(std::vector<Contig>& contigs, int k, const GenomeModel* gm, std::vector<std::vector<int>>& starts);
// Read positions per contig. With gm, contigs are first split where a single read holds
// together two flanks that look like different genomes.
void place_reads(const ReadStore& rs, std::vector<Contig>& contigs, std::vector<std::vector<int>>& starts,
                 GenomeModel* gm);
// Order contigs with mate pairs; fills gaps from overlapping contigs or with N.
void scaffold(const ReadStore& rs, std::vector<Contig>& contigs, const GenomeModel* gm,
              const std::vector<std::vector<int>>& starts);
