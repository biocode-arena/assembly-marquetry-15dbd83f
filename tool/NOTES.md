# Marquetry 1.0.0

Marquetry assembles metagenomic reads into contigs on the CPU. It is written in C++17
with the standard library only. It contains its own DEFLATE decoder and calls no other
program or library.

## Algorithm

### Short reads (illumina)

1. **Reading.** Mates are merged when their ends overlap by at least 17 bases with a clearly
   best offset; disagreements take the base of higher quality. Merging also removes adapter
   read-through. Low-quality ends are trimmed and reads are cut at N.
2. **Fold-back trimming.** In enzymatic fragmentation the end of a fragment can fold back, so
   its first bases repeat the reverse complement of sequence just inside. The start of each
   fragment is searched for a stem (6 to 8 bases or more) that pairs within 90 bases; the bases
   up to the inner copy are cut.
3. **K-mer table and correction (k=21).** Super-k-mers are partitioned by minimizer and counted
   per partition. K-mers seen twice or more are accepted. Reads are corrected by single
   substitutions that restore accepted k-mers. Then k-mers seen once are rescued if they extend
   a dead end of the accepted set. This runs in four passes from high to low base quality, so
   good bases decide a branch first.
4. **Multi-k de Bruijn graph.** Unitigs are built at increasing k (21, 35, 63, 127 for 150-base
   reads; the top value follows read length; one further step is added at depth 20 or more when
   enough fragments are longer than k). Contigs of the last k are carried forward. Reads that
   lie inside one contig are retired. Contig stretches whose minimizers occur in no active read
   skip counting and enter the graph as finished pieces.
5. **Graph cleaning.** Tips, bubbles, weak links and short single-read bridges are removed.
   Before the last k, a tip or bubble branch is removed only when it is clearly weaker than
   its rival, because at low depth both branches can be real.
6. **Genome model.** A mixture of order-4 Markov chains and a set of depth classes are
   estimated from the current assembly. A logistic calibration on neighbouring windows
   versus windows of random contigs turns both into log odds that two flanks belong to the same
   genome. Nothing is pretrained; the model is refitted in every run with a fixed seed.
7. **Join check.** Contigs are cut where at most one read holds two flanks together and the
   model finds them unlike each other. The missing reads count as evidence at high depth.
8. **Overlap joining.** Contig ends with an unambiguous overlap (17 bases or more, with up to 40
   stray bases outside) are merged through a string graph. Overlaps of 30 bases or more also need
   support from the genome model, because long overlaps that the graph left unused are often
   repeats. Ends that are still free are joined when they share exactly their last 10 to 16 bases
   with one other end; the information in these bases, given the number of free ends and the base
   composition, plus half the model score must reach a fixed limit.
9. **Scaffolding.** Mate pairs link contig ends. The insert size is estimated from pairs inside
   contigs. The nearest consistent partner is chosen from both sides. Links with fewer than
   four pairs need support from the genome model. Gaps are closed by overlaps or by paths
   through repeats of suitable length; otherwise N of the estimated length is written.
   **The output for paired libraries therefore contains scaffolds with N gaps.**

### Long reads (ont, hifi)

1. **Selection.** Reads are visited from long to short and kept while the k-mers of their genome
   region are still shallow (about 40 to 50 fold), which limits work on abundant genomes and
   keeps rare ones. Error rates implied by base qualities are first corrected with the share of
   recurring k-mers in well-covered reads. Reads that share almost nothing with others are dropped.
2. **Overlaps.** Minimizer hits are chained greedily for each read pair; a minimizer with more than
   eight copies in the partner is skipped. The matched fraction of
   minimizers estimates identity; overlaps clearly worse than a read's better ones are dropped.
3. **Trimming.** Each read is cut to its longest part covered by other reads, which removes
   chimeras and poor ends. Below 12 fold this is done only when at least two partners stop matching
   inside the read, since at low depth a read may be the only link.
4. **String graph.** Contained reads are removed, followed by transitive reduction, tip removal,
   bubble popping and removal of relatively short or less similar overlaps.
5. **Consensus.** Reads are placed on the layout; stretches between anchors are aligned by
   dynamic programming on the contig strand, and each column is decided by majority. A base is
   inserted when most reads insert something there, using the most frequent variant. Two rounds
   are run. Contigs are cut where no read (or almost none at high depth) spans a position.
6. **Tidying.** Repeated ends of circular molecules are trimmed. Contigs covered by a longer
   one, and contigs covered by hardly more than one read, are dropped.

K-mer size, window and tolerances depend on the technology, the median base quality and the
read length N50.

## Workflow

Input: a manifest (`sample`, `tech`, `files`) with plain or gzip FASTQ. All rows of one
technology are assembled together. Output: one FASTA with contigs of 500 bases or more.

| Stage | Source | Input -> output |
|---|---|---|
| Entry, build | `run.sh`, `build.sh` | arguments -> `bin/marquetry` run |
| Driver, FASTA output | `src/main.cpp` | manifest -> contigs |
| Decompression | `src/gz.h`, `src/gz.cpp` | gzip or plain file -> bytes |
| Parsing, merging, trimming | `src/reads.h`, `src/reads.cpp` | FASTQ -> 2-bit reads |
| K-mer counting, correction, unitigs | `src/kmer.h`, `src/bigarray.h`, `src/dbg.h`, `src/dbg.cpp` | reads, contigs -> graph |
| Graph cleaning | `src/graph.h`, `src/graph.cpp` | graph -> simplified graph |
| Multi-k loop | `src/short.h`, `src/short.cpp` | reads -> contigs |
| Read placement | `src/map.h`, `src/map.cpp` | reads, contigs -> positions |
| Genome model | `src/compo.h`, `src/compo.cpp` | contigs, positions -> log odds |
| Join check, joining, scaffolding | `src/scaffold.h`, `src/scaffold.cpp` | contigs, mates -> scaffolds |
| Overlap graph | `src/strgraph.h`, `src/strgraph.cpp` | overlaps -> paths |
| Long-read assembly | `src/longasm.h`, `src/longasm.cpp` | long reads -> contigs |
| Threads, helpers | `src/util.h` | shared |

Output is identical for identical input, also between thread counts: hash tables are filled
concurrently, but results are sorted and ties resolve on sequence or coordinates.

## References

No source code of other tools was used. The following published ideas informed the design:

- Multi-k assembly with contigs carried forward: Peng et al. 2012 (IDBA-UD); Bankevich et al. 2012 (SPAdes).
- Rescue of low-depth k-mers and local depth ratios: Li et al. 2015 (MEGAHIT).
- Minimizers: Roberts et al. 2004. Super-k-mer partitions: Deorowicz et al. 2015 (KMC 2).
- String graph and transitive reduction: Myers 2005. Overlap layout from minimizer chains: Li 2016 (miniasm).
- Superbubbles: Onodera et al. 2013.
- Depth normalisation: Brown et al. 2012 (digital normalisation).
- DEFLATE and gzip: RFC 1951, RFC 1952.

## Development results

### Data and commands

All figures come from the supplied development set (`dev/mini`): 661,773 read pairs of 2 x 151
bases, about 200 Mbp, from an eight-species bacterial mock community. Merged fragments cover the
genomes only 2.7 to 6.7 fold. No other sequencing data were used, made or downloaded.

Commands were given in the working directory that holds `assemble/`, next to `dev/`:

    assemble/build.sh
    assemble/run.sh ../dev/mini/manifest.tsv out.fa 8

Scoring used the supplied scorer 5.0.0 from the parent directory, which holds `benches/`:

    cat > work/check.py <<'EOF'
    import sys
    from pathlib import Path
    sys.path.insert(0, ".")
    from benches.assembly import sparse_index
    from benches.assembly.score import score_run
    sparse_index.ZYMO_DECOY_PANELS = {}
    dev = Path("dev/mini").resolve()
    print(score_run(dev, Path("work/out.fa").resolve(), dev, None))
    EOF
    NBB_WORK=$PWD/work/scorer_cache python work/check.py

**Deviation from the official score:** the reference archive for the fungal decoy filter is not
part of the development files, and the scorer stops without it. The filter was therefore switched
off for these figures. Fungal contigs, if any, count against the assembly here.

### Final result, Illumina development set

| Measure | Value |
|---|---|
| asm_quality | 0.0347 |
| chain accuracy / contiguity | 0.5562 / 0.0624 |
| reference fraction | 0.7909 |
| duplication ratio | 1.0006 |
| gross chain breaks | 103 |
| contigs of 500 bases or more | 16,153 |
| total length / N50 | 26,333,737 / 2,058 |
| wall time, 8 threads (3 runs) | 12.3, 12.3, 13.0 s |
| CPU time, 8 threads (3 runs) | 80.3, 80.4, 81.2 s |
| peak resident memory | 1.3 GB |

The machine was shared (load average about 80), so times are noisy.

Low depth sets most of the limit. The true read positions on the references give the pieces that
could be built if every overlap of 21 bases or more were found and no repeat existed. Our N50
within each genome is above that of these pieces, because mates bridge gaps. The covered fraction
is below it:

| Genome | Fragment depth | Fraction, ours / pieces | N50, ours / pieces |
|---|---|---|---|
| *P. aeruginosa* | 2.7 | 0.662 / 0.687 | 1,366 / 1,074 |
| *E. coli* | 3.1 | 0.654 / 0.763 | 1,407 / 1,248 |
| *S. enterica* | 3.3 | 0.709 / 0.800 | 1,598 / 1,370 |
| *B. subtilis* | 3.4 | 0.793 / 0.830 | 2,090 / 1,561 |
| *S. aureus* | 4.2 | 0.869 / 0.916 | 2,930 / 2,185 |
| *L. monocytogenes* | 4.5 | 0.892 / 0.934 | 3,531 / 2,608 |
| *E. faecalis* | 4.8 | 0.903 / 0.944 | 4,232 / 3,180 |
| *L. fermentum* | 6.7 | 0.914 / 0.979 | 8,227 / 7,259 |

Part of the gap in covered fraction comes from the scorer's sparse mapping, which does not reach the
ends of short contigs. Another part is sequence in contigs under 500 bases (up to 14 % of a genome,
measured before the last joining steps).

### Effect of single steps

Measured during development with the same command, each row against the version of that time:

| Change | asm_quality | Breaks |
|---|---|---|
| First complete version | 0.0193 | 157 |
| Four-pass correction and rescue, no fold-back trimming | 0.0222 | 98 |
| + fold-back trimming | 0.0248 | 124 |
| + removal of single-read bridges | 0.0260 | 115 |
| + joining and scaffolding without genome model | 0.0262 | 153 |
| + genome model for weak joins | 0.0306 | 131 |
| + tuned thresholds | 0.0331 | 93 |
| + mate overlaps from 17 bases | 0.0336 | 96 |
| + depth rescaling between k | 0.0335 | 98 |
| + no model veto for overlaps of 17 to 29 bases | 0.0338 | 100 |
| + joins by exact overlaps under 17 bases, limit 8.5 | 0.0344 | 109 |
| + limit 9 and stricter test for overlaps of k - 1 or more (final) | 0.0347 | 103 |

The last three steps follow from a comparison of candidate joins with the development references:
of the unambiguous overlaps of 17 to 20 bases between contigs of 200 bases or more, 1,225 were
right and 3 wrong, and the model had refused 524 right ones. For exact overlaps under 17 bases the
combined limit of 8.5 passed 954 right and 15 wrong ones. By stage, 56 breaks were present before
joining, 19 more came from overlap joining and 23 from scaffolding (measured before these steps).

Tried without gain and left out: comparing the long contigs on both sides of a short one, removing
weak edges or short dead ends from the overlap graph.

Thresholds were tuned on this one data set, so its score is optimistic. Most settings lie on a
plateau: neighbouring values changed asm_quality by less than 0.001. Depth rescaling does not help
here. It was added because k-mer depth falls with k, which matters for deep data; that benefit is
reasoned, not measured.

### Robustness

- **Determinism:** byte-identical output with 1, 7 and 8 threads (Illumina set) and with 3 and 5
  threads (long-read path).
- **Load:** the development files listed eight times in one manifest (about 1.6 Gbp) took 47.9 s
  with 8 threads and 4.0 GB. Repeated reads are not independent, so quality was not judged.
- **Decompression:** both development files decompress to the same bytes as with `zcat`.
- **Inputs:** single-end and interleaved files, CRLF line ends, a missing final newline,
  placeholder qualities, multi-member gzip, very small and empty files end with status 0. An input
  without usable reads gives an empty FASTA.

### Long-read path

No ONT or HiFi reads were supplied. The path was only run on the 151-base development reads
labelled as long reads, with tolerances adapted to their length. This tests the code, not the
quality on real long reads.

| Label | asm_quality | Breaks | Wall time, 8 threads | Memory |
|---|---|---|---|---|
| hifi | 0.0077 | 215 | 20.9 s | 2.8 GB |
| ont | 0.0082 | 213 | 22.4 s | 2.8 GB |

A code review led to the current trimming, chaining, error calibration and insertion rules. Together
they raised these scores from 0.0055 and 0.0059. Their effect on real long reads is unknown.
In an earlier run of this kind, consensus reduced differences to the references from 4.55 to 0.63
per kb.

## Limits

- **Not measured:** quality, time and memory on real ONT or HiFi reads; quality on deep Illumina
  data; behaviour in communities with many species or close strains; the official score with the
  decoy filter. No suitable data were supplied, and making or downloading test data was not allowed.
- **Mixed technologies** in one manifest are not combined. HiFi is used first, then ONT, then
  Illumina, and a warning is printed. `tool.json` declares single-technology profiles only.
- **All samples are pooled** into one assembly.
- **Scaffold gaps:** the length of N stretches comes from the insert size and is approximate. Joins
  that rest on few pairs and the genome model can be wrong; 103 breaks remain on the development set.
- **Genome model:** it needs enough assembled sequence to be estimated and separates genomes of
  similar composition and depth poorly. Then weak joins depend on read evidence alone.
- **Low depth:** at about 3 fold and below, much of a genome stays in pieces under 500 bases, which
  are not reported.
- **Strains and long repeats:** similar strains are partly collapsed or fragmented. Repeats longer
  than the fragment (Illumina) or the reads (long reads) are not resolved.
- **Base quality strings** are assumed to use the Phred+33 scale.
- **Memory:** k-mer counting is split into passes to bound its tables at about 12 GB, but all reads
  are held in memory in packed form.
