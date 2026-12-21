// Marquetry: metagenome assembler. usage: marquetry <manifest.tsv> <out.fa> <threads>
#include "longasm.h"
#include "short.h"

int g_threads = 1;
bool g_verbose = true;

int main(int argc, char** argv) {
  if (argc < 3) die("usage: marquetry <manifest.tsv> <out.fa> [threads]");
  now_s();
  g_threads = argc > 3 ? std::max(1, atoi(argv[3])) : 1;
  auto libs = read_manifest(argv[1]);
  std::vector<Contig> contigs;
  // Technologies are assembled separately; long reads lead when both are present.
  std::vector<Library> sr, ont, hifi;
  for (auto& l : libs) {
    if (l.tech == "illumina") sr.push_back(l);
    else if (l.tech == "ont") ont.push_back(l);
    else if (l.tech == "hifi") hifi.push_back(l);
    else die("unknown technology: " + l.tech);
  }
  if (!hifi.empty()) assemble_long(hifi, true, contigs);
  else if (!ont.empty()) assemble_long(ont, false, contigs);
  else assemble_short(sr, contigs);
  if (!sr.empty() + !ont.empty() + !hifi.empty() > 1) fprintf(stderr, "marquetry: mixed technologies; only one was used\n");
  const size_t MIN_OUT = 500;
  std::sort(contigs.begin(), contigs.end(), [](const Contig& a, const Contig& b) {
    if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
    return a.seq < b.seq;
  });
  std::string tmp = std::string(argv[2]) + ".partial";
  FILE* f = fopen(tmp.c_str(), "wb");
  if (!f) die("cannot write " + tmp);
  std::string line;
  size_t n = 0;
  for (auto& c : contigs) {
    if (c.seq.size() < MIN_OUT) break;
    fprintf(f, ">contig_%lu length=%lu depth=%.1f\n", (unsigned long)++n, (unsigned long)c.seq.size(), c.cov);
    for (size_t i = 0; i < c.seq.size(); i += 80) {
      line.clear();
      for (size_t j = i; j < std::min(c.seq.size(), i + 80); ++j) line.push_back(code_base(c.seq[j]));
      line.push_back('\n');
      fwrite(line.data(), 1, line.size(), f);
    }
  }
  if (fclose(f) != 0 || rename(tmp.c_str(), argv[2]) != 0) die("cannot write output");
  if (!n) fprintf(stderr, "marquetry: no contig of reportable length\n");
  LOG("wrote %lu contigs", (unsigned long)n);
  return 0;
}
