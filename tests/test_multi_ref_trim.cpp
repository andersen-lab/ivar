#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "../src/trim_primer_quality.h"
#include "htslib/sam.h"

struct expected_read {
  std::string name;
  int32_t pos;
  std::string cigar;
};

std::string cigar_string(bam1_t *aln) {
  std::string s;
  uint32_t *cigar = bam_get_cigar(aln);
  for (uint32_t i = 0; i < aln->core.n_cigar; ++i) {
    s += std::to_string(bam_cigar_oplen(cigar[i])) + bam_cigar_opchr(cigar[i]);
  }
  return s;
}

int check_trim(std::string testname, std::string bam, std::string bed,
               std::string pair_info, std::vector<expected_read> expected) {
  std::string prefix = "../data/trim_multi_ref";
  std::string cmd = "@PG\tID:ivar-trim\tPN:ivar\tVN:1.0.0\tCL:ivar trim\n";
  // Quality 20, window 4, keep reads without primers, minimum length 30
  if (trim_bam_qual_primer(bam, bed, prefix, 20, 4, cmd, true, false, 30,
                           pair_info, 0) != 0) {
    std::cout << testname << ": trimming failed" << std::endl;
    return -1;
  }
  int success = 0;
  samFile *in = sam_open((prefix + ".bam").c_str(), "r");
  sam_hdr_t *hdr = sam_hdr_read(in);
  bam1_t *aln = bam_init1();
  std::vector<expected_read> got;
  while (sam_read1(in, hdr, aln) >= 0) {
    got.push_back({bam_get_qname(aln), (int32_t)aln->core.pos,
                   cigar_string(aln)});
  }
  bam_destroy1(aln);
  sam_hdr_destroy(hdr);
  sam_close(in);
  if (got.size() != expected.size()) {
    std::cout << testname << ": expected " << expected.size()
              << " reads. Got " << got.size() << std::endl;
    return -1;
  }
  for (uint32_t i = 0; i < expected.size(); ++i) {
    if (got[i].name != expected[i].name || got[i].pos != expected[i].pos ||
        got[i].cigar != expected[i].cigar) {
      std::cout << testname << ": expected " << expected[i].name << " "
                << expected[i].pos << " " << expected[i].cigar << ". Got "
                << got[i].name << " " << got[i].pos << " " << got[i].cigar
                << std::endl;
      success = -1;
    }
  }
  return success;
}

int main() {
  int success = 0;
  std::string bam = "../data/test_multi_ref.sam";
  std::string bed = "../data/test_multi_ref.bed";

  // Primers on segA and segB overlap in coordinates. segC has no primers.
  std::vector<expected_read> expected = {
      {"a_ends", 20, "20S80M"},   {"a_inside", 110, "100M"},
      {"a_ends", 200, "80M20S"},  {"b_ends", 12, "12S88M"},
      {"b_inside", 130, "20S80M"}, {"b_ends", 300, "88M12S"},
      {"c_ends", 0, "100M"},      {"c_inside", 110, "100M"},
      {"c_ends", 300, "100M"}};
  if (check_trim("multiple references", bam, bed, "", expected)) success = -1;

  // No amplicon on segC, so none of its reads are kept
  expected.resize(6);
  if (check_trim("multiple references with primer pairs", bam, bed,
                 "../data/test_multi_ref_pairs.tsv", expected))
    success = -1;

  // With one reference the name in the BED file does not have to match
  std::string single = "../data/trim_single_ref.sam";
  std::ofstream fout(single.c_str());
  fout << "@SQ\tSN:other_name\tLN:300\n"
       << "read\t0\tother_name\t1\t60\t60M\t*\t0\t0\t" << std::string(60, 'A')
       << "\t" << std::string(60, 'I') << "\n";
  fout.close();
  expected = {{"read", 20, "20S40M"}};
  if (check_trim("single reference", single, bed, "", expected)) success = -1;

  return success;
}
