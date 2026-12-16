// SPDX-License-Identifier: MIT-0
// Small deterministic contracts for coordinate transforms, evidence selection,
// and packed traces. Throwing checks remain active in Release builds (unlike assert).
#include "core.hpp"
#include "coverage_guard.hpp"
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <random>
#include <sstream>
using namespace hpc;
static void check(bool v, const char *msg) {
  if (!v)
    throw std::runtime_error(msg);
}
int main() {
  {
    const size_t limit = unsupported_run_limit;
    const std::vector<HpcInterval> holes = {{100, 100 + limit}};
    std::vector<HpcInterval> reads = {{0, 200 + limit}, {0, 200 + limit}};
    check(covered_evidence_gaps(holes, reads).empty(), "Low expected depth must not fail");
    reads.push_back({100, 100 + limit / 2});
    reads.push_back({100 + limit / 2, 100 + limit});
    auto gap = covered_evidence_gaps({{0, 20}, holes.front()}, reads);
    check(gap.size() == 1 && gap.front().begin == 100 && gap.front().end == 100 + limit,
          "Guard missed a covered evidence hole");
    check(covered_evidence_gaps({{101, 100 + limit}}, reads).empty(),
          "A clipped hole below the threshold must not fail");
    ++reads.back().begin;
    check(covered_evidence_gaps(holes, reads).empty(),
          "Separate stretches of expected coverage must not be added together");
    check(covered_evidence_gaps(holes, {}).empty(), "An uncovered hole must not fail");
    auto multiple = covered_evidence_gaps({{0, limit}, {2 * limit, 3 * limit}},
                                          std::vector<HpcInterval>(3, {0, 3 * limit}));
    check(multiple.size() == 2 && multiple.back().begin == 2 * limit,
          "One covered gap must not hide another");
  }

  {
    // Composition bounds must preserve the whole canonical NW trace, including
    // reads whose endpoints lie inside accepted replacements. QV depends on
    // indel placement, not merely the minimum edit distance.
    std::mt19937 rng(90417);
    for (size_t trial = 0; trial < 400; ++trial) {
      std::string reference;
      for (size_t i = 0; i < 320; ++i)
        reference += trial % 2 ? "ACGT"[rng() % 4] : "AAAACG"[i % 6];
      std::vector<Accepted> edits;
      for (size_t begin : {size_t(40), size_t(100), size_t(180), size_t(250)}) {
        size_t length = rng() % 16;
        std::string alt;
        for (size_t i = 0, n = rng() % 20; i < n; ++i)
          alt += "ACGT"[rng() % 4];
        edits.push_back({{begin, begin + length, alt}, 0, 5, 5});
      }
      auto final = hpc::apply(reference, edits);
      // Exercise crossing, contained, exact-boundary and exterior intervals.
      size_t begin = trial % 5 == 0 ? 40 : rng() % 280;
      size_t end = trial % 7 == 0 ? 180 : begin + 1 + rng() % (320 - begin);
      if (end <= begin)
        end = begin + 1;
      std::string query = reference.substr(begin, end - begin);
      query.insert(query.size() / 2, "AG");
      if (query.size() > 8)
        query[3] = query[3] == 'A' ? 'T' : 'A';
      Alignment a;
      a.begin = begin;
      a.end = end;
      a.ops = align(query, reference.substr(begin, end - begin), 1.0);
      auto target = final.substr(lift(begin, edits), lift(end, edits) - lift(begin, edits));
      auto bound = polished_alignment_bound(a, edits);
      if (target.empty()) {
        // The vendored edlib API requires a nonempty target. A completely
        // deleted interval still has a well-defined bound: delete the query.
        check(bound >= query.size(), "Bound covers a completely deleted interval");
      } else {
        auto expected = align(query, target, 1.0);
        check(align(query, target, 1.0, bound) == expected,
              "Composed bound preserves canonical trace at edited boundaries");
      }
      a.ops = cigar(a.ops);
      a.packed_ops = true;
      check(polished_alignment_bound(a, edits) == bound, "Packed and expanded trace bounds agree");
    }
    Alignment a;
    a.begin = 10;
    a.end = 20;
    a.ops = "10=";
    a.packed_ops = true;
    check(polished_alignment_bound(a, {}) == 0, "Exact trace has zero cost");
    a.ops = "2X3I4D1=";
    check(polished_alignment_bound(a, {}) == 9, "All nonmatch bases count");
    a.ops = "10M";
    bool rejected = false;
    try {
      (void)polished_alignment_bound(a, {});
    } catch (const std::runtime_error &) {
      rejected = true;
    }
    check(rejected, "Bounds reject unsupported packed trace operations");
  }
  {
    // Search bounds must preserve the canonical trace, not just edit distance:
    // repeat indel placement can change downstream polishing evidence.
    std::mt19937 rng(817);
    for (size_t trial = 0; trial < 1000; ++trial) {
      std::string q, r;
      for (size_t i = 0; i < 50 + trial % 200; ++i)
        q += "AACCGT"[rng() % 6];
      r = q;
      for (size_t i = 0; i < 8; ++i) {
        size_t p = rng() % r.size();
        if (i % 3 == 0)
          r.erase(p, 1);
        else if (i % 3 == 1)
          r.insert(p, 1, "ACGT"[rng() % 4]);
        else
          r[p] = "ACGT"[rng() % 4];
      }
      auto expected = align(q, r, 1.0);
      size_t distance =
          std::count_if(expected.begin(), expected.end(), [](char op) { return op != '='; });
      check(align(q, r, 1.0, distance) == expected, "Tight bound preserves trace");
      check(align(q, r, 1.0, distance + 3) == expected, "Loose bound preserves trace");
    }
    // Long noisy intervals exercise recursive traceback as used by UL reads.
    std::string q;
    for (size_t i = 0; i < 20000; ++i)
      q += "ACGT"[rng() % 4];
    auto r = q;
    for (size_t i = 100; i < r.size(); i += 31)
      r[i] = "ACGT"[rng() % 4];
    r.insert(10000, 100, 'A');
    auto expected = align(q, r, 0.15);
    size_t distance =
        std::count_if(expected.begin(), expected.end(), [](char op) { return op != '='; });
    check(align(q, r, 0.15, distance) == expected, "Long bounded traceback parity");
    check(align_with_bound_probe(q, r, 0.15, 3000) == expected,
          "Failed cheap probe falls back to the exact long traceback");
    r = q;
    r[127] = r[127] == 'A' ? 'C' : 'A';
    r.insert(10000, "AC");
    check(align_with_bound_probe(q, r, 0.15, 3000) == align(q, r, 0.15, 3000),
          "Successful cheap probe preserves recursive traceback");
    // Both cheap successes and fallbacks, with repeat-induced optimal ties.
    for (size_t trial = 0; trial < 150; ++trial) {
      std::string query, reference;
      for (size_t i = 0; i < 2048 + 128 * (trial % 17); ++i)
        query += trial % 2 ? "ACGT"[rng() % 4] : "AAAC"[i % 4];
      reference = query;
      for (size_t i = 0, n = trial % 3 == 0 ? 4 : trial % 3 == 1 ? 100 : 600; i < n; ++i) {
        size_t p = rng() % reference.size();
        if (i % 3 == 0)
          reference.erase(p, 1);
        else if (i % 3 == 1)
          reference.insert(p, 1, "ACGT"[rng() % 4]);
        else
          reference[p] = "ACGT"[rng() % 4];
      }
      check(align_with_bound_probe(query, reference, 1.0, 4096) ==
                align(query, reference, 1.0, 4096),
            "Bound probe preserves complete repeat/noisy traces");
    }
    bool probe_rejected = false;
    try {
      (void)align_with_bound_probe(std::string(10000, 'A'), std::string(10000, 'T'), .15, 10000);
    } catch (const std::runtime_error &) {
      probe_rejected = true;
    }
    check(probe_rejected, "Failed probes cannot loosen the error-rate cutoff");
    bool rejected = false;
    try {
      (void)align("AAAA", "TTTT", 0.1, 4);
    } catch (const std::runtime_error &) {
      rejected = true;
    }
    check(rejected, "Upper bound cannot loosen the error-rate cutoff");
  }
  {
    std::string interior;
    for (int i = 0; i < 50; ++i)
      interior += "ACGT";
    std::vector<Alignment> alns(5);
    std::vector<EndRead> reads;
    for (size_t i = 0; i < alns.size(); ++i) {
      auto &a = alns[i];
      a.id = i + 1;
      a.sequence = "CCAATTGGCC" + interior + "GGTTAACCGG";
      a.clip_left = a.clip_right = 10;
      a.begin = 0;
      a.end = interior.size();
      a.ops = cigar(std::string(interior.size(), '='));
      a.packed_ops = true;
      reads.push_back({&a, true, 10, 10});
    }
    auto reference = interior;
    auto added = extend_ends(reference, reads, 1, {}, 5, 100, .15, true, true, true);
    check(added.left == 8 && added.right == 8, "Both ends stop before truncated terminal runs");
    check(reference == "AATTGGCC" + interior + "GGTTAACC", "End extension preserves interior");
    for (auto &a : alns) {
      size_t nm;
      md(a, reference, nm);
      check(nm == 0 && a.clip_left == 2 && a.clip_right == 2, "End traces and clips updated");
    }
    // Four molecules cannot establish a five-molecule extension, even with
    // repeated placement records of one molecule.
    for (auto &a : alns) {
      a.clip_left = a.clip_right = 10;
      a.begin = 0;
      a.end = interior.size();
      a.ops = cigar(std::string(interior.size(), '='));
    }
    alns.back().id = alns.front().id;
    reference = interior;
    added = extend_ends(reference, reads, 1, {}, 5, 100, .15, true, true, true);
    check(added.left == 0 && added.right == 0 && reference == interior,
          "Distinct molecule depth required");
    alns.back().id = 5;
    reads.back().eligible = false;
    added = extend_ends(reference, reads, 1, {}, 5, 100, .15, true, true, true);
    check(added.left == 0 && added.right == 0, "Unknown placements cannot establish ends");
  }
  check(local_hpc_votes(std::string(2000, '='), 500, .15).empty(), "Exact trace fast path");
  check(local_hpc_votes("", 500, .15).empty(), "Empty trace");
  std::string damaged(2000, '=');
  for (size_t i = 1400; i < damaged.size(); i += 3)
    damaged[i] = "XID"[(i / 3) % 3];
  auto local = local_hpc_votes(damaged, 100, .15);
  check(local[500] && !local[1900], "Preserve clean prefix; reject damaged tail");
  auto reversed = damaged;
  std::reverse(reversed.begin(), reversed.end());
  auto backward = local_hpc_votes(reversed, 100, .15);
  std::reverse(backward.begin(), backward.end());
  check(local == backward, "Local quality is orientation symmetric");
  // Compare the rolling implementation with a direct count at every position,
  // including short traces, insertions, deletions, and truncated terminal windows.
  for (size_t radius : {1u, 7u, 5000u}) {
    auto observed = local_hpc_votes(damaged, radius, .15);
    for (size_t i = 0; i < damaged.size(); ++i) {
      size_t b = i > radius ? i - radius : 0;
      size_t e = i + std::min(radius, damaged.size() - i - 1) + 1;
      auto errors =
          std::count_if(damaged.begin() + b, damaged.begin() + e, [](char c) { return c != '='; });
      check(bool(observed[i]) == (damaged[i] == '=' && errors <= .15 * (e - b)),
            "Rolling local quality equals reference implementation");
    }
  }
  std::istringstream model_input("HPC_RUN_MODEL_V1 3 5\n"
                                 "A 1 100 .01 .96 .02 .01\n"
                                 "A 2 100 .01 .25 .4 .34\n"
                                 "A 3 100 .01 .02 .8 .17\n");
  auto model = RunModel::read(model_input);
  check(model.estimate('A', {{2, 5}}, 2) == 3, "Calibrated single-allele likelihood");
  check(model.estimate_single('A', 2, 5) == 3, "Allocation-free single-allele likelihood");
  check(model.estimate_single('A', 2, 4) == 2, "Single-allele low-depth fallback");
  check(model.estimate('A', {{2, 4}, {3, 1}}, 2) == 3, "Calibrated mixed likelihood");
  check(model.estimate('A', {{2, 4}}, 2) == 2, "Low-depth model fallback");
  check(model.estimate('C', {{2, 5}}, 2) == 2, "Unmodeled base fallback");
  check(model.estimate('A', {{4, 5}}, 4) == 4, "Unmodeled true-length fallback");
  const std::string primary_row = "A 1 100 .01 .96 .02 .01\n";
  const std::string signed_header = "HPC_RUN_MODEL_V2 3 5 1 .001 129\n";
  std::istringstream signed_input(signed_header + primary_row +
                                  "tail A 2 0 .1 1 .9\n"
                                  "tail A 3 -1 1\n"
                                  "tail A 4 -1 1\n");
  const auto signed_model = RunModel::read(signed_input);
  check(signed_model.estimate_single('A', 1, 5) == 1, "Tail preserves primary model");
  check(signed_model.estimate_single('A', 2, 5) == 3, "Signed tail uses neighboring candidates");
  check(signed_model.estimate('A', {{2, 6}, {3, 1}}, 2) == 3, "Signed tail scores mixed reads");
  check(signed_model.estimate_single('A', 2, 4) == 2, "Signed tail honors model depth");
  check(signed_model.estimate('A', {{2, 3}, {3, 1}}, 2) == 2, "Mixed tail low-depth fallback");
  check(signed_model.estimate_single('A', 5, 5) == 5, "Single-allele tail-range fallback");
  check(signed_model.estimate('A', {{4, 2}, {5, 5}}, 5) == 5, "Mixed tail-range fallback");
  check(signed_model.uncertain('A', {{2, 9}}) == false, "Tail preserves uncertainty policy");
  check(signed_model.uncertain('A', {{2, 8}, {3, 2}}), "Mixed tail uses original uncertainty");
  for (const std::string &bad :
       {std::string("HPC_RUN_MODEL_V1 3 5\nA 2 1 .1 .2 .3 .4\n"),
        std::string("HPC_RUN_MODEL_V1 3 5\nA 1 1 0 .2 .3 .5\n"),
        std::string("HPC_RUN_MODEL_V1 3 5\nA 1 1 .1 .2 .3 .5\n"), signed_header + primary_row,
        signed_header + primary_row + "tail A 2 -2 1\n",
        signed_header + primary_row + "tail A 2 0 .25 0 .75\n",
        signed_header + primary_row + "tail A 2 0 .25 1\n",
        signed_header + primary_row + "tail A 2 0 1\ntail A 2 1 1\n",
        signed_header + primary_row + "tail C 2 0 1\n"}) {
    bool invalid = false;
    try {
      std::istringstream input(bad);
      RunModel::read(input);
    } catch (const std::runtime_error &) {
      invalid = true;
    }
    check(invalid, "Malformed run model rejected");
  }
  // Exercise each free-overhang direction independently: swapping edlib query
  // and target must not invert insertion/deletion semantics in our read trace.
  auto left = align_boundary("TGCACGT", "ACGT", true, false, 0.15);
  check(left.query_begin == 3 && left.query_end == 7 && left.ops == "====",
        "Left overhang clipping");
  auto right = align_boundary("ACGTCAC", "ACGT", false, true, 0.15);
  check(right.query_begin == 0 && right.query_end == 4 && right.ops == "====",
        "Right overhang clipping");
  auto both = align_boundary("TGCACGTCAC", "ACGT", true, true, 0.15);
  check(both.query_begin == 3 && both.query_end == 7 && both.ops == "====", "Both overhangs");
  // A fixed inward anchor with equal-scoring outer endpoints is clipping
  // uncertainty. Choose the shortest optimal endpoint on either strand/end.
  auto tied_right = align_boundary("ACGTACGTACGT", "ACGTACGA", false, true, .15);
  check(tied_right.query_begin == 0 && tied_right.query_end == 7 && tied_right.ops == "=======D",
        "One-sided tied right endpoint");
  auto tied_left = align_boundary("TGCATGCATGCA", "AGCATGCA", true, false, .15);
  check(tied_left.query_begin == 5 && tied_left.query_end == 12 && tied_left.ops == "D=======",
        "One-sided tied left endpoint");
  auto better_later = align_boundary("ACGTACGA", "ACGTACGA", false, true, .15);
  check(better_later.query_end == 8 && better_later.ops == "========",
        "Shorter endpoint cannot override better alignment");
  for (bool two_sided : {false, true}) {
    bool refused = false;
    try {
      // Two exact distant copies remain ambiguous in infix mode; prefix mode
      // must not skip an incompatible inward anchor to reach a later match.
      align_boundary(two_sided ? "ACGTACGT" : "TTTTACGT", "ACGT", two_sided, true, 0);
    } catch (const std::runtime_error &) {
      refused = true;
    }
    check(refused, "Boundary locus protection");
  }
  check(locate("ACGT", "TTACGTAA", 0.15) == 2, "Infix location");
  check(locate("ACGT", "ACGTACGT", 0.15) == -1, "Repeated anchor rejected");
  check(offset_cluster({5608, 5609, 5608, 5608}) == 5608, "Offset cluster");
  bool rejected = false;
  try {
    offset_cluster({0, 100, 200});
  } catch (const std::runtime_error &) {
    rejected = true;
  }
  check(rejected, "Conflicting offsets rejected");
  auto r = encode("AAAAACCGTTT");
  check(r.bases == "ACGT" && r.lengths == std::vector<uint32_t>({5, 2, 1, 3}), "RLE");
  check(encode(std::string(1000, 'A')).lengths[0] == 1000, "Long run");
  check(reverse_complement(reverse_complement("AACGTN")) == "AACGTN", "Reverse complement");
  check(tier_of("abc/ccs", {{"hifi", "*/ccs"}, {"other", "*"}}) == 0, "Glob slash matching");
  check(tier_of("abc", {{"first", "a*"}, {"second", "*"}}) == 0, "First rule");
  check(tier_of("xyz", {{"first", "a*"}}) == -1, "Unmatched");
  // The empirical mode is neither an arithmetic average nor pooled tier voting.
  check(call({{{5, 3}, {6, 2}, {20, 1}}}, 1).length == 5, "Mode");
  check(call({{{8, 1}}, {{5, 100}}}, 1).length == 8, "Tier precedence");
  check(call({{}, {{5, 100}}}, 1).tier == 1, "Fallback");
  check(call({{{8, 1}}, {{5, 100}}}, 2).tier == 1, "Support threshold");
  check(call({{{4, 2}, {6, 2}}}, 1).length == 4, "Deterministic tie");
  check(call({{{25, 12}, {26, 9}, {27, 4}, {24, 3}, {23, 1}, {29, 1}}}, 1, true).length == 26,
        "Experimental rounded mean uses the full distribution");
  check(call({{{8, 1}}, {{5, 100}}}, 1, true).length == 8,
        "Experimental mean preserves tier precedence");
  auto insertion = align("ACGAT", "ACGT", 1);
  check(insertion == "===I=", "Edlib insertion orientation");
  auto deletion = align("ACGT", "ACGAT", 1);
  check(deletion == "===D=", "Edlib deletion orientation");
  Alignment a;
  a.sequence = "ACGAT";
  a.ops = insertion;
  a.end = 4;
  size_t nm = 0;
  check(md(a, "ACGT", nm) == "4" && nm == 1, "MD insertion");
  // Crop inside a read, keeping an insertion at the left edge, but not at the
  // right edge. Reference coordinates and query clips must remain independent.
  Alignment cropped;
  cropped.sequence = "ACGAT";
  cropped.ops = "===I=";
  cropped.end = 4;
  check(crop_alignment(cropped, 3, 4) && cropped.begin == 0 && cropped.end == 1 &&
            cropped.clip_left == 3 && cropped.clip_right == 0,
        "Crop insertion at left boundary");
  check(md(cropped, "T", nm) == "1" && nm == 1, "Cropped insertion NM/MD");
  cropped = a;
  check(crop_alignment(cropped, 0, 3) && cropped.clip_right == 2 && md(cropped, "ACG", nm) == "3" &&
            nm == 0,
        "Crop insertion at right boundary");
  cropped.sequence = "ACT";
  cropped.shared_sequence.reset();
  cropped.ops = "==D=";
  cropped.packed_ops = false;
  cropped.begin = 0;
  cropped.end = 4;
  cropped.clip_left = cropped.clip_right = 0;
  check(!crop_alignment(cropped, 2, 3), "Do not export deletion-only crop");
  // Six spanning reads give a high-confidence allele; alternate strands ensure
  // packing the trace does not accidentally change strand-support decisions.
  std::vector<Alignment> reads(6);
  for (size_t i = 0; i < reads.size(); ++i) {
    reads[i].sequence = "ACAT";
    reads[i].ops = "==X=";
    reads[i].end = 4;
    reads[i].reverse = i % 2;
  }
  auto edits = polish("ACGT", reads, 1, 5, 0.9, 20);
  check(edits.size() == 1 && hpc::apply("ACGT", edits) == "ACAT", "Substitution polishing");
  std::vector<const Alignment *> packed;
  for (auto &x : reads) {
    x.ops = cigar(x.ops);
    x.packed_ops = true;
    packed.push_back(&x);
  }
  check(polish("ACGT", packed, 1, 5, 0.9, 20).size() == 1, "Packed polishing without copies");
  for (auto &x : reads) {
    check(md(x, "ACGT", nm) == "2G1" && nm == 1, "Packed MD");
    x.packed_ops = false;
  }
  check(expand_cigar("10=2I3D1X") == std::string(10, '=') + "IIDDDX", "Packed trace roundtrip");
  for (auto &x : reads) {
    x.sequence = "ACCGT";
    x.ops = "==I==";
  }
  check(polish("ACGT", reads, 1, 5, 0.9, 20).empty(), "Do not repolish homopolymers");
  for (auto &x : reads) {
    x.sequence = "ACAGT";
    x.ops = "==I==";
  }
  edits = polish("ACGT", reads, 1, 5, 0.9, 20);
  check(edits.size() == 1 && hpc::apply("ACGT", edits) == "ACAGT" && lift(4, edits) == 5,
        "Non-HPC insertion");
  std::cout << "core tests passed\n";
  // Check both accepted large edits and the first rejected size at the limit.
  for (size_t length : {size_t(200), size_t(500), size_t(501)}) {
    std::string insert;
    for (size_t i = 0; i < length; ++i)
      insert += (i % 2 ? 'T' : 'A');
    for (auto &x : reads) {
      x.sequence = "AC" + insert + "GT";
      x.ops = "==" + std::string(length, 'I') + "==";
      x.end = 4;
    }
    auto large = polish("ACGT", reads, 1, 5, 0.9, 500);
    check(large.size() == (length <= 500 ? 1 : 0), "Large insertion size limit");
    if (!large.empty())
      check(hpc::apply("ACGT", large) == reads[0].sequence, "Large insertion application");
    std::string ref = "AC" + insert + "GT";
    for (auto &x : reads) {
      x.sequence = "ACGT";
      x.ops = "==" + std::string(length, 'D') + "==";
      x.end = ref.size();
    }
    large = polish(ref, reads, 1, 5, 0.9, 500);
    check(large.size() == (length <= 500 ? 1 : 0), "Large deletion size limit");
    if (!large.empty())
      check(hpc::apply(ref, large) == "ACGT", "Large deletion application");
  }
  // Differential depth check: indexed spanning counts must match a brute-force scan.
  std::mt19937 rng(123);
  std::string reference;
  for (size_t i = 0; i < 200; ++i)
    reference += "ACGT"[i % 4];
  for (size_t trial = 0; trial < 100; ++trial) {
    std::vector<Alignment> sample;
    unsigned depth[2][2]{}, votes[2][2]{};
    for (size_t i = 0; i < 40; ++i) {
      Alignment a;
      a.begin = rng() % 105;
      a.end = a.begin + 1 + rng() % (200 - a.begin);
      a.tier = rng() % 2;
      a.reverse = rng() % 2;
      a.sequence = reference.substr(a.begin, a.end - a.begin);
      a.ops = std::string(a.sequence.size(), '=');
      bool supports = rng() % 5 != 0;
      if (a.begin <= 100 && a.end > 100 && supports) {
        a.sequence[100 - a.begin] = 'G';
        a.ops[100 - a.begin] = 'X';
      }
      if (a.begin < 100 && a.end > 101) {
        ++depth[a.tier][a.reverse];
        if (supports)
          ++votes[a.tier][a.reverse];
      }
      a.ops = cigar(a.ops);
      a.packed_ops = true;
      sample.push_back(std::move(a));
    }
    bool expect = false;
    int tier = -1;
    for (int t = 0; t < 2; ++t)
      if (depth[t][0] + depth[t][1] >= 3) {
        auto n = votes[t][0] + votes[t][1];
        expect = n >= 3 && double(n) / (depth[t][0] + depth[t][1]) >= 0.6 &&
                 (!depth[t][0] || !depth[t][1] || (votes[t][0] && votes[t][1]));
        tier = t;
        break;
      }
    auto result = polish(reference, sample, 2, 3, 0.6, 500);
    check(result.size() == size_t(expect), "Indexed depth agrees with brute force");
    if (expect)
      check(result[0].tier == tier && result[0].depth == depth[tier][0] + depth[tier][1],
            "Indexed tier depth");
  }
}
