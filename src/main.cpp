// SPDX-License-Identifier: MIT-0
// Pipeline: package prepass -> per-tig offset -> batched HPC votes -> expansion
// -> optional raw alignment/polish -> optional final-reference CRAM export.
#include "core.hpp"
#include "coverage_guard.hpp"
#include "hp_refinement.hpp"
#include "repeat_refinement.hpp"
#include "hp_flanks.hpp"
#include "offsets.hpp"
#include "options.hpp"
#include "io.hpp"
#include "parallel.hpp"
#include "sqStore.H"
#include "tgTig.H"
#include "files.H"
#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iomanip>
#include <limits>
#include <tuple>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <sys/wait.h>
#include <sys/resource.h>
#include <unistd.h>

namespace fs = std::filesystem;
using namespace hpc;
static void require(bool b, const std::string &s) {
  if (!b)
    throw std::runtime_error(s);
}
struct ReadOwner {
  // Placements share immutable sequence storage; construct reverse orientation
  // once per read only when needed. Work objects keep it alive after this map clears.
  struct Read {
    std::string name;
    std::shared_ptr<const std::string> sequence, reverse;
  };
  std::map<uint32, Read> reads;
};
// Use native binary readers but retain only decoded sequences, not packed blobs too.
using ReadFilter = std::function<bool(tgTig &, sqRead &, ReadOwner &)>;
static bool load_package(readBuffer &input, tgTig &tig, ReadOwner *owner,
                         const ReadFilter &retain = {}) {
  // Native packages contain children+1 read records, including a redundant first
  // record. Consume every record, but retain each ID only once. A null owner is
  // the metadata prepass; the reusable sqRead then holds just one decoded record.
  if (!tig.loadFromBuffer(&input))
    return false;
  sqRead read;
  for (uint32_t i = 0; i <= tig.numberOfChildren(); ++i) {
    sqStore::sqStore_loadReadFromBuffer(&input, &read);
    if (owner && !owner->reads.count(read.sqRead_readID()) &&
        (!retain || retain(tig, read, *owner)))
      owner->reads.emplace(read.sqRead_readID(),
                           ReadOwner::Read{read.sqRead_name(),
                                           std::make_shared<const std::string>(
                                               read.sqRead_sequence(sqRead_raw | sqRead_normal)),
                                           {}});
  }
  return true;
}
static void memory_stage(const std::string &stage) {
  // ru_maxrss is a process high-water mark, not current usage. macOS reports
  // bytes; Linux reports KiB. This does not include simultaneous child RSS.
  rusage u{};
  getrusage(RUSAGE_SELF, &u);
  double bytes = u.ru_maxrss;
#ifndef __APPLE__
  bytes *= 1024;
#endif
  std::cerr << "[memory] " << stage << " peak_rss_GiB=" << bytes / (1024.0 * 1024 * 1024) << '\n';
}
struct Work {
  // hbegin/hend start in packaged HPC layout space, then become template-relative.
  // rle is batch-local scratch; trace changes from expanded ops to packed CIGAR
  // after voting. Alignment::ops has its own explicit packed_ops discriminator.
  Alignment a;
  size_t hbegin = 0, hend = 0;
  size_t original_clip_left = 0, original_clip_right = 0;
  size_t predicted_query_begin = 0;
  HpcInterval original_hpc; // Set only when a failed placement was recovered.
  Rle rle;
  std::string trace, reason;
  bool boundary_left = false, boundary_right = false;
  bool unique = false;
  bool force_raw_alignment = false;
  bool raw_alignment_attempted = false;
  unsigned placements = 0;
};
static auto placement_key(tgPosition *p) {
  // Same ID alone is not a duplicate: distinct loci/strands must survive for CRAM.
  return std::make_tuple(p->ident(), p->min(), p->max(), p->isReverse(), p->_askip, p->_bskip);
}
static unsigned placement_mapq(unsigned n) {
  // Equal alternatives imply P(wrong)=1-1/n. The unique cap of 60 is a user
  // convention, not a confidence estimate calibrated from alignment scores.
  if (n == 0)
    return 0;
  if (n == 1)
    return 60;
  return unsigned(std::lround(-10 * std::log10(1.0 - 1.0 / n)));
}
// Shared lookup for region planning and full calling. Template identifiers use
// the packaged tig ID; output naming remains independent of the accepted prefix.
static std::string template_for(tgTig &tig, const std::map<std::string, std::string> &templates) {
  std::string ref(tig.bases() ? tig.bases() : "", tig._basesLen);
  auto it = templates.end();
  for (const auto &prefix : {std::string("tig"), std::string(""), std::string("piece")}) {
    std::ostringstream key;
    key << prefix << std::setfill('0')
        << std::setw(prefix == "tig"     ? 8
                     : prefix == "piece" ? 6
                                         : 0)
        << tig.tigID();
    it = templates.find(key.str());
    if (it != templates.end())
      break;
  }
  if (it != templates.end()) {
    require(ref.empty() || ref == it->second, "Embedded/external template mismatch");
    ref = it->second;
  }
  return ref;
}
enum class OffsetMethod {
  WholeRead,
  Internal,
  TemplateAnchor,
  Layout,
  LocalLayout,
  Spatial,
  Imported
};
struct Offset {
  int64_t value = 0;
  size_t attempted = 0, placed = 0, validated = 0;
  bool sparse = false;
  size_t repeat_period = 0;
  OffsetMethod method = OffsetMethod::WholeRead;

  bool is_layout_rescue() const {
    return method == OffsetMethod::Layout || method == OffsetMethod::LocalLayout;
  }

  const char *diagnostic_method() const {
    switch (method) {
    case OffsetMethod::Imported:
      return "LAYOUT_CSV";
    case OffsetMethod::Spatial:
      return "SPATIAL_VALIDATION";
    case OffsetMethod::TemplateAnchor:
      return "TEMPLATE_ANCHOR";
    case OffsetMethod::LocalLayout:
      return "LOCAL_LAYOUT";
    case OffsetMethod::Layout:
      return repeat_period ? "REPEAT_LAYOUT" : "LAYOUT_OVERLAP";
    case OffsetMethod::Internal:
      return "INTERNAL_OVERLAP";
    case OffsetMethod::WholeRead:
      return sparse ? "SPARSE" : "VALIDATED";
    }
    throw std::logic_error("Unknown offset method");
  }
};

// Check the full HPC template before any regional crop.
static std::optional<Offset> imported_offset(const std::map<uint32_t, LayoutOffset> &offsets,
                                             uint32_t tig, size_t length) {
  auto row = offsets.find(tig);
  if (row == offsets.end()) {
    std::cerr << "tig " << tig << ": inferring template offset (no layout CSV row)\n";
    return {};
  }
  if (row->second.template_length != length) {
    std::cerr << "tig " << tig << ": inferring template offset (layout CSV length "
              << row->second.template_length << " differs from HPC template length " << length
              << ")\n";
    return {};
  }
  Offset result;
  result.value = row->second.offset;
  result.method = OffsetMethod::Imported;
  return result;
}

// Keep terminal clipping near the predicted locus when the evidence used
// to establish the origin could otherwise tie at another repeat copy.
static BoundaryAlignment align_offset_boundary(const Offset &offset, const Work &w,
                                               const std::string &query, const std::string &target,
                                               double max_error) {
  if (offset.repeat_period)
    return align_repeat_boundary(query, target, w.boundary_left, w.boundary_right,
                                 w.predicted_query_begin, offset.repeat_period, max_error);
  if (offset.method == OffsetMethod::TemplateAnchor)
    return align_marker_boundary(query, target, w.boundary_left, w.boundary_right,
                                 w.predicted_query_begin, max_error);
  // With a supplied origin, keep an enclosing read near its layout position.
  // Unconstrained infix alignment can tie across copies of a terminal repeat.
  if (offset.method == OffsetMethod::LocalLayout ||
      (offset.method == OffsetMethod::Imported && w.boundary_left && w.boundary_right))
    return align_layout_boundary(query, target, w.boundary_left, w.boundary_right,
                                 w.predicted_query_begin, offset_local_span, max_error);
  return align_boundary(query, target, w.boundary_left, w.boundary_right, max_error);
}

static void align_hpc_read(Work &w, const Offset &offset, const std::string &ref,
                           const std::string &seq, double max_error) {
  auto target = ref.substr(w.hbegin, w.hend - w.hbegin);
  if (!w.boundary_left && !w.boundary_right) {
    w.trace = align(w.rle.bases, target, max_error);
    return;
  }
  auto a = align_offset_boundary(offset, w, w.rle.bases, target, max_error);
  const size_t b = w.rle.offsets.at(a.query_begin), e = w.rle.offsets.at(a.query_end);
  require(e > b, "Empty boundary overlap");
  // Existing raw clips are additive and retain SAM orientation.
  w.rle = encode(seq.substr(b, e - b));
  w.a.clip_left += b;
  w.a.clip_right += seq.size() - e;
  w.trace = std::move(a.ops);
}

static bool reanchor_hpc_read(Work &w, const std::string &ref, const std::string &seq,
                              double max_error) {
  if (!w.unique)
    return false;
  const int64_t old_begin = w.boundary_left ? -int64_t(w.predicted_query_begin) : int64_t(w.hbegin);
  auto begin = recover_hpc_start(w.rle.bases, ref, old_begin);
  if (!begin)
    return false;
  int64_t end = *begin + int64_t(w.rle.bases.size());
  if (end <= 0 || *begin >= int64_t(ref.size()))
    return false;
  auto original =
      std::tie(w.hbegin, w.hend, w.boundary_left, w.boundary_right, w.predicted_query_begin);
  const auto saved =
      std::make_tuple(w.hbegin, w.hend, w.boundary_left, w.boundary_right, w.predicted_query_begin);
  original = std::make_tuple(std::max<int64_t>(0, *begin), std::min<int64_t>(ref.size(), end),
                             *begin<0, end> int64_t(ref.size()), std::max<int64_t>(0, -*begin));
  Offset local;
  local.method = OffsetMethod::LocalLayout;
  try {
    align_hpc_read(w, local, ref, seq, max_error);
    w.original_hpc = {std::get<0>(saved), std::get<1>(saved)};
    return true;
  } catch (const std::runtime_error &) {
    original = saved;
    return false;
  }
}

static std::string offset_query(const Work &w) {
  const auto &a = w.a;
  return encode(a.bases().substr(a.clip_left, a.bases().size() - a.clip_left - a.clip_right)).bases;
}

using OffsetSeedRank = std::tuple<int, bool, size_t, uint32_t>;
static OffsetSeedRank offset_seed_rank(int tier, uint32_t id, size_t begin, size_t end,
                                       size_t layout_length, size_t template_length) {
  size_t margin = layout_length > template_length ? layout_length - template_length : 0;
  return {tier, begin < margin || end > template_length, begin, id};
}

static constexpr size_t offset_seed_limit = 32;
using OffsetIdSample = std::set<std::pair<uint64_t, uint32_t>>;
static uint32_t add_offset_sample(OffsetIdSample &sample, uint32_t id) {
  sample.emplace(offset_sample_key(id), id);
  if (sample.size() <= 64)
    return 0;
  auto worst = std::prev(sample.end());
  auto removed = worst->second;
  sample.erase(worst);
  return removed;
}

// A small sample from separated layout windows is independent of the
// left-biased origin search. Use the same sample in full and regional runs.
static constexpr size_t spatial_radius = 65536;
struct OffsetWindowSample {
  using Rank = std::tuple<int, size_t, uint32_t>; // Tier, distance from window center, ID.
  static constexpr size_t windows = 4, reads_per_window = 4;
  size_t layout_length;
  size_t template_length;
  std::array<std::set<Rank>, windows> ranks;

  // Return an evicted ID (possibly id itself), or zero if nothing was evicted.
  uint32_t add(uint32_t id, int tier, size_t begin, size_t end) {
    if (template_length < windows * spatial_radius || end - begin < 4096)
      return id;
    const size_t width = (layout_length + windows - 1) / windows;
    auto mid = begin + (end - begin) / 2;
    auto window = std::min(mid / width, windows - 1);
    auto center = window * width + width / 2;
    auto &group = ranks[window];
    group.emplace(tier, mid > center ? mid - center : center - mid, id);
    if (group.size() <= reads_per_window)
      return 0;
    auto worst = std::prev(group.end());
    uint32_t removed = std::get<2>(*worst);
    group.erase(worst);
    return removed;
  }

  bool contains(uint32_t id) const {
    for (const auto &group : ranks)
      for (const auto &rank : group)
        if (std::get<2>(rank) == id)
          return true;
    return false;
  }
};

static Offset validate_spatial_offset(const Offset &initial, const OffsetWindowSample &sample,
                                      const std::vector<Work> &reads, const std::string &ref,
                                      double max_error) {
  // Exact-copy and overlap rescues already use different evidence and
  // clipping rules. This check protects the fast unique-read paths.
  if (initial.sparse || initial.is_layout_rescue() || ref.size() < sample.windows * spatial_radius)
    return initial;
  std::map<uint32_t, const Work *> chosen;
  for (const auto &w : reads)
    if (w.unique && w.reason.empty() && sample.contains(w.a.id))
      chosen.emplace(w.a.id, &w);

  struct Window {
    int64_t value;
    std::vector<std::pair<const Work *, int64_t>> votes;
  };
  std::vector<Window> windows;
  std::vector<int64_t> origins;
  std::set<std::string> seen;
  size_t attempted = 0;
  for (const auto &group : sample.ranks) {
    std::vector<int64_t> estimates;
    Window evidence{};
    for (const auto &[tier, distance, id] : group) {
      const auto &w = *chosen.at(id);
      if (!seen.insert(offset_molecule(w.a.name, id)).second)
        continue;
      auto q = offset_query(w);
      if (q.size() < 4096)
        continue;
      q.resize(4096);
      const int64_t predicted = int64_t(w.hbegin) - initial.value;
      const int64_t lo = std::max<int64_t>(0, predicted - int64_t(spatial_radius));
      const int64_t hi =
          std::min<int64_t>(ref.size(), predicted + int64_t(spatial_radius) + int64_t(q.size()));
      if (hi - lo < int64_t(q.size()))
        continue;
      ++attempted;
      auto pos = locate(q, ref.substr(lo, hi - lo), max_error);
      if (pos >= 0) {
        auto origin = int64_t(w.hbegin) - (lo + pos);
        estimates.push_back(origin);
        evidence.votes.emplace_back(&w, origin);
      }
    }
    try {
      evidence.value = offset_cluster(std::move(estimates), 2);
      origins.push_back(evidence.value);
      windows.push_back(std::move(evidence));
    } catch (const std::runtime_error &) {
      // Uninformative or internally conflicting windows cannot vote.
    }
  }
  int64_t alternative;
  try {
    alternative = offset_cluster(std::move(origins), 2);
  } catch (const std::runtime_error &) {
    return initial;
  }
  if (std::abs(alternative - initial.value) <= offset_local_span)
    return initial;

  // Confirm the alternative on complete predicted overlaps. A 4-kb
  // match can propose an origin but cannot accept it by itself.
  size_t validated_windows = 0, validated_reads = 0;
  for (const auto &window : windows) {
    if (std::abs(window.value - alternative) > 20)
      continue;
    size_t count = 0;
    for (const auto &[w, estimate] : window.votes)
      if (std::abs(estimate - alternative) <= 20 &&
          score_offset_overlap_local(offset_query(*w), ref, w->hbegin, w->hend, alternative,
                                     max_error)
              .overlap)
        ++count;
    if (count >= 2) {
      ++validated_windows;
      validated_reads += count;
    }
  }
  if (validated_windows < 2 || validated_windows * 4 < windows.size() * 3)
    return initial;
  std::cerr << "offset validation: replacing " << initial.value << " with " << alternative << " ("
            << validated_reads << " reads across " << validated_windows << " of " << windows.size()
            << " informative windows)" << '\n';
  Offset result;
  result.value = alternative;
  result.attempted = attempted;
  result.placed = result.validated = validated_reads;
  result.method = OffsetMethod::Spatial;
  return result;
}

using OffsetQueryKey = std::tuple<uint32_t, bool, size_t, size_t>;
static OffsetQueryKey offset_query_key(const Work &w) {
  return {w.a.id, w.a.reverse, w.a.clip_left, w.a.clip_right};
}
// Use the same placement rows for all joint votes. An exact period permits
// reuse only when the entire read window and reference phase match.
static void score_offset_rows(std::vector<OffsetRow> &rows, const std::vector<Work> &work,
                              const std::vector<size_t> &selected,
                              const std::vector<int64_t> &candidates, const std::string &ref,
                              double max_error, OffsetMethod method, size_t period = 0) {
  using ScoreKey = std::tuple<OffsetQueryKey, size_t, size_t>;
  std::map<ScoreKey, OffsetScore> cache;
  rows.resize(selected.size());
  auto score =
      method == OffsetMethod::LocalLayout ? score_offset_overlap_local : score_offset_overlap;
  for (size_t i = 0; i < selected.size(); ++i) {
    const auto &w = work[selected[i]];
    auto q = offset_query(w);
    auto &row = rows[i];
    row.molecule = offset_molecule(w.a.name, w.a.id);
    row.tier = w.a.tier;
    row.unique = w.unique;
    row.scores.clear();
    row.scores.reserve(candidates.size());
    for (auto origin : candidates) {
      int64_t begin = int64_t(w.hbegin) - origin;
      int64_t end = int64_t(w.hend) - origin;
      if (period && begin >= 0 && end <= int64_t(ref.size())) {
        ScoreKey key{offset_query_key(w), size_t(begin) % period, size_t(end - begin)};
        auto [it, inserted] = cache.try_emplace(key);
        if (inserted)
          it->second = score(q, ref, w.hbegin, w.hend, origin, max_error);
        row.scores.push_back(it->second);
      } else {
        row.scores.push_back(score(q, ref, w.hbegin, w.hend, origin, max_error));
      }
    }
  }
}

static Offset joint_result(Offset result, const OffsetChoice &choice, size_t attempted,
                           OffsetMethod method) {
  result.value = choice.value;
  result.attempted = attempted;
  result.placed = result.validated = choice.support;
  result.repeat_period = choice.repeat_period;
  result.method = method;
  return result;
}

// Compare tied sequence loci using the layout-predicted read windows.
// Exact repeats may compress equivalent hypotheses to the established extrema.
static OffsetChoice sequence_offset_choice(const std::vector<Work> &work,
                                           const std::vector<size_t> &selected,
                                           const std::string &ref, size_t layout_length,
                                           size_t verified_period, double max_error,
                                           bool short_anchors) {
  const size_t period = short_anchors ? 0 : verified_period;
  std::map<std::string, OffsetAnchorRow> proposals;
  std::map<OffsetQueryKey, std::vector<size_t>> query_groups;
  for (auto i : selected)
    query_groups[offset_query_key(work[i])].push_back(i);
  for (const auto &[key, placements] : query_groups) {
    const auto &w = work[placements.front()];
    auto q = offset_query(w);
    std::vector<int64_t> starts;
    for (auto i : placements)
      starts.push_back(int64_t(work[i].hbegin));
    std::sort(starts.begin(), starts.end());
    starts.erase(std::unique(starts.begin(), starts.end()), starts.end());
    auto origins =
        discover_rescue_offsets(q, ref, starts, layout_length, period, max_error, short_anchors);
    if (origins.empty())
      continue;
    auto molecule = offset_molecule(w.a.name, w.a.id);
    if (period)
      origins = {origins.front(), origins.back()};
    auto [it, inserted] = proposals.try_emplace(molecule, OffsetAnchorRow{molecule, w.a.tier, {}});
    auto &row = it->second;
    if (inserted || w.a.tier < row.tier) {
      row.tier = w.a.tier;
      row.offsets = std::move(origins);
    } else if (w.a.tier == row.tier) {
      if (period) {
        row.offsets[0] = std::min(row.offsets[0], origins.front());
        row.offsets[1] = std::max(row.offsets[1], origins.back());
      } else {
        row.offsets.insert(row.offsets.end(), origins.begin(), origins.end());
        std::sort(row.offsets.begin(), row.offsets.end());
        row.offsets.erase(std::unique(row.offsets.begin(), row.offsets.end()), row.offsets.end());
      }
    }
  }
  if (!proposals.empty()) {
    int tier = std::numeric_limits<int>::max();
    for (const auto &[id, row] : proposals)
      tier = std::min(tier, row.tier);
    std::vector<OffsetEvidence> evidence;
    std::vector<int> tiers;
    for (const auto &[id, row] : proposals)
      if (!period || row.tier == tier) {
        evidence.push_back({uint32_t(evidence.size()), false, row.offsets});
        tiers.push_back(row.tier);
      }
    auto candidates = offset_candidates(evidence, tiers);
    std::vector<OffsetRow> rows;
    score_offset_rows(rows, work, selected, candidates, ref, max_error, OffsetMethod::LocalLayout,
                      period);
    auto choice = choose_joint_offset(candidates, rows, ref,
                                      period ? OffsetSupportPolicy::Established
                                             : OffsetSupportPolicy::SparseRescue,
                                      short_anchors && verified_period ? layout_length : 0);
    if (period)
      choice.repeat_period = period;
    std::cerr << (short_anchors && choice.repeat_period
                      ? "offset rescue: shared repeat phase, offset "
                      : "offset rescue: shared sequence proposals, offset ")
              << choice.value << ", period " << choice.repeat_period << ", support "
              << choice.support << "/" << choice.informative << ", runner-up " << choice.runner_up
              << ", tier " << choice.tier << ", candidates " << candidates.size()
              << ", short_anchors " << short_anchors << '\n';
    return choice;
  }
  throw std::runtime_error("No supported sequence proposals");
}

static bool try_unique_offset(const std::vector<Work> &work, const std::vector<size_t> &seeds,
                              const std::string &ref, double max_error, Offset &out) {
  std::vector<int64_t> estimates;
  for (size_t i : seeds) {
    if (out.attempted == offset_seed_limit)
      break;
    ++out.attempted;
    auto &w = work[i];
    auto q = offset_query(w);
    auto pos = locate(q, ref, max_error);
    if (pos < 0)
      continue;
    estimates.push_back(int64_t(w.hbegin) - pos);
    out.placed = estimates.size();
    if (out.sparse || estimates.size() < 6)
      continue;
    size_t split = estimates.size() / 2;
    try {
      auto first = offset_cluster({estimates.begin(), estimates.begin() + split});
      auto second = offset_cluster({estimates.begin() + split, estimates.end()});
      if (std::abs(first - second) > 20)
        continue;
      out.value = offset_cluster(estimates);
      out.validated = 0;
      for (size_t j = split; j < estimates.size(); ++j)
        out.validated += std::abs(estimates[j] - out.value) <= 20;
      if (out.validated >= 3)
        return true;
    } catch (const std::runtime_error &) {
    }
  }
  if (out.sparse && !estimates.empty()) {
    try {
      out.value = offset_cluster(estimates, 1);
      return true;
    } catch (const std::runtime_error &) {
      // Sparse layouts can also contain reads overhanging both template ends.
    }
  }
  // Preserve the established fast path exactly. Only unresolved offsets use
  // internal anchors; retain bounded scratch and count each read once.
  std::vector<std::vector<int64_t>> anchors;
  size_t limit = std::min(offset_seed_limit, seeds.size());
  for (size_t j = 0; j < limit; ++j) {
    auto &w = work[seeds[j]];
    auto q = offset_query(w);
    anchors.push_back(internal_offsets(q, ref, int64_t(w.hbegin)));
  }
  try {
    // Small informative samples must tolerate the outliers allowed by the
    // 75% agreement rule. Count independent reads, never individual chunks.
    size_t informative = std::count_if(anchors.begin(), anchors.end(),
                                       [](const auto &read) { return !read.empty(); });
    size_t required =
        out.sparse ? 1 : std::max<size_t>(3, std::min<size_t>(6, (3 * informative + 3) / 4));
    auto candidate = internal_offset_cluster(anchors, required);
    size_t validated = 0;
    for (size_t j = 0; j < limit; ++j) {
      if (std::none_of(anchors[j].begin(), anchors[j].end(),
                       [&](int64_t x) { return std::abs(x - candidate) <= 20; }))
        continue;
      auto &w = work[seeds[j]];
      auto q = offset_query(w);
      if (validate_offset_overlap(q, ref, w.hbegin, w.hend, candidate, max_error))
        ++validated;
    }
    if (validated >= (out.sparse ? 1u : 3u)) {
      out.value = candidate;
      out.method = OffsetMethod::Internal;
      out.validated = validated;
      out.placed = std::count_if(anchors.begin(), anchors.end(), [&](const auto &read) {
        return std::any_of(read.begin(), read.end(),
                           [&](int64_t x) { return std::abs(x - candidate) <= 20; });
      });
      std::cerr << "offset rescue: internal anchors, offset " << candidate
                << ", validated overlaps " << validated << '\n';
      return true;
    }
  } catch (const std::runtime_error &) {
    // Do not guess an offset when internal evidence is weak or contradictory.
  }
  return false;
}

// Short template-unique markers can distinguish nearly periodic copies
// after the shared overlap vote fails.
static bool try_marker_offset(const std::vector<Work> &work, const std::vector<size_t> &seeds,
                              const std::string &ref, double max_error, Offset &out) {
  if (seeds.empty())
    return false;
  const auto anchors = template_offset_anchors(ref);
  std::vector<OffsetAnchorRow> marker_rows;
  const size_t limit = std::min(offset_seed_limit, seeds.size());
  for (size_t j = 0; j < limit && !anchors.empty(); ++j) {
    const auto &w = work[seeds[j]];
    auto q = offset_query(w);
    marker_rows.push_back({offset_molecule(w.a.name, w.a.id), w.a.tier,
                           template_anchor_offsets(q, anchors, int64_t(w.hbegin))});
  }
  try {
    auto choice = choose_template_anchor_offset(marker_rows, out.sparse ? 1 : 2);
    std::set<std::string> validated;
    for (size_t j = 0; j < limit; ++j) {
      const auto &w = work[seeds[j]];
      auto q = offset_query(w);
      if (validate_offset_overlap(q, ref, w.hbegin, w.hend, choice.value, max_error))
        validated.insert(offset_molecule(w.a.name, w.a.id));
    }
    if (validated.size() >= (out.sparse ? 1u : 3u)) {
      out.value = choice.value;
      out.method = OffsetMethod::TemplateAnchor;
      out.placed = choice.support;
      out.validated = validated.size();
      std::cerr << "offset rescue: unique template anchors, offset " << out.value
                << ", anchored molecules " << choice.support << ", tier " << choice.tier
                << ", validated overlaps " << out.validated << '\n';
      return true;
    }
  } catch (const std::runtime_error &) {
    // Keep failing on missing, conflicting or insufficient independent markers.
  }
  return false;
}

enum class OffsetScope { AllTiers, UniquePrepass };
static Offset infer_offset(const std::vector<Work> &work, size_t layout_length,
                           const std::string &ref, double max_error,
                           size_t eligible_count = SIZE_MAX, bool rescue_only = false,
                           OffsetScope scope = OffsetScope::AllTiers) {
  std::vector<size_t> seeds;
  for (size_t i = 0; i < work.size(); ++i)
    if (work[i].reason.empty() && work[i].unique)
      seeds.push_back(i);
  auto rank = [&](size_t i) {
    const auto &w = work[i];
    return offset_seed_rank(w.a.tier, w.a.id, w.hbegin, w.hend, layout_length, ref.size());
  };
  std::sort(seeds.begin(), seeds.end(), [&](size_t a, size_t b) { return rank(a) < rank(b); });
  Offset out;
  out.sparse = (eligible_count == SIZE_MAX ? seeds.size() : eligible_count) < 6;
  if (!rescue_only && try_unique_offset(work, seeds, ref, max_error, out))
    return out;
  // Final rescue: known placements from each technology, including non-unique
  // ones, can anchor the coordinate transform without gaining consensus votes.
  std::map<int, std::vector<size_t>> tiers;
  for (size_t i = 0; i < work.size(); ++i) {
    const auto &w = work[i];
    if ((w.reason.empty() || w.reason == "AMBIGUOUS_PLACEMENT") && w.a.tier >= 0 &&
        w.placements > 0 && !w.a.bases().empty()) {
      tiers[w.a.tier].push_back(i);
    }
  }
  std::vector<OffsetEvidence> evidence;
  std::vector<int> evidence_tiers;
  std::vector<size_t> selected;
  // Discovery depends on sequence/orientation/clipping, not layout placement.
  // Cache relative origins and translate them for each placement. Repeated IDs
  // still retain every placement and every score row; no votes are discarded.
  std::map<OffsetQueryKey, std::vector<int64_t>> discovery_cache;
  auto relative_origins = [&](const Work &w) -> const std::vector<int64_t> & {
    auto [it, inserted] = discovery_cache.try_emplace(offset_query_key(w));
    if (inserted) {
      auto q = offset_query(w);
      it->second = discover_offsets(q, ref, 0, max_error);
    }
    return it->second;
  };
  for (auto &[tier, indices] : tiers) {
    OffsetIdSample sample;
    for (auto i : indices)
      add_offset_sample(sample, work[i].a.id);
    for (auto i : indices) {
      auto &w = work[i];
      if (!sample.count({offset_sample_key(w.a.id), w.a.id}))
        continue;
      auto origins = relative_origins(w);
      for (auto &origin : origins)
        origin += int64_t(w.hbegin);
      evidence.push_back({w.a.id, w.unique, std::move(origins)});
      evidence_tiers.push_back(tier);
      selected.push_back(i);
    }
  }
  // Score the SAME candidates against every sampled placement, not just reads
  // that proposed that candidate. This allows sparse cross-tier corroboration.
  // Only one read's compressed sequence exists at a time; the persistent matrix
  // is bounded by sampled placements x 128 candidate loci, not chromosome size.
  auto candidates = offset_candidates(evidence, evidence_tiers);
  // Fixed endpoints go first. If they disagree, score the same hypotheses
  // with bounded endpoint freedom and retain those rows for sparse rescue.
  std::vector<OffsetRow> rows;
  score_offset_rows(rows, work, selected, candidates, ref, max_error, OffsetMethod::Layout);
  for (auto method : {OffsetMethod::Layout, OffsetMethod::LocalLayout}) {
    try {
      if (method == OffsetMethod::LocalLayout)
        score_offset_rows(rows, work, selected, candidates, ref, max_error, method);
      auto choice = choose_joint_offset(candidates, rows, ref);
      std::cerr << "offset joint rescue: offset=" << choice.value << " support=" << choice.support
                << " informative=" << choice.informative << " runner_up=" << choice.runner_up
                << " candidates=" << candidates.size() << " tier=" << choice.tier
                << " local_drift=" << (method == OffsetMethod::LocalLayout)
                << " repeat_period=" << choice.repeat_period << '\n';
      return joint_result(out, choice, selected.size(), method);
    } catch (const std::runtime_error &e) {
      if (method == OffsetMethod::LocalLayout)
        std::cerr << "offset joint rescue: " << e.what() << '\n';
    }
  }
  if (try_marker_offset(work, seeds, ref, max_error, out))
    return out;
  // Sparse layouts already permit one uniquely placed whole-read anchor.
  // An enclosing read may only supply a clipped overlap; do not let a
  // conflicting non-unique placement veto that same sparse unique evidence.
  // Keep all preceding successful decisions, and retain the joint selector's
  // ambiguity veto rather than picking a candidate merely because it is first.
  if (out.sparse) {
    std::vector<OffsetRow> unique_rows;
    for (const auto &row : rows)
      if (row.unique)
        unique_rows.push_back(row);
    try {
      auto choice = choose_joint_offset(candidates, unique_rows, ref);
      // Keep local-overlap clipping for this established sparse fallback.
      choice.repeat_period = 0;
      std::cerr << "offset rescue: sparse unique overlaps, offset " << choice.value
                << ", supporting molecules " << choice.support << ", tier " << choice.tier << '\n';
      return joint_result(out, choice, selected.size(), OffsetMethod::LocalLayout);
    } catch (const std::runtime_error &) {
      // Unique evidence can itself be ambiguous; keep that failure explicit.
    }
  }
  // The regional prepass has not loaded competing placements and tiers.
  // Make this final decision only with the complete bounded sample.
  if (scope == OffsetScope::AllTiers) {
    size_t period = template_repeat_period(ref);
    // Preserve verified repeat compression first, then try the full bounded
    // locus set. Short chains are useful only when the initial loci fail.
    for (bool short_anchors : {false, true}) {
      try {
        auto choice = sequence_offset_choice(work, selected, ref, layout_length, period, max_error,
                                             short_anchors);
        return joint_result(out, choice, selected.size(),
                            choice.repeat_period ? OffsetMethod::Layout
                                                 : OffsetMethod::LocalLayout);
      } catch (const std::runtime_error &e) {
        std::cerr << "offset sequence rescue: " << e.what() << '\n';
      }
    }
  }
  throw std::runtime_error(
      "Cannot infer reliable template offset: " + std::to_string(seeds.size()) +
      " unique eligible placements, " + std::to_string(out.attempted) + " initial read attempts, " +
      std::to_string(out.placed) + " successful initial locations, " + std::to_string(rows.size()) +
      " joint-rescue placement rows");
}
// Region mode normally retains only its established unique fast-path anchors.
// On failure, reread the package with a bounded per-tier sample of known reads.
// This avoids loading a whole chromosome merely to test a small region, and
// uses the same ID sampling and placement multiplicities as whole-tig rescue.
static std::vector<Work> region_rescue_reads(const Options &o,
                                             const std::map<uint32_t, unsigned> &occurrences,
                                             const std::map<uint32_t, unsigned> &declared) {
  readBuffer input(o.input.c_str());
  while (!input.eof()) {
    tgTig t;
    ReadOwner owner;
    std::map<int, OffsetIdSample> samples;
    std::set<uint32_t> seen;
    auto retain = [&](tgTig &tig, sqRead &read, ReadOwner &storage) {
      if (tig.tigID() != o.region_tig)
        return false;
      auto id = read.sqRead_readID();
      if (!seen.insert(id).second || declared.at(id) == 0)
        return false;
      int tier = tier_of(read.sqRead_name(), o.tiers);
      if (tier < 0)
        return false;
      auto removed = add_offset_sample(samples[tier], id);
      if (removed)
        storage.reads.erase(removed);
      if (removed == id)
        return false;
      return true;
    };
    if (!load_package(input, t, &owner, retain))
      break;
    if (t.tigID() != o.region_tig)
      continue;
    std::vector<Work> result;
    for (uint32_t i = 0; i < t.numberOfChildren(); ++i) {
      auto p = t.getChild(i);
      auto it = owner.reads.find(p->ident());
      if (it == owner.reads.end() || p->_numPlacement == 0)
        continue;
      auto &rd = it->second;
      Work w;
      w.a.id = p->ident();
      w.a.name = rd.name;
      w.a.tier = tier_of(rd.name, o.tiers);
      w.placements = std::max(occurrences.at(w.a.id), declared.at(w.a.id));
      w.unique = p->_numPlacement == 1 && w.placements == 1;
      w.a.reverse = p->isReverse();
      if (w.a.reverse && !rd.reverse)
        rd.reverse = std::make_shared<const std::string>(reverse_complement(*rd.sequence));
      w.a.shared_sequence = w.a.reverse ? rd.reverse : rd.sequence;
      require(p->min() >= 0 && p->max() > p->min() && size_t(p->max()) <= t.length(),
              "Invalid layout interval in rescue anchor");
      require(p->_askip >= 0 && p->_bskip >= 0 &&
                  size_t(p->_askip) + p->_bskip < w.a.bases().size(),
              "Invalid clipping in rescue anchor");
      w.hbegin = p->min();
      w.hend = p->max();
      w.a.clip_left = p->_askip;
      w.a.clip_right = p->_bskip;
      result.push_back(std::move(w));
    }
    return result;
  }
  throw std::runtime_error("Missing region tig during offset rescue");
}
// Scan the calls after repeat refinement. For a regional run, accumulate
// draft lengths to check only runs overlapping the requested raw interval.
static std::vector<HpcInterval> guarded_gaps(const std::vector<Call> &selected,
                                             const std::vector<Work> &work, const Options &o) {
  std::vector<HpcInterval> unsupported;
  size_t gap_begin = 0, raw = 0;
  auto finish = [&](size_t end) {
    if (end - gap_begin >= unsupported_run_limit)
      unsupported.push_back({gap_begin, end});
    gap_begin = end + 1;
  };
  size_t end = 0;
  for (; end < selected.size(); ++end) {
    const auto &call = selected[end];
    if (o.region) {
      if (raw >= o.region_end)
        break;
      raw += call.length;
      if (raw <= o.region_begin) {
        gap_begin = end + 1;
        continue;
      }
    }
    if (call.tier >= 0)
      finish(end);
  }
  finish(end);
  if (unsupported.empty())
    return {};
  std::vector<HpcInterval> expected;
  for (const auto &w : work) {
    const auto placed = w.original_hpc.end ? w.original_hpc : HpcInterval{w.hbegin, w.hend};
    if (w.unique && (w.reason.empty() || w.reason == "HPC_ALIGNMENT_FAILED") &&
        placed.begin < unsupported.back().end && placed.end > unsupported.front().begin)
      expected.push_back(placed);
  }
  return covered_evidence_gaps(unsupported, expected);
}

static void report_coverage_failure(const std::string &tig, HpcInterval gap) {
  throw std::runtime_error(
      "Unsupported HPC stretch in " + tig + " [" + std::to_string(gap.begin) + "," +
      std::to_string(gap.end) + "): " + std::to_string(gap.end - gap.begin) +
      " runs with no length evidence despite at least " + std::to_string(expected_unique_depth) +
      " expected unique placements per run; check the template offset and layout");
}

static auto first_overlapping_gap(const std::vector<HpcInterval> &gaps, size_t begin) {
  return std::lower_bound(gaps.begin(), gaps.end(), begin,
                          [](HpcInterval gap, size_t pos) { return gap.end <= pos; });
}

// Clip in HPC space before lifting the trace. Query clips in the temporary
// alignment count runs; convert them with the original oriented read RLE.
static bool clip_terminal_hpc(Work &w, std::string &trace, const std::string &sequence,
                              HpcInterval retained, size_t template_length) {
  if (w.hbegin >= retained.begin && w.hend <= retained.end)
    return true;
  Alignment overlap;
  overlap.begin = w.hbegin;
  overlap.end = w.hend;
  overlap.ops = std::move(trace);
  // Preserve an insertion at the original right edge when only trimming left.
  const size_t end = retained.end + (retained.end == template_length);
  if (!crop_alignment(overlap, retained.begin, end))
    return false;
  const size_t left = w.rle.offsets.at(overlap.clip_left);
  const size_t right = w.rle.offsets.at(w.rle.bases.size() - overlap.clip_right);
  w.a.clip_left += left;
  w.a.clip_right += sequence.size() - right;
  w.hbegin = overlap.begin + retained.begin;
  w.hend = overlap.end + retained.begin;
  w.rle = encode(sequence.substr(left, right - left));
  trace = expand_cigar(overlap.ops);
  return true;
}

int main(int argc, char **argv) {
  fs::path staging;
  try {
    Options o = parse_options(argc, argv);
    auto templates = fasta(o.templates);
    const auto layout_offsets = read_layout_offsets(o.layout_offsets);
    std::map<int, RunModel> models;
    for (size_t i = 0; i < o.tiers.size(); ++i) {
      auto path = o.model_paths.find(o.tiers[i].label);
      if (path != o.model_paths.end()) {
        std::ifstream input(path->second);
        require(bool(input), "Cannot open tier model: " + path->second);
        models.emplace(i, RunModel::read(input));
      }
    }
    // Calibration observes the exact accepted HPC votes, before priority drops
    // lower tiers. Exclusions affect this diagnostic only, never consensus.
    std::map<std::string, std::set<size_t>> evidence_sites;
    std::set<uint32_t> evidence_excluded;
    if (!o.evidence_sites.empty()) {
      std::ifstream in(o.evidence_sites);
      require(bool(in), "Cannot open evidence sites");
      std::string line;
      while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#')
          continue;
        std::istringstream row(line);
        std::string name, pos, extra;
        require(bool(row >> name >> pos) && !(row >> extra), "Expected TIG RUN in evidence sites");
        require(evidence_sites[name].insert(parse_coordinate(pos)).second,
                "Duplicate evidence site");
      }
      require(in.eof(), "Cannot read evidence sites");
    }
    if (!o.evidence_exclude_reads.empty()) {
      std::ifstream in(o.evidence_exclude_reads);
      require(bool(in), "Cannot open evidence read exclusions");
      std::string id;
      while (in >> id)
        evidence_excluded.insert(parse_positive_integer(id));
      require(in.eof(), "Cannot read evidence exclusions");
    }
    std::vector<std::string> suffixes = {".fasta", ".run-calls.tsv", ".read-decisions.tsv",
                                         ".summary.json", ".template-offsets.tsv"};
    if (o.repeat_refine)
      suffixes.push_back(".repeat-refinement.tsv");
    if (o.hp_realign)
      suffixes.push_back(".hp-realignment.tsv");
    const bool extend = (o.polish || o.extend) && !o.no_extend;
    if (extend)
      suffixes.push_back(".end-extensions.tsv");
    if (o.region)
      suffixes.push_back(".region.tsv");
    if (!o.evidence_sites.empty())
      suffixes.push_back(".run-evidence.tsv");
    if (o.evidence_read_votes)
      suffixes.push_back(".run-read-votes.tsv");
    if (!models.empty())
      suffixes.push_back(".models.tsv");
    if (o.polish) {
      suffixes.push_back(".non-hpc-edits.vcf");
      suffixes.push_back(".draft.fasta");
    }
    for (const auto &s : suffixes)
      require(!fs::exists(o.output + s), "Output exists: " + o.output + s);
    if (!o.cram.empty()) {
      require(!fs::exists(o.cram) && !fs::exists(o.cram + ".crai"), "CRAM output exists");
      require(!fs::exists(o.output + ".fasta.fai"), "FASTA index exists");
    }
    // Stage beside the prefix for rename-based publication. Failures retain the
    // directory for diagnosis; publication across multiple files is not atomic.
    std::string temp = o.output + ".work.XXXXXX";
    std::vector<char> tmp(temp.begin(), temp.end());
    tmp.push_back(0);
    require(mkdtemp(tmp.data()) != nullptr, "Cannot create staging directory beside output");
    staging = tmp.data();
    std::map<std::string, std::ofstream> outputs;
    for (auto &s : suffixes) {
      outputs[s].open(staging / ("assembly" + s));
      require(bool(outputs[s]), "Cannot create output");
      outputs[s].exceptions(std::ios::badbit | std::ios::failbit);
    }
    auto &fa = outputs[".fasta"];
    auto &calls = outputs[".run-calls.tsv"];
    auto &decisions = outputs[".read-decisions.tsv"];
    if (extend)
      outputs[".end-extensions.tsv"] << "tig\toriginal_draft_length\tleft_added\tright_added\tleft_"
                                        "candidates\tright_candidates\n";
    if (!models.empty()) {
      outputs[".models.tsv"] << "tier\tmodel_path\n";
      for (const auto &[label, path] : o.model_paths)
        outputs[".models.tsv"] << label << '\t' << path << '\n';
    }
    if (o.repeat_refine)
      outputs[".repeat-refinement.tsv"] << "tig\tcore_begin\tcore_end\twindow_begin\twindow_"
                                           "end\tstatus\treads\tcandidates\ttier\tpooled\tscore_"
                                           "before\tscore_after\tchanged_runs\n";
    calls << "tig\trun\tdraft_begin\tdraft_end\tbase\tlength\ttier\tdepth\tpeak\tplacement_class\n";
    if (!o.evidence_sites.empty())
      outputs[".run-evidence.tsv"] << "tig\trun\tbase\ttier\tplacement_class\tlength\tcount\n";
    decisions << "tig\tread_id\tname\ttier\tstatus\n";
    if (o.evidence_read_votes)
      outputs[".run-read-votes.tsv"]
          << "tig\trun\tread_id\tname\ttier\tplacements\treverse\thpc_begin\thpc_end"
             "\top\tlength\tstatus\tquery_raw_begin\tquery_raw_end\n";
    outputs[".template-offsets.tsv"]
        << "tig\toffset\tattempted\tplaced\tvalidation_support\ttolerance\tmethod\n";
    if (o.hp_realign)
      outputs[".hp-realignment.tsv"] << "tig\tdraft_begin\tdraft_end\tbefore\tafter\ttier\tdepth\n";
    if (o.polish)
      outputs[".non-hpc-edits.vcf"]
          << "##fileformat=VCFv4.2\n##reference=uncompressed_draft\n##INFO=<ID=TIER,Number=1,Type="
             "String,Description=\"Winning "
             "tier\">\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Eligible spanning "
             "depth\">\n##INFO=<ID=AC,Number=1,Type=Integer,Description=\"Alternate "
             "support\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    std::ofstream body;
    std::vector<std::pair<std::string, size_t>> refs;
    if (!o.cram.empty()) {
      body.open(staging / "body.sam");
      body.exceptions(std::ios::badbit | std::ios::failbit);
    }
    uint64_t tigs = 0, read_count = 0, used = 0, dropped = 0, no_evidence = 0, n_edits = 0,
             n_cram = 0, exact = 0, base_alignments = 0, ambiguous_run_calls = 0,
             model_changed_runs = 0, filtered_hpc_votes = 0, locally_filtered_reads = 0,
             left_added = 0, right_added = 0;
    std::set<uint32_t> tig_ids, emitted_ids;
    std::map<uint32_t, unsigned> occurrences, declared;
    sqRead_setDefaultVersion(sqRead_raw | sqRead_normal);
    memory_stage("starting placement prepass");
    // Count distinct placements across the whole package before assigning MAPQ.
    // Counts in the package may also describe alternatives in other packages.
    {
      readBuffer scan(o.input.c_str());
      while (!scan.eof()) {
        tgTig t;
        if (!load_package(scan, t, nullptr))
          break;
        std::set<decltype(placement_key(t.getChild(0)))> seen;
        for (uint32_t i = 0; i < t.numberOfChildren(); ++i) {
          auto *p = t.getChild(i);
          if (seen.insert(placement_key(p)).second)
            ++occurrences[p->ident()];
          declared[p->ident()] = std::max(declared[p->ident()], unsigned(p->_numPlacement));
        }
      }
    }
    memory_stage("placement prepass complete");
    Offset region_offset;
    size_t region_hpc_end = 0;
    std::set<uint32_t> region_reads;
    if (o.region) {
      // Region mode retains the first 32 ranked anchors and a separate
      // bounded validation sample. Infer against the complete template before
      // retaining prefix-overlapping reads in the normal processing pass.
      // Multiplicity was counted across the COMPLETE package above.
      readBuffer scan(o.input.c_str());
      bool found = false;
      while (!scan.eof()) {
        tgTig t;
        ReadOwner anchors;
        std::map<uint32_t, tgPosition *> positions;
        std::set<OffsetSeedRank> ranks;
        std::set<uint32_t> early_ids;
        OffsetWindowSample spatial{0, 0, {}};
        std::set<uint32_t> considered;
        size_t eligible = 0;
        std::string template_seq;
        bool prepared = false;
        bool imported = false;
        auto retain = [&](tgTig &tig, sqRead &read, ReadOwner &owner) {
          if (tig.tigID() != o.region_tig)
            return false;
          if (!prepared) {
            prepared = true;
            if (tig.numberOfChildren() == 1)
              return false;
            template_seq = template_for(tig, templates);
            if (auto supplied = imported_offset(layout_offsets, tig.tigID(), template_seq.size())) {
              region_offset = *supplied;
              imported = true;
              return false;
            }
            spatial.layout_length = tig.length();
            spatial.template_length = template_seq.size();
            for (uint32_t i = 0; i < tig.numberOfChildren(); ++i) {
              auto p = tig.getChild(i);
              if (p->_numPlacement == 1 && occurrences[p->ident()] == 1 &&
                  declared[p->ident()] == 1)
                positions.emplace(p->ident(), p);
            }
          }
          if (imported)
            return false;
          uint32_t id = read.sqRead_readID();
          auto it = positions.find(id);
          if (it == positions.end() || !considered.insert(id).second)
            return false;
          int tier = tier_of(read.sqRead_name(), o.tiers);
          if (tier < 0)
            return false;
          ++eligible;
          auto p = it->second;
          require(p->min() >= 0 && p->max() > p->min() && size_t(p->max()) <= tig.length(),
                  "Invalid layout interval in region anchor");
          auto rank =
              offset_seed_rank(tier, id, p->min(), p->max(), tig.length(), template_seq.size());
          uint32_t spatial_removed = spatial.add(id, tier, p->min(), p->max());
          ranks.insert(rank);
          early_ids.insert(id);
          if (ranks.size() > offset_seed_limit) {
            auto worst = std::prev(ranks.end());
            uint32_t removed = std::get<3>(*worst);
            ranks.erase(worst);
            early_ids.erase(removed);
            if (!spatial.contains(removed))
              owner.reads.erase(removed);
          }
          if (spatial_removed && !early_ids.count(spatial_removed))
            owner.reads.erase(spatial_removed);
          return early_ids.count(id) || spatial_removed != id;
        };
        if (!load_package(scan, t, &anchors, retain))
          break;
        if (t.tigID() != o.region_tig)
          continue;
        require(!found, "Repeated region tig ID");
        found = true;
        // The existing singleton path crops the oriented read directly.
        if (t.numberOfChildren() == 1) {
          region_reads.insert(t.getChild(0)->ident());
          continue;
        }
        require(!template_seq.empty(), "Region tig has no HPC template");
        if (!imported) {
          std::vector<Work> seeds, spatial_reads;
          for (auto &[id, rd] : anchors.reads) {
            auto p = positions.at(id);
            Work w;
            w.unique = true;
            w.a.id = id;
            w.a.tier = tier_of(rd.name, o.tiers);
            w.a.shared_sequence =
                p->isReverse()
                    ? std::make_shared<const std::string>(reverse_complement(*rd.sequence))
                    : rd.sequence;
            require(p->_askip >= 0 && p->_bskip >= 0 &&
                        size_t(p->_askip) + size_t(p->_bskip) < w.a.bases().size(),
                    "Invalid raw clipping in region anchor");
            w.a.clip_left = p->_askip;
            w.a.clip_right = p->_bskip;
            w.hbegin = p->min();
            w.hend = p->max();
            if (early_ids.count(id))
              seeds.push_back(w);
            if (spatial.contains(id)) {
              w.a.name = rd.name;
              spatial_reads.push_back(std::move(w));
            }
          }
          std::cerr << "tig " << t.tigID() << ": planning region offset\n";
          try {
            region_offset = infer_offset(seeds, t.length(), template_seq, o.max_error, eligible,
                                         false, OffsetScope::UniquePrepass);
            region_offset = validate_spatial_offset(region_offset, spatial, spatial_reads,
                                                    template_seq, o.max_error);
          } catch (const std::runtime_error &) {
            seeds.clear();
            auto rescue = region_rescue_reads(o, occurrences, declared);
            region_offset =
                infer_offset(rescue, t.length(), template_seq, o.max_error, eligible, true);
          }
        }
        // At least one raw base per run guarantees this prefix reaches END.
        // Keep full overlapping placements as context so artificial boundaries
        // do not change their run correspondence. Do not recursively extend.
        size_t limit = std::min(template_seq.size(), o.region_end + o.region_flank);
        region_hpc_end = limit;
        for (uint32_t i = 0; i < t.numberOfChildren(); ++i) {
          auto p = t.getChild(i);
          int64_t b = int64_t(p->min()) - region_offset.value;
          int64_t e = int64_t(p->max()) - region_offset.value;
          if (b < int64_t(limit) && e > 0) {
            region_reads.insert(p->ident());
            region_hpc_end =
                std::max(region_hpc_end, size_t(std::min<int64_t>(e, template_seq.size())));
          }
        }
        std::cerr << "Region: retaining " << region_reads.size() << " read IDs for "
                  << region_hpc_end << " HPC prefix runs\n";
      }
      require(found, "Requested region tig is absent from package");
      outputs[".region.tsv"]
          << "tig\tdraft_begin\tdraft_end\tfinal_begin\tfinal_end\tprocessed_hpc_end\n";
    }
    readBuffer input(o.input.c_str());
    while (!input.eof()) {
      tgTig tig;
      ReadOwner owner;
      memory_stage("loading next tig");
      auto retain_region = [&](tgTig &t, sqRead &r, ReadOwner &) {
        return !o.region || (t.tigID() == o.region_tig && region_reads.count(r.sqRead_readID()));
      };
      if (!load_package(input, tig, &owner, retain_region))
        break;
      if (o.region && tig.tigID() != o.region_tig)
        continue;
      memory_stage("package loaded");
      ++tigs;
      require(tig_ids.insert(tig.tigID()).second, "Repeated tig ID");
      std::ostringstream label;
      label << "tig" << std::setfill('0') << std::setw(8) << tig.tigID();
      std::string name = label.str();
      require(name.find_first_of("\t\r\n ") == std::string::npos, "Invalid contig name");
      std::string ref = template_for(tig, templates);
      const size_t complete_template_size = ref.size();
      if (o.region && tig.numberOfChildren() != 1)
        ref.resize(region_hpc_end);
      std::vector<Work> work;
      std::set<decltype(placement_key(tig.getChild(0)))> local;
      for (uint32_t i = 0; i < tig.numberOfChildren(); ++i) {
        auto *p = tig.getChild(i);
        if (!local.insert(placement_key(p)).second)
          continue;
        if (o.region && tig.numberOfChildren() != 1) {
          int64_t b = int64_t(p->min()) - region_offset.value;
          int64_t e = int64_t(p->max()) - region_offset.value;
          if (b >= int64_t(std::min(ref.size(), o.region_end + o.region_flank)) || e <= 0)
            continue;
        }
        auto r = owner.reads.find(p->ident());
        require(r != owner.reads.end(), "Missing packaged read");
        auto &rd = r->second;
        Work w;
        w.a.id = p->ident();
        w.a.name = rd.name;
        ++read_count;
        require(!w.a.name.empty() && w.a.name.find_first_of("\t\n\r ") == std::string::npos,
                "Read name cannot be represented as SAM QNAME");
        w.a.tier = tier_of(w.a.name, o.tiers);
        w.placements = std::max(occurrences[w.a.id], declared[w.a.id]);
        if (declared[w.a.id] == 0 && occurrences[w.a.id] == 1)
          w.placements = 0;
        w.unique = p->_numPlacement == 1 && w.placements == 1;
        // Known non-unique reads can supply fallback evidence. Unknown placement
        // counts remain export-only. Known placements can still anchor offsets
        // when --unique-only excludes them from consensus voting.
        if (!w.unique && o.cram.empty() && !(o.ambiguous_fallback && w.placements > 1))
          w.reason = "AMBIGUOUS_PLACEMENT";
        // Legacy skipConsensus encodes template-building priority, not exclusion.
        // Explicit tiers replace that policy; placement count determines uniqueness.
        else if (w.a.tier < 0) {
          require(o.drop_unmatched, "Unmatched read name: " + w.a.name);
          w.reason = "UNMATCHED_TIER";
        }
        if (w.a.tier >= 0 && (w.reason.empty() || w.placements > 0)) {
          require(p->min() >= 0 && p->max() > p->min() && size_t(p->max()) <= tig.length(),
                  "Invalid layout interval");
          w.hbegin = p->min();
          w.hend = p->max();
          w.a.reverse = p->isReverse();
          if (w.a.reverse && !rd.reverse)
            rd.reverse = std::make_shared<const std::string>(reverse_complement(*rd.sequence));
          w.a.shared_sequence = w.a.reverse ? rd.reverse : rd.sequence;
          require(p->_askip >= 0 && p->_bskip >= 0 &&
                      size_t(p->_askip) + size_t(p->_bskip) < w.a.bases().size(),
                  "Invalid raw clipping");
          w.a.clip_left = p->_askip;
          w.a.clip_right = p->_bskip;
          w.original_clip_left = w.a.clip_left;
          w.original_clip_right = w.a.clip_right;
        }
        work.push_back(std::move(w));
      }
      owner.reads.clear();
      if (work.size() == 1 && (!o.region || tig.numberOfChildren() == 1)) {
        // Passthrough has no graph-coordinate inference or polishing. Preserve
        // oriented full read storage for SAM, emitting only its unclipped interval.
        auto &w = work.front();
        require(w.reason.empty() && (w.unique || (o.ambiguous_fallback && w.placements > 1)),
                "Singleton tig " + name + " has no eligible read: " + w.reason);
        auto seq =
            w.a.bases().substr(w.a.clip_left, w.a.bases().size() - w.a.clip_left - w.a.clip_right);
        if (o.region) {
          require(o.region_begin < seq.size(), "Region starts beyond singleton length");
          size_t end = std::min(o.region_end, seq.size());
          outputs[".region.tsv"] << name << '\t' << o.region_begin << '\t' << end << '\t'
                                 << o.region_begin << '\t' << end << "\t.\n";
          w.a.clip_left += o.region_begin;
          w.a.clip_right += seq.size() - end;
          seq = seq.substr(o.region_begin, end - o.region_begin);
        }
        auto rle = encode(seq);
        if (!w.unique)
          ambiguous_run_calls += rle.bases.size();
        ++used;
        write_fasta(fa, name, seq);
        refs.emplace_back(name, seq.size());
        if (o.polish)
          write_fasta(outputs[".draft.fasta"], name, seq);
        for (size_t i = 0; i < rle.bases.size(); ++i)
          calls << name << '\t' << i << '\t' << rle.offsets[i] << '\t' << rle.offsets[i + 1] << '\t'
                << rle.bases[i] << '\t' << rle.lengths[i] << '\t' << o.tiers[w.a.tier].label
                << "\t1\t1\t" << (w.unique ? "UNIQUE" : "AMBIGUOUS") << '\n';
        outputs[".template-offsets.tsv"] << name << "\t.\t0\t0\t0\t0\tSINGLE_READ\n";
        decisions << name << '\t' << w.a.id << '\t' << w.a.name << '\t' << o.tiers[w.a.tier].label
                  << "\tACCEPTED\n";
        if (!o.cram.empty()) {
          std::string c;
          if (w.a.clip_left)
            c = std::to_string(w.a.clip_left) + "S";
          c += std::to_string(seq.size()) + "=";
          if (w.a.clip_right)
            c += std::to_string(w.a.clip_right) + "S";
          bool primary = emitted_ids.insert(w.a.id).second;
          body << w.a.name << '\t' << ((w.a.reverse ? 16 : 0) | (primary ? 0 : 256)) << '\t' << name
               << "\t1\t" << placement_mapq(w.placements) << '\t' << c << "\t*\t0\t0\t"
               << w.a.bases() << "\t*\tRG:Z:" << o.tiers[w.a.tier].label
               << "\tNM:i:0\tMD:Z:" << seq.size() << "\tAS:i:0\n";
          ++n_cram;
        }
        std::cerr << "tig " << name << ": single-read passthrough, " << seq.size() << " bases\n";
        continue;
      }
      require(!ref.empty(),
              "Tig " + name +
                  " has no HPC template; check --template-hpc names match packaged tig IDs");
      for (size_t i = 0; i < ref.size(); ++i)
        if (std::string_view("ACGTN").find(ref[i]) == std::string_view::npos ||
            (i && ref[i] == ref[i - 1]))
          throw std::runtime_error("Template is not homopolymer compressed: " + name);
      Offset inferred = region_offset;
      if (!o.region) {
        if (auto imported = imported_offset(layout_offsets, tig.tigID(), ref.size()))
          inferred = *imported;
        else
          inferred = infer_offset(work, tig.length(), ref, o.max_error);
      }
      if (!o.region && inferred.method != OffsetMethod::Imported && !inferred.sparse &&
          !inferred.is_layout_rescue() &&
          ref.size() >= OffsetWindowSample::windows * spatial_radius) {
        OffsetWindowSample sample{tig.length(), ref.size(), {}};
        for (const auto &w : work)
          if (w.unique && w.reason.empty())
            sample.add(w.a.id, w.a.tier, w.hbegin, w.hend);
        inferred = validate_spatial_offset(inferred, sample, work, ref, o.max_error);
      }
      // Offset-only reads must not remain resident through consensus calling.
      for (auto &w : work)
        if (!w.reason.empty() && o.cram.empty())
          w.a.shared_sequence.reset();
      int64_t offset = inferred.value;
      outputs[".template-offsets.tsv"] << name << '\t' << offset << '\t' << inferred.attempted
                                       << '\t' << inferred.placed << '\t' << inferred.validated
                                       << '\t'
                                       << (inferred.method == OffsetMethod::Imported ? 0
                                           : inferred.is_layout_rescue() ? offset_local_span
                                                                         : 20)
                                       << '\t' << inferred.diagnostic_method() << '\n';
      if (inferred.method == OffsetMethod::Imported)
        std::cerr << "tig " << name << ": using template offset " << offset << " from layout CSV\n";
      else
        std::cerr << "tig " << name << ": inferred template offset " << offset << " from "
                  << inferred.placed << " reads\n";
      for (auto &w : work)
        if (w.reason.empty()) {
          // Recover overlap in template space; coordinate clipping here does not
          // yet clip the read. Semi-global HPC alignment determines its true bounds.
          int64_t b = int64_t(w.hbegin) - offset, e = int64_t(w.hend) - offset;
          if (e <= 0 || b >= int64_t(ref.size()))
            w.reason = "OUTSIDE_TEMPLATE";
          else {
            w.boundary_left = b < 0;
            w.boundary_right = e > int64_t(ref.size());
            w.predicted_query_begin = b < 0 ? size_t(-b) : 0;
            w.hbegin = std::max<int64_t>(0, b);
            w.hend = std::min<int64_t>(ref.size(), e);
          }
        }
      // Histograms persist; per-read RLE and expanded traces exist only inside a bounded batch.
      struct RunBin {
        uint32_t length = 0, count = 0;
      };
      // Process unique tiers before pooled tiers without multiplying dense
      // chromosome storage by tier count. Below-threshold unique observations
      // survive sparsely until their same-tier ambiguous observations arrive.
      // Only the processing index changes: work remains in original order for
      // placement bookkeeping, primary/secondary assignment and CRAM output.
      const size_t nt = o.tiers.size();
      std::vector<std::vector<size_t>> groups(2 * nt);
      for (size_t i = 0; i < work.size(); ++i)
        groups[(work[i].unique ? 0 : nt) + std::max(0, work[i].a.tier)].push_back(i);
      std::vector<RunBin> bins(ref.size());
      std::vector<uint8_t> vote_classes(ref.size()); // 1 unique, 2 ambiguous
      std::map<size_t, Histogram> overflow;
      struct SparseVote {
        size_t run;
        uint32_t length, count;
      };
      std::vector<std::vector<SparseVote>> pending(nt);
      const RunModel unmodeled;
      std::set<size_t> realign_runs; // Sparse targets, indexed in HPC space.
      std::vector<Call> selected(ref.size());
      // Bits: 1 threshold-qualified/final, 2 model changed length, 4 pooled.
      std::vector<uint8_t> selected_flags(ref.size());
      auto add_vote = [&](size_t run, uint32_t length, uint32_t count, uint8_t kind) {
        if (selected_flags[run] & 1)
          return;
        auto &bin = bins[run];
        vote_classes[run] |= kind;
        if (!bin.count)
          bin = {length, count};
        else if (bin.length == length)
          bin.count += count;
        else
          overflow[run][length] += count;
      };
      std::vector<uint8_t> evidence_mask;
      std::map<std::pair<size_t, int>, Histogram> evidence;
      auto selected_sites = evidence_sites.find(name);
      if (selected_sites != evidence_sites.end()) {
        evidence_mask.resize(ref.size());
        for (size_t pos : selected_sites->second) {
          require(pos < ref.size(), "Evidence site outside template: " + name);
          evidence_mask[pos] = 1;
        }
      }
      auto select_run = [&](size_t run, Call candidate, const Histogram *histogram, bool mixed) {
        const bool qualified = candidate.depth >= o.min_support;
        const auto original = candidate.length;
        const auto model = models.find(candidate.tier % int(nt));
        const auto &calibration = model != models.end() ? model->second : unmodeled;
        if (model != models.end())
          candidate.length = histogram
                                 ? calibration.estimate(ref[run], *histogram, original)
                                 : calibration.estimate_single(ref[run], original, candidate.depth);
        selected[run] = candidate;
        if (o.hp_realign) {
          realign_runs.erase(run);
          if (qualified &&
              (candidate.length != original ||
               (histogram ? calibration.uncertain(ref[run], *histogram)
                          : calibration.uncertain(ref[run], {{original, candidate.depth}}))))
            realign_runs.insert(run);
        }
        selected_flags[run] =
            (qualified ? 1 : 0) | (candidate.length != original ? 2 : 0) | (mixed ? 4 : 0);
      };
      auto walk_hpc_votes = [&](const Work &w, auto in_scope, auto vote) {
        ++used;
        if (ref.compare(w.hbegin, w.hend - w.hbegin, w.rle.bases) == 0)
          ++exact;
        auto local_votes = o.filter_hpc
                               ? local_hpc_votes(w.trace, o.local_hpc_radius, o.local_hpc_error)
                               : std::vector<uint8_t>{};
        size_t q = 0, r = w.hbegin, operation = 0;
        bool filtered_read = false;
        // Usable overhang clipped by the template supplies flank distance;
        // original package trimming must never count as usable context.
        size_t left_context = w.hbegin == 0 ? w.a.clip_left - w.original_clip_left : 0;
        size_t right_context = w.hend == ref.size() && ref.size() == complete_template_size
                                   ? w.a.clip_right - w.original_clip_right
                                   : 0;
        for (char op : w.trace) {
          // Original raw clipping may cut a run. Do not vote with a truncated length.
          bool partial = (q == 0 && w.a.clip_left > 0 &&
                          w.a.bases()[w.a.clip_left - 1] == w.a.bases()[w.a.clip_left]) ||
                         (q + 1 == w.rle.bases.size() && w.a.clip_right > 0 &&
                          w.a.bases()[w.a.bases().size() - w.a.clip_right - 1] ==
                              w.a.bases()[w.a.bases().size() - w.a.clip_right]);
          bool unflanked = false;
          if (o.hp_flank_bases && op == '=')
            unflanked |= !has_span_flanks(
                w.rle.offsets.at(q), w.rle.offsets.at(q + 1), w.rle.offsets.back(),
                o.hp_flank_bases, operation > 0 && w.trace[operation - 1] == '=',
                operation + 1 < w.trace.size() && w.trace[operation + 1] == '=', r == 0,
                r + 1 == ref.size() && ref.size() == complete_template_size, left_context,
                right_context, r < o.hp_flank_bases,
                ref.size() == complete_template_size && ref.size() - r - 1 < o.hp_flank_bases);
          // Stream only requested sites, retaining no per-read trace table.
          // A row reports evidence eligibility, not whether this tier won.
          if (in_scope(r) && o.evidence_read_votes && op != 'I' && r < evidence_mask.size() &&
              evidence_mask[r]) {
            const bool eligible = local_votes.empty() || local_votes[operation];
            const char *status = op != '='                         ? "NONMATCH"
                                 : ref[r] == 'N'                   ? "N_TEMPLATE"
                                 : partial                         ? "PARTIAL_RUN"
                                 : unflanked                       ? "UNFLANKED_RUN"
                                 : !eligible                       ? "LOCAL_FILTER"
                                 : evidence_excluded.count(w.a.id) ? "DIAGNOSTIC_EXCLUDED"
                                                                   : "ELIGIBLE";
            size_t qb = w.a.clip_left + w.rle.offsets.at(q);
            size_t qe = op == 'D' ? qb : w.a.clip_left + w.rle.offsets.at(q + 1);
            outputs[".run-read-votes.tsv"]
                << name << '\t' << r << '\t' << w.a.id << '\t' << w.a.name << '\t'
                << o.tiers[w.a.tier].label << '\t' << w.placements << '\t' << w.a.reverse << '\t'
                << w.hbegin << '\t' << w.hend << '\t' << op << '\t'
                << (op == 'D' ? 0 : w.rle.lengths[q]) << '\t' << status << '\t' << qb << '\t' << qe
                << '\n';
          }
          if (in_scope(r) && op == '=' && ref[r] != 'N' && !partial) {
            bool eligible = !unflanked && (local_votes.empty() || local_votes[operation]);
            if (!eligible) {
              ++filtered_hpc_votes;
              filtered_read = true;
            }
            auto len = w.rle.lengths[q];
            if (eligible) {
              int vote_tier = w.a.tier + (w.unique ? 0 : int(o.tiers.size()));
              if (!evidence_mask.empty() && evidence_mask[r] && !evidence_excluded.count(w.a.id))
                ++evidence[{r, vote_tier}][len];
              vote(r, len);
            }
          }
          if (op != 'D')
            ++q;
          if (op != 'I')
            ++r;
          ++operation;
        }
        locally_filtered_reads += filtered_read;
      };
      memory_stage("starting batched HPC alignment");
      for (size_t phase = 0; phase < groups.size(); ++phase) {
        bool pooled_phase = phase >= nt;
        size_t tier = phase % nt;
        if (pooled_phase && o.ambiguous_fallback) {
          for (const auto &vote : pending[tier])
            add_vote(vote.run, vote.length, vote.count, 1);
          std::vector<SparseVote>().swap(pending[tier]);
        }
        const auto &order = groups[phase];
        for (size_t batch = 0; batch < order.size();) {
          // This bounds scratch, not total RSS. Always admit one read even if it
          // exceeds the base budget; also cap placement count for tiny/filtered reads.
          size_t end = batch, bases = 0;
          do {
            bases += work[order[end]].a.bases().size();
            ++end;
          } while (end < order.size() && end - batch < 4096 && bases < o.batch_bases);
          parallel(end - batch, o.threads, [&](size_t j) {
            size_t i = order[batch + j];
            auto &w = work[i];
            if (!w.reason.empty())
              return;
            try {
              auto seq = w.a.bases().substr(w.a.clip_left,
                                            w.a.bases().size() - w.a.clip_left - w.a.clip_right);
              w.rle = encode(seq);
              align_hpc_read(w, inferred, ref, seq, o.max_error);
            } catch (const std::bad_alloc &) {
              throw;
            } catch (const std::exception &e) {
              w.reason = "HPC_ALIGNMENT_FAILED";
            }
          });
          for (size_t i = batch; i < end; ++i) {
            auto &w = work[order[i]];
            if (w.reason.empty() && (w.unique || (o.ambiguous_fallback && w.placements > 1))) {
              walk_hpc_votes(
                  w, [](size_t) { return true; },
                  [&](size_t run, uint32_t length) { add_vote(run, length, 1, w.unique ? 1 : 2); });
            }
            w.rle = {};
            // clear() alone retains string capacity; swap releases no-longer-needed
            // storage. Never keep per-base traces for the entire chromosome.
            if ((o.repeat_refine || o.polish || extend || !o.cram.empty()) && w.reason.empty())
              w.trace = cigar(w.trace);
            else {
              std::string().swap(w.trace);
              std::string().swap(w.a.sequence);
              if (!w.unique || w.reason != "HPC_ALIGNMENT_FAILED" || o.missing_error)
                w.a.shared_sequence.reset();
            }
          }
          batch = end;
        }
        // A qualifying unique tier seals the call before any ambiguous tier
        // is considered. Otherwise retain its histogram for same-tier pooling.
        for (size_t run = 0; run < ref.size(); ++run) {
          auto &bin = bins[run];
          if (!bin.count)
            continue;
          auto it = overflow.find(run);
          Call candidate{bin.length, bin.count, bin.count, int(tier)};
          if (it != overflow.end()) {
            it->second[bin.length] = bin.count;
            candidate = call({it->second}, 1);
          }
          bool qualified = candidate.depth >= o.min_support;
          if (!pooled_phase && !qualified && o.ambiguous_fallback) {
            pending[tier].push_back({run, bin.length, bin.count});
            if (it != overflow.end())
              for (auto [length, count] : it->second)
                if (length != bin.length)
                  pending[tier].push_back({run, length, count});
          }
          if ((pooled_phase || qualified || !o.ambiguous_fallback) &&
              (qualified || selected[run].tier < 0)) {
            // Sparse calls are tentative: a later qualifying tier overrides
            // them, but another sparse tier cannot displace the first one.
            candidate.tier = int(tier + ((vote_classes[run] & 2) ? nt : 0));
            select_run(run, candidate, it == overflow.end() ? nullptr : &it->second,
                       vote_classes[run] == 3);
          }
          bin = {};
          vote_classes[run] = 0;
        }
        overflow.clear();
      }
      // Release accumulation storage before allocating raw-coordinate prefixes.
      std::vector<RunBin>().swap(bins);
      std::vector<uint8_t>().swap(vote_classes);
      std::vector<std::vector<SparseVote>>().swap(pending);
      std::vector<std::vector<size_t>>().swap(groups);
      memory_stage("HPC evidence complete");
      if (o.repeat_refine) {
        RepeatConfig config;
        config.max_window_bases = o.repeat_max_window;
        config.max_reads = o.repeat_max_reads;
        config.min_support = o.min_support;
        config.ambiguous_fallback = o.ambiguous_fallback;
        std::vector<RepeatRead> candidates;
        for (auto &w : work)
          if (w.reason.empty() && (w.unique || (o.ambiguous_fallback && w.placements > 1)))
            candidates.push_back({&w.a, w.hbegin, w.hend, w.unique, w.placements});
        auto changed = refine_repeats(
            ref, selected, std::move(candidates), nt, models, config, [&](const RepeatDecision &d) {
              for (auto update : d.updates) {
                selected_flags[update.run] =
                    1 | (update.model_changed ? 2 : 0) | (update.mixed ? 4 : 0);
                if (o.hp_realign)
                  realign_runs.insert(update.run);
              }
              outputs[".repeat-refinement.tsv"]
                  << name << '\t' << d.core.begin << '\t' << d.core.end << '\t' << d.window.begin
                  << '\t' << d.window.end << '\t' << d.status << '\t' << d.reads << '\t'
                  << d.candidates << '\t' << d.tier << '\t' << d.pooled << '\t' << d.before_score
                  << '\t' << d.after_score << '\t' << d.changed_runs << '\n';
            });
        for (auto &w : work) {
          auto it = std::lower_bound(changed.begin(), changed.end(), w.hbegin,
                                     [](const RepeatInterval &r, size_t b) { return r.end <= b; });
          w.force_raw_alignment = it != changed.end() && it->begin < w.hend;
          if (!o.polish && !extend && o.cram.empty() &&
              (!w.unique || w.reason != "HPC_ALIGNMENT_FAILED" || o.missing_error)) {
            std::string().swap(w.trace);
            std::string().swap(w.a.sequence);
            w.a.shared_sequence.reset();
          }
        }
        memory_stage("repeat refinement complete");
      }
      HpcInterval unresolved_gap;
      if (!o.missing_error) {
        const auto gaps = guarded_gaps(selected, work, o);
        if (!gaps.empty()) {
          std::cerr << "tig " << name << ": truncation guard triggered local recovery for "
                    << gaps.size() << " unsupported HPC intervals\n";
          std::vector<std::vector<size_t>> retries(nt);
          for (size_t i = 0; i < work.size(); ++i) {
            const auto &w = work[i];
            if (!w.unique || w.reason != "HPC_ALIGNMENT_FAILED")
              continue;
            const size_t margin = offset_search_radius;
            auto gap = first_overlapping_gap(gaps, w.hbegin > margin ? w.hbegin - margin : 0);
            if (gap != gaps.end() && gap->begin < w.hend + margin)
              retries[w.a.tier].push_back(i);
          }
          size_t recovered = 0;
          for (size_t tier = 0; tier < nt; ++tier) {
            std::map<size_t, Histogram> votes;
            for (const auto i : retries[tier]) {
              auto &w = work[i];
              auto seq = w.a.bases().substr(w.a.clip_left,
                                            w.a.bases().size() - w.a.clip_left - w.a.clip_right);
              // Work on a copy until the recovered placement overlaps a guard
              // interval and contributes usable length evidence there.
              auto candidate = w;
              try {
                candidate.rle = encode(seq);
              } catch (const std::runtime_error &) {
                continue;
              }
              if (!reanchor_hpc_read(candidate, ref, seq, o.max_error))
                continue;
              auto gap = first_overlapping_gap(gaps, candidate.hbegin);
              if (gap == gaps.end() || gap->begin >= candidate.hend)
                continue;
              bool contributed = false;
              walk_hpc_votes(
                  candidate,
                  [&](size_t run) {
                    while (gap != gaps.end() && gap->end <= run)
                      ++gap;
                    return gap != gaps.end() && gap->begin <= run;
                  },
                  [&](size_t run, uint32_t length) {
                    contributed = true;
                    if (!(selected_flags[run] & 1))
                      ++votes[run][length];
                  });
              if (!contributed)
                continue;
              candidate.reason.clear();
              candidate.rle = {};
              candidate.trace = cigar(candidate.trace);
              w = std::move(candidate);
              ++recovered;
            }
            for (auto &[run, histogram] : votes) {
              auto candidate = call({histogram}, 1);
              if (candidate.depth < o.min_support && selected[run].tier >= 0)
                continue;
              candidate.tier = int(tier);
              select_run(run, candidate, &histogram, false);
            }
          }
          std::cerr << "tig " << name << ": recovered HPC placements for " << recovered
                    << " uniquely placed reads\n";
          const auto remaining = guarded_gaps(selected, work, o);
          if (!remaining.empty())
            unresolved_gap = remaining.front();
        }
        for (auto &w : work)
          if (w.reason == "HPC_ALIGNMENT_FAILED" || (!o.polish && !extend && o.cram.empty())) {
            std::string().swap(w.trace);
            w.a.shared_sequence.reset();
          }
      }
      for (const auto &[key, histogram] : evidence) {
        auto [run, tier] = key;
        for (auto [length, count] : histogram)
          outputs[".run-evidence.tsv"] << name << '\t' << run << '\t' << ref[run] << '\t'
                                       << o.tiers[tier % o.tiers.size()].label << '\t'
                                       << (tier < int(o.tiers.size()) ? "UNIQUE" : "AMBIGUOUS")
                                       << '\t' << length << '\t' << count << '\n';
      }
      evidence.clear();
      std::vector<uint8_t>().swap(evidence_mask);
      HpcInterval retained{0, ref.size()};
      // Template Ns cannot receive votes. Clip unsupported terminal runs
      // before building the raw draft so they cannot block extension reads.
      if (!o.missing_error && !unresolved_gap.end) {
        while (retained.begin < retained.end && selected[retained.begin].tier < 0)
          ++retained.begin;
        require(retained.begin < retained.end, "No supported template runs in " + name);
        // A truncated regional context is an artificial right edge.
        if (ref.size() == complete_template_size)
          while (selected[retained.end - 1].tier < 0)
            --retained.end;
        if (retained.begin || retained.end != ref.size())
          std::cerr << "tig " << name << ": trimmed " << retained.begin << " left and "
                    << ref.size() - retained.end << " right unsupported runs\n";
      }
      std::vector<size_t> prefix(ref.size() + 1);
      std::string draft;
      std::vector<HpSite> realign_sites;
      // prefix is the exact HPC-run -> draft-base coordinate transform; the
      // sentinel supports reads ending at the final template run boundary.
      for (size_t i = 0; i < ref.size(); ++i) {
        Call c = selected[i];
        model_changed_runs += bool(selected_flags[i] & 2);
        if (c.tier < 0) {
          ++no_evidence;
          require(!o.missing_error, "No evidence at " + name + ":" + std::to_string(i));
        }
        bool ambiguous_call = c.tier >= int(o.tiers.size());
        ambiguous_run_calls += ambiguous_call;
        if (i < retained.begin || i >= retained.end)
          c.length = 0;
        prefix[i] = draft.size();
        draft.append(c.length, ref[i]);
        prefix[i + 1] = draft.size();
        if (realign_runs.count(i))
          realign_sites.push_back({prefix[i], prefix[i + 1], ref[i]});
        calls << name << '\t' << i << '\t' << prefix[i] << '\t' << prefix[i + 1] << '\t' << ref[i]
              << '\t' << c.length << '\t'
              << (c.tier < 0 ? "NO_EVIDENCE" : o.tiers[c.tier % o.tiers.size()].label) << '\t'
              << c.depth << '\t' << c.peak << '\t'
              << (c.tier < 0                ? "NONE"
                  : (selected_flags[i] & 4) ? "POOLED"
                  : ambiguous_call          ? "AMBIGUOUS"
                                            : "UNIQUE")
              << '\n';
      }
      std::vector<Call>().swap(selected);
      realign_runs.clear();
      std::vector<uint8_t>().swap(selected_flags);
      memory_stage("draft called");
      // Preserve draft diagnostics in the staging directory on failure.
      if (unresolved_gap.end)
        report_coverage_failure(name, unresolved_gap);
      for (auto &w : work)
        if (w.reason.empty() && (w.hend <= retained.begin || w.hbegin >= retained.end)) {
          w.reason = "OUTSIDE_SUPPORTED_TEMPLATE";
          std::string().swap(w.trace);
          w.a.shared_sequence.reset();
        }
      size_t crop_begin = 0, crop_end = draft.size();
      if (o.region) {
        // Each removed run was one raw base in the pre-trim draft. Intersect
        // the requested coordinates with the retained span, then rebase.
        require(o.region_begin < retained.begin + draft.size(),
                "Region starts beyond draft length");
        require(o.region_end > retained.begin, "Region ends before the supported draft");
        crop_begin = std::max(o.region_begin, retained.begin) - retained.begin;
        crop_end = std::min(o.region_end - retained.begin, draft.size());
        // Prefix calling establishes raw coordinates. Expensive raw alignment
        // and polishing only need reads overlapping the requested raw context.
        size_t context_begin = crop_begin > o.region_flank ? crop_begin - o.region_flank : 0;
        size_t context_end = std::min(draft.size(), crop_end + o.region_flank);
        for (auto &w : work)
          if (w.reason.empty() &&
              (prefix[w.hend] <= context_begin || prefix[w.hbegin] >= context_end)) {
            w.reason = "OUTSIDE_REGION_CONTEXT";
            std::string().swap(w.trace);
            w.a.shared_sequence.reset();
          }
      }
      if (o.polish || extend || !o.cram.empty()) {
        parallel(work.size(), o.threads, [&](size_t i) {
          auto &w = work[i];
          if (!w.reason.empty())
            return;
          try {
            auto seq = w.a.bases().substr(w.a.clip_left,
                                          w.a.bases().size() - w.a.clip_left - w.a.clip_right);
            w.rle = encode(seq);
            // Re-encoding is linear and worker-local; it avoids retaining every
            // read's run arrays between stages without repeating HPC alignment.
            auto trace = expand_cigar(w.trace);
            if (!clip_terminal_hpc(w, trace, seq, retained, ref.size())) {
              w.reason = "OUTSIDE_SUPPORTED_TEMPLATE";
              w.rle = {};
              return;
            }
            w.a.begin = prefix[w.hbegin];
            w.a.end = prefix[w.hend];
            // Build a valid raw trace directly for runs, including unequal-length mismatches.
            size_t q = 0, r = w.hbegin;
            std::string ops;
            for (char op : trace) {
              size_t nq = op == 'D' ? 0 : w.rle.lengths[q];
              size_t nr = op == 'I' ? 0 : prefix[r + 1] - prefix[r];
              size_t both = std::min(nq, nr);
              ops.append(both, op == '=' ? '=' : 'X');
              ops.append(nq - both, 'I');
              ops.append(nr - both, 'D');
              if (op != 'D')
                ++q;
              if (op != 'I')
                ++r;
            }
            w.a.ops = std::move(ops);
            // Prototype: realign the layout interval when its HPC trace has errors.
            if (w.force_raw_alignment || trace.find_first_of("XID") != std::string::npos) {
              w.raw_alignment_attempted = true;
              // The lifted HPC trace already aligns these exact raw intervals.
              // Its unit-cost edit count bounds the optimum without imposing
              // new anchors or changing the accepted maximum error rate.
              size_t bound =
                  std::count_if(w.a.ops.begin(), w.a.ops.end(), [](char op) { return op != '='; });
              auto query = w.a.bases().substr(w.a.clip_left,
                                              w.a.bases().size() - w.a.clip_left - w.a.clip_right);
              auto target = draft.substr(w.a.begin, w.a.end - w.a.begin);
              w.a.ops = w.force_raw_alignment
                            ? align_with_bound_probe(query, target, o.max_error, bound)
                            : align(query, target, o.max_error, bound);
            }
            size_t nm;
            md(w.a, draft, nm);
            w.a.ops = cigar(w.a.ops);
            w.a.packed_ops = true;
          } catch (const std::bad_alloc &) {
            throw;
          } catch (const std::exception &e) {
            w.reason = "FINAL_ALIGNMENT_FAILED";
            std::string().swap(w.a.ops);
            w.a.shared_sequence.reset();
          }
          w.rle = {};
        });
        for (auto &w : work)
          if (w.raw_alignment_attempted)
            ++base_alignments;
      }
      for (auto &w : work)
        std::string().swap(w.trace);
      std::vector<size_t>().swap(prefix);
      memory_stage("raw alignments complete");
      if (extend) {
        std::vector<EndRead> terminal;
        for (auto &w : work)
          if (w.reason.empty())
            terminal.push_back({&w.a, w.unique, w.a.clip_left - w.original_clip_left,
                                w.a.clip_right - w.original_clip_right,
                                w.unique || w.placements > 1});
        size_t before = draft.size();
        // Regional crops are not biological ends. Right extension is allowed
        // only if processing reached the complete original template boundary.
        auto added = extend_ends(
            draft, terminal, o.tiers.size(), models, o.end_support, o.max_end_extension,
            o.max_error, o.ambiguous_fallback, o.extend_left && crop_begin == 0,
            o.extend_right && crop_end == before && ref.size() == complete_template_size);
        // Sites were recorded before extension, in raw draft coordinates.
        for (auto &site : realign_sites) {
          site.begin += added.left;
          site.end += added.left;
        }
        left_added += added.left;
        right_added += added.right;
        outputs[".end-extensions.tsv"] << name << '\t' << before << '\t' << added.left << '\t'
                                       << added.right << '\t' << added.left_candidates << '\t'
                                       << added.right_candidates << '\n';
        crop_end += added.left + added.right;
        // Interior traces were already validated; a uniform coordinate shift
        // does not require another chromosome-wide decode/MD pass.
        for (const auto &r : terminal)
          if (r.left || r.right) {
            size_t nm;
            md(*r.alignment, draft, nm);
          }
        std::cerr << "tig " << name << ": extended left " << added.left << ", right " << added.right
                  << " bases (anchored molecules " << added.left_candidates << ", "
                  << added.right_candidates << ")\n";
      }
      std::vector<Accepted> edits;
      size_t hp_edit_count = 0;
      if (o.polish) {
        write_fasta(outputs[".draft.fasta"], name,
                    std::string_view(draft).substr(crop_begin, crop_end - crop_begin));
        std::vector<const Alignment *> alns;
        for (auto &w : work)
          if (w.reason.empty() && (w.unique || (o.ambiguous_fallback && w.placements > 1))) {
            // Borrow alignments without copying their traces. Temporary tier
            // ranks preserve the unique-first policy used by run voting.
            if (!w.unique)
              w.a.tier += o.tiers.size();
            alns.push_back(&w.a);
          }
        edits = polish(draft, alns, o.tiers.size() * (o.ambiguous_fallback ? 2 : 1),
                       o.polish_support, o.polish_fraction, o.max_indel, o.linked_events);
        if (o.hp_realign) {
          auto hp_edits =
              realign_homopolymers(draft, alns, realign_sites, o.tiers.size(), o.min_support,
                                   models, o.ambiguous_fallback, o.max_indel, o.hp_flank_bases);
          // Non-HPC edits retain priority. Never apply overlapping independent
          // alleles or let a crop split a replacement; all coordinates are draft.
          std::vector<Accepted> accepted_hp;
          for (const auto &e : hp_edits) {
            if (o.region && (e.edit.begin <= crop_begin || e.edit.end >= crop_end))
              continue;
            auto next =
                std::lower_bound(edits.begin(), edits.end(), e.edit.begin,
                                 [](const Accepted &x, size_t p) { return x.edit.end < p; });
            if (next != edits.end() && next->edit.begin <= e.edit.end)
              continue;
            accepted_hp.push_back(e);
            outputs[".hp-realignment.tsv"]
                << name << '\t' << e.edit.begin << '\t' << e.edit.end << '\t'
                << e.edit.end - e.edit.begin << '\t' << e.edit.alt.size() << '\t'
                << o.tiers[e.tier % o.tiers.size()].label << '\t' << e.depth << '\n';
          }
          edits.insert(edits.end(), accepted_hp.begin(), accepted_hp.end());
          hp_edit_count = accepted_hp.size();
          std::sort(edits.begin(), edits.end(),
                    [](const Accepted &a, const Accepted &b) { return a.edit < b.edit; });
          std::cerr << "HP local realignment: " << realign_sites.size() << " targets, "
                    << accepted_hp.size() << " edits\n";
        }
        for (auto &w : work)
          if (w.a.tier >= int(o.tiers.size()))
            w.a.tier -= o.tiers.size();
        // A crop boundary must not split a replacement allele or lose its VCF
        // anchor. Leave such boundary events unchanged, rather than inventing a
        // partial allele. Context is still used to evaluate interior candidates.
        if (o.region)
          edits.erase(std::remove_if(edits.begin(), edits.end(),
                                     [&](const Accepted &e) {
                                       return e.edit.begin <= crop_begin || e.edit.end >= crop_end;
                                     }),
                      edits.end());
        n_edits += edits.size() - hp_edit_count;
        memory_stage("polishing complete");
        for (const auto &e : edits) {
          // VCF anchor indels with the preceding reference base, in draft coordinates.
          size_t p = e.edit.begin;
          std::string rb = draft.substr(p, e.edit.end - p), ab = e.edit.alt;
          if (rb.empty() || ab.empty()) {
            --p;
            rb = draft[p] + rb;
            ab = draft[p] + ab;
          }
          outputs[".non-hpc-edits.vcf"]
              << name << '\t' << p - crop_begin + 1 << "\t.\t" << rb << '\t' << ab
              << "\t.\tPASS\tTIER=" << o.tiers[e.tier % o.tiers.size()].label << ";DP=" << e.depth
              << ";AC=" << e.support << '\n';
        }
      }
      // No later phase needs the old draft. Fast/CRAM-only runs and unchanged
      // polished tigs can transfer its storage instead of copying a chromosome.
      std::string final = edits.empty() ? std::move(draft) : hpc::apply(draft, edits);
      size_t final_begin = lift(crop_begin, edits), final_end = lift(crop_end, edits);
      std::string region_reference;
      if (o.region) {
        outputs[".region.tsv"] << name << '\t' << crop_begin << '\t' << crop_end << '\t'
                               << final_begin << '\t' << final_end << '\t' << ref.size() << '\n';
        region_reference = std::move(final);
        final = region_reference.substr(final_begin, final_end - final_begin);
      }
      write_fasta(fa, name, final);
      refs.emplace_back(name, final.size());
      if (!o.cram.empty()) {
        // Realign independently in bounded batches, then emit in original order.
        // This preserves first-successful-placement primary selection and avoids
        // retaining expanded final traces for an entire chromosome at once.
        for (size_t batch = 0; batch < work.size();) {
          size_t end = batch, bases = 0;
          do {
            bases += work[end].a.bases().size();
            ++end;
          } while (end < work.size() && end - batch < 4096 && bases < o.batch_bases);
          std::vector<uint8_t> attempted(end - batch, 0);
          parallel(end - batch, o.threads, [&](size_t j) {
            auto &w = work[batch + j];
            if (!w.reason.empty())
              return;
            bool touches = false;
            for (auto &e : edits)
              if (e.edit.begin <= w.a.end && e.edit.end >= w.a.begin)
                touches = true;
            // Compose the existing raw trace with the accepted reference edits
            // before rebasing endpoints. This narrows search only: edlib still
            // reconstructs its canonical optimum against the final reference.
            size_t distance_bound = touches ? polished_alignment_bound(w.a, edits) : SIZE_MAX;
            w.a.begin = lift(w.a.begin, edits);
            w.a.end = lift(w.a.end, edits);
            // Coordinate shifts alone suffice only outside edits. A touched read
            // needs a new trace and fresh NM/MD against the final reference.
            try {
              if (touches) {
                attempted[j] = 1;
                // Realign against the polished context before rebasing to the crop.
                auto target =
                    (o.region ? region_reference : final).substr(w.a.begin, w.a.end - w.a.begin);
                w.a.ops =
                    align(w.a.bases().substr(w.a.clip_left,
                                             w.a.bases().size() - w.a.clip_left - w.a.clip_right),
                          target, o.max_error, distance_bound);
                w.a.packed_ops = false;
              }
            } catch (const std::bad_alloc &) {
              throw;
            } catch (const std::exception &e) {
              w.reason = "FINAL_ALIGNMENT_FAILED";
            }
          });
          base_alignments += std::count(attempted.begin(), attempted.end(), uint8_t(1));
          for (size_t i = batch; i < end; ++i) {
            auto &w = work[i];
            if (!w.reason.empty())
              continue;
            try {
              if (o.region && !crop_alignment(w.a, final_begin, final_end))
                continue;
              size_t nm;
              auto mdtag = md(w.a, final, nm);
              std::string c;
              if (w.a.clip_left)
                c = std::to_string(w.a.clip_left) + "S";
              c += w.a.packed_ops ? w.a.ops : cigar(w.a.ops);
              if (w.a.clip_right)
                c += std::to_string(w.a.clip_right) + "S";
              bool primary = emitted_ids.insert(w.a.id).second;
              // Primary selection follows successful emission order, not the
              // coordinate order introduced later by samtools sort.
              body << w.a.name << '\t' << ((w.a.reverse ? 16 : 0) | (primary ? 0 : 256)) << '\t'
                   << name << '\t' << w.a.begin + 1 << '\t' << placement_mapq(w.placements) << '\t'
                   << c << "\t*\t0\t0\t" << w.a.bases() << "\t*\tRG:Z:" << o.tiers[w.a.tier].label
                   << "\tNM:i:" << nm << "\tMD:Z:" << mdtag << "\tAS:i:" << -int64_t(nm) << '\n';
              ++n_cram;
            } catch (const std::bad_alloc &) {
              throw;
            } catch (const std::exception &e) {
              w.reason = "FINAL_ALIGNMENT_FAILED";
            }
          }
          // Also release traces for failed or region-cropped placements.
          for (size_t i = batch; i < end; ++i)
            std::string().swap(work[i].a.ops);
          batch = end;
        }
      }
      for (auto &w : work) {
        if (!w.reason.empty())
          ++dropped;
        decisions << name << '\t' << w.a.id << '\t' << w.a.name << '\t'
                  << (w.a.tier < 0 ? "." : o.tiers[w.a.tier].label) << '\t'
                  << (w.reason.empty() ? "ACCEPTED" : w.reason) << '\n';
      }
      std::cerr << "tig " << name << ": " << ref.size() << " runs -> " << final.size() << " bases, "
                << edits.size() << " edits\n";
    }
    require(tigs > 0, "Empty package");
    outputs[".summary.json"] << "{\n  \"tigs\": " << tigs << ",\n  \"reads\": " << read_count
                             << ",\n  \"consensus_reads\": " << used
                             << ",\n  \"dropped\": " << dropped
                             << ",\n  \"exact_hpc_reads\": " << exact
                             << ",\n  \"no_evidence_runs\": " << no_evidence
                             << ",\n  \"ambiguous_run_calls\": " << ambiguous_run_calls
                             << ",\n  \"model_changed_runs\": " << model_changed_runs
                             << ",\n  \"filtered_hpc_votes\": " << filtered_hpc_votes
                             << ",\n  \"locally_filtered_reads\": " << locally_filtered_reads
                             << ",\n  \"non_hpc_edits\": " << n_edits
                             << ",\n  \"left_extension_bases\": " << left_added
                             << ",\n  \"right_extension_bases\": " << right_added
                             << ",\n  \"base_alignments\": " << base_alignments
                             << ",\n  \"cram_records\": " << n_cram << "\n}\n";
    for (auto &[s, f] : outputs)
      f.close();
    if (!o.cram.empty()) {
      // Contig lengths are now final: assemble the SAM header, then sort/index
      // CRAM with embedded references so the staging FASTA is not a dependency.
      body.close();
      std::ofstream sam(staging / "alignments.sam");
      sam.exceptions(std::ios::badbit | std::ios::failbit);
      sam << "@HD\tVN:1.6\tSO:unsorted\n";
      for (auto &[n, l] : refs)
        sam << "@SQ\tSN:" << n << "\tLN:" << l << '\n';
      for (auto &t : o.tiers)
        sam << "@RG\tID:" << t.label << "\tSM:assembly\n";
      sam << "@PG\tID:hpc-consensus\tPN:hpc-consensus\tVN:0.1.0\n";
      std::ifstream in(staging / "body.sam");
      if (in.peek() != EOF)
        sam << in.rdbuf();
      sam.close();
      run({"samtools", "faidx", (staging / "assembly.fasta").string()});
      run({"samtools", "sort", "-@", std::to_string(o.threads), "-O", "CRAM", "--reference",
           (staging / "assembly.fasta").string(), "--output-fmt-option", "embed_ref=1", "-o",
           (staging / "assembly.cram").string(), (staging / "alignments.sam").string()});
      run({"samtools", "index", (staging / "assembly.cram").string()});
      run({"samtools", "quickcheck", (staging / "assembly.cram").string()});
    }
    for (auto &s : suffixes)
      fs::rename(staging / ("assembly" + s), o.output + s);
    if (!o.cram.empty()) {
      fs::rename(staging / "assembly.fasta.fai", o.output + ".fasta.fai");
      fs::rename(staging / "assembly.cram", o.cram);
      fs::rename(staging / "assembly.cram.crai", o.cram + ".crai");
    }
    fs::remove_all(staging);
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "hpc-consensus: " << e.what() << '\n';
    if (!staging.empty())
      std::cerr << "Incomplete outputs retained in " << staging << '\n';
    return 1;
  }
}
