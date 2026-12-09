// SPDX-License-Identifier: MIT-0
#include "offsets.hpp"
#include "align/edlib.H"
#include "core.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace hpc {
namespace {
constexpr double missing_overlap_penalty = .01;
constexpr double indistinguishable_score_slack = .001;
constexpr size_t max_offset_loci = 128;
} // namespace

std::optional<int64_t> recover_hpc_start(const std::string &q, const std::string &ref,
                                         int64_t predicted) {
  constexpr int64_t anchor = 31, samples = 12, min_span = 1000;
  const int64_t q_begin = std::max<int64_t>(0, -predicted);
  const int64_t q_end = std::min<int64_t>(q.size(), int64_t(ref.size()) - predicted);
  if (q_end - q_begin < min_span)
    return {};

  struct Hit {
    int64_t query_pos, start;
  };
  std::vector<Hit> hits;
  std::vector<int64_t> starts;
  const std::string_view reference(ref);
  for (int64_t i = 0; i < samples; ++i) {
    const int64_t qpos = q_begin + (q_end - q_begin - anchor) * i / (samples - 1);
    const int64_t center = predicted + qpos;
    const int64_t lo = std::max<int64_t>(0, center - offset_search_radius);
    const int64_t hi = std::min<int64_t>(ref.size(), center + offset_search_radius + anchor);
    const auto nearby = reference.substr(lo, hi - lo);
    const auto seed = std::string_view(q).substr(qpos, anchor);
    auto p = nearby.find(seed);
    if (p == std::string_view::npos || nearby.find(seed, p + 1) != std::string_view::npos)
      continue;
    auto start = lo + int64_t(p) - qpos;
    hits.push_back({qpos, start});
    starts.push_back(start);
  }
  int64_t start;
  try {
    start = offset_cluster(std::move(starts), 3, offset_local_span);
  } catch (const std::runtime_error &) {
    return {};
  }
  if (std::abs(start - predicted) <= offset_local_span)
    return {};
  // Disallow a short island of matching sequence from relocating a long read.
  int64_t first = q_end, last = q_begin;
  for (auto hit : hits)
    if (std::abs(hit.start - start) <= offset_local_span) {
      first = std::min(first, hit.query_pos);
      last = std::max(last, hit.query_pos);
    }
  if (last - first < (q_end - q_begin) / 2)
    return {};
  return start;
}

std::vector<int64_t> internal_offsets(const std::string &q, const std::string &r, int64_t begin) {
  const size_t width = std::min<size_t>(5000, r.size() / 4);
  std::vector<int64_t> result;
  if (width < 128 || q.size() < width)
    return result;
  for (size_t i = 0; i < 5; ++i) {
    size_t qb = (q.size() - width) * i / 4;
    auto chunk = q.substr(qb, width);
    size_t p = r.find(chunk);
    if (p != std::string::npos && r.find(chunk, p + 1) == std::string::npos)
      result.push_back(begin + int64_t(qb) - int64_t(p));
  }
  std::sort(result.begin(), result.end());
  result.erase(std::unique(result.begin(), result.end()), result.end());
  return result;
}

int64_t internal_offset_cluster(const std::vector<std::vector<int64_t>> &reads, size_t required,
                                int64_t tolerance) {
  std::vector<int64_t> starts;
  size_t informative = 0;
  for (const auto &r : reads) {
    informative += !r.empty();
    starts.insert(starts.end(), r.begin(), r.end());
  }
  std::sort(starts.begin(), starts.end());
  auto votes = [&](int64_t lo) {
    std::vector<int64_t> v;
    for (const auto &r : reads) {
      std::vector<int64_t> within;
      for (auto x : r)
        if (x >= lo && x - lo <= tolerance)
          within.push_back(x);
      if (!within.empty()) {
        std::sort(within.begin(), within.end());
        v.push_back(within[(within.size() - 1) / 2]);
      }
    }
    std::sort(v.begin(), v.end());
    return v;
  };
  std::vector<int64_t> best;
  int64_t start = 0;
  for (auto x : starts) {
    auto v = votes(x);
    if (v.size() > best.size()) {
      best = std::move(v);
      start = x;
    }
  }
  if (best.empty() || best.size() < required || best.size() * 4 < informative * 3)
    throw std::runtime_error("Insufficient independent internal offset anchors");
  for (auto x : starts)
    if (std::abs(x - start) > 2 * tolerance && votes(x).size() * 2 >= best.size())
      throw std::runtime_error("Competing internal offset anchors");
  return best[(best.size() - 1) / 2];
}
std::vector<TemplateOffsetAnchor> template_offset_anchors(const std::string &reference) {
  // Probe both template ends at a bounded cost, once per failed tig rather
  // than once per read. Overlapping words may hit the same rare variant; they
  // are alternative proposals, never independent votes.
  constexpr size_t width = 128, edge = 4096, stride = 64;
  std::vector<TemplateOffsetAnchor> result;
  if (reference.size() < width)
    return result;
  std::set<size_t> starts;
  for (size_t delta = 0; delta < edge && delta <= reference.size() - width; delta += stride) {
    starts.insert(delta);
    starts.insert(reference.size() - width - delta);
  }
  for (size_t begin : starts) {
    auto word = reference.substr(begin, width);
    if (word.find('N') == std::string::npos && reference.find(word) == begin &&
        reference.find(word, begin + 1) == std::string::npos)
      result.push_back({begin, std::move(word)});
  }
  return result;
}

std::vector<int64_t> template_anchor_offsets(const std::string &query,
                                             const std::vector<TemplateOffsetAnchor> &anchors,
                                             int64_t layout_begin) {
  std::vector<int64_t> result;
  for (const auto &anchor : anchors) {
    auto begin = query.find(anchor.sequence);
    if (begin != std::string::npos && query.find(anchor.sequence, begin + 1) == std::string::npos)
      result.push_back(layout_begin + int64_t(begin) - int64_t(anchor.begin));
  }
  std::sort(result.begin(), result.end());
  result.erase(std::unique(result.begin(), result.end()), result.end());
  return result;
}

OffsetChoice choose_template_anchor_offset(const std::vector<OffsetAnchorRow> &rows,
                                           size_t required) {
  std::map<std::string, std::pair<int, std::vector<int64_t>>> molecules;
  for (const auto &row : rows) {
    if (row.tier < 0)
      throw std::invalid_argument("Invalid template-anchor tier");
    if (row.offsets.empty())
      continue;
    auto [it, inserted] = molecules.try_emplace(row.molecule, row.tier, row.offsets);
    auto &[tier, values] = it->second;
    if (!inserted && row.tier < tier) {
      tier = row.tier;
      values = row.offsets;
    } else if (!inserted && row.tier == tier)
      values.insert(values.end(), row.offsets.begin(), row.offsets.end());
  }
  if (molecules.empty())
    throw std::runtime_error("No unique template anchors");
  int tier = std::numeric_limits<int>::max();
  for (const auto &[id, row] : molecules)
    tier = std::min(tier, row.first);
  std::vector<std::vector<int64_t>> preferred;
  for (const auto &[id, row] : molecules)
    if (row.first == tier)
      preferred.push_back(row.second);
  constexpr int64_t tolerance = 20;
  auto candidate = internal_offset_cluster(preferred, 1, tolerance);
  size_t support = 0;
  for (const auto &[id, row] : molecules) {
    support += std::any_of(row.second.begin(), row.second.end(),
                           [&](int64_t x) { return std::abs(x - candidate) <= tolerance; });
    // A molecule with a second distant exact origin is not unique evidence,
    // even if one of its anchor windows also supports this candidate.
    if (std::any_of(row.second.begin(), row.second.end(),
                    [&](int64_t x) { return std::abs(x - candidate) > 2 * tolerance; }))
      throw std::runtime_error("Competing unique template anchors");
  }
  if (support < required || support * 4 < molecules.size() * 3)
    throw std::runtime_error("Insufficient independent unique template anchors");
  return {candidate, support, molecules.size(), 0, tier, 0};
}

uint64_t offset_sample_key(uint32_t id) {
  uint64_t x = uint64_t(id) + 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

// Two separated, template-unique exact chunks establish a candidate origin.
static std::vector<int64_t> chained_offsets(const std::string &q, const std::string &r,
                                            int64_t begin, size_t max_width, size_t min_width) {
  for (size_t width = std::min(max_width, r.size() / 4); width >= min_width; width /= 2) {
    if (q.size() < 2 * width)
      continue;
    size_t samples = std::min<size_t>(64, 1 + (q.size() - width + width / 2 - 1) / (width / 2));
    std::vector<std::pair<int64_t, size_t>> points;
    for (size_t i = 0; i < samples; ++i) {
      size_t qb = (q.size() - width) * i / (samples - 1);
      auto chunk = q.substr(qb, width);
      if (chunk.find('N') != std::string::npos)
        continue;
      size_t hit = r.find(chunk);
      if (hit != std::string::npos && r.find(chunk, hit + 1) == std::string::npos)
        points.emplace_back(begin + int64_t(qb) - int64_t(hit), qb);
    }
    std::sort(points.begin(), points.end());
    std::vector<int64_t> result;
    for (size_t i = 0; i < points.size(); ++i) {
      size_t j = i, lo = points[i].second, hi = lo;
      while (j < points.size() && points[j].first - points[i].first <= 20) {
        lo = std::min(lo, points[j].second);
        hi = std::max(hi, points[j].second);
        ++j;
      }
      if (hi - lo >= width)
        result.push_back(points[i + (j - i - 1) / 2].first);
    }
    std::sort(result.begin(), result.end());
    result.erase(std::unique(result.begin(), result.end()), result.end());
    if (!result.empty())
      return result;
  }
  return {};
}

std::vector<int64_t> discover_offsets(const std::string &q, const std::string &r, int64_t begin,
                                      double rate) {
  // This rescue establishes an origin from sequence, not just layout geometry.
  // Tiny matches cannot provide a reliable anchor even when many reads agree.
  if (std::min(q.size(), r.size()) < 128 || q.size() > INT32_MAX || r.size() > INT32_MAX)
    return {};
  const bool enclosing = q.size() > r.size();
  const auto &small = enclosing ? r : q;
  const auto &large = enclosing ? q : r;
  auto a = merylutil::edlibAlign(small.data(), small.size(), large.data(), large.size(),
                                 merylutil::edlibNewAlignConfig(int(std::ceil(rate * small.size())),
                                                                merylutil::EDLIB_MODE_HW,
                                                                merylutil::EDLIB_TASK_LOC));
  // Do not turn tied whole-overlap evidence into a confident isolated seed.
  bool resolved = a.editDistance >= 0 && a.numLocations > 0 && a.startLocations;
  // Nearby optimal endpoints describe local alignment uncertainty, not a
  // different repeat copy. Preserve only a single local locus here.
  bool tied = false;
  if (resolved)
    for (int i = 1; i < a.numLocations; ++i)
      tied |= std::abs(a.startLocations[i] - a.startLocations[0]) > offset_local_span ||
              std::abs(a.endLocations[i] - a.endLocations[0]) > offset_local_span;
  resolved &= !tied;
  int64_t p = resolved ? a.startLocations[0] : -1;
  // A noisy reverse alignment pinned to a read boundary can be a truncated
  // template, rather than a truly enclosing read. Let internal chains test it.
  bool truncated =
      resolved && a.editDistance > 0 && (p == 0 || a.endLocations[0] + 1 == int(large.size()));
  merylutil::edlibFreeAlignResult(a);
  if (resolved && !truncated)
    return {enclosing ? begin + p : begin - p};
  if (tied)
    return {};

  // Sparse partial overlaps can contain several good shorter anchors but no
  // two 2-kb anchors separated by 2 kb. Try smaller exact chunks only when
  // the stronger chain fails. Every proposal still needs fixed-overlap scoring.
  return chained_offsets(q, r, begin, 2000, 128);
}

std::vector<int64_t> discover_rescue_offsets(const std::string &q, const std::string &r,
                                             const std::vector<int64_t> &starts,
                                             size_t layout_length, size_t period, double rate,
                                             bool short_anchors) {
  if (period && (period < 2 || template_repeat_period(r) != period))
    throw std::invalid_argument("Periodic discovery requires a verified whole-template period");
  if (starts.empty() || (period && layout_length < r.size()) ||
      std::min(q.size(), r.size()) < 128 || q.size() > INT32_MAX || r.size() > INT32_MAX)
    return {};
  const bool enclosing = q.size() > r.size();
  const auto &small = enclosing ? r : q;
  const auto &large = enclosing ? q : r;
  auto a = merylutil::edlibAlign(small.data(), small.size(), large.data(), large.size(),
                                 merylutil::edlibNewAlignConfig(int(std::ceil(rate * small.size())),
                                                                merylutil::EDLIB_MODE_HW,
                                                                merylutil::EDLIB_TASK_LOC));
  auto equivalent = [&](int64_t delta) {
    size_t distance = size_t(std::abs(delta));
    if (distance <= size_t(offset_local_span))
      return true;
    size_t phase = distance % period;
    return std::min(phase, period - phase) <= std::min<size_t>(20, period / 4);
  };
  bool valid = a.editDistance >= 0 && a.numLocations > 0 && a.startLocations;
  int64_t lo = INT64_MAX, hi = INT64_MIN;
  // The general case also permits a template overhang, as the ordinary
  // overlap scorer does. Keep all actual hypotheses within the work limit.
  constexpr size_t max_query_origins = 4096;
  constexpr int64_t min_overlap = 1000;
  const int64_t template_length = int64_t(r.size());
  const int64_t first_origin = period ? 0 : min_overlap - template_length;
  const int64_t last_origin =
      period ? int64_t(layout_length) - template_length : int64_t(layout_length) - min_overlap;
  std::set<int64_t> origins;
  // Bound even duplicate hit/placement pairs, which may not grow the set.
  size_t remaining_pairs = 65536;
  bool over_budget = false;
  auto add_origin = [&](int64_t origin) {
    origins.insert(origin);
    over_budget = --remaining_pairs == 0 || origins.size() > max_query_origins;
  };
  for (int i = 0; valid && !over_budget && i < a.numLocations; ++i) {
    if (period)
      valid &= equivalent(int64_t(a.startLocations[i]) - a.startLocations[0]) &&
               equivalent(int64_t(a.endLocations[i]) - a.endLocations[0]);
    int64_t relative = enclosing ? a.startLocations[i] : -int64_t(a.startLocations[i]);
    // Find known placements compatible with whole-template containment. Keep
    // actual optimal origins without interpolating noisy reads or constructing
    // a Cartesian product of repetitive query hits and layout placements.
    auto first = std::lower_bound(starts.begin(), starts.end(), first_origin - relative);
    auto last = std::upper_bound(starts.begin(), starts.end(), last_origin - relative);
    if (first_origin > last_origin || first == last)
      continue;
    if (!period) {
      while (first != last && !over_budget)
        add_origin(relative + *first++);
    } else {
      lo = std::min(lo, relative + *first);
      hi = std::max(hi, relative + *std::prev(last));
    }
  }
  merylutil::edlibFreeAlignResult(a);
  if (!period && r.size() >= size_t(min_overlap) && short_anchors && !over_budget) {
    // Short chains add hypotheses missed by the best whole-overlap matches.
    // They use the same strict downstream scoring and never vote themselves.
    for (auto relative : chained_offsets(q, r, 0, 64, 32))
      for (auto first = std::lower_bound(starts.begin(), starts.end(), first_origin - relative);
           first != starts.end() && *first <= last_origin - relative && !over_budget; ++first)
        add_origin(relative + *first);
  }
  if (over_budget)
    throw std::runtime_error("Offset rescue exceeds the per-query origin budget");
  if (!period)
    return {origins.begin(), origins.end()};
  if (!valid || lo == INT64_MAX)
    return {};
  return lo == hi ? std::vector<int64_t>{lo} : std::vector<int64_t>{lo, hi};
}

OffsetScore score_offset_overlap(const std::string &q, const std::string &r, int64_t begin,
                                 int64_t end, int64_t offset, double rate) {
  auto b = begin - offset, e = end - offset;
  auto lo = std::max<int64_t>(0, b), hi = std::min<int64_t>(r.size(), e);
  if (hi <= lo || hi - lo < 128 || hi - lo < int64_t(std::min<size_t>(1000, r.size())))
    return {};
  // Clip only the overhang predicted by the layout transform. Using an infix
  // alignment of the entire read here would silently relocate a candidate to
  // whichever repeat copy aligns best, invalidating the coordinate check.
  int64_t qb = std::max<int64_t>(0, -b);
  int64_t qe = e <= int64_t(r.size()) ? int64_t(q.size())
                                      : std::min<int64_t>(q.size(), int64_t(r.size()) - b);
  if (qb >= qe || qe - qb > INT32_MAX || hi - lo > INT32_MAX)
    return {};
  auto a = merylutil::edlibAlign(q.data() + qb, int(qe - qb), r.data() + lo, int(hi - lo),
                                 merylutil::edlibNewAlignConfig(int(std::ceil(rate * (hi - lo))),
                                                                merylutil::EDLIB_MODE_NW,
                                                                merylutil::EDLIB_TASK_DISTANCE));
  int edits = a.editDistance;
  merylutil::edlibFreeAlignResult(a);
  return edits < 0 ? OffsetScore{} : OffsetScore{size_t(hi - lo), size_t(edits)};
}

OffsetScore score_offset_overlap_local(const std::string &q, const std::string &r, int64_t begin,
                                       int64_t end, int64_t offset, double rate) {
  auto b = begin - offset, e = end - offset;
  auto lo = std::max<int64_t>(0, b), hi = std::min<int64_t>(r.size(), e);
  int64_t qb = std::max<int64_t>(0, -b);
  int64_t qe = e <= int64_t(r.size()) ? int64_t(q.size())
                                      : std::min<int64_t>(q.size(), int64_t(r.size()) - b);
  if (hi - lo < 1000 || qb >= qe || qe - qb > INT32_MAX || hi - lo > INT32_MAX)
    return {};
  // Remove only the uncertain terminal coordinates from the scored reference.
  // The query window stays fixed: HW alignment can adjust each endpoint by at
  // most radius, but cannot search the rest of an enclosing repetitive read.
  int64_t radius = std::min<int64_t>(offset_local_span, (hi - lo) / 8);
  auto length = hi - lo - 2 * radius;
  auto a = merylutil::edlibAlign(r.data() + lo + radius, int(length), q.data() + qb, int(qe - qb),
                                 merylutil::edlibNewAlignConfig(int(std::ceil(rate * length)),
                                                                merylutil::EDLIB_MODE_HW,
                                                                merylutil::EDLIB_TASK_LOC));
  bool valid = false;
  for (int i = 0; a.editDistance >= 0 && i < a.numLocations; ++i)
    valid |= a.startLocations[i] <= 2 * radius && a.endLocations[i] + 1 >= qe - qb - 2 * radius;
  int edits = a.editDistance;
  merylutil::edlibFreeAlignResult(a);
  return valid ? OffsetScore{size_t(length), size_t(edits)} : OffsetScore{};
}

bool validate_offset_overlap(const std::string &q, const std::string &r, int64_t begin, int64_t end,
                             int64_t offset, double rate) {
  return score_offset_overlap(q, r, begin, end, offset, rate).overlap != 0;
}

std::string offset_molecule(const std::string &name, uint32_t id) {
  // Corrected ONT and its original UL record can have different packaged IDs.
  // Recognize only the explicit hifi_UUID / ont_UUID convention; do not guess
  // identities from arbitrary names or remove PacBio subread/CCS suffixes.
  size_t prefix = name.starts_with("hifi_") ? 5 : name.starts_with("ont_") ? 4 : 0;
  if (prefix && name.size() == prefix + 36) {
    auto uuid = name.substr(prefix);
    bool valid = true;
    for (size_t i = 0; i < uuid.size(); ++i) {
      bool dash = i == 8 || i == 13 || i == 18 || i == 23;
      valid &= dash ? uuid[i] == '-' : bool(std::isxdigit(static_cast<unsigned char>(uuid[i])));
      uuid[i] = std::tolower(static_cast<unsigned char>(uuid[i]));
    }
    if (valid)
      return "uuid:" + uuid;
  }
  return "id:" + std::to_string(id);
}

std::vector<int64_t> offset_candidates(const std::vector<OffsetEvidence> &reads,
                                       const std::vector<int> &tiers) {
  if (reads.size() != tiers.size())
    throw std::invalid_argument("Offset tier/evidence size mismatch");
  struct Proposal {
    int64_t value;
    int tier;
    uint32_t id;
  };
  std::vector<Proposal> proposals;
  for (size_t i = 0; i < reads.size(); ++i)
    for (auto x : reads[i].offsets)
      proposals.push_back({x, tiers[i], reads[i].id});
  std::sort(proposals.begin(), proposals.end(), [](auto a, auto b) { return a.value < b.value; });
  std::vector<int64_t> result;
  for (size_t i = 0; i < proposals.size();) {
    size_t end = i;
    int tier = proposals[i].tier;
    while (end < proposals.size() &&
           proposals[end].value - proposals[i].value <= offset_local_span) {
      tier = std::min(tier, proposals[end].tier);
      ++end;
    }
    std::vector<int64_t> preferred;
    std::map<uint32_t, std::vector<int64_t>> by_id;
    for (size_t j = i; j < end; ++j)
      if (proposals[j].tier == tier)
        by_id[proposals[j].id].push_back(proposals[j].value);
    for (auto &[id, values] : by_id) {
      values.erase(std::unique(values.begin(), values.end()), values.end());
      preferred.push_back(values[(values.size() - 1) / 2]);
    }
    std::sort(preferred.begin(), preferred.end());
    result.push_back(preferred[(preferred.size() - 1) / 2]);
    i = end;
  }
  // This is a failure-only bounded diagnostic, not an unbounded all-pairs
  // mapper. Excessive locus ambiguity must fail explicitly instead of dropping
  // an arbitrary competitor or growing chromosome-scale alignment work.
  if (result.size() > max_offset_loci)
    throw std::runtime_error("Offset rescue has more than 128 distinct candidate loci");
  return result;
}

size_t template_repeat_period(const std::string &reference) {
  if (reference.size() < 2 || reference.find('N') != std::string::npos)
    return 0;
  auto anchor = reference.substr(0, std::min<size_t>(256, reference.size() / 2));
  size_t pos = 0;
  for (size_t attempt = 0; attempt < 128; ++attempt) {
    pos = reference.find(anchor, pos + 1);
    if (pos == std::string::npos || pos > reference.size() / 2)
      break;
    if (std::equal(reference.begin() + pos, reference.end(), reference.begin()))
      return pos;
  }
  return 0;
}

BoundaryAlignment align_layout_boundary(const std::string &q, const std::string &r, bool left,
                                        bool right, size_t predicted_begin, size_t radius,
                                        double rate) {
  if (q.empty() || r.empty() || (!left && !right) || radius > size_t(offset_local_span) ||
      predicted_begin >= q.size() || q.size() > INT32_MAX || r.size() > INT32_MAX)
    throw std::runtime_error("Invalid layout boundary alignment");
  size_t qb = left ? predicted_begin : 0;
  size_t qe = right ? std::min(q.size(), qb + r.size()) : q.size();
  size_t lo = left && qb > radius ? qb - radius : 0;
  size_t hi = right ? std::min(q.size(), qe + radius) : q.size();
  auto query = q.substr(lo, hi - lo);
  auto target = r;
  bool reverse = left && !right;
  if (reverse) {
    std::reverse(query.begin(), query.end());
    std::reverse(target.begin(), target.end());
  }
  auto a = merylutil::edlibAlign(target.data(), target.size(), query.data(), query.size(),
                                 merylutil::edlibNewAlignConfig(int(std::ceil(rate * r.size())),
                                                                left && right
                                                                    ? merylutil::EDLIB_MODE_HW
                                                                    : merylutil::EDLIB_MODE_SHW,
                                                                merylutil::EDLIB_TASK_LOC));
  size_t best = SIZE_MAX, begin = 0, end = 0;
  for (int i = 0; a.editDistance >= 0 && i < a.numLocations; ++i) {
    size_t b = a.startLocations[i], e = a.endLocations[i] + 1;
    if (reverse) {
      auto old = b;
      b = query.size() - e;
      e = query.size() - old;
    }
    b += lo;
    e += lo;
    size_t db = b > qb ? b - qb : qb - b, de = e > qe ? e - qe : qe - e;
    if (db > (left ? radius : 0) || de > (right ? radius : 0) || e <= b)
      continue;
    if (db + de < best || (db + de == best && b < begin)) {
      best = db + de;
      begin = b;
      end = e;
    }
  }
  merylutil::edlibFreeAlignResult(a);
  if (best == SIZE_MAX)
    throw std::runtime_error("No boundary alignment near layout prediction");
  return {align(q.substr(begin, end - begin), r, rate), begin, end};
}

BoundaryAlignment align_marker_boundary(const std::string &query, const std::string &reference,
                                        bool left, bool right, size_t predicted_begin,
                                        double max_error) {
  try {
    return align_boundary(query, reference, left, right, max_error);
  } catch (const std::runtime_error &) {
    return align_layout_boundary(query, reference, left, right, predicted_begin, offset_local_span,
                                 max_error);
  }
}

BoundaryAlignment align_repeat_boundary(const std::string &q, const std::string &r, bool left,
                                        bool right, size_t predicted_begin, size_t period,
                                        double rate) {
  if (period < 2)
    throw std::runtime_error("Invalid repeat boundary period");
  return align_layout_boundary(q, r, left, right, predicted_begin,
                               std::min<size_t>(offset_local_span, (period - 1) / 2), rate);
}

// A whole-template period makes origins equivalent only when their residues
// fit one small circular arc. Checking the arc (rather than linking nearby
// pairs) prevents a chain of drift from joining incompatible repeat phases.
static bool single_repeat_phase(const std::vector<int64_t> &candidates, size_t period) {
  if (period < 2 || candidates.size() < 2)
    return false;
  const auto [first, last] = std::minmax_element(candidates.begin(), candidates.end());
  if (*last - *first < int64_t(period) / 2)
    return false;
  std::vector<size_t> phases;
  for (auto origin : candidates) {
    auto residue = origin % int64_t(period);
    phases.push_back(residue < 0 ? residue + int64_t(period) : residue);
  }
  std::sort(phases.begin(), phases.end());
  size_t largest_gap = period - phases.back() + phases.front();
  for (size_t i = 1; i < phases.size(); ++i)
    largest_gap = std::max(largest_gap, phases[i] - phases[i - 1]);
  return period - largest_gap <= std::min<size_t>(20, period / 4);
}

OffsetChoice choose_joint_offset(const std::vector<int64_t> &candidates,
                                 const std::vector<OffsetRow> &rows, const std::string &reference,
                                 OffsetSupportPolicy policy, size_t repeat_layout_length) {
  const size_t n = candidates.size();
  if (!n || rows.empty())
    throw std::runtime_error("No joint offset candidates");
  std::map<std::string, std::vector<const OffsetRow *>> molecules;
  std::set<int> tiers;
  for (const auto &row : rows) {
    if (row.scores.size() != n || row.tier < 0)
      throw std::invalid_argument("Invalid joint offset score row");
    molecules[row.molecule].push_back(&row);
    tiers.insert(row.tier);
  }
  std::map<int, std::vector<size_t>> votes, unique_votes;
  std::map<int, std::vector<std::vector<size_t>>> phase_ballots;
  std::map<int, size_t> informative;
  for (auto tier : tiers) {
    votes[tier].resize(n);
    unique_votes[tier].resize(n);
  }
  for (const auto &[molecule, placements] : molecules) {
    int tier = std::numeric_limits<int>::max();
    for (auto row : placements)
      if (std::any_of(row->scores.begin(), row->scores.end(),
                      [](auto s) { return s.overlap != 0; }))
        tier = std::min(tier, row->tier);
    if (tier == std::numeric_limits<int>::max())
      continue;
    size_t longest = 0;
    for (auto row : placements)
      if (row->tier == tier)
        for (auto s : row->scores)
          longest = std::max(longest, s.overlap);
    std::vector<double> cost(n, std::numeric_limits<double>::infinity());
    std::vector<bool> unique(n, false);
    for (auto row : placements) {
      if (row->tier != tier)
        continue;
      for (size_t i = 0; i < n; ++i) {
        auto s = row->scores[i];
        if (!s.overlap)
          continue;
        // Do not reward an incorrect origin merely for leaving a tiny perfect
        // overlap. A modest coverage penalty still permits genuine overhangs.
        double c = double(s.edits) / s.overlap +
                   missing_overlap_penalty * (1. - double(s.overlap) / longest);
        if (c < cost[i]) {
          cost[i] = c;
          unique[i] = row->unique;
        }
      }
    }
    double best = *std::min_element(cost.begin(), cost.end());
    ++informative[tier];
    std::vector<size_t> ballot;
    for (size_t i = 0; i < n; ++i)
      // Near-equal alignments support both hypotheses, never an arbitrary
      // winner.
      if (cost[i] <= best + indistinguishable_score_slack) {
        ++votes[tier][i];
        unique_votes[tier][i] += unique[i];
        if (repeat_layout_length)
          ballot.push_back(i);
      }
    if (repeat_layout_length)
      phase_ballots[tier].push_back(std::move(ballot));
  }
  std::vector<size_t> support(n);
  for (auto tier : tiers)
    for (size_t i = 0; i < n; ++i)
      support[i] += votes[tier][i];
  // A three-molecule sample may contain one outlier, just as four/five-read
  // samples already can. Keep the existing minimum unchanged for every other
  // sample size; tier agreement and competing-candidate checks still apply.
  const bool adaptive = policy == OffsetSupportPolicy::SparseRescue;
  size_t required = adaptive ? 3 : std::min<size_t>(3, molecules.size() / 2 + 1);
  size_t total = 0;
  for (auto [tier, count] : informative)
    total += count;
  std::ostringstream rejected;
  // Decide within one tier at a time. A higher tier with split, tied, or
  // insufficiently corroborated evidence cannot veto a decisive lower tier.
  // Cross-tier support is used only for the independent-molecule minimum:
  // lower-tier abundance never overrides a qualifying higher-tier decision.
  // First preserve all evidence-based decisions, including a decisive later
  // tier. Only if every tier is unresolved may repeat equivalence break a tie.
  size_t period = 0;
  for (unsigned pass = 0; pass < 2; ++pass) {
    const bool rescue = pass && !adaptive;
    if (rescue) {
      period = template_repeat_period(reference);
      if (!period)
        break;
    }
    for (auto tier : tiers) {
      if (!informative[tier])
        continue;
      auto compare = [&](size_t a, size_t b) {
        if (votes[tier][a] != votes[tier][b])
          return votes[tier][a] > votes[tier][b] ? 1 : -1;
        if (unique_votes[tier][a] != unique_votes[tier][b])
          return unique_votes[tier][a] > unique_votes[tier][b] ? 1 : -1;
        return 0;
      };
      size_t best = 0;
      for (size_t i = 1; i < n; ++i)
        if (compare(i, best) > 0 ||
            (rescue && compare(i, best) == 0 && candidates[i] < candidates[best]))
          best = i;
      size_t runner = 0;
      bool tied = false;
      for (size_t i = 0; i < n; ++i)
        if (i != best && std::abs(candidates[i] - candidates[best]) >
                             (adaptive ? offset_local_span : 2 * offset_local_span)) {
          runner = std::max(runner, support[i]);
          if (compare(i, best) == 0) {
            size_t distance = std::abs(candidates[i] - candidates[best]);
            size_t phase = period ? distance % period : 0;
            // Allow the same small coordinate drift as internal offset clusters,
            // not arbitrary phase shifts or partially repetitive templates.
            bool equivalent = rescue && distance >= period / 2 &&
                              std::min(phase, period - phase) <= std::min<size_t>(20, period / 4);
            tied |= !equivalent;
          }
        }
      bool majority = votes[tier][best] * 5 >= informative[tier] * 3;
      // Sparse tiers can be decisive even when other sampled molecules provide
      // no usable alignment. Keep the distant-candidate ambiguity veto: one read
      // supporting two repeat copies is not a resolved unanimous vote.
      bool unanimous = votes[tier][best] == informative[tier];
      bool enough = support[best] >= required || (!adaptive && unanimous);
      // Reduce the floor only after no tier passes the ordinary three-vote
      // requirement. Sparse decisions must beat distant alternatives across
      // tiers, and the one-molecule case requires a unique layout placement.
      if (adaptive && pass)
        enough = total <= 5 && runner < support[best] &&
                 (support[best] >= 2 ||
                  (total == 1 && molecules.size() <= 2 && unique_votes[tier][best] == 1));
      if (enough && majority && !tied)
        return {candidates[best], support[best], total, runner, tier, period};
      rejected << " tier=" << tier << " candidate=" << candidates[best]
               << " tier_support=" << votes[tier][best] << "/" << informative[tier]
               << " support=" << support[best]
               << " required=" << (adaptive && pass ? (total == 1 ? 1 : 2) : required)
               << " runner_up=" << runner << " tied=" << tied << " majority=" << majority << ";";
    }
  }
  // The final full-locus pass may find unanimous phase evidence on an exact
  // repeat even when individual copies split the votes. Every informative
  // molecule voted for at least one candidate in this one phase. Choose a
  // real contained origin with support from at least three molecules in the
  // first qualifying tier. Never sum per-copy votes or invent a new origin.
  if (adaptive && repeat_layout_length >= reference.size() && repeat_layout_length) {
    const size_t exact_period = template_repeat_period(reference);
    if (exact_period) {
      const bool all_one_phase = single_repeat_phase(candidates, exact_period);
      const auto last_origin = int64_t(repeat_layout_length - reference.size());
      for (auto tier : tiers) {
        // An isolated alignment can introduce a spurious phase. Count each
        // molecule once across copies of the same phase, and require at least
        // three quarters of the informative tier to support a single phase.
        // A molecule consistent with another phase cannot corroborate this
        // decision. Count copy-level votes separately when choosing an origin.
        std::vector<bool> accepted(n, all_one_phase);
        const auto width = std::min<int64_t>(20, exact_period / 4);
        if (!all_one_phase)
          for (size_t i = 0; i < n; ++i) {
            auto in_phase = [&](size_t j) {
              const int64_t period = exact_period;
              const auto distance = (candidates[j] - candidates[i]) % period;
              return (distance + period) % period <= width;
            };
            size_t exclusive = 0;
            for (const auto &ballot : phase_ballots[tier])
              exclusive += std::all_of(ballot.begin(), ballot.end(), in_phase);
            if (exclusive >= 3 && exclusive * 4 >= informative[tier] * 3)
              for (size_t j = 0; j < n; ++j)
                accepted[j] = accepted[j] || in_phase(j);
          }
        size_t best = n;
        for (size_t i = 0; i < n; ++i) {
          if (!accepted[i] || candidates[i] < 0 || candidates[i] > last_origin ||
              votes[tier][i] < 3)
            continue;
          if (best == n ||
              std::make_tuple(votes[tier][i], unique_votes[tier][i], -candidates[i]) >
                  std::make_tuple(votes[tier][best], unique_votes[tier][best], -candidates[best]))
            best = i;
        }
        if (best != n) {
          size_t runner_up = 0;
          for (size_t i = 0; i < n; ++i)
            if (i != best && std::abs(candidates[i] - candidates[best]) > offset_local_span)
              runner_up = std::max(runner_up, support[i]);
          return {candidates[best], support[best], total, runner_up, tier, exact_period};
        }
      }
    }
  }
  throw std::runtime_error("Joint offset unresolved:" + rejected.str());
}
} // namespace hpc
