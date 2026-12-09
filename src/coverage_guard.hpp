// SPDX-License-Identifier: MIT-0
#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace hpc {
struct HpcInterval {
  size_t begin = 0, end = 0; // Zero-based, half-open template run coordinates.
};

inline constexpr size_t unsupported_run_limit = 50000;
inline constexpr int64_t expected_unique_depth = 3;

// The unsupported intervals are sorted and disjoint. Expected intervals are
// one per eligible unique read, including reads that failed HPC alignment.
// Return long intersections with sustained expected depth in template order.
// No chromosome-length depth array is needed.
inline std::vector<HpcInterval> covered_evidence_gaps(const std::vector<HpcInterval> &unsupported,
                                                      const std::vector<HpcInterval> &expected) {
  if (unsupported.empty())
    return {};
  struct Event {
    size_t pos;
    int change;
  };
  std::vector<Event> events;
  for (const auto &read : expected) {
    size_t begin = std::max(read.begin, unsupported.front().begin);
    size_t end = std::min(read.end, unsupported.back().end);
    if (begin < end) {
      events.push_back({begin, 1});
      events.push_back({end, -1});
    }
  }
  std::sort(events.begin(), events.end(), [](auto a, auto b) { return a.pos < b.pos; });
  std::vector<HpcInterval> result;
  int64_t depth = 0;
  size_t covered_begin = 0, gap = 0;
  for (size_t i = 0; i < events.size();) {
    size_t pos = events[i].pos;
    auto before = depth;
    // A read ending where another starts does not interrupt half-open coverage.
    do {
      depth += events[i++].change;
    } while (i < events.size() && events[i].pos == pos);
    if (before < expected_unique_depth && depth >= expected_unique_depth)
      covered_begin = pos;
    if (before >= expected_unique_depth && depth < expected_unique_depth) {
      while (gap < unsupported.size() && unsupported[gap].begin < pos) {
        size_t begin = std::max(covered_begin, unsupported[gap].begin);
        size_t end = std::min(pos, unsupported[gap].end);
        if (begin < end && end - begin >= unsupported_run_limit)
          result.push_back({begin, end});
        if (unsupported[gap].end > pos)
          break;
        ++gap;
      }
    }
  }
  return result;
}
} // namespace hpc
