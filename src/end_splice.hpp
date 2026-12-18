// SPDX-License-Identifier: MIT-0
#pragma once

#include <algorithm>
#include <string_view>

namespace hpc {
// The trace aligns the existing extension to a candidate from the same
// boundary. Require close agreement across the overlap nearest the join.
inline bool supported_end_splice(std::string_view ops) {
  constexpr size_t max_overlap = 500;
  constexpr size_t exact_at_join = 5;
  constexpr size_t max_edit_percent = 5;
  if (ops.empty())
    return false;
  const auto overlap = ops.substr(ops.size() - std::min(ops.size(), max_overlap));
  const auto exact = std::min(overlap.size(), exact_at_join);
  const auto edits =
      std::count_if(overlap.begin(), overlap.end(), [](char op) { return op != '='; });
  const auto max_edits = overlap.size() * max_edit_percent / 100;
  return std::all_of(overlap.end() - exact, overlap.end(), [](char op) { return op == '='; }) &&
         static_cast<size_t>(edits) <= max_edits;
}
} // namespace hpc
