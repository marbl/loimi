// SPDX-License-Identifier: MIT-0
#include "core.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace hpc {
namespace {
std::map<int64_t, double> read_signed_errors(std::istream &row, uint32_t truth) {
  std::map<int64_t, double> probabilities;
  double sum = 0;
  while ((row >> std::ws) && !row.eof()) {
    int64_t error;
    double p;
    if (!(row >> error >> p) || error < 1 - int64_t(truth) || error > int64_t(UINT32_MAX) - truth ||
        !std::isfinite(p) || p <= 0 || p > 1 || !probabilities.emplace(error, p).second)
      throw std::runtime_error("Invalid signed run-length error probability");
    sum += p;
  }
  if (std::abs(sum - 1) > 1e-6)
    throw std::runtime_error("Signed run-length probabilities must sum to one");
  return probabilities;
}
} // namespace

RunModel RunModel::read(std::istream &input) {
  RunModel model;
  std::string line;
  bool header = false;
  while (std::getline(input, line)) {
    if (line.empty() || line[0] == '#')
      continue;
    std::istringstream row(line);
    if (!header) {
      std::string magic, extra;
      if (!(row >> magic >> model.observed_max >> model.minimum_depth) ||
          (magic != "HPC_RUN_MODEL_V1" && magic != "HPC_RUN_MODEL_V2") || model.observed_max < 1 ||
          model.observed_max > 1000 || model.minimum_depth < 1 || model.minimum_depth > 1000000)
        throw std::runtime_error("Invalid run model header");
      if (magic == "HPC_RUN_MODEL_V2" &&
          (!(row >> model.tail_radius >> model.tail_outlier_fraction >> model.tail_outlier_bins) ||
           model.tail_radius < 1 || model.tail_radius > 1000 || model.tail_outlier_bins < 1 ||
           model.tail_outlier_bins > 1000000 || !std::isfinite(model.tail_outlier_fraction) ||
           model.tail_outlier_fraction <= 0 || model.tail_outlier_fraction >= 1))
        throw std::runtime_error("Invalid signed run-length model parameters");
      if (row >> extra)
        throw std::runtime_error("Invalid run model header");
      header = true;
      continue;
    }
    std::string kind;
    row >> kind;
    if (kind == "tail") {
      std::string base;
      uint32_t truth;
      if (!model.tail_radius || !(row >> base >> truth) || base.size() != 1 ||
          std::string("ACGT").find(base[0]) == std::string::npos || truth < 1 || truth > 1000 ||
          !model.tail_probabilities[base[0]].emplace(truth, read_signed_errors(row, truth)).second)
        throw std::runtime_error("Invalid or duplicate signed run-length model row");
      continue;
    }
    size_t truth, loci;
    if (kind.size() != 1 || std::string("ACGT").find(kind[0]) == std::string::npos ||
        !(row >> truth >> loci) || truth < 1 || truth > 1000 || loci < 1)
      throw std::runtime_error("Invalid run model row");
    auto &rows = model.log_probabilities[kind[0]];
    if (truth != rows.size() + 1)
      throw std::runtime_error("Run model lengths must be contiguous from one per base");
    std::vector<double> probabilities(model.observed_max + 1);
    double sum = 0;
    for (double &p : probabilities) {
      if (!(row >> p) || !std::isfinite(p) || p <= 0 || p > 1)
        throw std::runtime_error("Run model probabilities must be finite and positive");
      sum += p;
      p = std::log(p);
    }
    std::string extra;
    if ((row >> extra) || std::abs(sum - 1) > 1e-6)
      throw std::runtime_error("Invalid run model probability row size or normalization");
    rows.push_back(std::move(probabilities));
  }
  if (!input.eof() || !header || model.log_probabilities.empty())
    throw std::runtime_error("Empty or unreadable run model");
  if (model.tail_radius && model.tail_probabilities.empty())
    throw std::runtime_error("Missing signed run-length model rows");
  for (const auto &[base, rows] : model.tail_probabilities) {
    auto primary = model.log_probabilities.find(base);
    if (primary == model.log_probabilities.end() || rows.rbegin()->first <= primary->second.size())
      throw std::runtime_error("Signed run-length rows must extend a primary model");
  }
  for (const auto &[base, rows] : model.log_probabilities) {
    auto &calls = model.single_allele_calls[base];
    calls.resize(model.observed_max + 1);
    for (size_t observed = 0; observed <= model.observed_max; ++observed) {
      double best = -std::numeric_limits<double>::infinity();
      for (size_t length = 0; length < rows.size(); ++length)
        if (rows[length][observed] > best) {
          best = rows[length][observed];
          calls[observed] = length + 1;
        }
    }
  }
  return model;
}

const RunModel::SignedRows *RunModel::tail_for(char base, uint32_t mode) const {
  auto found = tail_probabilities.find(base);
  return found != tail_probabilities.end() && found->second.count(mode) ? &found->second : nullptr;
}

uint32_t RunModel::estimate_tail(const SignedRows &rows, const Histogram &observations,
                                 uint32_t mode) const {
  // Keep the observed lengths uncensored. A signed error maps back to a
  // different observed length for each candidate, even beyond the old last bin.
  const double uniform =
      tail_outlier_fraction / std::max(tail_outlier_bins, observations.rbegin()->first);
  uint32_t result = mode;
  double best = -std::numeric_limits<double>::infinity();
  for (const auto &[candidate, probabilities] : rows) {
    if (std::abs(int64_t(candidate) - mode) > tail_radius)
      continue;
    double score = 0;
    for (const auto &[observed, count] : observations) {
      auto p = probabilities.find(int64_t(observed) - candidate);
      const double probability = p == probabilities.end() ? 0.0 : p->second;
      score += count * std::log((1.0 - tail_outlier_fraction) * probability + uniform);
    }
    if (score > best) {
      best = score;
      result = candidate;
    }
  }
  return result;
}

uint32_t RunModel::estimate_single(char base, uint32_t observed, uint32_t depth) const {
  // Avoid constructing an allocating map for the common single-allele run.
  auto found = log_probabilities.find(base);
  if (depth < minimum_depth || found == log_probabilities.end() || observed < 1)
    return observed;
  if (observed > found->second.size()) {
    if (const auto *tail = tail_for(base, observed))
      return estimate_tail(*tail, {{observed, depth}}, observed);
    return observed;
  }
  return single_allele_calls.at(base)[std::min<size_t>(observed, observed_max)];
}

uint32_t RunModel::estimate(char base, const Histogram &observations, uint32_t fallback) const {
  auto found = log_probabilities.find(base);
  if (found == log_probabilities.end() || fallback < 1)
    return fallback;
  const bool outside_primary = fallback > found->second.size();
  const auto *tail = outside_primary ? tail_for(base, fallback) : nullptr;
  if (outside_primary && !tail)
    return fallback;
  uint64_t depth = 0;
  for (auto [length, count] : observations)
    depth += count;
  if (depth < minimum_depth)
    return fallback;
  if (tail)
    return estimate_tail(*tail, observations, fallback);
  if (observations.size() == 1)
    return single_allele_calls.at(
        base)[std::min<size_t>(observations.begin()->first, observed_max)];
  double best = -std::numeric_limits<double>::infinity();
  uint32_t result = fallback;
  for (size_t length = 0; length < found->second.size(); ++length) {
    double score = 0;
    for (auto [observed, count] : observations)
      score += count * found->second[length][std::min<size_t>(observed, observed_max)];
    // Rows are ascending: exact score ties deterministically favor shorter
    // runs.
    if (score > best) {
      best = score;
      result = length + 1;
    }
  }
  return result;
}

std::vector<double> RunModel::likelihood_scores(char base, const Histogram &h,
                                                bool require_eligible) const {
  auto found = log_probabilities.find(base);
  auto mode = call({h}, 1);
  if (found == log_probabilities.end() ||
      (require_eligible && (mode.depth < minimum_depth || mode.length > found->second.size())))
    return {};
  std::vector<double> scores(found->second.size());
  for (size_t i = 0; i < scores.size(); ++i)
    for (auto [length, count] : h)
      scores[i] += count * found->second[i][std::min<size_t>(length, observed_max)];
  return scores;
}
bool RunModel::uncertain(char base, const Histogram &h) const {
  if (h.empty())
    return false;
  // Tail corrections are already selected for local realignment when they
  // change the mode. Keep the existing uncertainty test for other tail sites.
  auto scores = likelihood_scores(base, h);
  if (scores.empty()) {
    auto mode = call({h}, 1);
    return double(mode.peak) / mode.depth < .9;
  }
  if (scores.size() < 2)
    return false;
  std::partial_sort(scores.begin(), scores.begin() + 2, scores.end(), std::greater<double>());
  return scores[0] - scores[1] < std::log(100.0);
}
} // namespace hpc
