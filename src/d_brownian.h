#ifndef FASTPHYLOSIG_D_BROWNIAN_H
#define FASTPHYLOSIG_D_BROWNIAN_H

#include "numeric_utils.h"

namespace fastphylosig {

// Retain the sampled increments as well as their rounded root-to-node sums.
// Only ranks near the cutoff need a comparison using the original increments.
class DBrownianRanks {
 public:
  DBrownianRanks(int n_tip, int n_node, int first_tip)
    : n_tip_(n_tip), first_tip_(first_tip), values_(n_node), increments_(n_node),
      parent_(n_node), depth_(n_node), sorted_(n_tip) {}

  void reset(int root) {
    values_[root] = 0;
    record_topology_ = !topology_ready_;
    topology_ready_ = true;
    max_increment_ = 0;
  }

  void advance(int node, int parent, double increment) {
    if (record_topology_) {
      parent_[node] = parent;
      depth_[node] = depth_[parent] + 1;
      height_ = std::max(height_, depth_[node]);
    }
    increments_[node] = increment;
    max_increment_ = std::max(max_increment_, std::abs(increment));
    values_[node] = values_[parent] + increment;
  }

  template<class State>
  void threshold(double proportion, bool positive_branches, State* states) {
    if (!positive_branches) {
      copy_tips();
      std::sort(sorted_.begin(), sorted_.end());
      const double cutoff = quantile_type7_sorted(sorted_, proportion);
      for (int tip = 0; tip < n_tip_; ++tip)
        states[tip] = values_[first_tip_ + tip] < cutoff;
      return;
    }
    // For distinct values, this is the number below a type-7 quantile.
    // Selecting the rank directly avoids rounding the interpolated cutoff.
    const int count = static_cast<int>(std::ceil(1.0 + (n_tip_ - 1) * proportion)) - 1;
    assign_count(count, states);
  }

  template<class State>
  void assign_count(int count, State* states) {
    if (count == 0) {
      std::fill_n(states, n_tip_, 0);
      return;
    }
    copy_tips();
    std::nth_element(sorted_.begin(), sorted_.begin() + count, sorted_.end());
    const double pivot = sorted_[count];
    // The sequential sum error is at most gamma_h * h * max|increment|,
    // where gamma_h = h*u/(1-h*u). Use a wider margin for two tip sums
    // and the subtraction in the comparison.
    const double margin = 4.0 * std::numeric_limits<double>::epsilon() *
      height_ * height_ * max_increment_;
    candidates_.clear();
    int needed = count;
    for (int tip = 0; tip < n_tip_; ++tip) {
      const double gap = values_[first_tip_ + tip] - pivot;
      states[tip] = gap < -margin;
      needed -= states[tip] != 0;
      if (std::abs(gap) <= margin) candidates_.push_back(tip);
    }
    if (needed == 0) return;
    if (needed < static_cast<int>(candidates_.size())) {
      std::nth_element(candidates_.begin(), candidates_.begin() + needed, candidates_.end(),
        [&](int a, int b) { return less(a, b); });
    }
    for (int i = 0; i < needed; ++i) states[candidates_[i]] = 1;
  }

 private:
  void copy_tips() {
    std::copy_n(values_.begin() + first_tip_, n_tip_, sorted_.begin());
  }

  // Grow a non-overlapping floating-point expansion with FastTwoSum.
  // Its last component gives the sign of the sum without cancellation.
  void add(double value) {
    std::size_t kept = 0;
    for (double part : partials_) {
      if (std::abs(value) < std::abs(part)) std::swap(value, part);
      const double sum = value + part;
      const double error = part - (sum - value);
      if (error != 0) partials_[kept++] = error;
      value = sum;
    }
    partials_.resize(kept);
    if (value != 0) partials_.push_back(value);
  }

  bool less(int a, int b) {
    int left = first_tip_ + a, right = first_tip_ + b;
    partials_.clear();
    // Shared ancestral increments cancel exactly. Compare only the paths
    // that diverged below the most recent common ancestor.
    while (left != right) {
      if (depth_[left] >= depth_[right]) {
        add(increments_[left]);
        left = parent_[left];
      } else {
        add(-increments_[right]);
        right = parent_[right];
      }
    }
    return partials_.empty() ? a < b : partials_.back() < 0;
  }

  const int n_tip_, first_tip_;
  bool topology_ready_ = false, record_topology_ = true;
  int height_ = 0;
  double max_increment_ = 0;
  std::vector<double> values_, increments_;
  std::vector<int> parent_, depth_;
  std::vector<double> sorted_, partials_;
  std::vector<int> candidates_;
};

} // namespace fastphylosig
#endif
