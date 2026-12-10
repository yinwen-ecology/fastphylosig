#ifndef FASTPHYLOSIG_GLS_MEAN_H
#define FASTPHYLOSIG_GLS_MEAN_H

#include "gaussian_contrasts.h"

namespace fastphylosig {

inline bool gls_mean_needs_recovery(double mean, double magnitude) {
  return magnitude > 0 && std::isfinite(mean) &&
    std::abs(mean) <= std::scalbn(magnitude, -26);
}

// Keep the low part of a signed sum even when larger, opposing contributions
// cancel. Align mantissas only when the smaller term can affect the larger.
class ScaledExpansion {
 public:
  void add(ScaledMagnitude value) {
    if (value.fraction == 0) return;
    std::size_t kept = 0;
    for (ScaledMagnitude part : parts_) {
      if (value.fraction == 0 || value.exponent < part.exponent ||
          (value.exponent == part.exponent &&
           std::abs(value.fraction) < std::abs(part.fraction))) std::swap(value, part);
      if (part.fraction == 0) continue;
      const int gap = part.exponent - value.exponent;
      if (gap < -std::numeric_limits<long double>::digits - 1) {
        parts_[kept++] = part;
        continue;
      }
      const long double aligned = std::scalbn(part.fraction, gap);
      const long double sum = value.fraction + aligned;
      const long double low = aligned - (sum - value.fraction);
      if (low != 0) parts_[kept++] = ScaledMagnitude::from(low, value.exponent);
      value = ScaledMagnitude::from(sum, value.exponent);
    }
    parts_.resize(kept);
    if (value.fraction != 0) parts_.push_back(value);
  }

  void add_product(ScaledMagnitude a, ScaledMagnitude b) {
    if (a.fraction == 0 || b.fraction == 0) return;
    const long double product = a.fraction * b.fraction;
    const int exponent = a.exponent + b.exponent;
    add(ScaledMagnitude::from(std::fma(a.fraction, b.fraction, -product), exponent));
    add(ScaledMagnitude::from(product, exponent));
  }

  ScaledMagnitude sum() const {
    ScaledMagnitude total;
    for (ScaledMagnitude part : parts_) total = total + part;
    return total;
  }

 private:
  std::vector<ScaledMagnitude> parts_;
};

// Recover a reported intercept directly from the tip precision weights.
// Use the same harmonic variance recursion as independent contrasts. The
// coefficient for each child is computed from its variance, so equal
// variances yield equal weights even at nodes with several children.
template<class Tree, class Branch, class Value>
double recover_gls_mean(const Tree& tree, const Branch& branch, const Value& tip,
                        double original) {
  std::vector<ScaledMagnitude> incoming(tree.n_total), conditional(tree.n_total);
  std::vector<ScaledMagnitude> siblings;
  for (int node : tree.postorder) {
    if (node >= tree.n_tip) {
      const int begin = tree.child_ptr[node], end = tree.child_ptr[node + 1];
      const bool multifurcating = end - begin > 2;
      if (multifurcating) {
        // Give the same variance to equivalent clades with reordered edges.
        siblings.clear();
        for (int k = begin; k < end; ++k) siblings.push_back(incoming[tree.children[k]]);
        if (!std::is_sorted(siblings.begin(), siblings.end()))
          std::sort(siblings.begin(), siblings.end());
      }
      const auto variance = [&](int k) {
        return multifurcating ? siblings[k - begin] : incoming[tree.children[k]];
      };
      auto merged = variance(begin);
      for (int k = begin + 1; k < end; ++k) {
        const auto next = variance(k), sum = merged + next;
        if (!(sum.fraction > 0)) return original;
        merged = harmonic_variance(merged, next, sum);
      }
      conditional[node] = merged;
    }
    incoming[node] = conditional[node];
    if (node != tree.root) {
      const auto edge = ScaledMagnitude::from(branch(node));
      if (!std::isfinite(edge.fraction) || edge.fraction < 0) return original;
      incoming[node] = incoming[node] + edge;
    }
  }
  ScaledExpansion weighted;
  ScaledSum weight_sum;
  const auto one = ScaledMagnitude::from(1);
  incoming[tree.root] = one;
  for (int node : tree.preorder) {
    if (node < tree.n_tip) continue;
    const auto mass = incoming[node], precision_scale = mass * conditional[node];
    for (int k = tree.child_ptr[node]; k < tree.child_ptr[node + 1]; ++k) {
      const int child = tree.children[k];
      const auto variance = incoming[child];
      const bool pinned = variance.fraction == 0;
      const auto weight = pinned ? mass : precision_scale / variance;
      if (child < tree.n_tip) {
        const auto x = ScaledMagnitude::from(tip(child));
        // Divide by the terminal variance before multiplying by the shared
        // parent factor. Exact opposing tip precisions then still cancel
        // even when their terminal variances differ.
        if (pinned) weighted.add_product(mass, x);
        else weighted.add_product(precision_scale, x / variance);
        weight_sum.add(weight);
      } else {
        incoming[child] = weight;
      }
    }
  }
  const double result = static_cast<double>((weighted.sum() / weight_sum.magnitude()).value());
  return std::isfinite(result) ? result : original;
}

} // namespace fastphylosig
#endif
