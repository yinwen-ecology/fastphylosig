#ifndef FASTPHYLOSIG_GAUSSIAN_CONTRASTS_H
#define FASTPHYLOSIG_GAUSSIAN_CONTRASTS_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace fastphylosig {

struct ContrastMean {
  long double reference, shift;
};

// Binary scale for nonnegative variances and energies. The mantissa keeps
// its precision when the value is outside the working exponent range.
struct ScaledMagnitude {
  long double fraction = 0;
  int exponent = 0;

  static ScaledMagnitude from(long double value, int exponent = 0) {
    if (value == 0) return {};
    if (!std::isfinite(value)) return {value, 0};
    int shift;
    const long double fraction = std::frexp(value, &shift);
    return {fraction, exponent + shift};
  }

  static ScaledMagnitude from(ScaledMagnitude value) { return value; }

  long double value(int shift = 0) const {
    return std::scalbn(fraction, exponent + shift);
  }

  long double log_value() const {
    return std::log(fraction) + exponent * std::log(2.0L);
  }

  long double sqrt_value() const {
    const int odd = exponent % 2;
    return std::scalbn(std::sqrt(std::scalbn(fraction, odd)), (exponent - odd) / 2);
  }

  bool operator<(const ScaledMagnitude& other) const {
    if (fraction == 0 || other.fraction == 0) return fraction < other.fraction;
    return exponent == other.exponent ? fraction < other.fraction : exponent < other.exponent;
  }

  ScaledMagnitude operator+(const ScaledMagnitude& other) const {
    if (fraction == 0) return other;
    if (other.fraction == 0) return *this;
    const int unit = std::max(exponent, other.exponent);
    return from(value(-unit) + other.value(-unit), unit);
  }

  ScaledMagnitude operator*(const ScaledMagnitude& other) const {
    return from(fraction * other.fraction, exponent + other.exponent);
  }

  ScaledMagnitude operator/(const ScaledMagnitude& other) const {
    return from(fraction / other.fraction, exponent - other.exponent);
  }
};

template<class Variance>
Variance harmonic_variance(Variance a, Variance b, Variance sum) {
  return std::min(a, b) * (std::max(a, b) / sum);
}

// Sum relative to the largest binary unit seen so far. The compensation
// reduces rounding differences when equivalent contrasts are reordered.
class ScaledSum {
 public:
  void add(ScaledMagnitude term) {
    if (term.fraction == 0) return;
    if (total_ == 0 || term.exponent > exponent_) {
      total_ = std::scalbn(total_, exponent_ - term.exponent);
      correction_ = std::scalbn(correction_, exponent_ - term.exponent);
      exponent_ = term.exponent;
    }
    const long double adjusted = term.value(-exponent_) - correction_;
    const long double next = total_ + adjusted;
    correction_ = (next - total_) - adjusted;
    total_ = next;
  }

  ScaledMagnitude magnitude() const { return ScaledMagnitude::from(total_, exponent_); }

 private:
  long double total_ = 0, correction_ = 0;
  int exponent_ = 0;
};

// Independent Gaussian contrasts. Each merge separates the difference of
// two estimates from their common mean. One zero-variance estimate pins
// the mean; two imply a singular covariance. This avoids subtracting two
// large precision energies when a terminal variance approaches zero.
class GaussianContrasts {
 public:
  template<class Tree, class Branches>
  bool prepare(const Tree& tree, const Branches& branch, int crown = -1) {
    wide_variances_ = false;
    weight_.resize(tree.children.size());
    pivot_.resize(tree.children.size());
    variance_.resize(tree.children.size());
    std::vector<long double> message(tree.n_total);
    logdet = 0;
    for (int node : tree.postorder) {
      long double merged = 0;
      if (node >= tree.n_tip) {
        const int begin = tree.child_ptr[node], end = tree.child_ptr[node + 1];
        merged = message[tree.children[begin]];
        for (int k = begin + 1; k < end; ++k) {
          const long double next = message[tree.children[k]];
          const long double sum = merged + next;
          if (!(sum > 0) || !std::isfinite(sum)) return false;
          variance_[k] = sum;
          pivot_[k] = next < merged;
          weight_[k] = std::min(merged, next) / sum;
          merged = harmonic_variance(merged, next, sum);
          logdet += std::log(sum);
        }
      }
      if (node == crown) crown_variance = merged;
      message[node] = merged + (node == tree.root ? 0 : branch[node]);
    }
    root_variance = message[tree.root];
    if (!(root_variance > 0) || !std::isfinite(root_variance)) return false;
    logdet += std::log(root_variance);
    return true;
  }

  template<bool LogDet = false, class Tree, class Branches>
  bool prepare_wide(const Tree& tree, const Branches& branch, int crown = -1) {
    wide_variances_ = true;
    weight_.resize(tree.children.size());
    pivot_.resize(tree.children.size());
    scaled_variance_.resize(tree.children.size());
    std::vector<ScaledMagnitude> message(tree.n_total);
    if constexpr (LogDet) logdet = 0;
    for (int node : tree.postorder) {
      ScaledMagnitude merged;
      if (node >= tree.n_tip) {
        const int begin = tree.child_ptr[node], end = tree.child_ptr[node + 1];
        merged = message[tree.children[begin]];
        for (int k = begin + 1; k < end; ++k) {
          const ScaledMagnitude next = message[tree.children[k]], sum = merged + next;
          if (!(sum.fraction > 0) || !std::isfinite(sum.fraction)) return false;
          scaled_variance_[k] = sum;
          pivot_[k] = next < merged;
          weight_[k] = (std::min(merged, next) / sum).value();
          merged = harmonic_variance(merged, next, sum);
          if constexpr (LogDet) logdet += sum.log_value();
        }
      }
      if (node == crown) wide_crown_variance = merged;
      message[node] = node == tree.root ? merged : merged + ScaledMagnitude::from(branch[node]);
    }
    wide_root_variance = message[tree.root];
    if (!(wide_root_variance.fraction > 0) || !std::isfinite(wide_root_variance.fraction))
      return false;
    if constexpr (LogDet) logdet += wide_root_variance.log_value();
    return true;
  }

  template<bool Log = false, class Tree, class Value>
  long double evaluate(const Tree& tree, const Value& tip,
                       std::vector<ContrastMean>& means) const {
    const long double log_zero = -std::numeric_limits<long double>::infinity();
    long double quadratic = Log ? log_zero : 0;
    const bool valid = visit(tree, tip, means, [&](int k, long double diff) {
      if constexpr (Log) {
        // Revisit the same positive terms when their sum cannot be
        // represented in the working units.
        if (!std::isfinite(diff)) return false;
        if (diff != 0) {
          const long double term = 2 * std::log(std::abs(diff)) - std::log(variance_[k]);
          const long double hi = std::max(quadratic, term), lo = std::min(quadratic, term);
          quadratic = hi + std::log1p(std::exp(lo - hi));
        }
      } else {
        quadratic += diff * (diff / variance_[k]);
      }
      return true;
    });
    return valid ? quadratic : std::numeric_limits<long double>::quiet_NaN();
  }

  template<class Tree, class Value>
  ScaledMagnitude evaluate_wide(const Tree& tree, const Value& tip,
                               std::vector<ContrastMean>& means) const {
    ScaledSum sum;
    const bool valid = visit(tree, tip, means, [&](int k, long double diff) {
      if (!std::isfinite(diff)) return false;
      const auto magnitude = ScaledMagnitude::from(std::abs(diff));
      sum.add((magnitude * magnitude) / scaled_variance_[k]);
      return true;
    });
    return valid ? sum.magnitude() : ScaledMagnitude::from(std::numeric_limits<long double>::quiet_NaN());
  }

  long double root_variance = 0, crown_variance = 0, logdet = 0;
  ScaledMagnitude wide_root_variance, wide_crown_variance;
  bool uses_wide_variances() const { return wide_variances_; }

 private:
  template<class Tree, class Value, class Score>
  bool visit(const Tree& tree, const Value& tip, std::vector<ContrastMean>& means,
             const Score& score) const {
    means.resize(tree.n_total);
    for (int node : tree.postorder) {
      if (node < tree.n_tip) {
        means[node] = tip(node);
        continue;
      }
      const int begin = tree.child_ptr[node], end = tree.child_ptr[node + 1];
      ContrastMean mean = means[tree.children[begin]];
      for (int k = begin + 1; k < end; ++k) {
        const ContrastMean next = means[tree.children[k]];
        // Keep a local observation as the origin. A translation by a distant
        // tip can round away an observed small contrast before it is scored.
        const long double diff = (next.reference - mean.reference) + (next.shift - mean.shift);
        if (!score(k, diff)) return false;
        if (pivot_[k]) mean = {next.reference, next.shift - weight_[k] * diff};
        else mean.shift += weight_[k] * diff;
      }
      means[node] = mean;
    }
    return true;
  }

  std::vector<long double> weight_, variance_;
  std::vector<ScaledMagnitude> scaled_variance_;
  std::vector<bool> pivot_;
  bool wide_variances_ = false;
};

template<class Tree>
std::size_t k_crown_index(const Tree& tree) {
  std::size_t index = 0;
  while (tree.child_ptr[tree.preorder[index] + 1] -
         tree.child_ptr[tree.preorder[index]] == 1) ++index;
  return index;
}

template<class Tree>
bool k_needs_stable_contrasts(const Tree& tree, std::size_t crown_index) {
  if (crown_index != 0) return true;
  for (int tip = 0; tip < tree.n_tip; ++tip) {
    if (tree.branch[tip] < 1e-6 * tree.root_distance[tree.parent[tip]]) return true;
  }
  return false;
}

template<class T>
bool needs_wide_variance(T length) {
  // Leave room for reciprocals, squared traits, and sums on platforms
  // where long double has the same exponent range as double.
  return length > 1e210 || (length > 0 && length < 1e-210);
}

template<class Tree>
double k_contrast_normalization(const Tree& tree, const GaussianContrasts& contrasts,
                                std::size_t crown_index) {
  long double sum = 0;
  if (crown_index == 0) {
    for (int i = 0; i < tree.n_tip; ++i)
      sum += static_cast<long double>(tree.root_distance[i]) - contrasts.root_variance;
  } else {
    // A shared stem adds the same variance to every covariance entry.
    // K's normalization cancels it analytically, before accumulating depths.
    std::vector<long double> depth(tree.n_total, 0);
    for (std::size_t i = crown_index + 1; i < tree.preorder.size(); ++i) {
      const int node = tree.preorder[i];
      depth[node] = depth[tree.parent[node]] + tree.branch[node];
    }
    for (int i = 0; i < tree.n_tip; ++i)
      sum += depth[i] - contrasts.crown_variance;
  }
  return static_cast<double>(sum / (tree.n_tip - 1));
}

template<class Tree>
ScaledMagnitude k_wide_contrast_normalization(const Tree& tree, const GaussianContrasts& contrasts,
                                              std::size_t crown_index) {
  // Scale the trace within the crown before summing. A shared root stem
  // cancels from this expression even when it dwarfs the whole crown.
  long double unit = 0;
  for (std::size_t i = crown_index + 1; i < tree.preorder.size(); ++i)
    unit = std::max(unit, static_cast<long double>(tree.branch[tree.preorder[i]]));
  const auto scale = ScaledMagnitude::from(unit);
  const long double effective_variance = (contrasts.wide_crown_variance / scale).value();
  std::vector<long double> depth(tree.n_total, 0);
  for (std::size_t i = crown_index + 1; i < tree.preorder.size(); ++i) {
    const int node = tree.preorder[i];
    depth[node] = depth[tree.parent[node]] + tree.branch[node] / unit;
  }
  long double sum = 0;
  for (int i = 0; i < tree.n_tip; ++i) sum += depth[i] - effective_variance;
  return scale * ScaledMagnitude::from(sum / (tree.n_tip - 1));
}

template<class Tree, class Value>
double k_from_contrasts(const Tree& tree, const GaussianContrasts& contrasts,
    const Value& tip, const double normalization, const ScaledMagnitude& wide_normalization,
    std::vector<ContrastMean>& means,
    long double& mean, long double& numerator, long double& denominator) {
  if (contrasts.uses_wide_variances()) {
    // Keep the diagnostic energies on the log scale until their original
    // trait and branch units are restored by the caller.
    const auto quadratic = contrasts.evaluate_wide(tree,
      [&](int i) { return ContrastMean{tip(i), 0}; }, means);
    if (!std::isfinite(quadratic.fraction)) {
      mean = numerator = denominator = std::numeric_limits<long double>::quiet_NaN();
      return std::numeric_limits<double>::quiet_NaN();
    }
    const ContrastMean root = means[tree.root];
    mean = root.reference + root.shift;
    ScaledSum sum;
    for (int i = 0; i < tree.n_tip; ++i) {
      const long double residual = (tip(i) - root.reference) - root.shift;
      const auto magnitude = ScaledMagnitude::from(std::abs(residual));
      sum.add(magnitude * magnitude);
    }
    const auto ordinary_energy = sum.magnitude();
    numerator = ordinary_energy.log_value();
    denominator = quadratic.log_value();
    return quadratic.fraction > 0 ?
      static_cast<double>((ordinary_energy / (quadratic * wide_normalization)).value()) :
      std::numeric_limits<double>::quiet_NaN();
  }
  denominator = contrasts.evaluate(tree, [&](int i) { return ContrastMean{tip(i), 0}; }, means);
  const ContrastMean root = means[tree.root];
  mean = root.reference + root.shift;
  numerator = 0;
  for (int i = 0; i < tree.n_tip; ++i) {
    const long double residual = (tip(i) - root.reference) - root.shift;
    numerator += residual * residual;
  }
  return denominator > 0 && std::isfinite(denominator) ?
    static_cast<double>((numerator / denominator) / normalization) :
    std::numeric_limits<double>::quiet_NaN();
}

} // namespace fastphylosig
#endif
