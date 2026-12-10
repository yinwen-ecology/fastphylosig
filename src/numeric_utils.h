#ifndef FASTPHYLOSIG_NUMERIC_UTILS_H
#define FASTPHYLOSIG_NUMERIC_UTILS_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace fastphylosig {

// A common power-of-two change of units must retain each branch exactly and
// leave normal precision for computations on the scaled tree.
inline bool exact_normal_branch_scale(const double length, const int exponent) {
  if (length == 0) return true;
  const double scaled = std::scalbn(length, -exponent);
  return std::isnormal(scaled) && std::scalbn(scaled, exponent) == length;
}

// Inclusive permutation tails are defined on mathematical statistic values.
// Equivalent permutations can differ by a few ulps when evaluated in another
// order or backend; only that machine-precision neighbourhood is a tie.
inline bool inclusive_upper_tail(const double value, const double observed) {
  if (value >= observed) return true;
  if (!std::isfinite(value) || !std::isfinite(observed)) return false;
  const double scale = std::max(std::fabs(value), std::fabs(observed));
  const double tie = 8.0 * std::max(std::numeric_limits<double>::epsilon() * scale,
                                    std::numeric_limits<double>::denorm_min());
  return observed - value <= tie;
}

inline double quantile_type7_sorted(const std::vector<double>& values,
                                    const double probability) {
  const int n = static_cast<int>(values.size());
  if (n < 1) return std::numeric_limits<double>::quiet_NaN();

  const double h = 1.0 + static_cast<double>(n - 1) * probability;
  const int lo = static_cast<int>(std::floor(h));
  const double gamma = h - static_cast<double>(lo);
  // lo == 1 still interpolates between the first two order statistics.
  if (h <= 1.0) return values.front();
  if (lo >= n) return values.back();
  return (1.0 - gamma) * values[static_cast<std::size_t>(lo - 1)] +
    gamma * values[static_cast<std::size_t>(lo)];
}

} // namespace fastphylosig

#endif
