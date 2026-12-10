#ifndef FASTPHYLOSIG_HETEROGENEITY_BOOTSTRAP_H
#define FASTPHYLOSIG_HETEROGENEITY_BOOTSTRAP_H
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "numeric_utils.h"

// Shared summaries for model-reference upper-tail dispersion bootstraps.
// Any failed replicate invalidates P; successful draws are never substituted
// for the requested reference distribution.
namespace fastphylosig {
inline long double hetero_variance(const std::vector<double>& x, int exponent,
    long double origin = 0) {
  long double mean = 0, m2 = 0;
  int n = 0;
  for (double input : x) {
    if (!std::isfinite(input)) return std::numeric_limits<long double>::quiet_NaN();
    const long double value = (exponent == 0 ? input :
      std::scalbn(static_cast<long double>(input), -exponent)) - origin;
    const long double delta = value - mean;
    mean += delta / ++n; m2 += delta * (value - mean);
  }
  return m2 / (n - 1);
}
inline double hetero_sd(const std::vector<double>& x) {
  if (x.size() < 2) return NA_REAL;
  const long double variance = hetero_variance(x, 0);
  const long double deviation = std::sqrt(std::max(0.0L, variance));
  if constexpr (std::numeric_limits<long double>::max_exponent ==
                std::numeric_limits<double>::max_exponent) {
    // Center near ties before forming the mean in a double-width workspace.
    const double near_tie = std::abs(x.front()) * std::sqrt(std::numeric_limits<double>::epsilon());
    if (!std::isfinite(variance) || variance < std::numeric_limits<long double>::min() ||
        deviation <= near_tie) {
      double scale = 0;
      for (double value : x) {
        if (!std::isfinite(value)) return NA_REAL;
        scale = std::max(scale, std::abs(value));
      }
      if (scale == 0) return 0;
      const int exponent = std::ilogb(scale);
      const long double origin = std::scalbn(static_cast<long double>(x.front()), -exponent);
      return std::scalbn(std::sqrt(std::max(0.0L, hetero_variance(x, exponent, origin))), exponent);
    }
  }
  return std::isnan(variance) ? NA_REAL : deviation;
}
inline Rcpp::List hetero_bootstrap_summary(const std::vector<double>& draws,
    double observed, bool keep_null, bool include_roundoff_ties = false) {
  std::vector<double> good;
  int count = 0;
  for (double value : draws) if (std::isfinite(value)) {
    good.push_back(value);
    if (include_roundoff_ties ? inclusive_upper_tail(value, observed) : value >= observed)
      ++count;
  }
  const int nsim = draws.size(), successful = good.size();
  double p = NA_REAL, mcse = NA_REAL, mean = NA_REAL, upper = NA_REAL;
  if (nsim >= 2 && successful == nsim && std::isfinite(observed)) {
    p = (1.0 + count) / (nsim + 1.0);
    const double q = static_cast<double>(count) / nsim;
    mcse = std::sqrt(nsim * q * (1 - q)) / (nsim + 1.0);
    long double sum = 0;
    for (double value : good) sum += value;
    if (std::isfinite(sum)) {
      mean = sum / nsim;
    } else {
      const double scale = *std::max_element(good.begin(), good.end());
      sum = 0;
      for (double value : good) sum += value / scale;
      mean = (sum / nsim) * scale;
    }
    std::sort(good.begin(), good.end());
    upper = quantile_type7_sorted(good, 0.95);
  }
  return Rcpp::List::create(Rcpp::_["P_heterogeneity"] = p,
    Rcpp::_["MCSE_P_heterogeneity"] = mcse,
    Rcpp::_["null_mean"] = mean, Rcpp::_["null_upper"] = upper,
    Rcpp::_["nsim_successful"] = successful,
    Rcpp::_["exceedance_count"] = successful == nsim && nsim >= 2 ? count : NA_INTEGER,
    Rcpp::_["null"] = keep_null ? Rcpp::RObject(Rcpp::wrap(draws)) : Rcpp::RObject(R_NilValue));
}
}
#endif
