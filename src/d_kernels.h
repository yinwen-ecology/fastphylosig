#ifndef FASTPHYLOSIG_D_KERNELS_H
#define FASTPHYLOSIG_D_KERNELS_H

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include "numeric_utils.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace fastphylosig {

inline void normalize_d_lengths(double* branch, std::size_t size) {
  if (size == 0) return;
  const double largest = *std::max_element(branch, branch + size);
  if (!(largest > 0) || !std::isfinite(largest)) return;
  const int exponent = std::ilogb(largest);
  if (exponent >= -128 && exponent <= 128) return;
  for (std::size_t i = 0; i < size; ++i)
    if (!exact_normal_branch_scale(branch[i], exponent)) return;
  for (std::size_t i = 0; i < size; ++i) branch[i] = std::scalbn(branch[i], -exponent);
}

inline double d_harmonic_variance(double a, double b) {
  const double product = a * b, sum = a + b;
  if (std::isfinite(product) && std::isfinite(sum) &&
      product >= std::numeric_limits<double>::min()) return product / sum;
  const double smaller = std::min(a, b);
  return smaller / (1.0 + smaller / std::max(a, b));
}

// Trait-independent PIC factors shared by fast_d's scalar/batch paths and
// heterogeneity. Retain each path's established floating-point convention:
// reciprocal arithmetic for public D; scaled weights/extended sum for hetero.
class DContrasts {
 public:
  enum Arithmetic { reciprocal, scaled };
  DContrasts() : nt_(0), nn_(0), arithmetic_(reciprocal) {}
  DContrasts(int nt, int nn, const std::vector<int>& post,
      const std::vector<int>& left, const std::vector<int>& right,
      const std::vector<double>& branch, Arithmetic arithmetic = reciprocal)
      : nt_(nt), nn_(nn), arithmetic_(arithmetic) {
    std::vector<double> variance = branch;
    if (!variance.empty()) normalize_d_lengths(variance.data(), variance.size());
    for (int node : post) if (node >= nt) {
      const int a = left[node], b = right[node];
      nodes_.push_back(node); left_.push_back(a); right_.push_back(b);
      if (b < 0) { w0_.push_back(0); w1_.push_back(0); denom_.push_back(1); continue; }
      const double va = variance[a], vb = variance[b];
      if (!(va > 0) || !(vb > 0) || !std::isfinite(va) || !std::isfinite(vb))
        Rcpp::stop("phylo_d requires strictly positive branch lengths.");
      if (arithmetic == scaled) {
        const double scale = std::max(va, vb), x = va/scale, y = vb/scale;
        w0_.push_back(y/(x+y)); w1_.push_back(1-w0_.back()); denom_.push_back(1);
        // The normalized weights can round to zero before multiplication by
        // scale, even when the variance inherited by the parent is positive.
        variance[node] += std::isnormal(std::min(x, y)) ?
          scale*x*y/(x+y) : d_harmonic_variance(va, vb);
      } else {
        const double wa = 1/va, wb = 1/vb, precision = wa+wb;
        if (std::isfinite(precision)) {
          w0_.push_back(wa); w1_.push_back(wb); denom_.push_back(precision);
        } else {
          // Subnormal positive branches can overflow reciprocals even though
          // the ancestral mean is a finite convex combination. Store normalized
          // weights only for this node; denominator 1 preserves sum()'s path.
          const double scale = std::max(va, vb), x = va/scale, y = vb/scale;
          w0_.push_back(y/(x+y)); w1_.push_back(x/(x+y)); denom_.push_back(1);
        }
        // Preserve ordinary-scale rounding, but avoid an overflowing product
        // (or an underflowing/subnormal one) in the harmonic variance.
        variance[node] += d_harmonic_variance(va, vb);
      }
    }
  }

  // Edge groups are already in the public D postorder. Unary nodes retain the
  // legacy copy-through behavior; the validated streaming path is binary.
  static DContrasts from_edges(const Rcpp::IntegerMatrix& edge,
      const double* lengths, int nt) {
    int nn = nt;
    for (int i = 0; i < edge.nrow(); ++i) nn = std::max(nn, std::max(edge(i,0), edge(i,1)));
    std::vector<int> post, left(nn, -1), right(nn, -1);
    std::vector<double> branch(nn, 0);
    for (int i = 0; i < edge.nrow(); ++i) {
      const int node = edge(i,0)-1, child = edge(i,1)-1;
      if (node < nt || child < 0) Rcpp::stop("invalid D edge node");
      branch[child] = lengths[i];
      if (i == 0 || edge(i,0) != edge(i-1,0)) post.push_back(node);
      if (left[node] < 0) left[node] = child;
      else if (right[node] < 0) right[node] = child;
      else Rcpp::stop("binary D kernel received a polytomy");
    }
    return DContrasts(nt, nn, post, left, right, branch);
  }

  int n_total() const { return nn_; }
  template<class Sum = double>
  double sum(const double* tips, double* state) const {
    std::copy(tips, tips+nt_, state);
    Sum total = 0;
    for (size_t k = 0; k < nodes_.size(); ++k) {
      const int node = nodes_[k], a = left_[k], b = right_[k];
      if (b < 0) { state[node] = state[a]; continue; }
      const double mean = arithmetic_ == scaled ?
        state[a]*w0_[k]+state[b]*w1_[k] :
        (state[a]*w0_[k]+state[b]*w1_[k])/denom_[k];
      state[node] = mean;
      total += std::abs(state[a]-mean)+std::abs(state[b]-mean);
    }
    return static_cast<double>(total);
  }

  std::vector<double> batch(const double* tips, int ncol, int n_threads,
                            std::vector<double>& work) const {
    std::vector<double> sums(ncol);
#ifdef _OPENMP
    const int threads = std::max(1, std::min(n_threads, ncol));
    if (threads > 1) {
      work.resize(static_cast<size_t>(nn_) * threads);
#pragma omp parallel for num_threads(threads) schedule(static)
      for (int j = 0; j < ncol; ++j)
        sums[j] = sum(tips + static_cast<size_t>(nt_) * j,
                      work.data() + static_cast<size_t>(nn_) * omp_get_thread_num());
      return sums;
    }
#else
    (void)n_threads;
#endif
    work.resize(nn_);
    for (int j = 0; j < ncol; ++j)
      sums[j] = sum(tips + static_cast<size_t>(nt_) * j, work.data());
    return sums;
  }

 private:
  int nt_, nn_;
  Arithmetic arithmetic_;
  std::vector<int> nodes_, left_, right_;
  std::vector<double> w0_, w1_, denom_;
};
} // namespace fastphylosig
#endif
