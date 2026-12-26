// Binary D crowns and a homogeneous two-state ER reference conditioned on
// each crown's observed state count. Polynomial pruning fits this conditional
// likelihood; a downward pass samples exact counts without rejection. Tree
// factors, count probabilities and D normalization are reused across draws.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>
#include "bounded_optimize.h"
#include "heterogeneity_bootstrap.h"
#include "d_kernels.h"
#include "d_brownian.h"
#include "numeric_utils.h"

namespace {
template<bool Log>
struct DProbability {
  static long double zero() { return Log ? R_NegInf : 0; }
  static long double one() { return Log ? 0 : 1; }
  static long double add(long double a, long double b) {
    if constexpr (!Log) return a + b;
    if (a < b) std::swap(a, b);
    return b == R_NegInf ? a : a + std::log1p(std::exp(b - a));
  }
  static long double multiply(long double a, long double b) {
    if constexpr (Log) return a + b;
    return a * b;
  }
  static long double mix(long double stay, long double flip, long double a, long double b) {
    return add(multiply(stay, a), multiply(flip, b));
  }
  static long double draw(long double mass) {
    const long double u = R::runif(0, 1);
    if constexpr (Log) return std::log(u) + mass;
    return u * mass;
  }
};

struct DTree {
  int nt, nn, root;
  std::vector<int> parent, pre, post, left, right, count;
  std::vector<double> branch, branch_sd;
  mutable std::vector<int> simulated_state, simulated_count;
  mutable std::vector<double> simulated_tips;
  fastphylosig::DContrasts contrasts;
  mutable std::vector<double> contrast_work;
  double total = 0, longest = 0;
  explicit DTree(const Rcpp::List& core) {
    nt = Rcpp::as<int>(core["n_tip"]); nn = Rcpp::as<int>(core["n_total"]);
    const int root_id = Rcpp::as<int>(core["root"]);
    if (nt < 3 || nn != 2LL * nt - 1 || root_id <= nt || root_id > nn)
      Rcpp::stop("invalid binary crown core");
    root = root_id - 1;
    parent = Rcpp::as<std::vector<int> >(core["parent"]);
    pre = Rcpp::as<std::vector<int> >(core["preorder"]);
    post = Rcpp::as<std::vector<int> >(core["postorder"]);
    branch = Rcpp::as<std::vector<double> >(core["branch_length_by_node"]);
    const std::vector<int> ptr = Rcpp::as<std::vector<int> >(core["child_ptr"]);
    const std::vector<int> child = Rcpp::as<std::vector<int> >(core["children"]);
    if (parent.size() != static_cast<size_t>(nn) || pre.size() != parent.size() ||
        post.size() != parent.size() || branch.size() != parent.size() ||
        ptr.size() != parent.size()+1 || child.size()+1 != parent.size() ||
        ptr.front() != 1 || ptr.back() != nn) Rcpp::stop("invalid binary crown core");
    left.assign(nn, -1); right.assign(nn, -1); count.assign(nn, 0);
    for (int node = 0; node < nn; ++node) {
      if (parent[node] < 0 || pre[node] < 1 || post[node] < 1)
        Rcpp::stop("invalid binary crown traversal");
      --parent[node]; --pre[node]; --post[node];
      if (node != root && (parent[node] < nt || parent[node] >= nn ||
          !std::isfinite(branch[node]) || branch[node] <= 0))
        Rcpp::stop("D crowns require strictly positive branch lengths");
      if (node != root) {
        total += branch[node];
        longest = std::max(longest, branch[node]);
      }
      if (ptr[node] < 1 || ptr[node+1] < ptr[node] || ptr[node+1] > nn ||
          ptr[node+1]-ptr[node] != (node < nt ? 0 : 2)) Rcpp::stop("D crowns must be bifurcating");
      if (node >= nt) {
        const int a = child[ptr[node] - 1], b = child[ptr[node]];
        if (a < 1 || b < 1 || a > nn || b > nn || a == b)
          Rcpp::stop("invalid binary crown children");
        left[node] = a - 1; right[node] = b - 1;
      }
    }
    std::vector<bool> seen(nn, false);
    for (int node : pre) {
      if (node < 0 || node >= nn || seen[node] ||
          (node != root && !seen[parent[node]])) Rcpp::stop("invalid binary crown preorder");
      seen[node] = true;
    }
    std::fill(seen.begin(), seen.end(), false);
    for (int node : post) {
      if (node < 0 || node >= nn || seen[node]) Rcpp::stop("invalid binary crown postorder");
      if (node < nt) count[node] = 1;
      else {
        const int a = left[node], b = right[node];
        if (!seen[a] || !seen[b] || parent[a] != node || parent[b] != node)
          Rcpp::stop("invalid binary crown topology");
        count[node] = count[a] + count[b];
      }
      seen[node] = true;
    }
    if (count[root] != nt) Rcpp::stop("invalid binary crown topology");
    contrasts = fastphylosig::DContrasts(nt, nn, post, left, right, branch,
      fastphylosig::DContrasts::scaled);
    contrast_work.resize(nn); branch_sd.resize(nn);
    for (int node : pre) if (node != root) branch_sd[node] = std::sqrt(branch[node]);
  }
  double contrast(const std::vector<double>& tips) const {
    return contrasts.sum<long double>(tips.data(), contrast_work.data());
  }
  struct CountWeights {
    std::vector<std::vector<long double> > p0, p1;
    std::vector<double> change, likelihood0, likelihood1;
    std::vector<long double> mixed0, mixed1, log_flip, log_stay, log_like0, log_like1;
    bool logarithmic = false;
  };
  mutable CountWeights fit_work;

  template<bool Log>
  static long double transition(const CountWeights& w, int node, bool flip) {
    if constexpr (Log) return flip ? w.log_flip[node] : w.log_stay[node];
    const long double change = w.change[node];
    return flip ? change : 1 - change;
  }

  template<bool Log>
  void count_polynomials(int m, CountWeights& w) const {
    using P = DProbability<Log>;
    const int outside_budget = nt - m;
    for (int node : post) {
      w.p0[node].assign(std::min(count[node], m)+1, P::zero());
      w.p1[node].assign(w.p0[node].size(), P::zero());
      if (node < nt) { w.p0[node][0] = P::one(); w.p1[node][1] = P::one(); continue; }
      const int a = left[node], b = right[node];
      const long double ca = transition<Log>(w, a, true), cb = transition<Log>(w, b, true);
      const long double sa = transition<Log>(w, a, false), sb = transition<Log>(w, b, false);
      // A subtree with s tips needs at least m - (nt - s) successes.
      // Smaller counts cannot contribute to a feasible parent coefficient:
      // even every tip in the sibling would leave that parent below its bound.
      const size_t lo_a = std::max(0, count[a] - outside_budget);
      const size_t lo_b = std::max(0, count[b] - outside_budget);
      const size_t lo_node = std::max(0, count[node] - outside_budget);
      // Reuse child transition mixtures without changing convolution order.
      w.mixed0.resize(w.p0[b].size()); w.mixed1.resize(w.p0[b].size());
      for (size_t j = lo_b; j < w.p0[b].size(); ++j) {
        w.mixed0[j] = P::mix(sb, cb, w.p0[b][j], w.p1[b][j]);
        w.mixed1[j] = P::mix(cb, sb, w.p0[b][j], w.p1[b][j]);
      }
      // At the root the lower and upper limits both equal the observed
      // count. Preserve the addition order for every retained coefficient.
      const size_t target = w.p0[node].size() - 1;
      for (size_t i = lo_a; i < w.p0[a].size(); ++i) {
        const size_t begin = std::max(lo_b, lo_node > i ? lo_node - i : size_t{0});
        const size_t end = std::min(w.p0[b].size(), target - i + 1);
        if (begin >= end) continue;
        const long double left0 = P::mix(sa, ca, w.p0[a][i], w.p1[a][i]);
        const long double left1 = P::mix(ca, sa, w.p0[a][i], w.p1[a][i]);
        for (size_t j = begin; j < end; ++j) {
          w.p0[node][i+j] = P::add(w.p0[node][i+j], P::multiply(left0, w.mixed0[j]));
          w.p1[node][i+j] = P::add(w.p1[node][i+j], P::multiply(left1, w.mixed1[j]));
        }
      }
    }
  }

  void count_weights(double q, int m, CountWeights& w) const {
    w.p0.resize(nn); w.p1.resize(nn); w.change.resize(nn);
    w.logarithmic = false;
    for (int node : pre) if (node != root) {
      w.change[node] = -.5*std::expm1(-2*(q*branch[node]));
      if (w.change[node] < std::numeric_limits<double>::min()) w.logarithmic = true;
    }
    if (!w.logarithmic) {
      count_polynomials<false>(m, w);
      const long double mass = .5L*(w.p0[root][m]+w.p1[root][m]);
      if (mass > 0 && mass >= fastphylosig::long_double_workspace_min()) return;
      w.logarithmic = true;
    }

    w.log_flip.resize(nn); w.log_stay.resize(nn);
    const long double log_rate = std::log(static_cast<long double>(q));
    for (int node : pre) if (node != root) {
      const long double change = w.change[node];
      // For subnormal q*t the O((q*t)^2) correction cannot affect log P.
      // Form its logarithm before rounding the product into a double.
      w.log_flip[node] = change < std::numeric_limits<double>::min() ?
        log_rate + std::log(static_cast<long double>(branch[node])) : std::log(change);
      w.log_stay[node] = std::log1p(-change);
    }
    count_polynomials<true>(m, w);
  }
  double log_likelihood(const std::vector<double>& tips, CountWeights& w) const {
    w.likelihood0.resize(nn); w.likelihood1.resize(nn);
    std::vector<double>& p0 = w.likelihood0;
    std::vector<double>& p1 = w.likelihood1;
    for (int tip = 0; tip < nt; ++tip) { p0[tip] = tips[tip] == 0; p1[tip] = tips[tip] == 1; }
    long double log_scale = 0;
    for (int node : post) if (node >= nt) {
      double a0 = 1, a1 = 1;
      for (int child : {left[node], right[node]}) {
        const double change = w.change[child];
        a0 *= (1-change)*p0[child] + change*p1[child];
        a1 *= change*p0[child] + (1-change)*p1[child];
      }
      const double scale = std::max(a0, a1);
      if (scale <= 0) return R_NegInf;
      p0[node] = a0/scale; p1[node] = a1/scale; log_scale += std::log(scale);
    }
    return log_scale + std::log(0.5*(p0[root]+p1[root]));
  }
  long double log_pattern_likelihood(const std::vector<double>& tips, CountWeights& w) const {
    using P = DProbability<true>;
    w.log_like0.resize(nn); w.log_like1.resize(nn);
    auto& p0 = w.log_like0;
    auto& p1 = w.log_like1;
    for (int tip = 0; tip < nt; ++tip) {
      p0[tip] = tips[tip] == 0 ? P::one() : P::zero();
      p1[tip] = tips[tip] == 1 ? P::one() : P::zero();
    }
    for (int node : post) if (node >= nt) {
      const int a = left[node], b = right[node];
      const long double sa = w.log_stay[a], sb = w.log_stay[b];
      const long double ca = w.log_flip[a], cb = w.log_flip[b];
      p0[node] = P::mix(sa, ca, p0[a], p1[a]) + P::mix(sb, cb, p0[b], p1[b]);
      p1[node] = P::mix(ca, sa, p0[a], p1[a]) + P::mix(cb, sb, p0[b], p1[b]);
    }
    return P::add(p0[root], p1[root]);
  }
  double conditional_log_likelihood(const std::vector<double>& tips, int m, double q) const {
    count_weights(q, m, fit_work);
    if (fit_work.logarithmic) {
      const long double log_mass = DProbability<true>::add(fit_work.p0[root][m], fit_work.p1[root][m]);
      // The common factor 1/2 for the stationary root cancels here.
      return std::isfinite(log_mass) ? log_pattern_likelihood(tips, fit_work) - log_mass : R_NegInf;
    }
    const long double mass = .5L*(fit_work.p0[root][m]+fit_work.p1[root][m]);
    return mass > 0 ? log_likelihood(tips, fit_work)-std::log(mass) : R_NegInf;
  }
  const std::vector<double>& simulate_count(int m, const CountWeights& w) const {
    if (w.logarithmic) return simulate_count_impl<true>(m, w);
    return simulate_count_impl<false>(m, w);
  }

  template<bool Log>
  const std::vector<double>& simulate_count_impl(int m, const CountWeights& w) const {
    using P = DProbability<Log>;
    simulated_state.resize(nn); simulated_count.resize(nn); simulated_tips.resize(nt);
    std::vector<int>& state = simulated_state;
    std::vector<int>& counts = simulated_count;
    counts[root] = m;
    const long double root_mass = P::add(w.p0[root][m], w.p1[root][m]);
    if (!(root_mass > P::zero())) Rcpp::stop("binary count reference has zero probability");
    state[root] = P::draw(root_mass) >= w.p0[root][m];
    for (int node : pre) if (node >= nt) {
      const int a = left[node], b = right[node], total_count = counts[node];
      const bool parent_zero = state[node] == 0;
      const long double a0 = transition<Log>(w, a, !parent_zero), a1 = transition<Log>(w, a, parent_zero);
      const long double b0 = transition<Log>(w, b, !parent_zero), b1 = transition<Log>(w, b, parent_zero);
      const auto split_weight = [&](int k) {
        const int j = total_count - k;
        return P::multiply(P::mix(a0, a1, w.p0[a][k], w.p1[a][k]),
                           P::mix(b0, b1, w.p0[b][j], w.p1[b][j]));
      };
      const int lo = std::max(0, total_count-static_cast<int>(w.p0[b].size())+1);
      const int hi = std::min(total_count, static_cast<int>(w.p0[a].size())-1);
      long double mass = P::zero();
      for (int k = lo; k <= hi; ++k) mass = P::add(mass, split_weight(k));
      if (!(mass > P::zero())) Rcpp::stop("binary count reference split has zero probability");
      const long double u = P::draw(mass);
      long double cumulative = P::zero(); int split = hi;
      for (int k = lo; k <= hi; ++k) {
        cumulative = P::add(cumulative, split_weight(k));
        if (u < cumulative) { split = k; break; }
      }
      counts[a] = split; counts[b] = total_count-split;
      for (int child : {a, b}) {
        const int k = counts[child];
        const long double p0 = P::multiply(child == a ? a0 : b0, w.p0[child][k]);
        const long double p1 = P::multiply(child == a ? a1 : b1, w.p1[child][k]);
        const long double state_mass = P::add(p0, p1);
        if (!(state_mass > P::zero())) Rcpp::stop("binary count reference state has zero probability");
        state[child] = P::draw(state_mass) >= p0;
      }
    }
    std::copy(state.begin(), state.begin()+nt, simulated_tips.begin());
    if (std::accumulate(simulated_tips.begin(), simulated_tips.end(), 0) != m) Rcpp::stop("binary reference did not preserve state count");
    return simulated_tips;
  }
};

struct DRateScale {
  double mean_length;
  int exponent;
};

DRateScale prepare_d_rate_scale(std::vector<DTree>& trees, const std::vector<int>& selected) {
  double largest = 0, total = 0;
  std::size_t edges = 0;
  for (int i : selected) {
    largest = std::max(largest, trees[i].longest);
    total += trees[i].total;
    edges += trees[i].branch.size() - 1;
  }
  const int exponent = std::ilogb(largest);
  if (exponent >= -128 && exponent <= 128) return {total / edges, 0};

  // Use one shared branch unit for the common Q. The contrast and Brownian
  // kernels have already prepared their own weights from the original trees.
  bool exact = true;
  for (int i : selected) for (int node : trees[i].pre) if (node != trees[i].root) {
    const double value = trees[i].branch[node];
    if (std::scalbn(std::scalbn(value, -exponent), exponent) != value) exact = false;
  }
  if (exact) {
    total = 0;
    for (int i : selected) {
      auto& tree = trees[i];
      double crown_total = 0;
      for (int node = 0; node < tree.nn; ++node) if (node != tree.root) {
        tree.branch[node] = std::scalbn(tree.branch[node], -exponent);
        crown_total += tree.branch[node];
      }
      total += crown_total;
    }
    return {total / edges, exponent};
  }

  // An exceptionally wide span may need the original doubles to preserve
  // every positive edge. Compute the mean without an overflowing sum.
  if (std::isfinite(total)) return {total / edges, 0};
  double relative_total = 0;
  for (int i : selected) for (int node : trees[i].pre) if (node != trees[i].root)
    relative_total += trees[i].branch[node] / largest;
  return {largest * (relative_total / edges), 0};
}

// Golden-section refinement of all coarse-grid local maxima (endpoints
// included). A dimensionless lower bound 1e-8 avoids the undefined q=0
// conditional event. Infinite q is the exact independent-state endpoint.
double fit_rate(const std::vector<DTree>& trees,
    const std::vector<std::vector<double> >& data, const std::vector<int>& state_counts,
    const std::vector<int>& selected, double scale) {
  const auto likelihood = [&](double q) {
    long double ll = 0;
    for (int i : selected) ll += trees[i].conditional_log_likelihood(data[i], state_counts[i], q);
    return static_cast<double>(ll);
  };
  const auto rate_at = [scale](double r) {
    return r == 1 ? R_PosInf : std::max(1e-8, r/(1-r))/scale;
  };
  const auto objective = [&](double r) { return likelihood(rate_at(r)); };
  std::vector<double> grid(65);
  double best = R_NegInf, best_r = NA_REAL;
  for (int k = 0; k <= 64; ++k) {
    grid[k] = objective(k/64.0);
    if (grid[k] > best) { best = grid[k]; best_r = k/64.0; }
  }
  for (int k = 1; k < 64; ++k) if (grid[k] >= grid[k-1] && grid[k] >= grid[k+1] &&
      (grid[k] > grid[k-1] || grid[k] > grid[k+1])) {
    double lo = (k-1)/64.0, hi = (k+1)/64.0;
    double a = hi-(hi-lo)*0.6180339887498949, b = lo+(hi-lo)*0.6180339887498949;
    double fa = objective(a), fb = objective(b);
    for (int iter = 0; iter < 70 && hi-lo > 1e-8; ++iter) {
      if (fa > fb) { hi = b; b = a; fb = fa; a = hi-(hi-lo)*0.6180339887498949; fa = objective(a); }
      else { lo = a; a = b; fa = fb; b = lo+(hi-lo)*0.6180339887498949; fb = objective(b); }
    }
    const double r = fa > fb ? a : b, value = std::max(fa, fb);
    if (value > best) { best = value; best_r = r; }
  }
  double selected_rate = rate_at(best_r);
  double shortest = R_PosInf, longest = 0;
  for (int i : selected) for (int node : trees[i].pre) if (node != trees[i].root) {
    shortest = std::min(shortest, trees[i].branch[node]);
    longest = std::max(longest, trees[i].branch[node]);
  }
  // The r-grid compresses a wide interval of finite rates into its first
  // and last cells. Search on the log-rate axis through those cells, up to
  // saturation of the shortest edge at the independent-state end.
  const auto refine_tail = [&](double log_lo, double log_hi) {
    if (!(log_hi > log_lo)) return;
    const int steps = std::min(64, std::max(4,
      static_cast<int>(std::ceil((log_hi - log_lo) / std::log(2.0)))));
    const double step = (log_hi - log_lo) / steps;
    std::vector<double> values(steps + 1);
    const auto consider = [&](double log_rate, double value) {
      if (std::isfinite(value) && (!std::isfinite(best) ||
          value > best + 64 * std::numeric_limits<double>::epsilon() * (1 + std::abs(best)))) {
        best = value;
        selected_rate = std::exp(log_rate);
      }
    };
    const auto log_objective = [&](double x) { return -likelihood(std::exp(x)); };
    for (int k = 0; k <= steps; ++k) {
      const double x = log_lo + k * step;
      values[k] = likelihood(std::exp(x));
      consider(x, values[k]);
    }
    for (int k = 1; k < steps; ++k) if (std::isfinite(values[k]) &&
        values[k] >= values[k-1] && values[k] >= values[k+1] &&
        (values[k] > values[k-1] || values[k] > values[k+1])) {
      const double x = brent_minimize(log_lo + (k-1)*step,
        log_lo + (k+1)*step, 1e-8, log_objective);
      consider(x, -log_objective(x));
    }
  };
  const double log_scale = std::log(scale);
  const double log_max = std::log(std::numeric_limits<double>::max());
  if (grid[0] >= grid[1] || longest > 63 * scale) {
    refine_tail(std::log(1e-8) - log_scale,
                std::min(log_max, -std::log(63.0) - log_scale));
  }
  refine_tail(std::log(63.0) - log_scale,
              std::min(log_max, std::log(20.0) - std::log(shortest)));
  return selected_rate;
}
}

// [[Rcpp::export]]
Rcpp::List heterogeneity_d_calibrate_cpp(const Rcpp::List& compiled,
    const Rcpp::List& data, const int d_nsim, const int nsim,
    const bool test, const bool keep_null) {
  const int n = compiled.size();
  if (n < 1 || data.size() != n || d_nsim < 2 || (test && nsim < 2))
    Rcpp::stop("invalid D heterogeneity dimensions");
  std::vector<DTree> trees;
  std::vector<std::vector<double> > values;
  std::vector<int> state_counts;
  Rcpp::NumericVector estimates(n, NA_REAL), contrasts(n), mr(n), mb(n);
  Rcpp::NumericVector p_random(n, NA_REAL), p_brownian(n, NA_REAL);
  Rcpp::CharacterVector status(n, "ok");
  std::vector<int> selected;
  for (int i = 0; i < n; ++i) {
    Rcpp::checkUserInterrupt(); trees.emplace_back(Rcpp::List(compiled[i]));
    const DTree& tree = trees.back();
    values.push_back(Rcpp::as<std::vector<double> >(data[i]));
    if (values.back().size() != static_cast<size_t>(tree.nt)) Rcpp::stop("incompatible D crown data");
    int n1 = 0;
    for (double value : values.back()) {
      if (value != 0 && value != 1) Rcpp::stop("D crown data require 0/1 states");
      n1 += value == 1;
    }
    if (n1 == 0 || n1 == tree.nt) Rcpp::stop("D crown data must contain both states");
    // Use minority states and a fixed orientation to preserve relabelling
    // invariance even for finite Monte Carlo normalization and tied statistics.
    if (n1 > tree.nt-n1 || (n1 == tree.nt-n1 && values.back()[0] == 1)) {
      for (double& value : values.back()) value = 1-value;
      n1 = tree.nt-n1;
    }
    state_counts.push_back(n1);
    contrasts[i] = tree.contrast(values.back());
    long double rs = 0, bs = 0;
    int random_extreme = 0, brownian_extreme = 0;
    std::vector<int> order(tree.nt);
    fastphylosig::DBrownianRanks ranks(tree.nt, tree.nn, 0);
    std::vector<double> random_state(tree.nt, 0), bm_state(tree.nt, 0);
    for (int b = 0; b < d_nsim; ++b) {
      if (b % 128 == 0) Rcpp::checkUserInterrupt();
      std::iota(order.begin(), order.end(), 0);
      for (int k = tree.nt-1; k > 0; --k) std::swap(order[k], order[static_cast<int>(R::runif(0, k+1))]);
      std::fill(random_state.begin(), random_state.end(), 0);
      for (int k = 0; k < n1; ++k) random_state[order[k]] = 1;
      const double random_contrast = tree.contrast(random_state);
      rs += random_contrast;
      random_extreme += fastphylosig::inclusive_upper_tail(contrasts[i], random_contrast);
      ranks.reset(tree.root);
      for (int node : tree.pre) if (node != tree.root)
        ranks.advance(node, tree.parent[node], R::rnorm(0, 1)*tree.branch_sd[node]);
      ranks.assign_count(n1, bm_state.data());
      const double bm_contrast = tree.contrast(bm_state);
      bs += bm_contrast;
      brownian_extreme += fastphylosig::inclusive_upper_tail(bm_contrast, contrasts[i]);
    }
    mr[i] = rs/d_nsim; mb[i] = bs/d_nsim;
    const double denom = mr[i]-mb[i];
    if (std::isfinite(denom) && std::abs(denom) > 64*std::numeric_limits<double>::epsilon()*std::max(1.0, std::abs(mr[i]))) {
      estimates[i] = (contrasts[i]-mb[i])/denom; selected.push_back(i);
      p_random[i] = (1.0 + random_extreme) / (1.0 + d_nsim);
      p_brownian[i] = (1.0 + brownian_extreme) / (1.0 + d_nsim);
    } else status[i] = "undefined_normalization";
  }
  std::vector<double> observed;
  int largest_crown = 0;
  for (int i : selected) {
    observed.push_back(estimates[i]);
    largest_crown = std::max(largest_crown, trees[i].nt);
  }
  const double h = fastphylosig::hetero_sd(observed);
  constexpr int reference_tip_limit = 1000;
  const int unsupported_crown_size = test && selected.size() >= 2 &&
    largest_crown > reference_tip_limit ? largest_crown : 0;
  double rate = NA_REAL;
  int branch_exponent = 0;
  std::vector<double> draws(test && unsupported_crown_size == 0 ? nsim : 0, NA_REAL), simulated(selected.size());
  if (test && selected.size() >= 2 && unsupported_crown_size == 0) {
    const DRateScale scale = prepare_d_rate_scale(trees, selected);
    branch_exponent = scale.exponent;
    rate = fit_rate(trees, values, state_counts, selected, scale.mean_length);
    if (!std::isnan(rate)) for (int i : selected)
      trees[i].count_weights(rate, state_counts[i], trees[i].fit_work);
    if (!std::isnan(rate)) for (int b = 0; b < nsim; ++b) {
      if (b % 32 == 0) Rcpp::checkUserInterrupt();
      for (size_t k = 0; k < selected.size(); ++k) {
        const int i = selected[k];
        const std::vector<double>& x = trees[i].simulate_count(state_counts[i], trees[i].fit_work);
        simulated[k] = (trees[i].contrast(x)-mb[i])/(mr[i]-mb[i]);
      }
      draws[b] = fastphylosig::hetero_sd(simulated);
    }
  }
  Rcpp::List out = fastphylosig::hetero_bootstrap_summary(draws, h, keep_null && unsupported_crown_size == 0);
  out["unsupported_crown_size"] = unsupported_crown_size;
  out["reference_tip_limit"] = reference_tip_limit;
  out["estimate"] = estimates; out["status"] = status;
  out["contrast"] = contrasts; out["D_mean_random"] = mr; out["D_mean_Brownian"] = mb;
  out["dispersion"] = h;
  double physical_rate = std::scalbn(rate, -branch_exponent);
  const char* rate_status = std::isnan(rate) ? "not_fitted" :
    std::isinf(rate) ? "independence_limit" : "finite";
  if (std::isfinite(rate) && (!std::isfinite(physical_rate) || physical_rate == 0)) {
    rate_status = physical_rate == 0 ? "below_double_range" : "above_double_range";
    physical_rate = NA_REAL;
  }
  out["q_common"] = physical_rate;
  out["log_q_common"] = std::isnan(rate) ? NA_REAL :
    std::log(rate) - branch_exponent * std::log(2.0);
  out["q_common_status"] = rate_status;
  out["P_random"] = p_random; out["P_Brownian"] = p_brownian;
  return out;
}
