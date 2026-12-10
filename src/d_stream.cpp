// Streaming simulation kernel for the binary-tree Fritz--Purvis D statistic.
//
// This file deliberately keeps the simulation and contrast traversal in one
// place.  Unlike the legacy oracle path, it never constructs an n_tip x nsim
// matrix. The chunk loop bounds the temporary state matrix and preserves the
// order of the random and Brownian draws.

#include <RcppArmadillo.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

#include "numeric_utils.h"
#include "d_kernels.h"
#include "d_brownian.h"

// [[Rcpp::depends(RcppArmadillo)]]

namespace {

struct BrownianFork {
  std::array<int, 2> child;
  std::array<double, 2> sd;
};

std::vector<BrownianFork> binary_forks(const Rcpp::IntegerMatrix& edge,
                                      const arma::vec& edge_length,
                                      const int n_tip) {
  if (n_tip < 2) {
    Rcpp::stop("n_tip must be at least two for phylo.d.");
  }
  if (edge.ncol() != 2 ||
      edge_length.n_elem != static_cast<arma::uword>(edge.nrow())) {
    Rcpp::stop("edge must be a two-column matrix matching edge_length.");
  }

  const int limit = std::numeric_limits<int>::max();
  if (n_tip > limit / 2) {
    Rcpp::stop("tree has too many nodes for an integer representation.");
  }
  const int n_fork = n_tip - 1, root = n_tip + 1, max_node = n_tip + n_fork;
  if (edge.nrow() != 2 * n_fork) {
    Rcpp::stop("phylo_d_stream_cpp requires an ordinary binary tree.");
  }

  std::vector<BrownianFork> forks(n_fork);
  std::vector<unsigned char> used(max_node + 1), visited(n_fork);
  // Every non-root node must be a child once. Every internal child must have
  // been processed earlier to ensure a connected, acyclic pruning order.
  for (int row = 0; row < edge.nrow(); row += 2) {
    const int parent = edge(row, 0);
    if (parent == limit || edge(row + 1, 0) == limit) {
      Rcpp::stop("tree has too many nodes for an integer representation.");
    }
    if (parent < root || parent > max_node || edge(row + 1, 0) != parent ||
        visited[parent - root]) {
      Rcpp::stop("phylo_d_stream_cpp requires paired internal nodes of a binary tree.");
    }
    auto& fork = forks[parent - root];
    for (int k = 0; k < 2; ++k) {
      const int child = edge(row + k, 1);
      const double length = edge_length(row + k);
      if (child == limit) {
        Rcpp::stop("tree has too many nodes for an integer representation.");
      }
      if (child < 1 || child > max_node || child == root || used[child]) {
        Rcpp::stop("edge must contain each non-root node as a child exactly once.");
      }
      if (child > n_tip && !visited[child - root]) {
        Rcpp::stop("binary tree edges must be in pruning order.");
      }
      if (!std::isfinite(length) || length < 0) {
        Rcpp::stop("edge_length must be finite and non-negative.");
      }
      used[child] = 1;
      fork.child[k] = child;
      fork.sd[k] = std::sqrt(length);
    }
    visited[parent - root] = 1;
  }
  return forks;
}

void draw_brownian(const std::vector<BrownianFork>& forks, int root,
                   fastphylosig::DBrownianRanks& ranks,
                   std::vector<int>& stack) {
  ranks.reset(root);
  stack.push_back(root);

  while (!stack.empty()) {
    const int parent = stack.back();
    stack.pop_back();
    const auto& fork = forks[parent - root];
    for (int k = 0; k < 2; ++k) {
      const int child = fork.child[k];
      ranks.advance(child, parent, fork.sd[k] * R::rnorm(0.0, 1.0));
      if (child >= root) stack.push_back(child);
    }
  }
}

} // namespace

// [[Rcpp::export]]
Rcpp::List phylo_d_stream_cpp(const arma::vec& observed,
                              const Rcpp::IntegerMatrix& edge,
                              const arma::vec& edge_length,
                              const int n_tip,
                              const int nsim,
                              const double prop_state1,
                              const int chunk_size = 128,
                              const bool return_sim = true,
                              const int n_threads = 1) {
  if (nsim < 1) {
    Rcpp::stop("nsim must be positive.");
  }
  if (prop_state1 < 0.0 || prop_state1 > 1.0 ||
      !std::isfinite(prop_state1)) {
    Rcpp::stop("prop_state1 must be in [0, 1].");
  }
  if (chunk_size < 32 || chunk_size > 512) {
    Rcpp::stop("chunk_size must be an integer between 32 and 512.");
  }
  if (observed.n_elem != static_cast<arma::uword>(n_tip)) {
    Rcpp::stop("observed must have one value per tip.");
  }
  if (!observed.is_finite()) {
    Rcpp::stop("observed must contain only finite values.");
  }

  const auto forks = binary_forks(edge, edge_length, n_tip);
  std::vector<double> observed_values(static_cast<std::size_t>(n_tip));
  for (int tip = 0; tip < n_tip; ++tip) {
    observed_values[static_cast<std::size_t>(tip)] = observed(tip);
  }
  const fastphylosig::DContrasts contrasts =
    fastphylosig::DContrasts::from_edges(edge, edge_length.memptr(), n_tip);
  std::vector<double> contrast_work(contrasts.n_total());
  const double observed_sum = contrasts.sum(observed_values.data(), contrast_work.data());

  const bool keep_null = return_sim;
  Rcpp::NumericVector random_sums(keep_null ? nsim : 0);
  Rcpp::NumericVector brownian_sums(keep_null ? nsim : 0);
  fastphylosig::DBrownianRanks ranks(n_tip, 2 * n_tip, 1);
  std::vector<int> stack;
  stack.reserve(forks.size());

  double random_total = 0.0;
  double brownian_total = 0.0;
  double random_less = 0.0;
  double brownian_greater = 0.0;
  int random_inclusive = 0, brownian_inclusive = 0;

  // Simulations are processed in bounded chunks.  Each state vector is
  // immediately traversed and discarded, so no n_tip x nsim state matrix is
  // ever allocated.  A chunk matrix is intentionally bounded by chunk_size;
  // this is the unit of OpenMP traversal and the only simulation-state
  // storage retained at any point.
  arma::mat states(n_tip, std::min(chunk_size, nsim), arma::fill::none);
  std::vector<int> permutation(static_cast<std::size_t>(n_tip));
  for (int first = 0; first < nsim;) {
    Rcpp::checkUserInterrupt();
    const int n_chunk = std::min(chunk_size, nsim - first);

    // Generate unweighted random-association states (one permutation per
    // column).  This preserves observed prevalence exactly, as sample(ds)
    // does in the legacy R path.
    for (int c = 0; c < n_chunk; ++c) {
      // sample(ds) in the legacy R path is an unweighted permutation (not
      // independent sampling with replacement).  Fisher--Yates preserves the
      // observed state prevalence in every random-association replicate.
      for (int tip = 0; tip < n_tip; ++tip) {
        permutation[static_cast<std::size_t>(tip)] = tip;
      }
      for (int tip = n_tip - 1; tip > 0; --tip) {
        const double u = R::runif(0.0, static_cast<double>(tip + 1));
        int pick = static_cast<int>(std::floor(u));
        if (pick < 0) pick = 0;
        if (pick > tip) pick = tip;
        std::swap(permutation[static_cast<std::size_t>(tip)],
                  permutation[static_cast<std::size_t>(pick)]);
      }
      for (int tip = 0; tip < n_tip; ++tip) {
        states(tip, c) =
          observed(permutation[static_cast<std::size_t>(tip)]);
      }
    }
    const std::vector<double> random_chunk =
      contrasts.batch(states.memptr(), n_chunk, n_threads, contrast_work);

    for (int c = 0; c < n_chunk; ++c) {
      draw_brownian(forks, n_tip + 1, ranks, stack);
      ranks.threshold(prop_state1, true, states.colptr(c));
    }
    const std::vector<double> brownian_chunk =
      contrasts.batch(states.memptr(), n_chunk, n_threads, contrast_work);
    for (int c = 0; c < n_chunk; ++c) {
      const int sim = first + c;
      const double random_sum = random_chunk[c];
      const double brownian_sum = brownian_chunk[c];
      random_total += random_sum;
      brownian_total += brownian_sum;
      if (random_sum < observed_sum) random_less += 1.0;
      if (brownian_sum > observed_sum) brownian_greater += 1.0;
      random_inclusive += fastphylosig::inclusive_upper_tail(observed_sum, random_sum);
      brownian_inclusive += fastphylosig::inclusive_upper_tail(brownian_sum, observed_sum);
      if (keep_null) {
        random_sums[sim] = random_sum;
        brownian_sums[sim] = brownian_sum;
      }
    }
    first += n_chunk;
  }

  const double mean_random = random_total / static_cast<double>(nsim);
  const double mean_brownian = brownian_total / static_cast<double>(nsim);
  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("observed") = observed_sum,
    Rcpp::Named("mean_random") = mean_random,
    Rcpp::Named("mean_brownian") = mean_brownian,
    Rcpp::Named("p_random") = random_less / static_cast<double>(nsim),
    Rcpp::Named("p_brownian") = brownian_greater / static_cast<double>(nsim),
    Rcpp::Named("random_inclusive_count") = random_inclusive,
    Rcpp::Named("brownian_inclusive_count") = brownian_inclusive
  );
  if (keep_null) {
    out["random"] = random_sums;
    out["brownian"] = brownian_sums;
  }
  return out;
}
