// Fixed-lambda Gaussian pruning kernel.
//
// For a compiled rooted tree this file evaluates the likelihood surface
// implied by phytools::phylosig(method = "lambda", se = NULL):
//
//   C_lambda = lambda * (C - diag(diag(C))) + diag(diag(C)).
//
// The same covariance is obtained by replacing every non-terminal child edge
// by lambda * l and every terminal edge by
// lambda * l + (1 - lambda) * root_distance_tip.  Gaussian messages then
// evaluate the GLS mean, ML sigma2 (with n in the denominator), and logLik in
// linear time in the tree size for each lambda and trait column.  The fixed
// evaluator remains the numerical oracle for the bounded Brent optimizer
// exposed at the end of this file.

#include <Rcpp.h>
#include "fp_controls.h"
#include "heterogeneity_bootstrap.h"
#include "bounded_optimize.h"
#include "gls_mean.h"
#include "numeric_utils.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// [[Rcpp::plugins(cpp17)]]

namespace {

typedef long double ld;
using fastphylosig::ContrastMean;
using fastphylosig::ScaledMagnitude;
struct TreeArrays {
  int n_tip;
  int n_total;
  int root; // zero based
  std::vector<int> parent;
  std::vector<int> child_ptr; // zero based CSR offsets
  std::vector<int> children;  // zero based node ids
  std::vector<int> preorder;
  std::vector<int> postorder;
  std::vector<int> internal_postorder;
  std::vector<double> branch;
  std::vector<double> root_distance;
  int branch_scale_exponent; // original C = normalized C * 2^exponent
  bool wide_branches;
  double lambda_bound;
  ld terminal_bound_offset;
  bool positive_terminal_bound_offset;
  bool lambda_identifiable;
  std::vector<std::pair<int, int> > boundary_ties;
};

void prepare_lambda_domain(TreeArrays& tree);

bool has_field(const Rcpp::List& x, const char* name) {
  return x.containsElementNamed(name) && x[name] != R_NilValue;
}

double scalar_number(SEXP value, const std::string& label) {
  if (value == R_NilValue || Rf_xlength(value) != 1 ||
      (TYPEOF(value) != INTSXP && TYPEOF(value) != REALSXP)) {
    Rcpp::stop(label + " must be a single numeric value.");
  }
  const double out = TYPEOF(value) == INTSXP
    ? static_cast<double>(INTEGER(value)[0])
    : REAL(value)[0];
  if (!std::isfinite(out)) Rcpp::stop(label + " must be finite.");
  return out;
}

int scalar_integer(SEXP value, const std::string& label, const bool positive) {
  const double raw = scalar_number(value, label);
  if (raw < static_cast<double>(std::numeric_limits<int>::min()) ||
      raw > static_cast<double>(std::numeric_limits<int>::max()) ||
      std::floor(raw) != raw || (positive && raw < 1.0)) {
    Rcpp::stop(label + " must be an integer" +
               std::string(positive ? " >= 1." : "."));
  }
  return static_cast<int>(raw);
}

SEXP first_field(const Rcpp::List& x,
                 const char* primary,
                 const char* secondary = NULL,
                 const char* tertiary = NULL) {
  if (has_field(x, primary)) return x[primary];
  if (secondary != NULL && has_field(x, secondary)) return x[secondary];
  if (tertiary != NULL && has_field(x, tertiary)) return x[tertiary];
  return R_NilValue;
}

std::vector<double> numeric_vector(SEXP value,
                                   const R_xlen_t expected,
                                   const std::string& label,
                                   const bool nonnegative = false) {
  if (value == R_NilValue ||
      (TYPEOF(value) != INTSXP && TYPEOF(value) != REALSXP) ||
      Rf_xlength(value) != expected) {
    Rcpp::stop(label + " has an incompatible length or type.");
  }
  std::vector<double> out(static_cast<std::size_t>(expected));
  for (R_xlen_t i = 0; i < expected; ++i) {
    const double v = TYPEOF(value) == INTSXP
      ? static_cast<double>(INTEGER(value)[i])
      : REAL(value)[i];
    if (!std::isfinite(v) || (nonnegative && v < 0.0)) {
      Rcpp::stop(label + " must contain finite" +
                 std::string(nonnegative ? " non-negative" : "") +
                 " values.");
    }
    out[static_cast<std::size_t>(i)] = v;
  }
  return out;
}

std::vector<int> integer_vector(SEXP value,
                                const R_xlen_t expected,
                                const std::string& label) {
  if (value == R_NilValue ||
      (TYPEOF(value) != INTSXP && TYPEOF(value) != REALSXP) ||
      Rf_xlength(value) != expected) {
    Rcpp::stop(label + " has an incompatible length or type.");
  }
  std::vector<int> out(static_cast<std::size_t>(expected));
  for (R_xlen_t i = 0; i < expected; ++i) {
    const double v = TYPEOF(value) == INTSXP
      ? static_cast<double>(INTEGER(value)[i])
      : REAL(value)[i];
    if (!std::isfinite(v) || std::floor(v) != v ||
        v < static_cast<double>(std::numeric_limits<int>::min()) ||
        v > static_cast<double>(std::numeric_limits<int>::max())) {
      Rcpp::stop(label + " must contain integer values.");
    }
    out[static_cast<std::size_t>(i)] = static_cast<int>(v);
  }
  return out;
}

// Read the canonical compiled-tree list emitted by compile_tree_cpp().  The
// zero-based CSR variant is accepted as well because it is useful in direct
// low-level tests and serialized contexts.
TreeArrays parse_tree(const Rcpp::List& compiled) {
  if (!has_field(compiled, "n_tip") || !has_field(compiled, "n_total")) {
    Rcpp::stop("compiled_tree must contain n_tip and n_total.");
  }
  const int n_tip = scalar_integer(compiled["n_tip"],
                                   "compiled_tree$n_tip", true);
  const int n_total = scalar_integer(compiled["n_total"],
                                     "compiled_tree$n_total", true);
  if (n_tip < 2 || n_total <= n_tip) {
    Rcpp::stop("compiled_tree must contain at least two tips and one internal node.");
  }
  if (n_total == std::numeric_limits<int>::max()) {
    Rcpp::stop("tree has too many nodes for an integer representation.");
  }

  SEXP root_sexp = first_field(compiled, "root");
  int root = 0;
  if (root_sexp != R_NilValue) {
    const int root_raw = scalar_integer(root_sexp, "compiled_tree$root", false);
    if (root_raw < 0) Rcpp::stop("compiled_tree$root is out of range.");
    root = root_raw == 0 ? 0 : root_raw - 1;
  }

  SEXP ptr_sexp = first_field(compiled, "child_ptr", "children_ptr",
                              "children_offset");
  SEXP child_sexp = first_field(compiled, "children");
  if (ptr_sexp == R_NilValue || child_sexp == R_NilValue) {
    Rcpp::stop("compiled_tree must contain CSR child_ptr and children arrays.");
  }
  const std::vector<int> raw_ptr = integer_vector(
    ptr_sexp, static_cast<R_xlen_t>(n_total + 1),
    "compiled_tree child_ptr");
  const std::vector<int> raw_children = integer_vector(
    child_sexp, static_cast<R_xlen_t>(n_total - 1),
    "compiled_tree children");

  const bool ptr_zero_based = raw_ptr.front() == 0 &&
    raw_ptr.back() == n_total - 1;
  const bool ptr_one_based = raw_ptr.front() == 1 &&
    raw_ptr.back() == n_total;
  if (!ptr_zero_based && !ptr_one_based) {
    Rcpp::stop("compiled_tree child_ptr must be a contiguous CSR offset array.");
  }
  std::vector<int> child_ptr(static_cast<std::size_t>(n_total + 1));
  for (int i = 0; i <= n_total; ++i) {
    const long long offset = static_cast<long long>(raw_ptr[i]) - !ptr_zero_based;
    if (offset < 0 || offset > n_total - 1 || (i > 0 && offset < child_ptr[i - 1])) {
      Rcpp::stop("compiled_tree child_ptr is not monotone and in range.");
    }
    child_ptr[i] = static_cast<int>(offset);
  }
  if (child_ptr.back() != n_total - 1) {
    Rcpp::stop("compiled_tree child_ptr does not span all edges.");
  }

  bool children_zero_based = false;
  for (std::size_t i = 0; i < raw_children.size(); ++i) {
    if (raw_children[i] == 0) {
      children_zero_based = true;
      break;
    }
  }
  std::vector<int> children(raw_children.size());
  for (std::size_t i = 0; i < raw_children.size(); ++i) {
    const long long child = static_cast<long long>(raw_children[i]) - !children_zero_based;
    if (child < 0 || child >= n_total) {
      Rcpp::stop("compiled_tree children contain an out-of-range node.");
    }
    children[i] = static_cast<int>(child);
  }

  SEXP branch_sexp = first_field(compiled, "branch_length_by_node",
                                 "branch_length");
  if (branch_sexp == R_NilValue) {
    Rcpp::stop("compiled_tree must contain branch_length_by_node.");
  }
  std::vector<double> branch = numeric_vector(
    branch_sexp, static_cast<R_xlen_t>(n_total),
    "compiled_tree branch_length_by_node", true);

  if (root_sexp == R_NilValue) {
    std::vector<int> indegree(static_cast<std::size_t>(n_total), 0);
    for (std::size_t i = 0; i < children.size(); ++i) {
      ++indegree[static_cast<std::size_t>(children[i])];
    }
    int candidate = -1;
    for (int node = 0; node < n_total; ++node) {
      if (indegree[static_cast<std::size_t>(node)] == 0) {
        if (candidate >= 0) {
          Rcpp::stop("compiled_tree must have exactly one root.");
        }
        candidate = node;
      }
    }
    if (candidate < 0) Rcpp::stop("compiled_tree has no root.");
    root = candidate;
  }
  if (root < n_tip || root >= n_total) {
    Rcpp::stop("compiled_tree root must be an internal node.");
  }

  std::vector<int> parent(static_cast<std::size_t>(n_total), -1);
  for (int node = 0; node < n_total; ++node) {
    const int begin = child_ptr[static_cast<std::size_t>(node)];
    const int end = child_ptr[static_cast<std::size_t>(node + 1)];
    for (int k = begin; k < end; ++k) {
      const int child = children[static_cast<std::size_t>(k)];
      int& par = parent[static_cast<std::size_t>(child)];
      if (par >= 0) {
        Rcpp::stop("compiled_tree has a child with more than one parent.");
      }
      par = node;
    }
  }
  if (parent[static_cast<std::size_t>(root)] >= 0) {
    Rcpp::stop("compiled_tree root must have no parent.");
  }
  for (int node = 0; node < n_total; ++node) {
    const int degree = child_ptr[static_cast<std::size_t>(node + 1)] -
      child_ptr[static_cast<std::size_t>(node)];
    if (node < n_tip && degree != 0) {
      Rcpp::stop("tip nodes must not have children in compiled_tree.");
    }
    if (node >= n_tip && degree == 0) {
      Rcpp::stop("internal nodes must have at least one child.");
    }
    if (node != root && parent[static_cast<std::size_t>(node)] < 0) {
      Rcpp::stop("compiled_tree is disconnected from its root.");
    }
  }

  struct Frame { int node; int next; };
  std::vector<char> seen(static_cast<std::size_t>(n_total), 0);
  std::vector<int> preorder;
  std::vector<int> postorder;
  preorder.reserve(static_cast<std::size_t>(n_total));
  postorder.reserve(static_cast<std::size_t>(n_total));
  std::vector<Frame> stack;
  stack.push_back(Frame{root, child_ptr[static_cast<std::size_t>(root)]});
  seen[static_cast<std::size_t>(root)] = 1;
  preorder.push_back(root);
  while (!stack.empty()) {
    Frame& frame = stack.back();
    const int end = child_ptr[static_cast<std::size_t>(frame.node + 1)];
    if (frame.next < end) {
      const int child = children[static_cast<std::size_t>(frame.next++)];
      if (seen[static_cast<std::size_t>(child)]) {
        Rcpp::stop("compiled_tree contains a cycle or repeated node.");
      }
      seen[static_cast<std::size_t>(child)] = 1;
      preorder.push_back(child);
      stack.push_back(Frame{child, child_ptr[static_cast<std::size_t>(child)]});
    } else {
      postorder.push_back(frame.node);
      stack.pop_back();
    }
  }
  for (int node = 0; node < n_total; ++node) {
    if (!seen[static_cast<std::size_t>(node)]) {
      Rcpp::stop("compiled_tree is disconnected from its root.");
    }
  }

  // Normalize only extreme common tree units. Powers of two preserve relative
  // edge lengths exactly whenever representable; do not silently erase an
  // edge when the tree itself spans more than the double dynamic range.
  int branch_scale_exponent = 0;
  double largest_branch = 0;
  for (int node = 0; node < n_total; ++node)
    if (node != root) largest_branch = std::max(largest_branch, branch[node]);
  if (largest_branch > 0) {
    const int exponent = std::ilogb(largest_branch);
    if (exponent > 300 || exponent < -300) {
      bool safe = true;
      for (int node = 0; node < n_total; ++node) if (node != root &&
          !fastphylosig::exact_normal_branch_scale(branch[node], exponent)) safe = false;
      if (safe) {
        branch_scale_exponent = exponent;
        for (int node = 0; node < n_total; ++node)
          if (node != root) branch[node] = std::scalbn(branch[node], -exponent);
      }
    }
  }

  std::vector<double> root_distance(static_cast<std::size_t>(n_total), 0.0);
  bool wide_branches = false;
  for (std::size_t i = 1; i < preorder.size(); ++i) {
    const int node = preorder[i];
    const int par = parent[static_cast<std::size_t>(node)];
    const ld distance = static_cast<ld>(root_distance[static_cast<std::size_t>(par)]) +
      static_cast<ld>(branch[static_cast<std::size_t>(node)]);
    if (!std::isfinite(distance) || distance < 0.0L ||
        distance > static_cast<ld>(std::numeric_limits<double>::max())) {
      Rcpp::stop("compiled_tree root distances are not finite.");
    }
    root_distance[static_cast<std::size_t>(node)] = static_cast<double>(distance);
    wide_branches = wide_branches || fastphylosig::needs_wide_variance(branch[node]);
  }

  TreeArrays out;
  out.n_tip = n_tip;
  out.n_total = n_total;
  out.root = root;
  out.parent.swap(parent);
  out.child_ptr.swap(child_ptr);
  out.children.swap(children);
  out.preorder.swap(preorder);
  out.postorder.swap(postorder);
  out.internal_postorder.reserve(n_total - n_tip);
  for (int node : out.postorder)
    if (node >= n_tip) out.internal_postorder.push_back(node);
  out.branch = branch;
  out.branch_scale_exponent = branch_scale_exponent;
  out.wide_branches = wide_branches;
  out.root_distance.swap(root_distance);
  prepare_lambda_domain(out);
  return out;
}

double phytools_max_lambda(const TreeArrays& tree, ld& offset, bool& constrained) {
  offset = 0;
  constrained = false;
  double h = tree.root_distance[0];
  double min_height = h;
  for (int tip = 1; tip < tree.n_tip; ++tip) {
    h = std::max(h, tree.root_distance[static_cast<std::size_t>(tip)]);
    min_height = std::min(min_height,
                          tree.root_distance[static_cast<std::size_t>(tip)]);
  }
  if (!std::isfinite(h) || h <= 0.0) return 1.0;
  // Same scaled-range tolerance as ape and the R optimizer boundary.
  if ((h - min_height) / h >
      std::sqrt(std::numeric_limits<double>::epsilon())) return 1.0;
  double out = std::numeric_limits<double>::infinity();
  ld min_offset = std::numeric_limits<ld>::infinity();
  for (int tip = 0; tip < tree.n_tip; ++tip) {
    const int par = tree.parent[static_cast<std::size_t>(tip)];
    const double parent_height = tree.root_distance[static_cast<std::size_t>(par)];
    if (parent_height > 0.0) {
      constrained = true;
      out = std::min(out, tree.root_distance[static_cast<std::size_t>(tip)] /
                           parent_height);
      min_offset = std::min(min_offset, static_cast<ld>(tree.branch[tip]) / parent_height);
    }
  }
  // An infinite ratio on a constrained tree means the true upper bound is
  // outside double range. It is distinct from a tree with no shared branches.
  if (!constrained || out <= 0) return 1;
  offset = min_offset;
  return out;
}

// Order two positive edge constraints without rounding branch/depth into
// the subnormal range. Split the mantissa products so close ratios are
// compared using both parts of the exact cross-products.
int compare_terminal_offsets(double branch, double depth,
                             double other_branch, double other_depth) {
  const auto a = ScaledMagnitude::from(branch), b = ScaledMagnitude::from(other_depth);
  const auto c = ScaledMagnitude::from(other_branch), d = ScaledMagnitude::from(depth);
  const int left = a.exponent + b.exponent, right = c.exponent + d.exponent;
  if (std::abs(left - right) >= 2) return left < right ? -1 : 1;
  const int unit = std::max(left, right);
  const ld l = a.fraction * b.fraction, r = c.fraction * d.fraction;
  const ld hi_left = std::scalbn(l, left - unit), hi_right = std::scalbn(r, right - unit);
  if (hi_left != hi_right) return hi_left < hi_right ? -1 : 1;
  const ld lo_left = std::scalbn(std::fma(a.fraction, b.fraction, -l), left - unit);
  const ld lo_right = std::scalbn(std::fma(c.fraction, d.fraction, -r), right - unit);
  return (lo_left > lo_right) - (lo_left < lo_right);
}

void prepare_lambda_domain(TreeArrays& tree) {
  bool constrained;
  tree.lambda_bound = phytools_max_lambda(tree, tree.terminal_bound_offset, constrained);
  tree.positive_terminal_bound_offset = tree.terminal_bound_offset > 0;
  tree.lambda_identifiable = false;
  for (int node = tree.n_tip; node < tree.n_total; ++node) {
    if (tree.root_distance[node] > 0 &&
        tree.child_ptr[node + 1] - tree.child_ptr[node] >= 2) {
      tree.lambda_identifiable = true;
      break;
    }
  }
  if (!std::isfinite(tree.lambda_bound)) return;
  int tiny_boundary_tip = -1;
  if (tree.terminal_bound_offset < fastphylosig::long_double_workspace_min()) {
    const bool positive_tips = std::none_of(tree.branch.begin(), tree.branch.begin() + tree.n_tip,
      [](double value) { return value == 0; });
    if (positive_tips) {
      if (!fastphylosig::narrow_long_double_workspace() || !constrained || !tree.wide_branches) return;
      for (int tip = 0; tip < tree.n_tip; ++tip) {
        const double depth = tree.root_distance[tree.parent[tip]];
        if (depth > 0 && (tiny_boundary_tip < 0 ||
            compare_terminal_offsets(tree.branch[tip], depth, tree.branch[tiny_boundary_tip],
              tree.root_distance[tree.parent[tiny_boundary_tip]]) < 0)) tiny_boundary_tip = tip;
      }
      if (tiny_boundary_tip < 0) return;
      tree.positive_terminal_bound_offset = true;
    }
  }

  // At the geometric boundary, tips joined only by zero-variance edges
  // represent the same Gaussian variable. The null directions are exactly
  // the contrasts within these components.
  std::vector<int> component(tree.n_total), first_tip(tree.n_total, -1);
  for (int node : tree.preorder) {
    if (node >= tree.n_tip) {
      component[node] = (node != tree.root && tree.branch[node] == 0) ?
        component[tree.parent[node]] : node;
      continue;
    }
    const int par = tree.parent[node];
    const double depth = tree.root_distance[par];
    if (depth <= 0) continue;
    const bool pinned = tiny_boundary_tip >= 0 ?
      compare_terminal_offsets(tree.branch[node], depth, tree.branch[tiny_boundary_tip],
        tree.root_distance[tree.parent[tiny_boundary_tip]]) == 0 :
      tree.terminal_bound_offset == 0 ? tree.branch[node] == 0 :
      static_cast<ld>(tree.branch[node]) / depth == tree.terminal_bound_offset;
    if (!pinned) continue;
    int& first = first_tip[component[par]];
    if (first < 0) first = node;
    else tree.boundary_ties.emplace_back(first, node);
  }
}

bool lambda_unbounded(const TreeArrays& tree, double upper,
                      const Rcpp::NumericMatrix& X, int trait) {
  if (upper != tree.lambda_bound || tree.boundary_ties.empty()) return false;
  for (const auto& pair : tree.boundary_ties) {
    if (X(pair.first, trait) != X(pair.second, trait)) return false;
  }
  return true;
}

ld lambda_edge_variance(const TreeArrays& tree, int node, double lambda) {
  const ld value = tree.branch[node];
  const ld lam = lambda;
  if (node >= tree.n_tip) return lam * value;
  const ld depth = tree.root_distance[tree.parent[node]];
  const ld original = lam * value + (1.0L - lam) * tree.root_distance[node];
  if (lambda <= 1 || depth == 0 ||
      (lambda <= 8 && original > 1e-8L * tree.root_distance[node])) return original;
  if (lambda == tree.lambda_bound) {
    // Compute the limit at the exact edge constraint even if the reported
    // double-precision lambda was rounded.
    return depth * (value / depth - tree.terminal_bound_offset);
  }
  return std::fma(1.0L - lam, depth, value);
}

ScaledMagnitude lambda_wide_variance(const TreeArrays& tree, int node, ld lambda,
                                     ld offset, ld gap, bool pin_boundary) {
  const ld length = tree.branch[node];
  const auto branch = ScaledMagnitude::from(length);
  if (node >= tree.n_tip) return ScaledMagnitude::from(lambda) * branch;
  const ld depth = tree.root_distance[tree.parent[node]];
  if (depth == 0) return branch;
  const auto shared = ScaledMagnitude::from(depth);
  const auto extra = shared * ScaledMagnitude::from(gap);
  if (offset == 0) return branch + extra;
  if (pin_boundary && length / depth == offset) return extra;
  const auto decrease = ScaledMagnitude::from(offset);
  // Subtract the shared contribution in a common binary unit so that
  // cancellation at a terminal constraint uses a single rounding.
  const int unit = std::max(branch.exponent, shared.exponent + decrease.exponent);
  const ld residual = std::fma(-decrease.fraction,
    shared.value(decrease.exponent - unit), branch.value(-unit));
  return ScaledMagnitude::from(residual, unit) + extra;
}

ScaledMagnitude lambda_wide_variance(const TreeArrays& tree, int node, double lambda) {
  const bool at_boundary = lambda > 1 && lambda == tree.lambda_bound;
  const ld offset = at_boundary ? tree.terminal_bound_offset : std::max(0.0, lambda - 1);
  return lambda_wide_variance(tree, node, lambda, offset, std::max(0.0, 1 - lambda), at_boundary);
}

struct LambdaWeights {
  bool ok;
  std::string status;
  std::vector<ld> edge;
  std::vector<ld> aggregate_b1;
  std::vector<ld> factor;
  bool stable;
  fastphylosig::GaussianContrasts contrasts;
  ld d1_root = 0;
  ld logdet = 0;
};

struct LambdaWeightScratch {
  std::vector<ld> a, b1, d1, k;
};

void finish_lambda_contrasts(const TreeArrays& tree, LambdaWeights& out) {
  out.stable = true;
  out.ok = out.contrasts.prepare(tree, out.edge);
  out.status = out.ok ? "ok" : "lambda covariance is singular";
  if (out.ok) {
    out.logdet = out.contrasts.logdet;
    out.d1_root = 1.0L / out.contrasts.root_variance;
  }
}

template<class Variance>
void finish_wide_lambda_contrasts(const TreeArrays& tree, LambdaWeights& out,
                                  const Variance& variance) {
  out.ok = false;
  out.stable = true;
  std::vector<ScaledMagnitude> edge(tree.n_total);
  for (int node : tree.preorder) if (node != tree.root) {
    edge[node] = variance(node);
    if (!std::isfinite(edge[node].fraction) || edge[node].fraction < 0) {
      out.status = "lambda produces a negative or non-finite edge variance";
      return;
    }
  }
  out.ok = out.contrasts.prepare_wide<true>(tree, edge);
  out.status = out.ok ? "ok" : "lambda covariance is singular";
  if (out.ok) out.logdet = out.contrasts.logdet;
}

ld lambda_gap_variance(const TreeArrays& tree, int node, ld offset, ld gap) {
  const ld branch = tree.branch[node];
  if (node >= tree.n_tip) return (1 + (offset - gap)) * branch;
  const ld depth = tree.root_distance[tree.parent[node]];
  if (depth == 0) return branch;
  const ld ratio = branch / depth;
  // Pinning edges retain variance depth * gap even when the corresponding
  // lambda cannot be distinguished from its upper bound in double precision.
  return std::isfinite(ratio) ? depth * ((ratio - offset) + gap) :
    std::fma(gap - offset, depth, branch);
}

void update_lambda_gap(const TreeArrays& tree, ld offset, ld gap, LambdaWeights& out) {
  const auto wide_finish = [&]() {
    finish_wide_lambda_contrasts(tree, out, [&](int node) {
      return lambda_wide_variance(tree, node, 1 + (offset - gap), offset, gap, true);
    });
  };
  const bool narrow = fastphylosig::narrow_long_double_workspace();
  if (narrow && tree.wide_branches) {
    wide_finish();
    return;
  }
  out.edge.resize(tree.n_total);
  bool wide = false;
  for (int node : tree.preorder) if (node != tree.root) {
    const ld v = lambda_gap_variance(tree, node, offset, gap);
    out.edge[node] = v;
    if (narrow) wide = wide || fastphylosig::needs_wide_variance(v);
  }
  if (wide) wide_finish();
  else finish_lambda_contrasts(tree, out);
}

void update_weights(const TreeArrays& tree, const double lambda,
                    const double max_lambda, LambdaWeights& out,
                    LambdaWeightScratch& scratch) {
  out.ok = false;
  out.stable = false;
  if (!std::isfinite(lambda)) {
    out.status = "lambda is not finite";
    return;
  }
  const double bound_tol = 256.0 * std::numeric_limits<double>::epsilon() *
    std::max(1.0, std::abs(max_lambda));
  if (lambda < 0.0 || lambda > max_lambda + bound_tol) {
    std::ostringstream msg;
    msg << "lambda is outside phytools domain [0, " << max_lambda << "]";
    out.status = msg.str();
    return;
  }
  // Values rounded just beyond the upper bound are treated as the boundary,
  // not silently extrapolated into a different covariance model.
  const double lam_use = lambda > max_lambda ? max_lambda : lambda;
  const auto wide_finish = [&]() {
    finish_wide_lambda_contrasts(tree, out, [&](int node) {
      return lambda_wide_variance(tree, node, lam_use);
    });
  };
  const bool narrow = fastphylosig::narrow_long_double_workspace();
  if (narrow && tree.wide_branches) {
    wide_finish();
    return;
  }
  out.edge.resize(tree.n_total);
  bool wide = false;
  for (int node = 0; node < tree.n_total; ++node) {
    if (node == tree.root) continue;
    const ld v = lambda_edge_variance(tree, node, lam_use);
    out.edge[node] = v;
    if (!std::isfinite(v) || v < 0.0L) {
      out.status = node < tree.n_tip
        ? "lambda produces a non-positive terminal variance"
        : "lambda produces a negative internal edge variance";
      return;
    }
    if (narrow) wide = wide || fastphylosig::needs_wide_variance(v);
    // The precision passes use reciprocals and squared messages. Leave
    // headroom on double-width workspaces even for tips joined at the root.
    if (node < tree.n_tip && (v <= 1e-8L * tree.root_distance[tree.parent[node]] ||
        (narrow && (v < 0x1p-300L || v > 0x1p300L))))
      out.stable = true;
  }
  if (wide) {
    wide_finish();
    return;
  }
  if (out.stable) {
    finish_lambda_contrasts(tree, out);
    return;
  }

  out.aggregate_b1.resize(tree.n_total);
  out.factor.resize(tree.n_total);
  scratch.a.resize(tree.n_total);
  scratch.b1.resize(tree.n_total);
  scratch.d1.resize(tree.n_total);
  scratch.k.resize(tree.n_total);
  ld k_root = 0.0L;
  const ld log_two_pi = std::log(static_cast<ld>(
    6.2831853071795864769252867665590057683943387987502L
  ));
  for (std::size_t ii = 0; ii < tree.postorder.size(); ++ii) {
    const int node = tree.postorder[ii];
    ld a0 = 0.0L;
    ld b10 = 0.0L;
    ld d10 = 0.0L;
    ld k0 = 0.0L;
    if (node < tree.n_tip) {
      const ld v = out.edge[static_cast<std::size_t>(node)];
      if (!(v > 0.0L) || !std::isfinite(v)) {
        out.status = "terminal variance is not finite and positive";
        return;
      }
      a0 = b10 = d10 = 1.0L / v;
      k0 = -0.5L * (log_two_pi + std::log(v));
      scratch.a[node] = a0;
      scratch.b1[node] = b10;
      scratch.d1[node] = d10;
      scratch.k[node] = k0;
      continue;
    }

    const int begin = tree.child_ptr[static_cast<std::size_t>(node)];
    const int end = tree.child_ptr[static_cast<std::size_t>(node + 1)];
    for (int kk = begin; kk < end; ++kk) {
      const int child = tree.children[static_cast<std::size_t>(kk)];
      a0 += scratch.a[child];
      b10 += scratch.b1[child];
      d10 += scratch.d1[child];
      k0 += scratch.k[child];
    }
    if (!(a0 > 0.0L) || !std::isfinite(a0) || !std::isfinite(b10) ||
        !std::isfinite(d10) || !std::isfinite(k0)) {
      out.status = "tree precision message is not finite";
      return;
    }
    out.aggregate_b1[static_cast<std::size_t>(node)] = b10;
    if (node == tree.root) {
      k_root = k0;
      out.d1_root = d10;
      continue;
    }
    const ld v = out.edge[static_cast<std::size_t>(node)];
    const ld denominator = 1.0L + a0 * v;
    if (!(denominator > 0.0L) || !std::isfinite(denominator)) {
      out.status = "tree message denominator is not finite and positive";
      return;
    }
    const ld inv_denominator = 1.0L / denominator;
    ld d1out = d10 - v * b10 * b10 * inv_denominator;
    if (!std::isfinite(d1out)) {
      out.status = "tree GLS precision message is not finite";
      return;
    }
    if (d1out < 0.0L) {
      const ld scale = std::max<ld>(1.0L, std::max(std::abs(d10),
                                                    std::abs(v * b10 * b10 *
                                                             inv_denominator)));
      if (std::abs(d1out) > 1024.0L * std::numeric_limits<ld>::epsilon() *
          scale) {
        out.status = "tree GLS precision message is negative";
        return;
      }
      d1out = 0.0L;
    }
    out.factor[static_cast<std::size_t>(node)] = inv_denominator;
    scratch.a[node] = a0 * inv_denominator;
    scratch.b1[node] = b10 * inv_denominator;
    scratch.d1[node] = d1out;
    scratch.k[node] =
      k0 - 0.5L * std::log(denominator);
  }

  if (!(out.d1_root > 0.0L) || !std::isfinite(out.d1_root) ||
      !std::isfinite(k_root)) {
    out.status = "1'Q1 is not finite and positive";
    return;
  }
  out.logdet = -2.0L * k_root -
    static_cast<ld>(tree.n_tip) * log_two_pi;
  if (!std::isfinite(out.logdet) ||
      out.logdet > static_cast<ld>(std::numeric_limits<double>::max()) ||
      out.logdet < -static_cast<ld>(std::numeric_limits<double>::max())) {
    out.status = "lambda covariance log determinant is not finite";
    return;
  }
  out.ok = true;
  out.status = "ok";
  return;
}

// First pass for one trait chunk.  It computes 1'Qz for z = X - baseline and
// propagates the mixed bilinear message z'Q1; keeping these quantities
// separate avoids subtracting a large common offset from the final GLS mean.
template<bool Scalar = false, bool CachedOffsets = false>
void mixed_pass(const TreeArrays& tree,
                const LambdaWeights& w,
                const Rcpp::NumericMatrix& X,
                const int col0,
                const int chunk_size,
                const std::vector<ld>& baseline,
                std::vector<ld>& by,
                std::vector<ld>& ey,
                const ld* offsets = nullptr) {
  const int chunk = Scalar ? 1 : chunk_size;
  const std::size_t stride = static_cast<std::size_t>(chunk);
  for (int node = 0; node < tree.n_tip; ++node) {
    const std::size_t base = static_cast<std::size_t>(node) * stride;
    const ld v = w.edge[static_cast<std::size_t>(node)];
    for (int j = 0; j < chunk; ++j) {
      const ld z = CachedOffsets ? offsets[node] :
        static_cast<ld>(X(node, col0 + j)) - baseline[static_cast<std::size_t>(j)];
      const ld b = z / v;
      by[base + static_cast<std::size_t>(j)] = b;
      ey[base + static_cast<std::size_t>(j)] = b;
    }
  }
  for (int node : tree.internal_postorder) {
    const std::size_t base = static_cast<std::size_t>(node) * stride;
    const int begin = tree.child_ptr[static_cast<std::size_t>(node)];
    const int end = tree.child_ptr[static_cast<std::size_t>(node + 1)];
    const bool is_root = node == tree.root;
    const ld f = is_root ? 1.0L : w.factor[static_cast<std::size_t>(node)];
    const ld v = is_root ? 0.0L : w.edge[static_cast<std::size_t>(node)];
    const ld b10 = w.aggregate_b1[static_cast<std::size_t>(node)];
    for (int j = 0; j < chunk; ++j) {
      ld by0 = 0.0L;
      ld ey0 = 0.0L;
      for (int kk = begin; kk < end; ++kk) {
        const int child = tree.children[static_cast<std::size_t>(kk)];
        const std::size_t child_base = static_cast<std::size_t>(child) * stride;
        by0 += by[child_base + static_cast<std::size_t>(j)];
        ey0 += ey[child_base + static_cast<std::size_t>(j)];
      }
      by[base + static_cast<std::size_t>(j)] = by0 * f;
      ey[base + static_cast<std::size_t>(j)] =
        is_root ? ey0 : ey0 - v * by0 * b10 * f;
    }
  }
  // Every mixed message reaches the root by addition and multiplication by
  // finite weights. An infinity or NaN cannot become finite on that path.
  const std::size_t root = static_cast<std::size_t>(tree.root) * stride;
  for (int j = 0; j < chunk; ++j)
    if (!std::isfinite(by[root + j]) || !std::isfinite(ey[root + j]))
      Rcpp::stop("lambda pruning messages are not finite.");
}

// Second pass on residual tips.  Unlike qz - cross^2/q1, this direct residual
// quadratic avoids cancellation for near-constant traits and large offsets.
template<bool Scalar = false, bool CachedOffsets = false>
void residual_pass(const TreeArrays& tree,
                   const LambdaWeights& w,
                   const Rcpp::NumericMatrix& X,
                   const int col0,
                   const int chunk_size,
                   const std::vector<ld>& baseline,
                   const std::vector<ld>& delta,
                   std::vector<ld>& by,
                   std::vector<ld>& dy,
                   std::vector<ld>& q_root,
                   const ld* offsets = nullptr) {
  const int chunk = Scalar ? 1 : chunk_size;
  const std::size_t stride = static_cast<std::size_t>(chunk);
  for (int node = 0; node < tree.n_tip; ++node) {
    const std::size_t base = static_cast<std::size_t>(node) * stride;
    const ld v = w.edge[static_cast<std::size_t>(node)];
    for (int j = 0; j < chunk; ++j) {
      const ld centered = CachedOffsets ? offsets[node] :
        static_cast<ld>(X(node, col0 + j)) - baseline[static_cast<std::size_t>(j)];
      const ld z = centered - delta[static_cast<std::size_t>(j)];
      by[base + static_cast<std::size_t>(j)] = z / v;
      dy[base + static_cast<std::size_t>(j)] = z * z / v;
    }
  }
  for (int node : tree.internal_postorder) {
    const std::size_t base = static_cast<std::size_t>(node) * stride;
    const int begin = tree.child_ptr[static_cast<std::size_t>(node)];
    const int end = tree.child_ptr[static_cast<std::size_t>(node + 1)];
    const bool is_root = node == tree.root;
    const ld f = is_root ? 1.0L : w.factor[static_cast<std::size_t>(node)];
    const ld v = is_root ? 0.0L : w.edge[static_cast<std::size_t>(node)];
    for (int j = 0; j < chunk; ++j) {
      ld by0 = 0.0L;
      ld dy0 = 0.0L;
      for (int kk = begin; kk < end; ++kk) {
        const int child = tree.children[static_cast<std::size_t>(kk)];
        const std::size_t child_base = static_cast<std::size_t>(child) * stride;
        by0 += by[child_base + static_cast<std::size_t>(j)];
        dy0 += dy[child_base + static_cast<std::size_t>(j)];
      }
      by[base + static_cast<std::size_t>(j)] = by0 * f;
      dy[base + static_cast<std::size_t>(j)] =
        is_root ? dy0 : dy0 - v * by0 * by0 * f;
      if (!std::isfinite(by[base + static_cast<std::size_t>(j)]) ||
          !std::isfinite(dy[base + static_cast<std::size_t>(j)]) ||
          (dy[base + static_cast<std::size_t>(j)] < 0.0L &&
           std::abs(dy[base + static_cast<std::size_t>(j)]) >
             1024.0L * std::numeric_limits<ld>::epsilon() *
             std::max<ld>(1.0L, std::abs(dy0)))) {
        Rcpp::stop("lambda residual quadratic is not finite.");
      }
      // Roundoff can leave a mathematically zero Schur complement a tiny bit
      // negative.  It is diagnosed at the root, where zero means a constant
      // trait, but harmless local negatives are clipped here.
      if (dy[base + static_cast<std::size_t>(j)] < 0.0L) {
        dy[base + static_cast<std::size_t>(j)] = 0.0L;
      }
    }
  }
  q_root.resize(static_cast<std::size_t>(chunk));
  const std::size_t root_base = static_cast<std::size_t>(tree.root) * stride;
  for (int j = 0; j < chunk; ++j) {
    q_root[static_cast<std::size_t>(j)] =
      dy[root_base + static_cast<std::size_t>(j)];
  }
}

struct LambdaTraitPoint {
  double gls_mean;
  double sigma2;
  double log_lik;
  bool valid;
  std::string status;
};

double lambda_variance_in_units(const ld variance, const int exponent) {
  // Retain the usual rounding for normal values. For extreme working
  // variances, restore the physical units while the wider value is available.
  if (variance >= std::numeric_limits<double>::min() &&
      variance <= std::numeric_limits<double>::max())
    return std::scalbn(static_cast<double>(variance), exponent);
  return static_cast<double>(std::scalbn(variance, exponent));
}

// Exact power-of-two rescaling keeps residual squares representable even
// when long double has only the double exponent range. Ordinary inputs keep
// the original arithmetic path and output bit pattern.
int lambda_trait_scale_exponent(const Rcpp::NumericMatrix& X, const int trait,
                               double* magnitude = nullptr) {
  double largest = 0;
  for (int i = 0; i < X.nrow(); ++i)
    largest = std::max(largest, std::abs(X(i, trait)));
  if (magnitude) *magnitude = largest;
  if (largest == 0 || !std::isfinite(largest)) return 0;
  const int exponent = std::ilogb(largest);
  return (exponent > 300 || exponent < -300) ? exponent : 0;
}

double lambda_report_mean(const TreeArrays& tree, const Rcpp::NumericMatrix& X, int trait,
                          double lambda, ld gap, double mean, double magnitude) {
  if (!fastphylosig::gls_mean_needs_recovery(mean, magnitude)) return mean;
  return fastphylosig::recover_gls_mean(tree, [&](int node) {
    const ld offset = tree.terminal_bound_offset;
    return gap > 0 ? lambda_wide_variance(tree, node, 1 + (offset - gap), offset, gap, true) :
      lambda_wide_variance(tree, node, lambda);
  }, [&](int tip) { return X(tip, trait); }, mean);
}
// Owned scratch buffers shared by the public optimizer and heterogeneity.
// Pruning overwrites every node; no trait-dependent values are cached here.
struct LambdaTraitWorkspace {
  LambdaWeights weights;
  LambdaWeightScratch weight_scratch;
  std::vector<ld> by, ey, dy, baseline, delta, q;
  std::vector<ld> simulated_offsets;
  std::vector<ContrastMean> contrast_means, simulated_tips;
  bool use_simulated_tips = false;
  explicit LambdaTraitWorkspace(int n) : by(n), ey(n), dy(n), baseline(1), delta(1), q(1) {}
};

// Scalar fixed-surface evaluator used by the optimizer.  Unlike the public
// batch kernel, this deliberately evaluates one trait at a time so that Brent
// searches for p traits cost O(n * p * evaluations), rather than evaluating
// all p traits at every trait-specific lambda candidate.  The pruning passes
// are exactly the same mixed/residual passes used by the fixed batch entry
// point above.
LambdaTraitPoint evaluate_lambda_trait(const TreeArrays& tree,
                                      const Rcpp::NumericMatrix& X,
                                      const int trait,
                                      const double lambda,
                                      const double max_lambda,
                                      LambdaTraitWorkspace& work,
                                      const bool reml = false, const LambdaWeights* ready_weights = nullptr,
                                      const int scale_exponent = 0, const int trait_variance_exponent = 0) {
  LambdaTraitPoint out;
  out.gls_mean = NA_REAL;
  out.sigma2 = NA_REAL;
  out.log_lik = R_NegInf;
  out.valid = false;
  out.status = "undefined";

  if (scale_exponent != 0) {
    Rcpp::NumericMatrix normalized(X.nrow(), 1);
    for (int i = 0; i < X.nrow(); ++i)
      normalized(i, 0) = std::scalbn(X(i, trait), -scale_exponent);
    out = evaluate_lambda_trait(tree, normalized, 0, lambda, max_lambda,
                                work, reml, ready_weights, 0, 2 * scale_exponent);
    if (!out.valid) return out;
    out.gls_mean = std::scalbn(out.gls_mean, scale_exponent);
    out.log_lik -= static_cast<double>(tree.n_tip - (reml ? 1 : 0)) *
      static_cast<double>(scale_exponent) * std::log(2.0);
    return out;
  }
  if (!ready_weights) update_weights(tree, lambda, max_lambda, work.weights, work.weight_scratch);
  const LambdaWeights& w = ready_weights ? *ready_weights : work.weights;
  if (!w.ok) {
    out.status = w.status;
    return out;
  }
  const int chunk = 1;
  std::vector<ld>& by = work.by;
  std::vector<ld>& baseline = work.baseline;
  baseline[0] = static_cast<ld>(X(0, trait));
  const std::size_t root = static_cast<std::size_t>(tree.root);
  ld delta;
  ld q = 0.0L;
  fastphylosig::ScaledMagnitude wide_q;
  const bool wide = w.stable && w.contrasts.uses_wide_variances();
  const auto tip_value = [&](int i) {
    return work.use_simulated_tips ? work.simulated_tips[i] : ContrastMean{X(i, trait), 0};
  };
  if (w.stable) {
    if (wide) {
      wide_q = w.contrasts.evaluate_wide(tree, tip_value, work.contrast_means);
      if (!(wide_q.fraction > 0) || !std::isfinite(wide_q.fraction)) {
        out.status = "non-positive residual quadratic (constant trait)";
        return out;
      }
    } else {
      q = w.contrasts.evaluate(tree, tip_value, work.contrast_means);
    }
    baseline[0] = work.contrast_means[root].reference;
    delta = work.contrast_means[root].shift;
  } else {
    if (work.simulated_offsets.empty())
      mixed_pass<true>(tree, w, X, trait, chunk, baseline, by, work.ey);
    else
      mixed_pass<true, true>(tree, w, X, trait, chunk, baseline, by, work.ey,
        work.simulated_offsets.data());
    delta = work.ey[root] / w.d1_root;
  }
  const ld mean = baseline[0] + delta;
  if (!std::isfinite(delta) || !std::isfinite(mean) ||
      mean > static_cast<ld>(std::numeric_limits<double>::max()) ||
      mean < -static_cast<ld>(std::numeric_limits<double>::max())) {
    out.status = "GLS mean is not finite";
    return out;
  }
  out.gls_mean = static_cast<double>(mean);

  if (!w.stable) {
    work.delta[0] = delta;
    if (work.simulated_offsets.empty())
      residual_pass<true>(tree, w, X, trait, chunk, baseline, work.delta, by, work.dy, work.q);
    else
      residual_pass<true, true>(tree, w, X, trait, chunk, baseline, work.delta, by,
        work.dy, work.q, work.simulated_offsets.data());
    q = work.q[0];
  }
  const ld df = static_cast<ld>(tree.n_tip - (reml ? 1 : 0));
  const ld sig = q / df;
  const bool recover = wide || (w.stable && (!std::isfinite(sig) || sig < fastphylosig::long_double_workspace_min()));
  const ld log_sig = wide ? wide_q.log_value() - std::log(df) : recover ?
    w.contrasts.evaluate<true>(tree, tip_value, work.contrast_means) - std::log(df) :
    sig > 0.0L ? std::log(sig) : -std::numeric_limits<ld>::infinity();
  if (!std::isfinite(log_sig)) {
    out.status = "non-positive residual quadratic (constant trait)";
    return out;
  }
  const ld log_two_pi = std::log(static_cast<ld>(
    6.2831853071795864769252867665590057683943387987502L
  ));
  const ld log_precision = reml ?
    (wide ? -w.contrasts.wide_root_variance.log_value() :
     w.stable && (!std::isfinite(w.d1_root) || w.d1_root == 0) ?
      -std::log(w.contrasts.root_variance) : std::log(w.d1_root)) : 0;
  const ld ll = (recover ? -0.5L * df : -0.5L * q / sig) -
    0.5L * df * log_two_pi -
    0.5L * (df * log_sig + w.logdet + log_precision);
  if (!std::isfinite(ll) ||
      ll < -static_cast<ld>(std::numeric_limits<double>::max()) ||
      ll > static_cast<ld>(std::numeric_limits<double>::max())) {
    out.status = "sigma2 or logLik is not finite";
    return out;
  }
  const int exponent = trait_variance_exponent - tree.branch_scale_exponent;
  out.sigma2 = wide ? static_cast<double>((wide_q / fastphylosig::ScaledMagnitude::from(df)).value(exponent)) :
    recover ? static_cast<double>(std::exp(log_sig + exponent * std::log(2.0L))) :
    lambda_variance_in_units(sig, exponent);
  out.log_lik = static_cast<double>(ll);
  out.valid = true;
  out.status = !std::isfinite(out.sigma2) ? "ok; sigma2 exceeds double range" :
    out.sigma2 == 0 ? "ok; sigma2 underflows double range" : "ok";
  return out;
}

} // namespace

// [[Rcpp::export]]
Rcpp::List fast_lambda_tree_fixed_cpp(
    const Rcpp::List& compiled_tree,
    const Rcpp::NumericMatrix& X,
    const Rcpp::NumericVector& lambda,
    const int trait_chunk = 64,
    const int n_threads = 1) {
  const TreeArrays tree = parse_tree(compiled_tree);
  if (X.nrow() != tree.n_tip) {
    Rcpp::stop("X must have one row per compiled_tree tip (in tip-id order).");
  }
  if (X.ncol() < 1) Rcpp::stop("X must contain at least one trait column.");
  if (lambda.size() < 1) Rcpp::stop("lambda must contain at least one value.");
  if (trait_chunk < 1) Rcpp::stop("trait_chunk must be a positive integer.");
  if (n_threads < 1) Rcpp::stop("n_threads must be a positive integer.");
  (void)n_threads; // The first fixed-surface kernel is deterministic and serial.

  const int p = X.ncol();
  const int n_lambda = lambda.size();
  for (int i = 0; i < tree.n_tip; ++i) {
    for (int j = 0; j < p; ++j) {
      if (!std::isfinite(X(i, j))) {
        Rcpp::stop("X must contain only finite trait values.");
      }
    }
  }

  const double max_lambda = tree.lambda_bound;
  Rcpp::NumericMatrix means(n_lambda, p);
  Rcpp::NumericMatrix sigma2(n_lambda, p);
  Rcpp::NumericMatrix log_lik(n_lambda, p);
  Rcpp::LogicalMatrix valid(n_lambda, p);
  Rcpp::CharacterMatrix status(n_lambda, p);
  Rcpp::LogicalVector lambda_valid(n_lambda);
  Rcpp::CharacterVector lambda_status(n_lambda);
  const double na = NA_REAL;
  std::vector<int> scale_exponents(p, 0);
  std::vector<double> magnitudes(p);
  bool has_scaled_traits = false;
  for (int j = 0; j < p; ++j) {
    scale_exponents[j] = lambda_trait_scale_exponent(X, j, &magnitudes[j]);
    has_scaled_traits = has_scaled_traits || scale_exponents[j] != 0;
  }
  LambdaTraitWorkspace scaled_work(tree.n_total);

  for (int li = 0; li < n_lambda; ++li) {
    const double lam = lambda[li];
    update_weights(tree, lam, max_lambda, scaled_work.weights, scaled_work.weight_scratch);
    const LambdaWeights& w = scaled_work.weights;
    if (!w.ok) {
      lambda_valid[li] = false;
      lambda_status[li] = w.status;
      for (int j = 0; j < p; ++j) {
        means(li, j) = na;
        sigma2(li, j) = na;
        log_lik(li, j) = R_NegInf;
        valid(li, j) = false;
        status(li, j) = w.status;
      }
      continue;
    }

    if (has_scaled_traits || w.stable) {
      bool row_ok = true;
      for (int j = 0; j < p; ++j) {
        const LambdaTraitPoint point = evaluate_lambda_trait(
          tree, X, j, lam, max_lambda, scaled_work, false, &w, scale_exponents[j]);
        means(li, j) = lambda_report_mean(tree, X, j, std::min(lam, max_lambda), 0,
                                         point.gls_mean, magnitudes[j]);
        sigma2(li, j) = point.sigma2;
        log_lik(li, j) = point.log_lik;
        valid(li, j) = point.valid;
        status(li, j) = point.status;
        row_ok = row_ok && point.valid;
      }
      lambda_valid[li] = row_ok;
      lambda_status[li] = row_ok ? "ok" : "one or more traits are undefined";
      continue;
    }
    bool row_ok = true;
    std::string row_status = "ok";
    const int chunk_limit = std::max(1, std::min(trait_chunk, p));
    for (int col0 = 0; col0 < p; col0 += chunk_limit) {
      const int chunk = std::min(chunk_limit, p - col0);
      const std::size_t cells = static_cast<std::size_t>(tree.n_total) *
        static_cast<std::size_t>(chunk);
      std::vector<ld> by(cells, 0.0L);
      std::vector<ld> ey(cells, 0.0L);
      std::vector<ld> baseline(static_cast<std::size_t>(chunk), 0.0L);
      for (int j = 0; j < chunk; ++j) {
        baseline[static_cast<std::size_t>(j)] =
          static_cast<ld>(X(0, col0 + j));
      }
      mixed_pass(tree, w, X, col0, chunk, baseline, by, ey);

      std::vector<ld> delta(static_cast<std::size_t>(chunk), 0.0L);
      for (int j = 0; j < chunk; ++j) {
        const std::size_t root_base = static_cast<std::size_t>(tree.root) *
          static_cast<std::size_t>(chunk);
        const ld cross = ey[root_base + static_cast<std::size_t>(j)];
        const ld d = w.d1_root;
        const ld delta_j = cross / d;
        delta[static_cast<std::size_t>(j)] = delta_j;
        const ld mean = baseline[static_cast<std::size_t>(j)] + delta_j;
        if (!std::isfinite(delta_j) || !std::isfinite(mean) ||
            mean > static_cast<ld>(std::numeric_limits<double>::max()) ||
            mean < -static_cast<ld>(std::numeric_limits<double>::max())) {
          means(li, col0 + j) = na;
          sigma2(li, col0 + j) = na;
          log_lik(li, col0 + j) = R_NegInf;
          valid(li, col0 + j) = false;
          status(li, col0 + j) = "GLS mean is not finite";
          row_ok = false;
          row_status = "one or more traits are undefined";
        } else {
          means(li, col0 + j) = lambda_report_mean(tree, X, col0 + j, std::min(lam, max_lambda),
                                                   0, static_cast<double>(mean), magnitudes[col0 + j]);
        }
      }

      std::vector<ld> dy(cells, 0.0L);
      std::vector<ld> q_root;
      residual_pass(tree, w, X, col0, chunk, baseline, delta, by, dy, q_root);
      const ld log_two_pi = std::log(static_cast<ld>(
        6.2831853071795864769252867665590057683943387987502L
      ));
      for (int j = 0; j < chunk; ++j) {
        if (!std::isfinite(delta[static_cast<std::size_t>(j)])) continue;
        const ld q = q_root[static_cast<std::size_t>(j)];
        const ld sig = q / static_cast<ld>(tree.n_tip);
        const bool q_ok = std::isfinite(q) && q > 0.0L &&
          std::isfinite(sig) && sig > 0.0L;
        if (!q_ok) {
          sigma2(li, col0 + j) = na;
          log_lik(li, col0 + j) = R_NegInf;
          valid(li, col0 + j) = false;
          status(li, col0 + j) = "non-positive residual quadratic (constant trait)";
          row_ok = false;
          row_status = "one or more traits are undefined";
          continue;
        }
        const ld log_sig = std::log(sig);
        const ld ll = -0.5L * q / sig -
          0.5L * static_cast<ld>(tree.n_tip) * log_two_pi -
          0.5L * (static_cast<ld>(tree.n_tip) * log_sig + w.logdet);
        if (!std::isfinite(ll) ||
            ll < -static_cast<ld>(std::numeric_limits<double>::max()) ||
            ll > static_cast<ld>(std::numeric_limits<double>::max())) {
          sigma2(li, col0 + j) = na;
          log_lik(li, col0 + j) = R_NegInf;
          valid(li, col0 + j) = false;
          status(li, col0 + j) = "sigma2 or logLik is not finite";
          row_ok = false;
          row_status = "one or more traits are undefined";
          continue;
        }
        sigma2(li, col0 + j) = lambda_variance_in_units(sig, -tree.branch_scale_exponent);
        log_lik(li, col0 + j) = static_cast<double>(ll);
        valid(li, col0 + j) = true;
        status(li, col0 + j) = !std::isfinite(sigma2(li, col0 + j)) ?
          "ok; sigma2 exceeds double range" : sigma2(li, col0 + j) == 0 ?
          "ok; sigma2 underflows double range" : "ok";
      }
    }
    lambda_valid[li] = row_ok;
    lambda_status[li] = row_status;
  }

  return Rcpp::List::create(
    Rcpp::Named("lambda") = lambda,
    Rcpp::Named("gls_mean") = means,
    Rcpp::Named("sigma2") = sigma2,
    Rcpp::Named("logLik") = log_lik,
    Rcpp::Named("valid") = valid,
    Rcpp::Named("status") = status,
    Rcpp::Named("lambda_valid") = lambda_valid,
    Rcpp::Named("lambda_status") = lambda_status,
    Rcpp::Named("max_lambda") = max_lambda
  );
}

// Cache scalar fixed-surface evaluations by (lambda, trait).  Brent searches
// each trait independently, so evaluating all traits at every candidate would
// introduce an avoidable O(p^2) factor.
class LambdaTraitCache {
 public:
  LambdaTraitCache(const TreeArrays& tree,
                     const Rcpp::NumericMatrix& X,
                     const double max_lambda,
                     const int trait_chunk,
                     const int n_threads)
    : tree_(tree), X_(X), max_lambda_(max_lambda),
      trait_chunk_(trait_chunk), n_threads_(n_threads), work_(tree.n_total),
      scale_exponents_(X.ncol(), 0), magnitudes_(X.ncol()) {
    for (int j = 0; j < X.ncol(); ++j)
      scale_exponents_[j] = lambda_trait_scale_exponent(X, j, &magnitudes_[j]);
    // Scalar optimizer evaluations do not use chunking or OpenMP yet; retain
    // the controls in the cache so the public signature stays aligned with
    // the fixed batch kernel while keeping this first optimizer deterministic.
  }

  double magnitude(int trait) const { return magnitudes_[trait]; }
  int scale_exponent(int trait) const { return scale_exponents_[trait]; }

  void prime_common_grid(const std::vector<double>& grid) {
    if (X_.ncol() < 2) return;
    for (std::size_t i = 0; i < grid.size(); ++i) {
      const double lambda = grid[i];
      update_weights(tree_, lambda, max_lambda_, work_.weights, work_.weight_scratch);
      weights_lambda_ = lambda;
      for (int j = 0; j < X_.ncol(); ++j) {
        const LambdaTraitPoint point = evaluate_lambda_trait(
          tree_, X_, j, lambda, max_lambda_, work_, false, &work_.weights, scale_exponents_[j]);
        cache_.insert(std::make_pair(std::make_pair(lambda, j), point));
      }
    }
  }
  const LambdaTraitPoint& eval(const double lambda, const int trait) {
    const std::pair<double, int> key(lambda, trait);
    std::map<std::pair<double, int>, LambdaTraitPoint>::const_iterator hit =
      cache_.find(key);
    if (hit != cache_.end()) return hit->second;

    if (weights_lambda_ != lambda) {
      update_weights(tree_, lambda, max_lambda_, work_.weights, work_.weight_scratch);
      weights_lambda_ = lambda;
    }
    const LambdaTraitPoint point = evaluate_lambda_trait(
      tree_, X_, trait, lambda, max_lambda_, work_, false, &work_.weights, scale_exponents_[trait]
    );
    const std::pair<
      std::map<std::pair<double, int>, LambdaTraitPoint>::iterator, bool
    > put = cache_.insert(std::make_pair(key, point));
    return put.first->second;
  }

 private:
  const TreeArrays& tree_;
  const Rcpp::NumericMatrix& X_;
  double max_lambda_;
  int trait_chunk_;
  int n_threads_;
  LambdaTraitWorkspace work_;
  double weights_lambda_ = std::numeric_limits<double>::quiet_NaN();
  std::vector<int> scale_exponents_;
  std::vector<double> magnitudes_;
  std::map<std::pair<double, int>, LambdaTraitPoint> cache_;
};

LambdaTraitPoint evaluate_lambda_gap(const TreeArrays& tree, const Rcpp::NumericMatrix& X,
    int trait, ld offset, ld gap, LambdaTraitWorkspace& work, bool reml, int scale_exponent) {
  update_lambda_gap(tree, offset, gap, work.weights);
  return evaluate_lambda_trait(tree, X, trait, 0, tree.lambda_bound, work,
    reml, &work.weights, scale_exponent);
}

// Brent's bounded maximizer, written in the same tolerance regime as
// stats::optimize().  The implementation minimizes -logLik; +Inf denotes an
// invalid fixed-surface evaluation and is never selected as an optimum.
static double brent_minimize_value(const double lower,
                      const double upper,
                      const double tol,
                      const std::function<double(double)>& objective,
                      double* minimum_value) {
  const double cgold = 0.3819660112501051518;
  const double sqrt_eps = std::sqrt(std::numeric_limits<double>::epsilon());
  const int max_iter = 1000;
  double a = lower;
  double b = upper;
  double x = a + cgold * (b - a);
  double w = x;
  double v = x;
  double fx = objective(x);
  double fw = fx;
  double fv = fx;
  double d = 0.0;
  double e = 0.0;

  for (int iter = 0; iter < max_iter; ++iter) {
    const double xm = 0.5 * a + 0.5 * b;
    // This is R's Brent_fmin stopping scale (src/library/stats/src/optimize.c):
    // relative sqrt(eps) term plus one third of the user tolerance.  Using
    // tol*abs(x) here is subtly different near a boundary and shifts lambda
    // estimates by several 1e-5 for phytools' default tolerance.
    const double tol1 = sqrt_eps * std::abs(x) + tol / 3.0;
    const double tol2 = 2.0 * tol1;
    if (std::abs(x - xm) <= tol2 - 0.5 * (b - a)) break;

    bool parabolic = false;
    if (std::abs(e) > tol1 && std::isfinite(fx) &&
        std::isfinite(fw) && std::isfinite(fv)) {
      const double r = (x - w) * (fx - fv);
      const double q = (x - v) * (fx - fw);
      double p = (x - v) * q - (x - w) * r;
      double q2 = 2.0 * (q - r);
      if (q2 > 0.0) p = -p;
      q2 = std::abs(q2);
      const double etemp = e;
      e = d;
      if (q2 > 0.0 && std::abs(p) <
          std::abs(0.5 * q2 * etemp) &&
          p > q2 * (a - x) && p < q2 * (b - x)) {
        d = p / q2;
        const double u = x + d;
        if (u - a < tol2 || b - u < tol2) {
          d = (xm >= x ? tol1 : -tol1);
        }
        parabolic = true;
      }
    }
    if (!parabolic) {
      e = (x >= xm) ? (a - x) : (b - x);
      d = cgold * e;
    }
    const double u = x + (std::abs(d) >= tol1 ? d :
                           (d >= 0.0 ? tol1 : -tol1));
    const double fu = objective(u);
    if (fu <= fx) {
      if (u >= x) a = x; else b = x;
      v = w; fv = fw;
      w = x; fw = fx;
      x = u; fx = fu;
    } else {
      if (u < x) a = u; else b = u;
      if (fu <= fw || w == x) {
        v = w; fv = fw;
        w = u; fw = fu;
      } else if (fu <= fv || v == x || v == w) {
        v = u; fv = fu;
      }
    }
  }
  if (minimum_value) *minimum_value = fx;
  return x;
}

// Preserve the shared four-argument entry point for all existing callers.
double brent_minimize(const double lower, const double upper, const double tol,
                      const std::function<double(double)>& objective) {
  return brent_minimize_value(lower, upper, tol, objective, nullptr);
}

std::vector<double> lambda_search_grid(const double upper) {
  std::vector<double> grid;
  for (int k = 0; k <= 64; ++k) grid.push_back(upper * (static_cast<double>(k) / 64.0));
  for (int k = 7; k <= 40; ++k) {
    const double offset = std::ldexp(upper, -k);
    grid.push_back(offset);
    grid.push_back(upper - offset);
  }
  std::sort(grid.begin(), grid.end());
  grid.erase(std::unique(grid.begin(), grid.end()), grid.end());
  return grid;
}

// Shared by observed fits and bootstrap refits so the estimator is identical.
double lambda_global_minimize(const std::vector<double>& grid, const double tol,
    const std::function<double(double)>& objective, double* minimum_value) {
  // Profile likelihoods can have multiple modes. Scan for separate basins,
  // refine each, and compare endpoints (invalid endpoints remain +Inf).
  std::vector<double> values(grid.size());
  double candidate = 0.0;
  double best_value = std::numeric_limits<double>::infinity();
  for (std::size_t k = 0; k < grid.size(); ++k) {
    values[k] = objective(grid[k]);
    if (values[k] < best_value) {
      best_value = values[k];
      candidate = grid[k];
    }
  }
  for (std::size_t k = 1; k + 1 < grid.size(); ++k) {
    if (std::isfinite(values[k]) && values[k] <= values[k - 1] &&
        values[k] <= values[k + 1] &&
        (values[k] < values[k - 1] || values[k] < values[k + 1])) {
      double refined_value;
      const double lower = grid[k - 1], upper = grid[k + 1];
      double refined = brent_minimize_value(lower, upper, tol, objective, &refined_value);
      // Geometrically spaced knots can bracket a sharp peak on a parameter
      // scale smaller than the ordinary Brent tolerance. Search this local
      // interval in unit coordinates, retaining the usual fit for negligible
      // likelihood changes. The same rule applies to observed and null fits.
      if (grid.back() - grid[k] <= std::ldexp(grid.back(), -7)) {
        const double coarse = std::min(refined_value, values[k]);
        const double flank = std::max(values[k - 1], values[k + 1]);
        if (flank - coarse > 1e-5) {
          const double width = upper - lower;
          const auto at = [&](double unit) { return std::fma(unit, width, lower); };
          double local_value;
          const double local = brent_minimize_value(0, 1, 1e-7,
            [&](double unit) { return objective(at(unit)); }, &local_value);
          const double material_gain = 1e-6 + 64 * std::numeric_limits<double>::epsilon() *
            std::abs(coarse);
          if (local_value < coarse - material_gain) {
            refined = at(local);
            refined_value = local_value;
          }
        }
      }
      if (refined_value < best_value) {
        candidate = refined;
        best_value = refined_value;
      }
    }
  }
  if (minimum_value) *minimum_value = best_value;
  return candidate;
}

bool near_lambda_boundary(double candidate, double upper) {
  return candidate >= upper - std::ldexp(upper, -21);
}

// A search in lambda itself cannot resolve a sharp finite peak immediately
// below a singular endpoint. Probe multiplicative gaps, then refine in the
// best bracket. The ordinary fit is retained whenever it has higher likelihood.
template<class Objective>
ld refine_lambda_gap(double upper, double current, const Objective& objective) {
  const double spacing = std::log(4.0);
  double best_log_gap = std::log(upper) - 19 * std::log(2.0);
  double best = std::numeric_limits<double>::infinity();
  int misses = 0;
  for (double z = best_log_gap; misses < 6; z -= spacing) {
    const ld gap = std::exp(static_cast<ld>(z));
    if (gap == 0) break;
    const double value = objective(gap);
    if (value < best) {
      best = value;
      best_log_gap = z;
      misses = 0;
    } else {
      ++misses;
    }
  }
  if (!std::isfinite(best)) return 0;
  double refined;
  const double log_gap = brent_minimize_value(best_log_gap - spacing,
    best_log_gap + spacing, 1e-9, [&](double z) {
      const ld gap = std::exp(static_cast<ld>(z));
      return gap > 0 ? objective(gap) : std::numeric_limits<double>::infinity();
    }, &refined);
  if (refined < best) {
    best = refined;
    best_log_gap = log_gap;
  }
  return best < current ? std::exp(static_cast<ld>(best_log_gap)) : 0;
}

ld refine_lambda_trait_gap(const TreeArrays& tree, const Rcpp::NumericMatrix& X,
    int trait, double current, int scale_exponent, LambdaTraitWorkspace& work) {
  return refine_lambda_gap(tree.lambda_bound, current, [&](ld gap) {
    const LambdaTraitPoint point = evaluate_lambda_gap(tree, X, trait,
      tree.terminal_bound_offset, gap, work, false, scale_exponent);
    return point.valid ? -point.log_lik : std::numeric_limits<double>::infinity();
  });
}

double lambda_from_gap(ld offset, ld gap) {
  return static_cast<double>(1 + (offset - gap));
}

double chi_square1_upper_tail(const double statistic) {
  if (!std::isfinite(statistic) || statistic < 0.0) return NA_REAL;
  return std::erfc(std::sqrt(0.5 * statistic));
}

// [[Rcpp::export]]
Rcpp::List fast_lambda_tree_optimize_cpp(
    const Rcpp::List& compiled_tree,
    const Rcpp::NumericMatrix& X,
    SEXP max_lambda = R_NilValue,
    const bool test = true,
    const bool profile = false,
    const int profile_points = 101,
    const int trait_chunk = 64,
    const int n_threads = 1,
    const double tol = 0.0001220703125) {
  const TreeArrays tree = parse_tree(compiled_tree);
  if (X.nrow() != tree.n_tip) {
    Rcpp::stop("X must have one row per compiled_tree tip (in tip-id order).");
  }
  if (X.ncol() < 1) Rcpp::stop("X must contain at least one trait column.");
  if (trait_chunk < 1) Rcpp::stop("trait_chunk must be a positive integer.");
  if (n_threads < 1) Rcpp::stop("n_threads must be a positive integer.");
  if (!std::isfinite(tol) || tol <= 0.0) {
    Rcpp::stop("tol must be finite and positive.");
  }
  if (profile && profile_points < 2) {
    Rcpp::stop("profile_points must be at least two when profile is TRUE.");
  }
  for (int i = 0; i < tree.n_tip; ++i) {
    for (int j = 0; j < X.ncol(); ++j) {
      if (!std::isfinite(X(i, j))) {
        Rcpp::stop("X must contain only finite trait values.");
      }
    }
  }

  const double tree_max_lambda = tree.lambda_bound;
  double upper = tree_max_lambda;
  bool reaches_boundary = true;
  if (max_lambda != R_NilValue) {
    if (Rf_xlength(max_lambda) != 1 ||
        (TYPEOF(max_lambda) != INTSXP && TYPEOF(max_lambda) != REALSXP)) {
      Rcpp::stop("max_lambda must be NULL or a single numeric value.");
    }
    const double requested = TYPEOF(max_lambda) == INTSXP
      ? static_cast<double>(INTEGER(max_lambda)[0])
      : REAL(max_lambda)[0];
    if (!std::isfinite(requested) || requested <= 0.0) {
      Rcpp::stop("max_lambda must be finite and positive.");
    }
    const double boundary_tol = 256.0 * std::numeric_limits<double>::epsilon() *
      std::max(1.0, std::abs(tree_max_lambda));
    if (requested > tree_max_lambda + boundary_tol) {
      Rcpp::stop("max_lambda exceeds the phytools tree boundary.");
    }
    upper = std::min(requested, tree_max_lambda);
    // An explicit cap at 1 can exclude a geometric boundary that rounds to 1.
    reaches_boundary = upper == tree_max_lambda &&
      (requested != 1 || !tree.positive_terminal_bound_offset);
  }
  if (!(upper > 0.0)) {
    Rcpp::stop("the lambda optimization interval is not finite and positive.");
  }

  const int p = X.ncol();
  const bool unavailable_bound = !std::isfinite(upper);
  const std::vector<double> search_grid = unavailable_bound ?
    std::vector<double>() : lambda_search_grid(upper);
  LambdaTraitCache cache(tree, X, upper, trait_chunk, n_threads);
  if (!unavailable_bound && tree.lambda_identifiable) cache.prime_common_grid(search_grid);

  Rcpp::NumericVector lambda_hat(p, NA_REAL);
  Rcpp::NumericVector log_lik_hat(p, R_NegInf);
  Rcpp::NumericVector means(p, NA_REAL);
  Rcpp::NumericVector scales(p, NA_REAL);
  Rcpp::NumericVector log_lik_zero(p, R_NegInf);
  Rcpp::NumericVector lr(p, NA_REAL);
  Rcpp::NumericVector p_value(p, NA_REAL);
  Rcpp::LogicalVector valid(p, false);
  Rcpp::CharacterVector status(p, unavailable_bound ? "unrepresentable_lambda_bound" : "");
  std::vector<ld> profile_gap(profile && !unavailable_bound ? p : 0, 0);

  for (int j = 0; j < p && !unavailable_bound; ++j) {
    const LambdaTraitPoint& at_zero = cache.eval(0.0, j);
    log_lik_zero[j] = at_zero.log_lik;
    if (at_zero.valid && !tree.lambda_identifiable) {
      status[j] = "unidentifiable";
      log_lik_hat[j] = at_zero.log_lik;
      means[j] = lambda_report_mean(tree, X, j, 0, 0, at_zero.gls_mean, cache.magnitude(j));
      scales[j] = at_zero.sigma2;
      continue;
    }
    if (at_zero.valid && reaches_boundary && lambda_unbounded(tree, upper, X, j)) {
      status[j] = "unbounded_likelihood";
      log_lik_hat[j] = R_PosInf;
      continue;
    }
    const std::function<double(double)> objective =
      [&cache, j](const double x) {
        const LambdaTraitPoint& point = cache.eval(x, j);
        const double value = point.log_lik;
        return std::isfinite(value) && point.valid ? -value :
          std::numeric_limits<double>::infinity();
      };

    double candidate = lambda_global_minimize(search_grid, tol, objective, nullptr);

    if (!std::isfinite(candidate)) {
      status[j] = "lambda likelihood is undefined on this trait/tree";
      continue;
    }
    LambdaTraitPoint best = cache.eval(candidate, j);
    ld gap = 0;
    if (reaches_boundary && !tree.boundary_ties.empty() &&
        best.valid && near_lambda_boundary(candidate, upper)) {
      const int exponent = cache.scale_exponent(j);
      LambdaTraitWorkspace work(tree.n_total);
      gap = refine_lambda_trait_gap(tree, X, j, -best.log_lik, exponent, work);
      if (gap > 0) {
        best = evaluate_lambda_gap(tree, X, j, tree.terminal_bound_offset, gap, work, false, exponent);
        candidate = lambda_from_gap(tree.terminal_bound_offset, gap);
        if (profile) profile_gap[j] = gap;
      }
    }
    means[j] = lambda_report_mean(tree, X, j, candidate, gap, best.gls_mean, cache.magnitude(j));
    if (!best.valid || !std::isfinite(best.log_lik)) {
      status[j] = "lambda likelihood is undefined on this trait/tree";
      continue;
    }
    lambda_hat[j] = candidate;
    log_lik_hat[j] = best.log_lik;
    scales[j] = best.sigma2;
    valid[j] = true;
    status[j] = best.status;
    if (test && std::isfinite(log_lik_zero[j])) {
      const double statistic = std::max(0.0,
        2.0 * (log_lik_hat[j] - log_lik_zero[j]));
      lr[j] = statistic;
      p_value[j] = chi_square1_upper_tail(statistic);
    }
  }

  Rcpp::RObject profile_obj = R_NilValue;
  Rcpp::RObject profile_lambda_obj = R_NilValue;
  Rcpp::RObject profile_log_lik_obj = R_NilValue;
  Rcpp::RObject profile_local_obj = R_NilValue;
  if (profile && !unavailable_bound) {
    // Reuse already evaluated search knots, including geometric boundary probes.
    // A coarse regular profile can otherwise bridge a narrow excluded gap.
    std::vector<double> grid = search_grid;
    grid.reserve(grid.size() + static_cast<std::size_t>(profile_points) +
                static_cast<std::size_t>(p) + 3U);
    const double steps = profile_points - 1;
    for (int i = 0; i < profile_points; ++i) {
      const double numerator = upper * static_cast<double>(i);
      grid.push_back(std::isfinite(numerator) ? numerator / steps :
        upper * (static_cast<double>(i) / steps));
    }
    if (upper >= 1.0) grid.push_back(1.0);
    grid.push_back(0.0);
    grid.push_back(upper);
    for (int j = 0; j < p; ++j) {
      if (std::isfinite(lambda_hat[j])) grid.push_back(lambda_hat[j]);
    }
    std::sort(grid.begin(), grid.end());
    std::vector<double> unique_grid;
    unique_grid.reserve(grid.size());
    for (std::size_t i = 0; i < grid.size(); ++i) {
      if (unique_grid.empty() ||
          grid[i] != unique_grid.back()) unique_grid.push_back(grid[i]);
    }
    Rcpp::NumericVector profile_lambda(unique_grid.size());
    Rcpp::NumericMatrix profile_log_lik(
      static_cast<int>(unique_grid.size()), p
    );
    for (std::size_t i = 0; i < unique_grid.size(); ++i) {
      profile_lambda[static_cast<R_xlen_t>(i)] = unique_grid[i];
      for (int j = 0; j < p; ++j) {
        const double at = unique_grid[i];
        if ((at == upper && log_lik_hat[j] == R_PosInf) || (profile_gap[j] > 0 && at == lambda_hat[j]))
          profile_log_lik(static_cast<int>(i), j) = log_lik_hat[j];
        else
          profile_log_lik(static_cast<int>(i), j) = cache.eval(at, j).log_lik;
      }
    }
    Rcpp::List profile_list = Rcpp::List::create(
      Rcpp::Named("lambda") = profile_lambda,
      Rcpp::Named("logLik") = profile_log_lik
    );
    profile_obj = profile_list;
    profile_lambda_obj = profile_lambda;
    profile_log_lik_obj = profile_log_lik;
    if (std::any_of(profile_gap.begin(), profile_gap.end(), [](ld gap) { return gap > 0; })) {
      Rcpp::List local(p);
      for (int j = 0; j < p; ++j) {
        if (profile_gap[j] == 0) continue;
        // Bracket LR crossings on both sides without expanding the common grid.
        std::vector<double> points{std::nextafter(upper, 0.0)};
        for (int k = -8; k <= 8; ++k) {
          const double at = lambda_from_gap(tree.terminal_bound_offset, std::ldexp(profile_gap[j], k));
          if (at >= 0 && at <= upper) points.push_back(at);
        }
        std::sort(points.begin(), points.end());
        points.erase(std::unique(points.begin(), points.end()), points.end());
        std::vector<double> x, likelihood;
        for (double at : points) if (!std::binary_search(unique_grid.begin(), unique_grid.end(), at)) {
          x.push_back(at);
          likelihood.push_back(cache.eval(at, j).log_lik);
        }
        local[j] = Rcpp::DataFrame::create(Rcpp::Named("lambda") = x, Rcpp::Named("logL") = likelihood);
      }
      profile_local_obj = local;
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("lambda") = lambda_hat,
    Rcpp::Named("lambda_hat") = lambda_hat,
    Rcpp::Named("logLik") = log_lik_hat,
    Rcpp::Named("logL") = log_lik_hat,
    Rcpp::Named("gls_mean") = means,
    Rcpp::Named("sigma2") = scales,
    Rcpp::Named("logLik0") = log_lik_zero,
    Rcpp::Named("logL0") = log_lik_zero,
    Rcpp::Named("LR") = lr,
    Rcpp::Named("P") = p_value,
    Rcpp::Named("valid") = valid,
    Rcpp::Named("status") = status,
    Rcpp::Named("max_lambda") = upper,
    Rcpp::Named("profile") = profile_obj,
    Rcpp::Named("profile_lambda") = profile_lambda_obj,
    Rcpp::Named("profile_logLik") = profile_log_lik_obj,
    Rcpp::Named("profile_local") = profile_local_obj
  );
}

// Fit one shared lambda with crown-specific means and diffusion variances.
// The statistic is SD of the local lambda estimator used for observed fits.
// Profiling and bootstrap simulation reuse the linear tree evaluator above.
// [[Rcpp::export]]
Rcpp::List heterogeneity_lambda_calibrate_cpp(const Rcpp::List& compiled,
    const Rcpp::List& data, const double observed, const int nsim,
    const bool keep_null, const bool reml = false,
    const double lambda_fixed = NA_REAL) {
  const int n = compiled.size();
  if (n < 2 || data.size() != n || nsim < 2 || !std::isfinite(observed))
    Rcpp::stop("invalid lambda heterogeneity dimensions");
  std::vector<TreeArrays> trees;
  std::vector<Rcpp::NumericMatrix> values;
  std::vector<double> bounds;
  std::vector<std::vector<double> > search_grids;
  std::vector<int> scale_exponents;
  std::vector<LambdaTraitWorkspace> work;
  work.reserve(n);
  double common_bound = std::numeric_limits<double>::infinity();
  ld common_offset = std::numeric_limits<ld>::infinity();
  for (int i = 0; i < n; ++i) {
    trees.push_back(parse_tree(compiled[i]));
    work.emplace_back(trees.back().n_total);
    const Rcpp::NumericVector x = data[i];
    if (x.size() != trees.back().n_tip) Rcpp::stop("incompatible lambda crown data");
    Rcpp::NumericMatrix y(x.size(), 1);
    for (int k = 0; k < x.size(); ++k) {
      if (!std::isfinite(x[k])) Rcpp::stop("lambda crown data must be finite");
      y(k, 0) = x[k];
    }
    values.push_back(y);
    scale_exponents.push_back(lambda_trait_scale_exponent(y, 0));
    bounds.push_back(trees.back().lambda_bound);
    if (!std::isfinite(bounds.back()) || !trees.back().lambda_identifiable ||
        lambda_unbounded(trees.back(), bounds.back(), y, 0))
      Rcpp::stop("lambda calibration requires a finite estimate in every crown");
    search_grids.push_back(lambda_search_grid(bounds.back()));
    common_bound = std::min(common_bound, bounds.back());
    common_offset = std::min(common_offset, trees.back().terminal_bound_offset);
  }
  const std::function<double(double)> pooled = [&](double lambda) {
    long double sum = 0;
    for (int i = 0; i < n; ++i) {
      const LambdaTraitPoint point = evaluate_lambda_trait(trees[i], values[i], 0, lambda, bounds[i], work[i], reml, nullptr, scale_exponents[i]);
      if (!point.valid) return std::numeric_limits<double>::infinity();
      sum -= point.log_lik;
    }
    return static_cast<double>(sum);
  };
  double best;
  double common;
  ld common_gap = 0;
  if (!R_IsNA(lambda_fixed)) {
    if (!std::isfinite(lambda_fixed) || lambda_fixed < 0 || lambda_fixed > common_bound)
      Rcpp::stop("fixed reference lambda is outside the common domain");
    common = lambda_fixed; best = pooled(common);
  } else {
    common = lambda_global_minimize(lambda_search_grid(common_bound), 1e-7, pooled, &best);
    if (std::isfinite(best) && near_lambda_boundary(common, common_bound) &&
        std::any_of(trees.begin(), trees.end(), [&](const TreeArrays& tree) {
          return tree.terminal_bound_offset == common_offset && !tree.boundary_ties.empty();
        })) {
      const auto pooled_gap = [&](ld gap) {
        ld sum = 0;
        for (int i = 0; i < n; ++i) {
          const LambdaTraitPoint point = evaluate_lambda_gap(trees[i], values[i], 0,
            common_offset, gap, work[i], reml, scale_exponents[i]);
          if (!point.valid) return std::numeric_limits<double>::infinity();
          sum -= point.log_lik;
        }
        return static_cast<double>(sum);
      };
      common_gap = refine_lambda_gap(common_bound, best, pooled_gap);
      if (common_gap > 0) {
        best = pooled_gap(common_gap);
        common = lambda_from_gap(common_offset, common_gap);
      }
    }
  }
  std::vector<double> draws(nsim, NA_REAL), estimates(n);
  if (std::isfinite(best)) {
    // Fixed branch standard deviations and one state buffer per crown.
    // Draw order remains replicate -> crown -> preorder, including zero edges.
    std::vector<std::vector<double> > state(n), branch_sd(n);
    // Grid weights depend only on crown geometry and floating-point controls.
    // Budget retained weights across crowns. Brent never needs an unbounded cache.
    using GridSlot = std::optional<LambdaWeights>;
    std::vector<std::vector<GridSlot>> grid_cache(n);
    std::size_t remaining = 32 * 1024 * 1024;
    constexpr std::size_t bytes_per_node = 3 * sizeof(ld) + 1;
    fastphylosig::FPControls cache_controls{};
    const bool can_cache = fastphylosig::read_fp_controls(cache_controls);
    for (int i = 0; i < n; ++i) {
      const TreeArrays& tree = trees[i];
      state[i].assign(tree.n_total, 0.0); branch_sd[i].resize(tree.n_total);
      if (can_cache && static_cast<std::size_t>(tree.n_total) <= remaining / bytes_per_node) {
        // Each slot stores either edge/cross/factor arrays or edge and contrasts.
        const std::size_t bytes_per_slot = sizeof(GridSlot) + 128 + tree.n_total * bytes_per_node;
        const std::size_t slots = std::min(search_grids[i].size(), remaining / bytes_per_slot);
        grid_cache[i].resize(slots);
        remaining -= slots * bytes_per_slot;
      }
      if (!tree.boundary_ties.empty())
        work[i].simulated_tips.resize(tree.n_tip);
      for (int node : tree.preorder) if (node != tree.root) {
        if (tree.wide_branches) {
          const auto variance = common_gap > 0 ? lambda_wide_variance(tree, node,
            1 + (common_offset - common_gap), common_offset, common_gap, true) :
            lambda_wide_variance(tree, node, common);
          if (!std::isfinite(variance.fraction) || variance.fraction < 0)
            Rcpp::stop("invalid fitted lambda branch variance");
          branch_sd[i][node] = static_cast<double>(variance.sqrt_value());
          continue;
        }
        if (common_gap > 0) {
          const ld variance = lambda_gap_variance(tree, node, common_offset, common_gap);
          if (!std::isfinite(variance) || variance < 0) Rcpp::stop("invalid fitted lambda branch variance");
          branch_sd[i][node] = static_cast<double>(std::sqrt(variance));
          continue;
        }
        double variance = node < tree.n_tip ?
          common * tree.branch[node] + (1-common) * tree.root_distance[node] :
          common * tree.branch[node];
        if (node < tree.n_tip && common > 1 &&
            variance <= 1e-8 * tree.root_distance[tree.parent[node]])
          variance = static_cast<double>(lambda_edge_variance(tree, node, common));
        if (!std::isfinite(variance) || variance < 0) Rcpp::stop("invalid fitted lambda branch variance");
        branch_sd[i][node] = std::sqrt(variance);
      }
    }
    for (int b = 0; b < nsim; ++b) {
      if (b % 16 == 0) Rcpp::checkUserInterrupt();
      for (int i = 0; i < n; ++i) {
        const TreeArrays& tree = trees[i];
        auto& workspace = work[i];
        const bool retain_increments = !workspace.simulated_tips.empty();
        for (int node : tree.preorder) if (node != tree.root) {
          const double parent_value = state[i][tree.parent[node]];
          const double increment = R::rnorm(0, 1) * branch_sd[i][node];
          state[i][node] = parent_value + increment;
          if (retain_increments && node < tree.n_tip)
            workspace.simulated_tips[node] = {parent_value, increment};
        }
        for (int tip = 0; tip < tree.n_tip; ++tip) values[i](tip, 0) = state[i][tip];
        // Rounded tip values can tie at any common parameter. At the local
        // singular endpoint, these pairs share an ancestor value, so the
        // retained terminal increments distinguish numerical and genuine ties.
        bool tied = retain_increments, recovered = false;
        for (const auto& pair : tree.boundary_ties) {
          if (values[i](pair.first, 0) != values[i](pair.second, 0)) {
            tied = false;
          } else if (workspace.simulated_tips[pair.first].shift !=
                     workspace.simulated_tips[pair.second].shift) {
            recovered = true;
          }
        }
        workspace.use_simulated_tips = (retain_increments && common_gap > 0) || recovered;
        if (tied && !recovered) {
          estimates[i] = NA_REAL;
          continue;
        }
        // The optimizer changes the covariance weights, not this draw's
        // original tip offsets. Both pruning passes use the same subtraction.
        workspace.simulated_offsets.resize(tree.n_tip);
        const ld tip_baseline = values[i](0, 0);
        for (int tip = 0; tip < tree.n_tip; ++tip)
          workspace.simulated_offsets[tip] = static_cast<ld>(values[i](tip, 0)) - tip_baseline;
        const auto& grid = search_grids[i];
        auto& cache = grid_cache[i];
        fastphylosig::FPControls current_controls{};
        const bool use_cache = !cache.empty() && fastphylosig::read_fp_controls(current_controls) &&
          current_controls == cache_controls;
        const std::function<double(double)> objective = [&](double lambda) {
          const LambdaWeights* weights = nullptr;
          if (use_cache) {
            const auto end = grid.begin() + cache.size();
            const auto where = std::lower_bound(grid.begin(), end, lambda);
            if (where != end && *where == lambda) {
              auto& slot = cache[where - grid.begin()];
              if (!slot) {
                slot.emplace();
                update_weights(tree, lambda, bounds[i], *slot, workspace.weight_scratch);
              }
              weights = &*slot;
            }
          }
          const LambdaTraitPoint point = evaluate_lambda_trait(tree, values[i], 0,
            lambda, bounds[i], workspace, false, weights);
          return point.valid ? -point.log_lik : std::numeric_limits<double>::infinity();
        };
        double minimum_value;
        double candidate = lambda_global_minimize(grid, 0.0001220703125,
          objective, &minimum_value);
        if (!std::isfinite(minimum_value)) {
          estimates[i] = NA_REAL;
          continue;
        }
        if (!tree.boundary_ties.empty() && near_lambda_boundary(candidate, bounds[i])) {
          const ld gap = refine_lambda_trait_gap(tree, values[i], 0, minimum_value, 0, work[i]);
          if (gap > 0) candidate = lambda_from_gap(tree.terminal_bound_offset, gap);
        }
        estimates[i] = candidate;
      }
      draws[b] = fastphylosig::hetero_sd(estimates);
    }
  }
  // Boundary estimates give dispersion a point mass. R's observed SD and
  // the native simulated SD can round the same dispersion differently.
  Rcpp::List out = fastphylosig::hetero_bootstrap_summary(draws, observed, keep_null,
    /*include_roundoff_ties=*/true);
  out["lambda_common"] = std::isfinite(best) ? common : NA_REAL;
  out["null_logLik"] = std::isfinite(best) ? -best : NA_REAL;
  out["reference_fit"] = reml ? "REML" : "ML";
  return out;
}
