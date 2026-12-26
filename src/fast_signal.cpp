// Fast numerical kernels for phytools-compatible phylosig calculations.
//
// K and lambda keep the same statistical targets as phytools::phylosig().
// Dense inverse matrices are avoided where possible: Cholesky triangular solves
// evaluate the same C^{-1} GLS means and quadratic forms more cheaply.

#include <RcppArmadillo.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cfenv>
#include <limits>
#include <stdexcept>
#include <vector>
#include <unordered_map>

#include "numeric_utils.h"
#include "ace_exponent_cache.h"
#include "d_kernels.h"
#include "d_brownian.h"
#include "bounded_optimize.h"
#include "heterogeneity_bounds.h"
#include "tree_core.h"

#ifdef _OPENMP
#include <omp.h>
#endif

// [[Rcpp::depends(RcppArmadillo)]]

namespace {

struct PruningLayout {
  int n_total, root;
  bool polytomy;
};

PruningLayout pruning_layout(const Rcpp::IntegerMatrix& edge, const int n_tip);

int effective_threads(const int n_threads) {
#ifdef _OPENMP
  return n_threads > 1 ? n_threads : 1;
#else
  return 1;
#endif
}

arma::vec chol_solve_upper(const arma::mat& cholC, const arma::vec& b) {
  const arma::vec y = arma::solve(arma::trimatl(cholC.t()), b);
  return arma::solve(arma::trimatu(cholC), y);
}

double chol_quad_upper(const arma::mat& cholC, const arma::vec& x) {
  const arma::vec z = arma::solve(arma::trimatl(cholC.t()), x);
  return arma::dot(z, z);
}

arma::vec k_stats_chol_matrix(const arma::mat& X,
                              const arma::mat& cholC,
                              const arma::vec& inv_one,
                              const double norm_const,
                              const double sum_invC) {
  const arma::rowvec means = (inv_one.t() * X) / sum_invC;
  arma::mat centered = X;
  centered.each_row() -= means;
  const arma::mat z = arma::solve(
    arma::trimatl(cholC.t()), centered
  );
  const arma::vec numerator = arma::sum(arma::square(centered), 0).t();
  const arma::vec denominator = arma::sum(arma::square(z), 0).t();
  arma::vec out = numerator;
  out /= denominator;
  out /= norm_const;
  return out;
}

arma::mat lambda_transform(const arma::mat& C, const double lambda) {
  arma::mat Cl = lambda * C;
  Cl.diag() = C.diag();
  return Cl;
}

double lambda_loglik_internal(const double lambda,
                              const arma::mat& C,
                              const arma::vec& y) {
  const unsigned int n = C.n_rows;
  arma::mat Cl = lambda_transform(C, lambda);

  arma::mat cholCl;
  const bool chol_ok = arma::chol(cholCl, Cl);
  if (!chol_ok || !cholCl.is_finite()) {
    return -std::numeric_limits<double>::infinity();
  }

  const arma::vec ones(n, arma::fill::ones);
  const arma::vec inv_one = chol_solve_upper(cholCl, ones);
  if (!inv_one.is_finite()) {
    return -std::numeric_limits<double>::infinity();
  }
  const double sum_invCl = arma::accu(inv_one);
  const double a = arma::dot(inv_one, y) / sum_invCl;
  const arma::vec centered = y - a;
  const double quad = chol_quad_upper(cholCl, centered);
  const double sig2 = quad / static_cast<double>(n);
  if (!std::isfinite(sig2) || sig2 <= 0.0) {
    return -std::numeric_limits<double>::infinity();
  }

  const double logdetCl = 2.0 * arma::accu(arma::log(cholCl.diag()));
  if (!std::isfinite(logdetCl)) {
    return -std::numeric_limits<double>::infinity();
  }

  const double log_two_pi = std::log(6.283185307179586476925286766559);
  const double logdet_sig2_Cl =
    static_cast<double>(n) * std::log(sig2) + logdetCl;

  return -0.5 * quad / sig2 -
    0.5 * static_cast<double>(n) * log_two_pi -
    0.5 * logdet_sig2_Cl;
}

double lambda_loglik_spectral_internal(
    const double lambda,
    const arma::vec& eigval,
    const arma::mat& eigvec,
    const arma::vec& inv_sqrt_diag,
    const double log_diag,
    const arma::vec& y) {
  const arma::uword n = eigval.n_elem;
  if (eigvec.n_rows != n || eigvec.n_cols != n ||
      inv_sqrt_diag.n_elem != n || y.n_elem != n) {
    Rcpp::stop("spectral lambda inputs have incompatible dimensions.");
  }
  const arma::vec m = (1.0 - lambda) + lambda * eigval;
  if (!m.is_finite() || arma::any(m <= 0.0)) {
    return -std::numeric_limits<double>::infinity();
  }
  const arma::vec inv_m = 1.0 / m;
  const arma::vec w = inv_sqrt_diag;
  const arma::vec z = inv_sqrt_diag % y;
  const arma::vec wproj = eigvec.t() * w;
  const arma::vec zproj = eigvec.t() * z;
  const double sum_inv = arma::dot(arma::square(wproj), inv_m);
  if (!std::isfinite(sum_inv) || sum_inv <= 0.0) {
    return -std::numeric_limits<double>::infinity();
  }
  const double a = arma::dot(zproj % wproj, inv_m) / sum_inv;
  const arma::vec centered = zproj - a * wproj;
  const double quad = arma::dot(arma::square(centered), inv_m);
  const double sig2 = quad / static_cast<double>(n);
  if (!std::isfinite(sig2) || sig2 <= 0.0) {
    return -std::numeric_limits<double>::infinity();
  }
  const double logdet = log_diag + arma::accu(arma::log(m));
  if (!std::isfinite(logdet)) {
    return -std::numeric_limits<double>::infinity();
  }
  const double log_two_pi = std::log(6.283185307179586476925286766559);
  const double logdet_sig2 = static_cast<double>(n) * std::log(sig2) + logdet;
  return -0.5 * quad / sig2 -
    0.5 * static_cast<double>(n) * log_two_pi -
    0.5 * logdet_sig2;
}

double lambda_loglik_spectral_projected_internal(
    const double lambda,
    const arma::vec& eigval,
    const arma::vec& wproj,
    const arma::vec& zproj,
    const double log_diag) {
  const arma::uword n = eigval.n_elem;
  if (wproj.n_elem != n || zproj.n_elem != n) {
    Rcpp::stop("projected spectral lambda inputs have incompatible dimensions.");
  }
  const arma::vec m = (1.0 - lambda) + lambda * eigval;
  if (!m.is_finite() || arma::any(m <= 0.0)) {
    return -std::numeric_limits<double>::infinity();
  }
  const arma::vec inv_m = 1.0 / m;
  const double sum_inv = arma::dot(arma::square(wproj), inv_m);
  if (!std::isfinite(sum_inv) || sum_inv <= 0.0) {
    return -std::numeric_limits<double>::infinity();
  }
  const double a = arma::dot(zproj % wproj, inv_m) / sum_inv;
  const arma::vec centered = zproj - a * wproj;
  const double quad = arma::dot(arma::square(centered), inv_m);
  const double sig2 = quad / static_cast<double>(n);
  if (!std::isfinite(sig2) || sig2 <= 0.0) {
    return -std::numeric_limits<double>::infinity();
  }
  const double logdet = log_diag + arma::accu(arma::log(m));
  if (!std::isfinite(logdet)) {
    return -std::numeric_limits<double>::infinity();
  }
  const double log_two_pi = std::log(6.283185307179586476925286766559);
  return -0.5 * quad / sig2 -
    0.5 * static_cast<double>(n) * log_two_pi -
    0.5 * (static_cast<double>(n) * std::log(sig2) + logdet);
}

arma::mat lambda_loglik_spectral_projected_batch_internal(
    const arma::vec& lambda,
    const arma::vec& eigval,
    const arma::vec& wproj,
    const arma::mat& zproj,
    const double log_diag,
    const int n_threads) {
  const arma::uword n = eigval.n_elem;
  if (wproj.n_elem != n || zproj.n_rows != n) {
    Rcpp::stop("projected spectral lambda batch inputs have incompatible dimensions.");
  }
  arma::mat out(lambda.n_elem, zproj.n_cols);
  const int n_threads_eff = effective_threads(n_threads);

#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads_eff) schedule(static)
#endif
  for (int li = 0; li < static_cast<int>(lambda.n_elem); ++li) {
    const double lam = lambda(li);
    const arma::vec m = (1.0 - lam) + lam * eigval;
    if (!m.is_finite() || arma::any(m <= 0.0)) {
      out.row(li).fill(-std::numeric_limits<double>::infinity());
      continue;
    }
    const arma::vec inv_m = 1.0 / m;
    const double logdet = log_diag + arma::accu(arma::log(m));
    const double sum_inv = arma::dot(arma::square(wproj), inv_m);
    if (!std::isfinite(sum_inv) || sum_inv <= 0.0 || !std::isfinite(logdet)) {
      out.row(li).fill(-std::numeric_limits<double>::infinity());
      continue;
    }
    for (arma::uword j = 0; j < zproj.n_cols; ++j) {
      const arma::vec centered = zproj.col(j) -
        (arma::dot(zproj.col(j) % wproj, inv_m) / sum_inv) * wproj;
      const double quad = arma::dot(arma::square(centered), inv_m);
      const double sig2 = quad / static_cast<double>(n);
      if (!std::isfinite(sig2) || sig2 <= 0.0) {
        out(li, j) = -std::numeric_limits<double>::infinity();
      } else {
        const double log_two_pi =
          std::log(6.283185307179586476925286766559);
        out(li, j) = -0.5 * quad / sig2 -
          0.5 * static_cast<double>(n) * log_two_pi -
          0.5 * (static_cast<double>(n) * std::log(sig2) + logdet);
      }
    }
  }
  return out;
}

arma::mat ace_build_q(const Rcpp::IntegerMatrix& rate_index,
                      const arma::vec& par) {
  const int k = rate_index.nrow();
  arma::mat Q(k, k, arma::fill::zeros);
  for (int j = 0; j < k; ++j) {
    for (int i = 0; i < k; ++i) {
      if (i == j) continue;
      const int idx = rate_index(i, j);
      if (idx > 0) {
        if (idx > static_cast<int>(par.n_elem)) {
          Rcpp::stop("rate_index refers to a missing parameter.");
        }
        Q(i, j) = par(idx - 1);
      }
    }
  }
  for (int i = 0; i < k; ++i) {
    Q(i, i) = -arma::accu(Q.row(i));
  }
  return Q;
}

bool ace_eigen_decomp(const arma::mat& Q,
                      arma::cx_vec& lambda,
                      arma::cx_mat& gamma,
                      arma::cx_mat& inv_gamma) {
  const bool ok = arma::eig_gen(lambda, gamma, Q);
  if (!ok || !lambda.is_finite() || !gamma.is_finite()) {
    return false;
  }
  inv_gamma = arma::inv(gamma);
  return inv_gamma.is_finite();
}

// Delta reuses per-edge vector storage while keeping the same matrix products
// and element order as the ordinary ACE transition path.
struct AceTransitionWorkspace {
  arma::cx_vec child;
  arma::cx_vec transformed;
  arma::cx_vec exp_lambda;
  arma::cx_vec gamma_transformed;

  void reset(const arma::uword k) {
    child.set_size(k);
    transformed.set_size(k);
    exp_lambda.set_size(k);
    gamma_transformed.set_size(k);
  }
};

// Owned by one fit or analysis cache; never stored in a serializable prepared
// tree or shared between processes. Internal rows are overwritten before
// they are read, so only the fixed tip rows need initialization.
struct AcePruningWorkspace {
  arma::mat liks;
  arma::cx_vec lambda;
  arma::cx_mat gamma, inv_gamma, tip_transformed;
  std::vector<bool> transformed_ready;
  std::vector<int> edge_exp_slot;
  arma::cx_mat exponents;
  std::vector<bool> exp_ready;
  // A bounded batch is used for sufficiently large uncached-length workloads.
  // Exponents are independent; all pruning/products/log sums remain serial.
  arma::cx_mat exponent_batch;
  std::vector<arma::cx_vec> exponent_workers;
  // Only mixed-length batches need a compact worklist. Their uncached slots
  // encode -(work index + 1); distinct-only fits use edge rows directly.
  std::vector<int> exponent_edges;
  int batch_begin = 0, batch_end = 0;
  double smallest_length = -1, largest_length = -1;
  unsigned observed_states = 0;
  AceTransitionWorkspace transition;
  AceExponentCache eigen_exponents;
  arma::vec left, right, product;
  bool initialized = false, topology_validated = false;
  arma::uword er_recoveries = 0;
  arma::uword stable_recoveries = 0, probability_recoveries = 0;
};

void ace_validate_pruning(const Rcpp::IntegerMatrix& edge, const arma::vec& lengths,
                          const Rcpp::IntegerVector& states, const Rcpp::IntegerMatrix& rate_index) {
  if (states.size() > std::numeric_limits<int>::max() / 2) {
    Rcpp::stop("tree has too many nodes for an integer representation.");
  }
  const int n_tip = static_cast<int>(states.size());
  if (n_tip < 2 || edge.ncol() != 2 || edge.nrow() != 2 * (n_tip - 1)) {
    Rcpp::stop("edge must be a postorder binary-tree edge matrix.");
  }
  if (pruning_layout(edge, n_tip).polytomy) {
    Rcpp::stop("edge must be a postorder binary-tree edge matrix.");
  }
  if (lengths.n_elem != static_cast<arma::uword>(edge.nrow()) ||
      !lengths.is_finite() || arma::any(lengths < 0)) {
    Rcpp::stop("edge_length must contain one finite non-negative value per edge.");
  }
  if (rate_index.nrow() < 2 || rate_index.nrow() != rate_index.ncol()) {
    Rcpp::stop("rate_index must be square with at least two states.");
  }
}

struct AceFitWorkspace {
  Rcpp::IntegerMatrix edge, rate_index;
  Rcpp::IntegerVector tip_state;
  arma::vec edge_length;
  AcePruningWorkspace scratch;
  AceFitWorkspace(const Rcpp::IntegerMatrix& e, const arma::vec& lengths,
                  const Rcpp::IntegerVector& states, const Rcpp::IntegerMatrix& rates,
                  const int requested_threads)
    : edge(Rcpp::clone(e)), rate_index(Rcpp::clone(rates)),
      tip_state(Rcpp::clone(states)), edge_length(lengths) {
    scratch.topology_validated = true;
    // Exact repeated branch lengths only. Cache exponent vectors rather than
    // transition matrices, retaining the original multiplication/rounding.
    // Bound storage as in the Mk simulation cache. The slots and uncached
    // worklist are fixed for this immutable fit input.
    std::unordered_map<double,int> count, slot;
    count.reserve(lengths.n_elem);
    for (double length : lengths) if (std::isfinite(length)) ++count[length];
    scratch.edge_exp_slot.assign(lengths.n_elem,-1);
    const int k = rates.nrow();
    // Exponent vectors use O(k), not O(k^2), bytes per repeated length. Let the
    // actual byte budget determine capacity instead of an unrelated 4096 cap.
    const int limit = k>0 ? static_cast<int>(64u*1024u*1024u/(sizeof(std::complex<double>)*k)) : 0;
    for (arma::uword i=0; i<lengths.n_elem; ++i) {
      if (!std::isfinite(lengths[i]) || count[lengths[i]]<2) continue;
      auto found = slot.find(lengths[i]);
      if (found==slot.end() && static_cast<int>(slot.size())<limit)
        found=slot.emplace(lengths[i],static_cast<int>(slot.size())).first;
      if (found!=slot.end()) scratch.edge_exp_slot[i]=found->second;
    }
    scratch.exponents.set_size(k,slot.size());
    scratch.exp_ready.resize(slot.size());
    const arma::uword uncached = std::count(
      scratch.edge_exp_slot.begin(),scratch.edge_exp_slot.end(),-1);
    if (slot.empty()) scratch.edge_exp_slot.clear();
    int threads = 1;
#ifdef _OPENMP
    if (!omp_in_parallel()) threads = std::max(1,std::min(
      requested_threads == 0 ? 2 : requested_threads, omp_get_max_threads()));
#endif
    // Count actual uncached work, not all edges: repeated lengths must not
    // trigger small/empty parallel batches. No global thread settings change.
    const arma::uword cap = k>0 ? (2u*1024u*1024u)/(sizeof(std::complex<double>)*k) : 0;
    // Work items are independent: an odd width is valid and avoids a second
    // OpenMP region containing just one leftover branch in mixed-length fits.
    const arma::uword width = std::min(uncached,cap);
    if (threads>1 && width*static_cast<arma::uword>(k)>=8192) {
      if (!slot.empty()) {
        scratch.exponent_edges.reserve(uncached);
        for (arma::uword row=0; row<lengths.n_elem; ++row) {
          if (scratch.edge_exp_slot[row]>=0) continue;
          scratch.edge_exp_slot[row] = -1-static_cast<int>(scratch.exponent_edges.size());
          scratch.exponent_edges.push_back(static_cast<int>(row));
        }
      }
      scratch.exponent_batch.set_size(k,width);
      scratch.exponent_workers.resize(threads);
      for (auto& worker : scratch.exponent_workers) worker.set_size(k);
    }
    // Small distinct-length ARD fits are below the exponent batch threshold.
    // Their exact eigenvalues can recur across different Q optimizer trials.
    if(k==3 && rates.ncol()==3 && lengths.n_elem>=64 && lengths.n_elem<=8191u/3u &&
        scratch.edge_exp_slot.empty() && scratch.exponent_workers.empty() &&
        std::any_of(rates.begin(),rates.end(),[](int value){return value>1;}) &&
        lengths.is_finite() && arma::all(lengths>0))
      scratch.eigen_exponents.configure(lengths.n_elem);
  }
};

SEXP ace_fit_tag() {
  static const SEXP tag = Rf_install("fastphylosig_ace_fit_workspace");
  return tag;
}

Rcpp::XPtr<AceFitWorkspace> ace_fit_pointer(SEXP pointer) {
  if (TYPEOF(pointer) != EXTPTRSXP || R_ExternalPtrTag(pointer) != ace_fit_tag()) {
    Rcpp::stop("invalid ACE fit workspace.");
  }
  return Rcpp::XPtr<AceFitWorkspace>(pointer);
}

bool ace_is_er(const Rcpp::IntegerMatrix& index) {
  const int k = index.nrow();
  if (k < 2 || index.ncol() != k) return false;
  for (int i=0; i<k; ++i) for (int j=0; j<k; ++j)
    if (index(i,j) != (i==j ? 0 : 1)) return false;
  return true;
}

void ace_er_transition_terms(const int k, const double q, const double length,
                             double& decay, double& mix) {
  // Zero branches stay identities even if k*q overflows at a finite rate.
  const double scaled = k*q;
  const double exponent = length == 0 ? 0 :
    std::isfinite(scaled) ? -scaled*length : -k*(q*length);
  decay=std::exp(exponent); mix=-std::expm1(exponent)/k;
}

// Shared by the optional ER reference objective and the numerical fallback.
// Exact-length slots retain two real coefficients in existing complex storage.
void ace_er_transition_message(const int child, const int edge, const int k,
                                const double q, const double length,
                                AcePruningWorkspace& s, arma::vec& out) {
  const int slot=s.edge_exp_slot.empty() ? -1 : s.edge_exp_slot[edge];
  double decay, mix;
  if (slot>=0 && s.exp_ready[slot]) {
    decay=s.exponents(0,slot).real(); mix=s.exponents(1,slot).real();
  } else {
    ace_er_transition_terms(k,q,length,decay,mix);
    if (slot>=0) {
      s.exponents(0,slot)=decay; s.exponents(1,slot)=mix; s.exp_ready[slot]=true;
    }
  }
  double total=0;
  for (int j=0; j<k; ++j) total+=s.liks(child,j);
  for (int j=0; j<k; ++j) out[j]=decay*s.liks(child,j)+mix*total;
}

arma::mat ace_er_transition_matrix(const int k, const double q, const double length) {
  double decay, mix;
  ace_er_transition_terms(k,q,length,decay,mix);
  arma::mat P(k,k); P.fill(mix); P.diag()+=decay;
  return P;
}

// Reference-only ER objective. Reuses ACE topology, tip rows and exact-length
// slots, with P(t)v = exp(-k*q*t)v + (1-exp(-k*q*t))*sum(v)/k.
void ace_er_reference_check(AceFitWorkspace& w) {
  const int nt = w.tip_state.size(), k = w.rate_index.nrow();
  if (nt < 2 || k < 2 || w.rate_index.ncol() != k || w.edge.ncol() != 2 ||
      w.edge.nrow() != 2*(nt-1) || w.edge_length.n_elem != static_cast<arma::uword>(w.edge.nrow()))
    Rcpp::stop("invalid prepared ER tree");
  for (int i=0; i<k; ++i) for (int j=0; j<k; ++j)
    if (w.rate_index(i,j) != (i==j ? 0 : 1))
      Rcpp::stop("ER reference fitting requires one common off-diagonal rate");
  for (int state : w.tip_state)
    if (!Rcpp::IntegerVector::is_na(state) && (state<1 || state>k))
      Rcpp::stop("tip_state values must be 1-based state indices");
  for (int e=0; e<w.edge.nrow(); ++e) {
    if (!std::isfinite(w.edge_length[e]) || w.edge_length[e]<=0)
      Rcpp::stop("ER reference fitting requires positive finite branch lengths");
    if (w.edge(e,0)<=nt || w.edge(e,0)>2*nt-1 || w.edge(e,1)<1 || w.edge(e,1)>2*nt-1 ||
        (e%2 && w.edge(e,0)!=w.edge(e-1,0))) Rcpp::stop("invalid prepared ER edges");
  }
}

double ace_er_reference_deviance(AceFitWorkspace& w, double q) {
  if (std::isnan(q) || q<0) return std::numeric_limits<double>::infinity();
  const int nt = w.tip_state.size(), k = w.rate_index.nrow();
  AcePruningWorkspace& s = w.scratch;
  if (!s.initialized) {
    s.liks.zeros(2*nt-1,k);
    for (int i=0; i<nt; ++i) {
      if (Rcpp::IntegerVector::is_na(w.tip_state[i])) s.liks.row(i).ones();
      else s.liks(i,w.tip_state[i]-1)=1;
    }
    s.initialized=true;
  }
  std::fill(s.exp_ready.begin(),s.exp_ready.end(),false);
  s.left.set_size(k); s.right.set_size(k); s.product.set_size(k);
  const auto message = [&](int edge, arma::vec& out) {
    ace_er_transition_message(w.edge(edge,1)-1,edge,k,q,w.edge_length[edge],s,out);
  };
  double log_comp=0;
  for (int e=0; e<w.edge.nrow(); e+=2) {
    message(e,s.left); message(e+1,s.right);
    s.product=s.left%s.right;
    const double scale=arma::accu(s.product);
    if (!(scale>0) || !std::isfinite(scale)) return std::numeric_limits<double>::infinity();
    s.liks.row(w.edge(e,0)-1)=(s.product/scale).t();
    log_comp+=std::log(scale);
  }
  // Same root-sum constant as ACE; subtract log(k) for a uniform-root loglik.
  return -2*log_comp;
}

// The Armadillo expression promotes the branch scalar to complex before
// multiplication. Keep that operation (including signed zeros) exactly.
// Within the normal real range, cexp uses the same exp result;
// overflowing/underflowing, nonfinite and complex inputs retain std::exp.
inline std::complex<double> ace_exponent_value(const std::complex<double>& eigenvalue,
                                               const double length) {
  const std::complex<double> factor(length,0.0);
  const std::complex<double> z=eigenvalue*factor;
  return z.imag()==0 && z.real()>=-700 && z.real()<=700 ?
    std::complex<double>(std::exp(z.real()),z.imag()) : std::exp(z);
}

void ace_exponents_reuse(const arma::cx_vec& lambda,const double length,arma::cx_vec& out) {
  out.set_size(lambda.n_elem);
  for(arma::uword j=0;j<lambda.n_elem;++j)out[j]=ace_exponent_value(lambda[j],length);
}

// The reuse workspace is already sized and distinct from the operands.
// Delegate to the same Armadillo gemv dispatch used by glue_times, retaining
// its BLAS/ATLAS/emulation and scalar-argument choices exactly.
inline void ace_gemv_reuse(arma::cx_vec& out,const arma::cx_mat& A,
                           const arma::cx_vec& x) {
  arma::gemv<false,false,false>::apply(out.memptr(),A,x.memptr());
}

void ace_transition_multiply_reuse(const arma::cx_vec& lambda,
                                    const arma::cx_mat& gamma,
                                    const arma::cx_mat& inv_gamma,
                                    const arma::mat& liks, const int child,
                                    const double edge_length,
                                    AceTransitionWorkspace& ws,
                                    arma::vec& out,
                                    const arma::cx_mat* tip_transformed = NULL,
                                    const int tip_column = 0,
                                    const arma::cx_mat* exponents = NULL,
                                    const int exp_column = 0,
                                    const AceExponentCache* eigen_exponents = NULL,
                                    const int edge_row = 0) {
  if (tip_transformed != NULL) {
    std::copy_n(tip_transformed->colptr(tip_column),ws.transformed.n_elem,ws.transformed.memptr());
  } else {
    for (arma::uword i = 0; i < liks.n_cols; ++i) {
      ws.child(i) = std::complex<double>(liks(child,i), 0.0);
    }
    ace_gemv_reuse(ws.transformed,inv_gamma,ws.child);
  }
  if(eigen_exponents != NULL) {
    // Same component-wise complex products and order as %=, without copying
    // cached values through exp_lambda. This cache is only enabled for k=3.
    for(arma::uword j=0;j<3;++j)ws.transformed[j] *= eigen_exponents->value(j,edge_row);
  } else {
    if(exponents != NULL)std::copy_n(exponents->colptr(exp_column),ws.exp_lambda.n_elem,ws.exp_lambda.memptr());
    else ace_exponents_reuse(lambda,edge_length,ws.exp_lambda);
    ws.transformed %= ws.exp_lambda;
  }
  ace_gemv_reuse(ws.gamma_transformed,gamma,ws.transformed);
  for(arma::uword i=0;i<out.n_elem;++i)out[i]=std::real(ws.gamma_transformed[i]);
}

arma::vec ace_transition_multiply(const arma::cx_vec& lambda,
                                  const arma::cx_mat& gamma,
                                  const arma::cx_mat& inv_gamma,
                                  const arma::vec& child_lik,
                                  const double edge_length) {
  arma::cx_vec z = inv_gamma * arma::conv_to<arma::cx_vec>::from(child_lik);
  z %= arma::exp(lambda * edge_length);
  arma::vec out = arma::real(gamma * z);
  return out;
}

arma::mat ace_transition_matrix(const arma::cx_vec& lambda,
                                const arma::cx_mat& gamma,
                                const arma::cx_mat& inv_gamma,
                                const double edge_length) {
  const arma::cx_mat P =
    gamma * arma::diagmat(arma::exp(lambda * edge_length)) * inv_gamma;
  return arma::real(P);
}

// A cheap upper bound for the eigenvector condition number; no SVD or changes
// to the ordinary spectral arithmetic. Beyond sqrt(eps) amplification, use the
// same scaling-and-squaring matrix exponential as the Mk simulation fallback.
bool ace_stable_eigensystem(const arma::cx_mat& gamma, const arma::cx_mat& inverse) {
  return arma::norm(gamma,"fro") * arma::norm(inverse,"fro") <=
    1.0/std::sqrt(std::numeric_limits<double>::epsilon());
}

// A tiny positive exit rate can lose relative accuracy in the unbalanced
// spectral decomposition even when its eigenvectors pass the condition check.
// Exact absorbing rows are handled by the existing path. A positive exit
// below this threshold can lose its rare transition mass during cancellation.
bool ace_near_absorbing_generator(const arma::mat& Q) {
  double largest=0, smallest=std::numeric_limits<double>::infinity();
  for (arma::uword i=0; i<Q.n_rows; ++i) {
    const double exit=-Q(i,i);
    largest=std::max(largest,exit);
    if (exit>0) smallest=std::min(smallest,exit);
  }
  return smallest < std::sqrt(std::numeric_limits<double>::epsilon())*largest;
}

constexpr double ace_short_exposure = 0x1p-13;
constexpr double ace_short_direct_exposure = 0x1p-22;
constexpr double ace_long_exposure = 0x1p16;
constexpr double ace_weak_communication_ratio = 0x1p-20;

double ace_largest_exit3(const arma::mat& Q) {
  return std::max({-Q(0, 0), -Q(1, 1), -Q(2, 2)});
}

double ace_short_branch_limit(const double largest_exit, const double smallest_direct_rate) {
  if (!(largest_exit > 0)) return 0;
  const double two_step = ace_short_exposure / largest_exit;
  // A positive direct rate gives a first-order transition. The wider
  // two-step guard is only needed when a direct term is small or absent.
  return smallest_direct_rate > 0 ?
    std::min(two_step, ace_short_direct_exposure / smallest_direct_rate) : two_step;
}

bool ace_weak_incoming_state3(const arma::mat& Q, const double largest_exit) {
  const double threshold = std::sqrt(std::numeric_limits<double>::epsilon()) * largest_exit;
  for (int i = 0; i < 3; ++i) {
    const double incoming = Q((i + 1) % 3, i) + Q((i + 2) % 3, i);
    if (incoming > 0 && incoming < threshold) return true;
  }
  return false;
}

struct AceCommunication {
  bool weak = false;
  int maximum_shortest_path = 0;
};

AceCommunication ace_communication(const arma::mat& Q, const double threshold,
                                   const bool measure_paths = false) {
  // A state can have ordinary exit and entry totals while communicating only
  // weakly with a different group. Spectral subtraction can erase that mass.
  // Check only positive weak links without a path through stronger rates.
  const auto k = Q.n_rows;
  std::vector<int> distance;
  std::vector<arma::uword> queue;
  int longest = 0;
  for (arma::uword source = 0; source < k; ++source) {
    if (!measure_paths) {
      bool has_weak_link = false;
      for (arma::uword dest = 0; dest < k && !has_weak_link; ++dest)
        has_weak_link = Q(source, dest) > 0 && Q(source, dest) < threshold;
      if (!has_weak_link) continue;
    }
    distance.assign(k, -1);
    distance[source] = 0;
    queue.assign(1, source);
    for (std::size_t i = 0; i < queue.size(); ++i) {
      const arma::uword state = queue[i];
      const int next_distance = distance[state] + 1;
      for (arma::uword dest = 0; dest < k; ++dest) {
        const double rate = Q(state, dest);
        if (distance[dest] >= 0 || !(rate > 0) || rate < threshold) continue;
        distance[dest] = next_distance;
        longest = std::max(longest, next_distance);
        queue.push_back(dest);
      }
    }
    for (arma::uword dest = 0; dest < k; ++dest)
      if (distance[dest] < 0 && Q(source, dest) > 0 && Q(source, dest) < threshold)
        return {true, 0};
  }
  return {false, longest};
}

bool ace_supports_states3(const arma::mat& Q, const unsigned observed_states) {
  // On a positive-length edge, P(i,j)>0 exactly when j is reachable from i.
  // A candidate root can retain its state on internal branches, then reach
  // every observed tip state. Conversely any observed path begins at the root.
  std::array<unsigned, 3> reachable{1u, 2u, 4u};
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
    if (Q(i, j) > 0) reachable[i] |= 1u << j;
  for (int k = 0; k < 3; ++k) for (int i = 0; i < 3; ++i)
    if (reachable[i] & (1u << k)) reachable[i] |= reachable[k];
  return std::any_of(reachable.begin(), reachable.end(),
    [&](unsigned states) { return (states & observed_states) == observed_states; });
}

bool ace_valid_transition(const arma::mat& P, const double tolerance = 1e-8) {
  return P.is_finite() && P.min() >= -tolerance &&
    arma::max(arma::abs(arma::sum(P,1)-1.0)) <= tolerance;
}

using AceStateValues3 = std::array<long double, 3>;
using AceTransition3 = std::array<long double, 9>;

long double ace_log_add(const long double x, const long double y) {
  if (fastphylosig::narrow_long_double_workspace()) {
    // Use the effective arithmetic type for the infinity sentinel as well
    // as the elementary functions. Emulated extended arithmetic may mis-handle
    // -Inf comparisons even though its type reports the extended range.
    const double dx = static_cast<double>(x), dy = static_cast<double>(y);
    const double hi = std::max(dx, dy), lo = std::min(dx, dy);
    return lo == -std::numeric_limits<double>::infinity() ?
      hi : hi + std::log1p(std::exp(lo - hi));
  }
  const long double hi = std::max(x, y), lo = std::min(x, y);
  return lo == -std::numeric_limits<long double>::infinity() ?
    hi : hi + std::log1p(std::exp(lo - hi));
}

bool ace_log_isfinite(long double value) {
  return fastphylosig::narrow_long_double_workspace() ?
    std::isfinite(static_cast<double>(value)) : std::isfinite(value);
}

long double ace_log_sum(const AceStateValues3& x) {
  return ace_log_add(ace_log_add(x[0], x[1]), x[2]);
}

long double ace_log_normalize(long double* values, std::size_t k) {
  const long double maximum = *std::max_element(values, values + k);
  if (!ace_log_isfinite(maximum)) return maximum;
  long double sum = -std::numeric_limits<long double>::infinity();
  for (std::size_t i = 0; i < k; ++i) {
    values[i] -= maximum;
    sum = ace_log_add(sum, values[i]);
  }
  for (std::size_t i = 0; i < k; ++i) values[i] -= sum;
  return maximum + sum;
}

// Uniformize at intensity <= 1, then square stochastic matrices. The log
// representation also preserves probabilities below the floating-point range.
template<bool Log = false>
bool ace_uniformized_matrix3(const arma::mat& Q, const double length, AceTransition3& out) {
  const long double zero = Log ? -std::numeric_limits<long double>::infinity() : 0;
  const long double one = Log ? 0 : 1;
  std::array<long double, 3> exits{};
  if (!std::isfinite(length) || length < 0) return false;
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) if (i != j) {
    const double rate = Q(i, j);
    if (rate < 0 || !std::isfinite(rate)) return false;
    exits[i] += rate;
  }
  const long double rate = *std::max_element(exits.begin(), exits.end());
  if (!std::isfinite(rate)) return false;
  if (rate == 0 || length == 0) {
    out.fill(zero);
    for (int i = 0; i < 3; ++i) out[3*i+i] = one;
    return true;
  }
  int rate_exponent, length_exponent;
  const long double rate_fraction = std::frexp(rate, &rate_exponent);
  const long double length_fraction = std::frexp(static_cast<long double>(length), &length_exponent);
  const int exponent = rate_exponent + length_exponent;
  const int squarings = std::max(0, exponent);
  const long double mu = std::ldexp(rate_fraction * length_fraction, exponent - squarings);
  const long double log_rate = Log ? std::log(rate) : 0;
  const long double log_mu = Log ? std::log(rate_fraction * length_fraction) +
    (exponent - squarings) * std::log(2.0L) : 0;
  AceTransition3 base, power;
  power.fill(zero);
  for (int i = 0; i < 3; ++i) {
    power[3*i+i] = one;
    for (int j = 0; j < 3; ++j) {
      const long double value = i == j ? rate - exits[i] : Q(i, j);
      if constexpr (Log)
        base[3*i+j] = value > 0 ? std::log(value) - log_rate : zero;
      else
        base[3*i+j] = value / rate;
    }
  }
  const auto multiply = [&](const AceTransition3& a, const AceTransition3& b) {
    AceTransition3 product;
    product.fill(zero);
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) {
      if constexpr (Log) product[3*i+j] = ace_log_add(product[3*i+j], a[3*i+k] + b[3*k+j]);
      else product[3*i+j] += a[3*i+k] * b[3*k+j];
    }
    return product;
  };
  const auto normalize = [](AceTransition3& P) {
    for (int i = 0; i < 9; i += 3) {
      if constexpr (Log) {
        const long double total = ace_log_sum({P[i], P[i+1], P[i+2]});
        for (int j = i; j < i+3; ++j) P[j] -= total;
      } else {
        const long double total = P[i] + P[i+1] + P[i+2];
        for (int j = i; j < i+3; ++j) P[j] /= total;
      }
    }
  };
  // For an off-diagonal entry every walk uses the direct edge or the two
  // edges through the third state. Counting their positions bounds the
  // relative omitted mass by the Poisson-series tail from degree 21.
  // At intensity <= 2^-12, seven terms suffice for this same precision.
  const int degree = mu <= 0x1p-12L ? 7 : 22;
  out = power;
  long double weight = one;
  for (int n = 1; n <= degree; ++n) {
    power = multiply(power, base);
    if constexpr (Log) {
      weight += log_mu - std::log(static_cast<long double>(n));
      for (int j = 0; j < 9; ++j) out[j] = ace_log_add(out[j], weight + power[j]);
    } else {
      weight *= mu / n;
      for (int j = 0; j < 9; ++j) out[j] += weight * power[j];
    }
  }
  normalize(out);
  for (int n = 0; n < squarings; ++n) {
    AceTransition3 next = multiply(out, out);
    normalize(next);
    if (next == out) break;
    out = next;
  }
  return true;
}

bool ace_uniformized_transition3(const arma::mat& Q, const double length, arma::mat& out) {
  AceTransition3 P;
  bool log_ratios = false;
  if (fastphylosig::narrow_long_double_workspace()) {
    const double exit = ace_largest_exit3(Q);
    if (exit > 0) for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
      if (i != j && Q(i, j) > 0 && Q(i, j) / exit < std::numeric_limits<double>::min())
        log_ratios = true;
  }
  if (!(log_ratios ? ace_uniformized_matrix3<true>(Q, length, P) :
                    ace_uniformized_matrix3(Q, length, P))) return false;
  out.set_size(3, 3);
  for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j)
    out(i, j) = static_cast<double>(log_ratios ? std::exp(P[3*i+j]) : P[3*i+j]);
  return out.is_finite();
}

class AceUniformization {
 public:
  explicit AceUniformization(const arma::mat& Q) : Q_(Q) {}

  bool transition(double length, arma::mat& out) {
    if (Q_.n_rows == 3) return ace_uniformized_transition3(Q_, length, out);
    if (!std::isfinite(length) || length < 0) return false;
    if (!prepared_) prepare();
    if (!valid_) return false;
    out.eye(Q_.n_rows, Q_.n_cols);
    if (rate_ == 0 || length == 0) return true;
    if (log_ratios_) {
      std::vector<long double> log_P;
      int remaining = 0;
      if (!transition_log(length, log_P, &remaining)) return false;
      for (arma::uword i = 0; i < Q_.n_rows; ++i) for (arma::uword j = 0; j < Q_.n_cols; ++j)
        out(i, j) = static_cast<double>(std::exp(log_P[i * Q_.n_cols + j]));
      return square_probabilities(out, remaining);
    }

    int time_exp;
    const double fraction = rate_fraction_ * std::frexp(length, &time_exp);
    const int exponent = rate_exp_ + time_exp, squares = std::max(0, exponent);
    const double mu = std::ldexp(fraction, exponent - squares);
    // Every nonzero entry has a simple path of length d <= k-1. The
    // positions of its d transitions in longer walks bound the relative
    // omitted mass by the Poisson tail from degree-d+1 at intensity mu.
    const auto degree = Q_.n_rows - 1 + (mu <= 0x1p-12 ? 6 : 22);
    arma::mat power;
    if (powers_.empty()) power = out;
    double weight = 1;
    for (arma::uword i = 1; i <= degree; ++i) {
      weight *= mu / i;
      if (weight == 0) break;
      if (powers_.empty()) {
        power = power * base_;
        out += weight * power;
      } else {
        if (i == powers_.size()) {
          arma::mat next = powers_.back() * base_;
          powers_.push_back(std::move(next));
        }
        out += weight * powers_[i];
      }
    }
    normalize(out);
    return square_probabilities(out, squares);
  }

  bool transition_log(double length, std::vector<long double>& out,
                      int* remaining_squares = nullptr) {
    if (!std::isfinite(length) || length < 0) return false;
    if (!prepared_) prepare();
    if (!valid_) return false;
    const std::size_t k = Q_.n_rows, size = Q_.n_elem;
    const long double zero = -std::numeric_limits<long double>::infinity();
    out.assign(size, zero);
    for (std::size_t i = 0; i < size; i += k+1) out[i] = 0;
    if (rate_ == 0 || length == 0) return true;
    if (log_base_.empty()) {
      const long double log_rate = std::log(static_cast<long double>(rate_));
      log_base_.resize(size, zero);
      for (std::size_t i = 0; i < k; ++i) for (std::size_t j = 0; j < k; ++j) {
        const double weight = i == j ? rate_ + Q_(i, i) : Q_(i, j);
        if (weight > 0) log_base_[i*k+j] = std::log(static_cast<long double>(weight)) - log_rate;
      }
    }
    int time_exp;
    const long double fraction = static_cast<long double>(rate_fraction_) *
      std::frexp(length, &time_exp);
    const int exponent = rate_exp_ + time_exp, squares = std::max(0, exponent);
    const long double log_mu = std::log(fraction) + (exponent - squares) * std::log(2.0L);
    const auto multiply = [&](const auto& a, const auto& b, auto& next) {
      std::fill(next.begin(), next.end(), zero);
      for (std::size_t i = 0; i < k; ++i) for (std::size_t j = 0; j < k; ++j) {
        const long double left = a[i*k+j];
        if (left == zero) continue;
        for (std::size_t l = 0; l < k; ++l)
          next[i*k+l] = ace_log_add(next[i*k+l], left + b[j*k+l]);
      }
    };
    const auto normalize_log = [&](auto& p) {
      for (std::size_t i = 0; i < size; i += k) {
        long double total = zero;
        for (std::size_t j = i; j < i+k; ++j) total = ace_log_add(total, p[j]);
        for (std::size_t j = i; j < i+k; ++j) p[j] -= total;
      }
    };
    std::vector<long double> power = out, next(size);
    // Use the same relative Poisson-tail bound as probability-space
    // uniformization. Keep the rates on a log scale until the last square.
    const std::size_t degree = k - 1 + (log_mu <= -12 * std::log(2.0L) ? 6 : 22);
    long double weight = 0;
    for (std::size_t i = 1; i <= degree; ++i) {
      if ((i & 31) == 0) Rcpp::checkUserInterrupt();
      multiply(power, log_base_, next);
      power.swap(next);
      weight += log_mu - std::log(static_cast<long double>(i));
      for (std::size_t j = 0; j < size; ++j) out[j] = ace_log_add(out[j], weight + power[j]);
    }
    normalize_log(out);
    // Once every reachable entry is safely representable, the probability
    // caller can finish with the existing BLAS squaring. The log pruning
    // caller keeps the full log result, including tiny conditional masses.
    const long double cutoff = -950 * std::log(2.0L);
    for (int i = 0; i < squares; ++i) {
      if (remaining_squares && std::all_of(out.begin(), out.end(),
          [&](long double value) { return value == zero || value >= cutoff; })) {
        *remaining_squares = squares - i;
        break;
      }
      if ((i & 63) == 0) Rcpp::checkUserInterrupt();
      multiply(out, out, next);
      normalize_log(next);
      if (out == next) break;
      out.swap(next);
    }
    return true;
  }

 private:
  void prepare() {
    prepared_ = true;
    rate_ = -Q_.diag().min();
    if (!std::isfinite(rate_) || rate_ < 0) return;
    valid_ = rate_ == 0;
    if (valid_) return;
    rate_fraction_ = std::frexp(rate_, &rate_exp_);
    base_.set_size(Q_.n_rows, Q_.n_cols);
    for (arma::uword j = 0; j < Q_.n_cols; ++j) for (arma::uword i = 0; i < Q_.n_rows; ++i) {
      base_(i, j) = Q_(i, j) / rate_ + (i == j ? 1.0 : 0.0);
      // Once a positive rate is rounded away at the starting intensity,
      // any number of squarings leaves that path absent.
      log_ratios_ = log_ratios_ || (i != j && Q_(i, j) > 0 &&
        base_(i, j) < std::numeric_limits<double>::min());
    }
    valid_ = base_.is_finite() && base_.min() >= 0;
    // All branches in this evaluation share B. Bound the retained powers
    // independently of the number of tips or distinct branch lengths.
    if (valid_ && !log_ratios_ &&
        static_cast<double>(Q_.n_rows + 22) * Q_.n_elem * sizeof(double) <=
        2 * 1024 * 1024) {
      powers_.reserve(Q_.n_rows + 22);
      powers_.emplace_back(arma::eye(Q_.n_rows, Q_.n_cols));
    }
  }

  static void normalize(arma::mat& P) {
    const arma::vec total = arma::sum(P, 1);
    P.each_col() /= total;
  }

  static bool square_probabilities(arma::mat& out, int squares) {
    for (int i = 0; i < squares; ++i) {
      arma::mat next = out * out;
      normalize(next);
      if (arma::all(arma::vectorise(next == out))) break;
      out = std::move(next);
    }
    return out.is_finite();
  }

  const arma::mat& Q_;
  arma::mat base_;
  std::vector<arma::mat> powers_;
  std::vector<long double> log_base_;
  double rate_ = 0, rate_fraction_ = 0;
  int rate_exp_ = 0;
  bool prepared_ = false, valid_ = false, log_ratios_ = false;
};

struct AceGenericExposure {
  double short_length = 0;
  double long_length = std::numeric_limits<double>::infinity();
  bool weak = false;
  double communication_threshold = 0;
};

AceGenericExposure ace_generic_exposure(const arma::mat& Q, const arma::vec& rates) {
  const double largest = -Q.diag().min();
  if (!(largest > 0) || !std::isfinite(largest)) return {};
  const double threshold = std::sqrt(std::numeric_limits<double>::epsilon()) * largest;
  bool weak = ace_near_absorbing_generator(Q);
  for (arma::uword j = 0; j < Q.n_cols && !weak; ++j) {
    double incoming = 0;
    for (arma::uword i = 0; i < Q.n_rows; ++i)
      if (i != j) incoming += Q(i, j);
    weak = incoming > 0 && incoming < threshold;
  }
  const double smallest_rate = rates.min();
  const double communication_threshold = ace_weak_communication_ratio * largest;
  double short_length = ace_short_branch_limit(largest, smallest_rate);
  if (!weak && smallest_rate < communication_threshold) {
    const auto communication = ace_communication(Q, communication_threshold, Q.n_rows > 3);
    weak = communication.weak;
    const int steps = communication.maximum_shortest_path;
    if (!weak && steps > 2) {
      // A path requiring d jumps has probability at most (exit*t)^d/d!
      // by Poisson domination. Broaden the short-time guard where a
      // multi-step transition can fall below the spectral noise floor.
      const double short_exposure = std::exp((std::log(0x1p-24) + std::lgamma(steps + 1.0)) / steps);
      short_length = std::max(short_length, short_exposure / largest);
    }
  }
  return {short_length, ace_long_exposure / largest, weak, communication_threshold};
}

bool ace_short_log_required(const arma::mat& Q, const arma::vec& rates, const arma::vec& lengths,
                            double shortest, int k, const AceGenericExposure& exposure) {
  if (shortest == 0) {
    shortest = std::numeric_limits<double>::infinity();
    for (double length : lengths) if (length > 0) shortest = std::min(shortest, length);
    if (shortest >= exposure.short_length) return false;
  }
  // For a path of at most d jumps, d! <= d^d. Switch before multiplying
  // two transitions could lose a conditional state while the node's total
  // likelihood stays positive. Skip weak links with stronger alternatives.
  const double minimum_rate = exposure.weak ? 0 : exposure.communication_threshold;
  double smallest_rate = std::numeric_limits<double>::infinity();
  for (double rate : rates) if (rate > 0 && rate >= minimum_rate)
    smallest_rate = std::min(smallest_rate, rate);
  const auto cutoff = [shortest](double d) {
    return (d * std::exp2(-450 / d)) / shortest;
  };
  if (smallest_rate >= cutoff(k - 1)) return false;
  // Only inspect paths when the trivial graph bound is inconclusive. Dense
  // generators have one-step paths, even when k is large.
  const int steps = ace_communication(Q, minimum_rate, true).maximum_shortest_path;
  return steps > 0 && smallest_rate < cutoff(steps);
}

template<class Matrix, class Transition>
double ace_log_pruning(const Rcpp::IntegerMatrix& edge, const arma::vec& lengths,
                       const Rcpp::IntegerVector& tip_state, const std::size_t k,
                       arma::mat* out_liks, const bool marginal,
                       const bool cache_matrices, const Transition& transition) {
  const long double zero = -std::numeric_limits<long double>::infinity();
  const int nt = tip_state.size(), nn = 2*nt - 1, ne = edge.nrow();
  const bool need_joint = out_liks && !marginal;
  std::vector<long double> inside(static_cast<std::size_t>(nn) * k, zero);
  // Cache the small three-state matrices. For larger state spaces recompute
  // internal transitions on the downpass to bound storage by O(nodes * k).
  std::vector<Matrix> saved(need_joint && cache_matrices ? nn - nt : 0);
  std::vector<long double> messages(need_joint ? static_cast<std::size_t>(ne) * k : 0);
  std::vector<long double> left_message(k), right_message(k);
  Matrix temporary;
  const auto row = [k](std::vector<long double>& values, int node) {
    return values.data() + static_cast<std::size_t>(node) * k;
  };
  for (int i = 0; i < nt; ++i) {
    auto* value = row(inside, i);
    if (Rcpp::IntegerVector::is_na(tip_state[i])) std::fill_n(value, k, 0);
    else value[tip_state[i]-1] = 0;
  }
  const auto send_up = [&](int e, int child, long double* out) {
    auto& p = !saved.empty() && child >= nt ? saved[child-nt] : temporary;
    if (!transition(lengths[e], p)) return zero;
    const auto* child_lik = row(inside, child);
    for (std::size_t i = 0; i < k; ++i) {
      long double sum = zero;
      for (std::size_t j = 0; j < k; ++j) sum = ace_log_add(sum, p[i*k+j] + child_lik[j]);
      out[i] = sum;
    }
    const long double scale = ace_log_normalize(out, k);
    if (need_joint) std::copy_n(out, k, row(messages, e));
    return scale;
  };
  long double log_likelihood = 0;
  for (int e = 0; e < ne; e += 2) {
    if ((e & 127) == 0) Rcpp::checkUserInterrupt();
    const int parent = edge(e, 0)-1, left = edge(e, 1)-1, right = edge(e+1, 1)-1;
    if (parent < nt || parent >= nn || left < 0 || left >= nn || right < 0 || right >= nn)
      Rcpp::stop("edge contains node numbers outside the expected range.");
    const long double left_scale = send_up(e, left, left_message.data());
    const long double right_scale = send_up(e+1, right, right_message.data());
    if (!ace_log_isfinite(left_scale) || !ace_log_isfinite(right_scale)) return -zero;
    auto* value = row(inside, parent);
    for (std::size_t i = 0; i < k; ++i) value[i] = left_message[i] + right_message[i];
    const long double scale = ace_log_normalize(value, k);
    if (!ace_log_isfinite(scale)) return -zero;
    log_likelihood += left_scale + right_scale + scale;
  }
  if (out_liks && std::abs(log_likelihood) * std::numeric_limits<long double>::epsilon() > 1e-9L) {
    // The objective is still accurate relative to its magnitude. Absolute
    // errors on its scale can nevertheless swamp posterior log-odds.
    Rcpp::stop("ancestral probabilities cannot be resolved at this log-likelihood scale.");
  }
  if (need_joint) {
    // Outside messages combine the parent context and the child's sibling.
    // This is equivalent to the usual posterior recursion without dividing
    // by an underflowed child contribution or conditioning on a zero state.
    std::vector<long double> outside(static_cast<std::size_t>(nn - nt) * k, 0);
    const auto send_down = [&](int e, int sibling, const long double* context) {
      const int child = edge(e, 1)-1;
      if (child < nt) return true;
      if (saved.empty() && !transition(lengths[e], temporary)) return false;
      const auto& p = saved.empty() ? temporary : saved[child-nt];
      const auto* s = row(messages, sibling);
      auto* value = row(outside, child-nt);
      for (std::size_t j = 0; j < k; ++j) {
        long double sum = zero;
        for (std::size_t i = 0; i < k; ++i) sum = ace_log_add(sum, context[i] + s[i] + p[i*k+j]);
        value[j] = sum;
      }
      return ace_log_isfinite(ace_log_normalize(value, k));
    };
    for (int e = ne - 2; e >= 0; e -= 2) {
      if ((e & 127) == 0) Rcpp::checkUserInterrupt();
      const auto* context = row(outside, edge(e, 0)-1-nt);
      if (!send_down(e, e+1, context) || !send_down(e+1, e, context)) return -zero;
    }
    for (int node = nt; node < nn; ++node) {
      auto* value = row(inside, node);
      const auto* prior = row(outside, node-nt);
      for (std::size_t i = 0; i < k; ++i) value[i] += prior[i];
    }
  }
  if (out_liks) {
    out_liks->set_size(nn - nt, k);
    for (int node = nt; node < nn; ++node) {
      auto* value = row(inside, node);
      if (!ace_log_isfinite(ace_log_normalize(value, k))) return -zero;
      for (std::size_t i = 0; i < k; ++i)
        (*out_liks)(node-nt, i) = static_cast<double>(std::exp(value[i]));
    }
  }
  return static_cast<double>(-2*log_likelihood);
}

double ace_log_pruning3(const Rcpp::IntegerMatrix& edge, const arma::vec& lengths,
                       const Rcpp::IntegerVector& tip_state, const arma::mat& Q,
                       arma::mat* out_liks, const bool marginal) {
  return ace_log_pruning<AceTransition3>(edge, lengths, tip_state, 3, out_liks,
    marginal, true, [&](double length, AceTransition3& p) {
      return ace_uniformized_matrix3<true>(Q, length, p);
    });
}

arma::mat ace_stable_transition(const arma::mat& Q, const double length,
                                AceUniformization& uniformization) {
  arma::mat P;
  const double tolerance=std::min(1e-12,8.0*Q.n_rows*std::numeric_limits<double>::epsilon());
  bool ok=false;
  try { ok=arma::expmat(P,Q*length) && ace_valid_transition(P,1e-10) &&
    P.min()>=-tolerance && P.max()<=1+tolerance; }
  catch (const std::runtime_error&) { ok=false; }
  if (!ok) ok = uniformization.transition(length, P);
  if (!ok) {
    // An invalid optimizer trial is a rejected objective, not an exception
    // that aborts the whole deterministic search.
    P.set_size(Q.n_rows,Q.n_cols);
    P.fill(std::numeric_limits<double>::quiet_NaN());
    return P;
  }
  // Only the recovery path changes arithmetic. Remove roundoff before it can
  // propagate through products and divisions in the existing joint algorithm.
  for (arma::uword i=0; i<P.n_rows; ++i) {
    bool outside=false;
    for (arma::uword j=0; j<P.n_cols; ++j) if (P(i,j)<0 || P(i,j)>1) outside=true;
    if (outside) {
      P.row(i)=arma::clamp(P.row(i),0.0,1.0);
      P.row(i)/=arma::accu(P.row(i));
    }
  }
  return P;
}

double ace_discrete_pruning_internal(const Rcpp::IntegerMatrix& edge,
                                     const arma::vec& edge_length,
                                     const Rcpp::IntegerVector& tip_state,
                                     const Rcpp::IntegerMatrix& rate_index,
                                     const arma::vec& par,
                                     arma::mat* out_liks = NULL,
                                     const bool marginal = false,
                                     const bool reuse_buffers = false,
                                     AcePruningWorkspace* scratch = NULL,
                                     const bool force_stable = false,
                                     const bool recovery_guard = false) {
  AcePruningWorkspace local;
  AcePruningWorkspace& ws = scratch == NULL ? local : *scratch;
  if (!ws.topology_validated) {
    ace_validate_pruning(edge, edge_length, tip_state, rate_index);
    ws.topology_validated = true;
  }
  const int n_tip = tip_state.size();
  const int n_node = n_tip - 1;
  const int n_total = n_tip + n_node;
  const int n_edge = edge.nrow();
  const int k = rate_index.nrow();

  arma::mat& liks = ws.liks;
  if (!ws.initialized) {
    liks.zeros(n_total, k);
    ws.observed_states = 0;
    for (int i = 0; i < n_tip; ++i) {
      if (Rcpp::IntegerVector::is_na(tip_state[i])) {
        liks.row(i).ones();
      } else {
        const int state = tip_state[i];
        if (state < 1 || state > k) {
          Rcpp::stop("tip_state values must be 1-based state indices.");
        }
        liks(i, state - 1) = 1.0;
        if (k == 3) ws.observed_states |= 1u << (state - 1);
      }
    }
    ws.initialized = true;
  }
  const arma::mat Q = ace_build_q(rate_index, par);
  arma::cx_vec& lambda = ws.lambda;
  arma::cx_mat& gamma = ws.gamma;
  arma::cx_mat& inv_gamma = ws.inv_gamma;
  const bool three_state_ard = k == 3 && par.n_elem == 6;
  const bool generic_ard = !three_state_ard && par.n_elem > 1;
  const bool check_near_absorbing = recovery_guard || three_state_ard;
  const double largest_exit = three_state_ard ? ace_largest_exit3(Q) : 0;
  double short_length = 0, long_length = std::numeric_limits<double>::infinity();
  double minimum_scale = 0;
  bool weak_communication = false;
  if (ws.smallest_length < 0 && n_edge > 0) {
    const auto range = std::minmax_element(edge_length.begin(), edge_length.end());
    ws.smallest_length = *range.first;
    ws.largest_length = *range.second;
  }
  if (three_state_ard && n_edge > 0) {
    double smallest_positive_rate = std::numeric_limits<double>::infinity();
    bool has_zero_rate = false;
    for (double rate : par) {
      if (rate > 0) smallest_positive_rate = std::min(smallest_positive_rate, rate);
      else has_zero_rate = true;
    }
    if (has_zero_rate && !ace_supports_states3(Q, ws.observed_states))
      return std::numeric_limits<double>::infinity();
    // A two-step transition is O((rate * length)^2). At short times,
    // subtracting spectral terms near identity can erase that probability.
    if (largest_exit > 0) {
      const double threshold = ace_short_branch_limit(largest_exit,
        has_zero_rate ? 0 : smallest_positive_rate);
      if (ws.smallest_length < threshold) short_length = threshold;
      // At large exposures, a numerically nonzero stationary eigenvalue can
      // scale the entire spectral transition matrix. Use stochastic squaring.
      long_length = ace_long_exposure / largest_exit;
    }
    // A pair of two-step messages can multiply four small transition
    // factors. Allow headroom before the product reaches double underflow.
    if (smallest_positive_rate < 0x1p-250 / ws.largest_length) {
      ++ws.stable_recoveries;
      return ace_log_pruning3(edge, edge_length, tip_state, Q, out_liks, marginal);
    }
    // An isolated short branch can be handled in probability space as long
    // as the observed pruning scales retain enough room above underflow.
    if (smallest_positive_rate < 0x1p-250 / ws.smallest_length)
      minimum_scale = 0x1p-960;
    const double communication_threshold = ace_weak_communication_ratio * largest_exit;
    if (smallest_positive_rate < communication_threshold)
      weak_communication = ace_communication(Q, communication_threshold).weak;
  }
  const auto exposure = generic_ard ? ace_generic_exposure(Q, par) : AceGenericExposure{};
  if (generic_ard) {
    short_length = exposure.short_length;
    long_length = exposure.long_length;
    minimum_scale = 0x1p-960;
  }
  const bool extreme_edges = ws.smallest_length < short_length || ws.largest_length > long_length;
  AceUniformization uniformization(Q);
  const auto log_prune_generic = [&]() {
    ++ws.stable_recoveries;
    return ace_log_pruning<std::vector<long double>>(edge, edge_length,
      tip_state, k, out_liks, marginal, false,
      [&](double length, std::vector<long double>& p) {
        return uniformization.transition_log(length, p);
      });
  };
  if (generic_ard && ws.smallest_length < short_length &&
      ace_short_log_required(Q, par, edge_length, ws.smallest_length, k, exposure))
    return log_prune_generic();
  const auto recover_er = [&]() {
    return par.n_elem==1 && std::isfinite(par[0]) && par[0]>=0 && ace_is_er(rate_index);
  };
  const bool er_direct = par.n_elem == 1 && n_edge > 0 &&
    ws.smallest_length * par[0] < ace_short_direct_exposure && recover_er();
  bool analytic_er = er_direct;
  bool stable = !analytic_er && (force_stable || exposure.weak || weak_communication ||
    (extreme_edges && (ws.largest_length < short_length || ws.smallest_length > long_length)) ||
    (check_near_absorbing && ace_near_absorbing_generator(Q)) ||
    (three_state_ard && ace_weak_incoming_state3(Q, largest_exit)));
  try {
    if (!stable && !analytic_er && !ace_eigen_decomp(Q, lambda, gamma, inv_gamma)) {
      analytic_er = recover_er(); stable = !analytic_er;
    }
  } catch (const std::runtime_error&) {
    analytic_er = recover_er(); stable = !analytic_er;
  }
  if (!stable && !analytic_er && !ace_stable_eigensystem(gamma,inv_gamma)) {
    analytic_er = recover_er(); stable = !analytic_er;
  }
  // The closed form is the primary calculation at small exposures. Preserve
  // the existing recovery count for actual spectral failures.
  if (analytic_er && !er_direct) ++ws.er_recoveries;
  if (stable || extreme_edges) ++ws.stable_recoveries;
  const auto transition_matrix = [&](const double length) {
    if ((exposure.weak || weak_communication || length < short_length || length > long_length) && !analytic_er) {
      arma::mat P;
      if (uniformization.transition(length, P)) return P;
    }
    if (stable) return ace_stable_transition(Q, length, uniformization);
    if (analytic_er) return ace_er_transition_matrix(k, par[0], length);
    return ace_transition_matrix(lambda, gamma, inv_gamma, length);
  };
  const auto recover_numerical_failure = [&]() {
    if (generic_ard && (stable || extreme_edges)) return log_prune_generic();
    if (analytic_er || !three_state_ard)
      return std::numeric_limits<double>::infinity();
    if (stable) {
      ++ws.stable_recoveries;
      return ace_log_pruning3(edge, edge_length, tip_state, Q, out_liks, marginal);
    }
    return ace_discrete_pruning_internal(edge, edge_length, tip_state, rate_index,
      par, out_liks, marginal, reuse_buffers, &ws, true, recovery_guard);
  };
  double log_comp = 0.0;
  AceTransitionWorkspace& transition_workspace = ws.transition;
  arma::vec& v_left_reuse = ws.left;
  arma::vec& v_right_reuse = ws.right;
  arma::vec& v_reuse = ws.product;
  if (reuse_buffers) {
    transition_workspace.reset(static_cast<arma::uword>(k));
  }
  // Fixed tip vectors repeat throughout a trait. Transform each distinct state
  // once with the SAME matrix-vector multiplication; branch exponentials and
  // the following product retain their original evaluation order.
  arma::cx_mat& tip_transformed = ws.tip_transformed;
  std::vector<bool>& transformed_ready = ws.transformed_ready;
  if (reuse_buffers && !analytic_er && !stable) {
    tip_transformed.set_size(k,k+1);
    transformed_ready.assign(k+1,false);
  }
  std::fill(ws.exp_ready.begin(),ws.exp_ready.end(),false);
  ws.batch_begin = ws.batch_end = 0;
  const AceExponentCache* eigen_exponents = NULL;
  if(reuse_buffers && !analytic_er && !stable && ws.eigen_exponents.prepare(lambda,edge_length,
      [](const std::complex<double>& value,const double length) {
        return ace_exponent_value(value,length);
      }))
    eigen_exponents = &ws.eigen_exponents;
  auto prepare_exponent_batch = [&](const int begin) {
    const bool mixed = !ws.exponent_edges.empty();
    const int count = mixed ? static_cast<int>(ws.exponent_edges.size()) : n_edge;
    const int end = std::min(count,begin+static_cast<int>(ws.exponent_batch.n_cols));
    const int threads = static_cast<int>(ws.exponent_workers.size());
    const int rounding = std::fegetround();
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
    {
      const int tid = omp_get_thread_num();
      const int previous_rounding = std::fegetround();
      if (previous_rounding != rounding) std::fesetround(rounding);
      arma::cx_vec& values = ws.exponent_workers[tid];
#pragma omp for schedule(static)
      for (int i=begin; i<end; ++i) {
        const int row = mixed ? ws.exponent_edges[i] : i;
        // Same exponent evaluator and element order as the serial ACE path.
        ace_exponents_reuse(lambda,edge_length(row),values);
        ws.exponent_batch.col(i-begin) = values;
      }
      if (previous_rounding != rounding) std::fesetround(previous_rounding);
    }
#else
    (void)threads;
    (void)rounding;
    for (int i=begin; i<end; ++i) {
      const int row = mixed ? ws.exponent_edges[i] : i;
      arma::cx_vec& values=ws.exponent_workers[0];
      ace_exponents_reuse(lambda,edge_length(row),values);
      ws.exponent_batch.col(i-begin) = values;
    }
#endif
    ws.batch_begin = begin; ws.batch_end = end;
  };
  const auto spectral_reuse = [&](const int child, const int edge_row, arma::vec& out) {
    const double length = edge_length(edge_row);
    int column = 0;
    const arma::cx_mat* cached = NULL;
    if (child < n_tip) {
      column = Rcpp::IntegerVector::is_na(tip_state[child]) ? k : tip_state[child]-1;
      if (!transformed_ready[column]) {
        for (int j=0; j<k; ++j)
          transition_workspace.child(j) = std::complex<double>(liks(child,j),0.0);
        tip_transformed.col(column) = inv_gamma * transition_workspace.child;
        transformed_ready[column] = true;
      }
      cached = &tip_transformed;
    }
    const int slot = ws.edge_exp_slot.empty() ? -1 : ws.edge_exp_slot[edge_row];
    if (slot >= 0 && !ws.exp_ready[slot]) {
      ace_exponents_reuse(lambda,length,transition_workspace.exp_lambda);
      ws.exponents.col(slot) = transition_workspace.exp_lambda;
      ws.exp_ready[slot] = true;
    }
    const arma::cx_mat* exponents = slot>=0 ? &ws.exponents : NULL;
    int exp_column = slot;
    if (slot<0 && !ws.exponent_workers.empty()) {
      const int work = ws.exponent_edges.empty() ? edge_row : -(slot+1);
      if (work>=ws.batch_end) prepare_exponent_batch(work);
      exponents = &ws.exponent_batch;
      exp_column = work-ws.batch_begin;
    }
    ace_transition_multiply_reuse(lambda,gamma,inv_gamma,liks,child,
                                  length,transition_workspace,out,cached,column,
                                  exponents,exp_column,eigen_exponents,edge_row);
  };
  const auto spectral_temporary = [&](const int child, const int edge_row, arma::vec& out) {
    out = ace_transition_multiply(lambda, gamma, inv_gamma, liks.row(child).t(), edge_length(edge_row));
  };
  const auto recovered_transition = [&](const int child, const int edge_row, arma::vec& out) {
    const double length = edge_length(edge_row);
    if (analytic_er) ace_er_transition_message(child, edge_row, k, par[0], length, ws, out);
    else if (stable || length < short_length || length > long_length)
      out = transition_matrix(length) * liks.row(child).t();
    else if (reuse_buffers) spectral_reuse(child, edge_row, out);
    else spectral_temporary(child, edge_row, out);
  };
  const auto prune = [&](const auto& transition) {
    v_left_reuse.set_size(k);
    v_right_reuse.set_size(k);
    v_reuse.set_size(k);
    for (int e = 0; e < n_edge; e += 2) {
      const int e_right = e + 1, anc = edge(e, 0) - 1;
      const int des_left = edge(e, 1) - 1, des_right = edge(e_right, 1) - 1;
      transition(des_left, e, v_left_reuse);
      transition(des_right, e_right, v_right_reuse);
      v_reuse = v_left_reuse % v_right_reuse;
      const double comp = arma::accu(v_reuse);
      if (!std::isfinite(comp) || comp <= minimum_scale) return false;
      liks.row(anc) = (v_reuse / comp).t();
      log_comp += std::log(comp);
    }
    return true;
  };
  const bool pruned = stable || analytic_er || extreme_edges ? prune(recovered_transition) :
    reuse_buffers ? prune(spectral_reuse) : prune(spectral_temporary);
  if (!pruned) return recover_numerical_failure();

  if (out_liks != NULL) {
    arma::mat lik_anc = liks.rows(n_tip, n_total - 1);
    if (marginal) {
      *out_liks = lik_anc;
    } else {
      // Historically every row was renormalized after EVERY sibling pair.
      // Defer those independent row operations until a row is read/returned.
      // Preserve exact floating-point behavior: stop at a fixed point, or skip
      // complete two-cycles (some nearly unit rows alternate indefinitely).
      // Merely normalizing each modified row once would change Delta's RNG
      // stream when rounding changes entropy endpoint jitter.
      std::vector<int> normalized_at(n_node, 0);
      arma::rowvec previous(k), current(k);
      auto normalize_to = [&](const int row, const int step) {
        int remaining = step - normalized_at[row];
        bool have_previous = false;
        while (remaining > 0) {
          double sum = lik_anc(row, 0);
          for (int col = 1; col < k; ++col) sum += lik_anc(row, col);
          if (sum == 0.0 || sum == 1.0) break;
          current = lik_anc.row(row);
          lik_anc.row(row) /= sum;
          --remaining;
          bool fixed = true, cycle = have_previous;
          for (int col = 0; col < k; ++col) {
            fixed = fixed && lik_anc(row, col) == current[col];
            cycle = cycle && lik_anc(row, col) == previous[col];
          }
          if (fixed) break;
          if (cycle) {
            if (remaining % 2) lik_anc.row(row) = current;
            break;
          }
          previous = current;
          have_previous = true;
        }
        normalized_at[row] = step;
      };
      // Q has parent states in rows. The child contribution at each parent
      // state is P * L_child, represented here as L_child * P.t(). Retain the
      // historical ER arithmetic exactly: its P is mathematically symmetric,
      // and changing its floating-point direction can alter Delta endpoint RNG.
      const bool er_downpass = ace_is_er(rate_index);
      const auto propagate = [&](const int parent, const int child, const arma::mat& P) {
        const arma::rowvec denom = er_downpass ?
          arma::rowvec(lik_anc.row(child) * P) :
          arma::rowvec(lik_anc.row(child) * P.t());
        arma::rowvec tmp;
        if (arma::any(denom == 0.0)) {
          if (er_downpass) return false;
          // A reducible ARD Q can make a parent state impossible. Its posterior
          // and child contribution are both zero, so that state's message is
          // zero rather than 0/0. A positive posterior with zero contribution
          // remains a numerical failure; do not silently discard its mass.
          tmp.zeros(k);
          for (int j = 0; j < k; ++j) {
            if (denom[j] != 0.0) tmp[j] = lik_anc(parent, j) / denom[j];
            else if (lik_anc(parent, j) != 0.0) return false;
          }
        } else tmp = lik_anc.row(parent) / denom;
        lik_anc.row(child) = (tmp * P) % lik_anc.row(child);
        return true;
      };
      int step = 0;
      for (int e = n_edge - 2; e >= 0; e -= 2) {
        const int e_right = e + 1;
        const int anc = edge(e, 0) - n_tip - 1;
        normalize_to(anc, step);

        const int des_left = edge(e, 1) - n_tip - 1;
        if (des_left >= 0) {
          normalize_to(des_left, step);
          const arma::mat P = transition_matrix(edge_length(e));
          if (!propagate(anc, des_left, P))
            return recover_numerical_failure();
        }

        const int des_right = edge(e_right, 1) - n_tip - 1;
        if (des_right >= 0) {
          normalize_to(des_right, step);
          const arma::mat P = transition_matrix(edge_length(e_right));
          if (!propagate(anc, des_right, P))
            return recover_numerical_failure();
        }

        ++step;
      }
      for (int row = 0; row < n_node; ++row) normalize_to(row, step);
      *out_liks = lik_anc;
    }
    const double tolerance=std::min(1e-12,8.0*k*std::numeric_limits<double>::epsilon());
    for (arma::uword i=0; i<out_liks->n_rows; ++i) {
      double total=0; bool outside=false, invalid=false;
      for (int j=0; j<k; ++j) {
        const double p=(*out_liks)(i,j); total+=p;
        outside=outside || p<0 || p>1;
        invalid=invalid || !std::isfinite(p) || p < -tolerance || p > 1+tolerance;
      }
      invalid=invalid || std::abs(total-1)>tolerance;
      if (invalid) {
        if (!stable && !analytic_er) return ace_discrete_pruning_internal(edge,edge_length,
          tip_state,rate_index,par,out_liks,marginal,reuse_buffers,&ws,true,recovery_guard);
        return recover_numerical_failure();
      }
      if (outside) {
        out_liks->row(i)=arma::clamp(out_liks->row(i),0.0,1.0);
        out_liks->row(i)/=arma::accu(out_liks->row(i));
        ++ws.probability_recoveries;
      }
    }
  }

  return -2.0 * log_comp;
}

struct DeltaEntropyRecovery {
  int below = 0, above = 0;
  double maximum_correction = 0;
};

double delta_entropy_tolerance(const int k) {
  return std::min(1e-12,8.0*k*std::numeric_limits<double>::epsilon());
}

// Called only for a tiny out-of-range entropy. Do not change healthy rows or
// their arithmetic, and never normalize malformed probabilities into validity.
bool delta_entropy_repairable_row(const arma::mat& probabilities, const int row,
                                  const double tolerance) {
  double total = 0;
  for (arma::uword j=0; j<probabilities.n_cols; ++j) {
    const double p = probabilities(row,j);
    if (!std::isfinite(p) || p<0 || p>1) return false;
    total+=p;
  }
  return std::abs(total-1)<=tolerance;
}

arma::vec delta_entropy_internal(const arma::mat& probabilities,
                                 const int entropy_type,
                                 DeltaEntropyRecovery* recovered = NULL) {
  const int n = static_cast<int>(probabilities.n_rows);
  const int k = static_cast<int>(probabilities.n_cols);
  if (k < 2) {
    Rcpp::stop("Delta requires at least two states.");
  }

  arma::vec out(n, arma::fill::zeros);
  const double kd = static_cast<double>(k);
  const double uniform = 1.0 / kd;
  // Same log(k) value, shared across nodes; do not replace division with a
  // reciprocal multiply, which can alter endpoint rounding and Delta's RNG.
  const double log_k = entropy_type==2 ? std::log(kd) : 0;
  const double tolerance = delta_entropy_tolerance(k);
  DeltaEntropyRecovery recovery;

  for (int i = 0; i < n; ++i) {
    // Validate every row, including rows whose entropy happens to be interior.
    // This precedes ALL endpoint draws and does not renormalize healthy rows.
    if (!delta_entropy_repairable_row(probabilities,i,tolerance))
      Rcpp::stop("Delta probabilities are invalid and cannot be repaired as roundoff.");
    if (entropy_type == 1) {
      double total = 0.0;
      for (int j = 0; j < k; ++j) {
        double p = probabilities(i, j);
        if (p > uniform) {
          p = p / (1.0 - kd) - 1.0 / (1.0 - kd);
        }
        total += p;
      }
      out(i) = total;
    } else if (entropy_type == 2) {
      double total = 0.0;
      for (int j = 0; j < k; ++j) {
        const double p = probabilities(i, j);
        if (p > 0.0) {
          total -= p * std::log(p);
        }
      }
      out(i) = total / log_k;
    } else {
      double sumsq = 0.0;
      for (int j = 0; j < k; ++j) {
        const double p = probabilities(i, j);
        sumsq += p * p;
      }
      out(i) = ((1.0 - sumsq) * kd) / (kd - 1.0);
    }
  }

  bool has_zero = false;
  bool has_one = false;
  for (int i = 0; i < n; ++i) {
    const double value = out(i);
    // Most nodes are interior. Fuse validation and endpoint detection instead
    // of making every healthy node perform four comparisons.
    if (value>0 && value<1) continue;
    if (value==0) { has_zero=true; continue; }
    if (value==1) { has_one=true; continue; }
    // All three normalized entropy definitions have range [0,1]. Only repair
    // a machine-scale excursion supported by a valid probability row.
    const double endpoint = value<0 ? 0 : 1;
    const double correction = std::abs(value-endpoint);
    if (!std::isfinite(value) || correction>tolerance ||
        !delta_entropy_repairable_row(probabilities,i,tolerance))
      Rcpp::stop("Delta entropy is outside [0, 1] and cannot be repaired as roundoff.");
    if (endpoint==0) { ++recovery.below; has_zero=true; }
    else { ++recovery.above; has_one=true; }
    recovery.maximum_correction=std::max(recovery.maximum_correction,correction);
    out(i)=endpoint;
  }
  if (recovered!=NULL) *recovered=recovery;
  if (recovery.below+recovery.above>0)
    Rcpp::warning("Delta repaired entropy roundoff in %d row(s) before endpoint jitter.",
      recovery.below+recovery.above);
  if (has_zero) {
    const double eps = R::runif(0.0, 1.0) / 10000.0;
    for (int i = 0; i < n; ++i) {
      if (out(i) == 0.0) out(i) += eps;
    }
  }
  if (has_one) {
    const double eps = R::runif(0.0, 1.0) / 10000.0;
    for (int i = 0; i < n; ++i) {
      if (out(i) == 1.0) out(i) -= eps;
    }
  }
  return out;
}

// Fixed, valid (0,1) acceptance bounds: reuse R's generator and endpoint
// rejection without generic runif bounds/scaling. Keep the conditional draw.
inline double delta_unif_open() {
  double u;
  do { u=::unif_rand(); } while (u<=0 || u>=1);
  return u;
}

// Lognormal random-walk MH for the Beta likelihood and independent exponential
// priors on the raw alpha/beta parameters. Cache accepted-state lgamma values.
double delta_mh_update(const double value, const double other,
                      double& gamma_value, double& gamma_sum,
                      double& log_value,
                      const double n, const double penalty,
                      const double proposal_sd, const bool alpha_update) {
  const double current = n * (gamma_sum - gamma_value) - value * penalty;
  const double log_candidate = R::rnorm(log_value, proposal_sd);
  const double candidate = std::exp(log_candidate);
  // Reject invalid proposals once: retrying would condition the proposal law.
  if (!std::isfinite(candidate) || candidate <= 0.0) return value;
  const double proposed_sum = std::lgamma(alpha_update ? candidate + other : other + candidate);
  const double proposed_value = std::lgamma(candidate);
  const double proposed = n * (proposed_sum - proposed_value) - candidate * penalty;
  const double log_ratio = proposed - current + log_candidate - log_value;
  bool accept = false;
  if (std::isfinite(log_ratio)) {
    accept = log_ratio >= 0.0 || std::log(delta_unif_open()) < log_ratio;
  } else if (std::isfinite(proposed_sum) && std::isfinite(proposed_value) &&
      std::isfinite(gamma_sum) && std::isfinite(gamma_value)) {
    // The separate log scores can overflow even when their difference
    // gives an unambiguous acceptance decision. Cancel before multiplying
    // and use a common scale for the MH ratio and the acceptance threshold.
    const long double scale = std::max({1.0, penalty, std::abs(proposed_sum),
      std::abs(proposed_value), std::abs(gamma_sum), std::abs(gamma_value)});
    const long double gamma_change = (static_cast<long double>(proposed_sum) - gamma_sum) / scale -
      (static_cast<long double>(proposed_value) - gamma_value) / scale;
    const long double scaled_ratio = n * gamma_change -
      (static_cast<long double>(candidate) - value) * (penalty / scale) +
      (static_cast<long double>(log_candidate) - log_value) / scale;
    accept = !std::isnan(scaled_ratio) &&
      (scaled_ratio >= 0 || std::log(delta_unif_open()) / scale < scaled_ratio);
  }
  if (!accept) return value;
  gamma_value = proposed_value;
  gamma_sum = proposed_sum;
  // Cache log(exp(log_candidate)) so the next proposal receives the
  // original argument obtained by taking the log of the accepted value.
  log_value = std::log(candidate);
  return candidate;
}

struct DeltaSavedSum {
  double total = 0.0;
  bool scaled = false;

  void add(double numerator, double denominator, double n_saved) {
    if (!scaled) {
      const double next = total + numerator / denominator;
      if (std::isfinite(next)) {
        total = next;
        return;
      }
      total /= n_saved;
      scaled = true;
    }
    // Divide before forming the ratio: even one draw can overflow although
    // its contribution to the mean is finite.
    total += (numerator / n_saved) / denominator;
  }

  double mean_with(const DeltaSavedSum& other, double n_saved) const {
    if (!scaled && !other.scaled) {
      const double sum = total + other.total;
      if (std::isfinite(sum)) return sum / n_saved;
    }
    return (scaled ? total : total / n_saved) +
      (other.scaled ? other.total : other.total / n_saved);
  }
};

struct DeltaChainSums {
  DeltaSavedSum alpha, beta, ratio;
  int saved = 0;
};

DeltaChainSums delta_chain_sums(double alpha,
                           double beta,
                           const arma::vec& x,
                           const double lambda0,
                           const double proposal_sd,
                           const int sim,
                           const int thin,
                           const int burn,
                           const double total_saved,
                           const double sum_log_x,
                           const double sum_log_1_minus_x,
                           double* alpha_trace,
                           double* beta_trace) {
  DeltaChainSums sums;
  double gamma_alpha = std::lgamma(alpha), gamma_beta = std::lgamma(beta);
  double gamma_sum = std::lgamma(alpha + beta);
  double log_alpha = std::log(alpha), log_beta = std::log(beta);
  const double n = static_cast<double>(x.n_elem);
  const double alpha_penalty = lambda0 - sum_log_x;
  const double beta_penalty = lambda0 - sum_log_1_minus_x;
  int until_save = burn;

  for (int iter = 0; iter < sim; ++iter) {
    if ((iter & 16383) == 0) Rcpp::checkUserInterrupt();
    alpha = delta_mh_update(
      alpha, beta, gamma_alpha, gamma_sum, log_alpha, n, alpha_penalty, proposal_sd, true
    );
    beta = delta_mh_update(
      beta, alpha, gamma_beta, gamma_sum, log_beta, n, beta_penalty, proposal_sd, false
    );

    // First save at burn, then every thin iterations. Avoid a division in
    // every sampler step without changing the saved floating-point sums.
    if (--until_save == 0) {
      until_save = thin;
      if (alpha_trace != nullptr) {
        const std::size_t trace_index = static_cast<std::size_t>(sums.saved);
        alpha_trace[trace_index] = alpha;
        beta_trace[trace_index] = beta;
      }
      sums.alpha.add(alpha, 1.0, total_saved);
      sums.beta.add(beta, 1.0, total_saved);
      sums.ratio.add(beta, alpha, total_saved);
      ++sums.saved;
    }
  }

  return sums;
}

PruningLayout pruning_layout(const Rcpp::IntegerMatrix& edge, const int n_tip) {
  const int n_edge = edge.nrow(), limit = std::numeric_limits<int>::max();
  if (n_edge >= limit - 1) {
    Rcpp::stop("tree has too many nodes for an integer representation.");
  }
  const int n_total = n_edge + 1;
  if (n_total <= n_tip) Rcpp::stop("edge must contain internal nodes.");
  std::vector<unsigned char> used(n_total + 1), visited(n_total + 1);
  bool polytomy = false;
  int root = 0;
  for (int row = 0; row < n_edge;) {
    const int parent = edge(row, 0), begin = row;
    if (parent == limit) Rcpp::stop("tree has too many nodes for an integer representation.");
    if (parent <= n_tip || parent > n_total || visited[parent]) {
      Rcpp::stop("invalid edge parent or pruning group.");
    }
    do {
      const int child = edge(row, 1);
      if (child == limit) Rcpp::stop("tree has too many nodes for an integer representation.");
      if (child < 1 || child > n_total || used[child]) {
        Rcpp::stop("edge must contain each non-root node as a child exactly once.");
      }
      if (child > n_tip && !visited[child]) {
        Rcpp::stop("tree edges must be in pruning order.");
      }
      used[child] = 1;
      ++row;
    } while (row < n_edge && edge(row, 0) == parent);
    visited[parent] = 1;
    polytomy = polytomy || row - begin > 2;
    root = parent;
  }
  return {n_total, root, polytomy};
}

arma::vec phylo_d_sum_binary_batch(const arma::mat& states,
                                   const Rcpp::IntegerMatrix& edge,
                                   const arma::vec& edge_length,
                                   const int n_tip,
                                   const int n_threads) {
  const fastphylosig::DContrasts contrasts =
    fastphylosig::DContrasts::from_edges(edge, edge_length.memptr(), n_tip);
  std::vector<double> work;
  return arma::vec(contrasts.batch(states.memptr(), states.n_cols, n_threads, work));
}

} // namespace

// [[Rcpp::export]]
arma::vec fast_k_chol_batch_cpp(const arma::mat& X,
                                const arma::mat& cholC,
                                const double traceC) {
  if (X.n_rows != cholC.n_rows || cholC.n_rows != cholC.n_cols) {
    Rcpp::stop("X rows must match the square cholC matrix.");
  }

  const arma::vec ones(cholC.n_rows, arma::fill::ones);
  const arma::vec inv_one = chol_solve_upper(cholC, ones);
  const double sum_invC = arma::accu(inv_one);
  const int n = static_cast<int>(cholC.n_rows);
  const double norm_const =
    (traceC - static_cast<double>(n) / sum_invC) /
    static_cast<double>(n - 1);

  return k_stats_chol_matrix(
    X, cholC, inv_one, norm_const, sum_invC
  );
}

// [[Rcpp::export]]
Rcpp::List fast_k_chol_permutation_cpp(
    const arma::mat& X,
    const arma::mat& cholC,
    const double traceC,
    const Rcpp::IntegerMatrix& permutations,
    const int n_threads = 1) {
  if (X.n_rows != cholC.n_rows || cholC.n_rows != cholC.n_cols) {
    Rcpp::stop("X rows must match the square cholC matrix.");
  }
  if (permutations.ncol() != static_cast<int>(X.n_rows)) {
    Rcpp::stop("permutations must have one column per species.");
  }

  const int nsim = permutations.nrow();
  const int n = permutations.ncol();
  const int p = static_cast<int>(X.n_cols);
  const arma::imat perms = Rcpp::as<arma::imat>(permutations);
  for (int i = 0; i < nsim; ++i) {
    for (int r = 0; r < n; ++r) {
      const int idx = perms(i, r);
      if (idx < 1 || idx > n) {
        Rcpp::stop("permutations must contain 1-based indices in 1:n.");
      }
    }
  }

  const arma::vec ones(cholC.n_rows, arma::fill::ones);
  const arma::vec inv_one = chol_solve_upper(cholC, ones);
  const double sum_invC = arma::accu(inv_one);
  const double norm_const =
    (traceC - static_cast<double>(n) / sum_invC) /
    static_cast<double>(n - 1);
  const int n_threads_eff = effective_threads(n_threads);

  const arma::vec observed = k_stats_chol_matrix(
    X, cholC, inv_one, norm_const, sum_invC
  );
  arma::vec ge_count(p, arma::fill::zeros);
  arma::mat sim_k(nsim, p);

#ifdef _OPENMP
  if (n_threads_eff > 1) {
    std::vector<arma::vec> local_counts(n_threads_eff);
    for (int t = 0; t < n_threads_eff; ++t) local_counts[t].zeros(p);
#pragma omp parallel num_threads(n_threads_eff)
    {
      const int tid = omp_get_thread_num();
      arma::mat permuted(n, p);
      arma::vec kval;
#pragma omp for schedule(static)
      for (int i = 0; i < nsim; ++i) {
        for (int r = 0; r < n; ++r) {
          permuted.row(r) = X.row(perms(i, r) - 1);
        }
        kval = k_stats_chol_matrix(
          permuted, cholC, inv_one, norm_const, sum_invC
        );
        sim_k.row(i) = kval.t();
        for (int j = 0; j < p; ++j) {
          if (fastphylosig::inclusive_upper_tail(kval(j), observed(j))) {
            local_counts[tid](j) += 1.0;
          }
        }
      }
    }
    for (int t = 0; t < n_threads_eff; ++t) ge_count += local_counts[t];
  } else
#endif
  {
    arma::mat permuted(n, p);
    for (int i = 0; i < nsim; ++i) {
      for (int r = 0; r < n; ++r) {
        permuted.row(r) = X.row(perms(i, r) - 1);
      }
      const arma::vec kval = k_stats_chol_matrix(
        permuted, cholC, inv_one, norm_const, sum_invC
      );
      sim_k.row(i) = kval.t();
      for (int j = 0; j < p; ++j) {
        if (fastphylosig::inclusive_upper_tail(kval(j), observed(j))) {
          ge_count(j) += 1.0;
        }
      }
    }
  }
  arma::vec p_value = ge_count / static_cast<double>(nsim);

  return Rcpp::List::create(
    Rcpp::Named("K") = observed,
    Rcpp::Named("P") = p_value,
    Rcpp::Named("sim_K") = sim_k
  );
}

// [[Rcpp::export]]
Rcpp::List fast_k_chol_permutation_p_cpp(
    const arma::mat& X,
    const arma::mat& cholC,
    const double traceC,
    const Rcpp::IntegerMatrix& permutations,
    const int n_threads = 1) {
  if (X.n_rows != cholC.n_rows || cholC.n_rows != cholC.n_cols) {
    Rcpp::stop("X rows must match the square cholC matrix.");
  }
  if (permutations.ncol() != static_cast<int>(X.n_rows)) {
    Rcpp::stop("permutations must have one column per species.");
  }

  const int nsim = permutations.nrow();
  const int n = permutations.ncol();
  const int p = static_cast<int>(X.n_cols);
  const arma::imat perms = Rcpp::as<arma::imat>(permutations);
  for (int i = 0; i < nsim; ++i) {
    for (int r = 0; r < n; ++r) {
      const int idx = perms(i, r);
      if (idx < 1 || idx > n) {
        Rcpp::stop("permutations must contain 1-based indices in 1:n.");
      }
    }
  }

  const arma::vec ones(cholC.n_rows, arma::fill::ones);
  const arma::vec inv_one = chol_solve_upper(cholC, ones);
  const double sum_invC = arma::accu(inv_one);
  const double norm_const =
    (traceC - static_cast<double>(n) / sum_invC) /
    static_cast<double>(n - 1);
  const int n_threads_eff = effective_threads(n_threads);

  const arma::vec observed = k_stats_chol_matrix(
    X, cholC, inv_one, norm_const, sum_invC
  );
  arma::vec ge_count(p, arma::fill::zeros);

#ifdef _OPENMP
  if (n_threads_eff > 1) {
    std::vector<arma::vec> local_counts(n_threads_eff);
    for (int t = 0; t < n_threads_eff; ++t) local_counts[t].zeros(p);
#pragma omp parallel num_threads(n_threads_eff)
    {
      const int tid = omp_get_thread_num();
      arma::mat permuted(n, p);
      arma::vec kval;
#pragma omp for schedule(static)
      for (int i = 0; i < nsim; ++i) {
        for (int r = 0; r < n; ++r) {
          permuted.row(r) = X.row(perms(i, r) - 1);
        }
        kval = k_stats_chol_matrix(
          permuted, cholC, inv_one, norm_const, sum_invC
        );
        for (int j = 0; j < p; ++j) {
          if (fastphylosig::inclusive_upper_tail(kval(j), observed(j))) {
            local_counts[tid](j) += 1.0;
          }
        }
      }
    }
    for (int t = 0; t < n_threads_eff; ++t) ge_count += local_counts[t];
  } else
#endif
  {
    arma::mat permuted(n, p);
    for (int i = 0; i < nsim; ++i) {
      for (int r = 0; r < n; ++r) {
        permuted.row(r) = X.row(perms(i, r) - 1);
      }
      const arma::vec kval = k_stats_chol_matrix(
        permuted, cholC, inv_one, norm_const, sum_invC
      );
      for (int j = 0; j < p; ++j) {
        if (fastphylosig::inclusive_upper_tail(kval(j), observed(j))) {
          ge_count(j) += 1.0;
        }
      }
    }
  }
  arma::vec p_value = ge_count / static_cast<double>(nsim);

  return Rcpp::List::create(
    Rcpp::Named("K") = observed,
    Rcpp::Named("P") = p_value
  );
}

// [[Rcpp::export]]
double lambda_loglik_cpp(const double lambda,
                         const arma::mat& C,
                         const arma::vec& y) {
  if (C.n_rows != C.n_cols || C.n_rows != y.n_elem) {
    Rcpp::stop("C must be square and match y length.");
  }
  return lambda_loglik_internal(lambda, C, y);
}

// [[Rcpp::export]]
double lambda_loglik_spectral_cpp(
    const double lambda,
    const arma::vec& eigval,
    const arma::mat& eigvec,
    const arma::vec& inv_sqrt_diag,
    const double log_diag,
    const arma::vec& y) {
  return lambda_loglik_spectral_internal(
    lambda, eigval, eigvec, inv_sqrt_diag, log_diag, y
  );
}

// [[Rcpp::export]]
double lambda_loglik_spectral_projected_cpp(
    const double lambda,
    const arma::vec& eigval,
    const arma::vec& wproj,
    const arma::vec& zproj,
    const double log_diag) {
  return lambda_loglik_spectral_projected_internal(
    lambda, eigval, wproj, zproj, log_diag
  );
}

// [[Rcpp::export]]
arma::mat lambda_loglik_spectral_projected_batch_cpp(
    const arma::vec& lambda,
    const arma::vec& eigval,
    const arma::vec& wproj,
    const arma::mat& zproj,
    const double log_diag,
    const int n_threads = 1) {
  return lambda_loglik_spectral_projected_batch_internal(
    lambda, eigval, wproj, zproj, log_diag, n_threads
  );
}

// [[Rcpp::export]]
arma::vec phylo_d_sums_cpp(const arma::mat& states,
                           const Rcpp::IntegerMatrix& edge,
                           const arma::vec& edge_length,
                           const int n_tip,
                           const int n_threads = 1,
                           const bool legacy_polytomy = true) {
  const int n_edge = edge.nrow();
  const int n_col = static_cast<int>(states.n_cols);
  if (n_tip < 1 || states.n_rows != static_cast<arma::uword>(n_tip)) {
    Rcpp::stop("states must have one row per tip.");
  }
  if (edge.ncol() != 2 || edge_length.n_elem != static_cast<arma::uword>(n_edge)) {
    Rcpp::stop("edge must be a two-column matrix matching edge_length.");
  }

  const auto layout = pruning_layout(edge, n_tip);
  if (n_col == 0) return arma::vec();
  if (!layout.polytomy) {
    // A single traversal shares topology and adjusted branch lengths across
    // all simulation columns.  The arithmetic order remains column-wise.
    return phylo_d_sum_binary_batch(
      states, edge, edge_length, n_tip, n_threads
    );
  }

  const int root = layout.root, max_node = layout.n_total;

  arma::mat node_value(max_node - n_tip, n_col, arma::fill::none);
  const auto child_value = [&](int node) {
    return node <= n_tip ? states.row(node - 1) : node_value.row(node - n_tip - 1);
  };
  arma::vec sums(n_col, arma::fill::zeros);
  arma::vec edge_len = edge_length;
  fastphylosig::normalize_d_lengths(edge_len.memptr(), edge_len.n_elem);

  std::vector<int> child_to_edge(max_node + 1, -1);
  for (int i = 0; i < n_edge; ++i) {
    child_to_edge[edge(i, 1)] = i;
  }

  int row = 0;
  while (row < n_edge) {
    const int parent = edge(row, 0);
    std::vector<int> children;
    std::vector<double> bl;
    while (row < n_edge && edge(row, 0) == parent) {
      children.push_back(edge(row, 1));
      bl.push_back(edge_len(row));
      ++row;
    }

    const int n_child = static_cast<int>(children.size());
    if (n_child < 2) {
      if (n_child == 1) {
        node_value.row(parent - n_tip - 1) = child_value(children[0]);
      }
      continue;
    }

    arma::rowvec curr_nv(n_col, arma::fill::zeros);
    arma::rowvec curr_contr(n_col, arma::fill::zeros);
    double curr_bl_adj = 0.0;

    if (n_child == 2) {
      const double inv0 = 1.0 / bl[0];
      const double inv1 = 1.0 / bl[1];
      const double denom = inv0 + inv1;
      if (std::isfinite(denom)) {
        curr_nv = (child_value(children[0]) * inv0 + child_value(children[1]) * inv1) / denom;
      } else {
        const double scale = std::max(bl[0], bl[1]);
        const double a = bl[0] / scale, b = bl[1] / scale;
        curr_nv = (child_value(children[0]) * b + child_value(children[1]) * a) / (a + b);
      }
      curr_contr =
        arma::abs(child_value(children[0]) - curr_nv) +
        arma::abs(child_value(children[1]) - curr_nv);
      curr_bl_adj = fastphylosig::d_harmonic_variance(bl[0], bl[1]);
    } else if (!legacy_polytomy ||
               *std::min_element(bl.begin(), bl.end()) <
                 n_child * std::numeric_limits<double>::min()) {
      // Inverse-variance mean, independent of which simulation was first.
      // The smallest branch scales the weights to [0, 1].
      const double scale = *std::min_element(bl.begin(), bl.end());
      double total = 0;
      for (int i = 0; i < n_child; ++i) {
        const double weight = scale / bl[i];
        curr_nv += child_value(children[i]) * weight;
        total += weight;
      }
      curr_nv /= total;
      for (int i = 0; i < n_child; ++i)
        curr_contr += arma::abs(child_value(children[i]) - curr_nv);
      curr_bl_adj = scale / total;
    } else {
      const int ref_col = (n_col > 1) ? 1 : 0; // caper uses ref.var = "V1".
      std::vector<double> rv(n_child);
      double mean_rv = 0.0;
      for (int i = 0; i < n_child; ++i) {
        rv[i] = child_value(children[i])[ref_col];
        mean_rv += rv[i];
      }
      mean_rv /= static_cast<double>(n_child);

      double var_rv = 0.0;
      for (int i = 0; i < n_child; ++i) {
        const double diff = rv[i] - mean_rv;
        var_rv += diff * diff;
      }
      if (n_child > 1) {
        var_rv /= static_cast<double>(n_child - 1);
      }

      std::vector<int> group(n_child, 0);
      if (var_rv < std::numeric_limits<double>::epsilon()) {
        group[0] = 1;
      } else {
        for (int i = 0; i < n_child; ++i) {
          group[i] = (rv[i] > mean_rv) ? 1 : 0;
        }
      }

      arma::rowvec sum0(n_col, arma::fill::zeros);
      arma::rowvec sum1(n_col, arma::fill::zeros);
      double w0 = 0.0;
      double w1 = 0.0;
      for (int i = 0; i < n_child; ++i) {
        const double inv = 1.0 / bl[i];
        if (group[i]) {
          sum1 += child_value(children[i]) * inv;
          w1 += inv;
        } else {
          sum0 += child_value(children[i]) * inv;
          w0 += inv;
        }
      }
      if (w0 <= 0.0 || w1 <= 0.0) {
        Rcpp::stop("Invalid polytomy split in phylo.d calculation.");
      }

      const arma::rowvec sub0 = sum0 / w0;
      const arma::rowvec sub1 = sum1 / w1;
      curr_nv = (sub0 * w0 + sub1 * w1) / (w0 + w1);
      for (int i = 0; i < n_child; ++i) {
        curr_contr += arma::abs(child_value(children[i]) - curr_nv);
      }
      curr_bl_adj = 1.0 / (w0 + w1);
    }

    node_value.row(parent - n_tip - 1) = curr_nv;
    sums += curr_contr.t();

    if (parent != root) {
      const int parent_edge = child_to_edge[parent];
      if (parent_edge >= 0) {
        edge_len(parent_edge) += curr_bl_adj;
      }
    }
  }

  return sums;
}

// [[Rcpp::export]]
Rcpp::IntegerMatrix brownian_threshold_cpp(const arma::mat& samples,
                                           const double prop_state1) {
  const int n = static_cast<int>(samples.n_rows);
  const int p = static_cast<int>(samples.n_cols);
  Rcpp::IntegerMatrix out(n, p);

  if (!std::isfinite(prop_state1) || prop_state1 < 0.0 || prop_state1 > 1.0) {
    Rcpp::stop("prop_state1 must be in [0, 1].");
  }

  std::vector<double> values(n);
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i < n; ++i) {
      values[i] = samples(i, j);
    }
    std::sort(values.begin(), values.end());
    const double threshold =
      fastphylosig::quantile_type7_sorted(values, prop_state1);

    for (int i = 0; i < n; ++i) {
      out(i, j) = samples(i, j) < threshold ? 1 : 0;
    }
  }
  return out;
}

// [[Rcpp::export]]
Rcpp::IntegerMatrix brownian_tree_threshold_cpp(
    const Rcpp::IntegerMatrix& edge,
    const arma::vec& edge_length,
    const int n_tip,
    const int nsim,
    const double prop_state1) {
  const int n_edge = edge.nrow();
  if (edge.ncol() != 2 ||
      edge_length.n_elem != static_cast<arma::uword>(n_edge)) {
    Rcpp::stop("edge must be a two-column matrix matching edge_length.");
  }
  if (n_tip < 1 || nsim < 1) {
    Rcpp::stop("n_tip and nsim must be positive.");
  }
  if (!std::isfinite(prop_state1) || prop_state1 < 0.0 || prop_state1 > 1.0) {
    Rcpp::stop("prop_state1 must be in [0, 1].");
  }

  const Rcpp::NumericVector lengths(edge_length.begin(), edge_length.end());
  const Rcpp::List tree = compile_tree_cpp(edge, lengths, Rcpp::IntegerVector::create(n_tip));
  const int max_node = Rcpp::as<int>(tree["n_total"]), root = Rcpp::as<int>(tree["root"]);
  const Rcpp::IntegerVector child_ptr = tree["child_ptr"], children = tree["children"];
  const Rcpp::NumericVector branches = tree["branch_length_by_node"];
  std::vector<double> branch_sd(max_node + 1);
  bool positive_branches = true;
  for (int child : children) {
    const double length = branches[child - 1];
    positive_branches = positive_branches && length > 0.0;
    branch_sd[child] = std::sqrt(length);
  }

  Rcpp::IntegerMatrix out(n_tip, nsim);
  fastphylosig::DBrownianRanks ranks(n_tip, max_node + 1, 1);
  std::vector<int> stack;
  stack.reserve(max_node);

  for (int sim = 0; sim < nsim; ++sim) {
    if ((sim & 31) == 0) Rcpp::checkUserInterrupt();
    ranks.reset(root);
    stack.push_back(root);

    while (!stack.empty()) {
      const int parent = stack.back();
      stack.pop_back();
      for (int k = child_ptr[parent - 1] - 1; k < child_ptr[parent] - 1; ++k) {
        const int child = children[k];
        ranks.advance(child, parent, branch_sd[child] * R::rnorm(0.0, 1.0));
        if (child > n_tip) stack.push_back(child);
      }
    }

    ranks.threshold(prop_state1, positive_branches,
                    INTEGER(out) + static_cast<R_xlen_t>(sim) * n_tip);
  }

  return out;
}

namespace {
// Uses the ACE rate-matrix and transition routines in this translation unit.
// The immutable transitions and mutable node states live only for one scan.
struct HeterogeneityMkWorkspace {
  int nt, nn, k, root;
  std::vector<int> pre, parent, state, transition;
  std::vector<double> transition_lengths;
  arma::cube cumulative;
  HeterogeneityMkWorkspace(const Rcpp::List& core,
      const Rcpp::IntegerMatrix& index, const arma::vec& rates) {
    nt = Rcpp::as<int>(core["n_tip"]); nn = Rcpp::as<int>(core["n_total"]);
    k = index.nrow();
    const int root_id = Rcpp::as<int>(core["root"]);
    pre = Rcpp::as<std::vector<int>>(core["preorder"]);
    parent = Rcpp::as<std::vector<int>>(core["parent"]);
    const Rcpp::NumericVector branch = core["branch_length_by_node"];
    bool independent_er = rates.n_elem==1 && rates[0]==R_PosInf;
    if (independent_er) for (int i=0; i<k; ++i) for (int j=0; j<index.ncol(); ++j)
      if (index(i,j)!=(i==j ? 0 : 1)) independent_er=false;
    if (nt < 2 || nn <= nt || k < 2 || index.ncol() != k ||
        pre.size() != static_cast<size_t>(nn) || parent.size() != pre.size() ||
        branch.size() != nn || root_id <= nt || root_id > nn || pre[0] != root_id ||
        parent[root_id - 1] != 0 || (!rates.is_finite() && !independent_er) || arma::any(rates < 0))
      Rcpp::stop("invalid common Mk simulation workspace");
    root = root_id - 1;
    // Equal branch lengths have exactly the same transition matrix for a
    // fixed Q. Pool them without rounding lengths or changing probabilities.
    // Sorting integer node IDs avoids one hash-node allocation per branch.
    transition.resize(nn, -1);
    std::vector<int> unique;
    {
      std::vector<bool> seen(nn, false);
      for (int pos = 0; pos < nn; ++pos) {
        if ((pos & 1023) == 0) Rcpp::checkUserInterrupt();
        const int id = pre[pos];
        if (id < 1 || id > nn || seen[id - 1]) Rcpp::stop("invalid Mk preorder");
        const int node = id - 1;
        seen[node] = true;
        if (!pos) continue;
        const int p = parent[node];
        if (p <= nt || p > nn || p == id || !seen[p - 1] ||
            !std::isfinite(branch[node]) || branch[node] < 0)
          Rcpp::stop("invalid Mk branch/parent");
        unique.push_back(node);
      }
    }
    std::sort(unique.begin(), unique.end(), [&](int a, int b) { return branch[a] < branch[b]; });
    size_t count = 0;
    double previous = -1;
    for (int node : unique) {
      if (branch[node] != previous) {
        previous = branch[node]; unique[count++] = node;
      }
      transition[node] = count - 1;
    }
    unique.resize(count);
    if (static_cast<double>(unique.size()) * k * k * sizeof(double) > 64.0*1024*1024)
      Rcpp::stop("common Mk transition cache exceeds 64 MiB for distinct branch lengths; reduce tree size or state count");
    arma::mat Q;
    if (!independent_er) Q = ace_build_q(index, rates);
    arma::cx_vec lambda; arma::cx_mat gamma, inverse;
    const bool ard3 = k == 3 && rates.n_elem == 6;
    const bool er = rates.n_elem == 1 && ace_is_er(index);
    const auto exposure_guard = !ard3 && rates.n_elem > 1 ?
      ace_generic_exposure(Q, rates) : AceGenericExposure{};
    const double largest_exit = ard3 ? ace_largest_exit3(Q) : 0;
    const double short_length = ard3 ? ace_short_branch_limit(largest_exit, rates.min()) :
      exposure_guard.short_length;
    const double communication_threshold = ace_weak_communication_ratio * largest_exit;
    const bool weak_communication = ard3 && rates.min() < communication_threshold &&
      ace_communication(Q, communication_threshold).weak;
    const bool weak = exposure_guard.weak || weak_communication || (ard3 &&
      (ace_near_absorbing_generator(Q) || ace_weak_incoming_state3(Q, largest_exit)));
    bool eigen = false;
    if (!independent_er && !weak) try {
      eigen = ace_eigen_decomp(Q, lambda, gamma, inverse);
      if (eigen) eigen = ace_stable_eigensystem(gamma, inverse);
    } catch (const std::runtime_error&) { eigen = false; }
    cumulative.set_size(k, k, unique.size());
    transition_lengths.resize(unique.size());
    AceUniformization uniformization(Q);
    for (size_t slice = 0; slice < unique.size(); ++slice) {
      if ((slice & 1023) == 0) Rcpp::checkUserInterrupt();
      const double length = branch[unique[slice]];
      transition_lengths[slice] = length;
      arma::mat P;
      if (length == 0) P.eye(k, k);
      else if (independent_er) { P.ones(k, k); P /= k; }
      else if (er && rates[0] * length < ace_short_direct_exposure)
        P = ace_er_transition_matrix(k, rates[0], length);
      else {
        const bool extreme = length < short_length || length > exposure_guard.long_length ||
          (ard3 && largest_exit * length > ace_long_exposure);
        if (extreme || exposure_guard.weak || weak_communication) uniformization.transition(length, P);
        else if (eigen) P = ace_transition_matrix(lambda, gamma, inverse, length);
        if (P.is_empty() || !ace_valid_transition(P))
          P = ace_stable_transition(Q, length, uniformization);
      }
      if (!ace_valid_transition(P))
        Rcpp::stop("common Mk transition probabilities are numerically invalid");
      for (int i = 0; i < k; ++i) {
        double total = 0;
        for (int j = 0; j < k; ++j) total += std::max(0.0, P(i,j));
        double cdf = 0;
        for (int j = 0; j < k; ++j) {
          cdf += std::max(0.0, P(i,j))/total;
          cumulative(i,j,slice) = j == k - 1 ? 1.0 : cdf;
        }
      }
    }
    state.resize(nn);
  }
};

SEXP mk_workspace_tag() {
  static const SEXP tag = Rf_install("fastphylosig_mk_workspace");
  return tag;
}

Rcpp::XPtr<HeterogeneityMkWorkspace> mk_workspace_pointer(SEXP pointer) {
  if (TYPEOF(pointer) != EXTPTRSXP || R_ExternalPtrTag(pointer) != mk_workspace_tag())
    Rcpp::stop("invalid common Mk workspace");
  return Rcpp::XPtr<HeterogeneityMkWorkspace>(pointer);
}
}

// [[Rcpp::export(rng = false)]]
SEXP heterogeneity_mk_prepare_cpp(const Rcpp::List& core,
    const Rcpp::IntegerMatrix& rate_index, const arma::vec& rates) {
  Rcpp::XPtr<HeterogeneityMkWorkspace> pointer(
    new HeterogeneityMkWorkspace(core, rate_index, rates), true, mk_workspace_tag());
  pointer.attr("class") = "fastphylosig_mk_workspace";
  return pointer;
}

// [[Rcpp::export(rng = false)]]
void heterogeneity_mk_release_cpp(SEXP workspace) {
  mk_workspace_pointer(workspace).release();
}

// [[Rcpp::export]]
Rcpp::IntegerMatrix heterogeneity_mk_simulate_cpp(SEXP workspace, const int nsim) {
  auto ptr = mk_workspace_pointer(workspace);
  if (ptr.get() == nullptr || nsim < 1)
    Rcpp::stop("invalid common Mk simulation request");
  HeterogeneityMkWorkspace& w = *ptr;
  if (static_cast<double>(w.nt)*nsim > std::numeric_limits<int>::max())
    Rcpp::stop("common Mk simulation output is too large");
  Rcpp::IntegerMatrix out(w.nt, nsim);
  for (int b = 0; b < nsim; ++b) {
    Rcpp::checkUserInterrupt();
    w.state[w.root] = std::min(w.k-1, static_cast<int>(R::runif(0, w.k)));
    for (int pos = 1; pos < w.nn; ++pos) {
      if ((pos & 8191) == 0) Rcpp::checkUserInterrupt();
      const int node = w.pre[pos] - 1, p = w.parent[node] - 1;
      const double u = R::runif(0, 1);
      int state = 0;
      while (state < w.k - 1 && u >= w.cumulative(w.state[p], state, w.transition[node])) ++state;
      w.state[node] = state;
    }
    for (int tip = 0; tip < w.nt; ++tip) out(tip,b) = w.state[tip]+1;
  }
  return out;
}

// The proposal density must describe the actual normalized CDF sampler, not
// a separate eigensystem evaluation. This read-only operation consumes no RNG.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix heterogeneity_mk_loglik_bounds_cpp(SEXP workspace,
    const Rcpp::List& core, const Rcpp::IntegerMatrix& states) {
  auto w = mk_workspace_pointer(workspace);
  if(!w.get())Rcpp::stop("released common Mk workspace");
  hetero_bounds::Tree tree(core,w->k);
  if(tree.nt!=w->nt || tree.nn!=w->nn || tree.root!=w->root ||
     tree.pre!=w->pre || tree.parent!=w->parent)
    Rcpp::stop("proposal workspace and tree do not match");
  std::vector<std::vector<hetero_bounds::I>> p(tree.lengths.size());
  for(int node:tree.pre) {
    --node;if(node==tree.root)continue;
    const int id = tree.length_id[node], source = w->transition[node];
    if (tree.lengths[id] != w->transition_lengths[source])
      Rcpp::stop("proposal workspace and tree branch lengths do not match");
    auto& slice=p[id];if(!slice.empty())continue;
    slice.resize(tree.k*tree.k);
    for(int i=0;i<tree.k;++i) {
      double previous=0;
      for(int j=0;j<tree.k;++j) {
        const double a=hetero_bounds::sampler_cdf(w->cumulative(i,j,source),previous);
        slice[i*tree.k+j]=hetero_bounds::prob(hetero_bounds::sub(hetero_bounds::I(a),hetero_bounds::I(previous)));
        previous=a;
      }
    }
  }
  return hetero_bounds::matrix(tree.likelihood(states,p));
}

// Enter the RNG scope once per fit, just as the original first objective call
// did (including initialization when .Random.seed is absent). No draws occur.
// [[Rcpp::export]]
SEXP fast_ace_fit_prepare_cpp(const Rcpp::IntegerMatrix& edge,
                              const arma::vec& edge_length,
                              const Rcpp::IntegerVector& tip_state,
                              const Rcpp::IntegerMatrix& rate_index,
                              const int n_threads = 0) {
  if (n_threads < 0) Rcpp::stop("n_threads must be non-negative (0 selects automatic threads).");
  ace_validate_pruning(edge, edge_length, tip_state, rate_index);
  return Rcpp::XPtr<AceFitWorkspace>(new AceFitWorkspace(
    edge,edge_length,tip_state,rate_index,n_threads),true,ace_fit_tag());
}

// [[Rcpp::export(rng = false)]]
double fast_ace_fit_deviance_cpp(SEXP prepared, const arma::vec& par,
                               const bool recovery_guard = false) {
  auto ws = ace_fit_pointer(prepared);
  if (ws.get() == NULL) Rcpp::stop("ACE fit workspace has been released.");
  if (arma::any(par < 0.0) || !par.is_finite()) return 1e50;
  const double dev = ace_discrete_pruning_internal(
    ws->edge, ws->edge_length, ws->tip_state, ws->rate_index, par,
    NULL, false, true, &ws->scratch, false, recovery_guard);
  return std::isfinite(dev) ? dev : 1e50;
}

// [[Rcpp::export(rng = false)]]
double fast_ace_er_deviance_cpp(SEXP prepared, double rate) {
  auto w = ace_fit_pointer(prepared);
  if (w.get()==NULL) Rcpp::stop("ACE fit workspace has been released.");
  ace_er_reference_check(*w);
  return ace_er_reference_deviance(*w,rate);
}

// Explicit experimental common-Q fit, never used for observed Delta or ACE.
// [[Rcpp::export(rng = false)]]
Rcpp::List fast_ace_er_reference_cpp(SEXP prepared) {
  auto w = ace_fit_pointer(prepared);
  if (w.get()==NULL) Rcpp::stop("ACE fit workspace has been released.");
  ace_er_reference_check(*w);
  const double eps=std::numeric_limits<double>::epsilon(), k=w->rate_index.nrow();
  const double lower=std::max(std::log(std::numeric_limits<double>::min()),
    std::log(eps)-std::log(k)-std::log(w->edge_length.max()));
  const double upper=std::min(std::log(std::numeric_limits<double>::max())-1,
    std::log(-std::log(eps))-std::log(k)-std::log(w->edge_length.min()));
  const int intervals=std::max(2,static_cast<int>(std::ceil((upper-lower)/std::log(2.0))));
  int evaluations=0;
  const auto objective=[&](double q) {
    if ((++evaluations & 31)==0) Rcpp::checkUserInterrupt();
    return ace_er_reference_deviance(*w,q);
  };
  const double zero=objective(0), independent=objective(R_PosInf);
  double best=std::min(zero,independent), rate=zero<=independent ? 0 : R_PosInf;
  const double tie=1e-10*(1+std::abs(independent));
  const auto select=[&](double q,double value) {
    if (value<best-tie) { best=value; rate=q; }
  };
  std::vector<double> grid(intervals+1), values(intervals+1);
  for (int i=0; i<=intervals; ++i) {
    grid[i]=lower+(upper-lower)*i/intervals;
    values[i]=objective(std::exp(grid[i]));
    select(std::exp(grid[i]),values[i]);
  }
  for (int i=1; i<intervals; ++i)
    if (values[i]<=values[i-1] && values[i]<=values[i+1] &&
        (values[i]<values[i-1]-tie || values[i]<values[i+1]-tie)) {
      const double point=brent_minimize(grid[i-1],grid[i+1],1e-8,
        [&](double x) { return objective(std::exp(x)); });
      const double q=std::exp(point); select(q,objective(q));
    }
  const std::string endpoint=rate==0 ? "zero" : (std::isinf(rate) ? "independent" : "interior");
  return Rcpp::List::create(Rcpp::Named("rates")=Rcpp::NumericVector::create(rate),
    Rcpp::Named("loglik")=-.5*best,
    Rcpp::Named("convergence")=std::isfinite(best) ? 0 : 1,
    Rcpp::Named("diagnostics")=Rcpp::List::create(
      Rcpp::Named("method")="ER log-grid + Brent (analytic transitions)",
      Rcpp::Named("endpoint")=endpoint,
      Rcpp::Named("independence_deviance_gap")=independent-best,
      Rcpp::Named("uniform_root_loglik")=-.5*best-std::log(k),
      Rcpp::Named("objective_evaluations")=evaluations,
      Rcpp::Named("grid_points")=intervals+1));
}

// Same RNG-scope boundary as preparation: states change between fits, while
// topology/rate mapping and exact exponent slots remain immutable.
// [[Rcpp::export]]
void fast_ace_fit_update_cpp(SEXP prepared, const Rcpp::IntegerVector& states) {
  auto ws = ace_fit_pointer(prepared);
  if (ws.get() == NULL) Rcpp::stop("ACE fit workspace has been released.");
  if (states.size() != ws->tip_state.size()) Rcpp::stop("ACE state count does not match the prepared tree.");
  const int k = ws->rate_index.nrow();
  for (int state : states) if (!Rcpp::IntegerVector::is_na(state) && (state < 1 || state > k))
    Rcpp::stop("tip_state values must be 1-based state indices.");
  std::copy(states.begin(),states.end(),ws->tip_state.begin());
  ws->scratch.initialized = false;
  ws->scratch.er_recoveries = 0;
  ws->scratch.stable_recoveries = ws->scratch.probability_recoveries = 0;
}

// One read per fit, no RNG scope and no per-objective R callbacks.
// [[Rcpp::export(rng = false)]]
double fast_ace_fit_recoveries_cpp(SEXP prepared) {
  auto ws = ace_fit_pointer(prepared);
  if (ws.get() == NULL) Rcpp::stop("ACE fit workspace has been released.");
  return ws->scratch.er_recoveries;
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector fast_ace_fit_stability_cpp(SEXP prepared) {
  auto ws = ace_fit_pointer(prepared);
  if (ws.get() == NULL) Rcpp::stop("ACE fit workspace has been released.");
  return Rcpp::NumericVector::create(ws->scratch.stable_recoveries,
    ws->scratch.probability_recoveries);
}

// [[Rcpp::export]]
Rcpp::List fast_ace_fit_liks_cpp(SEXP prepared, const arma::vec& par,
                                const bool marginal = false,
                                const bool recovery_guard = false) {
  auto ws = ace_fit_pointer(prepared);
  if (ws.get() == NULL) Rcpp::stop("ACE fit workspace has been released.");
  if (arma::any(par < 0.0) || !par.is_finite()) Rcpp::stop("par must be finite and non-negative.");
  arma::mat likelihood;
  const double dev = ace_discrete_pruning_internal(ws->edge,ws->edge_length,
    ws->tip_state,ws->rate_index,par,&likelihood,marginal,true,&ws->scratch,false,recovery_guard);
  if (!std::isfinite(dev)) Rcpp::stop("ancestral likelihood calculation failed.");
  return Rcpp::List::create(Rcpp::Named("deviance")=dev,
    Rcpp::Named("loglik")=-.5*dev,Rcpp::Named("lik.anc")=likelihood);
}

// Storage budget counts owned buffers, not R data or allocator overhead.
// [[Rcpp::export(rng = false)]]
double fast_ace_fit_bytes_cpp(SEXP prepared) {
  auto ptr = ace_fit_pointer(prepared);
  if (ptr.get() == NULL) return 0;
  const AceFitWorkspace& w = *ptr;
  const AcePruningWorkspace& s = w.scratch;
  double bytes = sizeof(w) + sizeof(int)*(w.edge.size()+w.rate_index.size()+w.tip_state.size())
    + sizeof(double)*(w.edge_length.n_elem+s.liks.n_elem+s.left.n_elem+s.right.n_elem+s.product.n_elem);
  bytes += sizeof(std::complex<double>)*(s.lambda.n_elem+s.gamma.n_elem+s.inv_gamma.n_elem+
    s.tip_transformed.n_elem+s.exponents.n_elem+s.exponent_batch.n_elem+
    s.transition.child.n_elem+s.transition.transformed.n_elem+
    s.transition.exp_lambda.n_elem+s.transition.gamma_transformed.n_elem);
  for (const auto& worker : s.exponent_workers) bytes += sizeof(std::complex<double>)*worker.n_elem;
  bytes += sizeof(int)*(s.edge_exp_slot.capacity()+s.exponent_edges.capacity())+
    (s.transformed_ready.capacity()+s.exp_ready.capacity()+7)/8;
  return bytes+s.eigen_exponents.bytes();
}

// [[Rcpp::export(rng = false)]]
void fast_ace_fit_release_cpp(SEXP prepared) {
  auto ws = ace_fit_pointer(prepared);
  ws.release();
}

// [[Rcpp::export]]
Rcpp::NumericVector fast_ace_discrete_deviance_cpp(const Rcpp::IntegerMatrix& edge,
                                      const arma::vec& edge_length,
                                      const Rcpp::IntegerVector& tip_state,
                                       const Rcpp::IntegerMatrix& rate_index,
                                       const arma::vec& par,
                                       const bool reuse_buffers = false) {
  if (arma::any(par < 0.0) || !par.is_finite()) {
    return Rcpp::NumericVector::create(1e50);
  }
  AcePruningWorkspace scratch;
  const double dev = ace_discrete_pruning_internal(
    edge, edge_length, tip_state, rate_index, par, NULL, false, reuse_buffers, &scratch
  );
  Rcpp::NumericVector value = Rcpp::NumericVector::create(std::isfinite(dev) ? dev : 1e50);
  if (scratch.er_recoveries) value.attr("er_recoveries")=static_cast<double>(scratch.er_recoveries);
  if (scratch.stable_recoveries) value.attr("stable_recoveries")=static_cast<double>(scratch.stable_recoveries);
  return value;
}

// [[Rcpp::export]]
Rcpp::List fast_ace_discrete_liks_cpp(const Rcpp::IntegerMatrix& edge,
                                      const arma::vec& edge_length,
                                      const Rcpp::IntegerVector& tip_state,
                                      const Rcpp::IntegerMatrix& rate_index,
                                       const arma::vec& par,
                                       const bool marginal = false,
                                       const bool reuse_buffers = false) {
  if (arma::any(par < 0.0) || !par.is_finite()) {
    Rcpp::stop("par must be finite and non-negative.");
  }
  arma::mat lik_anc;
  AcePruningWorkspace scratch;
  const double dev = ace_discrete_pruning_internal(
    edge, edge_length, tip_state, rate_index, par, &lik_anc, marginal,
    reuse_buffers, &scratch
  );
  if (!std::isfinite(dev)) {
    Rcpp::stop("ancestral likelihood calculation failed.");
  }
  Rcpp::List value = Rcpp::List::create(
    Rcpp::Named("deviance") = dev,
    Rcpp::Named("loglik") = -0.5 * dev,
    Rcpp::Named("lik.anc") = lik_anc
  );
  if (scratch.er_recoveries) value["er_recoveries"]=static_cast<double>(scratch.er_recoveries);
  if (scratch.stable_recoveries) value["stable_recoveries"]=static_cast<double>(scratch.stable_recoveries);
  if (scratch.probability_recoveries) value["probability_recoveries"]=static_cast<double>(scratch.probability_recoveries);
  return value;
}

// [[Rcpp::export]]
arma::vec delta_entropy_cpp(const arma::mat& probabilities,
                            const int entropy_type) {
  if (!probabilities.is_finite()) {
    Rcpp::stop("probabilities must be finite.");
  }
  return delta_entropy_internal(probabilities, entropy_type);
}

// [[Rcpp::export]]
Rcpp::List delta_mcmc_cpp(const arma::mat& probabilities,
                          const double lambda0,
                          const double proposal_sd,
                          const int sim,
                          const int thin,
                          const int burn,
                          const int entropy_type,
                          const bool return_chains = true) {
  if (sim < 1 || thin < 1 || burn < 1 || burn > sim) {
    Rcpp::stop("sim, thin, and burn must satisfy 1 <= burn <= sim.");
  }
  if (!std::isfinite(lambda0) || !std::isfinite(proposal_sd) ||
      lambda0 <= 0.0 || proposal_sd <= 0.0) {
    Rcpp::stop("lambda0 and proposal_sd must be finite and positive.");
  }

  DeltaEntropyRecovery recovery;
  arma::vec x = delta_entropy_internal(probabilities, entropy_type, &recovery);
  if (arma::any(x <= 0.0) || arma::any(x >= 1.0) || !x.is_finite()) {
    Rcpp::stop("Delta entropies must be finite and strictly inside (0, 1).");
  }

  const double sum_log_x = arma::accu(arma::log(x));
  const double sum_log_1_minus_x = arma::accu(arma::log(1.0 - x));

  // Write each chain directly to its R output column. The save counter
  // starts at burn and resets to thin, so each column receives exactly
  // 1 + (sim - burn) / thin entries.
  const int saved_per_chain = 1 + (sim - burn) / thin;
  const double total_saved = 2.0 * saved_per_chain;
  const int n_saved_rows = return_chains ? saved_per_chain : 0;
  const int n_chain = return_chains ? 2 : 0;
  Rcpp::NumericMatrix alpha_trace(Rcpp::no_init(n_saved_rows, n_chain));
  Rcpp::NumericMatrix beta_trace(Rcpp::no_init(n_saved_rows, n_chain));

  // Explicit sequencing makes the initialization RNG contract portable.
  const double alpha1 = R::rexp(1.0), beta1 = R::rexp(1.0);
  const DeltaChainSums chain1 = delta_chain_sums(
    alpha1, beta1, x, lambda0, proposal_sd, sim, thin, burn, total_saved,
    sum_log_x, sum_log_1_minus_x,
    return_chains ? alpha_trace.begin() : nullptr,
    return_chains ? beta_trace.begin() : nullptr
  );
  const double alpha2 = R::rexp(1.0), beta2 = R::rexp(1.0);
  const DeltaChainSums chain2 = delta_chain_sums(
    alpha2, beta2, x, lambda0, proposal_sd, sim, thin, burn, total_saved,
    sum_log_x, sum_log_1_minus_x,
    return_chains ? alpha_trace.begin() + saved_per_chain : nullptr,
    return_chains ? beta_trace.begin() + saved_per_chain : nullptr
  );

  const double alpha_mean = chain1.alpha.mean_with(chain2.alpha, total_saved);
  const double beta_mean = chain1.beta.mean_with(chain2.beta, total_saved);
  const double delta = chain1.ratio.mean_with(chain2.ratio, total_saved);

  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("delta") = delta,
    Rcpp::Named("alpha_mean") = alpha_mean,
    Rcpp::Named("beta_mean") = beta_mean,
    Rcpp::Named("n_saved") = total_saved,
    Rcpp::Named("entropy") = x
  );
  if (recovery.below+recovery.above>0)
    out["entropy_recovery"]=Rcpp::List::create(
      Rcpp::Named("below")=recovery.below,Rcpp::Named("above")=recovery.above,
      Rcpp::Named("maximum_correction")=recovery.maximum_correction,
      Rcpp::Named("tolerance")=delta_entropy_tolerance(probabilities.n_cols));
  out["alpha_chain"] = alpha_trace;
  out["beta_chain"] = beta_trace;
  return out;
}
