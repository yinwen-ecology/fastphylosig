\name{fast_ace}
\alias{fast_ace}
\title{Fast discrete ancestral-state reconstruction}
\usage{
fast_ace(x, phy = NULL, type = "discrete", method = "ML", CI = TRUE,
  model = c("ER", "ARD"), kappa = 1, ip = 0.1, marginal = FALSE,
  prepared = NULL, progress = interactive())
}
\arguments{
\item{x}{Categorical trait vector or one-column matrix with one value per tip.
Names on a vector or row names on a matrix must be unique and match the
species in \code{phy$tip.label}. Values are reordered by species when names
are supplied. Unnamed values follow tree-tip order.}
\item{phy}{A rooted, fully dichotomous \code{"phylo"} object with finite,
strictly positive branch lengths.}
\item{type}{Currently only \code{"discrete"} is supported.}
\item{method}{Currently only \code{"ML"} is supported.}
\item{CI}{Whether to return ancestral likelihoods in \code{lik.anc}.}
\item{model}{Discrete transition model, \code{"ER"} or \code{"ARD"};
the default is \code{"ER"}.}
\item{kappa}{Optional branch-length exponent, matching \code{ape::ace()}.}
\item{ip}{Initial value for transition-rate optimization.}
\item{marginal}{Whether to return marginal likelihoods. The default
\code{FALSE} matches the default path used by \code{ape::ace()}.}
\item{prepared}{An optional object returned by \code{prepare_tree()}. When
supplied, it supplies a validated phylogenetic tree and takes precedence over
\code{phy}. V2 integrity is checked before cached evidence is reused. The ACE likelihood itself
uses the tree edges and does not require the dense covariance cache.}
\item{progress}{Whether to report method-level progress stages and elapsed
runtime. Defaults to \code{interactive()}. Setting this to \code{FALSE}
suppresses progress messages; warnings and errors are still signalled.}
}
\description{
Optimized subset of \code{ape::ace()} for discrete maximum-likelihood
ancestral-state reconstruction. The statistical target follows
\code{ape::ace(type = "discrete", method = "ML")} for \code{"ER"} and
\code{"ARD"} models, while the repeated pruning likelihood calculation is
implemented in Rcpp/RcppArmadillo. ARD full-tree ancestral probabilities use
the row-generator transition convention. Rate standard errors use observed
likelihood information. These two corrections intentionally differ from legacy
\code{ape::ace()} downpass and deviance-Hessian standard errors.
}
\details{
Discrete fits retain the spectral pruning arithmetic for ordinary
eigensystems. Defective or ill-conditioned eigensystems use deterministic
matrix-exponential recovery; recovery counts are distinct from final optimizer
nonconvergence. Returned ancestral probability rows must be finite,
normalized and inside [0,1]. Only machine-scale boundary excursions may be
clipped and renormalized; material invalidity triggers a stable recomputation
or an explicit failure. These abnormal paths can change estimates; no random
starts or random numerical recovery are used.
Equivalent likelihoods can be reported with a converged recovery fit.
Optimizer starts and rate vectors in diagnostic output use the supplied tree's
inverse branch-length units.

Three-state ARD checks whether any root state can reach all observed tip
states. Short or long branch exposures use a stochastic matrix exponential
when spectral subtraction or eigenvalue error would lose accuracy. If
positive likelihood products would underflow, pruning uses log probabilities.
At extreme log-likelihood magnitudes, ancestral probabilities can be
unavailable when the working precision cannot resolve their odds.

Likelihood-only fits (\code{CI = FALSE}, including Delta's internal ACE fits)
reuse a private native workspace. Sufficiently large uncached branch-length
workloads evaluate independent complex exponent vectors in OpenMP batches
bounded by 2 MiB. Matrix products, pruning accumulation and optimizer calls
retain their sequential order. No random draws occur in the parallel region.
The \code{fastphylosig.ace_threads} option defaults to \code{0L} and selects at
most two threads. Set this option to \code{1L} for serial fitting,
or a positive integer to request more threads, capped by the OpenMP runtime
limit. Small fits, builds without OpenMP and nested OpenMP calls use the serial
path. Exactly repeated branch lengths use an exponent-vector cache bounded by
64 MiB per fitting workspace, with capacity determined by state count and
actual element size. This bounds exponent storage, not total memory;
mixed-length fits batch only the remaining uncached branches using a compact
worklist. The activation threshold counts uncached work, so a large tree with
very few uncached branches does not incur parallel startup costs.
The default \code{CI = TRUE} path is unaffected by this thread option.
Optimization uses \code{stats::nlminb}. Some BLAS implementations, including
MKL 2026.2, can give different optimizer trajectories when the alignment of
internal work arrays changes, even if likelihoods at identical rates agree
exactly. Changing thread or workspace settings therefore does not guarantee
bit-for-bit equality of fitted rates, ancestor probabilities or downstream
Delta draws. Keep the software/BLAS configuration and controls fixed, inspect
convergence diagnostics, and assess sensitivity in weakly identified ARD fits.

With \code{marginal = FALSE}, ancestor probabilities condition on all observed
tips under a uniform root prior; \code{marginal = TRUE} returns scaled subtree
likelihoods. In the full-tree downpass, a child's contribution for each parent
state is \eqn{P L}, where \eqn{P = \exp(Qt)} has parent states in rows. Impossible
ARD parent states with zero posterior and zero child contribution send zero
messages. A positive posterior with zero contribution remains a failure.
ER and ARD use the observed tip partition to choose a stable computational
state order and restore the original labels on output. ER fits near the
independent-state likelihood plateau are flagged in
\code{diagnostics$rate_identification}. Extreme common branch-length units
are normalized before fitting, and rates and standard errors are returned
in the input units when representable.

The deviance objective is negative twice log likelihood, so its Hessian divided
by two is the observed information. Returned rate standard errors account for
this factor. If the numerical Hessian is non-finite, not positive definite, or
cannot be reliably inverted, the entire \code{se} vector is \code{NaN} and one
warning is issued; fitted rates and ancestral probabilities remain available.
Positive inverse diagonal entries alone do not establish a valid covariance
matrix. Boundary or unidentifiable fits can have unavailable standard errors;
even a positive-definite Hessian does not make Wald inference valid at boundaries.
}
\value{
An \code{ace}-like object containing \code{loglik}, \code{rates}, numerical
rate standard errors in \code{se}, \code{index.matrix}, optimizer status, and,
when \code{CI = TRUE}, \code{lik.anc}. A \code{timing} attribute and list
field report elapsed runtime in seconds.
}
\seealso{\code{fast_delta()}, \code{fast_signal()}}
\examples{
set.seed(5)
tree <- ape::rtree(30)
x <- ape::rTraitDisc(tree, model = "ER", k = 3, rate = 1,
                     states = letters[1:3])
fast_ace(x, tree, model = "ER")
}
