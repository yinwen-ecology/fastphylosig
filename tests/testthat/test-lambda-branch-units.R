test_that("lambda common branch units do not discard representable likelihoods", {
  set.seed(17)
  tree <- ape::rtree(20)
  x <- setNames(rnorm(20),tree$tip.label)
  make_core <- function(z) compile_tree_cpp(z$edge,z$edge.length,length(z$tip.label))
  core <- make_core(tree)
  grid <- c(0,.1,.25,.75,1)
  reference <- fast_lambda_tree_fixed_cpp(core,matrix(x),grid)
  public_ref <- fast_lambda(tree,x,test=TRUE,progress=FALSE)
  for (s in c(1e-309,1.9e-309,1e-300,2^-1020,2^1000)) {
    z <- tree; z$edge.length <- z$edge.length*s
    expect_true(all(is.finite(z$edge.length)&z$edge.length>0))
    got <- fast_lambda_tree_fixed_cpp(make_core(z),cbind(x,x*1e-200,x*1e200),grid)
    expect_true(all(got$valid))
    expect_equal(got$logLik[,1],reference$logLik[,1],tolerance=1e-10)
    expect_equal(got$logLik[,2],reference$logLik[,1]+20*200*log(10),tolerance=1e-10)
    expect_equal(got$logLik[,3],reference$logLik[,1]-20*200*log(10),tolerance=1e-10)
    expect_equal(got$gls_mean[,1],reference$gls_mean[,1],tolerance=1e-10)
    a <- suppressWarnings(fast_lambda(z,x,test=TRUE,progress=FALSE))
    expect_equal(a$lambda,public_ref$lambda,tolerance=1e-5)
    expect_equal(a$logL,public_ref$logL,tolerance=1e-10)
    expect_equal(a$P,public_ref$P,tolerance=1e-8)
    expect_true(is.finite(a$lambda)&is.finite(a$P))
    if(s==1e-309) expect_match(a$message,"sigma2 exceeds double range")
  }
})

test_that("joint branch and trait scaling preserves finite diffusion variance", {
  set.seed(27)
  tr <- ape::rtree(20); x <- rnorm(20)
  core <- function(z) compile_tree_cpp(z$edge,z$edge.length,20L)
  a <- fast_lambda_tree_fixed_cpp(core(tr),matrix(x),c(0,.4,1))
  z <- tr; z$edge.length <- z$edge.length*2^-1020
  b <- fast_lambda_tree_fixed_cpp(core(z),matrix(x*2^-510),c(0,.4,1))
  expect_true(all(b$valid))
  expect_equal(b$sigma2,a$sigma2,tolerance=1e-10)
  expect_equal(b$logLik,a$logLik+20*510*log(2),tolerance=1e-10)
})

test_that("pooled ML and REML and bootstrap are invariant to common branch units", {
  set.seed(917)
  trees <- list(ape::rtree(12),ape::rtree(14))
  cores <- function(ts) lapply(ts,function(z) compile_tree_cpp(z$edge,z$edge.length,length(z$tip.label)))
  values <- lapply(trees,function(z)rnorm(length(z$tip.label)))
  scaled <- lapply(trees,function(z){z$edge.length<-z$edge.length*2^-1020;z})
  for(reml in c(FALSE,TRUE)) {
    set.seed(1); a<-heterogeneity_lambda_calibrate_cpp(cores(trees),values,.1,3L,TRUE,reml,.4)
    set.seed(1); b<-heterogeneity_lambda_calibrate_cpp(cores(scaled),values,.1,3L,TRUE,reml,.4)
    expect_equal(b$null_logLik,a$null_logLik,tolerance=1e-10)
    expect_equal(b$lambda_common,a$lambda_common,tolerance=1e-10)
    expect_equal(b$P_heterogeneity,a$P_heterogeneity,tolerance=1e-10)
    expect_length(b$null,3L)
    expect_equal(b$null,a$null,tolerance=1e-5)
  }
})

test_that("the spectral reference remains valid under extreme common branch scaling", {
  set.seed(128)
  tree <- ape::rtree(30L)
  x <- ape::rTraitCont(tree)[tree$tip.label]
  fit <- function(tr) .fast_signal_with_engine(tr, x, method = "lambda",
    test = TRUE, engine = "spectral", verbose = FALSE, lambda_profile = FALSE)
  basis <- function(tr) .lambda_spectral_cache(ape::vcv.phylo(tr))$values
  reference <- fit(tree)
  for (s in c(2^-650, 2^650)) {
    scaled <- tree
    scaled$edge.length <- s * scaled$edge.length
    value <- fit(scaled)
    expect_equal(basis(scaled), basis(tree), tolerance = 1e-13)
    expect_equal(value$lambda, reference$lambda, tolerance = 1e-10)
    expect_equal(value$logL, reference$logL, tolerance = 1e-10)
    expect_equal(value$P, reference$P, tolerance = 1e-10)
  }
})

test_that("a serialized spectral cache from before scale recovery is refreshed", {
  set.seed(128)
  tree <- ape::rtree(30L)
  expected <- .lambda_spectral_cache(ape::vcv.phylo(tree))$values
  tree$edge.length <- tree$edge.length * 2^650
  ctx <- prepare_tree(tree)
  key <- .tree_mask_key(seq_len(ctx$n_tip), ctx$n_tip)
  payload <- .prepare_numerical_payload(tree, need_lambda = TRUE)
  payload$lambda_spectral$values[] <- 0
  attr(payload$lambda_spectral, "stable_branch_scaling") <- NULL
  invisible(.cache_store_payload(ctx, key, payload))

  reopened <- unserialize(serialize(ctx, NULL))
  group <- .prepared_tree_subset(reopened, need_lambda = TRUE)
  expect_equal(group$lambda_spectral$values, expected, tolerance = 1e-13)
  expect_identical(get(key, reopened$numerical_cache)$lambda_spectral, group$lambda_spectral)
  expect_equal(cache_info(reopened)$bytes_used, .payload_bytes(group))
})

test_that("common branch scaling preserves short heterogeneous edges", {
  tree <- ape::stree(4L, "balanced")
  stem <- 2^400
  x <- c(0, 1, 0, 0)
  for (pair in list(c(1.25, 1.375), c(1, 2))) {
    terminal <- c(pair, 3, 3) * 2^-674
    tree$edge.length <- ifelse(tree$edge[, 2L] <= 4L, terminal[tree$edge[, 2L]], stem)
    core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
    # Independent two-block calculation for the two cherries at lambda = 1.
    pairs <- c(sum(terminal[1:2]), sum(terminal[3:4]))
    variance <- stem + terminal[c(1L, 3L)] * (terminal[c(2L, 4L)] / pairs)
    pair_mean <- c(terminal[1L] / pairs[1L], 0)
    gls_mean <- sum(pair_mean / variance) / sum(1 / variance)
    quadratic <- 1 / pairs[1L] + diff(pair_mean)^2 / sum(variance)
    logdet <- sum(log(pairs) + log(variance))
    log_likelihood <- -.5 * (4 * (1 + log(2 * pi) + log(quadratic / 4)) + logdet)

    fit <- fast_lambda_tree_fixed_cpp(core, matrix(x), 1)
    expect_true(fit$valid[1L])
    expect_equal(fit$gls_mean[1L], gls_mean, tolerance = 1e-12)
    expect_equal(fit$sigma2[1L] / (quadratic / 4), 1, tolerance = 1e-12)
    expect_equal(fit$logLik[1L], log_likelihood, tolerance = 1e-12)

    k <- fast_k_tree_batch_cpp(core, matrix(x))
    expect_equal(k$gls_mean[1L], gls_mean, tolerance = 1e-12)
    expect_equal(k$denominator[1L] / quadratic, 1, tolerance = 1e-12)
    d <- suppressWarnings(fast_d(tree, setNames(x, tree$tip.label),
      nsim = 11L, progress = FALSE))
    expect_equal(d$Parameters$Observed, 1 + pair_mean[1L], tolerance = 1e-12)
  }
})

test_that("lambda restores variance units before narrowing an extreme quadratic", {
  tree <- ape::stree(4L, "balanced")
  result <- function(stem, terminal, x) {
    tree$edge.length <- ifelse(tree$edge[, 2L] <= 4L, terminal, stem)
    core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
    fast_lambda_tree_fixed_cpp(core, matrix(x), 1)
  }
  # For two equal-length cherries, log|C| is twice the log of the
  # within-cherry contrast variance plus the log of its mean variance.
  verify <- function(fit, stem, terminal, sigma2, mean) {
    logdet <- 2 * (log(2 * terminal) + log(stem + terminal / 2))
    loglik <- -.5 * (4 * (1 + log(2 * pi) + log(sigma2)) + logdet)
    expect_true(fit$valid[1L])
    expect_identical(fit$status[1L], "ok")
    expect_equal(fit$sigma2[1L] / sigma2, 1, tolerance = 5e-12)
    expect_equal(fit$gls_mean[1L] / mean, 1, tolerance = 1e-12)
    expect_lt(abs(fit$logLik[1L] - loglik), 1e-8)
  }

  # The normalized quadratic exceeds the double exponent range.
  stem <- 2^400
  terminal <- 2^-620
  x <- c(0, 64, 0, 0)
  verify(result(stem, terminal, x), stem, terminal, 64^2 / (8 * terminal), 16)

  # Normalizing the trait can push the working quadratic below the
  # double range even though the between-cherry contrast is informative.
  stem <- 2^1020
  terminal <- 2^-100
  origin <- 2^400
  shift <- 2^348
  x <- c(origin, origin, origin + shift, origin + shift)
  variance <- shift * (shift / (2 * stem)) / 4
  verify(result(stem, terminal, x), stem, terminal, variance, origin + shift / 2)

  # A direct root tip can cause the precision messages to overflow when
  # long double has the range of double, even without a short pendant to stem ratio.
  star <- ape::stree(4L, "star")
  stem <- 2^400
  terminal <- 2^-620
  star$edge.length <- c(stem, rep(terminal, 3L))
  core <- compile_tree_cpp(star$edge, star$edge.length, 4L)
  fit <- fast_lambda_tree_fixed_cpp(core, matrix(c(0, 64, 0, 0)), 1)
  variance <- 64^2 / (6 * terminal)
  loglik <- -.5 * (4 * (1 + log(2 * pi) + log(variance)) + log(stem) + 3 * log(terminal))
  expect_true(fit$valid[1L])
  expect_equal(fit$sigma2[1L] / variance, 1, tolerance = 5e-12)
  expect_equal(fit$gls_mean[1L], 64 / 3, tolerance = 1e-12)
  expect_lt(abs(fit$logLik[1L] - loglik), 1e-8)
})
