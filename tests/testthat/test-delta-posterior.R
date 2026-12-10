test_that("Delta and its MCSE summarize the nonlinear ratio trace", {
  a <- cbind(seq(1, 5, length.out = 100), seq(2, 7, length.out = 100))
  b <- a^2 + .1
  ratio <- b / a
  batch <- floor(sqrt(nrow(a))); nb <- nrow(a) %/% batch
  variance <- sum(vapply(1:2, function(j) {
    means <- colMeans(matrix(ratio[seq_len(nb * batch), j], batch, nb))
    var(means) / nb
  }, numeric(1))) / 4
  cpp <- delta_diagnostics_cpp(a, b)
  r <- .delta_diagnostics_fallback(a, b)
  expect_equal(cpp$MCSE_Delta, sqrt(variance), tolerance = 1e-12)
  expect_equal(r$MCSE_Delta, sqrt(variance), tolerance = 1e-12)
  expect_equal(cpp$ESS_Delta, r$ESS_Delta, tolerance = 1e-10)
  expect_equal(cpp$split_Rhat_Delta, r$split_Rhat_Delta, tolerance = 1e-12)
  expect_gt(abs(mean(ratio) - mean(b) / mean(a)), .1)
  constant <- delta_diagnostics_cpp(a, 2 * a)
  expect_identical(constant$MCSE_Delta, 0)
})

test_that("Delta rejects invalid prior and proposal controls", {
  p <- matrix(c(.2, .8, .4, .6), 2, 2, byrow = TRUE)
  for (bad in c(0, -1, Inf, NA_real_)) {
    expect_error(delta_mcmc_cpp(p, bad, .5, 10L, 1L, 2L, 1L), "finite and positive")
    expect_error(delta_mcmc_cpp(p, .1, bad, 10L, 1L, 2L, 1L), "finite and positive")
  }
})
test_that("Delta MH can leave an initial state with an overflowing log score", {
  p <- rbind(c(.8, .2), c(.7, .3), c(.9, .1))
  rng <- RNGkind()
  on.exit(do.call(RNGkind, as.list(rng)), add = TRUE)
  set.seed(4, kind = "Mersenne-Twister", normal.kind = "Inversion")
  fit <- delta_mcmc_cpp(p, 1e308, .5, 100L, 1L, 1L, 1L)
  seed <- .Random.seed

  # At this prior scale the log ratio's sign is determined by the
  # proposed decrease in shape. Every increase has negligible acceptance.
  set.seed(4, kind = "Mersenne-Twister", normal.kind = "Inversion")
  update <- function(z) {
    proposal <- exp(rnorm(1L, log(z), .5))
    if (proposal < z) return(proposal)
    invisible(runif(1L))
    z
  }
  chain <- function() {
    alpha <- rexp(1L)
    beta <- rexp(1L)
    samples <- matrix(0, 100L, 2L)
    for (i in seq_len(nrow(samples))) {
      alpha <- update(alpha)
      beta <- update(beta)
      samples[i, ] <- c(alpha, beta)
    }
    samples
  }
  first <- chain()
  second <- chain()
  expect_equal(fit$alpha_chain, cbind(first[, 1L], second[, 1L]), tolerance = 1e-12)
  expect_equal(fit$beta_chain, cbind(first[, 2L], second[, 2L]), tolerance = 1e-12)
  expect_lt(fit$beta_chain[100L, 1L], 1e-4)
  expect_identical(.Random.seed, seed)
})
test_that("Delta preserves a finite posterior mean after an individual ratio overflows", {
  p <- matrix(c(.2, .8, .7, .3, .45, .55), ncol = 2L, byrow = TRUE)
  args <- list(p, 1e308, 360, 100L, 1L, 1L, 2L)
  run <- function(return_chains) {
    set.seed(3425L)
    out <- do.call(delta_mcmc_cpp, c(args, list(return_chains = return_chains)))
    list(out = out, seed = .Random.seed)
  }
  traced <- run(TRUE)
  slim <- run(FALSE)
  z <- traced$out
  expected <- sum((z$beta_chain / z$n_saved) / z$alpha_chain)
  expect_true(is.finite(expected) && expected > 0)
  expect_equal(z$delta / expected, 1, tolerance = 1e-13)
  expect_identical(slim$out$delta, z$delta)
  expect_identical(slim$seed, traced$seed)
})
