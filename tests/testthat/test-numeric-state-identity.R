test_that("categorical methods distinguish adjacent numeric state labels", {
  z <- .hetero_fixture()
  labels <- c(1, 1 + 2^-52, 1 + 2^-51)
  expect_identical(as.numeric(levels(.trait_factor(labels))), labels)
  tips <- z$tree$tip.label
  binary <- rep(1:2, 32L)
  states <- rep(c(1L, 1L, 2L, 3L), 16L)
  controls <- list(model = "ER", mcmc_sim = 600L, thin = 5L, burn = 60L)
  keyed <- function(x) setNames(x, tips)
  compare <- function(run, code, fields) {
    set.seed(211)
    reference <- suppressWarnings(run(keyed(LETTERS[code])))
    seed <- .Random.seed
    set.seed(211)
    observed <- suppressWarnings(run(keyed(labels[code])))
    expect_identical(lapply(observed[fields], unname), lapply(reference[fields], unname))
    expect_identical(.Random.seed, seed)
    observed
  }

  d <- compare(function(x) fast_d(z$tree, x, nsim = 17L, progress = FALSE), binary,
    c("DEstimate", "P_random", "P_Brownian"))
  expect_true(is.finite(d$DEstimate))
  ace <- compare(function(x) fast_ace(x, z$tree, model = "ER", progress = FALSE), states,
    c("rates", "loglik", "lik.anc"))
  expect_identical(as.numeric(colnames(ace$lik.anc)), labels)
  delta <- compare(function(x) do.call(fast_delta,
    c(list(tree = z$tree, x = x, progress = FALSE), controls)), states,
    c("estimate", "n_states", "MCSE_Delta"))
  expect_identical(delta$n_states, 3L)

  for (method in c("D", "Delta")) {
    code <- if (method == "D") binary else states
    run <- function(x) fast_hetero(z$tree, x, method, nodes = z$nodes, min_tips = 10L,
      overall = TRUE, d_nsim = 41L, delta_control = controls, progress = FALSE)
    set.seed(211)
    reference <- suppressWarnings(run(keyed(LETTERS[code])))
    seed <- .Random.seed
    set.seed(211)
    observed <- suppressWarnings(run(keyed(labels[code])))
    expect_identical(observed$clades$estimate, reference$clades$estimate)
    expect_identical(observed$overall$estimate, reference$overall$estimate)
    expect_identical(observed$clades$n_states, rep(length(unique(code)), 2L))
    expect_true(all(is.finite(observed$clades$estimate)))
    expect_identical(.Random.seed, seed)
  }
})
