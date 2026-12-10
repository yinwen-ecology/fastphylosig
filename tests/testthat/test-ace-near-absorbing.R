test_that("bounded recovery guards near-absorbing spectral likelihoods", {
  z <- readRDS(test_path("fixtures","ace-near-absorbing.rds"));w <- z$workspace
  set.seed(734);seed <- .Random.seed
  p <- fast_ace_fit_prepare_cpp(w$edge,w$edge_length,z$tip_state,w$rate$rate_index,1L)
  on.exit(fast_ace_fit_release_cpp(p),add=TRUE)
  # The independent constant uses exact IEEE inputs and 60/90-digit Decimal
  # Taylor/scaling/squaring, not the production eigen or expmat implementations.
  value <- fast_ace_fit_deviance_cpp(p,z$par,TRUE)
  expect_lt(abs(value-z$independent),1e-8)
  a <- fast_ace_fit_liks_cpp(p,z$par,FALSE,TRUE)
  expect_identical(a$deviance,value)
  expect_true(all(is.finite(a$lik.anc)&a$lik.anc>=0&a$lik.anc<=1))
  expect_lt(max(abs(rowSums(a$lik.anc)-1)),1e-12)
  expect_gt(fast_ace_fit_stability_cpp(p)[1L],0)
  expect_identical(.Random.seed,seed)
})

test_that("default three-state ARD preserves very small positive transitions", {
  # Independent reference from 90-digit uniformization on each branch and
  # enumeration of every internal state assignment on the eight-tip crowns.
  fixtures <- readRDS(test_path("fixtures", "ace-near-absorbing-default.rds"))
  run <- function(z) {
    ptr <- fast_ace_fit_prepare_cpp(z$edge, z$length, z$y, z$index, 1L)
    on.exit(fast_ace_fit_release_cpp(ptr))
    deviance <- fast_ace_fit_deviance_cpp(ptr, z$q)
    posterior <- fast_ace_fit_liks_cpp(ptr, z$q)
    list(deviance = deviance, posterior = posterior,
      stable_evaluations = fast_ace_fit_stability_cpp(ptr)[1L])
  }
  set.seed(474)
  seed <- .Random.seed
  for (z in fixtures) {
    fit <- run(z)
    expect_lt(abs(fit$deviance - z$deviance), 1e-9)
    expect_identical(fit$posterior$deviance, fit$deviance)
    expect_lt(max(abs(fit$posterior$lik.anc - z$posterior)), 1e-12)
    expect_gt(fit$stable_evaluations, 0)
  }
  z <- fixtures[[1L]]
  ptr <- fast_ace_fit_prepare_cpp(z$edge, z$length, z$y, z$index, 1L)
  on.exit(fast_ace_fit_release_cpp(ptr), add = TRUE)
  expect_identical(fast_ace_fit_deviance_cpp(ptr, rep(0, 6L)), 1e50)
  expect_error(fast_ace_fit_liks_cpp(ptr, rep(0, 6L)), "likelihood calculation failed")
  expect_identical(.Random.seed, seed)
})

test_that("recovery retains the original objective when its guarded baseline changes", {
  testthat::local_mocked_bindings(nlminb=function(...)stop("unavailable"),
    optim=function(...)stop("unavailable"),.package="stats")
  first <- list(par=c(.1,.2),objective=12,convergence=1L,message="unfinished",
    iterations=150L,evaluations=c("function"=160L))
  a <- .fast_ace_recover_ard(function(p)12.001,first,recheck=TRUE)
  expect_identical(a$objective,12.001)
  expect_identical(a$convergence,1L)
  expect_identical(a$diagnostics$optimizer_retry$original,first)
  expect_identical(a$diagnostics$baseline_deviance,12.001)
  expect_equal(a$diagnostics$initial_numerical_correction,-.001)
  expect_error(.fast_ace_recover_ard(function(p)1e50,first,recheck=TRUE),
    "no numerically valid initial deviance")
})

test_that("short, long and mixed exposures preserve three-state ARD likelihoods", {
  fixtures <- readRDS(test_path("fixtures", "ace-ard-exposures.rds"))
  # The independent reference sums every ancestral-state assignment using
  # 200-digit transition matrices, including the reducible state patterns.
  prepare <- function(z) fast_ace_fit_prepare_cpp(z$edges, z$lengths, z$y, z$index, 1L)
  check <- function(z) {
    ptr <- prepare(z)
    on.exit(fast_ace_fit_release_cpp(ptr))
    deviance <- fast_ace_fit_deviance_cpp(ptr, z$q)
    fit <- fast_ace_fit_liks_cpp(ptr, z$q)
    expect_lt(abs(deviance - z$deviance), 1e-7)
    expect_identical(fit$deviance, deviance)
    expect_lt(max(abs(fit$lik.anc - z$posterior)), 1e-8)
    expect_lt(max(abs(rowSums(fit$lik.anc) - 1)), 1e-12)
  }
  set.seed(805)
  seed <- .Random.seed
  lapply(fixtures$regular, check)

  impossible <- fixtures$impossible
  ptr <- prepare(impossible)
  on.exit(fast_ace_fit_release_cpp(ptr), add = TRUE)
  expect_identical(fast_ace_fit_deviance_cpp(ptr, impossible$q), 1e50)
  expect_error(fast_ace_fit_liks_cpp(ptr, impossible$q), "likelihood calculation failed")

  unresolved <- fixtures$unresolved
  tiny <- prepare(unresolved)
  on.exit(fast_ace_fit_release_cpp(tiny), add = TRUE)
  expect_equal(fast_ace_fit_deviance_cpp(tiny, unresolved$q) / unresolved$deviance,
    1, tolerance = 1e-12)
  expect_error(fast_ace_fit_liks_cpp(tiny, unresolved$q), "cannot be resolved")
  expect_identical(.Random.seed, seed)
})
