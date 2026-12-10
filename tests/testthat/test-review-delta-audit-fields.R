.review_delta_shape_pair <- function(tree, x, ...) {
  set.seed(9127)
  scalar <- suppressWarnings(fast_delta(tree, x, model = "ER",
    mcmc_sim = 80, burn = 10, thin = 2, progress = FALSE, ...))
  scalar_seed <- .Random.seed
  set.seed(9127)
  batch <- suppressWarnings(fast_delta(tree,
    matrix(x, dimnames = list(names(x), "x")), model = "ER",
    mcmc_sim = 80, burn = 10, thin = 2, progress = FALSE, ...))
  expect_identical(.Random.seed, scalar_seed)
  fields <- c(names(.delta_calculation_flags()), "status", "message")
  expect_true(all(fields %in% names(scalar)))
  for (nm in fields) expect_identical(scalar[[nm]], batch[[nm]][[1L]], info = nm)
  list(scalar = scalar, batch = batch)
}

test_that("scalar Delta retains healthy calculation audit fields", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = "A", b = "A", c = "B", d = "B")
  for (test in c(FALSE, TRUE)) {
    got <- .review_delta_shape_pair(tree, x, test = test, nsim = 2,
      permutations = rbind(1:4, 4:1), return_sim = TRUE)
    expect_identical(got$scalar$calculation_failed, FALSE)
    expect_identical(got$scalar$failure_stage, NA_character_)
  }
})

test_that("scalar Delta retains failures raised by ancestral estimation", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = "A", b = "A", c = "B", d = "B")
  testthat::local_mocked_bindings(
    .fast_ace_lik_anc_workspace = function(...) stop("injected non-finite ancestral likelihood"))
  got <- .review_delta_shape_pair(tree, x)
  expect_identical(got$scalar$calculation_failed, TRUE)
  expect_identical(got$scalar$failure_stage, "ACE")
  expect_identical(got$scalar$status, "failed")
  expect_match(got$scalar$message, "injected non-finite ancestral likelihood")
})

test_that("Delta batch request and completion metadata use the same scope", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- cbind(first = c(a = "A", b = "A", c = "B", d = "B"),
             invalid = c("C", "C", "C", "C"),
             second = c("B", "A", "B", "A"))
  set.seed(829L)
  got <- suppressWarnings(fast_delta(tree, x, model = "ER", test = TRUE, nsim = 3L,
    mcmc_sim = 20L, thin = 3L, burn = 5L, progress = FALSE))
  meta <- attr(got, "delta_stochastic")
  expect_identical(got$status, c("ok", "invalid_trait", "ok"))
  expect_equal(meta$requested_iterations, sum(got$requested_iterations))
  expect_equal(meta$successful_iterations, sum(got$successful_iterations))
  expect_equal(meta$saved_iterations_requested, sum(got$n_saved_requested))
  expect_equal(meta$saved_iterations_successful, sum(got$n_saved_successful))
  expect_equal(meta$requested_simulations, sum(got$requested_simulations))
  expect_equal(meta$successful_simulations, sum(got$successful_simulations, na.rm = TRUE))
  expect_equal(meta$requested_permutations, meta$requested_simulations)
  expect_equal(meta$successful_permutations, meta$successful_simulations)
})

test_that("Delta keeps completed chain counts but skips tests for an unusable estimate", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = "A", b = "A", c = "B", d = "B")
  original <- .delta_one
  calls <- 0L
  testthat::local_mocked_bindings(.delta_one = function(...) {
    calls <<- calls + 1L
    out <- original(...)
    out$delta <- Inf
    out
  })
  set.seed(2093L)
  got <- suppressWarnings(fast_delta(tree, x, model = "ER", test = TRUE, nsim = 3L,
    mcmc_sim = 20L, thin = 3L, burn = 5L, progress = FALSE))
  expect_identical(calls, 1L)
  expect_identical(got$status, "failed")
  expect_identical(got$failure_stage, "estimate")
  expect_identical(got$calculation_failed, TRUE)
  expect_equal(got$successful_iterations, 40)
  expect_equal(got$stochastic$successful_iterations, 40)
  expect_equal(got$n_saved_successful, got$n_saved_requested)
  expect_true(is.na(got$P) && is.na(got$estimate))
})

test_that("scalar Delta retains sampler failure and preceding warnings", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = "A", b = "A", c = "B", d = "B")
  testthat::local_mocked_bindings(
    .fast_ace_lik_anc_workspace = function(...) {
      warning("injected ancillary warning")
      matrix(.5, nrow = 3, ncol = 2)
    },
    delta_mcmc_cpp = function(...) stop("injected sampler failure"))
  got <- .review_delta_shape_pair(tree, x)
  expect_identical(got$scalar$calculation_failed, TRUE)
  expect_identical(got$scalar$failure_stage, "MCMC")
  expect_identical(got$scalar$other_warning, TRUE)
  expect_identical(got$scalar$status, "failed")
  expect_match(got$scalar$message, "injected sampler failure")
})

test_that("scalar Delta retains the fallback calculation failure stage", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = "A", b = "A", c = "B", d = "B")
  testthat::local_mocked_bindings(.delta_one = function(...) stop("injected calculation failure"))
  got <- .review_delta_shape_pair(tree, x)
  expect_identical(got$scalar$calculation_failed, TRUE)
  expect_identical(got$scalar$failure_stage, "calculation")
  expect_identical(got$scalar$status, "failed")
})
test_that("unstructured Delta failures do not delete later trait audit slots", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- cbind(failed = c(a="A", b="A", c="B", d="B"),
             healthy = c(a="B", b="A", c="B", d="A"))
  original <- .delta_one
  testthat::local_mocked_bindings(.delta_one = function(tree, y, ...) {
    if (as.character(y[[1L]]) == "A") stop("injected first-trait failure")
    original(tree, y, ...)
  })
  set.seed(9128)
  got <- suppressWarnings(fast_delta(tree, x, model="ER", mcmc_sim=80,
    burn=10, thin=2, progress=FALSE))
  expect_identical(nrow(got), 2L)
  expect_identical(got$calculation_failed, c(TRUE, FALSE))
  expect_identical(got$failure_stage, c("calculation", NA_character_))
  expect_identical(got$status, c("failed", "ok"))
  expect_true(is.finite(got$Delta_fast[[2L]]))
})
