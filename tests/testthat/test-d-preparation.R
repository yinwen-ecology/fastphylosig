test_that("D preparation preserves raw/prepared controlled null results and legacy fields", {
  testthat::skip_if_not_installed("ape")
  set.seed(7401)
  tree <- ape::rtree(8L)
  x <- stats::setNames(rep(0:1, length.out = 8L), tree$tip.label)
  nsim <- 4L
  random_states <- matrix(rep(x, nsim), nrow = 8L)
  brownian_states <- matrix(rep(1 - x, nsim), nrow = 8L)

  raw <- fast_d(tree, x, nsim = nsim, test = TRUE, return_sim = TRUE,
                random_states = random_states,
                brownian_states = brownian_states,
                verbose = FALSE, progress = FALSE)
  ctx <- prepare_tree(tree)
  cached <- fast_d(ctx, x, nsim = nsim, test = TRUE, return_sim = TRUE,
                   random_states = random_states,
                   brownian_states = brownian_states,
                   verbose = FALSE, progress = FALSE)

  expect_equal(cached$DEstimate, raw$DEstimate, tolerance = 1e-12)
  expect_equal(cached$Pval1, raw$Pval1, tolerance = 1e-12)
  expect_equal(cached$Pval0, raw$Pval0, tolerance = 1e-12)
  expect_equal(cached$nsim_requested, raw$nsim_requested)
  expect_equal(cached$nsim_successful_random, raw$nsim_successful_random)
  expect_equal(cached$nsim_successful_brownian, raw$nsim_successful_brownian)
  expect_true(is.list(attr(raw, "analysis_metadata")))
  expect_true(is.list(attr(cached, "analysis_metadata")))
  expect_true(all(c("matching", "na_pattern_count", "na_pattern_keys") %in%
                    names(attr(raw, "analysis_metadata"))))
})

test_that("D canonicalizes a representation-only noncanonical root", {
  testthat::skip_if_not_installed("ape")
  tree <- list(
    edge = matrix(c(
      6L, 5L, 6L, 7L, 5L, 1L,
      5L, 2L, 7L, 3L, 7L, 4L
    ), ncol = 2L, byrow = TRUE),
    edge.length = rep(1, 6L), Nnode = 3L,
    tip.label = c("a", "b", "c", "d")
  )
  class(tree) <- "phylo"
  x <- c(a = 0, b = 0, c = 1, d = 1)
  random_states <- matrix(c(
    0, 1, 0, 1,
    1, 0, 1, 0
  ), nrow = 4L, ncol = 2L)
  brownian_states <- matrix(c(
    0, 0, 1, 1,
    1, 1, 0, 0
  ), nrow = 4L, ncol = 2L)
  fit <- fast_d(tree, x, nsim = 2L, random_states = random_states,
                brownian_states = brownian_states, return_sim = FALSE,
                verbose = FALSE, progress = FALSE)
  expect_s3_class(fit, "phylo.d")
  prep <- attr(fit, "analysis_metadata")
  expect_true(isTRUE(prep$tree_auto_normalized))
  expect_equal(prep$signal, "D")
})

test_that("D marks an unsafe retained NA subset instead of calling the kernel", {
  testthat::skip_if_not_installed("ape")
  tree <- ape::read.tree(text = "(((a:1,b:1):1,c:1):1,d:1);")
  x <- data.frame(
    trait_a = c(0, 0, 1, NA),
    trait_b = c(0, NA, NA, NA),
    row.names = tree$tip.label
  )
  fit <- fast_d(tree, x, nsim = 2L, test = FALSE, return_sim = FALSE,
                verbose = FALSE, progress = FALSE)
  expect_equal(nrow(fit), 2L)
  expect_true(any(grepl("fewer than 2|not ready|check_tree",
                        fit$note, ignore.case = TRUE), na.rm = TRUE))
  prep <- attr(fit, "analysis_metadata")
  expect_true(is.list(prep))
  expect_true(length(prep$retained_tip_validation) >= 1L)
  expect_true(any(!prep$retained_tip_validation))
})

test_that("controlled D matrices align by retained species names", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = 0, b = 0, c = 1, d = 1)
  random <- cbind(c(0, 1, 0, 1), c(1, 0, 0, 1), c(0, 1, 1, 0))
  brownian <- cbind(x, 1 - x, x)
  rownames(random) <- tree$tip.label
  fit <- function(r, b) fast_d(tree, x, nsim = 3L, random_states = r,
    brownian_states = b, progress = FALSE)
  fields <- c("DEstimate", "P_random", "P_Brownian", "Permutations")
  expected <- fit(random, brownian)[fields]
  expect_equal(expected$DEstimate, 0)
  expect_identical(fit(random[c(1, 3, 2, 4), ], brownian[c(4, 2, 1, 3), ])[fields], expected)
  expect_identical(fit(as.data.frame(unname(random)), unname(brownian))[fields], expected)

  rownames(random)[[2L]] <- "a"
  expect_error(fit(random, brownian), "random_states row names must uniquely match")
  rownames(brownian)[[2L]] <- "unmatched"
  set.seed(41)
  seed <- .Random.seed
  expect_error(fit(NULL, brownian), "brownian_states row names must uniquely match")
  expect_identical(.Random.seed, seed)
})

test_that("all eligible D masks validate supplied null inputs before any draws", {
  tree <- ape::stree(8L, "balanced")
  tree$edge.length <- seq(0.3, 2, length.out = nrow(tree$edge))
  x <- stats::setNames(rep(c(0, 0, 1, 1), 2L), tree$tip.label)
  traits <- cbind(full = x, dropped = replace(x, 1L, NA))
  permutations <- matrix(rep(seq_along(x), 3L), nrow = 3L, byrow = TRUE)
  states <- matrix(rep(x, 3L), nrow = length(x))
  set.seed(47)
  seed <- .Random.seed
  expect_error(fast_d(tree, traits, nsim = 3L, permutations = permutations,
    progress = FALSE), "permutations must have one column per retained species")
  expect_identical(.Random.seed, seed)
  expect_error(fast_d(tree, traits, nsim = 3L, random_states = states,
    progress = FALSE), "random_states must be an n_species x nsim matrix")
  expect_identical(.Random.seed, seed)
  expect_error(fast_d(tree, traits, nsim = 3L, brownian_states = states,
    progress = FALSE), "brownian_states must be an n_species x nsim matrix")
  expect_identical(.Random.seed, seed)

  # Unestimable columns are still reported, even with a different mask.
  traits[, "dropped"] <- replace(rep(0, length(x)), 1L, NA)
  fit <- fast_d(tree, traits, nsim = 3L, permutations = permutations, progress = FALSE)
  expect_identical(fit$status[[2L]], "invalid_trait")
})

test_that("D rejects ambiguous null controls and preflights exact prevalence", {
  tree <- ape::stree(8L, "balanced")
  tree$edge.length <- seq(0.3, 2, length.out = nrow(tree$edge))
  x <- stats::setNames(rep(c(0, 0, 1, 1), 2L), tree$tip.label)
  weights <- stats::setNames(seq_along(x), names(x))
  allocations <- combn(8L, 4L, FUN = function(ones) as.numeric(seq_len(8L) %in% ones))
  set.seed(87)
  seed <- .Random.seed
  expect_error(fast_d(tree, x, nsim = 3L, rnd.bias = c(weights[1L], weights),
    progress = FALSE), "rnd.bias names must be unique")
  expect_error(fast_d(tree, x, nsim = 3L, rnd.bias = replace(weights, 1L, 0),
    progress = FALSE), "rnd.bias must be finite and positive")
  expect_error(fast_d(tree, x, nsim = ncol(allocations), rnd.bias = weights,
    random_states = allocations, progress = FALSE), "Supply at most one")
  expect_error(fast_d(tree, cbind(full = x, rare = seq_along(x) %in% 1:2),
    nsim = ncol(allocations), random_states = allocations, p_method = "exact",
    progress = FALSE), "observed prevalence")
  expect_identical(.Random.seed, seed)
})

test_that("D sampling weights keep their relative scale when their sum overflows", {
  tree <- ape::stree(8L, "balanced")
  tree$edge.length <- seq(0.3, 2, length.out = nrow(tree$edge))
  x <- stats::setNames(rep(c(0, 0, 1, 1), 2L), tree$tip.label)
  run <- function(w) {
    set.seed(31)
    fit <- fast_d(tree, x, nsim = 11L, rnd.bias = rep(w, length(x)),
                  progress = FALSE)
    list(fit[c("DEstimate", "P_random", "P_Brownian", "Permutations")], .Random.seed)
  }
  expect_identical(run(1e308), run(1))
})

test_that("D requires sampling weights only for species used by eligible traits", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:4):1);")
  x <- c(a = 0, b = 1, c = 1, d = NA)
  weights <- c(a = 1, b = 2, c = 3, d = 4)
  fit <- function(w) {
    set.seed(23L)
    res <- fast_d(tree, x, rnd.bias = w, nsim = 23L, return_sim = TRUE,
                  progress = FALSE)
    list(res[c("DEstimate", "P_random", "P_Brownian", "Permutations")], .Random.seed)
  }
  expect_identical(fit(weights[-4L]), fit(weights))
  expect_identical(fit(replace(weights, 4L, NA_real_)), fit(weights))

  set.seed(23L)
  seed <- .Random.seed
  expect_error(fast_d(tree, cbind(pruned = x, full = replace(x, 4L, 0)),
    rnd.bias = weights[-4L], nsim = 23L, progress = FALSE),
    "rnd.bias must be finite and positive for each retained species")
  expect_identical(.Random.seed, seed)
})

test_that("D rescales weights when the sampler's sum can overflow at the double limit", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:4):1);")
  x <- c(a = 0, b = 1, c = 0, d = 0)
  # sum() can retain this total in an extended workspace even though the
  # sampling kernel's sequential double additions exceed the limit.
  w <- c(0x1.bb11a560d152p+1021, 0x1.ea0f1b0a6290ep+1021,
         0x1.02d8aa490f3p+1022, 0x1.2a96f58156de7p+1022)
  run <- function(weights) {
    set.seed(622L)
    fit <- fast_d(tree, x, rnd.bias = weights, nsim = 73L,
                  return_sim = TRUE, progress = FALSE)
    list(fit[c("DEstimate", "P_random", "P_Brownian", "Permutations")], .Random.seed)
  }
  expect_identical(run(w), run(w / max(w)))
})

test_that("D weighted permutations preserve the relative odds of the last tips", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:4):1);")
  x <- c(a = 0, b = 0, c = 0, d = 1)
  nsim <- 4096L
  run <- function(weights) {
    set.seed(11L)
    fit <- fast_d(tree, x, rnd.bias = weights, nsim = nsim,
                  return_sim = TRUE, progress = FALSE)
    list(random = fit$Permutations$random, seed = .Random.seed)
  }
  ordinary <- run(1:4)
  for (weights in list(c(1, 1, 1e-30, 2e-30), c(1e308, 1e308, 1e-250, 2e-250))) {
    result <- run(weights)
    # The first two tips get zeros. The remaining weights have 1:2 odds,
    # and putting the one at c gives the larger of the two contrasts.
    expect_true(all(abs(result$random - 1.2) < 1e-12 |
                    abs(result$random - 1.8) < 1e-12))
    expect_lt(abs(mean(result$random > 1.5) - 2 / 3), 0.04)
    expect_identical(result$seed, ordinary$seed)
  }
})
