test_that("D reports separate null P values and exact Bernoulli MCSE", {
  set.seed(7301)
  tree <- ape::reorder.phylo(ape::rtree(10), "pruningwise")
  x <- setNames(rep(0:1, length.out = 10L), tree$tip.label)
  nsim <- 6L

  # Controlled states force the compatibility path and make the null draws
  # inspectable.  The tail definitions are deliberately different: random
  # uses < observed and Brownian uses > observed.
  random_states <- matrix(rep(x, nsim), nrow = 10L)
  random_states[, 1L] <- rev(x)
  brownian_states <- matrix(rep(x, nsim), nrow = 10L)
  brownian_states[, 2L] <- rep(0:1, each = 5L)
  names(x) <- tree$tip.label

  fit <- fastphylosig::fast_d(
    tree, x, nsim = nsim, test = TRUE, return_sim = TRUE,
    random_states = random_states, brownian_states = brownian_states,
    verbose = FALSE, p_method = "legacy"
  )
  observed <- fit$Parameters$Observed
  random <- fit$Permutations$random
  brownian <- fit$Permutations$brownian
  p_random <- sum(random < observed) / nsim
  p_brownian <- sum(brownian > observed) / nsim

  expect_equal(fit$Pval1, p_random, tolerance = 0)
  expect_equal(fit$Pval0, p_brownian, tolerance = 0)
  expect_equal(fit$P_random, p_random, tolerance = 0)
  expect_equal(fit$P_Brownian, p_brownian, tolerance = 0)
  expect_equal(fit$nsim_requested, nsim)
  expect_equal(fit$nsim_successful_random, nsim)
  expect_equal(fit$nsim_successful_brownian, nsim)
  expect_equal(fit$nsim_failed_random, 0L)
  expect_equal(fit$nsim_failed_brownian, 0L)
  expect_equal(
    fit$MCSE_P_random,
    sqrt(p_random * (1 - p_random) / nsim),
    tolerance = 0
  )
  expect_equal(
    fit$MCSE_P_Brownian,
    sqrt(p_brownian * (1 - p_brownian) / nsim),
    tolerance = 0
  )
})

test_that("D matrix output carries null-specific diagnostics", {
  set.seed(7302)
  tree <- ape::rtree(9)
  x <- setNames(rep(0:1, length.out = 9L), tree$tip.label)
  X <- cbind(trait_a = x, trait_b = 1 - x)
  nsim <- 5L
  random_states <- matrix(rep(x, nsim), nrow = 9L)
  brownian_states <- matrix(rep(c(rep(0, 5), rep(1, 4)), nsim), nrow = 9L)

  fit <- fastphylosig::fast_d(
    tree, X, nsim = nsim, test = TRUE, return_sim = TRUE,
    random_states = random_states, brownian_states = brownian_states,
    verbose = FALSE, p_method = "legacy"
  )
  expected <- c(
    "P_random", "P_Brownian", "MCSE_P_random", "MCSE_P_Brownian",
    "nsim_requested", "nsim_successful_random",
    "nsim_successful_brownian", "nsim_failed_random",
    "nsim_failed_brownian"
  )
  expect_true(all(expected %in% names(fit)))
  expect_equal(fit$nsim_requested, rep(nsim, 2L))
  expect_equal(fit$nsim_successful_random, rep(nsim, 2L))
  expect_equal(fit$nsim_successful_brownian, rep(nsim, 2L))
  expect_equal(fit$nsim_failed_random, rep(0L, 2L))
  expect_equal(fit$nsim_failed_brownian, rep(0L, 2L))
  expect_equal(fit$MCSE_P_random,
               sqrt(fit$P_random * (1 - fit$P_random) / nsim),
               tolerance = 0)
  expect_equal(fit$MCSE_P_Brownian,
               sqrt(fit$P_Brownian * (1 - fit$P_Brownian) / nsim),
               tolerance = 0)
})

test_that("boundary P values have zero MCSE and nonfinite draws are explicit", {
  zero <- fastphylosig:::.d_null_summary(
    c(1, 2, 3, 4), observed = 0, direction = "less"
  )
  one <- fastphylosig:::.d_null_summary(
    c(1, 2, 3, 4), observed = 10, direction = "less"
  )
  failed <- fastphylosig:::.d_null_summary(
    c(1, NA_real_, Inf, 2), observed = 1.5, direction = "less"
  )

  expect_equal(zero$p, 0)
  expect_equal(zero$mcse, 0)
  expect_equal(one$p, 1)
  expect_equal(one$mcse, 0)
  expect_equal(failed$n_successful, 2L)
  expect_equal(failed$n_failed, 2L)
  expect_equal(failed$p, 0.5)
  expect_equal(failed$mcse, sqrt(0.5 * 0.5 / 2), tolerance = 0)
  expect_match(failed$note, "excluded 2 non-finite")
})

test_that("test = FALSE hides P and MCSE but retains simulation counts", {
  set.seed(7303)
  tree <- ape::rtree(8)
  x <- setNames(rep(0:1, length.out = 8L), tree$tip.label)
  fit <- fastphylosig::fast_d(
    tree, x, nsim = 8L, test = FALSE, return_sim = FALSE,
    verbose = FALSE
  )
  expect_true(is.na(fit$P_random))
  expect_true(is.na(fit$P_Brownian))
  expect_true(is.na(fit$MCSE_P_random))
  expect_true(is.na(fit$MCSE_P_Brownian))
  expect_equal(fit$nsim_requested, 8L)
  expect_equal(fit$nsim_successful_random, 8L)
  expect_equal(fit$nsim_successful_brownian, 8L)
})

test_that("D reports incomplete calibration without a requested test", {
  tree <- ape::stree(8L, "balanced")
  tree$edge.length <- rep(1, nrow(tree$edge))
  x <- stats::setNames(rep(0:1, 4L), tree$tip.label)
  random <- cbind(c(0, 0, 1, 1, 0, 0, 1, 1), x, rep(c(-1.7e308, 1.7e308), 4L))
  brownian <- matrix(rep(c(rep(0, 4L), rep(1, 4L)), 3L), nrow = 8L)
  args <- list(tree = tree, random_states = random, brownian_states = brownian,
    nsim = 3L, return_sim = TRUE, progress = FALSE)

  set.seed(271)
  seed <- .Random.seed
  fit <- do.call(fast_d, c(args, list(x = x, test = FALSE)))
  tested <- do.call(fast_d, c(args, list(x = x, test = TRUE)))
  expect_identical(.Random.seed, seed)
  expect_identical(fit$DEstimate, 1.5)
  expect_identical(tested$DEstimate, fit$DEstimate)
  expect_identical(fit$status, "partial")
  expect_identical(tested$status, fit$status)
  expect_equal(fit$nsim_successful_random, 2L)
  expect_equal(fit$nsim_failed_random, 1L)
  expect_equal(fit$nsim_successful_brownian, 3L)
  expect_true(is.infinite(fit$Permutations$random[[3L]]))
  expect_true(is.na(fit$P_random) && is.na(fit$P_Brownian))
  expect_true(is.na(tested$P_random) && is.finite(tested$P_Brownian))
})

test_that("D normalization overflow leaves estimates and P unavailable", {
  tree <- ape::stree(8L, "balanced")
  tree$edge.length <- rep(1, nrow(tree$edge))
  x <- stats::setNames(rep(0:1, 4L), tree$tip.label)
  random <- matrix(x * 1e-310, nrow = 8L, ncol = 3L)
  brownian <- matrix(rep(c(rep(0, 4L), rep(1e-310, 4L)), 3L), nrow = 8L)

  for (input in list(x, cbind(a = x, b = x))) {
    fit <- fast_d(tree, input, test = TRUE, nsim = 3L,
      random_states = random, brownian_states = brownian, progress = FALSE)
    expect_true(all(is.na(fit$estimate)))
    expect_true(all(fit$status == "failed"))
    expect_true(all(grepl("normalized D exceeds floating-point range", fit$message)))
    expect_true(all(fit$nsim_successful_random == 3L))
    expect_true(all(fit$nsim_successful_brownian == 3L))
    expect_true(all(is.na(fit$P_random) & is.na(fit$P_Brownian)))
  }
})
