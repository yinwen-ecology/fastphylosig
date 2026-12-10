test_that("lambda distinguishes flat, finite and unbounded likelihoods", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- setNames(c(0, 0, 1, 1), tree$tip.label)
  fit <- fast_lambda(tree, x, test = TRUE, progress = FALSE)
  expect_identical(fit$status, "unbounded_likelihood")
  expect_true(is.na(fit$lambda) && is.na(fit$P))
  expect_identical(fit$logL, Inf)
  expect_true(all(is.na(fit$lambda_CI)))
  expect_identical(tail(fit$lambda_profile$logL, 1L), Inf)

  # In this balanced example r = (2 - lambda)/(2 + lambda).
  # The finite profile is const + log(r) - 2*log(r + offset^2).
  offset <- .002
  y <- x + rep(c(0, offset), 2L)
  optimum <- 2 * (1 - offset^2) / (1 + offset^2)
  core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  finite <- fast_lambda_tree_optimize_cpp(core, cbind(y), tol = 1e-10)
  expect_true(finite$valid)
  expect_lt(abs(finite$lambda - optimum), 5e-8)
  bounded <- fast_lambda_tree_optimize_cpp(core, cbind(x), max_lambda = 1.8)
  expect_true(bounded$valid)
  expect_equal(bounded$lambda, 1.8)

  flat_tree <- tree
  flat_tree$edge.length[tree$edge[, 2L] > 4L] <- 0
  flat <- suppressWarnings(fast_lambda(flat_tree, y, test = TRUE, progress = FALSE))
  expect_identical(flat$status, "unidentifiable")
  expect_true(is.na(flat$lambda) && is.na(flat$P))
  expect_equal(length(unique(flat$lambda_profile$logL)), 1L)

  # One pinned tip is compatible with a positive definite covariance.
  tree$edge.length[tree$edge[, 2L] == 1L] <- 1 - 1e-8
  core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  upper <- .max_lambda(tree)
  data <- cbind(c(0, 1, 2, 4))
  edge <- fast_lambda_tree_fixed_cpp(core, data, upper)
  expect_true(edge$valid[1L, 1L])
  expected <- .lambda_loglik_reference(upper, ape::vcv.phylo(tree), data[, 1L])
  expect_equal(edge$logLik[1L, 1L], expected, tolerance = 1e-7)
})

test_that("uninformative lambda crowns are excluded before simulation", {
  tree <- ape::read.tree(text =
    "(((a:1,b:1):0,(c:1,d:1):0):1,((e:1,f:1):1,(g:1,h:1):1):1);")
  x <- setNames(c(1, 2, 6, 3, 1, 1.01, 8, 8.01), tree$tip.label)
  set.seed(88)
  seed <- .Random.seed
  fit <- suppressWarnings(fast_hetero(tree, x, "lambda", min_tips = 4L,
    max_tips = 4L, test = TRUE, nsim = 19L, clade_test = TRUE,
    progress = FALSE))
  expect_identical(.Random.seed, seed)
  expect_equal(sort(fit$clades$status), c("ok", "unidentifiable"))
  expect_equal(fit$heterogeneity$n_clades, 1L)
  expect_identical(fit$heterogeneity$status, "insufficient_clades")
  expect_true(is.na(fit$heterogeneity$P_heterogeneity))
})

test_that("lambda detects an unbounded likelihood when the upper bound rounds to one", {
  tree <- ape::read.tree(text = "((a:1e-20,b:1e-20):1,(c:1e-20,d:1e-20):1);")
  x <- setNames(c(0, 0, 1, 1), tree$tip.label)
  expect_equal(.max_lambda(tree), 1, tolerance = 0)
  fit <- fast_lambda(tree, x, test = TRUE, progress = FALSE)
  expect_identical(fit$status, "unbounded_likelihood")
  expect_true(is.na(fit$lambda) && is.na(fit$P))
  expect_identical(tail(fit$lambda_profile$logL, 1L), Inf)

  core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  bounded <- fast_lambda_tree_optimize_cpp(core, cbind(x), max_lambda = 1)
  expected <- log((2 + 1e-20) / 1e-20) - 2 * (1 + log(2 * pi / 4))
  expect_true(bounded$valid)
  expect_equal(bounded$lambda, 1)
  expect_equal(bounded$logLik, expected, tolerance = 1e-13)
  expect_equal(fast_lambda_tree_fixed_cpp(core, cbind(x), 1)$logLik[1, 1],
    expected, tolerance = 1e-13)
  above_one <- fast_lambda_tree_optimize_cpp(core, cbind(x), max_lambda = 1 + .Machine$double.eps)
  expect_identical(above_one$status, "unbounded_likelihood")

  # A height difference forces the actual cap to be 1 under the tree policy.
  tree$edge.length[tree$edge[, 2L] == 4L] <- 0.1
  fit <- fast_lambda(tree, x, test = TRUE, progress = FALSE)
  expect_identical(fit$status, "ok")
  expect_true(is.finite(fit$logL))
})

test_that("lambda and the joint crown fit resolve finite peaks next to a singular bound", {
  # Eigenvectors of each two-tip block are its sum and difference.
  # After centering, the quadratic is A / (2 * height - gap) + B / gap.
  for (values in list(c(0, 1e-8, 1, 1 + 1e-8), c(1, 1, 1e-20, 0))) {
    A <- (sum(values[3:4]) - sum(values[1:2]))^2 / 4
    B <- (diff(values[1:2])^2 + diff(values[3:4])^2) / 2
    for (terminal in c(1, 1e-20)) {
      tree <- ape::read.tree(text = sprintf(
        "((a:%1$.17g,b:%1$.17g):1,(c:%1$.17g,d:%1$.17g):1);", terminal))
      core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
      x <- setNames(values, tree$tip.label)
      height <- 1 + terminal
      gap <- 2 * height * B / (A + B)
      ll <- function(g) -2 * (1 + log(2 * pi * (A / (2 * height - g) + B / g) / 4)) -
        log((2 * height - g) * g)
      expected <- ll(gap)
      expect_no_warning(fit <- fast_lambda(tree, x, test = TRUE, progress = FALSE))
      expect_identical(fit$status, "ok")
      expect_equal(fit$lambda, height - gap, tolerance = 1e-15)
      expect_equal(fit$logL, expected, tolerance = 1e-13)
      expect_equal(fit$P / pchisq(2 * (expected - ll(height)), 1, lower.tail = FALSE),
        1, tolerance = 1e-12)
      expect_equal(fit$lambda_profile$logL[match(fit$lambda, fit$lambda_profile$lambda)], expected,
        tolerance = 1e-13)
      expect_true(all(is.finite(fit$lambda_CI)))

      set.seed(102)
      invisible(rnorm(2L * nrow(tree$edge) * 11L))
      seed <- .Random.seed
      set.seed(102)
      pooled <- heterogeneity_lambda_calibrate_cpp(list(core, core), list(x, x), 0,
        nsim = 11L, keep_null = TRUE)
      expect_equal(pooled$null_logLik, 2 * expected, tolerance = 1e-13)
      expect_equal(pooled$lambda_common, height - gap, tolerance = 1e-15)
      expect_equal(pooled$nsim_successful, 11L)
      expect_equal(pooled$P_heterogeneity, 1)
      expect_identical(.Random.seed, seed)
    }
  }
})

test_that("K retains an observed contrast far smaller than an unrelated trait value", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1e-60,d:1e-60):1);")
  x <- setNames(c(1, 1, 1e-20, 0), tree$tip.label)
  # Each covariance block has sum eigenvalue 3 or 2 + e and difference
  # eigenvalue 1 or e. Evaluate their contributions directly.
  e <- 1e-60
  sum_inv <- 2 / 3 + 2 / (2 + e)
  mu <- (sum(x[1:2]) / 3 + sum(x[3:4]) / (2 + e)) / sum_inv
  r <- x - mu
  energy <- sum(r[1:2])^2 / 6 + sum(r[3:4])^2 / (2 * (2 + e)) +
    diff(x[3:4])^2 / (2 * e)
  expected <- unname(sum(r^2) / energy / ((6 + 2 * e - 4 / sum_inv) / 3))
  expect_equal(as.numeric(fast_k(tree, x, progress = FALSE)) / expected, 1, tolerance = 1e-13)
  fit <- fast_k(tree, x, test = TRUE, nsim = 4L, permutations = rbind(1:4, 4:1, 1:4, 4:1),
    return_sim = TRUE, progress = FALSE)
  expect_equal(fit$K / expected, 1, tolerance = 1e-13)
  expect_equal(fit$sim.K[c(1L, 3L)] / expected, c(1, 1), tolerance = 1e-13)
})

test_that("lambda simulations retain terminal differences without a refined reference", {
  tree <- ape::read.tree(text = paste0(
    "(((a:1e-40,b:1e-40):1,(c:1e-40,d:1e-40):1):1,",
    "((e:.01,f:.01):1,(g:.02,h:.03):1):1);"))
  x <- setNames(c(1, 1, 1e-20, 0, 1, 1, 0, 0), tree$tip.label)
  nsim <- 19L
  set.seed(301)
  invisible(rnorm(12L * nsim))
  seed <- .Random.seed
  set.seed(301)
  fit <- fast_hetero(tree, x, "lambda", test = TRUE, nsim = nsim,
    min_tips = 4L, max_tips = 4L, progress = FALSE)
  expect_identical(fit$heterogeneity$status, "ok")
  expect_equal(fit$heterogeneity$lambda_common, 1, tolerance = 0)
  expect_equal(fit$heterogeneity$nsim_successful, nsim)
  expect_equal(fit$heterogeneity$P_heterogeneity, 1)
  expect_identical(.Random.seed, seed)

  short <- ape::extract.clade(tree, ape::getMRCA(tree, c("a", "c")))
  core <- compile_tree_cpp(short$edge, short$edge.length, 4L)
  y <- unname(x[short$tip.label])
  set.seed(301)
  fixed <- heterogeneity_lambda_calibrate_cpp(list(core, core), list(y, y),
    0, nsim, TRUE, lambda_fixed = 1)
  expect_equal(fixed$nsim_successful, nsim)
  expect_equal(fixed$P_heterogeneity, 1)
  expect_identical(.Random.seed, seed)
})

test_that("K handles very short terminal branches and resolves small tails", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- setNames(c(0, 1, 2, 4), tree$tip.label)
  permutations <- as.matrix(expand.grid(rep(list(1:4), 4L)))
  permutations <- permutations[apply(permutations, 1L, anyDuplicated) == 0L, ]
  dense_k <- function(v, value) {
    q <- solve(v, tol = 0)
    mean <- sum(q %*% value) / sum(q)
    residual <- value - mean
    norm <- (sum(diag(v)) - length(value) / sum(q)) / (length(value) - 1)
    sum(residual^2) / drop(crossprod(residual, q %*% residual)) / norm
  }

  for (size in c(1e-16, 1e-18, 1e-180, 1e-300)) {
    short <- tree
    short$edge.length[short$edge[, 2L] %in% c(1L, 3L)] <- size
    cov <- ape::vcv.phylo(short)
    expected <- dense_k(cov, x)
    fit <- suppressWarnings(fast_k(short, x, progress = FALSE))
    checked <- suppressWarnings(fast_k(short, x, test = TRUE, nsim = 24L,
      permutations = permutations, return_sim = TRUE, progress = FALSE))
    expect_equal(as.numeric(fit), expected, tolerance = 1e-12)
    expect_equal(checked$K, expected, tolerance = 1e-12)
    expect_equal(checked$sim.K, apply(permutations, 1L, function(i) dense_k(cov, x[i])),
      tolerance = 1e-12)
  }

  long <- ape::read.tree(text = "(((a:1,b:1):1,c:1):1,d:1e17);")
  cov <- ape::vcv.phylo(long)
  raw <- c(0, 1, 3, 9)
  max_row <- which.max(apply(permutations, 1L, function(i) dense_k(cov, raw[i])))
  y <- setNames(raw[permutations[max_row, ]], long$tip.label)
  fit <- fast_k(long, y, test = TRUE, nsim = 24L, permutations = permutations,
    return_sim = TRUE, progress = FALSE)
  expect_lt(fit$K, 1e-14)
  oracle <- apply(permutations, 1L, function(i) dense_k(cov, y[i]))
  expect_equal(fit$P, 2 / 24)
  expect_equal(fit$P, mean(oracle >= dense_k(cov, y) * (1 - 1e-13)))
})
