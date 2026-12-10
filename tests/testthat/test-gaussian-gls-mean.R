test_that("opposing observations do not erase the reported GLS mean", {
  set.seed(372L)
  seed <- .Random.seed
  edge <- cbind(rep(4L, 3L), 1:3)
  for (branches in list(c(1, 1, 1), c(1, 2, 4))) {
    core <- compile_tree_cpp(edge, branches, 3L)
    expected <- if (branches[2L] == 1) 1 / 3 else 1
    for (exponent in c(40L, 95L, 500L)) {
      large <- 2^exponent
      x <- if (branches[2L] == 1) c(-large, large, 1) else c(-large, 2 * large, 7)
      X <- cbind(x, -x)
      k <- fast_k_tree_batch_cpp(core, X)
      l <- fast_lambda_tree_fixed_cpp(core, X, c(0, 0.5, 1))
      expect_identical(fast_k_tree_batch_cpp(core, X, report_diagnostics = FALSE), list(K = k$K))
      expect_equal(k$gls_mean, c(expected, -expected), tolerance = 1e-13)
      expect_equal(l$gls_mean, matrix(rep(c(expected, -expected), each = 3L), 3L),
                   tolerance = 1e-13)
      expect_true(all(is.finite(k$K)))
      expect_true(all(l$valid))
    }
  }
  expect_identical(.Random.seed, seed)
})

test_that("correlated lambda estimates report the mean of equal-weight tips", {
  phy <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  core <- compile_tree_cpp(phy$edge, phy$edge.length, 4L)
  # This covariance has equal row sums at each lambda, hence the GLS mean
  # is the arithmetic mean. Place the small values on different crowns.
  X <- cbind(c(-2^650, 1, 2^650, 3), c(1, -2^650, 3, 2^650))
  fixed <- fast_lambda_tree_fixed_cpp(core, X, c(0, 0.5, 1, 1.25))
  optimized <- fast_lambda_tree_optimize_cpp(core, X)
  expect_equal(fixed$gls_mean, matrix(1, 4L, 2L), tolerance = 1e-13)
  expect_equal(optimized$gls_mean, c(1, 1), tolerance = 1e-13)
  expect_true(all(fixed$valid))
  expect_true(all(optimized$valid))
})

test_that("GLS cancellation is stable across reordered multifurcations", {
  branch <- c(8, 2, 8, 1 / 16, 8, 4, 8)
  order <- c(7L, 1L, 6L, 3L, 2L, 5L, 4L)
  edge <- rbind(c(15L, 16L), cbind(rep(16L, 7L), 1:7),
                c(15L, 17L), cbind(rep(17L, 7L), 7L + order))
  core <- compile_tree_cpp(edge, c(1, branch, 1, branch[order]), 14L)
  large <- c(0, -8, -2, -5, -2, 6, 0) * 2^500
  small <- c(.5, rep(0, 5), .125, 1.25, rep(0, 5), 2)
  X <- matrix(c(large, -large) + small, ncol = 1L)
  grid <- c(0, .125, .5, 1)
  expected <- vapply(grid, function(lambda) {
    weight <- 1 / rep(branch + (1 - lambda), 2L)
    sum(small * weight) / sum(weight)
  }, numeric(1L))
  k <- fast_k_tree_batch_cpp(core, X)
  expect_equal(k$gls_mean, expected[[4L]], tolerance = 1e-13)
  expect_identical(fast_k_tree_batch_cpp(core, X, report_diagnostics = FALSE), list(K = k$K))
  expect_equal(as.numeric(fast_lambda_tree_fixed_cpp(core, X, grid)$gls_mean),
               expected, tolerance = 1e-13)
})

test_that("opposing tip precision contributions cancel with unequal branches", {
  phy <- ape::read.tree(text = "(((a:3,b:7,c:1):1,d:2):1,e:4);")
  core <- compile_tree_cpp(phy$edge, phy$edge.length, 5L)
  X <- matrix(c(-3 * 2^500, 7 * 2^500, 1, 2, .5), ncol = 1L)
  small <- c(0, 0, 1, 2, .5)
  covariance <- ape::vcv.phylo(phy)
  weights <- solve(covariance, rep(1, 5L))
  expected <- sum(weights * small) / sum(weights)
  expect_equal(fast_k_tree_batch_cpp(core, X)$gls_mean, expected, tolerance = 1e-13)
  expect_equal(as.numeric(fast_lambda_tree_fixed_cpp(core, X, 1)$gls_mean),
               expected, tolerance = 1e-13)

  branch <- c(3, 7, 11, 1)
  star <- compile_tree_cpp(cbind(5L, 1:4), branch, 4L)
  X <- matrix(branch * c(2^500, 3 * 2^500, -4 * 2^500, 1), ncol = 1L)
  expected <- 1 / sum(1 / branch)
  expect_equal(fast_k_tree_batch_cpp(star, X)$gls_mean, expected, tolerance = 1e-13)
  expect_equal(as.numeric(fast_lambda_tree_fixed_cpp(star, X, 1)$gls_mean),
               expected, tolerance = 1e-13)
})
