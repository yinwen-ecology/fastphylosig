test_that("K keeps finite contrasts with both subnormal and very long branches", {
  tree <- ape::stree(3L, "star")
  exponent <- c(-1074L, 1023L, 742L)
  tree$edge.length <- 2^exponent[tree$edge[, 2L]]
  x <- stats::setNames(c(4, 3, 4), tree$tip.label)
  y <- matrix(x, ncol = 1L)
  core <- compile_tree_cpp(tree$edge, tree$edge.length, 3L)
  fit <- fast_k_tree_batch_cpp(core, y)
  # Independent diagonal-covariance ratios, rounded to double precision.
  expected <- c(2, 2^-279, 2^-280)
  expect_equal(fit$K, expected[[1L]], tolerance = 1e-12)
  expect_equal(fit$denominator / 2^-1023, 1, tolerance = 1e-12)
  expect_equal(fit$normalization / 2^1022, 1, tolerance = 1e-12)
  expect_equal(as.numeric(fast_k(tree, x, progress = FALSE)), 2, tolerance = 1e-12)

  perms <- rbind(1:3, c(2L, 1L, 3L), c(1L, 3L, 2L))
  set.seed(393)
  seed <- .Random.seed
  tested <- fast_k(tree, x, test = TRUE, nsim = 3L, permutations = perms,
                   return_sim = TRUE, progress = FALSE)
  expect_equal(tested$sim.K / expected, rep(1, 3L), tolerance = 1e-12)
  expect_equal(tested$P, 1 / 3)
  expect_identical(.Random.seed, seed)

  null <- heterogeneity_bm_k_cpp(core, 12L, 4L)
  null_seed <- .Random.seed
  set.seed(393)
  invisible(stats::rnorm(12L * nrow(tree$edge)))
  expect_true(all(is.finite(null)))
  expect_identical(null_seed, .Random.seed)
})

test_that("extreme K branch ranges preserve exact permutation ties", {
  tree <- ape::stree(4L, "star")
  tree$edge.length <- ifelse(tree$edge[, 2L] == 1L, 2^-1074, 2^1023)
  x <- stats::setNames(c(-39, -16, 15, -29), tree$tip.label)
  permutations <- rbind(1:4, c(1L, 4L, 3L, 2L))
  tested <- fast_k(tree, x, test = TRUE, nsim = 2L, permutations = permutations,
                   return_sim = TRUE, progress = FALSE)
  expect_equal(tested$sim.K, c(1, 1), tolerance = 1e-14)
  expect_identical(tested$P, 1)
})

test_that("K restores a GLS intercept whose observations span extreme units", {
  edge <- cbind(rep(4L, 3L), 1:3)
  core <- compile_tree_cpp(edge, 2^c(-1074L, 1023L, 1023L), 3L)
  y <- matrix(c(2^-1000, 2^1015, -2^1015), ncol = 1L)
  fit <- fast_k_tree_batch_cpp(core, y)
  # The long-branch observations cancel in the diagonal GLS mean.
  expect_equal(fit$gls_mean / 2^-1000, 1, tolerance = 1e-13)
  expect_equal(fit$K, 1, tolerance = 1e-13)
})

test_that("K joint scale invariance does not require extended long double", {
  tree <- ape::read.tree(text = "((a:0.3,b:0.8):0.6,(c:0.4,d:0.9):1.1);")
  x <- cbind(c(0, 2, -1, 4), c(3, 1, 0, -2))
  perms <- rbind(1:4, 4:1, c(2:4, 1), c(3, 4, 1, 2))
  storage.mode(perms) <- "integer"
  core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  reference <- fast_k_tree_batch_cpp(core, x, 1L)
  null_reference <- fast_k_tree_permutation_cpp(core, x, 4L, perms,
    1L, TRUE, TRUE, 1L, 2L)
  for (bs in c(1, 1e-200, 1e200)) for (xs in c(1, 1e160, 1e-170)) {
    scaled_core <- compile_tree_cpp(tree$edge, tree$edge.length * bs, 4L)
    value <- fast_k_tree_batch_cpp(scaled_core, x * xs, 1L)
    null <- fast_k_tree_permutation_cpp(scaled_core, x * xs, 4L, perms,
      1L, TRUE, TRUE, 1L, 2L)
    expect_equal(value$K, reference$K, tolerance = 1e-12)
    expect_equal(value$gls_mean / xs, reference$gls_mean, tolerance = 1e-12)
    expect_equal(value$normalization / bs, reference$normalization, tolerance = 1e-12)
    expect_equal(value$sum_inv * bs, reference$sum_inv, tolerance = 1e-12)
    expect_equal(null$K, null_reference$K, tolerance = 1e-12)
    expect_equal(null$sim_K, null_reference$sim_K, tolerance = 1e-12)
    expect_identical(null$P, null_reference$P)
    expect_equal(null$normalization / bs, null_reference$normalization, tolerance = 1e-12)
    expect_equal(null$sum_inv * bs, null_reference$sum_inv, tolerance = 1e-12)
  }
})

test_that("public K scaling preserves nulls and RNG across thread policies", {
  set.seed(711)
  tree <- ape::rtree(20)
  x <- matrix(rnorm(40), 20, 2, dimnames = list(tree$tip.label, c("a", "b")))
  run <- function(branch_scale, trait_scale, threads) {
    tr <- tree; tr$edge.length <- tr$edge.length * branch_scale
    set.seed(712)
    fit <- fast_k(tr, x * trait_scale, test = TRUE, nsim = 19,
      return_sim = TRUE, ncores = threads, verbose = FALSE, progress = FALSE)
    list(fit = fit, seed = .Random.seed)
  }
  reference <- run(1, 1, 1L)
  for (threads in c(1L, 2L)) for (bs in c(1e-200, 1e200)) {
    actual <- run(bs, 1e160, threads)
    expect_equal(actual$fit$K_fast, reference$fit$K_fast, tolerance = 1e-12)
    expect_equal(actual$fit$P_fast, reference$fit$P_fast, tolerance = 1e-12)
    expect_identical(actual$seed, reference$seed)
  }
})

test_that("K handles positive subnormal edges and restores finite normalization", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- matrix(c(0, 2, -1, 4), 4, 1)
  core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  reference <- fast_k_tree_batch_cpp(core, x, 1L)
  for (bs in c(1e-309, 5e307)) {
    scaled <- compile_tree_cpp(tree$edge, tree$edge.length * bs, 4L)
    actual <- fast_k_tree_batch_cpp(scaled, x, 1L)
    expect_equal(actual$K, reference$K, tolerance = 1e-12)
    expect_equal(actual$normalization / bs, reference$normalization, tolerance = 1e-12)
  }
})

test_that("K BM null scale recovery consumes the same random stream", {
  tree <- ape::read.tree(text = "((a:0.3,b:0.8):0.6,(c:0.4,d:0.9):1.1);")
  run <- function(bs) {
    core <- compile_tree_cpp(tree$edge, tree$edge.length * bs, 4L)
    set.seed(713)
    result <- heterogeneity_bm_k_cpp(core, 19L, 4L)
    list(result = result, seed = .Random.seed)
  }
  ordinary <- run(1)
  for (bs in c(1e-200, 1e200)) {
    actual <- run(bs)
    expect_equal(actual$result, ordinary$result, tolerance = 1e-12)
    expect_identical(actual$seed, ordinary$seed)
  }
})

test_that("native permutation rejects parent ids before indexing", {
  tree <- ape::read.tree(text="((a:1,b:1):1,(c:1,d:1):1);")
  core <- compile_tree_cpp(tree$edge,tree$edge.length,4L)
  X <- matrix(c(0,2,-1,4),4L)
  for (bad in c(-2147483647L, -1L, 0L, 2147483647L)) {
    altered <- core
    altered$parent[1L] <- bad
    expect_error(fast_k_tree_permutation_cpp(altered,X,5L),"parent.*invalid")
  }
})

test_that("shared root stems cancel from K and preserve the Brownian draw order", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- setNames(c(.4, 1.2, -1, 5), tree$tip.label)
  run <- function(tr) {
    set.seed(712)
    result <- fast_k(tr, x, test = TRUE, nsim = 19L, return_sim = TRUE,
      progress = FALSE)
    list(fit = result[c("K", "sim.K", "P")], seed = .Random.seed)
  }
  crown <- run(tree)
  # All tips have Brownian variance 2, GLS weight 1/4 and 1'C^-1 1 = 4/3.
  expect_equal(crown$fit$K, (sum((x - mean(x))^2) /
    sum((x - mean(x)) * solve(ape::vcv.phylo(tree), x - mean(x)))) / (5 / 3))

  core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  set.seed(713)
  draws <- matrix(rnorm(8L * 19L), 8L, 19L)[-(1:2), , drop = FALSE]
  values <- matrix(0, core$n_total, 19L)
  for (i in seq_len(nrow(draws))) {
    node <- core$preorder[i + 1L]
    values[node, ] <- values[core$parent[node], ] + draws[i, ]
  }
  expected_seed <- .Random.seed
  expected <- fast_k_tree_batch_cpp(core, values[1:4, , drop = FALSE], 4L)$K
  for (stem in c(1, 1e20, 1e80)) {
    with_stem <- tree
    with_stem$edge[with_stem$edge > 4L] <- with_stem$edge[with_stem$edge > 4L] + 2L
    with_stem$edge <- rbind(c(5L, 6L), c(6L, 7L), with_stem$edge)
    with_stem$edge.length <- c(stem, stem, with_stem$edge.length)
    with_stem$Nnode <- with_stem$Nnode + 2L
    attr(with_stem, "order") <- NULL
    actual <- run(with_stem)
    expect_equal(actual$fit, crown$fit, tolerance = 1e-13)
    expect_identical(actual$seed, crown$seed)
    expect_equal(as.numeric(fast_k(with_stem, x, progress = FALSE)), crown$fit$K,
      tolerance = 1e-13)

    stem_core <- compile_tree_cpp(with_stem$edge, with_stem$edge.length, 4L)
    set.seed(713)
    bm <- heterogeneity_bm_k_cpp(stem_core, 19L, 4L)
    expect_equal(bm, expected, tolerance = 1e-13)
    expect_identical(.Random.seed, expected_seed)
  }
})
