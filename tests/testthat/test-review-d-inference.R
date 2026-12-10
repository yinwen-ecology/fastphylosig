test_that("D includes ties under the exact random-association null", {
  tree <- ape::stree(8L, "balanced")
  tree$edge.length <- rep(1, nrow(tree$edge))
  states <- combn(8L, 2L, function(ones) as.integer(seq_len(8L) %in% ones))
  n <- ncol(states)
  brownian <- matrix(states[, 1L], nrow = 8L, ncol = n)
  run <- function(j, p_method) fast_d(tree, setNames(states[, j], tree$tip.label),
    nsim = n, random_states = states, brownian_states = brownian,
    p_method = p_method, progress = FALSE)

  exact <- vapply(seq_len(n), function(j) run(j, "exact")$P_random, numeric(1L))
  legacy <- vapply(seq_len(n), function(j) run(j, "legacy")$P_random, numeric(1L))
  expect_equal(sum(legacy <= .05), 4L)
  expect_equal(sum(exact <= .05), 0L)
  expect_equal(exact[legacy == 0], rep(4 / 28, 4L))
  expect_equal(run(1L, "exact")$MCSE_P_random, 0)
  expect_equal(run(1L, "monte_carlo")$P_random, 5 / 29)
  malformed <- states
  malformed[, n] <- malformed[, 1L]
  expect_error(fast_d(tree, setNames(states[, 1L], tree$tip.label),
    nsim = n, random_states = malformed, p_method = "exact", progress = FALSE),
    "every distinct allocation")
})

test_that("D streaming and kept draws agree, and untested plots retain missing P", {
  set.seed(45)
  tree <- ape::rtree(32L)
  x <- setNames(rep(0:1, 16L), tree$tip.label)
  run <- function(test = TRUE, keep = TRUE) {
    set.seed(92)
    fit <- fast_d(tree, x, test = test, nsim = 96L, return_sim = keep,
      keep_null = keep, progress = FALSE)
    list(fit = fit, seed = .Random.seed)
  }
  saved <- run()
  stream <- run(keep = FALSE)
  fields <- c("P_random", "P_Brownian", "MCSE_P_random", "MCSE_P_Brownian")
  expect_identical(saved$seed, stream$seed)
  expect_identical(saved$fit[fields], stream$fit[fields])
  expect_gte(saved$fit$P_random, 1 / 97)
  untested <- run(test = FALSE)
  expect_identical(untested$seed, saved$seed)
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit({ grDevices::dev.off(); unlink(path) }, add = TRUE)
  shown <- plot_signal(untested$fit)
  expect_identical(shown$P_random_display, "NA")
  expect_identical(shown$P_Brownian_display, "NA")

  tree <- ape::stree(8L, "balanced")
  tree$edge.length <- rep(1, nrow(tree$edge))
  singleton <- setNames(c(1, rep(0, 7L)), tree$tip.label)
  fit <- fast_d(tree, singleton, nsim = 32L, progress = FALSE)
  expect_true(is.na(fit$estimate) && is.na(fit$P_random) && is.na(fit$P_Brownian))
  expect_match(fit$note, "null means are identical")
  failed <- .d_null_summary(c(1, NA, 2), 1.5, "less", "monte_carlo")
  expect_true(is.na(failed$p))
  expect_equal(failed$n_failed, 1L)
})

test_that("polytomous D is insensitive to common branch units", {
  tree <- ape::read.tree(text =
    "((((a:.8,b:1):.4,c:2):.2,d:.3):.9,(e:1,f:1,g:.8):.7);")
  tree <- ape::reorder.phylo(tree, "pruningwise")
  states <- cbind(c(0, 1, 0, 1, 0, 1, 1), c(1, 1, 0, 0, 1, 0, 1))
  for (legacy in c(FALSE, TRUE)) {
    run <- function(scale) phylo_d_sums_cpp(states, tree$edge,
      tree$edge.length * scale, 7L, legacy_polytomy = legacy)
    for (scale in c(1e-180, 1e155)) expect_equal(run(scale), run(1), tolerance = 1e-12)
  }
  a <- phylo_d_sums_cpp(states, tree$edge, tree$edge.length, 7L, legacy_polytomy = FALSE)
  b <- phylo_d_sums_cpp(states[, 2:1], tree$edge, tree$edge.length, 7L, legacy_polytomy = FALSE)
  expect_identical(as.numeric(a), rev(as.numeric(b)))
})

test_that("D shared ER fits resolve the high-rate cell of the coarse grid", {
  lengths <- c(2.271674182733e-5, 2.98799943179867e-5, 1.85826885390995e-5,
    1.77974794079191e-5, 100, 1.48379546136806e-5)
  crown <- function(s) sprintf("((%s:%.17g,%s:%.17g):%.17g,(%s:%.17g,%s:%.17g):%.17g)",
    s[1], lengths[1], s[2], lengths[2], lengths[3], s[3], lengths[4], s[4], lengths[5], lengths[6])
  tree <- ape::read.tree(text = paste0("(", crown(letters[1:4]), ":1,",
    crown(letters[5:8]), ":1);"))
  x <- setNames(c(1, 1, 0, 0, 1, 0, 0, 1), letters[1:8])
  states <- t(combn(4L, 2L, function(i) as.numeric(seq_len(4L) %in% i)))
  likelihood <- function(q) {
    p <- -.5 * expm1(-2 * (q * lengths))
    mix <- function(a, b, r) cbind((1 - r) * a + r * b, r * a + (1 - r) * b)
    lhs <- mix(1 - states[, 1], states[, 1], p[1]) * mix(1 - states[, 2], states[, 2], p[2])
    rhs <- mix(1 - states[, 3], states[, 3], p[4]) * mix(1 - states[, 4], states[, 4], p[5])
    w <- rowMeans(mix(lhs[, 1], lhs[, 2], p[3]) * mix(rhs[, 1], rhs[, 2], p[6]))
    sum(log(w[c(1L, 3L)] / sum(w)))
  }
  expected <- optimize(likelihood, c(1000, 100000), maximum = TRUE)
  set.seed(42)
  fit <- fast_hetero(tree, x, "D", min_tips = 4L, max_tips = 4L,
    test = TRUE, nsim = 19L, d_nsim = 100L, progress = FALSE)
  expect_true(is.finite(fit$heterogeneity$q_common))
  expect_equal(likelihood(fit$heterogeneity$q_common), expected$objective, tolerance = 1e-8)
  expect_gt(expected$objective - likelihood(Inf), .04)
})
test_that("generated D nulls are invariant to a reversal of the state labels", {
  set.seed(99)
  binary <- ape::rtree(32L)
  polytomy <- ape::stree(32L, "star")
  polytomy$tip.label <- binary$tip.label
  polytomy$edge.length <- seq_len(32L) / 32
  for (tree in list(binary, polytomy)) for (ones in c(13L, 16L, 19L)) {
    x <- setNames(c(rep(0, 32L - ones), rep(1, ones)), tree$tip.label)
    renamed <- setNames(c("z", "a")[x + 1L], names(x))
    run <- function(values) {
      set.seed(72)
      fit <- fast_d(tree, values, nsim = 199L, progress = FALSE)
      list(fields = fit[c("DEstimate", "P_random", "P_Brownian", "Parameters", "Permutations")],
           seed = .Random.seed)
    }
    expect_identical(run(x), run(renamed))
  }
})
test_that("D reports reversed null means without changing contrast-tail inference", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = 0, b = 1, c = 0, d = 1)
  random <- matrix(c(0, 0, 1, 1), nrow = 4L, ncol = 4L)
  brownian <- matrix(x, nrow = 4L, ncol = 4L)
  fit <- fast_d(tree, x, nsim = 4L, random_states = random,
                brownian_states = brownian, progress = FALSE)
  expect_lt(fit$Parameters$MeanRandom, fit$Parameters$MeanBrownian)
  expect_identical(fit$note, .d_reversed_scale_note)
  expect_equal(fit$P_Brownian, 1)
  expect_equal(fit$P_random, 1)
})
