test_that("D and Delta reject simultaneously supplied x and X", {
  expect_error(
    fast_d(NULL, x = NULL, X = NULL, progress = FALSE),
    "only one of x or X"
  )
  expect_error(
    fast_delta(NULL, x = NULL, X = NULL, progress = FALSE),
    "only one of x or X"
  )
})

test_that("fast_ace validates method as a scalar supported value", {
  skip_if_not_installed("ape")
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = "A", b = "A", c = "B", d = "B")

  expect_error(
    fast_ace(x, tree, method = NA_character_, progress = FALSE),
    "single, non-missing character string"
  )
  expect_error(
    fast_ace(x, tree, method = c("ML", "ML"), progress = FALSE),
    "single, non-missing character string"
  )
  expect_error(
    fast_ace(x, tree, method = "REML", progress = FALSE),
    "supports only method = \"ML\""
  )
})

test_that("Delta ignores nsim when permutation testing is disabled", {
  skip_if_not_installed("ape")
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = "A", b = "A", c = "B", d = "B")
  unused_nsim <- new.env(parent = emptyenv())

  fit <- suppressWarnings(fast_delta(
    tree, x, test = FALSE, nsim = unused_nsim,
    mcmc_sim = 2L, thin = 1L, burn = 1L,
    verbose = FALSE, progress = FALSE
  ))

  expect_s3_class(fit, "fastphylosig_result")
  expect_true(all(is.na(fit$requested_simulations)))
  expect_error(
    fast_delta(
      tree, x, test = TRUE, nsim = unused_nsim,
      mcmc_sim = 2L, thin = 1L, burn = 1L,
      verbose = FALSE, progress = FALSE
    ),
    "positive integer when test = TRUE"
  )
})

test_that("trait tables share one species-name contract", {
  skip_if_not_installed("ape")
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")

  unnamed <- data.frame(trait = c(0, 0, 1, 1))
  fit <- fast_d(
    tree, unnamed, test = FALSE, verbose = FALSE, progress = FALSE
  )
  expect_s3_class(fit, "fastphylosig_result")

  named <- stats::setNames(c(0, 0, 1, 1), tree$tip.label)
  matched <- match_tree_data(tree, data = named, verbose = FALSE)
  expect_named(matched$data, "x")

  wrong_length <- data.frame(trait = c(0, 1, 0))
  expect_error(
    fast_d(
      tree, wrong_length, test = FALSE, verbose = FALSE, progress = FALSE
    ),
    "non-empty species names"
  )

  duplicated <- matrix(
    c("A", "A", "B", "B"), ncol = 1L,
    dimnames = list(c("a", "a", "c", "d"), "trait")
  )
  expect_error(
    fastphylosig:::.as_named_trait_table(
      duplicated, tree, verbose = FALSE, input_name = "data"
    ),
    "species names must be unique"
  )
})
test_that("simulation counts are checked before conversion to R integers", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = 0, b = 1, c = 0, d = 1)
  set.seed(71)
  seed <- .Random.seed
  expect_no_warning(expect_error(fast_k(tree, x, test = TRUE, nsim = 2^31,
    progress = FALSE), "R integer range"))
  expect_no_warning(expect_error(fast_delta(tree, x, test = TRUE, nsim = 2^31,
    progress = FALSE), "R integer range"))
  expect_no_warning(expect_error(fast_delta(tree, x, mcmc_sim = 2^31,
    progress = FALSE), "R integer range"))
  expect_error(fast_delta(tree, x, thin = TRUE, progress = FALSE), "must be finite integers")
  expect_error(fast_d(tree, x, nsim = 2^30, random_states = matrix(x, 4L),
    progress = FALSE), "combined D null-state matrix")
  expect_identical(.Random.seed, seed)
})

test_that("ACE aligns a one-column trait matrix by its species row names", {
  tree <- ape::read.tree(text = paste0(
    "(((a:.1,b:.1):.1,(c:.1,d:.1):.1):1,",
    "((e:.1,f:.1):.1,(g:.1,h:.1):.1):1);"
  ))
  x <- stats::setNames(rep(c("A", "B"), each = 4L), tree$tip.label)
  ord <- c(1L, 5L, 2L, 6L, 3L, 7L, 4L, 8L)
  shuffled <- matrix(x[ord], ncol = 1L, dimnames = list(names(x)[ord], NULL))
  fit <- function(z) fast_ace(z, tree, CI = TRUE, progress = FALSE)
  reference <- fit(x)
  actual <- fit(shuffled)
  expect_identical(actual$loglik, reference$loglik)
  expect_identical(actual$rates, reference$rates)
  expect_identical(actual$lik.anc, reference$lik.anc)
  expect_error(fit(cbind(shuffled, shuffled)), "one-column matrix")
  rownames(shuffled)[[1L]] <- "unmatched"
  expect_error(fit(shuffled), "names of x must match phy")
})

test_that("signal calculations reject empty and structured trait columns clearly", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- stats::setNames(c(0, 0, 1, 1), tree$tip.label)
  nested <- data.frame(pair = I(cbind(x, rev(x))), row.names = names(x))
  empty <- nested[, FALSE, drop = FALSE]
  list_column <- data.frame(state = I(as.list(x)), row.names = names(x))
  array_input <- array(x, dim = c(4L, 1L, 1L),
                       dimnames = list(names(x), "trait", "slice"))
  set.seed(271)
  seed <- .Random.seed
  for (fit in list(fast_k, fast_lambda, fast_d, fast_delta,
                   function(t, z, ...) fast_hetero(t, z, min_tips = 3L, ...))) {
    expect_error(fit(tree, empty, progress = FALSE), "at least one trait column")
    expect_error(fit(tree, nested, progress = FALSE),
                 "one atomic value per species.*pair")
    expect_error(fit(tree, list_column, progress = FALSE),
                 "one atomic value per species.*state")
    expect_error(fit(tree, array_input, progress = FALSE), "vector, matrix, or data.frame")
  }
  expect_identical(.Random.seed, seed)
})

test_that("mixed trait masks distinguish explicit NA factor levels from labels", {
  table <- data.frame(
    factor = factor(c("NA", NA, "b", "b"), exclude = NULL),
    ordered = factor(c(NA, "NA", "b", NA), ordered = TRUE, exclude = NULL),
    character = c("NA", NA, "b", "b"),
    number = c(Inf, NA, NaN, 0),
    complex = c(1 + 2i, NaN + 1i, NA_complex_, 2 + 0i),
    row.names = letters[1:4]
  )
  expected <- cbind(
    factor = c(TRUE, FALSE, TRUE, TRUE),
    ordered = c(FALSE, TRUE, TRUE, FALSE),
    character = c(TRUE, FALSE, TRUE, TRUE),
    number = c(TRUE, FALSE, FALSE, TRUE),
    complex = c(TRUE, FALSE, FALSE, TRUE)
  )
  rownames(expected) <- rownames(table)
  expect_identical(fastphylosig:::.trait_present_matrix(table), expected)
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  prepared <- fastphylosig:::.prepare_analysis(tree, table, "D",
    data_kind = "categorical", verbose = FALSE)
  expect_identical(prepared$na_patterns$keep, list(c(1L, 3L, 4L), 2:3, c(1L, 4L)))
})

test_that("non-finite complex traits fail consistently before categorical fitting", {
  tree <- ape::stree(32L, "balanced")
  tree$edge.length <- rep(1, nrow(tree$edge))
  nodes <- tree$edge[tree$edge[, 1L] == 33L, 2L]
  x <- stats::setNames(rep(c(0, 1), 16L), tree$tip.label)
  control <- list(model = "ER", mcmc_sim = 80L, thin = 2L, burn = 10L)
  set.seed(441L)
  seed <- .Random.seed
  for (value in c(Inf + 1i, NaN + 1i)) {
    invalid <- x + 1i
    invalid[1L] <- value
    expect_error(fast_ace(invalid, tree, CI = FALSE, progress = FALSE),
                 "non-finite values other than NA")
    for (method in c("D", "Delta")) {
      options <- if (method == "D") list(nsim = 11L) else control
      fit <- do.call(fast_signal, c(list(tree = tree, data = invalid,
        method = method, progress = FALSE), options))
      expect_identical(fit$status, "invalid_trait")
      expect_true(is.na(fit$estimate))
      expect_match(fit$message, "non-finite values other than NA")
      expect_error(fast_hetero(tree, invalid, method = method, nodes = nodes,
        min_tips = 8L, progress = FALSE), "non-finite values other than NA")
    }
  }
  expect_identical(.Random.seed, seed)

  invalid <- x + 1i
  invalid[1L] <- Inf + 1i
  batch <- data.frame(good = x, invalid = invalid, row.names = names(x))
  for (method in c("D", "Delta")) {
    fit <- function(data) suppressWarnings(fast_hetero(tree, data, method = method,
      nodes = nodes, min_tips = 8L, d_nsim = 29L, overall = TRUE,
      delta_control = control, progress = FALSE))
    set.seed(635L)
    expected <- fit(batch["good"])
    seed <- .Random.seed
    set.seed(635L)
    actual <- fit(batch)
    expect_identical(.Random.seed, seed)
    expect_identical(actual$clades$status[actual$clades$trait == "invalid"],
                     rep("invalid_trait", 2L))
    expect_identical(actual$overall$status[[2L]], "invalid_trait")
    expect_equal(actual$clades[actual$clades$trait == "good", ],
                 expected$clades, ignore_attr = "row.names")
    expect_equal(actual$overall[1L, ], expected$overall, ignore_attr = "row.names")
  }
})

test_that("complex category identity survives colliding display labels", {
  tree <- ape::stree(32L, "balanced")
  tree$edge.length <- rep(1, nrow(tree$edge))
  x <- stats::setNames(rep(c(0, 1), 16L), tree$tip.label)
  z <- stats::setNames((1 + x * .Machine$double.eps) + 1i, names(x))
  expect_length(unique(as.character(z)), 1L)
  expect_identical(as.integer(fastphylosig:::.trait_factor(z)), as.integer(x) + 1L)
  fit <- function(value) {
    set.seed(439L)
    result <- fast_d(tree, value, nsim = 49L, return_sim = TRUE, progress = FALSE)
    list(result = result, seed = .Random.seed)
  }
  expected <- fit(x)
  actual <- fit(z)
  expect_true(is.finite(actual$result$DEstimate))
  expect_identical(actual$result$DEstimate, expected$result$DEstimate)
  expect_identical(actual$result$P_random, expected$result$P_random)
  expect_identical(actual$result$P_Brownian, expected$result$P_Brownian)
  expect_identical(actual$result$Permutations, expected$result$Permutations)
  expect_identical(actual$seed, expected$seed)
})
