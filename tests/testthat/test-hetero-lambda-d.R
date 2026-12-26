.hetero_dense_ll <- function(tree, x, lambda) {
  C <- ape::vcv.phylo(tree)[tree$tip.label, tree$tip.label]
  C <- lambda * (C - diag(diag(C))) + diag(diag(C))
  ans <- tryCatch({
    inv <- solve(C)
    mean <- sum(inv %*% x) / sum(inv)
    s2 <- as.numeric(crossprod(x-mean, inv %*% (x-mean)))/length(x)
    -.5*(length(x)*(log(2*pi)+log(s2)+1) + as.numeric(determinant(C, TRUE)$modulus))
  }, error = function(e) -Inf)
  if (is.finite(ans)) ans else -Inf
}

test_that("shared lambda and its bootstrap match independent dense/R references", {
  z <- .hetero_fixture()
  z$X[c(3, 36), 1] <- NA_real_
  trees <- lapply(z$nodes, function(node) {
    s <- ape::extract.clade(z$tree, node)
    ape::keep.tip(s, s$tip.label[!is.na(z$X[s$tip.label, 1])])
  })
  cores <- lapply(trees, function(s) compile_tree_cpp(s$edge, s$edge.length, length(s$tip.label)))
  pooled <- function(lambda) sum(vapply(trees, function(s)
    .hetero_dense_ll(s, z$X[s$tip.label, 1], lambda), numeric(1)))
  bound <- min(vapply(cores, function(core) {
    if (diff(range(core$root_distance[seq_len(core$n_tip)])) > 1e-7) return(1)
    min(core$root_distance[seq_len(core$n_tip)] / core$root_distance[core$parent[seq_len(core$n_tip)]])
  }, numeric(1)))
  ref <- optimize(pooled, c(0, bound), maximum = TRUE, tol = 1e-7)
  candidates <- c(0, ref$maximum)
  common <- candidates[which.max(vapply(candidates, pooled, numeric(1)))]
  set.seed(531)
  h <- fast_hetero(z$tree, z$X, method = "lambda", nodes = z$nodes,
    min_tips = 10, test = TRUE, nsim = 19, keep_null = TRUE, progress = FALSE,
    lambda_reference = "ML")
  expect_equal(h$heterogeneity$lambda_common, common, tolerance = 2e-6)
  seed <- .Random.seed
  set.seed(531)
  reference <- numeric(19)
  for (b in seq_len(19)) {
    estimates <- vapply(seq_along(cores), function(i) {
      core <- cores[[i]]; nt <- core$n_tip
      variance <- h$heterogeneity$lambda_common*core$branch_length_by_node
      variance[seq_len(nt)] <- variance[seq_len(nt)] +
        (1-h$heterogeneity$lambda_common)*core$root_distance[seq_len(nt)]
      values <- numeric(core$n_total)
      for (node in core$preorder[-1]) values[node] <- values[core$parent[node]] + rnorm(1)*sqrt(variance[node])
      fast_lambda(trees[[i]], setNames(values[seq_len(nt)], trees[[i]]$tip.label),
        lambda_profile = FALSE, progress = FALSE, verbose = FALSE)$estimate
    }, numeric(1))
    reference[b] <- sd(estimates)
  }
  expect_equal(h$null[[1]], reference, tolerance = 1e-10)
  expect_identical(.Random.seed, seed)
  expect_equal(h$heterogeneity$P_heterogeneity, (1+sum(reference >= h$heterogeneity$dispersion))/20)
  expect_true(is.na(h$heterogeneity$P_BM))
  set.seed(531)
  scaled <- fast_hetero(z$tree, 50+3*z$X, method = "lambda", nodes = z$nodes,
    min_tips = 10, test = TRUE, nsim = 19, keep_null = TRUE, progress = FALSE,
    lambda_reference = "ML")
  expect_equal(scaled$null, h$null, tolerance = 1e-8)
})

test_that("lambda heterogeneity includes tied boundary dispersions", {
  labels <- matrix(sprintf("t%03d", seq_len(64L)), nrow = 4L)
  crowns <- apply(labels, 2L, function(t)
    sprintf("((%s:1,%s:1.3):1,(%s:1.1,%s:.7):1):.8", t[1L], t[2L], t[3L], t[4L]))
  tree <- ape::read.tree(text = paste0("(", paste(crowns, collapse = ","), ");"))
  nodes <- tree$edge[tree$edge[, 1L] == 65L, 2L]
  x <- setNames(c(rep(c(-1, -1.02, 1, .98), 3L),
    rep(c(-1, .98, -1.02, 1), 13L)), as.vector(labels))
  set.seed(981)
  fit <- fast_hetero(tree, x, "lambda", nodes = nodes, min_tips = 4L,
    test = TRUE, nsim = 199L, keep_null = TRUE, overall = FALSE, progress = FALSE)
  expect_identical(sort(fit$clades$estimate), c(rep(0, 13L), rep(1, 3L)))
  # Assignments with three or thirteen boundary estimates of one have
  # exactly the same variance, 3 * 13 / (16 * 15).
  boundary_sd <- sqrt(3 * 13 / (16 * 15))
  expect_equal(fit$heterogeneity$dispersion, boundary_sd, tolerance = 1e-15)
  draws <- fit$null[[1L]]
  ties <- abs(draws - boundary_sd) <= 8 * .Machine$double.eps * boundary_sd
  expect_true(any(ties))
  count <- sum(draws > boundary_sd | ties)
  expect_equal(fit$heterogeneity$exceedance_count, count)
  expect_equal(fit$heterogeneity$P_heterogeneity, (1 + count) / 200)
})

# Direct R contrast recursion and full count-by-count recalculation oracle.

test_that("D normalization matches independent repeated contrasts", {
  set.seed(923)
  tree <- ape::rtree(8)
  core <- compile_tree_cpp(tree$edge, tree$edge.length, 8L)
  x <- c(0, 0, 0, 1, 1, 1, 0, 1)
  set.seed(45)
  fit <- heterogeneity_d_calibrate_cpp(list(core), list(x), 41L, 0L, FALSE, FALSE)
  seed <- .Random.seed
  rs <- bs <- 0
  set.seed(45)
  for (b in 1:41) {
    order <- 1:8
    for (k in 8:2) { j <- floor(runif(1, 0, k))+1L; order[c(k, j)] <- order[c(j, k)] }
    bm <- numeric(core$n_total)
    for (node in core$preorder[-1]) bm[node] <- bm[core$parent[node]]+rnorm(1)*sqrt(core$branch_length_by_node[node])
    bm_order <- order(bm[1:8])
    r <- v <- numeric(8); r[order[1:4]] <- 1; v[bm_order[1:4]] <- 1
    rs <- rs+.hetero_d_contrast(core, r)
    bs <- bs+.hetero_d_contrast(core, v)
  }
  rs <- rs/41; bs <- bs/41
  expect_equal(fit$D_mean_random, rs, tolerance = 1e-12)
  expect_equal(fit$D_mean_Brownian, bs, tolerance = 1e-12)
  expect_identical(.Random.seed, seed)
  expect_equal(fit$estimate, (.hetero_d_contrast(core, x)-bs)/(rs-bs), tolerance = 1e-12)
})

test_that("D supports binary labels, missing tips, tests, and distinct overall tests", {
  z <- .hetero_fixture()
  x <- setNames(rep(c(0, 1, 0, 0, 1, 1, 0, 1), 8), z$tree$tip.label)
  x[c(2, 38)] <- NA
  set.seed(932)
  h <- fast_hetero(z$tree, x, method = "D", nodes = z$nodes,
    min_tips = 10, test = TRUE, nsim = 29, d_nsim = 99, keep_null = TRUE,
    overall_test = TRUE, progress = FALSE)
  expect_equal(h$clades$n_species, c(31L, 31L))
  expect_identical(h$heterogeneity$status, "ok")
  expect_equal(h$heterogeneity$P_heterogeneity,
    (1+sum(h$null[[1]] >= h$heterogeneity$dispersion))/30)
  expect_equal(h$clades$estimate, (h$clades$D_contrast-h$clades$D_mean_Brownian)/
    (h$clades$D_mean_random-h$clades$D_mean_Brownian))
  seed <- .Random.seed
  set.seed(932)
  labelled <- fast_hetero(z$tree, setNames(ifelse(is.na(x), NA, ifelse(x == 0, "absent", "present")), names(x)),
    method = "D", nodes = z$nodes, min_tips = 10, test = TRUE, nsim = 29,
    d_nsim = 99, keep_null = TRUE, overall_test = TRUE, simulation_chunk = 11,
    progress = FALSE)
  # Display labels differ deliberately; numerical coding/estimators do not.
  comparable <- setdiff(names(h$clades), c("state_counts", "state_frequencies"))
  expect_equal(labelled$clades[, comparable], h$clades[, comparable])
  expect_equal(labelled$heterogeneity, h$heterogeneity)
  expect_equal(labelled$null, h$null)
  expect_identical(.Random.seed, seed)
  file <- tempfile(fileext = ".pdf"); grDevices::pdf(file)
  p <- plot(h, tree = z$tree)
  expect_match(p$summary_text[2], "random.*Brownian")
  expect_match(p$summary_text[4], "Conditional ER heterogeneity P")
  expect_identical(.Random.seed, seed)
  grDevices::dev.off(); unlink(file)
  expect_error(fast_hetero(z$tree, 1:64, method = "D", progress = FALSE), "more than two states")
  expect_error(fast_hetero(z$tree, x, method = "D", d_nsim = 1, progress = FALSE), "d_nsim")
  flat <- fast_hetero(z$tree, rep(1, 64), method = "D", nodes = z$nodes,
    min_tips = 10, test = TRUE, nsim = 9, progress = FALSE)
  expect_identical(flat$clades$status, rep("undefined", 2))
  expect_identical(flat$heterogeneity$status, "insufficient_clades")
  expect_true(is.na(flat$heterogeneity$P_heterogeneity))
})

# Enumerate ancestral states directly: this does not use a pruning likelihood.
.hetero_er_pattern_prob <- function(core, tips, q) {
  internal <- seq.int(core$n_tip+1, core$n_total)
  combinations <- as.matrix(expand.grid(rep(list(0:1), length(internal))))
  probability <- 0
  for (row in seq_len(nrow(combinations))) {
    states <- c(tips, combinations[row, ])
    children <- core$preorder[-1]
    change <- -.5*expm1(-2*q*core$branch_length_by_node[children])
    transition <- ifelse(states[children] == states[core$parent[children]], 1-change, change)
    probability <- probability+.5*prod(transition)
  }
  probability
}

test_that("conditional ER fit and simulated D dispersion agree with exact enumeration", {
  tree <- ape::read.tree(text = "((a:0.2,b:0.4):0.3,(c:0.7,d:0.5):0.6);")
  core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  # A pair of monophyletic and non-monophyletic patterns gives an interior rate.
  data <- list(c(0, 0, 1, 1), c(0, 1, 0, 1))
  set.seed(62)
  fit <- heterogeneity_d_calibrate_cpp(list(core, core), data, 499L, 9999L, TRUE, TRUE)
  expect_true(is.finite(fit$q_common))
  expect_gt(fit$q_common, 0)
  patterns <- as.matrix(expand.grid(rep(list(0:1), 4)))
  patterns <- patterns[rowSums(patterns) == 2, ]
  loglik <- function(r) {
    q <- r/(1-r)
    count_mass <- sum(apply(patterns, 1, function(x) .hetero_er_pattern_prob(core, x, q)))
    sum(vapply(data, function(x) log(.hetero_er_pattern_prob(core, x, q)/count_mass), numeric(1)))
  }
  reference <- optimize(loglik, c(.000001, .999999), maximum = TRUE, tol = 1e-8)
  expect_equal(fit$q_common, reference$maximum/(1-reference$maximum), tolerance = 1e-5)
  probabilities <- apply(patterns, 1, function(x) .hetero_er_pattern_prob(core, x, fit$q_common))
  probabilities <- probabilities/sum(probabilities)
  D <- vapply(1:2, function(i) apply(patterns, 1, function(x) {
    (.hetero_d_contrast(core, x)-fit$D_mean_Brownian[i]) /
      (fit$D_mean_random[i]-fit$D_mean_Brownian[i])
  }), numeric(nrow(patterns)))
  exact_h <- abs(outer(D[, 1], D[, 2], "-"))/sqrt(2)
  weights <- outer(probabilities, probabilities)
  expected <- sum(exact_h*weights)
  variance <- sum((exact_h-expected)^2*weights)
  expect_lt(abs(mean(fit$null)-expected), 5*sqrt(variance/9999))
  # All draws contain both states: no constant-trait draws were dropped.
  expect_identical(fit$nsim_successful, 9999L)
})

test_that("D crowns retain harmonic variance across widely separated branches", {
  tree <- ape::read.tree(text = paste0(
    "(((a:1e-310,b:1e100):1e-310,(c:2e-310,d:1e100):1e-310):1e-310,",
    "e:1e-310);"))
  x <- c(a = 0, b = 0, c = 1, d = 1, e = 0)
  # The two cherries have states 0 and 1 with effective variances 2 and 3
  # in short branch units. Their parent has state 2/5, paired with tip e = 0.
  contrast <- 1 + 2 / 5
  set.seed(18L)
  local <- fast_hetero(tree, x, method = "D", nodes = 6L, min_tips = 3L,
    d_nsim = 32L, clade_test = TRUE, progress = FALSE)$clades
  set.seed(18L)
  full <- fast_d(tree, x, nsim = 32L, progress = FALSE)
  expect_equal(local$D_contrast, contrast, tolerance = 1e-13)
  expect_equal(full$Parameters$Observed, contrast, tolerance = 1e-13)
})

test_that("D's common reference is invariant to extreme common branch units", {
  tree <- ape::read.tree(text = paste0(
    "(((a:.2,b:.4):.3,(c:.7,d:.5):.6):.01,",
    "((e:.2,f:.4):.3,(g:.7,h:.5):.6):.01);"))
  x <- setNames(c(0, 0, 1, 1, 0, 1, 0, 1), tree$tip.label)
  run <- function(exponent) {
    scaled <- tree
    scaled$edge.length <- tree$edge.length * 2^exponent
    set.seed(62)
    fit <- fast_hetero(scaled, x, "D", test = TRUE, min_tips = 4L, max_tips = 4L,
      nsim = 31L, d_nsim = 499L, keep_null = TRUE, clade_test = TRUE, progress = FALSE)
    list(fit = fit, seed = .Random.seed)
  }
  a <- run(0)
  expect_equal(a$fit$heterogeneity$q_common_status, "finite")
  for (exponent in c(1023L, -1026L)) {
    b <- run(exponent)
    h <- b$fit$heterogeneity
    expect_equal(h$status, "ok")
    expect_equal(h$nsim_successful, 31L)
    expect_identical(b$seed, a$seed)
    expect_equal(b$fit$clades$estimate, a$fit$clades$estimate, tolerance = 1e-12)
    expect_equal(b$fit$null, a$fit$null, tolerance = 1e-12)
    expect_identical(h$P_heterogeneity, a$fit$heterogeneity$P_heterogeneity)
    expect_lt(abs(h$log_q_common - (a$fit$heterogeneity$log_q_common - exponent * log(2))), 1e-6)
    if (exponent > 0) {
      expect_identical(h$q_common_status, "finite")
      expect_equal(h$q_common * 2^exponent, a$fit$heterogeneity$q_common, tolerance = 1e-6)
    } else {
      expect_identical(h$q_common_status, "above_double_range")
      expect_true(is.na(h$q_common))
    }
  }
})

test_that("D count-conditioned simulation preserves tiny positive transitions", {
  tree <- ape::read.tree(text = "((a:0.2,b:0.4):0.3,(c:0.7,d:0.5):0.6);")
  ordinary <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  tiny <- compile_tree_cpp(tree$edge, tree$edge.length * 2^-80, 4L)
  cores <- list(ordinary, ordinary, tiny)
  data <- list(c(0, 0, 1, 1), c(0, 1, 0, 1), c(0, 0, 0, 1))
  set.seed(62)
  nsim <- 4096L
  fit <- heterogeneity_d_calibrate_cpp(cores, data, 499L, nsim, TRUE, TRUE)
  expect_true(is.finite(fit$q_common))
  expect_identical(fit$nsim_successful, nsim)

  states <- as.matrix(expand.grid(rep(list(0:1), 4L)))
  options <- lapply(seq_along(cores), function(i) {
    patterns <- states[rowSums(states) == sum(data[[i]]), , drop = FALSE]
    probability <- apply(patterns, 1L, function(x) .hetero_er_pattern_prob(cores[[i]], x, fit$q_common))
    D <- apply(patterns, 1L, function(x) {
      (.hetero_d_contrast(cores[[i]], x) - fit$D_mean_Brownian[i]) /
        (fit$D_mean_random[i] - fit$D_mean_Brownian[i])
    })
    data.frame(probability = probability / sum(probability), D = D)
  })
  index <- as.matrix(expand.grid(lapply(options, function(one) seq_len(nrow(one)))))
  moments <- t(apply(index, 1L, function(j) {
    weight <- prod(vapply(seq_along(options), function(i) options[[i]]$probability[j[i]], numeric(1L)))
    value <- stats::sd(vapply(seq_along(options), function(i) options[[i]]$D[j[i]], numeric(1L)))
    c(weight = weight, H = value)
  }))
  expected <- sum(moments[, "weight"] * moments[, "H"])
  uncertainty <- sqrt(sum(moments[, "weight"] * (moments[, "H"] - expected)^2) / nsim)
  expect_lt(abs(mean(fit$null) - expected), 6 * uncertainty)
})

test_that("D fits and samples without quantizing subnormal transition weights", {
  tree <- ape::read.tree(text = "((a:.2,b:.4):.3,(c:.7,d:.5):.6);")
  ordinary <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  lengths <- tree$edge.length * 2^-1072
  expect_true(all(lengths > 0 & lengths < .Machine$double.xmin))
  data <- list(c(0, 0, 1, 1), c(0, 1, 0, 1), c(0, 0, 1, 0))
  run <- function(branch) {
    local <- compile_tree_cpp(tree$edge, branch, 4L)
    set.seed(62)
    result <- heterogeneity_d_calibrate_cpp(list(ordinary, ordinary, local), data,
      499L, 191L, TRUE, TRUE)
    list(fit = result, seed = .Random.seed)
  }
  # Preserve the exact shape represented by the subnormal branch lengths.
  # At either scale, events with one transition dominate the tiny crown's
  # conditional mass, giving probabilities proportional to terminal lengths.
  reference <- run(lengths * 2^360)
  scaled <- run(lengths)
  expect_gt(reference$fit$q_common, .9)
  expect_lt(reference$fit$q_common, 1.2)
  expect_equal(scaled$fit$q_common, reference$fit$q_common, tolerance = 1e-5)
  expect_identical(scaled$fit$nsim_successful, 191L)
  expect_equal(scaled$fit$null, reference$fit$null, tolerance = 1e-12)
  expect_identical(scaled$fit$P_heterogeneity, reference$fit$P_heterogeneity)
  expect_identical(scaled$seed, reference$seed)
})

test_that("D rejects nested testing and polytomies, and preserves state-label symmetry", {
  z <- .hetero_fixture()
  x <- setNames(rep(c(0, 1), 32), z$tree$tip.label)
  expect_error(fast_hetero(z$tree, x, method = "D", nodes = c(65L, z$nodes[1]),
    min_tips = 10, test = TRUE, progress = FALSE), "non-overlapping")
  star <- ape::stree(8); star$edge.length <- rep(1, 8)
  bad <- fast_hetero(star, rep(c(0, 1), 4), method = "D", nodes = 9L,
    min_tips = 3, d_nsim = 9, progress = FALSE)
  expect_identical(bad$clades$status, "invalid_subtree")
  expect_match(bad$clades$message, "bifurcating")
  set.seed(173)
  a <- fast_hetero(z$tree, x, method = "D", nodes = z$nodes, min_tips = 10,
    test = TRUE, nsim = 39, d_nsim = 79, keep_null = TRUE, progress = FALSE)
  seed <- .Random.seed
  set.seed(173)
  b <- fast_hetero(z$tree, 1-x, method = "D", nodes = z$nodes, min_tips = 10,
    test = TRUE, nsim = 39, d_nsim = 79, keep_null = TRUE, progress = FALSE)
  expect_equal(a$clades$estimate, b$clades$estimate, tolerance = 1e-12)
  expect_equal(a$heterogeneity, b$heterogeneity, tolerance = 1e-12)
  expect_equal(a$null, b$null)
  expect_identical(.Random.seed, seed)
})

test_that("D retains local estimates for crowns above the conditional test limit", {
  set.seed(521)
  big <- ape::rtree(1001L)
  small <- ape::rtree(12L)
  big$tip.label <- paste0("big", seq_len(1001L))
  small$tip.label <- paste0("small", seq_len(12L))
  strip <- function(tree) sub(";$", "", ape::write.tree(tree))
  tree <- ape::read.tree(text = paste0("(", strip(big), ":1,", strip(small), ":1);"))
  nodes <- tree$edge[tree$edge[, 1L] == 1014L, 2L]
  x <- setNames(rep(0:1, length.out = 1013L), tree$tip.label)
  thin <- x
  thin[13:1001] <- NA
  run <- function(data, test = TRUE) fast_hetero(tree, data, "D", nodes = nodes,
    test = test, nsim = 13L, d_nsim = 49L, min_tips = 5L,
    keep_null = TRUE, clade_test = TRUE, progress = FALSE)

  set.seed(464)
  descriptive <- run(cbind(oversized = x), test = FALSE)
  regular <- run(cbind(regular = thin))
  seed <- .Random.seed
  expect_identical(regular$heterogeneity$nsim_successful, 13L)

  set.seed(464)
  both <- run(cbind(oversized = x, regular = thin))
  large <- both$heterogeneity[1L, ]
  expect_identical(large$status, "unsupported_crown_size")
  expect_match(large$message, "1000.*1001")
  expect_identical(large$n_clades, 2L)
  expect_identical(large$nsim_successful, 0L)
  expect_identical(large$q_common_status, "not_fitted")
  expect_true(is.na(large$P_heterogeneity))
  expect_identical(large$dispersion, descriptive$heterogeneity$dispersion)
  local <- both$clades[both$clades$trait == "oversized", ]
  expect_true(all(is.finite(local$estimate) & is.finite(local$P_signal)))
  expect_identical(local$estimate, descriptive$clades$estimate)
  expect_identical(local$P_signal, descriptive$clades$P_signal)
  expect_identical(names(both$null), c("oversized", "regular"))
  expect_null(both$null$oversized)
  expect_identical(both$null$regular, regular$null$regular)
  expect_identical(both$heterogeneity$P_heterogeneity[2L], regular$heterogeneity$P_heterogeneity)
  expect_identical(.Random.seed, seed)
})

test_that("D reports invalid batch columns without affecting valid traits", {
  tree <- ape::read.tree(text =
    "(((a:.2,b:.4):.3,(c:.7,d:.5):.6):1,((e:.2,f:.4):.3,(g:.7,h:.5):.6):1);")
  y <- setNames(c(0, 0, 1, 1, 0, 1, 0, 1), tree$tip.label)
  run <- function(data) fast_hetero(tree, data, "D", min_tips = 4L, max_tips = 4L,
    test = TRUE, nsim = 19L, d_nsim = 99L, keep_null = TRUE,
    overall = TRUE, overall_test = TRUE, progress = FALSE)
  three <- replace(y, 4L, 2)
  expect_error(run(three), "more than two states")

  set.seed(315)
  regular <- run(cbind(valid = y))
  seed <- .Random.seed
  set.seed(315)
  both <- run(cbind(three = three, infinite = replace(y, 2L, Inf),
    valid = y, nan = replace(y, 6L, NaN)))
  bad <- c(1L, 2L, 4L)
  expect_identical(both$heterogeneity$status[bad], rep("invalid_trait", 3L))
  expect_match(both$heterogeneity$message[1L], "more than two states")
  expect_match(both$heterogeneity$message[2L], "non-finite")
  expect_match(both$heterogeneity$message[4L], "non-finite")
  expect_true(all(is.na(both$heterogeneity$P_heterogeneity[bad])))
  expect_identical(both$overall$status[bad], rep("invalid_trait", 3L))
  expect_identical(both$overall$n_species[bad], c(8L, 8L, 7L))
  expect_true(all(is.na(both$overall$P[bad])))
  local <- both$clades[both$clades$trait != "valid", ]
  expect_true(all(local$status == "invalid_trait"))
  expect_true(all(is.na(local$estimate) & is.na(local$n_states)))
  expect_identical(sort(local$n_species[local$trait == "nan"]), c(3L, 4L))
  expect_identical(names(both$null), c("three", "infinite", "valid", "nan"))
  expect_true(all(vapply(both$null[bad], is.null, logical(1L))))
  expect_identical(both$null$valid, regular$null$valid)
  expect_identical(both$heterogeneity$P_heterogeneity[3L], regular$heterogeneity$P_heterogeneity)
  expect_identical(both$overall$P[3L], regular$overall$P)
  expect_identical(.Random.seed, seed)
})
test_that("large finite lambda values retain descriptive and simulated dispersion", {
  tree <- ape::stree(8L, "balanced")
  tree$edge.length <- ifelse(tree$edge[, 2L] <= 8L, 1, 1e-180)
  nodes <- tree$edge[tree$edge[, 1L] == 9L, 2L]
  x <- stats::setNames(c(0, 0.2, 4, 6, 2, 3, 4, 8), tree$tip.label)
  set.seed(5231)
  result <- fast_hetero(tree, x, method = "lambda", nodes = nodes, min_tips = 3L,
    test = TRUE, nsim = 7L, keep_null = TRUE, overall = TRUE, progress = FALSE)
  estimates <- result$clades$estimate
  h <- result$heterogeneity
  expect_true(all(is.finite(estimates) & estimates > 1e154))
  expect_equal(h$dispersion / 1e180, abs(diff(estimates / 1e180)) / sqrt(2),
               tolerance = 1e-14)
  effect <- result$clades$difference_overall / 1e180
  expect_equal(h$local_global_deviation / 1e180, sqrt(sum(effect^2) / 2),
               tolerance = 1e-14)
  expect_identical(h$nsim_successful, 7L)
  expect_true(all(is.finite(result$null$x)))
  expect_equal(h$P_heterogeneity, (1 + sum(result$null$x >= h$dispersion)) / 8)
})

test_that("heterogeneity summaries recover values whose squares underflow", {
  x <- c(1, 3) * 1e-180
  expect_equal(fastphylosig:::.heterogeneity_sd(x) / 1e-180, sqrt(2))
  expect_equal(fastphylosig:::.heterogeneity_rms(x) / 1e-180, sqrt(5))
})

test_that("a clade difference beyond double range still counts in the RMS", {
  big <- 9.5e307
  clades <- data.frame(trait = rep(c("A", "B"), 3), method = "D",
    status = c("ok", "ok", "ok", "ok", "invalid_trait", "ok"),
    estimate = c(big, 1, -big, 3, 1e308, 2))
  summary <- data.frame(trait = c("A", "B"), method = "D", dispersion = 0,
                        scale = "SD")
  overall <- data.frame(trait = c("A", "B"), estimate = c(-big, 2))

  result <- fastphylosig:::.heterogeneity_effects(clades, summary, overall)
  expect_identical(result$clades$difference_overall[[1L]], Inf)
  expect_equal(result$summary$local_global_deviation[[1L]] / big, sqrt(2),
               tolerance = 1e-15)
  expect_equal(result$summary$local_global_deviation[[2L]], sqrt(2 / 3),
               tolerance = 1e-15)

  result <- fastphylosig:::.heterogeneity_effects(clades[1:2, ], summary, overall)
  expect_identical(result$summary$local_global_deviation[[1L]], Inf)
})

test_that("rescaled heterogeneity summaries retain adjacent estimates in either order", {
  for (exponent in c(-600, 600)) {
    x <- c(1, 1 + .Machine$double.eps) * 2^exponent
    expected <- diff(x) / sqrt(2)
    expect_equal(fastphylosig:::.heterogeneity_sd(x) / expected, 1, tolerance = 1e-14)
    expect_equal(fastphylosig:::.heterogeneity_sd(rev(x)) / expected, 1, tolerance = 1e-14)
  }
})


test_that("D conditional count mass survives underflow from multiple rare transitions", {
  tree <- ape::stree(16L, "balanced")
  tree$edge.length <- seq(.3, .9, length.out = nrow(tree$edge))
  ordinary <- compile_tree_cpp(tree$edge, tree$edge.length, 16L)
  data <- list(rep(c(0, 1), 8L), rep(c(0, 0, 1, 1), 4L), c(rep(0, 11L), rep(1, 5L)))
  run <- function(scale) {
    local <- compile_tree_cpp(tree$edge, tree$edge.length * scale, 16L)
    set.seed(339L)
    fit <- heterogeneity_d_calibrate_cpp(list(ordinary, ordinary, local), data,
      39L, 19L, TRUE, TRUE)
    list(fit = fit, seed = .Random.seed)
  }
  # A balanced crown with five ones needs at least two rare transitions.
  # Individual probabilities stay normal in both fixtures; their joint
  # conditional mass can underflow only in the more extreme fixture.
  reference <- run(1e-80)
  extreme <- run(1e-180)
  expect_equal(extreme$fit$q_common, reference$fit$q_common, tolerance = 1e-5)
  expect_identical(extreme$fit$nsim_successful, 19L)
  expect_equal(extreme$fit$null, reference$fit$null, tolerance = 1e-12)
  expect_identical(extreme$fit$P_heterogeneity, reference$fit$P_heterogeneity)
  expect_identical(extreme$seed, reference$seed)
})
