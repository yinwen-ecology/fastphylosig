test_that("ER ACE and Delta preserve unordered state partitions", {
  set.seed(108)
  tree <- ape::rtree(26L)
  x <- setNames(sample(rep(1:3, length.out = 26L)), tree$tip.label)
  labels <- c(3L, 1L, 2L)
  renamed <- setNames(labels[x], names(x))
  ace <- function(z) suppressWarnings(fast_ace(z, tree, model = "ER", progress = FALSE))
  a <- ace(x)
  b <- ace(renamed)
  expect_identical(a$rates, b$rates)
  expect_identical(a$loglik, b$loglik)
  expect_identical(unname(a$lik.anc), unname(b$lik.anc[, as.character(labels)]))
  expect_identical(colnames(b$lik.anc), as.character(1:3))
  run <- function(z) {
    set.seed(5)
    ans <- suppressWarnings(fast_delta(tree, z, model = "ER", mcmc_sim = 400L,
      burn = 40L, thin = 4L, progress = FALSE))
    list(ans = ans, seed = .Random.seed)
  }
  d1 <- run(x)
  d2 <- run(renamed)
  expect_identical(d1$ans$delta, d2$ans$delta)
  expect_identical(d1$ans$MCSE_Delta, d2$ans$MCSE_Delta)
  expect_identical(d1$seed, d2$seed)

  # This pattern has its maximum at independent tip states under ER.
  weak_tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  weak_x <- c(a = 0, b = 1, c = 0, d = 1)
  weak <- fast_ace(weak_x, weak_tree, model = "ER", CI = FALSE, progress = FALSE)
  expect_identical(weak$diagnostics$rate_identification$status, "weak_at_independence")
  weak_delta <- suppressWarnings(fast_delta(weak_tree, weak_x, model = "ER",
    mcmc_sim = 400L, burn = 40L, thin = 4L, progress = FALSE))
  expect_true(weak_delta$rate_weakly_identified)
  row <- as.data.frame(d1$ans)
  for (field in c("ESS_Delta", "split_Rhat_Delta", .delta_rank_fields())) {
    expect_identical(row[[field]], d1$ans[[field]])
    expect_identical(summary(d1$ans)[[field]], d1$ans[[field]])
  }
})

test_that("ACE rescales extremely small and large common branch units", {
  set.seed(18)
  tree <- ape::rtree(32L)
  x <- setNames(as.character((ape::rTraitCont(tree) > 0) + 1L), tree$tip.label)
  common <- function(unit, model = "ER") {
    local <- tree
    local$edge.length <- tree$edge.length * unit
    suppressWarnings(fast_ace(x, local, model = model, progress = FALSE))
  }
  for (model in c("ER", "ARD")) {
    ref <- common(1, model)
    for (unit in c(1e-180, 1e155)) {
      fit <- common(unit, model)
      expect_true(all(is.finite(fit$rates)))
      expect_equal(fit$loglik, ref$loglik, tolerance = 1e-7)
      expect_equal(fit$lik.anc, ref$lik.anc, tolerance = 1e-4)
      expect_equal(fit$rates * unit, ref$rates, tolerance = 1e-4)
    }
  }
})

test_that("Delta keeps an eligible trait when another NA group has a polytomy", {
  tree <- ape::read.tree(text =
    "(((a:1,b:1,c:1):1,(d:1,e:1):1):1,(f:1,(g:1,h:1):1):1);")
  x <- setNames(c(1, 2, NA, 1, 2, 1, 2, 1), letters[1:8])
  data <- cbind(pruned = x, complete = replace(x, 3L, 1))
  node <- ape::getMRCA(tree, letters[1:5])
  run <- function(z) {
    set.seed(7)
    fit <- suppressWarnings(fast_hetero(tree, z, "Delta", nodes = node,
      min_tips = 3L, delta_control = list(model = "ER", mcmc_sim = 200L,
        burn = 10L, thin = 5L), progress = FALSE))
    list(rows = fit$clades, seed = .Random.seed)
  }
  alone <- run(data[, 1L, drop = FALSE])
  expect_true(is.finite(alone$rows$estimate))
  for (order in list(1:2, 2:1)) {
    both <- run(data[, order, drop = FALSE])
    good <- both$rows$trait == "pruned"
    expect_identical(both$rows$estimate[good], alone$rows$estimate)
    expect_identical(both$rows$status[!good], "invalid_subtree")
    expect_identical(both$seed, alone$seed)
  }
})

test_that("simmap branch annotations follow canonical and pruned edges", {
  skip_if_not_installed("phytools")
  tree <- ape::read.tree(text =
    "((z:1,a:2)left:3,(y:4,b:5)right:6)root;")
  tree$maps <- lapply(seq_len(nrow(tree$edge)), function(i) {
    setNames(tree$edge.length[[i]], if (i %% 2) "a" else "b")
  })
  tree$mapped.edge <- cbind(a = ifelse(seq_len(nrow(tree$edge)) %% 2, tree$edge.length, 0),
    b = ifelse(seq_len(nrow(tree$edge)) %% 2, 0, tree$edge.length))
  rownames(tree$mapped.edge) <- paste(tree$edge[, 1L], tree$edge[, 2L], sep = ",")
  tree$node.states <- cbind(rep(c("a", "b"), 3L), rep(c("a", "b"), 3L))
  class(tree) <- c("simmap", "phylo")
  order <- rev(seq_len(nrow(tree$edge)))
  tree$edge <- tree$edge[order, , drop = FALSE]
  tree$edge.length <- tree$edge.length[order]
  tree$maps <- tree$maps[order]
  tree$mapped.edge <- tree$mapped.edge[order, , drop = FALSE]
  tree$node.states <- tree$node.states[order, , drop = FALSE]
  attr(tree, "order") <- NULL

  ctx <- prepare_tree(tree)
  aligned <- ctx$tree
  rows <- attr(aligned, "fastphylosig_v2_contract", exact = TRUE)$canonical_edge_source_rows
  expect_identical(class(aligned), class(tree))
  expect_equal(vapply(aligned$maps, sum, numeric(1L)), aligned$edge.length)
  expect_equal(unname(rowSums(aligned$mapped.edge)), aligned$edge.length)
  expect_identical(rownames(aligned$mapped.edge), paste(aligned$edge[, 1L], aligned$edge[, 2L], sep = ","))
  expect_identical(aligned$node.states, tree$node.states[rows, , drop = FALSE])
  expect_identical(aligned$maps, tree$maps[rows])
  subset <- .prepared_tree_subset(ctx, 1:3, need_matrix = FALSE)$tree
  expect_s3_class(subset, "simmap")
  expect_equal(vapply(subset$maps, sum, numeric(1L)), subset$edge.length)
  expect_equal(unname(rowSums(subset$mapped.edge)), subset$edge.length)
  expect_identical(subset$node.label, c("root", "left"))

  # Recreate a cached subset with stale simmap metadata and reopen it.
  key <- .tree_mask_key(1:3, ctx$n_tip)
  entry <- get(key, envir = ctx$structural_cache, inherits = FALSE)
  entry$simmap_prune_version <- NULL
  entry$simmap_pruned <- TRUE
  entry$tree$maps <- tree$maps
  entry$tree$node.label <- ctx$tree$node.label
  assign(key, entry, envir = ctx$structural_cache)
  invisible(.cache_store_payload(ctx, key, list(C = diag(3L))))
  reopened <- unserialize(serialize(ctx, NULL))
  rebuilt <- .prepared_tree_subset(reopened, 1:3, need_matrix = TRUE)
  expect_identical(rebuilt$tree, subset)
  expect_identical(rebuilt$C, ape::vcv.phylo(subset))
  expect_equal(cache_info(reopened)$bytes_used, .payload_bytes(rebuilt))
})

test_that("a fresh R session prunes simmap histories and matches the returned tip order", {
  skip_if_not_installed("phytools")
  path <- tempfile(fileext = ".R")
  on.exit(unlink(path), add = TRUE)
  writeLines(c(
    paste0(".libPaths(", paste(capture.output(dput(.libPaths())), collapse = " "), ")"),
    'library(fastphylosig)',
    'stopifnot(!"phytools" %in% loadedNamespaces())',
    'phy <- ape::read.tree(text = "((z:1,a:2)left:3,(y:4,b:5)right:6)root;")',
    'phy$maps <- lapply(phy$edge.length, function(len) c(a = len / 4, b = 3 * len / 4))',
    'phy$mapped.edge <- do.call(rbind, phy$maps)',
    'class(phy) <- c("simmap", "phylo")',
    'trait <- c(z = 1, a = 2, y = 6)',
    'result <- match_tree_data(phy, trait, verbose = FALSE)',
    'tr <- result$tree',
    'stopifnot(inherits(tr, "simmap"), length(tr$edge.length) == 4L,',
    '  identical(tr$node.label, c("root", "left")),',
    '  identical(rownames(result$data), tr$tip.label),',
    '  identical(result$matched_species, tr$tip.label),',
    '  identical(as.numeric(result$data[[1L]]), unname(trait[tr$tip.label])),',
    '  identical(vapply(tr$maps, sum, numeric(1L)), tr$edge.length),',
    '  identical(unname(rowSums(tr$mapped.edge)), tr$edge.length))',
    'crown <- match_tree_data(phy, trait[c("z", "a")], verbose = FALSE)$tree',
    'stopifnot(identical(crown$node.label, "left"))',
    'plain <- phy; class(plain) <- "phylo"',
    'value <- function(tree) as.numeric(fast_k(tree, trait, progress = FALSE))',
    'stopifnot(isTRUE(all.equal(value(phy), value(plain), tolerance = 1e-13)))'
  ), path)
  output <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(path)), stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status", exact = TRUE)
  expect_true(is.null(status), info = paste(output, collapse = "\n"))
})

test_that("tree inspection handles sparse IDs and scale-invariant distances", {
  tree <- ape::read.tree(text = "((a:1,b:2):1,c:4);")
  for (scale in c(1, 1e-10, 1e160)) {
    scaled <- tree
    scaled$edge.length <- tree$edge.length * scale
    expect_false(check_tree(scaled)$tree_summary$ultrametric)
  }
  sparse <- tree
  sparse$edge[sparse$edge > 3L] <- sparse$edge[sparse$edge > 3L] + 1e9
  check <- check_tree(sparse)
  expect_true(check$tree_summary$topology_valid)
  expect_equal(check$tree_summary$root, 1e9 + 4)
  expect_equal(check$tree_summary$n_internal, 2L)
  bad <- sparse
  bad$edge[bad$edge > 3L] <- 1e12
  expect_true("invalid_edge" %in% check_tree(bad)$issues$code)
  bad$Nnode <- 1e12
  expect_true("invalid_nnode" %in% check_tree(bad)$issues$code)
  for (lengths in list(as.character(tree$edge.length), rep(TRUE, nrow(tree$edge)))) {
    bad <- tree
    bad$edge.length <- lengths
    expect_true("invalid_branch_lengths" %in% check_tree(bad)$issues$code)
    expect_error(fast_k(bad, c(a = 1, b = 2, c = 3), progress = FALSE), "numeric vector")
  }
})

test_that("unretained masks do not persist and numeric eviction releases aliases", {
  tree <- ape::read.tree(text = "(((a:1,b:1):1,c:2):1,(d:1,e:1):2);")
  key <- function(keep, n_tip) paste0(strrep("x", 10001L), paste(sort(keep), collapse = ","))
  local_mocked_bindings(.tree_mask_key = key, .package = "fastphylosig")
  ctx <- prepare_tree(tree, max_cached_subsets = 1L, cache_budget = 0)
  meta <- function(ctx) attr(ctx$structural_cache, "mask_key_index", exact = TRUE)
  original <- meta(ctx)
  attr(ctx$structural_cache, "mask_key_index") <- c(original, key(1:3, 5L))
  for (i in 1:5) {
    get_subset <- .prepared_tree_subset(ctx, keep = setdiff(1:5, i), need_matrix = FALSE)
    expect_equal(get_subset$n_tip, 4L)
    expect_identical(meta(ctx), original)
  }

  budget <- .payload_bytes(.prepare_numerical_payload(ape::drop.tip(tree, "a")))
  ctx <- prepare_tree(tree, max_cached_subsets = 1L, cache_budget = budget)
  for (i in 1:5) {
    group <- .prepared_tree_subset(ctx, keep = setdiff(1:5, i), need_matrix = TRUE)
    expect_length(ls(ctx$numerical_cache), 1L)
    expect_equal(sum(!is.na(meta(ctx))), 2L)
    expect_equal(group$C, ape::vcv.phylo(group$tree))
  }
  restored <- unserialize(serialize(ctx, NULL))
  expect_identical(meta(restored), meta(ctx))
})
