.review_capture_messages <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(
    eval(substitute(expr), parent.frame()),
    message = function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    }
  )
  list(value = value, messages = messages)
}

test_that("unpruned matching reports only removals that actually happened", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  x <- c(a = 0, b = 1, c = 0)
  captured <- .review_capture_messages(match_tree_data(tree, x, prune = FALSE))
  fit <- captured$value
  expect_setequal(fit$tree$tip.label, tree$tip.label)
  expect_equal(rownames(fit$data), names(x))
  expect_identical(fit$tree_tips_removed, character())
  expect_equal(fit$report$removed_tree_tips, 0L)
  expect_length(captured$messages, 0L)

  extra <- .review_capture_messages(match_tree_data(
    tree, c(x, outside = 1), prune = FALSE
  ))
  expect_identical(extra$value$tree_tips_removed, character())
  expect_identical(extra$value$data_rows_removed, "outside")
  expect_equal(extra$value$report$removed_tree_tips, 0L)
  expect_equal(extra$value$report$removed_data_rows, 1L)
  expect_length(extra$messages, 1L)
  expect_match(extra$messages, "removed 0 tree tips and 1 data rows", fixed = TRUE)
})

test_that("pruned matching still reports the removed tree tips", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  captured <- .review_capture_messages(match_tree_data(
    tree, c(a = 0, b = 1, c = 0, outside = 1), prune = TRUE
  ))
  fit <- captured$value
  expect_setequal(fit$tree$tip.label, c("a", "b", "c"))
  expect_identical(fit$tree_tips_removed, "d")
  expect_identical(fit$data_rows_removed, "outside")
  expect_equal(fit$report$removed_tree_tips, 1L)
  expect_equal(fit$report$removed_data_rows, 1L)
  expect_length(captured$messages, 1L)
})

test_that("matching uses current annotations even with retained trees in the cache", {
  tree <- ape::read.tree(text = "((a:1,b:2)left:4,(c:8,d:16)right:32)root;")
  x <- c(a = 0, b = 1, c = 0, d = 1)
  ctx <- prepare_tree(tree)
  invisible(fast_k(ctx, x[1:3], progress = FALSE))
  edited <- ctx
  edited$tree$node.label[edited$tree$node.label == "left"] <- "updated-left"
  edited$tree$root.edge <- 0.5
  for (trait in list(x, x[1:3])) {
    old <- match_tree_data(ctx, trait, verbose = FALSE)$tree
    current <- match_tree_data(edited, trait, verbose = FALSE)$tree
    direct <- match_tree_data(edited$tree, trait, verbose = FALSE)$tree
    expect_identical(current$node.label, direct$node.label)
    expect_identical(current$root.edge, direct$root.edge)
    expect_true("updated-left" %in% current$node.label)
    expect_true("left" %in% old$node.label)
    expect_identical(current$edge, old$edge)
    expect_identical(current$edge.length, old$edge.length)
  }
})

test_that("simmap matching reuses cached pruning only for the original annotations", {
  skip_if_not_installed("phytools")
  tree <- ape::read.tree(text = "((a:1,b:2)left:4,(c:8,d:16)right:32)root;")
  tree$maps <- lapply(tree$edge.length, function(x) c(A = x))
  tree$mapped.edge <- matrix(tree$edge.length, ncol = 1L, dimnames = list(NULL, "A"))
  class(tree) <- c("simmap", "phylo")
  ctx <- prepare_tree(tree)
  x <- c(a = 0, b = 1, c = 0)

  prune <- fastphylosig:::.prune_simmap
  calls <- 0L
  testthat::local_mocked_bindings(.prune_simmap = function(...) {
    calls <<- calls + 1L
    prune(...)
  }, .package = "fastphylosig")
  match <- function(tree) match_tree_data(tree, x, verbose = FALSE)$tree
  original <- match(ctx)
  expect_identical(match(ctx), original)
  expect_identical(calls, 1L)

  changed <- ctx
  changed$tree$node.label[changed$tree$node.label == "left"] <- "new-left"
  changed$tree$maps <- lapply(changed$tree$maps, function(z) stats::setNames(z, "B"))
  colnames(changed$tree$mapped.edge) <- "B"
  current <- match(changed)
  expect_identical(colnames(current$mapped.edge), "B")
  expect_true("new-left" %in% current$node.label)
  expect_identical(match(ctx), original)
  expect_identical(calls, 2L)

  # Older serialized entries have no evidence about the annotations.
  ctx$cache_meta$full_key <- NULL
  key <- fastphylosig:::.tree_mask_key(1:3, ctx$n_tip)
  entry <- ctx$structural_cache[[key]]
  entry$simmap_annotations_from_original <- NULL
  entry$tree$node.label[] <- "old cached label"
  ctx$structural_cache[[key]] <- entry
  expect_identical(match(unserialize(serialize(ctx, NULL))), original)
  expect_identical(calls, 3L)
})

test_that("pruning caches distinguish ordinary trees from simmap trees", {
  skip_if_not_installed("phytools")
  tree <- ape::read.tree(
    text = "(((a:1,d:2)AD:3,b:4)ADB:5,((c:6,f:7)CF:8,e:9)CFE:10)Root;"
  )
  order <- c(6L, 4L, 1L, 5L, 2L, 3L)
  tree$tip.label <- tree$tip.label[order]
  terminal <- tree$edge[, 2L] <= length(order)
  tree$edge[terminal, 2L] <- match(tree$edge[terminal, 2L], order)
  tree$maps <- lapply(tree$edge.length, function(len) c(A = len))
  tree$mapped.edge <- cbind(A = tree$edge.length)
  class(tree) <- c("simmap", "phylo")
  tips <- c("a", "d", "c", "e")
  keep <- match(tips, tree$tip.label)
  x <- stats::setNames(c(2.4, 1, 4, 7), tips)
  subset <- function(ctx) fastphylosig:::.prepared_tree_subset(ctx, keep)
  fit_k <- function(tree) {
    set.seed(621L)
    fit <- fast_k(tree, x, test = TRUE, nsim = 13L, return_sim = TRUE,
                  progress = FALSE)
    list(K = fit$K, simulations = fit$sim.K, P = fit$P, seed = .Random.seed)
  }

  for (capacity in c(1L, 4L)) {
    ctx <- prepare_tree(tree, max_cached_subsets = capacity)
    annotated <- subset(ctx)
    expect_s3_class(annotated$tree, "simmap")
    key <- annotated$subtree_key
    if (capacity == 1L) {
      # Simulate a saved covariance entry from before the pruning marker.
      old <- ctx$numerical_cache[[key]]
      old$.prune_cache_version <- NULL
      ctx$numerical_cache[[key]] <- old
      ctx <- unserialize(serialize(ctx, NULL))
      expect_false(exists(key, ctx$structural_cache, inherits = FALSE))
      expect_true(exists(key, ctx$numerical_cache, inherits = FALSE))
    }
    plain <- ctx
    class(plain$tree) <- "phylo"
    plain$tree$maps <- plain$tree$mapped.edge <- NULL
    expected <- subset(prepare_tree(plain$tree))
    actual <- subset(plain)
    expect_false(inherits(actual$tree, "simmap"))
    expect_identical(actual$tree$tip.label, expected$tree$tip.label)
    expect_identical(actual$C, expected$C)
    expect_identical(fit_k(plain), fit_k(plain$tree))

    restored <- subset(ctx)
    expect_s3_class(restored$tree, "simmap")
    expect_identical(restored$C, annotated$C)
  }
})

test_that("D emits just one matching notice for partial matches", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  captured <- .review_capture_messages(fast_d(
    tree, c(a = 0, b = 1, c = 0, outside = 1),
    test = FALSE, nsim = 2L, verbose = TRUE, progress = TRUE
  ))
  notices <- captured$messages[grepl("^Matched [0-9]+ species;", captured$messages)]
  expect_length(notices, 1L)
  expect_match(notices[[1L]], "removed 1 tree tips and 1 data rows", fixed = TRUE)
  expect_equal(attr(captured$value, "match_report")$removed_tree_tips, 1L)
  quiet <- .review_capture_messages(fast_d(
    tree, c(a = 0, b = 1, c = 0, outside = 1),
    test = FALSE, nsim = 2L, verbose = TRUE, progress = FALSE
  ))
  expect_length(quiet$messages, 0L)
})
