test_that("compiled tree records binary topology, traversal, and distances", {
  edge <- matrix(
    c(
      5L, 1L,
      5L, 6L,
      6L, 2L,
      6L, 7L,
      7L, 3L,
      7L, 4L
    ),
    ncol = 2L,
    byrow = TRUE
  )
  edge_length <- c(1, 2, 3, 4, 5, 6)
  compiled <- fastphylosig:::compile_tree_cpp(edge, edge_length, 4L)

  expect_s3_class(compiled, "fastphylosig_compiled_tree")
  expect_equal(compiled$n_tip, 4L)
  expect_equal(compiled$n_node, 3L)
  expect_equal(compiled$n_total, 7L)
  expect_equal(compiled$root, 5L)
  expect_equal(compiled$parent, c(5L, 6L, 7L, 7L, 0L, 5L, 6L))
  expect_equal(compiled$child_ptr, c(1L, 1L, 1L, 1L, 1L, 3L, 5L, 7L))
  expect_equal(compiled$children, c(1L, 6L, 2L, 7L, 3L, 4L))
  expect_equal(
    compiled$branch_length_by_node,
    c(1, 3, 5, 6, 0, 2, 4)
  )
  expect_equal(compiled$preorder, c(5L, 1L, 6L, 2L, 7L, 3L, 4L))
  expect_equal(compiled$postorder, c(1L, 2L, 3L, 4L, 7L, 6L, 5L))
  expect_equal(compiled$root_distance, c(1, 5, 11, 12, 0, 2, 6))
  expect_equal(compiled$tip_order, c(1L, 2L, 3L, 4L))
  expect_equal(compiled$tip_index, c(1L, 2L, 3L, 4L, 0L, 0L, 0L))
  expect_true(is.finite(compiled$topology_bytes))
  expect_gt(compiled$topology_bytes, 0)
})

test_that("compiled tree handles a rooted polytomy", {
  edge <- matrix(
    c(6L, 1L, 6L, 2L, 6L, 3L, 6L, 4L, 6L, 5L),
    ncol = 2L,
    byrow = TRUE
  )
  compiled <- fastphylosig:::compile_tree_cpp(
    edge, c(0.1, 0.2, 0.3, 0.4, 0.5), 5L
  )

  expect_equal(compiled$root, 6L)
  expect_equal(compiled$preorder, c(6L, 1L, 2L, 3L, 4L, 5L))
  expect_equal(compiled$postorder, c(1L, 2L, 3L, 4L, 5L, 6L))
  expect_equal(compiled$child_ptr, c(1L, 1L, 1L, 1L, 1L, 1L, 6L))
  expect_equal(compiled$children, 1:5)
  expect_equal(compiled$root_distance, c(0.1, 0.2, 0.3, 0.4, 0.5, 0))
})

test_that("prepared pruning preserves ape edge order and the compiled index", {
  trees <- lapply(c(
    "(((a:2,b:3):1,c:1):4,(d:3,e:5):2);",
    "((a:2,(b:3,c:1):1,d:4):1,(e:3,f:5,g:1):2,h:1);",
    "((((a:2):1,b:3):1,c:1):4,(d:3,e:5):2);",
    "(a:2,b:3,c:1);"
  ), function(newick) ape::read.tree(text = newick))
  set.seed(5906L)
  orderings <- lapply(trees, function(tree) sample.int(nrow(tree$edge)))
  seed <- .Random.seed
  for (i in seq_along(trees)) {
    tree <- trees[[i]]
    perm <- orderings[[i]]
    tree$edge <- tree$edge[perm, , drop = FALSE]
    tree$edge.length <- tree$edge.length[perm]
    attr(tree, "order") <- NULL
    ctx <- prepare_tree(tree)
    entries <- list(.prepared_tree_subset(ctx, need_matrix = FALSE),
      .prepared_tree_subset(ctx, seq_len(length(tree$tip.label) - 1L), need_matrix = FALSE))
    for (entry in entries) {
      expected <- ape::reorder.phylo(entry$tree, "pruningwise")
      expect_identical(entry$d_tree$edge, expected$edge)
      expect_identical(entry$d_tree$edge.length, expected$edge.length)
      expect_identical(entry$d_tree$tip.label, expected$tip.label)
      expect_null(attr(entry$d_tree, "fastphylosig_v2_contract", exact = TRUE))
      expect_identical(entry$compiled_tree,
        compile_tree_cpp(expected$edge, expected$edge.length, ape::Ntip(expected)))
    }
    expect_null(attr(entries[[2L]]$tree, "fastphylosig_v2_contract", exact = TRUE))
    expect_true(is.list(attr(ctx$tree, "fastphylosig_v2_contract", exact = TRUE)))
  }
  expect_identical(.Random.seed, seed)
})

test_that("compiled tree validation rejects malformed rooted topologies", {
  cycle <- matrix(
    c(5L, 1L, 5L, 2L, 3L, 4L, 4L, 3L),
    ncol = 2L,
    byrow = TRUE
  )
  cycle_diag <- fastphylosig:::tree_core_validate_cpp(
    cycle, rep(1, nrow(cycle)), 2L
  )
  expect_false(cycle_diag$valid)
  expect_match(cycle_diag$message, "disconnected|cycle")
  expect_error(
    fastphylosig:::compile_tree_cpp(cycle, rep(1, nrow(cycle)), 2L),
    "disconnected|cycle"
  )

  duplicate_parent <- matrix(
    c(3L, 1L, 4L, 1L, 3L, 2L),
    ncol = 2L,
    byrow = TRUE
  )
  expect_error(
    fastphylosig:::compile_tree_cpp(
      duplicate_parent, rep(1, nrow(duplicate_parent)), 2L
    ),
    "at most one parent|duplicate child"
  )

  non_contiguous <- matrix(
    c(5L, 1L, 5L, 2L, 5L, 4L, 4L, 5L),
    ncol = 2L,
    byrow = TRUE
  )
  non_contiguous_diag <- fastphylosig:::tree_core_validate_cpp(
    non_contiguous, rep(1, nrow(non_contiguous)), 2L
  )
  expect_false(non_contiguous_diag$valid)
  expect_match(non_contiguous_diag$message, "contiguous")
  expect_error(
    fastphylosig:::compile_tree_cpp(
      non_contiguous, rep(1, nrow(non_contiguous)), 2L
    ),
    "contiguous"
  )
})

test_that("compiled tree validation rejects factor codes and branch matrices", {
  tree <- ape::stree(4, type = "balanced")
  branch <- rep(1, nrow(tree$edge))
  validate <- fastphylosig:::tree_core_validate_cpp
  factor_edge <- structure(tree$edge, class = "factor", levels = as.character(1:7))
  expect_false(validate(factor_edge, branch, 4L)$valid)
  expect_false(validate(tree$edge, factor(branch), 4L)$valid)
  expect_false(validate(tree$edge, matrix(branch, ncol = 1L), 4L)$valid)
  expect_false(validate(tree$edge, branch, factor(4L))$valid)
  expect_true(validate(tree$edge, branch, 4L)$valid)
})

test_that("native tree consumers reject oversized dimensions before indexing", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  x <- matrix(1:4, ncol = 1L)
  too_many <- "too many nodes for an integer representation"
  oversized <- core
  oversized$n_total <- .Machine$integer.max
  expect_error(fast_k_tree_batch_cpp(oversized, x), too_many)
  expect_error(fast_k_tree_permutation_cpp(oversized, x, nsim = 3L), too_many)
  expect_error(fast_lambda_tree_fixed_cpp(oversized, x, lambda = 1), too_many)
  oversized$n_tip <- .Machine$integer.max
  expect_error(fast_k_tree_permutation_cpp(oversized, x, nsim = 3L), too_many)

  edge <- tree$edge
  edge[1L, 1L] <- .Machine$integer.max
  binary <- c(0, 1, 0, 1)
  set.seed(7345)
  seed <- .Random.seed
  expect_error(phylo_d_sums_cpp(matrix(binary, ncol = 1L), edge, tree$edge.length, 4L), too_many)
  expect_error(phylo_d_stream_cpp(binary, edge, tree$edge.length, 4L, 2L, 0.5), too_many)
  expect_error(brownian_tree_threshold_cpp(edge, tree$edge.length, 4L, 2L, 0.5), too_many)
  expect_identical(.Random.seed, seed)
})

test_that("invalid native tree indices are checked before converting to offsets", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
  core <- compile_tree_cpp(tree$edge, tree$edge.length, 4L)
  x <- matrix(1:4, ncol = 1L)
  stale <- core
  stale$child_ptr[2L] <- NA_integer_
  expect_error(fast_k_tree_batch_cpp(stale, x), "child_ptr is not monotone")
  expect_error(fast_k_tree_permutation_cpp(stale, x, nsim = 3L), "child_ptr is not monotone")
  expect_error(fast_lambda_tree_fixed_cpp(stale, x, lambda = 1), "child_ptr is not monotone")

  stale <- core
  stale$root <- NA_integer_
  expect_error(heterogeneity_d_calibrate_cpp(list(stale), list(c(0, 1, 0, 1)),
    2L, 2L, FALSE, FALSE), "invalid binary crown core")
})

test_that("K permutation rejects corrupted cached traversal before drawing", {
  tree <- ape::read.tree(text = "(((a:1,b:2):1,c:2):1,(d:2,e:3):1);")
  x <- c(a = .4, b = 3, c = 1, d = -2, e = 4)
  ctx <- prepare_tree(tree)
  key <- ctx$cache_meta$full_key
  original <- ctx$structural_cache[[key]]
  run <- function() fast_k(ctx, x, test = TRUE, nsim = 7L, return_sim = TRUE, progress = FALSE)
  for (field in c("preorder", "postorder")) {
    damaged <- original
    damaged$compiled_tree[[field]][3L] <- damaged$compiled_tree[[field]][2L]
    ctx$structural_cache[[key]] <- damaged
    set.seed(30L)
    seed <- .Random.seed
    expect_error(run(), "traversal arrays contain repeated nodes")
    expect_identical(.Random.seed, seed)
  }

  damaged <- original
  damaged$compiled_tree$children[2L] <- damaged$compiled_tree$children[1L]
  ctx$structural_cache[[key]] <- damaged
  expect_error(run(), "children and parents do not describe a rooted tree")
  expect_identical(.Random.seed, seed)
  ctx$structural_cache[[key]] <- original
  expect_true(is.finite(run()$K))
})

