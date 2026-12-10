test_that("resolve_tree normalizes representation and records provenance", {
  skip_if_not(exists("resolve_tree", asNamespace("fastphylosig")))
  tree <- ape::rtree(8)
  # A harmless edge-order permutation is representation-only.  Keep the
  # matching edge lengths with their rows so no path length changes.
  ord <- rev(seq_len(nrow(tree$edge)))
  scrambled <- tree
  scrambled$edge <- tree$edge[ord, , drop = FALSE]
  scrambled$edge.length <- tree$edge.length[ord]

  resolved <- fastphylosig::resolve_tree(scrambled, signal = "k")
  expect_s3_class(resolved, "phylo")
  expect_s3_class(resolved, "fastphylosig_resolved_tree")
  meta <- attr(resolved, "fastphylosig_resolution")
  expect_named(meta, c("signal", "original_status", "changes",
                       "final_status", "ready"))
  expect_identical(meta$signal, "K")
  expect_true(isTRUE(meta$ready))
  expect_identical(meta$final_status, "READY")
  expect_identical(resolved$tip.label, tree$tip.label)
  expect_equal(length(resolved$edge.length), length(tree$edge.length))
  expect_equal(sum(resolved$edge.length), sum(tree$edge.length))
  expect_equal(sort(resolved$edge.length), sort(tree$edge.length))
  expect_equal(ape::cophenetic.phylo(resolved), ape::cophenetic.phylo(tree))

  again <- fastphylosig::resolve_tree(resolved, signal = "K")
  expect_identical(again$tip.label, resolved$tip.label)
  expect_equal(ape::cophenetic.phylo(again), ape::cophenetic.phylo(resolved))
  expect_length(attr(again, "fastphylosig_resolution")$changes, 0L)
})

test_that("resolve_tree repairs equivalent internal node numbering", {
  skip_if_not(exists("resolve_tree", asNamespace("fastphylosig")))
  tree <- ape::rtree(7)
  n_tip <- ape::Ntip(tree)
  internal <- seq.int(n_tip + 1L, n_tip + tree$Nnode)
  # Reverse only internal IDs.  Parent-child relationships and the edge
  # lengths attached to each row remain unchanged, but the root is no longer
  # the canonical n_tip + 1 node required by D/Delta.
  renumber <- setNames(rev(internal), internal)
  equivalent <- tree
  equivalent$edge <- tree$edge
  internal_rows <- equivalent$edge > n_tip
  equivalent$edge[internal_rows] <- unname(
    renumber[as.character(equivalent$edge[internal_rows])]
  )

  before_dist <- ape::cophenetic.phylo(equivalent)
  before_lengths <- equivalent$edge.length
  resolved <- fastphylosig::resolve_tree(equivalent, signal = "D")
  meta <- attr(resolved, "fastphylosig_resolution")
  expect_true(isTRUE(meta$ready))
  expect_identical(meta$final_status, "READY")
  expect_identical(resolved$tip.label, equivalent$tip.label)
  expect_equal(ape::cophenetic.phylo(resolved), before_dist)
  expect_equal(sum(resolved$edge.length), sum(before_lengths))
  expect_equal(sort(resolved$edge.length), sort(before_lengths))
  expect_true(any(grepl("representation|node|reorder", meta$changes,
                         ignore.case = TRUE)))
})

test_that("canonical root normalization makes Delta ready without topology edits", {
  skip_if_not(exists("resolve_tree", asNamespace("fastphylosig")))
  tree <- ape::rtree(8)
  n_tip <- ape::Ntip(tree)
  internal <- seq.int(n_tip + 1L, n_tip + tree$Nnode)
  renumber <- setNames(rev(internal), internal)
  noncanonical <- tree
  noncanonical$edge[noncanonical$edge > n_tip] <- unname(
    renumber[as.character(noncanonical$edge[noncanonical$edge > n_tip])]
  )
  dist_before <- ape::cophenetic.phylo(noncanonical)

  resolved <- fastphylosig::resolve_tree(noncanonical, signal = "Delta")
  expect_true(isTRUE(attr(resolved, "fastphylosig_resolution")$ready))
  expect_equal(ape::cophenetic.phylo(resolved), dist_before)
  expect_identical(resolved$tip.label, noncanonical$tip.label)
})

test_that("resolve_tree rejects unsafe automatic repairs", {
  skip_if_not(exists("resolve_tree", asNamespace("fastphylosig")))
  tree <- ape::rtree(6)
  tree$edge.length[[1L]] <- 0
  expect_error(
    fastphylosig::resolve_tree(tree, signal = "K"),
    "USER_ACTION_REQUIRED|cannot produce a ready tree"
  )

  polytomy <- ape::stree(6, type = "star")
  polytomy$edge.length <- rep(1, nrow(polytomy$edge))
  expect_error(
    fastphylosig::resolve_tree(polytomy, signal = "Delta"),
    "polytom|USER_ACTION_REQUIRED|cannot produce a ready tree"
  )
})

test_that("resolve_tree validates signal and explicit outgroup", {
  skip_if_not(exists("resolve_tree", asNamespace("fastphylosig")))
  tree <- ape::rtree(5)
  expect_error(fastphylosig::resolve_tree(tree, signal = c("K", "D")),
               "exactly one")
  expect_error(fastphylosig::resolve_tree(tree, signal = "K",
                                           outgroup = "missing-tip"),
               "not present")
  expect_error(fastphylosig::resolve_tree(tree, signal = "K",
                                           outgroup = rep(tree$tip.label[[1L]], 2L)),
               "unique|outgroup")
})

test_that("a polytomy below a degree-two root does not request an outgroup", {
  tree <- ape::read.tree(text = "((a:1,b:1,c:1):1,(d:1,e:1):1);")
  expect_true(check_tree(tree, "Delta")$tree_summary$conventional_rooted)
  diagnosis <- function(outgroup = NULL) {
    tryCatch(resolve_tree(tree, "Delta", outgroup), error = conditionMessage)
  }
  problem <- diagnosis()
  expect_match(problem, "delta_requires_binary_tree", fixed = TRUE)
  expect_false(grepl("an explicit outgroup is required", problem, fixed = TRUE))
  expect_identical(diagnosis(c("a", "e")), problem)

  unrooted <- ape::read.tree(text = "(a:1,b:1,(c:1,d:1):1);")
  expect_error(resolve_tree(unrooted, "Delta"), "an explicit outgroup is required")
})

test_that("an explicit root stem marks a root polytomy as rooted", {
  tree <- ape::read.tree(text = "(a:1,b:2,(c:1,d:1):1):0.5;")
  expect_true(ape::is.rooted(tree))
  checked <- check_tree(tree, "Delta")
  expect_true(checked$tree_summary$conventional_rooted)
  expect_false(checked$ready)
  expect_true("delta_requires_binary_tree" %in% checked$issues$code)
  expect_false("delta_requires_conventional_root" %in% checked$issues$code)
  expect_error(resolve_tree(tree, "Delta"), "delta_requires_binary_tree")

  # Emulate a saved context with the old degree-only inspection.
  without_stem <- tree
  without_stem$root.edge <- NULL
  ctx <- prepare_tree(without_stem)
  expect_false(check_tree(ctx, "Delta")$tree_summary$conventional_rooted)
  ctx$tree$root.edge <- tree$root.edge
  cached <- check_tree(unserialize(serialize(ctx, NULL)), "Delta")
  expect_true(cached$tree_summary$prepared)
  expect_true(cached$tree_summary$conventional_rooted)
  expect_identical(cached$issues, checked$issues)
})

test_that("explicit outgroup rooting ignores stale ape order metadata", {
  source <- ape::read.tree(text = "(a:1,(b:2,c:3):4,(d:1):2);")
  canonical <- prepare_tree(source)$tree
  stale <- canonical
  attr(stale, "order") <- "cladewise"
  reference <- resolve_tree(canonical, "Delta", outgroup = "d")
  actual <- resolve_tree(stale, "Delta", outgroup = "d")
  expect_identical(actual, reference)
  expect_equal(ape::cophenetic.phylo(actual), ape::cophenetic.phylo(source))
  expect_true(check_tree(actual, "Delta")$ready)
})

test_that("already canonical resolved trees are safe to prune with ape", {
  tree <- ape::read.tree(text = paste0(
    "(((t2:2,((t9:3,t3:4):5,(t5:6,t4:7):8):9):10,t1:11):12,",
    "(t8:13,(t7:14,t6:15):16):17);"
  ))
  tips <- c("t4", "t3", "t1", "t8", "t7", "t9")
  canonical <- prepare_tree(tree)$tree
  expected <- ape::cophenetic.phylo(ape::keep.tip(tree, tips))[tips, tips]

  for (marker in c("cladewise", "postorder", "pruningwise")) {
    stale <- canonical
    attr(stale, "order") <- marker
    resolved <- resolve_tree(stale, "K")
    expect_null(attr(resolved, "order"))
    expect_identical(resolved$edge, canonical$edge)
    expect_identical(resolved$edge.length, canonical$edge.length)
    actual <- ape::cophenetic.phylo(ape::keep.tip(resolved, tips))[tips, tips]
    expect_identical(actual, expected)
  }
})

test_that("rooting validation compares the exact edges and lengths", {
  tree <- ape::read.tree(text = "(a:1e-12,(b:2e6,c:3e6):4e6,(d:1e6):2e6);")
  same_tree <- function(x, y) !is.null(fastphylosig:::.resolve_tree_edge_mapping(x, y))
  rooted <- ape::root(tree, outgroup = "d", resolve.root = FALSE)
  expect_true(same_tree(tree, rooted))
  changed <- rooted
  changed$edge.length[changed$edge[, 2L] == 1L] <- 2e-12
  expect_false(same_tree(tree, changed))
  changed <- rooted
  changed$root.edge <- 1e-12
  expect_false(same_tree(tree, changed))
  changed <- rooted
  changed$tip.label[c(1L, 2L)] <- changed$tip.label[c(2L, 1L)]
  expect_false(same_tree(tree, changed))
})

test_that("rerooting keeps simmap states on the same undirected edge", {
  tree <- ape::read.tree(text = "(a:1,(b:2,c:3):4,(d:1):2);")
  tree$edge.length <- as.double(seq_len(nrow(tree$edge)))
  tree$maps <- lapply(tree$edge.length, function(len) c(A = len / 8, B = len / 4, A = 5 * len / 8))
  tree$mapped.edge <- cbind(A = tree$edge.length * 0.75, B = tree$edge.length * 0.25)
  rownames(tree$mapped.edge) <- paste(tree$edge[, 1L], tree$edge[, 2L], sep = ",")
  tree$node.states <- cbind(parent = paste0("p", tree$edge[, 1L]),
                            child = paste0("c", tree$edge[, 2L]))
  class(tree) <- c("simmap", "phylo")
  outgroup_parent <- tree$edge[tree$edge[, 2L] == match("d", tree$tip.label), 1L]
  flipped <- which(tree$edge[, 2L] == outgroup_parent)
  fit <- resolve_tree(tree, "Delta", outgroup = "d")
  expect_s3_class(fit, "simmap")
  rows <- match(fit$edge.length, tree$edge.length)
  expect_setequal(rows, seq_len(nrow(tree$edge)))
  expected <- tree$maps
  expected[[flipped]] <- rev(expected[[flipped]])
  expect_identical(fit$maps, expected[rows])
  expect_identical(unname(fit$mapped.edge), unname(tree$mapped.edge[rows, , drop = FALSE]))
  expect_identical(rownames(fit$mapped.edge), paste(fit$edge[, 1L], fit$edge[, 2L], sep = ","))
  expected_states <- tree$node.states
  expected_states[flipped, ] <- expected_states[flipped, 2:1]
  expect_identical(fit$node.states, expected_states[rows, , drop = FALSE])
})
