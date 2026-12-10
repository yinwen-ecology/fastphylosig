# Conservative phylogenetic-tree resolution ---------------------------------

#' Resolve a phylogenetic tree for a signal calculation
#'
#' `resolve_tree()` performs only representation-preserving repairs that can
#' be made without changing the biological tree: edge ordering and internal
#' node numbering are canonicalised by Contract V2. Tip IDs and labels remain
#' unchanged; the root is `n_tip + 1`, and remaining ordering is derived from
#' exact UTF-8 tip-label bytes rather than locale collation, source internal
#' node IDs, or source edge-row order. An unrooted tree is rooted only when
#' the selected signal requires a root and the caller supplies an explicit
#' outgroup.  It deliberately does not infer an outgroup, midpoint-root,
#' resolve polytomies, collapse unary nodes, alter branch lengths, add a small
#' value to zero branches, or drop tips.
#'
#' @param tree An object of class `"phylo"`.
#' @param signal One signal name: `"K"`, `"lambda"`, `"D"`, or `"Delta"`.
#'   Matching is case-insensitive; exactly one signal must be supplied.
#' @param outgroup Optional character vector of one or more existing tip
#'   labels.  It is used only when `check_tree()` reports that this signal
#'   requires rooting.
#' @return A `phylo` object.  The returned object has class
#'   `"fastphylosig_resolved_tree"` in addition to `"phylo"` and carries a
#'   `fastphylosig_resolution` attribute containing `signal`,
#'   `original_status`, `changes`, `final_status`, and `ready`.
#' @export
resolve_tree <- function(tree, signal, outgroup = NULL) {
  if (!inherits(tree, "phylo")) {
    stop("tree should be an object of class \"phylo\".", call. = FALSE)
  }
  signal <- .resolve_tree_signal(signal)

  # Validate the outgroup even when the current tree happens to be rooted.  A
  # misspelled explicit outgroup should never be silently ignored.
  if (!is.null(outgroup)) {
    outgroup <- .resolve_tree_outgroup(outgroup, tree$tip.label)
  }

  original <- check_tree(tree, signal = signal)
  original_ready <- .resolve_tree_ready(original, signal)
  original_status <- if (isTRUE(original_ready)) "READY" else "NOT READY"
  changes <- character()
  current <- tree

  # Reordering and internal-node relabelling are representation operations;
  # neither changes tip labels, topology, or branch-length values.
  normalized <- .safe_canonicalize_core(current)
  if (!.resolve_tree_representation_equal(current, normalized)) {
    current <- normalized
    changes <- c(changes, "representation normalized (edge order/node numbering)")
    checked <- check_tree(current, signal = signal)
  } else {
    # Even unchanged canonical rows may carry a stale ape traversal marker.
    attr(current, "order") <- NULL
    checked <- original
  }

  # Root only in response to a method-specific blocking root issue and only
  # with an explicit, validated outgroup.  resolve.root = FALSE is important:
  # it avoids silently resolving an existing root polytomy.
  if ("delta_requires_conventional_root" %in% checked$issues$code) {
    if (is.null(outgroup)) {
      .resolve_tree_fail(checked, signal,
                         "an explicit outgroup is required to root this tree")
    }
    # The V2 normalization clears ape's order marker even when the edge
    # matrix was already canonical. A stale marker can mislead ape::root().
    current <- normalized
    mapped <- inherits(current, "simmap")
    root_input <- current
    if (mapped) class(root_input) <- "phylo"
    rooted <- tryCatch(
      ape::root(root_input, outgroup = outgroup, resolve.root = FALSE),
      error = function(e) e
    )
    if (inherits(rooted, "error")) {
      stop(
        paste0(
          "resolve_tree() could not root the tree with the supplied outgroup: ",
          conditionMessage(rooted),
          ". USER_ACTION_REQUIRED."
        ),
        call. = FALSE
      )
    }
    if (!inherits(rooted, "phylo")) {
      stop("resolve_tree() rooting did not return a phylo object.",
           call. = FALSE)
    }
    candidate <- .safe_canonicalize_core(rooted)
    checked <- check_tree(candidate, signal = signal)
    if (.resolve_tree_ready(checked, signal)) {
      mapping <- .resolve_tree_edge_mapping(current, candidate)
      if (is.null(mapping)) {
        stop(
          paste0(
            "resolve_tree() refused a rooting operation that changed topology, ",
            "tip IDs, or branch lengths. USER_ACTION_REQUIRED."
          ),
          call. = FALSE
        )
      }
      if (mapped) candidate <- .resolve_tree_restore_maps(current, candidate, mapping)
    }
    current <- candidate
    changes <- c(changes, "rooted using explicit outgroup")
  }

  final_ready <- .resolve_tree_ready(checked, signal)
  final_status <- if (isTRUE(final_ready)) "READY" else "NOT READY"
  if (!isTRUE(final_ready)) {
    .resolve_tree_fail(checked, signal,
                       "remaining blocking tree requirements cannot be repaired safely")
  }

  # Keep the metadata intentionally small and deterministic.  In particular,
  # do not embed the complete check object or tree in an attribute.
  changes <- unique(as.character(changes))
  attr(current, "fastphylosig_resolution") <- list(
    signal = signal,
    original_status = original_status,
    changes = changes,
    final_status = final_status,
    ready = isTRUE(final_ready)
  )
  class(current) <- unique(c("fastphylosig_resolved_tree", class(current)))
  current
}

.resolve_tree_signal <- function(signal) {
  if (missing(signal) || !is.character(signal) || length(signal) != 1L ||
      is.factor(signal) ||
      is.na(signal)) {
    stop(
      "signal must be exactly one of \"K\", \"lambda\", \"D\", or \"Delta\".",
      call. = FALSE
    )
  }
  value <- as.character(signal)
  key <- tolower(value)
  switch(
    key,
    k = "K",
    lambda = "lambda",
    d = "D",
    delta = "Delta",
    stop(
      "signal must be exactly one of \"K\", \"lambda\", \"D\", or \"Delta\".",
      call. = FALSE
    )
  )
}

.resolve_tree_outgroup <- function(outgroup, tip_label) {
  if (!is.character(outgroup) || !length(outgroup) || anyNA(outgroup) ||
      anyDuplicated(outgroup) || any(!nzchar(outgroup))) {
    stop(
      "outgroup must be one or more unique, non-missing existing tip labels.",
      call. = FALSE
    )
  }
  if (is.null(tip_label) || any(!outgroup %in% tip_label)) {
    missing_labels <- setdiff(outgroup, tip_label)
    stop(
      paste0(
        "outgroup contains tip label(s) not present in tree: ",
        paste(missing_labels, collapse = ", "), "."
      ),
      call. = FALSE
    )
  }
  if (length(outgroup) >= length(tip_label)) {
    stop("outgroup must leave at least one non-outgroup tip.", call. = FALSE)
  }
  outgroup
}

.resolve_tree_ready <- function(check, signal) {
  by_signal <- check$ready_by_signal
  if (!is.null(by_signal) && length(by_signal)) {
    value <- unname(by_signal[[signal]])
    if (length(value)) return(isTRUE(value))
  }
  if (!is.null(check$ready) && length(check$ready) == 1L) {
    return(isTRUE(check$ready))
  }
  FALSE
}

.resolve_tree_fail <- function(check, signal, reason) {
  stop(.format_actionable_condition(
    check = check, signal = signal, prefix = "resolve_tree() cannot produce a ready tree",
    reason = reason
  ), call. = FALSE)
}

.resolve_tree_representation_equal <- function(x, y) {
  if (!inherits(y, "phylo")) return(FALSE)
  same_edge <- identical(unname(as.matrix(x$edge)), unname(as.matrix(y$edge)))
  same_length <- if (is.null(x$edge.length) || is.null(y$edge.length)) {
    is.null(x$edge.length) && is.null(y$edge.length)
  } else {
    isTRUE(all.equal(as.numeric(x$edge.length), as.numeric(y$edge.length),
                     check.attributes = FALSE))
  }
  same_tips <- identical(as.character(x$tip.label), as.character(y$tip.label))
  same_nodes <- identical(as.character(x$node.label), as.character(y$node.label))
  same_edge && same_length && same_tips && same_nodes
}

.resolve_tree_anchor_signature <- function(tree) {
  graph <- .v2_build_graph(tree)
  # Use the neighbour of tip 1 as a shared root. Reversing its path to
  # the old root preserves every undirected edge, including unary nodes.
  node <- graph$parent_for_child[[1L]]
  flipped <- logical(nrow(graph$fields$edge))
  if (node != graph$root_idx) {
    rows <- integer(graph$fields$n_node)
    used <- 0L
    while (node != graph$root_idx) {
      used <- used + 1L
      rows[[used]] <- graph$edge_row_for_child[[node]]
      node <- graph$parent_for_child[[node]]
    }
    rows <- rows[seq_len(used)]
    flipped[rows] <- TRUE
    fields <- graph$fields
    edge <- fields$edge
    edge[rows, ] <- edge[rows, 2:1, drop = FALSE]
    graph <- canonical_tree_graph_cpp(
      edge, fields$edge_length, fields$n_tip, fields$n_node, graph$tip_order
    )
  }
  children <- graph$canonical_postorder[graph$canonical_postorder != graph$root_idx]
  rows <- graph$edge_row_for_child[children]
  edge <- list(parent = graph$canonical_id[graph$parent_for_child[children]],
               child = graph$canonical_id[children], length = graph$edge_len_by_child[children])
  list(edge = edge, row = rows, flipped = flipped[rows])
}

.resolve_tree_edge_mapping <- function(x, y) {
  if (!identical(unname(x$tip.label), unname(y$tip.label)) ||
      !identical(as.numeric(x$root.edge %||% 0), as.numeric(y$root.edge %||% 0))) {
    return(NULL)
  }
  tryCatch({
    from <- .resolve_tree_anchor_signature(x)
    to <- .resolve_tree_anchor_signature(y)
    if (!identical(from$edge, to$edge)) return(NULL)
    order <- order(to$row, method = "radix")
    list(row = from$row[order], reversed = xor(from$flipped, to$flipped)[order])
  }, error = function(e) NULL)
}

.resolve_tree_restore_maps <- function(source, target, mapping) {
  rows <- mapping$row
  reversed <- mapping$reversed
  if (is.list(source$maps) && length(source$maps) == length(rows)) {
    target$maps <- source$maps[rows]
    target$maps[reversed] <- lapply(target$maps[reversed], rev)
  }
  if (is.matrix(source$mapped.edge) && nrow(source$mapped.edge) == length(rows)) {
    target$mapped.edge <- source$mapped.edge[rows, , drop = FALSE]
    if (identical(rownames(source$mapped.edge), paste(source$edge[, 1L], source$edge[, 2L], sep = ","))) {
      rownames(target$mapped.edge) <- paste(target$edge[, 1L], target$edge[, 2L], sep = ",")
    }
  }
  if (is.matrix(source$node.states) && identical(dim(source$node.states), c(length(rows), 2L))) {
    target$node.states <- source$node.states[rows, , drop = FALSE]
    target$node.states[reversed, ] <- target$node.states[reversed, 2:1, drop = FALSE]
  }
  class(target) <- class(source)
  target
}

#' @export
print.fastphylosig_resolved_tree <- function(x, ...) {
  info <- attr(x, "fastphylosig_resolution", exact = TRUE)
  signal <- if (is.list(info) && length(info$signal)) info$signal else "unknown"
  cat("Tree resolved for ", signal, "\n\n", sep = "")
  if (is.list(info) && !is.null(info$signal)) {
    status <- if (!is.null(info$final_status) && length(info$final_status)) {
      info$final_status
    } else {
      "UNKNOWN"
    }
    cat("Changes:\n")
    if (length(info$changes)) {
      for (change in info$changes) cat("- ", change, "\n", sep = "")
    } else {
      cat("- none\n")
    }
    cat("\nStatus: ", status, "\n", sep = "")
  }
  invisible(x)
}
