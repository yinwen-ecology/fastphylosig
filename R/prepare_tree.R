# Shared tree preparation and cache ------------------------------------------

#' Prepare a phylogenetic tree for repeated signal calculations
#'
#' The returned object stores tree-only data and an explicit, invalidation-safe
#' cache. K, lambda, D, Delta, and fast_ace() accept this object anywhere a
#' phylo object is accepted. Dense numerical resources are prepared lazily, so
#' D/Delta/ACE-only workflows do not allocate a VCV matrix or factorization.
#' Every external reuse validates the V2 context schema and exact protected
#' snapshot of `tip.label`, `Nnode`, `edge`, and `edge.length` before cached or
#' numerical work. Added ape edge-order markers are rejected because the
#' prepared edge order is managed by this package. V2 contexts support
#' `saveRDS()`/`readRDS()` across sessions;
#' older or unrecognized schemas must be prepared again.
#'
#' @param tree A rooted phylo object with finite, non-negative branch lengths.
#' @param max_cached_subsets Maximum number of full or NA-pruned subset entries
#' to retain in the structural cache. Retained for compatibility; dense memory
#' is controlled independently by `cache_budget`.
#' @param cache_budget Maximum bytes retained in the numerical LRU cache.
#' @return An object of class `fastphylosig_tree`. Pass it as the tree argument
#'   to `fast_signal()`, `fast_k()`, `fast_lambda()`, `fast_d()`, and
#'   `fast_delta()`; use `fast_ace(x, prepared = ctx)` for ACE.
#' @export
prepare_tree <- function(tree, max_cached_subsets = 16L,
                         cache_budget = 512 * 1024^2) {
  if (inherits(tree, "fastphylosig_tree")) {
    .validate_prepared_context(tree)
    return(tree)
  }
  if (!inherits(tree, "phylo")) {
    stop("tree should be an object of class \"phylo\".", call. = FALSE)
  }
  .prepare_tree_core(
    tree,
    max_cached_subsets = max_cached_subsets,
    cache_budget = cache_budget
  )
}

# Compile a phylo object after its representation and inspection evidence have
# been established.  The public wrapper above supplies no evidence and thus
# retains the ordinary preparation contract.  Raw analysis can supply the
# evidence it just computed so the same public call does not inspect and
# canonicalise the tree a second time.
.prepare_tree_core <- function(tree, max_cached_subsets = 16L,
                               cache_budget = 512 * 1024^2,
                               generic_summary = NULL,
                               canonical_info = NULL) {
  if (!inherits(tree, "phylo")) {
    stop("tree should be an object of class \"phylo\".", call. = FALSE)
  }
  max_cached_subsets <- .validate_cache_limit(max_cached_subsets)
  cache_budget <- .validate_cache_budget(cache_budget)

  # Contract V2 is an atomic preparation boundary: the tree stored in a
  # context is canonical, and its fingerprint and protected snapshot use the
  # matching V2 encodings.  A raw analysis may pass this evidence after doing
  # the same normalization once at its public boundary.
  if (is.null(canonical_info)) {
    tree <- .safe_canonicalize_core(tree)
    canonical_info <- .canonicalization_info(tree)
  }

  # Cache representation diagnostics and method capabilities alongside the
  # structural context.  This pass is read-only and intentionally does not
  # allocate a VCV matrix, Cholesky factor, or eigendecomposition.
  if (is.null(generic_summary)) {
    generic_summary <- tryCatch(
      .inspect_tree_core(tree, signal = c("K", "lambda", "D", "Delta")),
      error = function(e) NULL
    )
  }
  if (!is.list(generic_summary) ||
      !isTRUE(generic_summary$tree_summary$valid)) {
    generic_check <- generic_summary
    if (is.list(generic_check) && is.data.frame(generic_check$issues)) {
      generic_check$issues <- generic_check$issues[
        generic_check$issues$signal == "all", , drop = FALSE
      ]
    }
    stop(.format_actionable_condition(
      generic_check, signal = NULL,
      prefix = "prepare_tree() cannot compile this tree"
    ), call. = FALSE)
  }
  .validate_prepare_tree(tree)
  structural_entry_validation <- list(
    valid = if (is.list(generic_summary)) isTRUE(generic_summary$tree_summary$valid) else FALSE,
    n_tip = ape::Ntip(tree),
    n_node = as.integer(tree$Nnode),
    edge_rows = nrow(tree$edge),
    branch_length_rows = length(tree$edge.length),
    canonicalizable = isTRUE(canonical_info$safe),
    issue = if (!is.null(canonical_info$reason)) canonical_info$reason else NULL
  )
  v2_evidence <- .v2_context_evidence(tree)
  fingerprint <- v2_evidence$fingerprint
  protected_snapshot <- v2_evidence$protected_snapshot

  structural_cache <- new.env(parent = emptyenv())
  numerical_cache <- new.env(parent = emptyenv())
  cache_meta <- new.env(parent = emptyenv())
  cache_meta$clock <- 1
  cache_meta$hits <- 0L
  cache_meta$misses <- 0L
  cache_meta$evictions <- 0L
  cache_meta$bytes_used <- 0
  full <- .prepare_tree_subset(
    tree, need_lambda = FALSE, need_matrix = FALSE
  )
  full_key <- .tree_mask_key(seq_len(ape::Ntip(tree)), ape::Ntip(tree))
  full_key <- .mask_cache_key(full_key, structural_cache)
  full <- .attach_structural_evidence(
    full,
    key = full_key,
    keep = seq_len(ape::Ntip(tree)),
    parent_fingerprint = fingerprint,
    inspection = generic_summary,
    subtree_fingerprint = fingerprint
  )
  full$.last_access <- cache_meta$clock
  assign(full_key, full, structural_cache)
  cache_meta$full_key <- full_key

  out <- list(
    context_schema_version = .context_schema_v2,
    canonical_contract_version = .canonical_contract_v2,
    protected_snapshot_version = .protected_snapshot_v2,
    tree = tree,
    tip.label = tree$tip.label,
    n_tip = ape::Ntip(tree),
    cache = structural_cache,
    structural_cache = structural_cache,
    numerical_cache = numerical_cache,
    cache_meta = cache_meta,
    cache_budget = cache_budget,
    max_cached_subsets = max_cached_subsets,
    fingerprint = fingerprint,
    protected_snapshot = protected_snapshot,
    # These fields are metadata only; dense numerical resources remain lazy.
    inspection = generic_summary,
    canonical_mapping = canonical_info$mapping,
    canonical_summary = if (is.list(generic_summary)) generic_summary$tree_summary else NULL,
    generic_summary = if (is.list(generic_summary)) generic_summary$tree_summary else NULL,
    method_capability = if (is.list(generic_summary)) generic_summary$ready_by_signal else NULL,
    structural_entry_validation = structural_entry_validation
  )
  class(out) <- c("fastphylosig_tree", "list")
  attr(out, .v2_context_record_attribute) <- .v2_new_context_record(
    fingerprint = fingerprint,
    protected_snapshot = protected_snapshot,
    fixed_state = .v2_context_fixed_state(out),
    structural_cache = structural_cache,
    numerical_cache = numerical_cache,
    cache_meta = cache_meta
  )
  out
}

.validate_prepare_tree <- function(tree) {
  if (is.null(tree$tip.label) || anyNA(tree$tip.label) ||
      anyDuplicated(tree$tip.label)) {
    stop("tree tip labels must be present, non-missing, and unique.",
         call. = FALSE)
  }
  if (is.null(tree$edge.length)) {
    stop("tree must contain branch lengths.", call. = FALSE)
  }
  if (!is.numeric(tree$edge.length) || is.complex(tree$edge.length) ||
      !is.null(dim(tree$edge.length))) {
    stop("tree branch lengths must be a numeric vector.", call. = FALSE)
  }
  edge_length <- as.numeric(tree$edge.length)
  if (length(edge_length) != nrow(tree$edge) ||
      any(!is.finite(edge_length)) || any(edge_length < 0)) {
    stop("tree branch lengths must be finite and non-negative.",
         call. = FALSE)
  }
  if (ape::Ntip(tree) < 2L) {
    stop("tree must contain at least two tips.", call. = FALSE)
  }
  invisible(tree)
}

.tree_fingerprint <- function(tree, .canonical = FALSE, .fields = NULL,
                              .encoded = .v2_encode_tree_fields(.fields)) {
  if (!is.null(.fields)) {
    if (!isTRUE(.canonical) || !.v2_is_canonical_fields(.fields)) {
      .v2_abort("fingerprint fields are not a valid V2 canonical tree")
    }
    return(.v2_canonical_fingerprint_fields(.fields, .encoded))
  }
  .tree_fingerprint_v2(
    tree,
    canonical = if (isTRUE(.canonical)) tree else NULL
  )
}

.tree_mask_key <- function(keep, n_tip = NULL) {
  keep <- as.integer(keep)
  if (is.null(n_tip)) n_tip <- if (length(keep)) max(keep) else 0L
  n_tip <- as.integer(n_tip)
  if (length(n_tip) != 1L || is.na(n_tip) || n_tip < 1L ||
      anyNA(keep) || any(keep < 1L) || any(keep > n_tip)) {
    stop("keep and n_tip cannot form a valid tree mask.", call. = FALSE)
  }
  present <- matrix(FALSE, nrow = n_tip, ncol = 1L)
  present[keep, 1L] <- TRUE
  # Exact, dimension-aware identity. Long encodings are indexed before use
  # as environment names by .mask_cache_key().
  group_na_masks_cpp(present)$key[[1L]]
}

.mask_cache_key <- function(key, cache) {
  if (nchar(key, type = "bytes") <= 10000L) return(key)
  # Intern long identities by exact string equality, never hash equality.
  # Attributes persist with the cache through saveRDS/readRDS and do not
  # appear among cache entries. Existing short keys remain unchanged.
  identities <- attr(cache, "mask_key_index", exact = TRUE)
  index <- match(key, identities)
  if (is.na(index)) {
    index <- match(NA_character_, identities, nomatch = length(identities) + 1L)
    identities[index] <- key
    attr(cache, "mask_key_index") <- identities
  }
  paste0("<mask-index:", index, ">")
}

# Both caches share aliases. Keep an identity as long as either cache can
# still resolve it. Holes can be reused without renumbering retained entries.
.mask_cache_drop_indices <- function(cache, indices) {
  if (!length(indices)) return(invisible(NULL))
  identities <- attr(cache, "mask_key_index", exact = TRUE)
  identities[indices] <- NA_character_
  retained <- which(!is.na(identities))
  attr(cache, "mask_key_index") <- if (length(retained)) {
    identities[seq_len(max(retained))]
  } else NULL
  invisible(NULL)
}

.mask_cache_release <- function(ctx, alias) {
  if (!startsWith(alias, "<mask-index:")) return(invisible(NULL))
  structural <- .structural_cache(ctx)
  if (!exists(alias, structural, inherits = FALSE) &&
      (is.null(ctx$numerical_cache) ||
       !exists(alias, ctx$numerical_cache, inherits = FALSE))) {
    .mask_cache_drop_indices(structural, as.integer(substring(alias, 13L, nchar(alias) - 1L)))
  }
}

.mask_cache_prune_legacy <- function(ctx, structural) {
  if (isTRUE(attr(structural, "mask_key_index_pruned", exact = TRUE)))
    return(invisible(NULL))
  aliases <- ls(structural, all.names = TRUE, sorted = FALSE)
  if (!is.null(ctx$numerical_cache)) {
    aliases <- c(aliases, ls(ctx$numerical_cache, all.names = TRUE, sorted = FALSE))
  }
  aliases <- aliases[startsWith(aliases, "<mask-index:")]
  indices <- as.integer(substring(aliases, 13L, nchar(aliases) - 1L))
  count <- length(attr(structural, "mask_key_index", exact = TRUE))
  .mask_cache_drop_indices(structural, setdiff(seq_len(count), indices))
  attr(structural, "mask_key_index_pruned") <- TRUE
  invisible(NULL)
}

.prepare_tree_subset <- function(tree, need_lambda = FALSE,
                                 need_matrix = TRUE) {
  need_matrix <- isTRUE(need_matrix) || isTRUE(need_lambda)
  C <- if (need_matrix) ape::vcv.phylo(tree) else NULL
  cholC <- if (need_matrix) tryCatch(chol(C), error = function(e) NULL) else NULL
  n_tip <- ape::Ntip(tree)
  if (identical(class(tree), "phylo") && tree$Nnode > 1L &&
      !identical(attr(tree, "order", exact = TRUE), "pruningwise")) {
    native <- compile_pruned_tree_cpp(tree$edge, tree$edge.length, n_tip)
    d_tree <- tree
    d_tree$edge <- tree$edge[native$indices, , drop = FALSE]
    d_tree$edge.length <- tree$edge.length[native$indices]
    attr(d_tree, "order") <- "pruningwise"
    compiled_tree <- native$compiled
  } else {
    d_tree <- ape::reorder.phylo(tree, "pruningwise")
    compiled_tree <- compile_tree_cpp(d_tree$edge, d_tree$edge.length, n_tip)
  }
  d_tree <- .remove_canonical_tree_evidence(d_tree)
  out <- list(
    tree = tree,
    d_tree = d_tree,
    compiled_tree = compiled_tree,
    C = C,
    chol = cholC,
    traceC = if (need_matrix) sum(diag(C)) else NA_real_,
    edge = matrix(as.integer(d_tree$edge), ncol = 2L),
    edge_length = compiled_tree$edge_length,
    n_tip = n_tip,
    lambda_spectral = NULL
  )
  if (isTRUE(need_lambda)) {
    out$lambda_spectral <- .lambda_spectral_cache(C)
  }
  out
}

.attach_structural_evidence <- function(entry, key, keep,
                                        parent_fingerprint,
                                        inspection = NULL,
                                        subtree_fingerprint = NULL) {
  if (is.null(inspection)) {
    inspection <- .inspect_tree_core(
      entry$tree, signal = c("K", "lambda", "D", "Delta")
    )
  }
  if (is.null(subtree_fingerprint)) {
    subtree_fingerprint <- .tree_fingerprint(entry$tree)
  }
  entry$inspection <- inspection
  entry$method_readiness <- inspection$ready_by_signal
  entry$topology_metadata <- list(
    tree_summary = inspection$tree_summary,
    traversal_order = "pruningwise",
    edge_rows = nrow(entry$edge),
    n_tip = entry$n_tip
  )
  entry$subtree_key <- key
  entry$retained_parent_indices <- sort(as.integer(keep))
  entry$parent_fingerprint <- parent_fingerprint
  entry$subtree_fingerprint <- subtree_fingerprint
  entry
}

.structural_evidence_matches <- function(entry, ctx, key, keep) {
  is.list(entry$inspection) && !is.null(entry$method_readiness) &&
    is.list(entry$topology_metadata) &&
    identical(entry$subtree_key, key) &&
    identical(entry$retained_parent_indices, sort(as.integer(keep))) &&
    identical(entry$parent_fingerprint, ctx$fingerprint)
}

.structural_entry_check <- function(entry, signal) {
  if (!is.list(entry$inspection)) {
    stop("structural cache entry is missing tree inspection evidence.",
         call. = FALSE)
  }
  .tree_check_select(entry$inspection, signal, prepared = TRUE, tree = entry$tree)
}

.lambda_spectral_extreme_units <- function(d) {
  min(d) < sqrt(.Machine$double.xmin) || max(d) > sqrt(.Machine$double.xmax)
}

.lambda_spectral_cache <- function(C) {
  d <- diag(C)
  if (any(!is.finite(d)) || any(d <= 0)) return(NULL)
  roots <- sqrt(d)
  if (.lambda_spectral_extreme_units(d)) {
    # Divide by the two square roots separately. Forming d[i] * d[j]
    # first can give zero or infinity for a finite correlation matrix.
    R <- t(t(C / roots) / roots)
  } else {
    R <- C / sqrt(outer(d, d))
  }
  eig <- tryCatch(eigen(R, symmetric = TRUE), error = function(e) NULL)
  if (is.null(eig) || any(!is.finite(eig$values)) ||
      any(!is.finite(eig$vectors))) {
    return(NULL)
  }
  basis <- list(
    values = as.numeric(eig$values),
    vectors = eig$vectors,
    inv_sqrt_diag = 1 / roots,
    log_diag = sum(log(d))
  )
  attr(basis, "stable_branch_scaling") <- TRUE
  basis
}

.prune_simmap <- function(tree, drop) {
  if (!requireNamespace("phytools", quietly = TRUE)) {
    stop("Pruning a simmap tree requires the phytools package.", call. = FALSE)
  }
  subset <- ape::drop.tip(tree, drop)
  if (is.null(tree$node.label)) return(subset)

  # The simmap method updates branch maps but keeps the original node labels.
  # Match internal nodes by canonical topology, since the two pruning methods
  # can assign different tip and internal node numbers to the same crown.
  class(tree) <- "phylo"
  reference <- ape::drop.tip(tree, drop)
  source <- .v2_build_graph(reference)
  target <- .v2_build_graph(subset)
  if (!identical(source$descriptor, target$descriptor)) {
    stop("Cannot align internal node labels after pruning this simmap tree.", call. = FALSE)
  }
  canonical_internal <- function(graph) {
    ids <- graph$fields$n_tip + seq_len(graph$fields$n_node)
    graph$canonical_id[match(ids, graph$node_ids)]
  }
  subset$node.label <- reference$node.label[
    match(canonical_internal(target), canonical_internal(source))
  ]
  subset
}

.prune_to_retained_tips <- function(tree, keep) {
  if (length(keep) == length(tree$tip.label)) return(tree)
  drop <- tree$tip.label[setdiff(seq_along(tree$tip.label), keep)]
  subset <- if (inherits(tree, "simmap")) .prune_simmap(tree, drop) else ape::drop.tip(tree, drop)
  .remove_canonical_tree_evidence(subset)
}

.remove_canonical_tree_evidence <- function(tree) {
  # Mapping and topology descriptors refer to the original canonical edges
  # and tips. A reordered or pruned copy must not carry those descriptors.
  attr(tree, "fastphylosig_v2_contract") <- NULL
  attr(tree, "fastphylosig_v2_metrics") <- NULL
  attr(tree, "fastphylosig_canonicalization") <- NULL
  tree
}

.prepared_full_tree <- function(ctx) {
  cache <- .structural_cache(ctx)
  key <- ctx$cache_meta$full_key
  if (!is.null(key) && exists(key, cache, inherits = FALSE)) return(cache[[key]]$tree)
  # Saved V2 contexts can predate the direct lookup. The full-tree entry
  # is the only one whose size equals the number of original tips.
  for (key in ls(cache, all.names = TRUE, sorted = FALSE)) {
    entry <- cache[[key]]
    if (identical(entry$n_tip, ctx$n_tip)) {
      ctx$cache_meta$full_key <- key
      return(entry$tree)
    }
  }
  NULL
}

.prepared_tree_subset <- function(ctx, keep = NULL, need_lambda = FALSE,
                                  need_matrix = TRUE, current_annotations = FALSE) {
  if (!inherits(ctx, "fastphylosig_tree")) {
    ctx <- prepare_tree(ctx)
  } else {
    .validate_prepared_context(ctx)
  }
  if (is.null(keep)) keep <- seq_len(ctx$n_tip)
  keep <- as.integer(keep)
  if (length(keep) < 2L || any(keep < 1L) || any(keep > ctx$n_tip) ||
      anyDuplicated(keep)) {
    stop("keep must contain at least two unique valid tip indices.",
         call. = FALSE)
  }
  key <- .tree_mask_key(keep, ctx$n_tip)
  need_matrix <- isTRUE(need_matrix) || isTRUE(need_lambda)
  pruned <- length(keep) < ctx$n_tip
  simmap_subset <- pruned && inherits(ctx$tree, "simmap")
  structural_cache <- .structural_cache(ctx)
  if (nchar(key, type = "bytes") > 10000L) {
    .mask_cache_prune_legacy(ctx, structural_cache)
    key <- .mask_cache_key(key, structural_cache)
    on.exit(.mask_cache_release(ctx, key), add = TRUE)
  }
  cache_hit <- exists(key, structural_cache, inherits = FALSE)
  if (cache_hit) {
    out <- get(key, structural_cache, inherits = FALSE)
    .validate_structural_entry(out, ctx)
    if ((pruned && simmap_subset != inherits(out$tree, "simmap")) ||
        (simmap_subset && (!identical(out$simmap_prune_version, 2L) ||
        (current_annotations && !isTRUE(out$simmap_annotations_from_original)))) ||
        !.structural_evidence_matches(out, ctx, key, keep)) {
      rm(list = key, envir = structural_cache)
      .cache_drop_payload(ctx, key)
      cache_hit <- FALSE
    }
  }
  if (cache_hit) {
    .cache_record(ctx, "hits")
    out$.last_access <- .cache_tick(ctx)
    assign(key, out, structural_cache)
  } else {
    .cache_record(ctx, "misses")
    subset_tree <- .prune_to_retained_tips(ctx$tree, keep)
    out <- .prepare_tree_subset(
      subset_tree, need_lambda = FALSE, need_matrix = FALSE
    )
    out <- .attach_structural_evidence(
      out,
      key = key,
      keep = keep,
      parent_fingerprint = ctx$fingerprint
    )
    if (simmap_subset) {
      out$simmap_prune_version <- 2L
      out$simmap_annotations_from_original <- identical(ctx$tree, .prepared_full_tree(ctx))
    }
    .validate_structural_entry(out, ctx)
    out$.last_access <- .cache_tick(ctx)
    max_entries <- if (is.null(ctx$max_cached_subsets)) 16L else
      ctx$max_cached_subsets
    if (length(ls(structural_cache, all.names = TRUE)) < max_entries) {
      assign(key, out, structural_cache)
    }
  }
  if (need_matrix) {
    payload <- .numerical_payload(ctx, key, out, need_lambda = need_lambda)
    out[names(payload)] <- payload
  }
  out
}

.validate_structural_entry <- function(entry, ctx = NULL) {
  valid <- is.list(entry) && inherits(entry$tree, "phylo") &&
    is.list(entry$compiled_tree) && !is.null(entry$edge) &&
    is.matrix(entry$edge) && ncol(entry$edge) == 2L &&
    !is.null(entry$edge_length) && length(entry$edge_length) == nrow(entry$edge)
  if (!isTRUE(valid)) {
    stop("invalid structural cache entry; call prepare_tree(tree) again.",
         call. = FALSE)
  }
  invisible(entry)
}

.structural_cache <- function(ctx) {
  if (!is.null(ctx$structural_cache)) ctx$structural_cache else ctx$cache
}

.numerical_payload <- function(ctx, key, structural, need_lambda = FALSE) {
  cache <- ctx$numerical_cache
  if (is.null(cache)) {
    payload <- .prepare_numerical_payload(structural$tree, need_lambda)
    return(payload)
  }
  # Numerical entries can outlive their structural entries. Distinguish
  # ordinary pruning from simmap pruning even when both retain the same order.
  pruning_version <- if (structural$n_tip < ctx$n_tip) {
    structural$simmap_prune_version %||% 0L
  } else NULL
  payload <- get0(key, envir = cache, inherits = FALSE)
  if (!is.null(payload) &&
      identical(payload$.prune_cache_version, pruning_version) &&
      identical(rownames(payload$C), unname(structural$tree$tip.label))) {
    .cache_record(ctx, "hits")
    basis <- payload$lambda_spectral
    if (isTRUE(need_lambda) && (is.null(basis) ||
        (is.null(attr(basis, "stable_branch_scaling", exact = TRUE)) &&
         .lambda_spectral_extreme_units(diag(payload$C))))) {
      payload$lambda_spectral <- .lambda_spectral_cache(payload$C)
      payload <- .cache_store_payload(ctx, key, payload)
    } else {
      payload$.last_access <- .cache_tick(ctx)
      assign(key, payload, cache)
    }
    return(payload)
  }
  .cache_record(ctx, "misses")
  payload <- .prepare_numerical_payload(structural$tree, need_lambda)
  payload$.prune_cache_version <- pruning_version
  .cache_store_payload(ctx, key, payload)
}

.prepare_numerical_payload <- function(tree, need_lambda = FALSE) {
  C <- ape::vcv.phylo(tree)
  list(
    .n_tip = ape::Ntip(tree),
    C = C,
    chol = tryCatch(chol(C), error = function(e) NULL),
    traceC = sum(diag(C)),
    lambda_spectral = if (isTRUE(need_lambda)) {
      .lambda_spectral_cache(C)
    } else {
      NULL
    }
  )
}

.payload_bytes <- function(payload) {
  keep <- intersect(c("C", "chol", "lambda_spectral"), names(payload))
  as.numeric(utils::object.size(payload[keep]))
}

.cache_drop_payload <- function(ctx, key) {
  cache <- ctx$numerical_cache
  if (!is.null(cache) && exists(key, cache, inherits = FALSE)) {
    old <- get(key, cache, inherits = FALSE)
    ctx$cache_meta$bytes_used <- max(
      0, ctx$cache_meta$bytes_used - as.numeric(old$.bytes)
    )
    rm(list = key, envir = cache)
  }
}

.cache_store_payload <- function(ctx, key, payload) {
  cache <- ctx$numerical_cache
  .cache_drop_payload(ctx, key)
  payload$.bytes <- .payload_bytes(payload)
  payload$.last_access <- .cache_tick(ctx)
  budget <- ctx$cache_budget
  if (is.null(budget)) budget <- Inf
  if (payload$.bytes > budget) return(payload)

  while (ctx$cache_meta$bytes_used + payload$.bytes > budget) {
    keys <- ls(cache, all.names = TRUE)
    if (!length(keys)) break
    last <- vapply(keys, function(z) {
      as.numeric(get(z, cache, inherits = FALSE)$.last_access)
    }, numeric(1))
    victim <- keys[[which.min(last)]]
    .cache_drop_payload(ctx, victim)
    .mask_cache_release(ctx, victim)
    .cache_record(ctx, "evictions")
  }
  assign(key, payload, cache)
  ctx$cache_meta$bytes_used <- ctx$cache_meta$bytes_used + payload$.bytes
  payload
}

.cache_tick <- function(ctx) {
  if (is.null(ctx$cache_meta)) return(as.numeric(Sys.time()))
  ctx$cache_meta$clock <- ctx$cache_meta$clock + 1
  ctx$cache_meta$clock
}

.cache_record <- function(ctx, field) {
  if (!is.null(ctx$cache_meta)) {
    ctx$cache_meta[[field]] <- ctx$cache_meta[[field]] + 1L
  }
  invisible(NULL)
}

.validate_cache_limit <- function(value) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 1 || value != floor(value) ||
      value > .Machine$integer.max) {
    stop("max_cached_subsets must be a positive integer.", call. = FALSE)
  }
  as.integer(value)
}

.validate_cache_budget <- function(value) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 0) {
    stop("cache_budget must be one finite non-negative byte value.",
         call. = FALSE)
  }
  as.numeric(value)
}

#' Inspect a prepared-tree cache
#'
#' @param ctx An object returned by `prepare_tree()`.
#' @return A list containing budget, current numerical bytes, cache counters,
#' and one row per structural entry.
#' @export
cache_info <- function(ctx) {
  .validate_prepared_context(ctx)
  structural <- .structural_cache(ctx)
  numerical <- ctx$numerical_cache
  skeys <- ls(structural, all.names = TRUE)
  nkeys <- if (is.null(numerical)) character() else
    ls(numerical, all.names = TRUE)
  keys <- unique(c(skeys, nkeys))
  entries <- if (!length(keys)) {
    data.frame(
      entry = character(), n_tip = integer(), bytes = numeric(),
      structural_bytes = numeric(), numerical_bytes = numeric(),
      has_vcv = logical(), has_chol = logical(), has_eigen = logical(),
      last_access = numeric(), stringsAsFactors = FALSE
    )
  } else {
    table <- do.call(rbind, lapply(keys, function(key) {
      s <- if (exists(key, structural, inherits = FALSE)) {
        get(key, structural, inherits = FALSE)
      } else NULL
      p <- if (!is.null(numerical) &&
               exists(key, numerical, inherits = FALSE)) {
        get(key, numerical, inherits = FALSE)
      } else NULL
      structural_bytes <- if (is.null(s)) 0 else
        as.numeric(utils::object.size(s$compiled_tree))
      numerical_bytes <- if (is.null(p)) 0 else as.numeric(p$.bytes)
      data.frame(
        entry = key,
        n_tip = if (!is.null(s)) as.integer(s$n_tip) else
          as.integer(p$.n_tip),
        bytes = structural_bytes + numerical_bytes,
        structural_bytes = structural_bytes,
        numerical_bytes = numerical_bytes,
        has_vcv = !is.null(p$C),
        has_chol = !is.null(p$chol),
        has_eigen = !is.null(p$lambda_spectral),
        last_access = max(
          c(if (!is.null(s)) as.numeric(s$.last_access) else NA_real_,
            if (!is.null(p)) as.numeric(p$.last_access) else NA_real_),
          na.rm = TRUE
        ),
        stringsAsFactors = FALSE
      )
    }))
    rownames(table) <- NULL
    table
  }
  meta <- ctx$cache_meta
  list(
    budget = if (is.null(ctx$cache_budget)) Inf else ctx$cache_budget,
    bytes_used = if (is.null(meta)) NA_real_ else meta$bytes_used,
    n_structural_entries = length(skeys),
    n_numerical_entries = length(nkeys),
    hits = if (is.null(meta)) NA_integer_ else meta$hits,
    misses = if (is.null(meta)) NA_integer_ else meta$misses,
    evictions = if (is.null(meta)) NA_integer_ else meta$evictions,
    entries = entries
  )
}

.as_prepared_tree <- function(tree) {
  if (inherits(tree, "fastphylosig_tree")) {
    .validate_prepared_context(tree)
    return(tree)
  }
  prepare_tree(tree)
}

.context_validation_capability <- new.env(parent = emptyenv())

.is_validated_context <- function(ctx) {
  is.list(ctx) && inherits(ctx, "fastphylosig_validated_context") &&
    identical(
      attr(ctx, "fastphylosig_validation_capability", exact = TRUE),
      .context_validation_capability
    )
}

.validated_context <- function(ctx, verify = TRUE) {
  if (.is_validated_context(ctx)) return(ctx)
  if (isTRUE(verify)) {
    .validate_prepared_context(ctx)
  } else if (!is.list(ctx) || !inherits(ctx, "fastphylosig_tree") ||
             is.null(ctx$tree) || is.null(ctx$fingerprint) ||
             is.null(ctx$protected_snapshot)) {
    stop("invalid fastphylosig_tree context; call prepare_tree(tree) again.",
         call. = FALSE)
  }
  out <- ctx
  class(out) <- unique(c("fastphylosig_validated_context", class(ctx)))
  attr(out, "fastphylosig_validation_capability") <-
    .context_validation_capability
  out
}

.v2_context_fixed_state <- function(ctx) {
  list(
    tip.label = ctx$tip.label,
    n_tip = ctx$n_tip,
    canonical_mapping = ctx$canonical_mapping,
    inspection = ctx$inspection,
    canonical_summary = ctx$canonical_summary,
    generic_summary = ctx$generic_summary,
    method_capability = ctx$method_capability,
    structural_entry_validation = ctx$structural_entry_validation,
    cache_budget = ctx$cache_budget,
    max_cached_subsets = ctx$max_cached_subsets
  )
}

.validate_prepared_context <- function(ctx) {
  if (.is_validated_context(ctx)) return(invisible(ctx))
  if (!is.list(ctx) || !inherits(ctx, "fastphylosig_tree") ||
      is.null(ctx$tree) || is.null(ctx$fingerprint)) {
    stop("invalid fastphylosig_tree context; call prepare_tree(tree) again.",
         call. = FALSE)
  }
  record <- .v2_context_record(ctx)
  .v2_validate_context_schema(ctx)
  # A V2 tree has canonical edge order with no ape marker. A stale marker
  # can make ape skip reordering before drop.tip() traverses the edges.
  if (!is.null(attr(ctx$tree, "order", exact = TRUE))) {
    stop("the prepared tree was modified after caching (edge order metadata); ",
         "call prepare_tree(tree) again.", call. = FALSE)
  }
  if (!is.raw(ctx$protected_snapshot) || !is.raw(ctx$fingerprint)) {
    stop(
      "invalid V2 prepared-tree evidence; call prepare_tree(tree) again.",
      call. = FALSE
    )
  }
  if (!identical(ctx$protected_snapshot, record$protected_snapshot) ||
      !identical(ctx$fingerprint, record$fingerprint) ||
      !identical(.v2_context_fixed_state(ctx), record$fixed_state) ||
      !identical(ctx$cache, record$structural_cache) ||
      !identical(ctx$structural_cache, record$structural_cache) ||
      !identical(ctx$numerical_cache, record$numerical_cache) ||
      !identical(ctx$cache_meta, record$cache_meta)) {
    stop(
      "the prepared context integrity record does not match; call prepare_tree(tree) again.",
      call. = FALSE
    )
  }
  current_evidence <- tryCatch(
    .v2_context_evidence(ctx$tree),
    error = function(e) NULL
  )
  if (is.null(current_evidence) ||
      !identical(current_evidence$protected_snapshot,
                 record$protected_snapshot)) {
    stop(
      "the prepared tree was modified after caching; call prepare_tree(tree) again.",
      call. = FALSE
    )
  }
  if (!identical(current_evidence$fingerprint, record$fingerprint)) {
    stop(
      "the prepared tree was modified after caching; call prepare_tree(tree) again.",
      call. = FALSE
    )
  }
  invisible(ctx)
}
