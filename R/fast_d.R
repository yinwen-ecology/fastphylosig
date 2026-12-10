fast_d <- function(tree, x = NULL, test = TRUE, nsim = 1000,
                   se = NULL, return_sim = test, verbose = TRUE,
                   rnd.bias = NULL, permutations = NULL,
                   random_states = NULL, brownian_states = NULL,
                   ncores = 1, X = NULL, permut = NULL, prepared = NULL,
                   chunk_size = 128L, keep_null = return_sim,
                   progress = interactive(),
                   p_method = c("monte_carlo", "exact", "legacy")) {
  if (!missing(x) && !missing(X)) {
    stop("Supply only one of x or X, not both.", call. = FALSE)
  }
  runtime <- .runtime_begin("D", progress = progress, verbose = verbose)
  on.exit(.runtime_on_exit(runtime), add = TRUE)
  # Keep the legacy verbose argument as a status-output master switch.  This
  # also suppresses the historical matching notices when progress is FALSE.
  verbose <- isTRUE(verbose) && isTRUE(progress)
  .runtime_stage(runtime, "Checking tree...")
  .runtime_stage(runtime, "Preparing data...")
  if (!is.null(prepared)) tree <- prepared
  if (is.null(x)) x <- X
  if (is.null(x)) {
    stop("x must be a named binary vector, matrix, or data.frame.",
         call. = FALSE)
  }
  ncores <- .normalize_ncores(ncores)
  p_method <- match.arg(p_method)
  if (!is.logical(test) || length(test) != 1L || is.na(test)) {
    stop("test must be TRUE or FALSE.", call. = FALSE)
  }
  if (test && p_method == "exact" &&
      (!is.null(rnd.bias) || (is.null(random_states) && is.null(permutations)))) {
    stop("Exact D testing requires all unweighted binary allocations in random_states or permutations.",
         call. = FALSE)
  }
  if (sum(!vapply(list(rnd.bias, permutations, random_states), is.null, logical(1L))) > 1L) {
    stop("Supply at most one of rnd.bias, permutations, and random_states.", call. = FALSE)
  }
  if (!is.logical(return_sim) || length(return_sim) != 1L ||
      is.na(return_sim)) {
    stop("return_sim must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(chunk_size) || length(chunk_size) != 1L ||
      !is.finite(chunk_size) || chunk_size != floor(chunk_size) ||
      chunk_size < 32L || chunk_size > 512L) {
    stop("chunk_size must be an integer between 32 and 512.",
         call. = FALSE)
  }
  chunk_size <- as.integer(chunk_size)
  if (!is.logical(keep_null) || length(keep_null) != 1L ||
      is.na(keep_null)) {
    stop("keep_null must be TRUE or FALSE.", call. = FALSE)
  }
  store_null <- isTRUE(return_sim) && isTRUE(keep_null)
  if (!is.null(permut)) nsim <- permut
  if (!is.null(se)) {
    stop("fast_d does not use se; provide binary states in x.",
         call. = FALSE)
  }
  if (!is.numeric(nsim) || is.complex(nsim) || length(nsim) != 1L || !is.finite(nsim) ||
      nsim < 1 || nsim != floor(nsim) || nsim > .Machine$integer.max) {
    stop("nsim/permut must be a positive integer.", call. = FALSE)
  }
  nsim <- as.integer(nsim)
  random_tail <- if (test) p_method else "legacy"
  brownian_tail <- if (random_tail == "exact") "monte_carlo" else random_tail
  canonical_states <- p_method == "monte_carlo" && is.null(rnd.bias) &&
    is.null(permutations) && is.null(random_states) && is.null(brownian_states)

  vector_input <- is.null(dim(x))
  # The shared preparation layer performs the method-specific D preflight,
  # safe representation canonicalisation, matching, and packed NA grouping.
  # Keep the binary-table conversion here for the historical input contract;
  # preparation itself is read-only with respect to the caller's data.
  X <- .as_named_trait_table(
    x, if (inherits(tree, "fastphylosig_tree")) tree$tree else tree,
    verbose = FALSE, input_name = "x"
  )
  analysis <- .prepare_analysis(
    tree = tree, data = X, signal = "D", data_kind = "binary",
    verbose = verbose
  )
  ctx <- analysis$ctx
  tree <- ctx$tree
  X0 <- analysis$matched_data
  tree_tips <- tree$tip.label
  matched <- rownames(X0)
  removed_tree <- setdiff(tree_tips, matched)
  removed_data <- setdiff(rownames(X), tree_tips)
  if (length(matched) < 2L) {
    stop("Fewer than two species are shared by tree and x.", call. = FALSE)
  }

  base_keep <- analysis$matching$base_keep
  if (is.null(base_keep)) base_keep <- match(matched, tree_tips)
  base_group <- analysis$base_group
  if (is.null(base_group)) {
    stop("Fewer than two species are shared by tree and x.", call. = FALSE)
  }
  base_tree <- base_group$tree
  base_idx <- match(base_tree$tip.label, tree_tips)
  # `matched_data` is already in tree-tip order.  Keep this explicit subset to
  # preserve the exact row ordering expected by the legacy output contract.
  X0 <- X0[base_tree$tip.label, , drop = FALSE]

  # Keep result provenance compact: prepared contexts contain environments and
  # compiled structural entries, so never attach the full analysis object.
  analysis_metadata <- .compact_analysis_metadata(analysis)

  .runtime_stage(runtime, "Calculating observed D...")
  if (isTRUE(test)) {
    .runtime_stage(runtime, "Simulating random and Brownian nulls...")
  }


  bias0 <- NULL
  if (!is.null(rnd.bias)) {
    if (!is.numeric(rnd.bias) || !is.null(dim(rnd.bias))) {
      stop("rnd.bias must be a numeric vector.", call. = FALSE)
    }
    if (is.null(names(rnd.bias))) {
      if (length(rnd.bias) != length(tree_tips)) {
        stop("rnd.bias must be named or have one value per tree tip.",
             call. = FALSE)
      }
      names(rnd.bias) <- tree_tips
    } else if (anyDuplicated(names(rnd.bias))) {
      stop("rnd.bias names must be unique.", call. = FALSE)
    }
    # Missing weights are checked only for species each eligible trait retains.
    bias0 <- as.numeric(rnd.bias[base_tree$tip.label])
    names(bias0) <- base_tree$tip.label
  }

  D_fast <- Pval1_fast <- Pval0_fast <- observed <- mean_random <-
    mean_brownian <- rep(NA_real_, ncol(X0))
  MCSE_P_random <- MCSE_P_Brownian <- rep(NA_real_, ncol(X0))
  # nsim_requested is the user-facing request.  The two successful counts
  # are tracked separately because a future null generator can fail for one
  # null while the other remains usable.  A failed count is NA until a trait
  # actually reaches the simulation stage (invalid traits do not silently
  # pretend that nsim draws were attempted).
  nsim_requested <- rep.int(nsim, ncol(X0))
  nsim_successful_random <- nsim_successful_brownian <-
    rep.int(0L, ncol(X0))
  nsim_failed_random <- nsim_failed_brownian <-
    rep(NA_integer_, ncol(X0))
  n_species <- n_removed_na <- rep(NA_integer_, ncol(X0))
  notes <- rep(NA_character_, ncol(X0))
  nonfinite_trait <- vapply(X0, .trait_has_nonfinite, logical(1))
  if (any(nonfinite_trait)) {
    notes[nonfinite_trait] <-
      "trait contains non-finite values other than NA"
  }
  state_tables <- vector("list", ncol(X0))
  random_list <- brownian_list <- vector("list", ncol(X0))

  # Reuse the packed NA masks and structural groups produced by preparation;
  # no second mask grouping or tree matching pass is performed here.
  mask_groups <- analysis$na_patterns
  controlled <- !is.null(bias0) || !is.null(permutations) ||
    !is.null(random_states) || !is.null(brownian_states)
  null_inputs <- if (controlled) .d_prepare_null_inputs(
    analysis$groups, X0, nonfinite_trait, nsim, bias0, permutations,
    random_states, brownian_states, exact = random_tail == "exact"
  ) else NULL
  for (group_index in seq_len(mask_groups$n_group)) {
    idx <- mask_groups$columns[[group_index]]
    keep <- mask_groups$keep[[group_index]]
    n_species[idx] <- length(keep)
    n_removed_na[idx] <- nrow(X0) - length(keep)
    idx <- idx[!nonfinite_trait[idx]]
    if (!length(idx)) next
    if (length(keep) < 2L) {
      notes[idx] <- "fewer than 2 non-NA matched species"
      next
    }

    prepared_group <- analysis$groups[[group_index]]
    group <- if (is.list(prepared_group)) prepared_group$group else NULL
    if (is.null(group)) {
      notes[idx] <- "retained species subset is not ready for D; run check_tree()"
      next
    }
    group_tree <- group$tree
    # Dropping unmatched/NA tips can expose a unary internal node.  The shared
    # preparation check records that method-specific issue once per unique
    # retained subset; do not silently send an unsafe group to C++.
    group_check <- if (is.list(prepared_group)) prepared_group$check else NULL
    if (!is.null(group_check) &&
        !isTRUE(group_check$ready_by_signal[["D"]])) {
      issue_text <- if (exists(".format_actionable_condition",
                              mode = "function", inherits = TRUE)) {
        .format_actionable_condition(
          group_check, signal = "D", prefix = "D retained subset is not ready"
        )
      } else {
        "D retained subset is not ready; run check_tree()"
      }
      notes[idx] <- issue_text
      next
    }
    phy <- group$d_tree
    edge <- group$edge
    edge_length <- group$edge_length
    n_tip <- group$n_tip
    supplied <- if (controlled) null_inputs[[group_index]] else NULL
    stream_candidate <- !controlled &&
      isTRUE(group_check$tree_summary$fully_dichotomous) &&
      exists("phylo_d_stream_cpp", mode = "function", inherits = TRUE)

    for (j in idx) {
      trait_values <- X0[keep, j]
      d <- .binary_state(stats::setNames(trait_values, rownames(X0)[keep]),
                         canonical_states = canonical_states)
      if (!is.null(d$error)) {
        notes[j] <- d$error
        next
      }

      ds <- d$values[phy$tip.label]
      if (stream_candidate) {
        # The streaming kernel fuses random/Brownian generation with the
        # contrast traversal and only retains O(nsim) sums when requested.
        stream <- phylo_d_stream_cpp(
          observed = as.numeric(ds), edge = edge,
          edge_length = edge_length, n_tip = n_tip, nsim = nsim,
          prop_state1 = d$prop_state1, chunk_size = chunk_size,
          return_sim = store_null,
          n_threads = ncores
        )
        observed_j <- stream$observed
        # With keep_null = FALSE the streaming C++ kernel only returns online
        # summaries.  Its input and branch-length validation guarantees that
        # each generated draw is finite; expose that contract explicitly as
        # nsim successful draws without allocating the null vectors.
        if (store_null) {
          random_summary <- .d_null_summary(stream$random, observed_j, "less", random_tail)
          brownian_summary <- .d_null_summary(stream$brownian, observed_j, "greater", brownian_tail)
        } else {
          random_summary <- .d_stream_summary(
            stream$mean_random, stream$p_random, nsim,
            label = "random", tail = random_tail, inclusive = stream$random_inclusive_count
          )
          brownian_summary <- .d_stream_summary(
            stream$mean_brownian, stream$p_brownian, nsim,
            label = "Brownian", tail = brownian_tail, inclusive = stream$brownian_inclusive_count
          )
        }
        if (store_null) {
          random_list[[j]] <- as.numeric(stream$random)
          brownian_list[[j]] <- as.numeric(stream$brownian)
        }
      } else {
        if (nsim > (.Machine$integer.max - 1L) %/% 2L) {
          stop("nsim is too large for the combined D null-state matrix.", call. = FALSE)
        }
        brown <- supplied$brownian
        rand <- .d_random_allocations(ds, nsim, supplied)
        if (is.null(brown)) {
          brown <- .phylo_d_brownian_states(group_tree, nsim, d$prop_state1)
        }

        # One C++ batch traversal handles observed, random, and Brownian states.
        all_sums <- phylo_d_sums_cpp(
          cbind(Obs = ds, rand, brown), edge = edge,
          edge_length = edge_length, n_tip = n_tip, n_threads = ncores,
          legacy_polytomy = p_method == "legacy"
        )
        observed_j <- all_sums[[1L]]
        rans <- all_sums[seq.int(2L, nsim + 1L)]
        phys <- all_sums[seq.int(nsim + 2L, 2L * nsim + 1L)]

        random_summary <- .d_null_summary(rans, observed_j, "less", random_tail)
        brownian_summary <- .d_null_summary(phys, observed_j, "greater", brownian_tail)
        if (store_null) {
          random_list[[j]] <- rans
          brownian_list[[j]] <- phys
        }
      }

      mean_random[j] <- random_summary$mean
      mean_brownian[j] <- brownian_summary$mean
      nsim_successful_random[j] <- random_summary$n_successful
      nsim_successful_brownian[j] <- brownian_summary$n_successful
      nsim_failed_random[j] <- random_summary$n_failed
      nsim_failed_brownian[j] <- brownian_summary$n_failed
      notes[j] <- .append_d_note(notes[j], random_summary$note)
      notes[j] <- .append_d_note(notes[j], brownian_summary$note)
      denom <- mean_random[j] - mean_brownian[j]
      tie <- 8 * .Machine$double.eps * max(abs(mean_random[j]), abs(mean_brownian[j]))
      if (is.finite(denom) && abs(denom) > tie && is.finite(observed_j)) {
        estimate <- (observed_j - mean_brownian[j]) / denom
        if (is.finite(estimate)) {
          D_fast[j] <- estimate
          if (denom < 0) notes[j] <- .append_d_note(notes[j], .d_reversed_scale_note)
          Pval1_fast[j] <- random_summary$p
          Pval0_fast[j] <- brownian_summary$p
          MCSE_P_random[j] <- random_summary$mcse
          MCSE_P_Brownian[j] <- brownian_summary$mcse
        } else {
          notes[j] <- .append_d_note(notes[j], "normalized D exceeds floating-point range")
        }
      } else {
        denominator_note <- if (!is.finite(denom) || !is.finite(observed_j)) {
          "observed contrast or null mean is unavailable"
        } else {
          "random and Brownian null means are identical"
        }
        notes[j] <- .append_d_note(notes[j], denominator_note)
      }

      observed[j] <- observed_j
      state_tables[[j]] <- d$states_table
    }
  }

  status <- rep("failed", ncol(X0))
  status[is.finite(D_fast)] <- "ok"
  status[grepl("fewer than 2", notes, fixed = TRUE) %in% TRUE] <-
    "insufficient_data"
  status[grepl("trait contains non-finite|two states|single state|binary", notes,
               ignore.case = TRUE) %in% TRUE] <- "invalid_trait"
  partial <- is.finite(D_fast) &
    (nsim_successful_random < nsim_requested |
       nsim_successful_brownian < nsim_requested)
  status[partial %in% TRUE] <- "partial"

  out <- data.frame(
    trait = colnames(X0),
    D_fast = D_fast,
    Pval1_fast = if (test) Pval1_fast else NA_real_,
    Pval0_fast = if (test) Pval0_fast else NA_real_,
    P_random = if (test) Pval1_fast else NA_real_,
    P_Brownian = if (test) Pval0_fast else NA_real_,
    p_method = if (test) p_method else "none",
    MCSE_P_random = if (test) MCSE_P_random else NA_real_,
    MCSE_P_Brownian = if (test) MCSE_P_Brownian else NA_real_,
    nsim_requested = nsim_requested,
    nsim_successful_random = nsim_successful_random,
    nsim_successful_brownian = nsim_successful_brownian,
    nsim_failed_random = nsim_failed_random,
    nsim_failed_brownian = nsim_failed_brownian,
    observed = observed,
    mean_random = mean_random,
    mean_brownian = mean_brownian,
    n_species = n_species,
    n_removed_na = n_removed_na,
    matched_species = length(matched),
    removed_tree_tips = length(removed_tree),
    removed_data_rows = length(removed_data),
    status = status,
    note = notes,
    message = notes,
    stringsAsFactors = FALSE
  )
  if (store_null) {
    out$random_fast <- I(random_list)
    out$brownian_fast <- I(brownian_list)
  }

  attr(out, "match_report") <- list(
    original_tree_tips = ape::Ntip(tree),
    input_rows = nrow(X),
    matched_species = length(matched),
    removed_tree_tips = length(removed_tree),
    removed_data_rows = length(removed_data),
    tree_tips_removed = removed_tree,
    data_rows_removed = removed_data,
    analysis_metadata = analysis_metadata
  )
  attr(out, "analysis_metadata") <- analysis_metadata

  if (!vector_input) {
    object <- .decorate_fastphylosig_result(
      out, method = "D", vector_input = FALSE
    )
    attr(object, "analysis_metadata") <- analysis_metadata
    timing <- .runtime_close(runtime, success = TRUE)
    return(.attach_fast_signal_workflow(
      .runtime_attach(object, timing), "D", "fast_d"
    ))
  }

  object <- list(
    DEstimate = out$D_fast[[1]],
    Pval1 = out$Pval1_fast[[1]],
    Pval0 = out$Pval0_fast[[1]],
    P_random = out$P_random[[1]],
    P_Brownian = out$P_Brownian[[1]],
    p_method = out$p_method[[1]],
    MCSE_P_random = out$MCSE_P_random[[1]],
    MCSE_P_Brownian = out$MCSE_P_Brownian[[1]],
    Parameters = list(
      Observed = out$observed[[1]],
      MeanRandom = out$mean_random[[1]],
      MeanBrownian = out$mean_brownian[[1]]
    ),
    StatesTable = state_tables[[1]],
    binvar = out$trait[[1]],
    data = list(data.name = deparse(substitute(x)),
                phy.name = deparse(substitute(tree))),
    nPermut = nsim,
    nsim_requested = out$nsim_requested[[1]],
    nsim_successful_random = out$nsim_successful_random[[1]],
    nsim_successful_brownian = out$nsim_successful_brownian[[1]],
    nsim_failed_random = out$nsim_failed_random[[1]],
    nsim_failed_brownian = out$nsim_failed_brownian[[1]],
    status = out$status[[1]],
    note = out$note[[1]],
    message = out$message[[1]],
    rnd.bias = rnd.bias
  )
  if (store_null) {
    object$Permutations <- list(
      random = out$random_fast[[1]],
      brownian = out$brownian_fast[[1]]
    )
  }
  class(object) <- "phylo.d"
  attr(object, "match_report") <- attr(out, "match_report")
  attr(object, "analysis_metadata") <- analysis_metadata
  object <- .decorate_fastphylosig_result(
    object, method = "D", vector_input = TRUE
  )
  timing <- .runtime_close(runtime, success = TRUE)
  .attach_fast_signal_workflow(
    .runtime_attach(object, timing), "D", "fast_d"
  )
}

.binary_state <- function(x, canonical_states = FALSE) {
  if (any(is.infinite(x), na.rm = TRUE)) {
    return(list(error = "contains infinite values"))
  }
  x <- x[!is.na(x)]
  u <- unique(x)
  if (length(u) > 2) {
    return(list(error = "contains more than two states"))
  }
  if (length(u) < 2) {
    return(list(error = "contains a single state"))
  }
  # Keep the supplied labels in the output table. For automatic unweighted
  # simulation, orient the partition by counts and its first retained tip.
  x_factor <- droplevels(.trait_factor(x))
  states_table <- unclass(table(x_factor))
  values <- as.numeric(x_factor) - 1
  first <- 1L
  if (canonical_states && (states_table[[1L]] < states_table[[2L]] ||
      (states_table[[1L]] == states_table[[2L]] && values[[1L]] == 1))) {
    values <- 1 - values
    first <- 2L
  }
  prop_state1 <- states_table[[first]] / sum(states_table)
  names(values) <- names(x)
  list(
    values = values,
    states_table = states_table,
    prop_state1 = prop_state1,
    error = NULL
  )
}

.phylo_d_controlled_states <- function(states, tips, nsim, argument, cached = NULL) {
  if (is.null(states)) return(NULL)
  named <- .has_species_names(states)
  if (!is.null(cached) && nrow(cached) == length(tips) &&
      (!named || identical(rownames(cached), tips))) return(cached)
  states <- as.matrix(states)
  if (nrow(states) != length(tips) || ncol(states) != nsim) {
    stop(argument, " must be an n_species x nsim matrix.", call. = FALSE)
  }
  if (named && !identical(rownames(states), tips)) {
    labels <- rownames(states)
    idx <- match(tips, labels)
    if (anyNA(idx) || anyDuplicated(labels)) {
      stop(argument, " row names must uniquely match the retained species.", call. = FALSE)
    }
    states <- states[idx, , drop = FALSE]
  }
  if (is.complex(states)) {
    stop(argument, " must contain only finite real values.", call. = FALSE)
  }
  storage.mode(states) <- "double"
  if (any(!is.finite(states))) {
    stop(argument, " must contain only finite values.", call. = FALSE)
  }
  states
}

.d_random_allocations <- function(ds, nsim, supplied) {
  if (!is.null(supplied$random)) return(supplied$random)
  if (!is.null(supplied$permutation)) {
    return(matrix(ds[supplied$permutation], nrow = length(ds), ncol = nsim))
  }
  if (!is.null(supplied$log_bias)) {
    # Independent exponential clocks give the same successive sampling law.
    # Ordering log times avoids losing tiny weights after a large weight is
    # removed. Like a full weighted sample, each draw uses length(ds) uniforms.
    return(replicate(nsim, {
      log_times <- log(-log(stats::runif(length(ds)))) - supplied$log_bias
      ds[order(log_times, method = "radix")]
    }))
  }
  replicate(nsim, sample(ds, prob = supplied$bias))
}

.d_prepare_null_inputs <- function(groups, data, invalid, nsim, bias,
                                   permutations, random_states, brownian_states, exact) {
  # Validate all inputs before the first draw and align each supplied matrix
  # once. Masks with the same size share unnamed inputs.
  inputs <- vector("list", length(groups))
  random <- brownian <- permutation <- NULL
  for (i in seq_along(groups)) {
    group <- groups[[i]]
    if (!group$kernel_ready) next
    cols <- group$columns[!invalid[group$columns]]
    binary <- vapply(cols, function(j) {
      x <- data[[j]][group$keep]
      length(unique(x[!is.na(x)])) == 2L
    }, logical(1L))
    if (!any(binary)) next
    if (nsim > (.Machine$integer.max - 1L) %/% 2L) {
      stop("nsim is too large for the combined D null-state matrix.", call. = FALSE)
    }

    tips <- group$group$d_tree$tip.label
    if (!is.null(permutations)) {
      if (is.null(permutation)) {
        permutation <- t(.permutation_matrix(permutations, n = length(tips), nsim = nsim))
      } else if (nrow(permutation) != length(tips)) {
        stop("permutations must have one column per retained species.", call. = FALSE)
      }
    }
    brownian <- .phylo_d_controlled_states(brownian_states, tips, nsim, "brownian_states", brownian)
    random <- .phylo_d_controlled_states(random_states, tips, nsim, "random_states", random)
    supplied <- list(
      bias = if (!is.null(bias)) as.numeric(bias[tips]) else NULL,
      brownian = brownian, random = random, permutation = permutation
    )
    if (any(!is.finite(supplied$bias) | supplied$bias <= 0)) {
      stop("rnd.bias must be finite and positive for each retained species.", call. = FALSE)
    }
    if (!is.null(supplied$bias)) {
      weights <- supplied$bias
      total <- sum(weights)
      roundoff <- length(weights) * .Machine$double.eps
      # sample() sums in double precision. Leave room for the rounding of
      # sequential additions even when sum() itself returns a finite value.
      if (total >= .Machine$double.xmax / (1 + roundoff)) {
        supplied$bias <- weights / max(weights)
        total <- sum(supplied$bias)
      }
      # A tiny normalized weight can be lost in the accumulated rounding of
      # the remaining mass. Preserve the original weights for this case.
      if (min(supplied$bias) / total <= roundoff) {
        supplied$log_bias <- log(weights)
        supplied$bias <- NULL
      }
    }
    if (exact) {
      for (j in cols[binary]) {
        ds <- .binary_state(data[tips, j])$values
        .d_check_exact_allocations(.d_random_allocations(ds, nsim, supplied), ds)
      }
    }
    inputs[[i]] <- supplied
  }
  inputs
}

.phylo_d_brownian_states <- function(tree, nsim, prop_state1) {
  n <- length(tree$tip.label)
  phy <- ape::reorder.phylo(tree, "cladewise")
  edge <- matrix(as.integer(phy$edge), ncol = 2)
  brownian_tree_threshold_cpp(
    edge = edge,
    edge_length = as.numeric(phy$edge.length),
    n_tip = n,
    nsim = nsim,
    prop_state1 = prop_state1
  )
}

.d_check_exact_allocations <- function(states, observed) {
  count <- sum(observed)
  combinations <- choose(length(observed), count)
  complete <- is.finite(combinations) && round(combinations) == ncol(states) &&
    all(states == 0 | states == 1) && all(colSums(states) == count) &&
    !anyDuplicated(states, MARGIN = 2L)
  if (!complete) {
    stop("Exact D testing requires every distinct allocation at the observed prevalence exactly once.",
         call. = FALSE)
  }
}

.d_tail_count <- function(values, observed, direction, inclusive) {
  values <- values[is.finite(values)]
  if (!is.finite(observed)) return(NA_integer_)
  distance <- if (direction == "less") values - observed else observed - values
  if (!inclusive) return(sum(distance < 0))
  scale <- pmax(abs(values), abs(observed))
  tie <- 8 * pmax(.Machine$double.eps * scale,
                  .Machine$double.xmin * .Machine$double.eps)
  sum(distance <= tie)
}

.d_tail_probability <- function(count, nsim, tail) {
  fraction <- count / nsim
  p <- if (tail == "monte_carlo") (count + 1) / (nsim + 1) else fraction
  mcse <- if (tail == "exact") 0 else sqrt(fraction * (1 - fraction) / nsim)
  if (tail == "monte_carlo") mcse <- mcse * (nsim / (nsim + 1))
  list(p = p, mcse = mcse)
}

.d_null_summary <- function(values, observed, direction = c("less", "greater"),
                            tail = "legacy") {
  direction <- match.arg(direction)
  values <- as.numeric(values)
  finite <- is.finite(values)
  n_successful <- sum(finite)
  n_failed <- length(values) - n_successful
  if (n_successful < 1L || !is.finite(observed)) {
    note <- if (n_failed > 0L) {
      sprintf("%s null has %d non-finite simulation(s); no successful draws",
              if (direction == "less") "random" else "Brownian", n_failed)
    } else {
      sprintf("%s null has no successful finite simulations",
              if (direction == "less") "random" else "Brownian")
    }
    return(list(mean = NA_real_, p = NA_real_, mcse = NA_real_,
                n_successful = n_successful, n_failed = n_failed,
                note = note))
  }

  extreme <- .d_tail_count(values, observed, direction, tail != "legacy")
  probability <- .d_tail_probability(extreme, n_successful, tail)
  note <- character()
  if (n_failed > 0L) {
    label <- if (direction == "less") "random" else "Brownian"
    if (tail == "legacy") {
      note <- sprintf("%s null excluded %d non-finite simulation(s) from P and MCSE", label, n_failed)
    } else {
      probability <- list(p = NA_real_, mcse = NA_real_)
      note <- sprintf("%s null has %d non-finite simulation(s); P and MCSE unavailable", label, n_failed)
    }
  }
  c(list(mean = mean(values[finite]), n_successful = n_successful,
         n_failed = n_failed, note = note), probability)
}

# Summary path for the streaming kernel when null vectors are deliberately not
# retained.  The kernel reports online mean/tail summaries and guarantees
# finite generated draws after validating the tree and observed states.  If a
# future kernel reports a non-finite summary, mark all draws unsuccessful
# rather than inventing a P value.
.d_stream_summary <- function(mean_value, p_value, nsim, label, tail = "legacy",
                              inclusive = NULL) {
  ok <- is.finite(mean_value) && is.finite(p_value) &&
    p_value >= 0 && p_value <= 1
  if (!ok) {
    return(list(mean = NA_real_, p = NA_real_, mcse = NA_real_,
                n_successful = 0L, n_failed = as.integer(nsim),
                note = sprintf(
                  "%s streaming null returned a non-finite or invalid summary",
                  label)))
  }
  probability <- if (tail == "legacy") {
    list(p = as.numeric(p_value), mcse = sqrt(p_value * (1 - p_value) / nsim))
  } else .d_tail_probability(inclusive, nsim, tail)
  c(list(mean = as.numeric(mean_value), n_successful = as.integer(nsim),
         n_failed = 0L, note = character()), probability)
}

.append_d_note <- function(existing, new_note) {
  if (length(new_note) == 0L || is.na(new_note) || !nzchar(new_note)) {
    return(existing)
  }
  if (is.na(existing) || !nzchar(existing)) new_note else {
    paste(existing, new_note, sep = "; ")
  }
}

.d_reversed_scale_note <- paste(
  "The Brownian null mean exceeds the random null mean.",
  "Smaller D values correspond to larger contrasts."
)
