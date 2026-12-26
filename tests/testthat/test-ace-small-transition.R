test_that("ACE retains small transition probabilities in ER and multistate ARD", {
  phy <- ape::reorder.phylo(
    ape::read.tree(text = "((a:1,b:3):2,((c:2,d:5):1,e:4):1);"), "postorder"
  )
  n <- length(phy$tip.label)
  observed <- seq_len(n)
  interior <- seq.int(n + 1L, n + phy$Nnode)
  assignments <- as.matrix(expand.grid(rep(list(seq_len(n)), phy$Nnode)))
  states <- cbind(matrix(rep(observed, each = nrow(assignments)), ncol = n), assignments)
  set.seed(5483L)
  seed <- .Random.seed

  for (model in c("ER", "ARD")) {
    destination <- if (model == "ER") rep(.1, n) else c(.25, .8, .4, .2, 1e-10)
    index <- .fast_ace_rate_index(model, n)$rate_index
    rates <- numeric(max(index))
    q <- matrix(rep(destination, each = n), n)
    rates[index[index > 0L]] <- q[index > 0L]
    lengths <- phy$edge.length
    if (model == "ER") lengths <- lengths * 1e-14
    else lengths[seq_len(2L)] <- lengths[seq_len(2L)] * 1e-10

    # Row i of Q has rate destination[j] for each j != i. Hence
    # P(t) = e^(-sum(destination)t) I + (1 - e^(-sum(destination)t)) 1 pi'.
    total <- sum(destination)
    prior <- matrix(rep(destination / total, each = n), n)
    probability <- rep(1, nrow(states))
    for (row in seq_len(nrow(phy$edge))) {
      edge <- phy$edge[row, ]
      intensity <- -total * lengths[row]
      transition <- diag(exp(intensity), n) - expm1(intensity) * prior
      probability <- probability * transition[states[, edge, drop = FALSE]]
    }
    expected <- vapply(interior, function(node) {
      vapply(seq_len(n), function(s) sum(probability[states[, node] == s]),
             numeric(1L))
    }, numeric(n))
    expected <- t(expected) / sum(probability)
    ptr <- fast_ace_fit_prepare_cpp(phy$edge, lengths, observed, index, 1L)
    fit <- tryCatch(fast_ace_fit_liks_cpp(ptr, rates),
                    finally = fast_ace_fit_release_cpp(ptr))
    expect_equal(fit$deviance, -2 * log(sum(probability)), tolerance = 1e-12)
    expect_equal(fit$lik.anc, expected, tolerance = 1e-12)
  }
  expect_identical(.Random.seed, seed)
})

test_that("ACE retains rare transitions between groups of fast states", {
  phy <- ape::reorder.phylo(
    ape::read.tree(text = "((a:.1,b:.3):.5,(c:.2,d:1):.8);"), "postorder"
  )
  observed <- c(1L, 3L, 2L, 4L)
  ancestral <- as.matrix(expand.grid(rep(list(seq_len(4L)), phy$Nnode)))
  states <- cbind(matrix(rep(observed, each = nrow(ancestral)), ncol = 4L), ancestral)
  index <- .fast_ace_rate_index("ARD", 4L)$rate_index
  set.seed(397L)
  seed <- .Random.seed

  generator <- function(a, b) rbind(c(-a, a), c(b, -b))
  two_states <- function(a, b, time) {
    jump <- (c(a, b) / (a + b)) * -expm1(-(a + b) * time)
    rbind(c(1 - jump[1L], jump[1L]), c(jump[2L], 1 - jump[2L]))
  }
  check_grouped <- function(rate, fast, unit, tolerance) {
    lengths <- phy$edge.length * unit
    ptr <- fast_ace_fit_prepare_cpp(phy$edge, lengths, observed, index, 1L)
    on.exit(fast_ace_fit_release_cpp(ptr))
    # A state comprises two independent binary components. The first component
    # switches groups rarely, and the second moves quickly within its group.
    Q <- kronecker(generator(rate, 2 * rate), diag(2L)) +
      kronecker(diag(2L), generator(fast[1L], fast[2L]))
    rates <- numeric(max(index))
    rates[index[index > 0L]] <- Q[index > 0L]
    mass <- rep(1, nrow(states))
    for (e in seq_len(nrow(phy$edge))) {
      time <- lengths[[e]]
      P <- kronecker(two_states(rate, 2 * rate, time), two_states(fast[1L], fast[2L], time))
      mass <- mass * P[states[, phy$edge[e, ], drop = FALSE]]
    }
    expected <- t(vapply(4L + seq_len(phy$Nnode), function(node) {
      vapply(seq_len(4L), function(state) sum(mass[states[, node] == state]), numeric(1L))
    }, numeric(4L))) / sum(mass)
    lik <- fast_ace_fit_liks_cpp(ptr, rates)
    expect_equal(lik$deviance, -2 * log(sum(mass)), tolerance = tolerance)
    expect_equal(lik$lik.anc, expected, tolerance = tolerance)
  }
  for (rate in c(1e-12, 1e-20, 1e-35)) {
    check_grouped(rate, c(.5, .7), 1, 1e-12)
  }
  # Even when the slow-to-fast ratio underflows, its exposure along a long
  # branch remains finite and the group transitions affect the likelihood.
  for (rate in c(1e-280, 1e-290, 1e-300, 1e-310)) {
    check_grouped(rate, c(1e40, 1.5e40), 1e300, 1e-9)
  }
  expect_identical(.Random.seed, seed)
})

test_that("ACE retains short-branch probabilities that require several jumps", {
  k <- 8L
  tree <- ape::reorder.phylo(ape::stree(k, "balanced"), "postorder")
  tree$edge.length <- seq(.001, .003, length.out = nrow(tree$edge))
  states <- c(1L, 5L, 2L, 6L, 3L, 7L, 4L, 8L)
  index <- .fast_ace_rate_index("ARD", k)$rate_index
  rates <- numeric(max(index))
  rates[index[cbind(seq_len(k), c(seq.int(2L, k), 1L))]] <- 1
  ptr <- fast_ace_fit_prepare_cpp(tree$edge, tree$edge.length, states, index, 1L)
  on.exit(fast_ace_fit_release_cpp(ptr))

  # A rate-1 Poisson process advances deterministically around the cycle.
  distance <- outer(seq_len(k), seq_len(k), function(i, j) (j - i) %% k)
  transition <- lapply(tree$edge.length, function(t) {
    P <- matrix(0, k, k)
    for (jump in 0:31) {
      hit <- distance == jump %% k
      P[hit] <- P[hit] + stats::dpois(jump, t)
    }
    P
  })
  inside <- matrix(1, k + tree$Nnode, k)
  inside[seq_len(k), ] <- 1L * outer(states, seq_len(k), `==`)
  for (row in seq_len(nrow(tree$edge))) {
    a <- tree$edge[row, 1L]
    child <- tree$edge[row, 2L]
    inside[a, ] <- inside[a, ] * drop(transition[[row]] %*% inside[child, ])
  }
  root <- inside[k + 1L, ]
  lik <- fast_ace_fit_liks_cpp(ptr, rates)
  expect_equal(lik$deviance, -2 * log(sum(root)), tolerance = 1e-12)
  expect_equal(lik$lik.anc[1L, ], root / sum(root), tolerance = 1e-12)
})

test_that("ACE recovers the multistate likelihood when short-branch products underflow", {
  set.seed(351L)
  seed <- .Random.seed
  check_cycle <- function(observed, shape, unit) {
    k <- length(observed)
    tree <- ape::reorder.phylo(ape::stree(k, shape), "postorder")
    tree$edge.length <- seq(.4, 1, length.out = nrow(tree$edge)) * unit
    index <- .fast_ace_rate_index("ARD", k)$rate_index
    rates <- numeric(max(index))
    rates[index[cbind(seq_len(k), c(seq.int(2L, k), 1L))]] <- 1
    # The leading Poisson mass gives each cycle transition to working
    # precision. An alternative path needs at least four additional jumps.
    distance <- outer(seq_len(k), seq_len(k), function(i, j) (j - i) %% k)
    ancestors <- as.matrix(expand.grid(rep(list(seq_len(k)), tree$Nnode)))
    assignments <- cbind(matrix(rep(observed, each = nrow(ancestors)), ncol = k), ancestors)
    log_mass <- numeric(nrow(assignments))
    for (e in seq_len(nrow(tree$edge))) {
      d <- distance[assignments[, tree$edge[e, ], drop = FALSE]]
      time <- tree$edge.length[e]
      log_mass <- log_mass + d * log(time) - lgamma(d + 1) - time
    }
    max_mass <- max(log_mass)
    scaled <- exp(log_mass - max_mass)
    expected <- t(vapply(seq_len(tree$Nnode), function(node)
      vapply(seq_len(k), function(state) sum(scaled[ancestors[, node] == state]), 0.0),
      numeric(k))) / sum(scaled)
    ptr <- fast_ace_fit_prepare_cpp(tree$edge, tree$edge.length, observed, index, 1L)
    on.exit(fast_ace_fit_release_cpp(ptr))
    dev <- fast_ace_fit_deviance_cpp(ptr, rates)
    fit <- fast_ace_fit_liks_cpp(ptr, rates)
    expect_equal(dev, -2 * (max_mass + log(sum(scaled))), tolerance = 1e-12)
    expect_identical(fit$deviance, dev)
    expect_equal(fit$lik.anc, expected, tolerance = 1e-10)
  }
  check_cycle(c(1L, 3L, 2L, 4L), "balanced", 1e-190)
  # Some states underflow in this crown although the pruning scales stay
  # positive, so restarting only after an invalid total would miss the error.
  check_cycle(c(1L, 4L, 3L, 5L, 2L), "left", 1e-120)
  expect_identical(.Random.seed, seed)
})


test_that("three-state ACE retains rare group transitions over extreme exposure", {
  phy <- ape::reorder.phylo(ape::read.tree(text =
    "((a:.2,b:.4):.3,(c:.7,d:.5):.6);"), "postorder")
  observed <- c(1L, 2L, 3L, 3L)
  index <- .fast_ace_rate_index("ARD", 3L)$rate_index
  f1 <- 1e40; f2 <- 1.5e40; a <- 1e-300; b <- 2e-300
  pi <- c(f2, f1) / (f1 + f2)
  Q <- rbind(c(-f1 - a, f1, a), c(f2, -f2 - a, a),
             c(b * pi[1L], b * pi[2L], -b))
  rates <- numeric(max(index)); rates[index[index > 0L]] <- Q[index > 0L]
  lengths <- phy$edge.length * 1e300
  ancestors <- as.matrix(expand.grid(rep(list(seq_len(3L)), phy$Nnode)))
  states <- cbind(matrix(rep(observed, each = nrow(ancestors)), ncol = 4L), ancestors)
  mass <- rep(1, nrow(states))
  for (e in seq_len(nrow(phy$edge))) {
    # Group {1,2} and state 3 form a two-state process. Inside the fast
    # group, the residual mixing term exp(-(a+f1+f2)*t) is negligible.
    jump <- (c(a, b) / (a + b)) * -expm1(-(a + b) * lengths[e])
    P <- rbind(c((1 - jump[1L]) * pi, jump[1L]),
               c((1 - jump[1L]) * pi, jump[1L]),
               c(jump[2L] * pi, 1 - jump[2L]))
    mass <- mass * P[states[, phy$edge[e, ], drop = FALSE]]
  }
  ptr <- fast_ace_fit_prepare_cpp(phy$edge, lengths, observed, index, 1L)
  fit <- tryCatch(fast_ace_fit_liks_cpp(ptr, rates),
                  finally = fast_ace_fit_release_cpp(ptr))
  expect_equal(fit$deviance, -2 * log(sum(mass)), tolerance = 1e-8)
  expected <- t(vapply(4L + seq_len(phy$Nnode), function(node) {
    vapply(seq_len(3L), function(state) sum(mass[states[, node] == state]), numeric(1L))
  }, numeric(3L))) / sum(mass)
  expect_equal(fit$lik.anc, expected, tolerance = 1e-8)
})
