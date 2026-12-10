.with_review_plot_device <- function(code) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(code)
}

test_that("K scalar and ridge plots accept explicit graphics limits", {
  set.seed(91)
  tree <- ape::rtree(12)
  x <- stats::setNames(stats::rnorm(12), tree$tip.label)
  fits <- list(
    fast_k(tree, x, test = TRUE, nsim = 20, return_sim = TRUE,
           progress = FALSE),
    fast_k(tree, cbind(a = x, b = rev(x)), test = TRUE, nsim = 20,
           return_sim = TRUE, progress = FALSE)
  )
  .with_review_plot_device({
    for (fit in fits) {
      baseline <- plot_signal(fit)
      expect_silent(actual <- plot_signal(
        fit, xlim = c(0, 5), ylim = c(0, 4), lwd = 3,
        xaxs = "i", yaxs = "i"
      ))
      expect_equal(graphics::par("usr"), c(0, 5, 0, 4))
      expect_equal(actual, baseline)
    }
  })
})

test_that("Delta ridges keep finite axes for extreme stored signal values", {
  for (multiplier in c(1e308, 1e-310)) {
    simulations <- c(0.5, 0.8, 1, 1.2, 1.6) * multiplier
    scalar <- structure(list(delta = multiplier, P = 0.4,
      sim.delta = simulations), class = "phylo_delta")
    batch <- data.frame(trait = c("a", "b"),
      Delta_fast = c(1, 0.7) * multiplier, P_fast = c(0.4, 0.8))
    batch$sim.Delta_fast <- I(list(simulations, simulations * 0.8))

    .with_review_plot_device({
      for (fit in list(scalar, batch)) {
        baseline <- if (is.data.frame(fit)) fit$Delta_fast else fit$delta
        limits <- c(0, max(simulations))
        expect_silent(actual <- plot_signal(fit, label = "all", xlim = limits,
          xaxs = "i"))
        expect_true(all(is.finite(graphics::par("usr"))))
        expect_equal(graphics::par("usr")[1:2], limits / actual$plot_signal_unit)
        expect_identical(actual$estimate, baseline)
        expect_identical(actual$sim[[1L]], simulations)
        expect_true(all(actual$n_sim == length(simulations)))
      }
    })
  }

  .with_review_plot_device({
    for (configuration in list(
      list(delta = 1.7e308, sim.delta = c(0.5, 1, 1.4)),
      list(delta = 1.7e308, sim.delta = rep(1, 3L)),
      list(delta = 1, sim.delta = c(0.5, 1, 1.4) * 1e-310),
      list(delta = 1e150, sim.delta = c(0, 0, 0, 0, 1e290)),
      list(delta = 1e150, sim.delta = rep(1e150, 3L)),
      list(delta = 1, sim.delta = 1 + (0:2) * .Machine$double.eps)
    )) {
      fit <- structure(c(configuration, list(P = 0.25)), class = "phylo_delta")
      expect_silent(actual <- plot_signal(fit))
      expect_true(all(is.finite(graphics::par("usr"))))
      expect_true(diff(graphics::par("usr")[1:2]) > 0)
      expect_identical(actual$sim[[1L]], fit$sim.delta)
      expect_identical(actual$p_value, fit$P)
    }
  })
})

test_that("a compressed null has unit mass on the display grid", {
  x <- (1:3) * 1e-50
  limits <- c(-0.05, 1.05)
  density <- fastphylosig:::.plot_signal_density(x, limits, unit = 1)
  n <- length(density$x)
  area <- sum(diff(density$x) * (density$y[-1L] + density$y[-n]) / 2)
  expect_equal(area, 1, tolerance = 0.02)

  fit <- structure(list(delta = 1, sim.delta = x, P = 0.25), class = "phylo_delta")
  .with_review_plot_device({
    expect_silent(plotted <- plot_signal(fit))
    expect_identical(plotted$sim[[1L]], x)
    expect_identical(plotted$p_value, fit$P)
  })
})

test_that("D overlay and single-null plots accept graphics overrides", {
  set.seed(92)
  tree <- ape::rtree(24)
  x <- stats::setNames(rep(0:1, 12), tree$tip.label)
  fit <- fast_d(tree, x, nsim = 50, return_sim = TRUE, progress = FALSE)
  .with_review_plot_device({
    for (null in c("auto", "random", "brownian")) {
      baseline <- plot_signal(fit, null = null)
      expect_silent(actual <- plot_signal(
        fit, null = null, xlim = c(-4, 4), ylim = c(0, 4), lwd = 3,
        xaxs = "i", yaxs = "i"
      ))
      expect_equal(graphics::par("usr"), c(-4, 4, 0, 4))
      expect_equal(actual, baseline)
    }
  })
})

test_that("a single-trait D overlay labels the custom P value separately", {
  fit <- data.frame(trait = "x", D_fast = .5, observed = 3, mean_random = 4,
    mean_brownian = 2, Pval0_fast = .2, Pval1_fast = .1, adjusted_P = .031)
  fit$random_fast <- I(list(c(3.7, 4.1, 4.2)))
  fit$brownian_fast <- I(list(c(1.8, 2, 2.2)))
  .with_review_plot_device({
    plotted <- plot_signal(fit, p_col = "adjusted_P")
    expect_identical(plotted$p_value, .031)
    expect_identical(plotted$P_custom_display, "adjusted_P = 0.031")
    expect_identical(plotted$P_random_display, "0.1")
    expect_identical(plotted$P_Brownian_display, "0.2")
    expect_null(plot_signal(fit, p_col = "Pval0_fast")$P_custom_display)
  })
})

test_that("a large finite D can be shown alongside compressed null densities", {
  tree <- ape::stree(8L, "balanced")
  tree$edge.length <- rep(1, nrow(tree$edge))
  x <- stats::setNames(rep(0:1, 4L), tree$tip.label)
  random <- matrix(x * 7.5e-309, nrow = 8L, ncol = 3L)
  brownian <- matrix(rep(c(rep(0, 4L), rep(7.5e-309, 4L)), 3L), nrow = 8L)
  fit <- fast_d(tree, x, nsim = 3L, random_states = random,
    brownian_states = brownian, return_sim = TRUE, progress = FALSE)
  expect_true(is.finite(fit$DEstimate) && fit$DEstimate > 1e308)
  .with_review_plot_device({
    for (null in c("auto", "random", "brownian")) {
      limits <- c(0, .Machine$double.xmax)
      expect_silent(actual <- plot_signal(fit, null = null,
        xlim = limits, xaxs = "i"))
      expect_true(all(is.finite(graphics::par("usr"))))
      expect_equal(graphics::par("usr")[1:2], limits / actual$plot_signal_unit)
      expect_identical(actual$estimate, fit$DEstimate)
      expect_equal(actual$n_sim, 3L)
    }
  })
})

test_that("lambda profile and summaries accept graphics overrides", {
  set.seed(93)
  tree <- ape::rtree(12)
  x <- stats::setNames(stats::rnorm(12), tree$tip.label)
  fits <- list(
    fast_lambda(tree, x, test = TRUE, progress = FALSE),
    fast_lambda(tree, x, test = TRUE, lambda_profile = FALSE,
                progress = FALSE),
    fast_lambda(tree, cbind(a = x, b = rev(x)), test = TRUE,
                progress = FALSE)
  )
  .with_review_plot_device({
    for (fit in fits) {
      baseline <- plot_signal(fit)
      expect_silent(actual <- plot_signal(
        fit, xlim = c(-1, 2), ylim = c(-50, 5), lwd = 3,
        xaxs = "i", yaxs = "i"
      ))
      expect_equal(graphics::par("usr"), c(-1, 2, -50, 5))
      expect_equal(actual, baseline)
    }
  })
})


test_that("graphics defaults merge without hiding duplicate caller arguments", {
  capture <- function(x, lwd = 1) list(x = x, lwd = lwd)
  plot_call <- fastphylosig:::.signal_plot_call
  expect_identical(plot_call(capture, list(x = 1, lwd = 2)),
                   list(x = 1, lwd = 2))
  expect_identical(plot_call(capture, list(x = 1, lwd = 2), lwd = 3),
                   list(x = 1, lwd = 3))
  expect_error(plot_call(capture, list(x = 1, lwd = 2), lwd = 3, lwd = 4),
               "matched by multiple actual arguments")
})

test_that("plot_signal reads probability labels rather than factor codes", {
  fit <- data.frame(trait = c("a", "b"), K_fast = c(1, 2),
                    adjusted = factor(c("0.02", "0.3")))
  fit$sim.K_fast <- I(list(c(0.3, 1, 1.4), c(1, 1.5, 2)))
  .with_review_plot_device({
    expect_identical(plot_signal(fit, p_col = "adjusted")$p_value, c(0.02, 0.3))
    expect_error(plot_signal(fit, p_col = "adjsuted"), "does not name a result column")
    expect_error(plot_signal(fit, p_col = character()), "single P-value column")
    expect_error(plot_signal(fit[FALSE, , drop = FALSE]), "at least one result row")
    fit$adjusted <- factor(c("0.02", "<0.5"))
    expect_error(plot_signal(fit, p_col = "adjusted"), "between 0 and 1")
  })
})

test_that("lambda profiles and LR summaries plot extremely large finite estimates", {
  tree <- ape::stree(8L, "balanced")
  internal <- 2.8e-309
  tree$edge.length <- ifelse(tree$edge[, 2L] <= 8L, 1, internal)
  x <- stats::setNames(c(0, .1, 0, .1, 4, 4.2, 4, 4.2), tree$tip.label)
  full <- fast_lambda(tree, x, test = TRUE, lambda_profile_points = 11L, progress = FALSE)
  lean <- fast_lambda(tree, x, test = TRUE, lambda_profile = FALSE, progress = FALSE)
  expect_true(is.finite(full$lambda) && full$lambda > 1e308)
  expect_identical(full$lambda, lean$lambda)
  expect_identical(full$LR, lean$LR)
  expect_true(all(is.finite(full$lambda_profile$lambda)))
  grid <- full$lambda_profile$lambda / max(full$lambda_profile$lambda)
  expect_true(any(abs(grid - 0.3) < 1e-14))

  .with_review_plot_device({
    limits <- c(0, 1.79e308)
    for (fit in list(full, lean)) {
      expect_silent(visible <- plot_signal(fit, xlim = limits, xaxs = "i"))
      expect_identical(visible$estimate, fit$lambda)
      expect_true(all(is.finite(graphics::par("usr"))))
      expect_equal(graphics::par("usr")[1:2], limits / visible$plot_lambda_unit)
    }
    expect_silent(draw <- plot_signal(full))
    expect_identical(draw$profile[[1L]], full$lambda_profile)
  })
})
