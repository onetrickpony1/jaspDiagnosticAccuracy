context("Bayesian ROC Curve: the interweaving move for the location (on under perfect separation, decision S1)")

# Tests of .rocBayesInterweaveStep (roadmap 0.2.0, "Separated data"; decision Q4's rule for extra moves: a move must
# leave the posterior invariant, checked in one step from exact draws). The exact draws come from rejection sampling
# of the generating model, not from the module's sampler.

iwFn <- function(name) utils::getFromNamespace(name, "jaspDiagnosticAccuracy")
iwStep       <- iwFn(".rocBayesInterweaveStep")
iwTies       <- iwFn(".rocBayesTieStructure")
iwSampler    <- iwFn(".rocBayesSampler")
iwBnSampler  <- iwFn(".rocBayesBinormalSampler")

# Exact draws of (theta, z) given g and sigma: theta ~ N(0, g kappa^2), z ~ N(eps theta / 2, s^2), kept when z follows
# the observed weak order.
iwExact <- function(nDraw, ties, g, sigma = 1) {
  kappa2 <- (1 + sigma^2) / 2
  out <- matrix(numeric(0), 0, ties$N + 1)
  while (nrow(out) < nDraw) {
    B <- 50000
    th <- stats::rnorm(B, 0, sqrt(g * kappa2))
    Z <- matrix(stats::rnorm(B * ties$N), B) * rep(ifelse(ties$isCase, sigma, 1), each = B) + outer(th, ties$eps / 2)
    ok <- rep(TRUE, B)
    for (k in seq_len(ties$K - 1))
      ok <- ok & apply(Z[, ties$group == k, drop = FALSE], 1, max) < apply(Z[, ties$group == k + 1, drop = FALSE], 1, min)
    out <- rbind(out, cbind(th, Z)[ok, , drop = FALSE])
  }
  list(draws = out[seq_len(nDraw), , drop = FALSE], kappa2 = kappa2)
}

iwOneStep <- function(draws, ties, g, kappa2) {
  t(apply(draws, 1, function(x) {
    st <- iwStep(x[-1], x[1], sqrt(g * kappa2), ties$eps / 2, ties$isCase, ties$group, ties$ends, ties$starts)
    c(st$theta, st$z)
  }))
}

test_that("one step keeps the residuals and the order, and stays inside the bounds", {
  ties <- iwTies(c(2, 4, 6, 6), c(1, 3, 6, 7))
  set.seed(5)
  e <- iwExact(200, ties, 2)
  moved <- iwOneStep(e$draws, ties, 2, e$kappa2)
  halfEps <- ties$eps / 2
  for (i in seq_len(nrow(moved))) {
    expect_equal(moved[i, -1] - halfEps * moved[i, 1], e$draws[i, -1] - halfEps * e$draws[i, 1], tolerance = 1e-12)
    z <- moved[i, -1]
    for (k in seq_len(ties$K - 1))
      expect_lt(max(z[ties$group == k]), min(z[ties$group == k + 1]))
  }
})

test_that("one step from exact draws leaves the law of theta and of every latent value unchanged (KS)", {
  settings <- list(list(cases = 4:6, controls = 1:3, g = 4, sigma = 1),        # separated
                   list(cases = c(2, 3, 3), controls = c(1, 2, 3), g = 2, sigma = 1),  # ties across the classes
                   list(cases = 4:6, controls = 1:3, g = 3, sigma = 2))        # separated, binormal scale
  for (st in settings) {
    ties <- iwTies(st$cases, st$controls)
    set.seed(11)
    e <- iwExact(4000, ties, st$g, st$sigma)
    fresh <- iwExact(4000, ties, st$g, st$sigma)$draws
    moved <- iwOneStep(e$draws, ties, st$g, e$kappa2)
    p <- vapply(seq_len(ncol(moved)), function(j) suppressWarnings(stats::ks.test(moved[, j], fresh[, j])$p.value), 0)
    expect_gt(min(p) * length(p), 0.001)
    # The step moves theta (it is not the identity).
    expect_gt(mean(moved[, 1] != e$draws[, 1]), 0.9)
  }
})

test_that("with sigma fixed at 1 the binormal sampler with the move gives the main sampler's draws with the move", {
  cases <- c(3.1, 4.2, 5.5, 6.0, 2.2)
  controls <- c(1.0, 2.5, 0.3, 1.7, 2.9, 0.8)
  set.seed(4)
  a <- iwSampler(cases, controls, 0.707, 300, move = "interweave")
  set.seed(4)
  b <- iwBnSampler(cases, controls, 0.707, 300, fixSigma = TRUE, move = "interweave")
  expect_identical(b$delta, a$delta)
  expect_identical(b$d, a$d)
})

test_that("by default both samplers choose the move from the data (decision S1; see test-rocCurveBayesian-hardening.R)", {
  expect_identical(iwFn(".rocBayesMove"), "auto")
  expect_identical(iwFn(".rocBayesBinormalMove"), "auto")
})
