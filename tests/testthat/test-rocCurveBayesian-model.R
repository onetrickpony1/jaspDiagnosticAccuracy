context("Bayesian ROC Curve: the latent normal model")

# Unit tests of the model core in R/rocCurveBayesian-sampler.R (dev/interface.md, "The model: latent normal
# rank-sum model"). Every expected value is a closed form, a known identity, a symmetry or invariance, a prior-only
# limit, a one-dimensional integral computed here with stats::integrate, or the posterior package's own function on
# the same draws. None is the module's own output. The exact quadrature for larger data sets is in dev/validation/.
#
# Monte Carlo results are checked within 4 MCSE, with a fixed seed.

bayesFn <- function(name) utils::getFromNamespace(name, "jaspDiagnosticAccuracy")
rtnorm         <- bayesFn(".rocBayesRtnorm")
fitModel       <- bayesFn(".rocBayesFitModel")
bayesFactors   <- bayesFn(".rocBayesBayesFactors")
bfFlags        <- bayesFn(".rocBayesBfFlags")
bfValue        <- bayesFn(".rocBayesBfValue")
quantileDelta  <- bayesFn(".rocBayesQuantile")
cdfDelta       <- bayesFn(".rocBayesCdf")
postSummary    <- bayesFn(".rocBayesPosteriorSummary")
convergence    <- bayesFn(".rocBayesConvergence")
markerRow      <- bayesFn(".rocBayesMarkerRow")
faddeevaRe     <- bayesFn(".rocBayesFaddeevaRe")
cfTerms        <- bayesFn(".rocBayesCfTerms")
logVoigt       <- bayesFn(".rocBayesLogVoigt")
sideLogOdds    <- bayesFn(".rocBayesSideLogOdds")
sideLogOddsInt <- bayesFn(".rocBayesSideLogOddsInterpolated")
robustness     <- bayesFn(".rocBayesRobustness")
robustnessGrid <- bayesFn(".rocBayesRobustnessGrid")
mcseMean       <- bayesFn(".rocBayesMcseMean")
rhat           <- bayesFn(".rocBayesRhat")
essBasic       <- bayesFn(".rocBayesEssBasic")
essBulk        <- bayesFn(".rocBayesEssBulk")
essTail        <- bayesFn(".rocBayesEssTail")
paretoKhat     <- bayesFn(".rocBayesParetoKhat")
tailRule       <- bayesFn(".rocBayesTailRule")
digitsRule     <- bayesFn(".rocBayesDigits")
warmup         <- bayesFn(".rocBayesWarmup")
separation     <- bayesFn(".rocBayesSeparation")
separationNote <- bayesFn(".rocBayesSeparationNote")
quantileMcse   <- bayesFn(".rocBayesQuantileMcse")
flaggedRuns    <- bayesFn(".rocBayesFlaggedRuns")
hingeMoves     <- bayesFn(".rocBayesHingeMoves")
hingeMode      <- bayesFn(".rocBayesHingeMode")
sampler        <- bayesFn(".rocBayesSampler")

r0 <- 0.707
cauchy <- function(delta, r = r0) stats::dcauchy(delta, 0, r)

# A model object with given stored values, for the functions that only read M, V, d, delta and chain. m = n = 10, so
# sigma_d^2 = 0.2.
fakeModel <- function(M, V, d = M, delta = M, priorWidth = r0, m = 10, n = 10, chains = 4) {
  list(M = M, V = V, d = d, delta = delta, chain = rep(seq_len(chains), each = length(M) / chains),
       priorWidth = priorWidth, m = m, n = n)
}

# The Voigt profile psi_r(d) = int phi(d; delta, s^2) c(delta; r) d delta as the normal scale mixture
# int phi(d; 0, s^2 + g) IG(g; 1/2, r^2 / 2) dg, integrated over log g. Independent of the Faddeeva function.
mixture <- function(d, r, s) {
  f <- function(lg) {
    g <- exp(lg)
    logIg <- 0.5 * log(r^2 / 2) - lgamma(0.5) - 1.5 * lg - r^2 / (2 * g)
    exp(stats::dnorm(d, 0, sqrt(s^2 + g), log = TRUE) + logIg + lg)
  }
  stats::integrate(f, -60, 30, rel.tol = 1e-11, subdivisions = 2000)$value
}

# The half-line pieces psi+_r(d) and psi-_r(d) by integrate over delta, divided by phi(d; 0, s^2) (so that far
# tails do not underflow): int over delta > 0 (or < 0) of exp((d delta - delta^2 / 2) / s^2) c(delta; r). Breaks at
# the scales of the Cauchy peak and of the normal factor. Returns the logs, with log phi(d; 0, s^2) added back.
logHalfVoigt <- function(d, r, s, side = c("plus", "minus")) {
  side <- match.arg(side)
  sign <- if (side == "plus") 1 else -1
  f <- function(x) exp((d * sign * x - x^2 / 2) / s^2) * cauchy(x, r)
  centre <- max(0, sign * d)
  breaks <- sort(unique(c(0, r, 10 * r, 100 * r, max(0, centre - 8 * s), centre, centre + 8 * s, centre + 40 * s)))
  total <- 0
  for (k in seq_len(length(breaks) - 1))
    total <- total + stats::integrate(f, breaks[k], breaks[k + 1], rel.tol = 1e-12, abs.tol = 0,
                                      subdivisions = 2000)$value
  total <- total + stats::integrate(f, max(breaks), Inf, rel.tol = 1e-12, subdivisions = 2000)$value
  log(total) + stats::dnorm(d, 0, s, log = TRUE)
}

# ---------------------------------------------------------------------------------------- Truncated normal

test_that("Truncated normal draws follow the truncated normal CDF on moderate bounds", {
  set.seed(101)
  bounds <- list(c(-1, 2), c(0.5, 3), c(-3, -1), c(2, Inf), c(-Inf, -0.5), c(-0.2, 0.1))
  for (ab in bounds) {
    a <- ab[1]
    b <- ab[2]
    x <- rtnorm(rep(a, 20000), rep(b, 20000))
    cdf <- function(t) (stats::pnorm(t) - stats::pnorm(a)) / (stats::pnorm(b) - stats::pnorm(a))
    expect_gt(suppressWarnings(stats::ks.test(x, cdf))$p.value, 0.001, label = paste(ab, collapse = ", "))
  }
})

test_that("Truncated normal draws stay finite and inside far-tail bounds, with the closed-form mean", {
  set.seed(102)
  bounds <- list(c(30, 31), c(39, 40), c(-40, -39), c(35, Inf), c(-Inf, -38), c(20, 20 + 1e-9))
  for (ab in bounds) {
    a <- ab[1]
    b <- ab[2]
    x <- rtnorm(rep(a, 20000), rep(b, 20000))
    expect_true(all(is.finite(x)))
    expect_true(all(x >= a & x <= b))
    # A very narrow interval only needs the draws inside it; its closed-form mean cancels in double precision.
    if (b - a < 1e-6)
      next
    # E[Z | a < Z < b] = (phi(a) - phi(b)) / (Phi(b) - Phi(a)); in the tails on the log scale. For a > 0:
    # Phi(b) - Phi(a) = Q(a) - Q(b) with Q the upper tail.
    if (a >= 0) {
      logMass <- stats::pnorm(a, lower.tail = FALSE, log.p = TRUE) +
        log1p(-exp(stats::pnorm(b, lower.tail = FALSE, log.p = TRUE) - stats::pnorm(a, lower.tail = FALSE, log.p = TRUE)))
      expected <- exp(stats::dnorm(a, log = TRUE) - logMass) - exp(stats::dnorm(b, log = TRUE) - logMass)
    } else {
      logMass <- stats::pnorm(b, log.p = TRUE) + log1p(-exp(stats::pnorm(a, log.p = TRUE) - stats::pnorm(b, log.p = TRUE)))
      expected <- exp(stats::dnorm(a, log = TRUE) - logMass) - exp(stats::dnorm(b, log = TRUE) - logMass)
    }
    expect_lt(abs(mean(x) - expected), 4 * stats::sd(x) / sqrt(length(x)) + 1e-12 * abs(expected),
              label = paste(ab, collapse = ", "))
  }
})

# ---------------------------------------------------------------------------------- Faddeeva and Voigt

test_that("Re w(iy) equals the scaled complementary error function exp(y^2) erfc(y)", {
  y <- 10^seq(-4, 3, length.out = 60)
  expected <- exp(y^2 + log(2) + stats::pnorm(-y * sqrt(2), log.p = TRUE))
  expect_equal(faddeevaRe(0, y), expected, tolerance = 1e-9)
})

test_that("Re w tends to exp(-x^2) on the real axis and is even in x", {
  x <- seq(0, 2, by = 0.25)
  expect_equal(faddeevaRe(x, 1e-13), exp(-x^2), tolerance = 1e-8)
  expect_identical(faddeevaRe(-x, 0.3), faddeevaRe(x, 0.3))
})

# Re w(x + iy) = (y / pi) int exp(-t^2) / ((x - t)^2 + y^2) dt (Abramowitz and Stegun 7.1.4).
faddeevaIntegral <- function(x, y) {
  f <- function(t) exp(-t^2) / ((x - t)^2 + y^2)
  breaks <- sort(unique(c(-Inf, min(0, x) - 10, x - 50 * y, x - y, x, x + y, x + 50 * y, max(0, x) + 10, Inf)))
  total <- 0
  for (k in seq_len(length(breaks) - 1))
    total <- total + stats::integrate(f, breaks[k], breaks[k + 1], rel.tol = 1e-13, abs.tol = 0,
                                      subdivisions = 2000)$value
  y / pi * total
}

test_that("Re w matches its integral form in both regions and across the switch at |zeta| = 8", {
  points <- expand.grid(x = c(0.5, 3, 5, 7.5, 7.99, 8.01, 12, 100), y = c(1e-4, 0.01, 1, 5))
  for (i in seq_len(nrow(points)))
    expect_equal(faddeevaRe(points$x[i], points$y[i]), faddeevaIntegral(points$x[i], points$y[i]), tolerance = 1e-8,
                 label = paste(points$x[i], points$y[i]))
})

test_that("The continued fraction has 12 terms and meets the 1e-8 gate at its worst corner, |zeta| = 8", {
  expect_identical(cfTerms, 12L)
  # On the circle |zeta| = 8 (the continued fraction's side of the switch), down to Im zeta = 1e-4, where the
  # fraction converges slowest.
  for (y in c(1e-4, 0.01, 0.5, 3, 7.9)) {
    x <- sqrt(64 - y^2) * (1 + 1e-12)
    expect_equal(faddeevaRe(x, y), faddeevaIntegral(x, y), tolerance = 1e-8, label = y)
  }
})

test_that("The Voigt profile matches the normal scale mixture and tends to the normal density as r goes to 0", {
  for (case in list(c(0, 0.707, 0.2), c(0.5, 0.707, 0.2), c(2, 0.01, 0.3), c(-1.3, 1.5, 0.05), c(10, 0.1, 1))) {
    expect_equal(exp(logVoigt(case[1], case[2], case[3])), mixture(case[1], case[2], case[3]), tolerance = 1e-8,
                 label = paste(case, collapse = ", "))
  }
  d <- c(-0.4, 0, 0.3)
  expect_equal(exp(logVoigt(d, 1e-10, 0.2)), stats::dnorm(d, 0, 0.2), tolerance = 1e-7)
  expect_equal(stats::integrate(function(d) exp(logVoigt(d, 0.707, 0.2)), -Inf, Inf, rel.tol = 1e-10)$value, 1,
               tolerance = 1e-6)
})

# --------------------------------------------------------------------------------------- One-sided pieces

test_that("The trapezoid log odds LO_r(d) match the half-line integrals over delta", {
  # "One-sided pieces" gate: within 1e-7 absolute of integrate over delta, which does not use the g form.
  s <- 0.26
  for (r in c(0.0005, 0.01, 0.3, 1.5, 2)) {
    d <- s * c(-6, -2.5, -0.4, 0, 0.3, 1, 3.7, 6)
    exact <- vapply(d, function(x) logHalfVoigt(x, r, s, "plus") - logHalfVoigt(x, r, s, "minus"), numeric(1))
    expect_lt(max(abs(sideLogOdds(d, r, s) - exact)), 1e-7, label = r)
  }
})

test_that("The interpolated log odds match the trapezoid at the d_s, also over a wide range of d", {
  # Gate: 1e-4 absolute where |LO_r| < 10^4, 1e-9 relative above.
  set.seed(150)
  s <- 0.26
  for (spread in c(2, 50, 3000)) {
    d <- c(stats::rnorm(1500, 1, 1) * s, s * stats::runif(500, -spread, spread))
    for (r in c(0.0005, 0.01, 0.3, 2)) {
      direct <- sideLogOdds(d, r, s)
      interpolated <- sideLogOddsInt(d, r, s)
      small <- abs(direct) < 1e4
      expect_lt(max(abs(interpolated - direct)[small]), 1e-4, label = paste(spread, r))
      if (any(!small))
        expect_lt(max(abs(interpolated / direct - 1)[!small]), 1e-9, label = paste(spread, r))
    }
  }
})

# ---------------------------------------------------------------------------- Bayes factor, closed forms

test_that("With one value of d the Bayes factors are the closed-form y-only Savage-Dickey ratios", {
  # Every sweep has d_s = 0.8, sigma_d^2 = 0.2: p(0 | y) = c(0; r0) phi(0.8; 0, 0.2) / psi_r0(0.8), so
  # BF10 = psi_r0(0.8) / phi(0.8; 0, 0.2), and BF+0 = 2 BF10 psi+_r0(0.8) / psi_r0(0.8).
  s <- sqrt(0.2)
  model <- fakeModel(M = rep(0.5, 4), V = rep(0.09, 4), d = rep(0.8, 4))
  bf <- bayesFactors(model)
  psi <- mixture(0.8, r0, s)
  expect_equal(bf$logBF10, log(psi) - stats::dnorm(0.8, 0, s, log = TRUE), tolerance = 1e-9)
  expect_equal(bf$logBF[["greater"]], bf$logBF10 + log(2) + logHalfVoigt(0.8, r0, s, "plus") - log(psi),
               tolerance = 1e-8)
  expect_equal(bf$logBF[["less"]], bf$logBF10 + log(2) + logHalfVoigt(0.8, r0, s, "minus") - log(psi),
               tolerance = 1e-8)
  # The g-conditional values M and V do not enter.
  model$M <- rep(-3, 4)
  expect_identical(bayesFactors(model)$logBF, bf$logBF)
})

test_that("Far from 0 the Bayes factors stay finite on the log scale and keep the small one-sided share", {
  # d = 40 with sigma_d^2 = 0.2: phi(40; 0, 0.2) is about e^-4000, which underflows on the probability scale, and
  # P(delta < 0 | y) is about e^-4000 as well.
  s <- sqrt(0.2)
  model <- fakeModel(M = rep(1, 4), V = rep(0.1, 4), d = rep(40, 4))
  bf <- bayesFactors(model)
  expect_true(all(is.finite(bf$logBF)))
  expect_gt(bf$logBF10, 3000)
  expected <- logHalfVoigt(40, r0, s, "minus") - logVoigt(40, r0, s)
  expect_lt(expected, -3000)
  expect_equal(bf$logPMinus, expected, tolerance = 1e-9)
  expect_equal(bf$logPPlus, 0, tolerance = 1e-12)
  # The Bayes factor as shown: infinite under BF10, finite under log BF10.
  expect_identical(bfValue(bf$logBF10, "BF10"), Inf)
  expect_identical(bfValue(bf$logBF10, "LogBF10"), bf$logBF10)
})

test_that("BF+0 / 2 + BF-0 / 2 = BF10 from the same draws, and the side masses add to 1", {
  set.seed(103)
  model <- fitModel(stats::rnorm(15, 0.4), stats::rnorm(20), "higher", r0, 250)
  bf <- bayesFactors(model)
  expect_equal(exp(bf$logBF[["greater"]]) / 2 + exp(bf$logBF[["less"]]) / 2, exp(bf$logBF10), tolerance = 1e-12)
  expect_equal(exp(bf$logPPlus) + exp(bf$logPMinus), 1, tolerance = 1e-12)
})

test_that("BF01 and log BF10 are the conversions of BF10, from the log", {
  expect_equal(bfValue(log(3), "BF10"), 3)
  expect_equal(bfValue(log(3), "BF01"), 1 / 3)
  expect_equal(bfValue(log(3), "LogBF10"), log(3))
  expect_equal(bfValue(800, "BF01"), exp(-800))
  expect_identical(bfValue(800, "LogBF10"), 800)
  expect_identical(bfValue(800, "BF10"), Inf)
  expect_identical(bfValue(-800, "BF01"), Inf)
})

test_that("The note flags follow the rules of 'Bayes factor'", {
  bf <- list(logBF10 = log(2e6), logBF = c(twoSided = log(2e6), greater = log(4e6), less = log(1e-3)),
             error = c(twoSided = 5, greater = 5, less = 5), khat = c(t0 = 0.2, xPlus = NA, xMinus = 0.3),
             khatThreshold = 0.7)
  expect_identical(bfFlags(bf, "greater")[c("imprecise", "veryLarge")], list(imprecise = FALSE, veryLarge = "strong"))
  expect_identical(bfFlags(bf, "less")[c("imprecise", "veryLarge")], list(imprecise = FALSE, veryLarge = "unreliable"))
  # The very large note replaces the imprecise-estimate note.
  bf$khat[["t0"]] <- 0.9
  expect_identical(bfFlags(bf, "twoSided")[c("imprecise", "veryLarge")], list(imprecise = FALSE, veryLarge = "strong"))
  bf$logBF10 <- bf$logBF[["twoSided"]] <- log(10)
  bf$khat[["t0"]] <- 0.2
  bf$logBF[["greater"]] <- log(1.5e6)
  # BF+0 above 10^6 with BF10 at most 10^6 gets no very large note, by design.
  expect_identical(bfFlags(bf, "greater")[c("imprecise", "veryLarge")], list(imprecise = FALSE, veryLarge = "none"))
  bf$error[["twoSided"]] <- 25
  expect_true(bfFlags(bf, "twoSided")$imprecise)
  bf$error[["twoSided"]] <- 5
  # k-hat of t_s above 1 (decision of 2026-12-02); under H- also k-hat of x-_s; an NA k-hat (constant series) does not
  # flag. k-hat between 0.7 and 1, common at BF10 near 1,000 with an accurate estimate, does not flag.
  bf$khat[["t0"]] <- 1.01
  expect_true(bfFlags(bf, "twoSided")$imprecise)
  bf$khat[["t0"]] <- 0.95
  expect_false(bfFlags(bf, "twoSided")$imprecise)
  bf$khat[["t0"]] <- 1
  expect_false(bfFlags(bf, "twoSided")$imprecise)
  bf$khat[["t0"]] <- 0.2
  bf$khat[["xMinus"]] <- 1.2
  expect_true(bfFlags(bf, "less")$imprecise)
  expect_false(bfFlags(bf, "greater")$imprecise)
  bf$khat[["xMinus"]] <- 0.9
  expect_false(bfFlags(bf, "less")$imprecise)
  # The error rule alone, under H+.
  bf$error[["greater"]] <- 20.5
  expect_true(bfFlags(bf, "greater")$imprecise)
})

test_that("The robustness check returns the table's level note per hypothesis", {
  set.seed(31)
  model <- fitModel(stats::rnorm(15, 0.8), stats::rnorm(15), "higher", sqrt(2) / 2, 500)
  bf <- bayesFactors(model)
  expected <- vapply(c("twoSided", "greater", "less"), function(h) {
    flags <- bfFlags(bf, h)
    flags$imprecise || flags$veryLarge != "none"
  }, logical(1))
  rob <- robustness(model, bf, widths = c(0.1, sqrt(2) / 2))
  expect_identical(rob$levelUncertain, expected)
  # Forced: an error above 20% on BF10 marks the two-sided curve; a BF10 above 10^6 (the very large note, triggered
  # by BF10 under every hypothesis) marks all three.
  bf2 <- bf
  bf2$error[["twoSided"]] <- 30
  expect_true(robustness(model, bf2, widths = 0.1)$levelUncertain[["twoSided"]])
  bf3 <- bf
  bf3$logBF10 <- bf3$logBF[["twoSided"]] <- log(1e7)
  expect_true(all(robustness(model, bf3, widths = 0.1)$levelUncertain))
})

# ------------------------------------------------------------------------------ Quantiles, closed forms

test_that("With one component the quantiles are those of the normal and of the truncated normal", {
  M <- rep(0.6, 8)
  V <- rep(0.25, 8)
  alpha <- c(0.0005, 0.025, 0.5, 0.975, 0.9995)
  expect_equal(quantileDelta(alpha, M, V, "twoSided"), stats::qnorm(alpha, 0.6, 0.5), tolerance = 1e-10)
  # Truncated to delta > 0: q = mu + s qnorm(Phi(-mu/s) + alpha Phi(mu/s)).
  plus <- 0.6 + 0.5 * stats::qnorm(stats::pnorm(-1.2) + alpha * stats::pnorm(1.2))
  expect_equal(quantileDelta(alpha, M, V, "greater"), plus, tolerance = 1e-10)
  minus <- 0.6 + 0.5 * stats::qnorm(alpha * stats::pnorm(-1.2))
  expect_equal(quantileDelta(alpha, M, V, "less"), minus, tolerance = 1e-10)
})

test_that("The restricted quantiles keep their precision when the hypothesis side holds almost no mass", {
  # N(-8, 1) restricted to delta > 0 is close to 1/8 times a standard exponential: P(delta > t | delta > 0)
  # = Q(8 + t) / Q(8) with Q the upper normal tail.
  M <- rep(-8, 4)
  V <- rep(1, 4)
  alpha <- c(0.025, 0.5, 0.975)
  q <- quantileDelta(alpha, M, V, "greater")
  upperTail <- exp(stats::pnorm(8 + q, lower.tail = FALSE, log.p = TRUE) - stats::pnorm(8, lower.tail = FALSE, log.p = TRUE))
  expect_equal(upperTail, 1 - alpha, tolerance = 1e-10)
  cdf <- cdfDelta(q, M, V, "greater")
  expect_equal(cdf$cdf, alpha, tolerance = 1e-10)
  expect_equal(cdf$upper, 1 - alpha, tolerance = 1e-10)
})

test_that("The quantiles solve the mixture CDF", {
  set.seed(104)
  M <- stats::rnorm(40, 1, 0.5)
  V <- stats::runif(40, 0.05, 0.2)
  alpha <- c(0.001, 0.05, 0.5, 0.95, 0.999)
  for (h in c("twoSided", "greater", "less")) {
    q <- quantileDelta(alpha, M, V, h)
    cdf <- cdfDelta(q, M, V, h)$cdf
    expect_equal(cdf, alpha, tolerance = 1e-9, label = h)
  }
})

test_that("Under H+ the lower limit keeps its relative precision at a tiny level", {
  # One component N(6, 1) restricted to delta > 0: q = 6 + qnorm(Phi(-6) + alpha Phi(6)), and the restricted CDF
  # at q is alpha. The mass below q is about 2e-9, so 1 minus the upper tail would lose about 7 digits of it.
  M <- rep(6, 4)
  V <- rep(1, 4)
  alpha <- 1e-9
  exact <- 6 + stats::qnorm(log(stats::pnorm(-6) + alpha * stats::pnorm(6)), log.p = TRUE)
  q <- quantileDelta(alpha, M, V, "greater")
  expect_equal(q, exact, tolerance = 1e-10)
  expect_equal(cdfDelta(q, M, V, "greater")$cdf, alpha, tolerance = 1e-9)
  # Under H- the mirror: the upper limit at level 1 - alpha of -M. The level 1 - alpha is rounded in double
  # precision, so the mirror uses the upper mass 1 - (1 - alpha) that the level actually carries.
  mass <- 1 - (1 - alpha)
  mirror <- -(6 + stats::qnorm(log(stats::pnorm(-6) + mass * stats::pnorm(6)), log.p = TRUE))
  expect_equal(quantileDelta(1 - alpha, -M, V, "less"), mirror, tolerance = 1e-10)
  expect_equal(cdfDelta(-q, -M, V, "less")$upper, alpha, tolerance = 1e-9)
})

# ------------------------------------------------------------------------------- Linearised quantile MCSE

test_that("The MCSE of a mean is posterior's mcse_mean, and the linearised quantile MCSE its ratio to the density", {
  skip_if_not_installed("posterior")
  set.seed(131)
  ar <- function(n, phi) as.numeric(stats::filter(stats::rnorm(n), phi, method = "recursive"))
  chain <- rep(1:4, each = 1000)
  x <- c(ar(1000, 0.8), ar(1000, 0.8), ar(1000, 0.9), ar(1000, 0.5))
  expect_equal(mcseMean(x, chain), posterior::mcse_mean(matrix(x, ncol = 4)), tolerance = 1e-12)
  # The quantile MCSE is SE(mean h) / fhat(q), with h_s = Phi((q - M_s) / sd_s) and fhat the mixture density.
  M <- 0.5 + 0.3 * x
  V <- rep(0.04, 4000)
  for (q in c(-0.2, 0.5, 1.1)) {
    h <- stats::pnorm((q - M) / 0.2)
    expected <- posterior::mcse_mean(matrix(h, ncol = 4)) / mean(stats::dnorm(q, M, 0.2))
    expect_equal(quantileMcse(q, mean(h), M, V, chain, "twoSided"), expected, tolerance = 1e-10, label = q)
  }
})

test_that("The MCSE of a mean has the AR(1) closed form, is 0 for a constant series and 1 / sqrt(S) for independent draws", {
  # An AR(1) series with coefficient phi and unit innovations has variance 1 / (1 - phi^2) and the asymptotic
  # variance of its mean (1 / (1 - phi^2)) (1 + phi) / (1 - phi) / S. Each chain starts in the stationary law.
  set.seed(132)
  S <- 40000
  phi <- 0.9
  chain <- rep(1:4, each = S / 4)
  x <- unlist(lapply(1:4, function(k) {
    e <- stats::rnorm(S / 4)
    e[1] <- e[1] / sqrt(1 - phi^2)
    as.numeric(stats::filter(e, phi, method = "recursive"))
  }))
  exact <- sqrt(1 / (1 - phi^2) * (1 + phi) / (1 - phi) / S)
  expect_lt(abs(mcseMean(x, chain) / exact - 1), 0.2)
  expect_identical(mcseMean(rep(2, 10000), rep(1:4, each = 2500)), 0)
  set.seed(106)
  expect_lt(abs(mcseMean(stats::rnorm(10000), rep(1:4, each = 2500)) * 100 - 1), 0.1)
})

test_that("The one-sided linearised MCSE reduces to the two-sided one and mirrors between H+ and H-", {
  set.seed(128)
  chain <- rep(1:4, each = 500)
  # Every M_s / sd_s above 38: Phi(M_s / sd_s) is 1 in double precision, so H+ is H1.
  M <- stats::rnorm(2000, 40, 0.5)
  V <- rep(0.25, 2000)
  for (alpha in c(0.025, 0.5, 0.975)) {
    q <- quantileDelta(alpha, M, V, "twoSided")
    expect_equal(quantileDelta(alpha, M, V, "greater"), q, tolerance = 1e-12)
    expect_equal(quantileMcse(q, alpha, M, V, chain, "greater"), quantileMcse(q, alpha, M, V, chain, "twoSided"),
                 tolerance = 1e-8, label = alpha)
  }
  # Mass on both sides: H- of -M at level 1 - alpha mirrors H+ of M at alpha.
  M <- stats::rnorm(2000, 0.3, 0.5)
  for (alpha in c(0.025, 0.5, 0.975)) {
    q <- quantileDelta(alpha, M, V, "greater")
    expect_equal(quantileDelta(1 - alpha, -M, V, "less"), -q, tolerance = 1e-10)
    expect_equal(quantileMcse(-q, 1 - alpha, -M, V, chain, "less"), quantileMcse(q, alpha, M, V, chain, "greater"),
                 tolerance = 1e-10, label = alpha)
  }
})

# ----------------------------------------------------------------------------- Convergence and digits

test_that("R-hat, the basic, bulk and tail ESS agree with the posterior package", {
  skip_if_not_installed("posterior")
  set.seed(105)
  ar <- function(n, phi) as.numeric(stats::filter(stats::rnorm(n), phi, method = "recursive"))
  x <- cbind(ar(1000, 0.6), ar(1000, 0.6), ar(1000, 0.6) + 0.2, ar(1000, 0.9))
  expect_equal(rhat(x), posterior::rhat(x), tolerance = 1e-12)
  expect_equal(essBasic(x), posterior::ess_basic(x), tolerance = 1e-12)
  expect_equal(essBulk(x), posterior::ess_bulk(x), tolerance = 1e-12)
  expect_equal(essTail(x), posterior::ess_tail(x), tolerance = 1e-12)
  indicator <- (x > 1) * 1
  expect_equal(essBasic(indicator), posterior::ess_basic(indicator), tolerance = 1e-12)
  heavy <- matrix(stats::rcauchy(4000), ncol = 4)
  expect_equal(rhat(heavy), posterior::rhat(heavy), tolerance = 1e-12)
  expect_equal(essBulk(heavy), posterior::ess_bulk(heavy), tolerance = 1e-12)
  odd <- x[1:999, ]
  expect_equal(rhat(odd), posterior::rhat(odd), tolerance = 1e-12)
})

test_that("The Pareto k-hat of the right tail agrees with posterior::pareto_khat", {
  skip_if_not_installed("posterior")
  set.seed(151)
  ar <- function(n, phi) as.numeric(stats::filter(stats::rnorm(n), phi, method = "recursive"))
  # A light tail, a bounded series, a log-normal tail, Pareto tails with k = 0.5 and 0.9, autocorrelated chains,
  # a short series (the tail of S / 5 draws) and a series with a constant tail.
  series <- list(normal = matrix(stats::rnorm(4000), ncol = 4),
                 bounded = matrix(stats::runif(4000), ncol = 4),
                 lognormal = matrix(exp(stats::rnorm(4000, 0, 1.5)), ncol = 4),
                 pareto05 = matrix(stats::runif(10000)^-0.5, ncol = 4),
                 pareto09 = matrix(stats::runif(10000)^-0.9, ncol = 4),
                 autocorrelated = exp(cbind(ar(2500, 0.9), ar(2500, 0.9), ar(2500, 0.8), ar(2500, 0.95))),
                 short = matrix(stats::rexp(200), ncol = 4),
                 constantTail = matrix(c(stats::runif(3000), rep(2, 1000)), ncol = 4))
  for (name in names(series)) {
    x <- series[[name]]
    expected <- suppressWarnings(posterior::pareto_khat(x, tail = "right"))
    expect_equal(paretoKhat(x), expected, tolerance = 1e-10, label = name)
  }
  expect_true(is.na(paretoKhat(matrix(1, 100, 4))))
  expect_gt(paretoKhat(series$pareto09), 0.7)
  expect_lt(paretoKhat(series$normal), 0.5)
})

test_that("A constant tail mass gives an NA ESS, which fails the tail rule", {
  chain <- rep(1:4, each = 250)
  expect_true(is.na(essBasic(matrix(rep(1, 1000), ncol = 4))))
  # Identical sweeps: T_s is the same in every sweep.
  rule <- tailRule(rep(0.5, 1000), rep(0.04, 1000), chain, q = 0, side = "lower", hypothesis = "twoSided")
  expect_true(is.na(rule$ess))
  expect_false(rule$tailOk)
  # An empty tail region: under H+ the mass of 0 < delta <= q is 0 for q <= 0.
  rule <- tailRule(stats::rnorm(1000), rep(0.04, 1000), chain, q = -1, side = "lower", hypothesis = "greater")
  expect_true(is.na(rule$ess))
  expect_false(rule$tailOk)
})

test_that("For a 0/1 tail series the tail rule is the independent-draw rule with the ESS", {
  # M_s = +-40 and V_s = 1: T_s = Phi(-M_s) at q = 0 is exactly 1 or, after scaling by its maximum, 0
  # (Phi(-40) is about 1e-350). Then n_alpha = ESS x p, with p the share of ones.
  set.seed(124)
  chain <- rep(1:4, each = 1000)
  M <- ifelse(stats::runif(4000) < 0.3, -40, 40)
  rule <- tailRule(M, rep(1, 4000), chain, q = 0, side = "lower", hypothesis = "twoSided")
  indicator <- as.numeric(M < 0)
  ess <- essBasic(matrix(indicator, ncol = 4))
  expect_equal(rule$ess, ess, tolerance = 1e-12)
  expect_equal(rule$nAlpha, ess * mean(indicator), tolerance = 1e-12)
  expect_equal(rule$p, mean(indicator), tolerance = 1e-12)
})

test_that("The tail ESS is posterior's ess_basic of the scaled Rao-Blackwellised tail masses", {
  skip_if_not_installed("posterior")
  set.seed(125)
  chain <- rep(1:4, each = 1000)
  ar <- function(n) as.numeric(stats::filter(stats::rnorm(n), 0.7, method = "recursive"))
  M <- c(ar(1000), ar(1000), ar(1000), ar(1000)) * 0.4 - 1
  V <- rep(0.05, 4000)
  for (h in c("twoSided", "greater", "less")) {
    for (side in c("lower", "upper")) {
      q <- c(lower = 0.3, upper = 0.9)[[side]] * if (h == "less") -1 else 1
      sd <- sqrt(V)
      tail <- switch(paste(h, side),
                     "twoSided lower" = stats::pnorm((q - M) / sd), "twoSided upper" = stats::pnorm((M - q) / sd),
                     "greater lower" = stats::pnorm((q - M) / sd) - stats::pnorm(-M / sd),
                     "greater upper" = stats::pnorm((M - q) / sd),
                     "less lower" = stats::pnorm((q - M) / sd),
                     "less upper" = stats::pnorm(-M / sd) - stats::pnorm((q - M) / sd))
      x <- matrix(tail / max(tail), ncol = 4)
      rule <- tailRule(M, V, chain, q, side, h)
      expect_equal(rule$ess, posterior::ess_basic(x), tolerance = 1e-8, label = paste(h, side))
      expect_equal(rule$nAlpha, posterior::ess_basic(x) * sum(tail)^2 / (4000 * sum(tail^2)), tolerance = 1e-8,
                   label = paste(h, side))
    }
  }
})

test_that("Every limit is shown; a limit with few effective draws beyond it gets the flag and keeps its MCSE", {
  # Independent sweeps with V_s small: T_s is close to the tail indicator, so n_alpha is about S x p: about 100
  # at the 95% lower limit (no flag) and about 2 at the 99.9% lower limit (flag).
  set.seed(126)
  model <- fakeModel(M = stats::rnorm(4000), V = rep(0.01, 4000))
  ordinary <- postSummary(model, "twoSided", 0.95)
  expect_false(ordinary$lowerFew || ordinary$upperFew)
  expect_gt(ordinary$tailCount[["lower"]], 20)
  far <- postSummary(model, "twoSided", 0.999)
  expect_true(far$lowerFew && far$upperFew)
  expect_lt(far$tailCount[["lower"]], 20)
  expect_true(all(is.finite(c(far$median, far$lower, far$upper, far$mcse, far$mcseMax, far$digits))))
  expect_equal(far$mcseMax, max(far$mcse))
  expect_equal(c(far$lower, far$upper), stats::pnorm(quantileDelta(c(0.0005, 0.9995), model$M, model$V) / sqrt(2)))
})

test_that("Under a one-sided hypothesis with few effective draws on its side, the median and limits are shown with the flag", {
  # M_s ~ N(-3, 1) with V_s = 0.01: the mass on delta > 0 comes from the few sweeps with M_s near or above 0
  # (P(M > 0) = 0.0013, about 5 of 4,000), so n_h is below the guard of 20 under H+.
  set.seed(127)
  model <- fakeModel(M = stats::rnorm(4000, -3), V = rep(0.01, 4000))
  twoSided <- postSummary(model, "twoSided", 0.95)
  expect_false(twoSided$sideShort)
  plus <- postSummary(model, "greater", 0.95)
  expect_true(plus$sideShort)
  expect_lt(plus$sideCount, 20)
  expect_true(all(is.finite(c(plus$median, plus$lower, plus$upper, plus$mcse))))
  expect_true(plus$lower > 0.5 && plus$lower < plus$median && plus$median < plus$upper)
  expect_equal(plus$deltaQuantiles[["median"]], quantileDelta(0.5, model$M, model$V, "greater"))
})

test_that("Under H+ a strong marker has no flag, and its limits are the two-sided ones", {
  # Every M_s / sd_s is above 8.3, so Phi(M_s / sd_s) is 1 in double precision and Phi(-M_s / sd_s) < 1e-16: the
  # restricted CDF is the unrestricted one up to rounding, and so are its quantiles and tail masses. The
  # normaliser P_RB+ is exact, so the side rule must hold although the series w_s is constant (NA ESS).
  set.seed(1)
  model <- fitModel(stats::rnorm(50, 2.5), stats::rnorm(50), "higher", r0, 2500)
  expect_gt(min(model$M / sqrt(model$V)), 8.3)
  twoSided <- postSummary(model, "twoSided", 0.95)
  plus <- postSummary(model, "greater", 0.95)
  expect_false(twoSided$lowerFew || twoSided$upperFew)
  expect_false(plus$sideShort || plus$lowerFew || plus$upperFew)
  expect_equal(c(plus$lower, plus$median, plus$upper), c(twoSided$lower, twoSided$median, twoSided$upper),
               tolerance = 1e-12)
  expect_equal(plus$mcse, twoSided$mcse, tolerance = 1e-8)
})

test_that("A side series that is constant up to rounding passes the side rule with few effective draws", {
  # M_s = 7 plus a slow AR(1) of amplitude about 0.4 and V_s = 1: 1 - Phi(M_s) is below 1e-10, so the coefficient
  # of variation of w_s is about 1e-11, and the MCSE of P_RB+ is negligible, while its ESS is small.
  set.seed(133)
  ar <- function(n) as.numeric(stats::filter(stats::rnorm(n), 0.999, method = "recursive")) * 0.02
  model <- fakeModel(M = 7 + c(ar(1000), ar(1000), ar(1000), ar(1000)), V = rep(1, 4000))
  plus <- postSummary(model, "greater", 0.95)
  expect_lt(plus$sideCount, 20)
  expect_false(plus$sideShort)
  # P(delta < 0 | data) is below Phi(-6) here, so the restricted quantiles are the unrestricted ones to 1e-8.
  expect_equal(quantileDelta(c(0.025, 0.975), model$M, model$V, "greater"),
               quantileDelta(c(0.025, 0.975), model$M, model$V, "twoSided"), tolerance = 1e-8)
})

test_that("R-hat is the largest over the series behind the numbers; its note also fires on a bulk ESS below 400", {
  skip_if_not_installed("posterior")
  set.seed(152)
  S <- 4000
  chain <- rep(1:4, each = S / 4)
  d <- stats::rnorm(S, 1, 0.3)
  model <- fakeModel(M = d * 0.8, V = rep(0.15, S), d = d, delta = stats::rnorm(S, d * 0.8, sqrt(0.15)))
  bf <- bayesFactors(model)
  post <- postSummary(model, "greater", 0.95)
  conv <- convergence(model, bf, post, "greater")
  draws <- function(x) matrix(x, ncol = 4)
  expected <- c(posterior::rhat(draws(model$delta)), posterior::rhat(draws(bf$logT0)),
                posterior::rhat(draws(exp(post$logTail$lower))), posterior::rhat(draws(exp(post$logTail$upper))),
                posterior::rhat(draws(exp(post$logSide))), posterior::rhat(draws(exp(bf$logXPlus))))
  expect_equal(unname(conv$series[, "rhat"]), expected, tolerance = 1e-10)
  expect_equal(conv$rhat, max(expected), tolerance = 1e-10)
  expect_false(conv$rhatHigh)
  # A shifted chain in delta alone raises the cell and fires the note.
  shifted <- model
  shifted$delta[chain == 2] <- shifted$delta[chain == 2] + 0.5
  convShifted <- convergence(shifted, bf, post, "greater")
  expect_equal(convShifted$rhat, posterior::rhat(draws(shifted$delta)), tolerance = 1e-10)
  expect_true(convShifted$rhatHigh)
  # Few draws: every R-hat near 1 but the bulk ESS below 400.
  short <- fakeModel(M = model$M[1:200], V = model$V[1:200], d = d[1:200], delta = model$delta[1:200])
  convShort <- convergence(short, bayesFactors(short), postSummary(short, "twoSided", 0.95), "twoSided")
  expect_lt(min(convShort$series[, "essBulk"], na.rm = TRUE), 400)
  expect_true(convShort$rhatHigh)
})

test_that("A series that is constant up to rounding has no R-hat and is skipped", {
  # d_s = 40 in every sweep with tiny jitter: t_s and x+_s are constant up to rounding.
  set.seed(153)
  S <- 2000
  d <- 40 + stats::rnorm(S, 0, 1e-14)
  model <- fakeModel(M = stats::rnorm(S, 39, 0.4), V = rep(0.2, S), d = d, delta = stats::rnorm(S, 39, 0.5))
  bf <- bayesFactors(model)
  conv <- convergence(model, bf, postSummary(model, "greater", 0.95), "greater")
  expect_true(is.na(conv$series["logT0", "rhat"]) && is.na(conv$series["oneSided", "rhat"]))
  expect_true(is.na(conv$series["side", "rhat"]))
  expect_true(is.finite(conv$series["delta", "rhat"]))
  expect_true(is.na(bf$khat[["t0"]]) && is.na(bf$khat[["xPlus"]]))
})

test_that("The digits rule", {
  expect_identical(digitsRule(c(0, 0.0001, 0.0004, 0.0006, 0.004, 0.006, 0.04, 0.3, NA)),
                   c(3, 3, 3, 2, 2, 1, 1, 0, NA))
})

test_that("The warm-up is max(1,000, samples / 5)", {
  expect_identical(warmup(250), 1000L)
  expect_identical(warmup(5000), 1000L)
  expect_identical(warmup(25000), 5000L)
})

# ------------------------------------------------------------------------------------------- Step 2

test_that("Step 2 draws delta from N(M_s, V_s) given (y, g), with M_s = d_s V_s / sigma_d^2", {
  # With m != n the earlier step (the full-z conditional) is not N(M_s, V_s): the standardised draws
  # (delta_s - M_s) / sqrt(V_s) are then not independent standard normals.
  set.seed(154)
  model <- fitModel(stats::rnorm(6, 0.8), stats::rnorm(30), "higher", r0, 2500)
  sigma2d <- 1 / 6 + 1 / 30
  expect_equal(model$M, model$d * model$V / sigma2d, tolerance = 1e-12)
  expect_true(all(model$V < sigma2d))
  z <- (model$delta - model$M) / sqrt(model$V)
  expect_gt(stats::ks.test(z, "pnorm")$p.value, 0.001)
  # Independent of the stored state: the lag-1 autocorrelation of z within the chains is within 4 SE of 0.
  lag1 <- stats::cor(z[-length(z)][diff(model$chain) == 0], z[-1][diff(model$chain) == 0])
  expect_lt(abs(lag1), 4 / sqrt(length(z)))
})

# ------------------------------------------------------------ The sampler against one-dimensional integrals

test_that("One case above one control: BF10 = 1 exactly, and BF+0 and the posterior from the integral", {
  # The likelihood is P(Z_case > Z_control) = Phi(delta / sqrt(2)), and Phi(x) + Phi(-x) = 1, so the marginal
  # likelihood is 1/2 = L(0) for every prior width: BF10 = 1.
  set.seed(107)
  model <- fitModel(1, 0, "higher", r0, 2500)
  bf <- bayesFactors(model)
  expect_lt(abs(bf$logBF10), 4 * bf$error[["twoSided"]] / 100)
  # P(delta > 0 | data) = 2 int_0^Inf Phi(delta / sqrt(2)) c(delta) d delta.
  pPlus <- 2 * stats::integrate(function(d) stats::pnorm(d / sqrt(2)) * cauchy(d), 0, Inf, rel.tol = 1e-12)$value
  expect_lt(abs(bf$logBF[["greater"]] - log(2 * pPlus)), 4 * bf$error[["greater"]] / 100)
  expect_lt(abs(bf$logBF[["less"]] - log(2 * (1 - pPlus))), 4 * bf$error[["less"]] / 100)

  cdf <- function(t) 2 * stats::integrate(function(d) stats::pnorm(d / sqrt(2)) * cauchy(d), -Inf, t, rel.tol = 1e-12)$value
  post <- postSummary(model, "twoSided", 0.95)
  for (name in c("median", "lower")) {
    level <- c(median = 0.5, lower = 0.025)[[name]]
    exact <- stats::uniroot(function(t) cdf(t) - level, c(-200, 50), tol = 1e-12)$root
    expect_lt(abs(post$deltaQuantiles[[name]] - exact),
              4 * post$mcse[[name]] / (stats::dnorm(exact / sqrt(2)) / sqrt(2)), label = name)
  }
})

test_that("One case above two controls: BF10 and the two-sided robustness curve from the likelihood integral", {
  # L(delta) = int phi(z - delta/2) Phi(z + delta/2)^2 dz, L(0) = 1/3, and BF10(r) = 3 int L(delta) c(delta; r).
  likelihood <- Vectorize(function(d)
    stats::integrate(function(z) stats::dnorm(z - d / 2) * stats::pnorm(z + d / 2)^2, -Inf, Inf, rel.tol = 1e-12)$value)
  exactAt <- function(r) {
    breaks <- c(-Inf, -10 * r, 0, 10 * r, Inf)
    total <- 0
    for (k in 1:4)
      total <- total + stats::integrate(function(d) likelihood(d) * cauchy(d, r), breaks[k], breaks[k + 1],
                                        rel.tol = 1e-10)$value
    total / (1 / 3)
  }
  set.seed(108)
  model <- fitModel(5, c(1, 2), "higher", r0, 2500)
  bf <- bayesFactors(model)
  expect_lt(abs(bf$logBF10 - log(exactAt(r0))), 4 * bf$error[["twoSided"]] / 100)
  widths <- c(0.005, 0.05, 0.3, 1, 1.4)
  rob <- robustness(model, bf, widths = widths, details = TRUE)$curve
  for (i in seq_along(widths))
    expect_lt(abs(rob$logBF10[i] - log(exactAt(widths[i]))), 4 * rob$mcseLogBF10[i], label = widths[i])
})

test_that("A tie group with both classes: BF10 from the one-dimensional likelihood integral", {
  # Values: control 0, then a case and a control tied at 1. The tied pair is unordered, so
  # L(delta) = P(Z_control0 < min(Z_case, Z_control1)) = int phi(u + delta/2) Q(u - delta/2) Q(u + delta/2) du,
  # with Q the upper normal tail; L(0) = 2! / 3! = 1/3.
  likelihood <- Vectorize(function(d)
    stats::integrate(function(u) stats::dnorm(u + d / 2) * stats::pnorm(u - d / 2, lower.tail = FALSE) *
                       stats::pnorm(u + d / 2, lower.tail = FALSE), -Inf, Inf, rel.tol = 1e-12)$value)
  exact <- stats::integrate(function(d) likelihood(d) * cauchy(d), -Inf, Inf, rel.tol = 1e-10)$value / (1 / 3)
  set.seed(109)
  bf <- bayesFactors(fitModel(1, c(0, 1), "higher", r0, 2500))
  expect_lt(abs(bf$logBF10 - log(exact)), 4 * bf$error[["twoSided"]] / 100)
})

test_that("Binary marker, 40 against 40: BF10, BF+0, quantiles and the exact one-sided curve from the integral", {
  # Cases: 10 at 0 and 30 at 1; controls: 30 at 0 and 10 at 1. Each tie group is unordered within, so the
  # likelihood is P(max of the 40 latent values at 0 < min of the 40 at 1) = int f0(z) Q1(z) dz, with f0 the
  # density of the maximum at 0, the derivative of Phi(z - delta/2)^10 Phi(z + delta/2)^30, and Q1(z) =
  # Q(z - delta/2)^30 Q(z + delta/2)^10, Q the upper normal tail.
  likelihood <- Vectorize(function(delta) {
    f <- function(z) {
      a <- stats::pnorm(z - delta / 2, log.p = TRUE)
      b <- stats::pnorm(z + delta / 2, log.p = TRUE)
      density0 <- 10 * exp(stats::dnorm(z - delta / 2, log = TRUE) + 9 * a + 30 * b) +
        30 * exp(stats::dnorm(z + delta / 2, log = TRUE) + 10 * a + 29 * b)
      density0 * exp(30 * stats::pnorm(z - delta / 2, lower.tail = FALSE, log.p = TRUE) +
                       10 * stats::pnorm(z + delta / 2, lower.tail = FALSE, log.p = TRUE))
    }
    stats::integrate(f, -Inf, Inf, rel.tol = 1e-11, subdivisions = 2000)$value
  })
  L0 <- likelihood(0)
  # The mass of the posterior kernel L(delta) / L(0) c(delta; r) on (a, b), with breaks at the scales of the prior.
  mass <- function(a, b, r = r0) {
    inner <- c(-10, -10 * r, -r, 0, r, 10 * r, 10)
    breaks <- sort(unique(c(a, b, inner[inner > a & inner < b])))
    total <- 0
    for (k in seq_len(length(breaks) - 1))
      total <- total + stats::integrate(function(d) likelihood(d) / L0 * cauchy(d, r), breaks[k], breaks[k + 1],
                                        rel.tol = 1e-9, subdivisions = 2000)$value
    total
  }
  negative <- mass(-Inf, 0)
  positive <- mass(0, Inf)
  logBF10 <- log(negative + positive)
  logBFPlus <- log(2 * positive)
  cdf <- function(t) mass(-Inf, t) / (negative + positive)
  levels <- c(lower = 0.025, median = 0.5, upper = 0.975)
  exactQ <- vapply(levels, function(a) stats::uniroot(function(t) cdf(t) - a, c(0, 4), tol = 1e-10)$root, numeric(1))

  set.seed(134)
  model <- fitModel(c(rep(0, 10), rep(1, 30)), c(rep(0, 30), rep(1, 10)), "higher", r0, 2500)
  bf <- bayesFactors(model)
  expect_lt(abs(bf$logBF10 - logBF10), 4 * bf$error[["twoSided"]] / 100)
  expect_lt(abs(bf$logBF[["greater"]] - logBFPlus), 4 * bf$error[["greater"]] / 100)
  post <- postSummary(model, "twoSided", 0.95)
  for (name in names(levels)) {
    mcseDelta <- post$mcse[[name]] / (stats::dnorm(exactQ[[name]] / sqrt(2)) / sqrt(2))
    expect_lt(abs(post$deltaQuantiles[[name]] - exactQ[[name]]), 4 * mcseDelta, label = name)
  }

  # The one-sided curve against the exact log BF+0(r) = log(2 int_0^Inf L / L(0) c(delta; r)). The posterior lies
  # far from 0, so a narrow prior puts a spike near 0 that no delta draw sees: the exact one-sided term
  # log P_r(delta > 0 | data) is -0.151 at r = 0.0005 and -0.017 at r = 0.005 (the delta-weights of an earlier draft
  # gave about 0 there). The y-only form includes that spike. Gates: the curve within 4 MCSE of the exact value at
  # every width that is not flagged, and the one-sided term within 4 of its own MCSE at every width.
  widths <- c(0.0005, 0.005, 0.05, 1)
  exactPlus <- vapply(widths, function(r) log(2 * mass(0, Inf, r)), numeric(1))
  exactTerm <- vapply(widths, function(r) log(mass(0, Inf, r) / (mass(-Inf, 0, r) + mass(0, Inf, r))), numeric(1))
  expect_lt(exactTerm[1], -0.1)
  curve <- robustness(model, bf, widths = widths, details = TRUE)$curve
  term <- curve$logBFPlus - curve$logBF10 - log(2)
  checked <- 0
  for (i in seq_along(widths)) {
    expect_lt(abs(term[i] - exactTerm[i]), 4 * curve$mcseOneSidedPlus[i], label = widths[i])
    if (curve$flaggedGreater[i])
      next
    checked <- checked + 1
    expect_lt(abs(curve$logBFPlus[i] - exactPlus[i]), 4 * curve$mcseLogBFPlus[i], label = widths[i])
  }
  expect_gte(checked, 2)
})

# ---------------------------------------------------------------------------------------- Hinge moves

test_that("The mode of a hinge move solves its quadratic, and the stable root keeps its precision for B < 0", {
  for (case in list(c(2, 3, 4), c(1, -0.5, 6), c(0.3, -40, 7), c(5, 0, 1))) {
    lambda <- hingeMode(case[1], case[2], case[3])
    expect_equal(case[1] * lambda^2 - case[2] * lambda, case[3], tolerance = 1e-12, label = paste(case, collapse = " "))
  }
  # A large negative B: the usual form B + sqrt(B^2 + 4 A k) cancels to 0, the stable form gives the root k / |B| to
  # first order (exactly: 2 k / (sqrt(B^2 + 4 A k) - B)).
  A <- 1
  B <- -1e10
  k <- 3
  naive <- (B + sqrt(B^2 + 4 * A * k)) / (2 * A)
  expect_identical(naive, 0)
  lambda <- hingeMode(A, B, k)
  expect_equal(lambda, k / 1e10, tolerance = 1e-12)
  expect_equal((A * lambda^2 - B * lambda) / k, 1, tolerance = 1e-12)
})

# Exact draws of the latent values given delta and the observed weak order, by rejection from independent normals
# N(mu_i, 1), in blocks.
exactLatent <- function(R, mu, inOrder, block = 200000L) {
  out <- matrix(0, 0, length(mu))
  while (nrow(out) < R) {
    z <- matrix(stats::rnorm(block * length(mu), mu), ncol = length(mu), byrow = TRUE)
    out <- rbind(out, z[inOrder(z), , drop = FALSE])
  }
  out[seq_len(R), ]
}

# One hinge move applied to each of R exact draws must give exact draws again: the law after the move is compared
# with fresh exact draws by KS tests on each coordinate, on d = mean(cases) - mean(controls) and on the range
# max(z) - min(z) (Bonferroni over these k + 2 tests, p > 0.001). The per-coordinate tests alone miss a wrong
# Jacobian (lambda^(k - 1) in place of lambda^k) in some seeds; d and the range, which the move rescales directly,
# catch it in every seed. The moves must keep the order in every draw and change the values often. Returns the B of
# each move, for the check of its sign.
checkHingeInvariance <- function(mu, inOrder, R = 20000) {
  before <- exactLatent(R, mu, inOrder)
  after <- before
  accepted <- 0
  B <- numeric(R)
  N <- length(mu)
  for (i in seq_len(R)) {
    u <- stats::runif(3)
    z <- before[i, ]
    zj <- z[min(N, 1L + floor(u[1] * N))]
    side <- if (u[2] < 0.5) z > zj else z < zj
    B[i] <- sum((z[side] - zj) * (mu[side] - zj))
    move <- hingeMoves(z, mu, u, stats::rnorm(1))
    after[i, ] <- move$z
    accepted <- accepted + move$accepted
  }
  fresh <- exactLatent(R, mu, inOrder)
  expect_true(all(inOrder(after)))
  expect_gt(accepted / R, 0.3)
  level <- 0.001 / (length(mu) + 2)
  for (j in seq_along(mu))
    expect_gt(suppressWarnings(stats::ks.test(after[, j], fresh[, j])$p.value), level, label = j)
  isCase <- mu > 0
  dOf <- function(z) rowMeans(z[, isCase, drop = FALSE]) - rowMeans(z[, !isCase, drop = FALSE])
  rangeOf <- function(z) apply(z, 1, max) - apply(z, 1, min)
  expect_gt(suppressWarnings(stats::ks.test(dOf(after), dOf(fresh))$p.value), level, label = "d")
  expect_gt(suppressWarnings(stats::ks.test(rangeOf(after), rangeOf(fresh))$p.value), level, label = "range")
  B
}

test_that("A hinge move leaves the exact law of the latent values given delta unchanged (6 or more persons)", {
  set.seed(140)
  # Six persons without ties, cases and controls mixed: k, k, c, k, c, c in increasing order (c a case with mean
  # +0.4, k a control with mean -0.4), delta = 0.8.
  mu <- c(-0.4, -0.4, 0.4, -0.4, 0.4, 0.4)
  ordered <- function(z) z[, 1] < z[, 2] & z[, 2] < z[, 3] & z[, 3] < z[, 4] & z[, 4] < z[, 5] & z[, 5] < z[, 6]
  checkHingeInvariance(mu, ordered)
  # Seven persons in three tie groups, each holding both classes: {k, c} < {k, c, k} < {c, k}, unordered within.
  mu <- c(-0.4, 0.4, -0.4, 0.4, -0.4, 0.4, -0.4)
  grouped <- function(z) {
    g1 <- pmax(z[, 1], z[, 2])
    g2lo <- pmin(z[, 3], z[, 4], z[, 5])
    g2hi <- pmax(z[, 3], z[, 4], z[, 5])
    g3 <- pmin(z[, 6], z[, 7])
    g1 < g2lo & g2hi < g3
  }
  checkHingeInvariance(mu, grouped)
})

test_that("A hinge move keeps the exact law when B is large and negative (the stable root)", {
  # A marker pointing the other way: three cases (mean +1) tied in the lowest group and three controls (mean -1)
  # tied in the highest. A pivot with the side above moves values whose means lie below the pivot, so
  # B = sum w (mu - z_j) is negative; the mode then uses the stable form of the root.
  set.seed(141)
  mu <- c(1, 1, 1, -1, -1, -1)
  inOrder <- function(z) pmax(z[, 1], z[, 2], z[, 3]) < pmin(z[, 4], z[, 5], z[, 6])
  B <- checkHingeInvariance(mu, inOrder, R = 5000)
  expect_gt(mean(B[B != 0] < 0), 0.5)
})

test_that("The sampler reports the share of accepted hinge moves, and nHinges = 0 switches them off", {
  set.seed(141)
  cases <- stats::rnorm(30, 0.5)
  controls <- stats::rnorm(40)
  set.seed(142)
  model <- sampler(cases, controls, r0, 250)
  expect_gt(model$hingeAcceptance, 0.8)
  set.seed(142)
  off <- sampler(cases, controls, r0, 250, nHinges = 0L)
  expect_true(is.na(off$hingeAcceptance))
  expect_false(identical(off$d, model$d))
})

# --------------------------------------------------------------------------- Symmetry and invariance

test_that("An increasing transformation of the marker gives identical draws", {
  set.seed(110)
  cases <- round(stats::rnorm(12, 0.5), 1)
  controls <- round(stats::rnorm(9), 1)
  set.seed(111)
  a <- fitModel(cases, controls, "higher", r0, 250)
  set.seed(111)
  b <- fitModel(2 * cases + 7, 2 * controls + 7, "higher", r0, 250)
  set.seed(111)
  ranks <- rank(c(cases, controls))
  c <- fitModel(ranks[1:12], ranks[13:21], "higher", r0, 250)
  for (field in c("delta", "d", "M", "V")) {
    expect_identical(b[[field]], a[[field]], label = field)
    expect_identical(c[[field]], a[[field]], label = field)
  }
})

test_that("Direction lower and the negated marker with higher give identical draws", {
  set.seed(112)
  cases <- stats::rnorm(10)
  controls <- stats::rnorm(14, 0.3)
  set.seed(113)
  a <- fitModel(cases, controls, "lower", r0, 250)
  set.seed(113)
  b <- fitModel(-cases, -controls, "higher", r0, 250)
  expect_identical(a$delta, b$delta)
  expect_identical(a$M, b$M)
})

test_that("Swapping the classes and the direction together gives the same posterior in distribution", {
  set.seed(114)
  cases <- stats::rnorm(12, 0.7)
  controls <- stats::rnorm(18)
  set.seed(115)
  a <- fitModel(cases, controls, "higher", r0, 2500)
  set.seed(116)
  b <- fitModel(controls, cases, "lower", r0, 2500)
  bfA <- bayesFactors(a)
  bfB <- bayesFactors(b)
  expect_lt(abs(bfA$logBF10 - bfB$logBF10), 4 * sqrt(bfA$error[[1]]^2 + bfB$error[[1]]^2) / 100)
  pa <- postSummary(a, "twoSided", 0.95)
  pb <- postSummary(b, "twoSided", 0.95)
  for (name in c("median", "lower", "upper"))
    expect_lt(abs(pa[[name]] - pb[[name]]), 4 * sqrt(pa$mcse[[name]]^2 + pb$mcse[[name]]^2), label = name)
})

# ---------------------------------------------------------------------------------- Robustness check

test_that("The robustness curve passes through the table's Bayes factors at the user's width", {
  set.seed(117)
  model <- fitModel(stats::rnorm(20, 0.5), stats::rnorm(20), "higher", r0, 250)
  bf <- bayesFactors(model)
  rob <- robustness(model, bf, widths = c(0.1, r0, 1))
  at <- rob$curve[rob$curve$r == r0, ]
  expect_equal(at$logBF10, bf$logBF10, tolerance = 1e-12)
  expect_equal(exp(at$logBFPlus), exp(bf$logBF[["greater"]]), tolerance = 1e-12)
  expect_equal(exp(at$logBFMinus), exp(bf$logBF[["less"]]), tolerance = 1e-12)
  expect_false(at$flagged || at$flaggedGreater || at$flaggedLess)
})

test_that("The default widths are the grid and the three marks; BF+0(r) / 2 + BF-0(r) / 2 = BF10(r) at every width", {
  set.seed(118)
  model <- fitModel(stats::rnorm(15, 0.3), stats::rnorm(25), "higher", r0, 250)
  rob <- robustness(model)
  curve <- rob$curve
  expect_identical(nrow(curve), 403L)
  expect_identical(curve$mark, c(rep("grid", 400), "user", "wide", "ultrawide"))
  expect_equal(curve$r[401:403], c(r0, 1, sqrt(2)))
  expect_equal(exp(curve$logBFPlus) / 2 + exp(curve$logBFMinus) / 2, exp(curve$logBF10), tolerance = 1e-12)
  expect_true(all(is.finite(c(curve$logBF10, curve$logBFPlus, curve$logBFMinus))))
  expect_true(all(rob$allFinite))
  # The maximum is over the grid.
  grid <- curve$mark == "grid"
  expect_equal(rob$maximum$twoSided$logBF, max(curve$logBF10[grid]))
  expect_equal(rob$maximum$less$logBF, max(curve$logBFMinus[grid]))
})

test_that("One case above one control: BF10(r) = 1 and BF+0(r) from the integral at every width", {
  set.seed(119)
  model <- fitModel(1, 0, "higher", r0, 2500)
  rob <- robustness(model, widths = c(0.001, 0.1, 0.5, 1, 1.4), details = TRUE)$curve
  expect_true(all(abs(rob$logBF10) < 4 * rob$mcseLogBF10))
  for (i in seq_len(nrow(rob))) {
    r <- rob$r[i]
    pPlus <- 2 * stats::integrate(function(d) stats::pnorm(d / sqrt(2)) * cauchy(d, r), 0, Inf, rel.tol = 1e-12)$value
    expect_lt(abs(rob$logBFPlus[i] - log(2 * pPlus)), 4 * rob$mcseLogBFPlus[i], label = r)
  }
})

test_that("As r goes to 0 the Bayes factor tends to 1 exactly, with no anchor", {
  # psi_r(d) tends to phi(d; 0, sigma_d^2), so omega_s(r) tends to phi(d_s; 0, sigma_d^2) / psi_r0(d_s) =
  # t_s / c(0; r0), and BF10(r) = c(0; r0) / mean(t) x mean(omega) tends to 1 for any draws.
  set.seed(120)
  model <- fitModel(stats::rnorm(20, 0.3), stats::rnorm(20), "higher", r0, 250)
  rob <- robustness(model, widths = 1e-12)$curve
  expect_lt(abs(rob$logBF10), 1e-9)
  # The one-sided curves tend to BF+0 = BF-0 = 1 as well: the prior's spike at 0 holds every side equally.
  expect_lt(abs(rob$logBFPlus), 1e-6)
  expect_lt(abs(rob$logBFMinus), 1e-6)
})

test_that("With almost no posterior mass on one side the one-sided curves have a finite number at every width", {
  # No delta draw on the negative side, and P(delta < 0 | y_s) below e^-500 in every sweep.
  set.seed(121)
  d <- stats::rnorm(400, 15, 0.2)
  model <- fakeModel(M = d, V = rep(0.1, 400), d = d, delta = abs(d))
  rob <- robustness(model)
  curve <- rob$curve
  expect_true(all(is.finite(curve$logBFPlus)) && all(is.finite(curve$logBFMinus)))
  expect_lt(bayesFactors(model)$logPMinus, -500)
  expect_equal(exp(curve$logBFPlus) / 2 + exp(curve$logBFMinus) / 2, exp(curve$logBF10), tolerance = 1e-12)
})

test_that("A width is flagged exactly when the corrected weight ESS is below 400 or k-hat is above the threshold", {
  skip_if_not_installed("posterior")
  # d_s = 0 in a share 1/20 of the sweeps and 2.5 in the others, in random order (m = n = 10, sigma_d^2 = 0.2). The
  # weights omega_s(r) = psi_r(d_s) / psi_r0(d_s) take two values, from the normal scale mixture form of the Voigt
  # profile (not the Faddeeva function), so the Kish ESS is exact. At small r the weight sits on the sweeps at 0.
  widths <- c(0.0005, 0.01, 0.1, 0.5, 1)
  omega <- function(d, r) mixture(d, r, sqrt(0.2)) / mixture(d, r0, sqrt(0.2))
  flaggedCount <- c()
  for (S in c(4000, 40000)) {
    set.seed(155)
    k <- S / 20
    d <- sample(c(rep(0, k), rep(2.5, S - k)))
    model <- fakeModel(M = rep(1, S), V = rep(0.1, S), d = d, delta = rep(1, S))
    curve <- robustness(model, widths = c(widths, r0))$curve
    threshold <- min(1 - 1 / log10(S), 0.7)
    for (i in seq_along(widths)) {
      w <- c(omega(0, widths[i]), omega(2.5, widths[i]))
      kish <- (k * w[1] + (S - k) * w[2])^2 / (k * w[1]^2 + (S - k) * w[2]^2)
      expect_equal(curve$kish[i], kish, tolerance = 1e-8, label = paste(S, widths[i]))
      weights <- matrix(ifelse(d == 0, w[1], w[2]), ncol = 4)
      rEff <- min(1, posterior::ess_basic(weights) / S)
      khat <- suppressWarnings(posterior::pareto_khat(weights, tail = "right"))
      expected <- rEff * kish < 400 || (!is.na(khat) && khat > threshold)
      expect_identical(curve$flagged[i], expected, label = paste(S, widths[i]))
      expect_equal(curve$weightEss[i], rEff * kish, tolerance = 1e-6, label = paste(S, widths[i]))
    }
    expect_false(curve$flagged[length(widths) + 1])
    flaggedCount <- c(flaggedCount, sum(curve$flagged))
  }
  # More samples flag fewer widths: at S = 4,000 the Kish ESS is about 202 and 251 at the first two widths.
  expect_gte(flaggedCount[1], 2)
  expect_lt(flaggedCount[2], flaggedCount[1])
})

test_that("The one-sided curve is also flagged on its own terms, at r and at r0, but never at r0 itself", {
  # d_s spread around 5.6 sigma_d: P_r0(delta < 0 | y_s) varies over orders of magnitude between sweeps, so the terms
  # x-_s(r0) have a heavy right tail; under H- every width but r0 is flagged, under H+ (terms near 1) none is
  # flagged beyond the two-sided flags.
  set.seed(156)
  S <- 4000
  d <- stats::rnorm(S, 2.5, 0.45)
  model <- fakeModel(M = d, V = rep(0.15, S), d = d, delta = d)
  bf <- bayesFactors(model)
  expect_gt(bf$khat[["xMinus"]], min(1 - 1 / log10(S), 0.7))
  widths <- c(0.01, 0.2, r0, 1.2)
  curve <- robustness(model, bf, widths = widths)$curve
  atR0 <- curve$r == r0
  expect_true(all(curve$flaggedLess[!atR0]))
  expect_false(curve$flaggedLess[atR0])
  expect_identical(curve$flaggedGreater, curve$flagged)
  # Only the hypotheses named in oneSided get flags; the others are NA, with no runs, so they cannot be misread.
  plusOnly <- robustness(model, bf, widths = widths, oneSided = "greater")
  expect_true(all(is.na(plusOnly$curve$flaggedLess)))
  expect_null(plusOnly$flaggedRuns$less)
  expect_identical(plusOnly$curve$flaggedGreater, curve$flaggedGreater)
  expect_identical(plusOnly$curve$logBFMinus, curve$logBFMinus)
  minusOnly <- robustness(model, bf, widths = widths, oneSided = "less")
  expect_true(all(is.na(minusOnly$curve$flaggedGreater)))
  expect_null(minusOnly$flaggedRuns$greater)
  expect_identical(minusOnly$curve$flaggedLess, curve$flaggedLess)
})

test_that("details = FALSE (the plot) gives the same curves and flags as details = TRUE, without the MCSE columns", {
  set.seed(160)
  S <- 4000
  d <- c(stats::rnorm(S / 2, 2.5, 0.45), stats::rnorm(S / 2, 0.3, 0.3))
  model <- fakeModel(M = d, V = rep(0.15, S), d = d, delta = d)
  bf <- bayesFactors(model)
  widths <- c(0.0005, 0.01, 0.2, r0, 1.2)
  plot <- robustness(model, bf, widths = widths)
  full <- robustness(model, bf, widths = widths, details = TRUE)
  for (column in c("logBF10", "logBFPlus", "logBFMinus", "flagged", "flaggedGreater", "flaggedLess", "kish", "rEff"))
    expect_identical(plot$curve[[column]], full$curve[[column]], label = column)
  expect_identical(plot$flaggedRuns, full$flaggedRuns)
  expect_false(any(grepl("^mcse", names(plot$curve))))
  expect_true(all(is.finite(full$curve$mcseLogBF10)))
  # k-hat is skipped only where the corrected ESS has already flagged the width.
  skipped <- is.na(plot$curve$khat) & !is.na(full$curve$khat)
  expect_true(all(plot$curve$weightEss[skipped] < 400))
})

test_that("The flagged widths are listed as runs, also when they are not one block", {
  r <- seq(0.1, 1, by = 0.1)
  flagged <- c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE)
  runs <- flaggedRuns(r, flagged)
  expect_equal(runs$from, c(0.1, 0.5, 0.9))
  expect_equal(runs$to, c(0.2, 0.5, 1))
  expect_identical(nrow(flaggedRuns(r, rep(FALSE, 10))), 0L)
  # The order of r, not of the input, defines a run.
  runs <- flaggedRuns(rev(r), rev(flagged))
  expect_equal(runs$from, c(0.1, 0.5, 0.9))
})

test_that("The robustness grid is that of jaspTTests", {
  expect_equal(robustnessGrid(0.707), seq(0.0005, 1.5, length.out = 400))
  expect_equal(robustnessGrid(1.6), seq(0.0005, 2, length.out = 535))
})

# --------------------------------------------------------------------------------------- Edge cases

test_that("A constant marker and a marker without a class give empty results", {
  constant <- fitModel(c(2, 2, 2), c(2, 2), "higher", r0, 250)
  expect_identical(constant$problem, "constant")
  row <- markerRow(constant, "twoSided", 0.95, "BF10")
  expect_true(all(is.na(unlist(row[c("bf", "error", "median", "lower", "upper", "rhat", "mcse")]))))
  expect_identical(fitModel(numeric(0), c(1, 2), "higher", r0, 250)$problem, "noClass")
})

test_that("Perfect separation is detected in both directions; every cell has a number", {
  expect_identical(separation(c(3, 4), c(1, 2)), "upper")
  expect_identical(separation(c(2, 4), c(1, 2)), "upper")
  expect_identical(separation(c(1, 2), c(3, 4)), "lower")
  expect_identical(separation(c(1, 3), c(2, 4)), "none")
  set.seed(123)
  model <- fitModel(5:14, 1:4, "higher", r0, 250)
  expect_identical(model$separation, "upper")
  expect_true(all(is.finite(c(model$delta, model$d, model$M, model$V))))
  for (h in c("twoSided", "greater", "less")) {
    row <- markerRow(model, h, 0.95, "BF10")
    expect_true(all(is.finite(unlist(row[c("bf", "error", "median", "lower", "upper", "mcse", "digits")]))), label = h)
  }
  expect_identical(markerRow(model, "twoSided", 0.95, "BF10")$separationNote, "upper")
})

test_that("The separation notes follow the side of the bound and the hypothesis", {
  # No case value below a control value: no upper bound for delta, under H1 and H+; under H- the upper tail
  # is bounded by 0. The mirror: no lower bound, under H1 and H-.
  expect_identical(separationNote("upper", "twoSided"), "upper")
  expect_identical(separationNote("upper", "greater"), "upper")
  expect_null(separationNote("upper", "less"))
  expect_identical(separationNote("lower", "twoSided"), "lower")
  expect_identical(separationNote("lower", "less"), "lower")
  expect_null(separationNote("lower", "greater"))
  expect_null(separationNote("none", "twoSided"))
  # A shared tie group at the boundary still counts; a case strictly below a control does not.
  expect_identical(separation(c(2, 2, 5), c(1, 2, 2)), "upper")
  expect_identical(separation(c(1, 1), c(1, 3)), "lower")
  expect_identical(separation(c(1.9, 5), c(1, 2)), "none")
})
