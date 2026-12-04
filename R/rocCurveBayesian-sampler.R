#
# Copyright (C) 2026 onetrickpony1
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

# The latent normal rank-sum model of the Bayesian ROC Curve (dev/interface.md, "The model: latent normal
# rank-sum model"). Pure R: no jaspResults and no compiled code. The section names in the comments below are
# those of dev/interface.md.
#
# Conventions. The marker is oriented so that higher values point to positive (direction "lower" negates it
# first). delta is the case-minus-control shift of the latent means, AUC = pnorm(delta / sqrt(2)). The
# hypothesis follows the option `alternative`: "twoSided" (H1), "greater" (H+: delta > 0), "less" (H-).

.rocBayesChains <- 4L

# Hinge moves per sweep (step 1b of "Sampler").
.rocBayesHinges <- 4L

# Warm-up per chain: max(1,000, ceiling(samples / 5)) sweeps ("Chains and draws").
.rocBayesWarmup <- function(samples) {
  max(1000L, as.integer(ceiling(samples / 5)))
}

# Data ----
# The values of each class with higher values pointing to positive.
.rocBayesOrient <- function(cases, controls, direction = c("higher", "lower")) {
  direction <- match.arg(direction)
  if (direction == "lower")
    return(list(cases = -cases, controls = -controls))
  list(cases = cases, controls = controls)
}

# A problem that leaves the marker's cells empty ("Edge cases (Bayesian)"): no complete case in a class, or a
# constant marker. NULL when the model can run. The texts are the classical footnotes (.rocFitMarker).
.rocBayesProblem <- function(cases, controls) {
  if (length(cases) == 0 || length(controls) == 0)
    return("noClass")
  if (length(unique(c(cases, controls))) == 1)
    return("constant")
  NULL
}

# Perfect separation on the oriented values (the marker negated under direction "lower"): min(cases) >= max(controls),
# so no oriented case value lies below an oriented control value ("upper": no upper bound for delta), or
# max(cases) <= min(controls) ("lower", the mirror). The note words it on the raw values (.rocBayesMarkerNotes).
# One tie group may hold both classes: the likelihood then still tends to a positive limit as delta grows ("Validation: the model", large |delta|).
# The condition is necessary and sufficient. "none" otherwise.
.rocBayesSeparation <- function(cases, controls) {
  if (min(cases) >= max(controls))
    return("upper")
  if (max(cases) <= min(controls))
    return("lower")
  "none"
}

# The tie groups in the order of the observed values (step 1 of "Sampler"). Every vector is in the sorted
# order of the persons; tied persons keep their order in the data (a stable sort), so the draws depend only on
# the order of the values.
.rocBayesTieStructure <- function(cases, controls) {
  m <- length(cases)
  n <- length(controls)
  N <- m + n
  x <- c(cases, controls)
  ord <- order(x, method = "radix")
  xs <- x[ord]
  isCase <- c(rep(TRUE, m), rep(FALSE, n))[ord]
  newGroup <- c(TRUE, xs[-1] != xs[-N])
  group <- cumsum(newGroup)
  starts <- which(newGroup)
  ends <- c(starts[-1] - 1L, N)
  odd <- group %% 2L == 1L
  list(m = m, n = n, N = N, K = length(starts), isCase = isCase, eps = ifelse(isCase, 1, -1), group = group,
       starts = starts, ends = ends, odd = which(odd), even = which(!odd),
       # Start values: the sorted standard normal draws indexed by the floor of the average rank, as jaspTTests
       # (sort(rnorm(N))[allRanks]), so tied persons share one value.
       startIndex = as.integer(floor(rank(xs, ties.method = "average"))))
}

# Truncated normal draws ----
# Standard normal draws truncated to (a, b), vectorised, by the inverse CDF on the side of the mean where the
# interval lies, on the log scale ("Truncated normal draws"). An interval that straddles 0 uses the plain inverse
# CDF on the probability scale. One runif() call for all values. The result is kept inside [a, b] against
# rounding.
.rocBayesRtnorm <- function(a, b) {
  u <- stats::runif(length(a))
  x <- numeric(length(a))
  upper <- a >= 0
  lower <- b <= 0
  middle <- !(upper | lower)
  if (any(upper))
    x[upper] <- .rocBayesRtnormUpper(a[upper], b[upper], u[upper])
  if (any(lower))
    x[lower] <- -.rocBayesRtnormUpper(-b[lower], -a[lower], u[lower])
  if (any(middle)) {
    pa <- stats::pnorm(a[middle])
    pb <- stats::pnorm(b[middle])
    x[middle] <- stats::qnorm(pa + u[middle] * (pb - pa))
  }
  pmin(pmax(x, a), b)
}

# 0 <= a < b <= Inf. With the upper tail probabilities Pa = P(Z > a) and Pb = P(Z > b), the draw has
# P(Z > x) = Pa - u (Pa - Pb) = Pa (1 - u (1 - Pb / Pa)), computed on the log scale with log1p and expm1.
.rocBayesRtnormUpper <- function(a, b, u) {
  logPa <- stats::pnorm(a, lower.tail = FALSE, log.p = TRUE)
  logPb <- stats::pnorm(b, lower.tail = FALSE, log.p = TRUE)
  logP  <- logPa + log1p(u * expm1(logPb - logPa))
  stats::qnorm(logP, lower.tail = FALSE, log.p = TRUE)
}

# Hinge moves ----
# The mode of the conditional density of t = log lambda in a hinge move: lambda solves A lambda^2 - B lambda - k = 0,
# lambda > 0. For B >= 0 the usual root (B + sqrt(B^2 + 4 A k)) / (2 A); for B < 0 the same root written as
# 2 k / (sqrt(B^2 + 4 A k) - B), which avoids the cancellation of B + sqrt(B^2 + 4 A k) ("Sampler", step 1b).
.rocBayesHingeMode <- function(A, B, k) {
  root <- sqrt(B * B + 4 * A * k)
  if (B >= 0)
    return((B + root) / (2 * A))
  2 * k / (root - B)
}

# The hinge moves of step 1b of "Sampler": H Metropolis-Hastings updates of the latent values given delta, each a
# rescaling of the values on one side of a pivot, z_i <- z_j + lambda (z_i - z_j), which keeps their order. z are the
# latent values, mu = eps delta / 2 their means; u holds 3 H uniform draws (pivots, sides, acceptances, in that order
# of blocks) and e H standard normal draws (the proposals). With w the offsets z_i - z_j on the chosen side (k of
# them), t = log lambda has the conditional density proportional to exp(k t - A e^(2t) / 2 + B e^t), A = sum w^2,
# B = sum w (mu_i - z_j); the proposal is the normal at its mode, with the curvature there, and t = 0 is the current
# state. A side with no person leaves the state as it is.
.rocBayesHingeMoves <- function(z, mu, u, e) {
  N <- length(z)
  H <- length(e)
  accepted <- 0L
  for (h in seq_len(H)) {
    zj <- z[min(N, 1L + floor(u[h] * N))]
    side <- if (u[H + h] < 0.5) z > zj else z < zj
    w <- z[side] - zj
    k <- length(w)
    if (k == 0L)
      next
    A <- sum(w * w)
    B <- sum(w * (mu[side] - zj))
    lambda <- .rocBayesHingeMode(A, B, k)
    # The curvature of the log density in t at the mode is A lambda^2 + k.
    sdT <- 1 / sqrt(A * lambda * lambda + k)
    modeT <- log(lambda)
    t1 <- modeT + sdT * e[h]
    lambda1 <- exp(t1)
    # log p(t1) - log p(0) + log q(0) - log q(t1), with q the N(modeT, sdT^2) density.
    logRatio <- k * t1 - A * (lambda1 * lambda1 - 1) / 2 + B * (lambda1 - 1) - (modeT^2 / sdT^2 - e[h]^2) / 2
    if (log(u[2L * H + h]) < logRatio) {
      z[side] <- zj + lambda1 * w
      accepted <- accepted + 1L
    }
  }
  list(z = z, accepted = accepted)
}

# The interweaving move ----
# An extra move for the location of the latent classes, on exactly under perfect separation (decision S1 of
# "Decisions (hardening, 2026-12-04)"; .rocBayesMove). theta is the location parameter whose prior is N(0, priorSd^2): delta in the main model (priorSd =
# sqrt(g)), mu in the binormal model (priorSd = sqrt(g) kappa). halfEps is eps / 2. With the residuals
# r_i = z_i - eps_i theta / 2 held fixed (the ancillary parametrisation of Yu and Meng 2011), the latent densities do not
# depend on theta, so the conditional of theta given (r, g) is its prior restricted to the theta that keep the observed
# order: for a case above a control (in a higher tie group) theta > r_control - r_case, and for a case below a control
# theta < r_control - r_case; pairs within one tie group and pairs within one class give no bound. So theta' is a
# truncated normal draw, an exact Gibbs step, and z' = r + eps theta' / 2: the cases move up by (theta' - theta) / 2 and
# the controls down by as much. The bounds use the running maximum of the controls' residuals up to the end of each
# tie group and the running minimum from the start of each group, as the block draws do, so the step costs O(N).
# Under perfect separation the upper bound is Inf and the lower bound is the gap of the residuals, so theta' can move
# far into the Cauchy tail in one step. Draws: one runif() (in .rocBayesRtnorm).
.rocBayesInterweaveStep <- function(z, theta, priorSd, halfEps, isCase, group, ends, starts) {
  r <- z - halfEps * theta
  rCase <- r[isCase]
  gCase <- group[isCase]
  rLow <- r
  rLow[isCase] <- -Inf
  rHigh <- r
  rHigh[isCase] <- Inf
  maxBelow <- c(-Inf, cummax(rLow)[ends])[gCase]
  minAbove <- c(rev(cummin(rev(rHigh)))[starts][-1], Inf)[gCase]
  lo <- max(maxBelow - rCase)
  hi <- min(minAbove - rCase)
  # The current theta lies in [lo, hi] up to rounding.
  lo <- min(lo, theta)
  hi <- max(hi, theta)
  thetaNew <- priorSd * .rocBayesRtnorm(lo / priorSd, hi / priorSd)
  list(theta = thetaNew, z = r + halfEps * thetaNew)
}

# The extra move of the main sampler. "auto" (the default, decision S1 of "Decisions (hardening, 2026-12-04)"): the
# interweaving move runs exactly when the data are perfectly separated (.rocBayesSeparation, either side), and not
# otherwise, so on other data the sampler draws the same random numbers as without the move. "none" and "interweave"
# force it off or on (tests and validation).
.rocBayesMove <- "auto"

# The move a sampler runs for move = "auto": "interweave" under perfect separation of the oriented values, else "none".
# Any other value is returned as it is. The kernel is fixed from the data before sampling, so each chain is a valid
# Markov chain (decision S1).
.rocBayesResolveMove <- function(move, cases, controls) {
  if (!identical(move, "auto"))
    return(move)
  if (.rocBayesSeparation(cases, controls) != "none") "interweave" else "none"
}

# Sampler ----
# The Gibbs sampler of "Sampler", for one marker. cases and controls are oriented (see .rocBayesOrient), and
# .rocBayesProblem() must be NULL. The caller sets the seed (.setSeedJASP before each marker, "Seeds and states").
#
# One sweep: 1. the latent values by blocks (odd tie groups, then even ones); 1b. H hinge moves; 2. delta | y, g ~
# N(M, V), the shift-free conditional, with d = mean(z_cases) - mean(z_controls), sigma_d^2 = 1 / m + 1 / n,
# M = g d / (g + sigma_d^2) and V = g sigma_d^2 / (g + sigma_d^2); 3. the shift move, which draws the common location
# given delta; 3b. the interweaving move, only when on (by default only under perfect separation, decision S1); 4. g |
# delta; 5. the scale move.
#
# The random numbers are drawn in this order. Per chain: rnorm(N) for the start values, rnorm(1) for delta. Per
# sweep: runif() for the odd tie groups, runif() for the even ones, runif(3 H) and rnorm(H) for the H hinge moves,
# rnorm(1) for delta, rnorm(1) for the shift, runif(1) for the interweaving move (only when on), rgamma(1) for g and
# rgamma(1) for the scale.
#
# Returns the stored values of every kept sweep, chain after chain: delta (the draw of step 2, before the scale
# move), d, M and V of the same sweep; and the share of accepted hinge moves over all sweeps (NA without hinge moves).
.rocBayesSampler <- function(cases, controls, priorWidth, samples, nChains = .rocBayesChains,
                             warmup = .rocBayesWarmup(samples), nHinges = .rocBayesHinges,
                             move = .rocBayesMove) {
  move <- .rocBayesResolveMove(match.arg(move, c("auto", "none", "interweave")), cases, controls)
  useInterweave <- move == "interweave"
  ties <- .rocBayesTieStructure(cases, controls)
  m <- ties$m
  n <- ties$n
  N <- ties$N
  eps <- ties$eps
  isCase <- ties$isCase
  isControl <- !isCase
  starts <- ties$starts
  ends <- ties$ends
  iOdd <- ties$odd
  iEven <- ties$even
  gOdd <- ties$group[iOdd]
  gEven <- ties$group[iEven]
  epsOdd <- eps[iOdd]
  epsEven <- eps[iEven]
  halfEps <- eps / 2
  sigma2d <- 1 / m + 1 / n
  r2 <- priorWidth^2
  sdShift <- sqrt(1 / N)
  shapeScale <- (N + 1) / 2

  S <- nChains * samples
  out <- list(delta = numeric(S), d = numeric(S), M = numeric(S), V = numeric(S),
              chain = rep(seq_len(nChains), each = samples))

  pos <- 0L
  accepted <- 0
  for (chain in seq_len(nChains)) {
    z <- sort(stats::rnorm(N))[ties$startIndex]
    delta <- stats::rnorm(1)
    g <- 1

    for (sweep in seq_len(warmup + samples)) {
      # 1. Latent values, odd tie groups then even ones. The maximum of group k is the running maximum at its
      # last person and the minimum the running minimum from the right at its first person, because the
      # latent values keep the group order.
      groupMax <- cummax(z)[ends]
      groupMin <- rev(cummin(rev(z)))[starts]
      mu <- epsOdd * (delta / 2)
      lo <- c(-Inf, groupMax)[gOdd]
      hi <- c(groupMin[-1], Inf)[gOdd]
      z[iOdd] <- mu + .rocBayesRtnorm(lo - mu, hi - mu)

      groupMax <- cummax(z)[ends]
      groupMin <- rev(cummin(rev(z)))[starts]
      mu <- epsEven * (delta / 2)
      lo <- c(-Inf, groupMax)[gEven]
      hi <- c(groupMin[-1], Inf)[gEven]
      z[iEven] <- mu + .rocBayesRtnorm(lo - mu, hi - mu)

      # 1b. Hinge moves of the latent values given delta.
      if (nHinges > 0L) {
        hinge <- .rocBayesHingeMoves(z, halfEps * delta, stats::runif(3L * nHinges), stats::rnorm(nHinges))
        z <- hinge$z
        accepted <- accepted + hinge$accepted
      }

      # 2. delta | y, g ~ N(M, V). d does not depend on the common location of z.
      d <- sum(z[isCase]) / m - sum(z[isControl]) / n
      M <- g * d / (g + sigma2d)
      V <- g * sigma2d / (g + sigma2d)
      delta <- stats::rnorm(1, M, sqrt(V))

      if (sweep > warmup) {
        pos <- pos + 1L
        out$delta[pos] <- delta
        out$d[pos] <- d
        out$M[pos] <- M
        out$V[pos] <- V
      }

      # 3. Shift move: b ~ N(-mean(z - eps delta / 2), 1 / N), which draws the common location given delta.
      resid <- z - halfEps * delta
      b <- stats::rnorm(1, -mean(resid), sdShift)
      z <- z + b
      resid <- resid + b

      # 3b. The interweaving move, when on: delta given the residuals and g; the residuals stay.
      if (useInterweave) {
        step <- .rocBayesInterweaveStep(z, delta, sqrt(g), halfEps, isCase, ties$group, ends, starts)
        delta <- step$theta
        z <- step$z
      }

      # 4. g | delta ~ Inverse-Gamma(1, (delta^2 + r^2) / 2).
      g <- 1 / stats::rgamma(1, shape = 1, rate = (delta^2 + r2) / 2)

      # 5. Scale move: lambda ~ Gamma((N + 1) / 2, rate = Q / 2), z and delta times sqrt(lambda).
      Q <- sum(resid^2) + delta^2 / g
      factor <- sqrt(stats::rgamma(1, shape = shapeScale, rate = Q / 2))
      z <- factor * z
      delta <- factor * delta
    }
  }

  out$hingeAcceptance <- if (nHinges > 0L) accepted / (nChains * (warmup + samples) * nHinges) else NA_real_
  out$move <- move
  out$nChains <- nChains
  out$samples <- samples
  out$m <- m
  out$n <- n
  out$priorWidth <- priorWidth
  out
}

# One marker: orientation, problem check and sampler. Returns list(problem) when the model cannot run.
.rocBayesFitModel <- function(cases, controls, direction, priorWidth, samples) {
  values <- .rocBayesOrient(cases, controls, direction)
  problem <- .rocBayesProblem(values$cases, values$controls)
  if (!is.null(problem))
    return(list(problem = problem))
  model <- .rocBayesSampler(values$cases, values$controls, priorWidth, samples)
  model$separation <- .rocBayesSeparation(values$cases, values$controls)
  model$cases <- values$cases
  model$controls <- values$controls
  model
}

# Every marker of the classical fits (.rocComputeFits), with the seed set before each marker's sampler
# ("Seeds and states"). A list by marker.
.rocBayesFitModels <- function(fits, markers, options) {
  models <- list()
  for (marker in markers) {
    info <- fits[[marker]]
    .setSeedJASP(options)
    models[[marker]] <- .rocBayesFitModel(info$cases, info$controls, options[["direction"]],
                                          options[["priorWidth"]], options[["samples"]])
  }
  models
}

# Log-scale sums ----
.rocBayesLogSumExp <- function(x) {
  mx <- max(x)
  if (!is.finite(mx))
    return(mx)
  mx + log(sum(exp(x - mx)))
}

# The log-sum-exp of each row of a matrix whose rows each have a finite maximum.
.rocBayesRowLogSumExp <- function(X) {
  mx <- X[cbind(seq_len(nrow(X)), max.col(X, ties.method = "first"))]
  mx + log(rowSums(exp(X - mx)))
}

# A series that is constant up to rounding: its range is at most 1e-10 of its largest absolute value (or below
# the double precision epsilon). Such a series has no defined R-hat, ESS or Pareto k-hat, and the rules that use
# them skip it ("Convergence and Monte Carlo error of the model", "Robustness check"). x is on its natural positive
# scale (a mass, a weight or a density term, scaled by its maximum), so tiny values do not pass for a constant.
.rocBayesNearlyConstant <- function(x) {
  if (anyNA(x) || any(is.infinite(x)))
    return(FALSE)
  spread <- max(x) - min(x)
  spread < .Machine$double.eps || spread <= 1e-10 * max(abs(x))
}

# exp(logX - max(logX)): a positive series scaled by its largest value, so that tiny terms keep their relative
# size and none underflows as a whole.
.rocBayesScaled <- function(logX) {
  mx <- max(logX)
  if (!is.finite(mx))
    return(rep(0, length(logX)))
  exp(logX - mx)
}

# The note on a bound of delta that the data do not give ("Notes (Bayesian)"): "upper" under H1 or H+ when no
# oriented case value lies below an oriented control value, "lower" under H1 or H- for the mirror, NULL otherwise. Under H- the
# upper tail and under H+ the lower tail are bounded by 0.
.rocBayesSeparationNote <- function(separation, alternative = c("twoSided", "greater", "less")) {
  alternative <- match.arg(alternative)
  if (identical(separation, "upper") && alternative != "less")
    return("upper")
  if (identical(separation, "lower") && alternative != "greater")
    return("lower")
  NULL
}

# Monte Carlo SE of a mean ----
# The MCSE of the mean of the series h (draws chain after chain, "Bayes factor"): sd(h) / sqrt(ESS(h)), with ESS
# the basic ESS of .rocBayesEssBasic, as posterior::mcse_mean. An estimate that is a smooth function of several
# means is first linearised by the delta method into one series. 0 for a constant series. When the ESS is NA
# although h is not constant (a range below the double precision epsilon, or fewer than 3 draws per split
# chain), sd(h), which bounds the SE of the mean of a stationary series. ess may be passed when it is known.
.rocBayesMcseMean <- function(h, chain, ess = .rocBayesEssBasic(.rocBayesDrawsMatrix(h, chain))) {
  if (max(h) == min(h))
    return(0)
  if (is.na(ess))
    return(stats::sd(h))
  stats::sd(h) / sqrt(ess)
}

# The delta method: log mean(x) is linearised as x / mean(x), with x given on the log scale and scaled by its
# maximum (the scale cancels).
.rocBayesRelative <- function(logX) {
  x <- .rocBayesScaled(logX)
  x / mean(x)
}

# Faddeeva function and Voigt profile ----
# Re w(x + i y) for y > 0, w(zeta) = exp(-zeta^2) erfc(-i zeta) ("Computing w"). Weideman's rational
# approximation with 40 terms for |zeta| < 8, and the Laplace continued fraction with 12 terms for |zeta| >= 8,
# each value evaluated only in its own branch. No compiled code. Re w is even in x.
#
# 40 terms. With 32, Re w is off by up to 2e-8 relative at Im zeta = 1e-4 and 5 < Re zeta < 8, where Re w is about
# 1e-5 of |w|, which fails the 1e-8 gate of "Faddeeva function and Voigt profile". With 40 terms the error there
# is at most about 2e-11; it is set by rounding, and 48 or 64 terms do no better.
.rocBayesWeidemanCoefficients <- local({
  N <- 40
  M <- 2 * N
  L <- sqrt(N / sqrt(2))
  k <- (-M + 1):(M - 1)
  t <- L * tan(k * pi / M / 2)
  f <- c(0, exp(-t^2) * (L^2 + t^2))
  shifted <- c(f[(M + 1):(2 * M)], f[1:M])
  a <- Re(stats::fft(shifted)) / (2 * M)
  list(a = rev(a[2:(N + 1)]), L = L)
})

.rocBayesFaddeevaWeideman <- function(x, y) {
  a <- .rocBayesWeidemanCoefficients$a
  L <- .rocBayesWeidemanCoefficients$L
  iz <- complex(real = -y, imaginary = x)
  denominator <- L - iz
  Z <- (L + iz) / denominator
  p <- a[1]
  for (k in 2:length(a))
    p <- p * Z + a[k]
  Re(2 * p / denominator^2 + (1 / sqrt(pi)) / denominator)
}

# w(z) = (i / sqrt(pi)) / (z - (1/2) / (z - 1 / (z - (3/2) / (z - ...)))), 12 terms, evaluated from the bottom
# (Gautschi 1970). The imaginary part of every partial denominator is positive, so Re w = Im(t) / (sqrt(pi) |t|^2)
# keeps its relative precision when it is small against |w|. Measured relative error of Re w for |zeta| >= 8:
# at most 6.8e-15 with 12 terms ("Computing w").
.rocBayesCfTerms <- 12L

.rocBayesFaddeevaContinuedFraction <- function(x, y) {
  z <- complex(real = x, imaginary = y)
  t <- z
  for (k in .rocBayesCfTerms:1)
    t <- z - (k / 2) / t
  Im(t) / (sqrt(pi) * (Re(t)^2 + Im(t)^2))
}

.rocBayesFaddeevaRe <- function(x, y) {
  n <- max(length(x), length(y))
  x <- rep_len(abs(x), n)
  y <- rep_len(y, n)
  out <- numeric(n)
  far <- x^2 + y^2 >= 64
  if (any(!far))
    out[!far] <- .rocBayesFaddeevaWeideman(x[!far], y[!far])
  if (any(far))
    out[far] <- .rocBayesFaddeevaContinuedFraction(x[far], y[far])
  out
}

# log psi_r(d), the Voigt profile: the density at d of N(0, sigma_d^2) convolved with Cauchy(0, r),
# psi_r(d) = Re w((d + i r) / (sigma_d sqrt(2))) / (sigma_d sqrt(2 pi)).
.rocBayesLogVoigt <- function(d, r, sigmaD) {
  scale <- sigmaD * sqrt(2)
  log(.rocBayesFaddeevaRe(d / scale, r / scale)) - log(scale * sqrt(pi))
}

# One-sided pieces ----
# The conditional log odds LO_r(d) = log psi+_r(d) - log psi-_r(d) of delta > 0 against delta < 0 given y, under the
# Cauchy prior of width r ("Computing psi+-_r"). psi+-_r(d) = int IG(g; 1/2, r^2 / 2) phi(d; 0, sigma_d^2 + g)
# Phi(+-M_g / sqrt(V_g)) dg, with M_g / sqrt(V_g) = d sqrt(g) / (sigma_d sqrt(g + sigma_d^2)), by the trapezoid rule
# over u = log g with step 0.2 from log(r^2) - 12 to max(log(r^2), log(sigma_d^2 + dMax^2)) + 40, each tail on the
# log scale and the sum by log-sum-exp. The factors that do not depend on the side cancel in the log odds. One u
# grid per width serves every d; dMax is the largest |d_s| of the marker. Vectorised in blocks of rows.
.rocBayesUGrid <- function(r, sigmaD, dMax) {
  from <- log(r^2) - 12
  to <- max(log(r^2), log(sigmaD^2 + dMax^2)) + 40
  from + 0.2 * (0:ceiling((to - from) / 0.2))
}

.rocBayesSideLogOdds <- function(d, r, sigmaD, dMax = max(abs(d)), block = 2000L) {
  u <- .rocBayesUGrid(r, sigmaD, dMax)
  g <- exp(u)
  s2g <- sigmaD^2 + g
  # log IG(g; 1/2, r^2 / 2) + log g (the Jacobian of u), without its constant, the log normal density without its
  # constant, and the trapezoid's end weights 1/2.
  logWeight <- -0.5 * u - (r^2 / 2) * exp(-u) - 0.5 * log(s2g)
  logWeight[c(1L, length(u))] <- logWeight[c(1L, length(u))] + log(0.5)
  zFactor <- sqrt(g) / (sigmaD * sqrt(s2g))
  out <- numeric(length(d))
  for (first in seq(1L, length(d), by = block)) {
    rows <- first:min(length(d), first + block - 1L)
    dd <- d[rows]
    base <- outer(-dd^2 / 2, 1 / s2g) + rep(logWeight, each = length(dd))
    arg <- outer(dd, zFactor)
    # One pnorm call per point: the smaller tail log Phi(-|arg|) directly, the larger one as log1p(-exp(small)),
    # which is accurate because exp(small) <= 1/2.
    small <- stats::pnorm(-abs(arg), log.p = TRUE)
    large <- log1p(-exp(small))
    positive <- arg >= 0
    logPlus <- small
    logPlus[positive] <- large[positive]
    logMinus <- large
    logMinus[positive] <- small[positive]
    out[rows] <- .rocBayesRowLogSumExp(base + logPlus) - .rocBayesRowLogSumExp(base + logMinus)
  }
  out
}

# The log odds under a flat prior, L_0(d) = log Phi(d / sigma_d) - log Phi(-d / sigma_d).
.rocBayesFlatLogOdds <- function(d, sigmaD) {
  stats::pnorm(d / sigmaD, log.p = TRUE) - stats::pnorm(-d / sigmaD, log.p = TRUE)
}

# The grid of d for the interpolation of the residual R_r(d) = LO_r(d) - L_0(d): 200 values equally spaced in
# asinh(d / (3 sigma_d)) between the smallest and the largest d_s, and 200 values equally spaced in d over the part
# of that range within 10 sigma_d of 0. Returned in the interpolation variable x = asinh(d / (3 sigma_d)), sorted,
# with duplicates removed; values closer than 1e-9 of the range of x to the previous one count as duplicates, so
# the spline never divides by a spacing at the rounding level.
.rocBayesOddsGrid <- function(d, sigmaD) {
  lo <- min(d)
  hi <- max(d)
  if (!(hi > lo))
    return(asinh(lo / (3 * sigmaD)))
  x <- seq(asinh(lo / (3 * sigmaD)), asinh(hi / (3 * sigmaD)), length.out = 200)
  linearLo <- max(lo, -10 * sigmaD)
  linearHi <- min(hi, 10 * sigmaD)
  if (linearHi > linearLo)
    x <- c(x, asinh(seq(linearLo, linearHi, length.out = 200) / (3 * sigmaD)))
  x <- sort(unique(x))
  keep <- c(TRUE, diff(x) > 1e-9 * (max(x) - min(x)))
  x[keep]
}

# LO_r at every d_s, from the residual R_r interpolated by R's default cubic spline ("fmm") in x = asinh(d / (3
# sigma_d)) on the grid of .rocBayesOddsGrid, plus the exact L_0(d_s). With fewer than 4 grid values (all d_s nearly
# equal) the trapezoid is used at every d_s directly.
.rocBayesSideLogOddsInterpolated <- function(d, r, sigmaD, xGrid = .rocBayesOddsGrid(d, sigmaD)) {
  dMax <- max(abs(d))
  if (length(xGrid) < 4L)
    return(.rocBayesSideLogOdds(d, r, sigmaD, dMax))
  dGrid <- 3 * sigmaD * sinh(xGrid)
  residual <- .rocBayesSideLogOdds(dGrid, r, sigmaD, dMax) - .rocBayesFlatLogOdds(dGrid, sigmaD)
  spline <- stats::splinefun(xGrid, residual, method = "fmm")
  spline(asinh(d / (3 * sigmaD))) + .rocBayesFlatLogOdds(d, sigmaD)
}

# Bayes factor ----
# The y-only Rao-Blackwellised Savage-Dickey Bayes factors ("Bayes factor"), all on the log scale. The terms of
# sweep s, given y_s only (delta and g integrated out under the Cauchy prior of width r0):
#   t_s = p_r0(delta = 0 | y_s) = c(0; r0) phi(d_s; 0, sigma_d^2) / psi_r0(d_s), whose mean is the density at 0;
#   x+_s = psi+_r0(d_s) / psi_r0(d_s) = plogis(LO_r0(d_s)) and x-_s = plogis(-LO_r0(d_s)), the side masses, with
#   LO_r0 by the trapezoid at every d_s (not interpolated).
# BF10 = c(0; r0) / mean(t), BF+0 = 2 BF10 mean(x+), BF-0 = 2 BF10 mean(x-); each mean by log-sum-exp, never as
# 1 minus another. error is 100 x the MCSE of the log Bayes factor (the delta method and .rocBayesMcseMean), which
# is the proportional error of the Bayes factor. khat: the Pareto k-hat of the right tail of t_s and of x+_s and x-_s
# (NA for a series that is constant up to rounding), against khatCut (1, see .rocBayesBfFlags). khatThreshold,
# min(1 - 1 / log10 S, 0.7), is the robustness weights' threshold, reported beside it.
# largestShare, the share of the largest t_s in the sum, triggers nothing; the validation reports it beside k-hat.
.rocBayesBayesFactors <- function(model) {
  S <- length(model$d)
  r0 <- model$priorWidth
  sigmaD <- sqrt(1 / model$m + 1 / model$n)
  logPsi0 <- .rocBayesLogVoigt(model$d, r0, sigmaD)
  logC0 <- -log(pi * r0)
  logT0 <- logC0 + stats::dnorm(model$d, 0, sigmaD, log = TRUE) - logPsi0
  logOdds0 <- .rocBayesSideLogOdds(model$d, r0, sigmaD)
  logXPlus <- stats::plogis(logOdds0, log.p = TRUE)
  logXMinus <- stats::plogis(-logOdds0, log.p = TRUE)

  logSum0 <- .rocBayesLogSumExp(logT0)
  logDensity0 <- logSum0 - log(S)
  logPPlus <- .rocBayesLogSumExp(logXPlus) - log(S)
  logPMinus <- .rocBayesLogSumExp(logXMinus) - log(S)

  logBF10 <- logC0 - logDensity0
  logBFPlus <- logBF10 + log(2) + logPPlus
  logBFMinus <- logBF10 + log(2) + logPMinus

  h0 <- -.rocBayesRelative(logT0)
  mcseLog <- c(twoSided = .rocBayesMcseMean(h0, model$chain),
               greater  = .rocBayesMcseMean(h0 + .rocBayesRelative(logXPlus), model$chain),
               less     = .rocBayesMcseMean(h0 + .rocBayesRelative(logXMinus), model$chain))

  khat <- c(t0 = .rocBayesSeriesKhat(logT0, model$chain), xPlus = .rocBayesSeriesKhat(logXPlus, model$chain),
            xMinus = .rocBayesSeriesKhat(logXMinus, model$chain))

  list(logBF = c(twoSided = logBF10, greater = logBFPlus, less = logBFMinus),
       logBF10 = logBF10, logPPlus = logPPlus, logPMinus = logPMinus, logDensity0 = logDensity0,
       error = 100 * mcseLog, khat = khat, khatCut = .rocBayesBfKhatCut, khatThreshold = .rocBayesKhatThreshold(S),
       largestShare = exp(max(logT0) - logSum0),
       logT0 = logT0, logXPlus = logXPlus, logXMinus = logXMinus, logOdds0 = logOdds0, logPsi0 = logPsi0)
}

# The Pareto k-hat of the right tail of a positive series given on the log scale, on the scaled series; NA when
# the series is constant up to rounding.
.rocBayesSeriesKhat <- function(logX, chain) {
  x <- .rocBayesScaled(logX)
  if (.rocBayesNearlyConstant(x))
    return(NA_real_)
  .rocBayesParetoKhat(.rocBayesDrawsMatrix(x, chain))
}

# The k-hat cut of the imprecise-estimate note (decision of 2026-12-02): k-hat above 1, where the mean of the tail does
# not exist pre-asymptotically (Vehtari et al. 2024, section 3). The robustness weights keep min(1 - 1 / log10 S, 0.7).
.rocBayesBfKhatCut <- 1

# The rules of "Bayes factor" for one alternative. The imprecise-estimate note: the Pareto k-hat of t_s, or under
# H+ or H- of x+_s or x-_s, above 1 (.rocBayesBfKhatCut), or an error above 20% (JASP's convention). The very large Bayes factor note replaces it
# when the two-sided BF10 is above 10^6: veryLarge is "strong" when the Bayes factor of the chosen alternative is
# also above 10^6, "unreliable" when it is not, and "none" otherwise. An NA k-hat (a constant series, or a tail the
# generalised Pareto fit cannot describe) does not flag.
.rocBayesBfFlags <- function(bf, alternative) {
  limit <- log(1e6)
  veryLarge <- "none"
  if (bf$logBF10 > limit)
    veryLarge <- if (bf$logBF[[alternative]] > limit) "strong" else "unreliable"
  khat <- switch(alternative,
                 twoSided = bf$khat[["t0"]],
                 greater  = bf$khat[c("t0", "xPlus")],
                 less     = bf$khat[c("t0", "xMinus")])
  heavyTail <- any(!is.na(khat) & khat > .rocBayesBfKhatCut)
  imprecise <- veryLarge == "none" && (heavyTail || bf$error[[alternative]] > 20)
  list(imprecise = imprecise, veryLarge = veryLarge, heavyTail = heavyTail)
}

# The Bayes factor as shown, from its log ("BF10", "BF01", "LogBF10"), as jaspBase .recodeBFtype but from the
# log, so a large value does not overflow before it is inverted. Under a one-sided alternative the same applies
# to BF+0 or BF-0. Under "BF10" (or "BF01") a log above log(.Machine$double.xmax) gives Inf, which JASP shows as
# infinity; "LogBF10" is always finite.
.rocBayesBfValue <- function(logBF, bayesFactorType = c("BF10", "BF01", "LogBF10")) {
  bayesFactorType <- match.arg(bayesFactorType)
  switch(bayesFactorType,
         BF10    = exp(logBF),
         BF01    = exp(-logBF),
         LogBF10 = logBF)
}

# Posterior CDF and quantiles of delta ----
# log(w - u) from log w and log u, for 0 <= u <= w: log w + log1p(-exp(log u - log w)). u > w from rounding
# gives -Inf, not NaN.
.rocBayesLogDiff <- function(logW, logU) {
  out <- logW + log1p(-exp(pmin(0, logU - logW)))
  out[logW == -Inf] <- -Inf
  out
}

# The log of the Rao-Blackwellised mass T_s of the tail region beyond q in each sweep (the tail rule of
# "Convergence and Monte Carlo error of the model"): under H1 Phi((q - M) / sd) (lower) and Phi((M - q) / sd)
# (upper); under H+ the mass of 0 < delta <= q (lower) and Phi((M - q) / sd) (upper); under H- Phi((q - M) / sd)
# (lower) and the mass of q < delta < 0 (upper). A region that is empty (q <= 0 under H+ lower, q >= 0 under H-
# upper) has mass 0.
.rocBayesLogTail <- function(q, M, sdV, side = c("lower", "upper"), hypothesis = c("twoSided", "greater", "less")) {
  side <- match.arg(side)
  hypothesis <- match.arg(hypothesis)
  if (side == "lower") {
    if (hypothesis != "greater")
      return(stats::pnorm((q - M) / sdV, log.p = TRUE))
    if (q <= 0)
      return(rep(-Inf, length(M)))
    return(.rocBayesLogDiff(stats::pnorm(M / sdV, log.p = TRUE), stats::pnorm((M - q) / sdV, log.p = TRUE)))
  }
  if (hypothesis != "less")
    return(stats::pnorm((M - q) / sdV, log.p = TRUE))
  if (q >= 0)
    return(rep(-Inf, length(M)))
  .rocBayesLogDiff(stats::pnorm(-M / sdV, log.p = TRUE), stats::pnorm((q - M) / sdV, log.p = TRUE))
}

# The Rao-Blackwellised posterior CDF F(t) = mean_s Phi((t - M_s) / sqrt(V_s)) ("Posterior of delta and of the
# AUC"). Under H+ the CDF restricted to delta > 0, F+(t) = sum_s T_s(t) / sum_s Phi(M_s / sd_s) with T_s(t) the
# mass of 0 < delta <= t, and 1 - F+(t) = sum_s Phi((M_s - t) / sd_s) / sum_s Phi(M_s / sd_s), for t > 0 (0
# below); under H- the mirror for t < 0 (1 above). Returns the CDF and its upper tail 1 - CDF, each computed on
# its own on the log scale, so neither is 1 minus a number near 1.
.rocBayesCdf <- function(t, M, V, hypothesis = c("twoSided", "greater", "less")) {
  hypothesis <- match.arg(hypothesis)
  sdV <- sqrt(V)
  S <- length(M)
  logMass <- function(x, side) .rocBayesLogSumExp(.rocBayesLogTail(x, M, sdV, side, hypothesis))
  logNorm <- switch(hypothesis,
                    twoSided = log(S),
                    greater  = .rocBayesLogSumExp(stats::pnorm(M / sdV, log.p = TRUE)),
                    less     = .rocBayesLogSumExp(stats::pnorm(-M / sdV, log.p = TRUE)))
  res <- vapply(t, function(x) {
    if (hypothesis == "greater" && x <= 0) return(c(0, 1))
    if (hypothesis == "less" && x >= 0) return(c(1, 0))
    c(exp(logMass(x, "lower") - logNorm), exp(logMass(x, "upper") - logNorm))
  }, numeric(2))
  list(cdf = res[1, ], upper = res[2, ])
}

# The quantiles of delta at the CDF levels alpha, from the Rao-Blackwellised CDF, by uniroot. Each equation is
# solved on the log scale on the side where the target is small: the lower tail, log(sum_s T_s(t)) =
# log(alpha) + log(normaliser), for alpha <= 0.5, and the upper tail with 1 - alpha above. T_s is the tail mass
# of .rocBayesLogTail, so under H+ the lower limit comes from the mass of 0 < delta <= t itself, not from 1 minus
# the upper tail, and under H- the upper limit likewise. The root lies between the smallest and the largest root
# of the single terms, because each term is monotone in t and the sum is between them.
.rocBayesQuantile <- function(alpha, M, V, hypothesis = c("twoSided", "greater", "less")) {
  hypothesis <- match.arg(hypothesis)
  sdV <- sqrt(V)
  S <- length(M)
  logPlus <- stats::pnorm(M / sdV, log.p = TRUE)
  logMinus <- stats::pnorm(M / sdV, lower.tail = FALSE, log.p = TRUE)
  logW <- switch(hypothesis, twoSided = rep(0, S), greater = logPlus, less = logMinus)
  logNorm <- .rocBayesLogSumExp(logW)

  vapply(alpha, function(a) {
    useUpper <- a > 0.5
    if (useUpper) {
      # The upper tail mass beyond t, decreasing in t. Single-term roots: Phi((M - t) / sd) = (1 - a) w under
      # H1 and H+; under H- the mass of t < delta < 0 is w - Phi((t - M) / sd), so Phi((t - M) / sd) = a w.
      target <- log1p(-a)
      roots <- if (hypothesis == "less") M + sdV * stats::qnorm(log(a) + logW, log.p = TRUE)
               else M - sdV * stats::qnorm(target + logW, log.p = TRUE)
      side <- "upper"
      direction <- "downX"
    } else {
      # The lower tail mass up to t, increasing in t. Single-term roots: Phi((t - M) / sd) = a w under H1 and
      # H-; under H+ the mass of 0 < delta <= t is w - Phi((M - t) / sd), so Phi((M - t) / sd) = (1 - a) w.
      target <- log(a)
      roots <- if (hypothesis == "greater") M - sdV * stats::qnorm(log1p(-a) + logW, log.p = TRUE)
               else M + sdV * stats::qnorm(target + logW, log.p = TRUE)
      side <- "lower"
      direction <- "upX"
    }
    f <- function(t) {
      value <- .rocBayesLogSumExp(.rocBayesLogTail(t, M, sdV, side, hypothesis)) - logNorm - target
      # An empty region (mass 0, log -Inf) at a bracket end: a large finite value keeps uniroot working.
      if (value == -Inf) -1e300 else value
    }
    roots <- roots[is.finite(roots)]
    lo <- min(roots)
    hi <- max(roots)
    if (hypothesis == "greater") lo <- max(lo, 0)
    if (hypothesis == "less") hi <- min(hi, 0)
    if (lo == hi)
      return(lo)
    width <- hi - lo
    stats::uniroot(f, c(lo, hi), extendInt = direction, tol = 1e-12 * max(width, 1e-300), maxiter = 1000)$root
  }, numeric(1))
}

# The MCSE of the quantile q at level alpha, on the delta scale, by the delta method on the Rao-Blackwellised CDF
# ("Convergence and Monte Carlo error of the model"): SE(mean h) / fhat(q), with SE of .rocBayesMcseMean and
# fhat(q) = mean_s phi(q; M_s, V_s), not renormalised under H+ or H-. The series h_s is, up to its sign,
# Phi((q - M_s) / sd_s) under H1, Phi((M_s - q) / sd_s) - (1 - alpha) w_s under H+ and Phi((q - M_s) / sd_s) -
# alpha w_s under H-, with w_s = Phi(+-M_s / sd_s); it is formed on the side where no difference near 1 arises,
# with the tail masses T_s of .rocBayesLogTail. Under H+ and H- the series and fhat are divided by max_s w_s, which
# cancels in the ratio.
.rocBayesQuantileMcse <- function(q, alpha, M, V, chain, hypothesis = c("twoSided", "greater", "less")) {
  hypothesis <- match.arg(hypothesis)
  sdV <- sqrt(V)
  logW <- switch(hypothesis,
                 twoSided = rep(0, length(M)),
                 greater  = stats::pnorm(M / sdV, log.p = TRUE),
                 less     = stats::pnorm(-M / sdV, log.p = TRUE))
  scale <- max(logW)
  w <- exp(logW - scale)
  if (alpha <= 0.5) {
    h <- exp(.rocBayesLogTail(q, M, sdV, "lower", hypothesis) - scale) - alpha * w
  } else {
    h <- exp(.rocBayesLogTail(q, M, sdV, "upper", hypothesis) - scale) - (1 - alpha) * w
  }
  density <- mean(exp(stats::dnorm(q, M, sdV, log = TRUE) - scale))
  .rocBayesMcseMean(h, chain) / density
}

# The AUC of the model at delta.
.rocBayesAuc <- function(delta) {
  stats::pnorm(delta / sqrt(2))
}


# Convergence ----
# R-hat, the ESS and the Pareto k-hat of Vehtari, Gelman, Simpson, Carpenter and Buerkner (2021) and Vehtari,
# Simpson, Gelman, Yao and Gabry (2024), written out after posterior 1.7.0 (rhat, ess_basic, ess_bulk, ess_tail,
# pareto_khat, .ess, .split_chains, z_scale, autocovariance, gpdfit, ps_tail, ps_tail_length), because posterior is
# not a dependency of this module. x is a draws matrix: iterations in rows, chains in columns.
.rocBayesSplitChains <- function(x) {
  x <- as.matrix(x)
  niter <- nrow(x)
  if (niter == 1L)
    return(x)
  half <- niter / 2
  cbind(x[1:floor(half), , drop = FALSE], x[ceiling(half + 1):niter, , drop = FALSE])
}

# posterior's should_return_NA: a missing or infinite value, or a constant input.
.rocBayesReturnNa <- function(x) {
  anyNA(x) || any(is.infinite(x)) || abs(max(x) - min(x)) < .Machine$double.eps
}

.rocBayesZScale <- function(x) {
  r <- rank(x, ties.method = "average")
  z <- stats::qnorm((r - 3 / 8) / (length(r) - 2 * 3 / 8 + 1))
  dim(z) <- dim(x)
  z
}

.rocBayesRhatBasic <- function(x) {
  if (.rocBayesReturnNa(x))
    return(NA_real_)
  niter <- nrow(x)
  chainMean <- colMeans(x)
  chainVar <- apply(x, 2, stats::var)
  varBetween <- niter * stats::var(chainMean)
  varWithin <- mean(chainVar)
  sqrt((varBetween / varWithin + niter - 1) / niter)
}

# The larger of the bulk R-hat (rank-normalised split R-hat) and the tail R-hat (the same on |x - median|).
.rocBayesRhat <- function(x) {
  x <- as.matrix(x)
  if (.rocBayesReturnNa(x))
    return(NA_real_)
  bulk <- .rocBayesRhatBasic(.rocBayesZScale(.rocBayesSplitChains(x)))
  tail <- .rocBayesRhatBasic(.rocBayesZScale(.rocBayesSplitChains(abs(x - stats::median(x)))))
  max(bulk, tail)
}

# The biased autocovariances of each chain (column) by FFT, scaled to var(x) (N - 1) / N at lag 0, as posterior's
# autocovariance applied to each chain; all chains in one mvfft call.
.rocBayesAutocovariance <- function(x) {
  x <- as.matrix(x)
  N <- nrow(x)
  varx <- apply(x, 2, stats::var)
  M2 <- 2 * stats::nextn(N)
  yc <- rbind(sweep(x, 2, colMeans(x)), matrix(0, M2 - N, ncol(x)))
  ac <- Re(stats::mvfft(abs(stats::mvfft(yc))^2, inverse = TRUE))[1:N, , drop = FALSE]
  out <- sweep(ac, 2, ac[1, ], "/")
  out <- sweep(out, 2, varx * (N - 1) / N, "*")
  out[, varx == 0] <- 0
  out
}

# posterior's .ess: Geyer's initial positive and monotone sequences on the chains as given (no splitting). NA for
# fewer than 3 iterations per chain or a constant input.
.rocBayesEss <- function(x) {
  x <- as.matrix(x)
  nchains <- ncol(x)
  niter <- nrow(x)
  if (niter < 3L || .rocBayesReturnNa(x))
    return(NA_real_)
  acov <- .rocBayesAutocovariance(x)
  acovMeans <- rowMeans(acov)
  meanVar <- acovMeans[1] * niter / (niter - 1)
  varPlus <- meanVar * (niter - 1) / niter
  if (nchains > 1)
    varPlus <- varPlus + stats::var(colMeans(x))

  rho <- rep.int(0, niter)
  t <- 0
  rhoEven <- 1
  rho[t + 1] <- rhoEven
  rhoOdd <- 1 - (meanVar - acovMeans[t + 2]) / varPlus
  rho[t + 2] <- rhoOdd
  while (t < nrow(acov) - 5 && !is.nan(rhoEven + rhoOdd) && (rhoEven + rhoOdd > 0)) {
    t <- t + 2
    rhoEven <- 1 - (meanVar - acovMeans[t + 1]) / varPlus
    rhoOdd <- 1 - (meanVar - acovMeans[t + 2]) / varPlus
    if ((rhoEven + rhoOdd) >= 0) {
      rho[t + 1] <- rhoEven
      rho[t + 2] <- rhoOdd
    }
  }
  maxT <- t
  if (rhoEven > 0)
    rho[maxT + 1] <- rhoEven

  t <- 0
  while (t <= maxT - 4) {
    t <- t + 2
    if (rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]) {
      rho[t + 1] <- (rho[t - 1] + rho[t]) / 2
      rho[t + 2] <- rho[t + 1]
    }
  }
  ess <- nchains * niter
  tauHat <- -1 + 2 * sum(rho[1:maxT]) + rho[maxT + 1]
  tauHat <- max(tauHat, 1 / log10(ess))
  ess / tauHat
}

# ess_basic(x, split = TRUE): the ESS on the split chains.
.rocBayesEssBasic <- function(x) {
  .rocBayesEss(.rocBayesSplitChains(as.matrix(x)))
}

# ess_bulk: the ESS of the rank-normalised split chains.
.rocBayesEssBulk <- function(x) {
  .rocBayesEss(.rocBayesZScale(.rocBayesSplitChains(as.matrix(x))))
}

# ess_tail: the smaller ESS of the indicators of the 5% and 95% quantiles, on the split chains.
.rocBayesEssTail <- function(x) {
  x <- as.matrix(x)
  essAt <- function(prob) {
    if (.rocBayesReturnNa(x))
      return(NA_real_)
    .rocBayesEssBasic((x <= stats::quantile(x, prob)) * 1)
  }
  min(essAt(0.05), essAt(0.95))
}

# The Pareto k-hat of the right tail, as posterior::pareto_khat(x, tail = "right") with its defaults: r_eff =
# ess_tail / S, a tail of 3 sqrt(S / r_eff) draws (S / 5 when S r_eff <= 225, at least 5), and the generalised
# Pareto fit of Zhang and Stephens (2009) with the weakly informative prior of Vehtari et al. (2024). NA for a
# constant input, an NA r_eff, a tail as long as the draws or a constant tail.
.rocBayesParetoKhat <- function(x) {
  x <- as.matrix(x)
  if (.rocBayesReturnNa(x))
    return(NA_real_)
  S <- length(x)
  rEff <- .rocBayesEssTail(x) / S
  if (is.na(rEff))
    return(NA_real_)
  nTail <- floor(if (S * rEff > 225) 3 * sqrt(S / rEff) else S / 5)
  nTail <- max(nTail, 5)
  if (nTail >= S)
    return(NA_real_)
  sorted <- sort.int(as.vector(x))
  ids <- seq(S - nTail + 1, S)
  tail <- sorted[ids]
  if (abs(max(tail) - min(tail)) < .Machine$double.eps)
    return(NA_real_)
  cutoff <- sorted[min(ids) - 1]
  if (cutoff == sorted[min(ids)])
    cutoff <- cutoff - .Machine$double.eps
  .rocBayesGpdKhat(tail - cutoff)
}

# posterior's gpdfit (Zhang and Stephens 2009, section 4) on sorted positive x, returning k with the weakly
# informative prior (k N + 5) / (N + 10). NA when the first quartile is not above the minimum.
.rocBayesGpdKhat <- function(x) {
  N <- length(x)
  prior <- 3
  M <- 30 + floor(sqrt(N))
  jj <- seq_len(M)
  xstar <- x[floor(N / 4 + 0.5)]
  if (!(xstar > x[1]))
    return(NA_real_)
  theta <- 1 / x[N] + (1 - sqrt(M / (jj - 0.5))) / prior / xstar
  k <- rowMeans(log1p(-theta %o% x))
  logLik <- N * (log(-theta / k) - k - 1)
  weights <- exp(logLik - .rocBayesLogSumExp(logLik))
  thetaHat <- sum(theta * weights)
  kHat <- mean(log1p(-thetaHat * x))
  kHat <- (kHat * N + 0.5 * 10) / (N + 10)
  if (is.na(kHat))
    kHat <- Inf
  kHat
}

# The k-hat threshold min(1 - 1 / log10 S, 0.7) (Vehtari et al. 2024, Algorithm 1).
.rocBayesKhatThreshold <- function(S) {
  min(1 - 1 / log10(S), 0.7)
}

# A vector of draws, chain after chain, as an iterations x chains matrix.
.rocBayesDrawsMatrix <- function(x, chain) {
  matrix(x, ncol = length(unique(chain)))
}

# R-hat and the bulk ESS of one series behind a reported number. value is the series as R-hat sees it (log t_s on
# the log scale), positive the same series on its natural positive scale, scaled by its maximum, for the check of
# a series constant up to rounding, which has no defined R-hat (NA for both).
.rocBayesSeriesConvergence <- function(value, chain, positive = value) {
  if (.rocBayesNearlyConstant(positive))
    return(c(rhat = NA_real_, essBulk = NA_real_))
  draws <- .rocBayesDrawsMatrix(value, chain)
  c(rhat = .rocBayesRhat(draws), essBulk = .rocBayesEssBulk(draws))
}

# The tail rule for a credible limit ("Convergence and Monte Carlo error of the model"). T_s is the
# Rao-Blackwellised mass of the tail region beyond the limit q (.rocBayesLogTail). ess is the basic ESS of
# T_s / max_s T_s (the same ESS as T_s; the scaling keeps tiny masses from passing for a constant series), and
# nAlpha = ess (sum T)^2 / (S sum T^2), which is ess x p for a 0/1 series. tailOk: ess >= 400 and nAlpha >= 20 (an
# NA ess fails). sideOk: the side rule under H+ or H- (TRUE under H1); a side rule already computed for the same
# draws and hypothesis may be passed as sideRule, so the summary computes it once. ok: both. These are warning
# triggers only; the limit is always shown.
.rocBayesEffectiveCount <- function(logT, chain) {
  S <- length(logT)
  mx <- max(logT)
  if (!is.finite(mx))
    return(list(ess = NA_real_, n = NA_real_, p = 0))
  x <- exp(logT - mx)
  ess <- .rocBayesEssBasic(.rocBayesDrawsMatrix(x, chain))
  list(ess = ess, n = ess * sum(x)^2 / (S * sum(x^2)), p = exp(mx) * mean(x))
}

# The side rule, under H+ or H-, for the normaliser P_RB+ (or P_RB-), the mean of w_s = Phi(M_s / sd_s) (or
# Phi(-M_s / sd_s)). It holds when the coefficient of variation cv of w_s is at most 0.05 (the MCSE of a mean is
# never larger than the SD of the series, so this covers a constant series and one that is constant up to
# rounding, whose ESS is NA or unstable), or when its relative MCSE is at most 0.05 and nH >= 20, with nH the
# effective count of .rocBayesEffectiveCount for w_s. Here an NA ESS is not a failure in itself.
.rocBayesSideRule <- function(logW, chain) {
  w <- exp(logW - max(logW))
  count <- .rocBayesEffectiveCount(logW, chain)
  cv <- stats::sd(w) / mean(w)
  relativeMcse <- .rocBayesMcseMean(w, chain, ess = count$ess) / mean(w)
  ok <- isTRUE(cv <= 0.05) || (!is.na(count$n) && count$n >= 20 && relativeMcse <= 0.05)
  list(nH = count$n, cv = cv, relativeMcse = relativeMcse, ok = ok)
}

# log w_s, the log mass of the side of the hypothesis in sweep s: log Phi(M_s / sd_s) under H+, log Phi(-M_s / sd_s)
# under H-.
.rocBayesLogSideMass <- function(M, V, hypothesis = c("greater", "less")) {
  hypothesis <- match.arg(hypothesis)
  stats::pnorm(if (hypothesis == "greater") M / sqrt(V) else -M / sqrt(V), log.p = TRUE)
}

.rocBayesTailRule <- function(M, V, chain, q, side = c("lower", "upper"),
                              hypothesis = c("twoSided", "greater", "less"), sideRule = NULL) {
  side <- match.arg(side)
  hypothesis <- match.arg(hypothesis)
  sdV <- sqrt(V)
  logT <- .rocBayesLogTail(q, M, sdV, side, hypothesis)
  tail <- .rocBayesEffectiveCount(logT, chain)
  if (is.null(sideRule))
    sideRule <- if (hypothesis == "twoSided") list(nH = NA_real_, cv = NA_real_, relativeMcse = NA_real_, ok = TRUE)
                else .rocBayesSideRule(.rocBayesLogSideMass(M, V, hypothesis), chain)
  tailOk <- !is.na(tail$ess) && tail$ess >= 400 && tail$n >= 20
  list(ess = tail$ess, nAlpha = tail$n, p = tail$p, nH = sideRule$nH, sideMcse = sideRule$relativeMcse,
       sideCv = sideRule$cv, tailOk = tailOk, sideOk = sideRule$ok, ok = tailOk && sideRule$ok, logT = logT,
       sideRule = sideRule)
}

# Digits ----
# d = max(0, min(3, floor(-log10(2 x MCSE)))) decimals; an MCSE of 0 gives 3 ("Monte Carlo error and digits").
.rocBayesDigits <- function(mcse) {
  d <- pmax(0, pmin(3, floor(-log10(2 * mcse))))
  d[!is.na(mcse) & mcse == 0] <- 3
  d
}

# Posterior summary ----
# The AUC median and credible limits of one marker at ciLevel, under the hypothesis, from the model's draws
# ("Posterior of delta and of the AUC", "Convergence and Monte Carlo error of the model"). Every number is always
# computed and returned (the rule of 2026-12-02: never blank, warn). The flags behind the notes:
# lowerFew and upperFew when a limit fails the tail rule (ESS_T >= 400 and n_alpha >= 20), and sideShort under H+ or
# H- when the side rule fails (the note then names the median and both limits). Every MCSE is on the AUC scale and
# enters mcseMax and the digits. logTail holds the series log T_s of both limits and logSide log w_s (NULL under
# H1), for R-hat.
.rocBayesPosteriorSummary <- function(model, alternative = c("twoSided", "greater", "less"), ciLevel) {
  alternative <- match.arg(alternative)
  levels <- c(median = 0.5, lower = (1 - ciLevel) / 2, upper = (1 + ciLevel) / 2)
  q <- .rocBayesQuantile(levels, model$M, model$V, alternative)
  names(q) <- names(levels)

  # The linearised MCSE, mapped to the AUC scale by the derivative of pnorm(delta / sqrt(2)).
  mcseDelta <- vapply(names(levels), function(name) {
    .rocBayesQuantileMcse(q[[name]], levels[[name]], model$M, model$V, model$chain, alternative)
  }, numeric(1))
  mcseAuc <- mcseDelta * stats::dnorm(q / sqrt(2)) / sqrt(2)

  lowerRule <- .rocBayesTailRule(model$M, model$V, model$chain, q[["lower"]], "lower", alternative)
  upperRule <- .rocBayesTailRule(model$M, model$V, model$chain, q[["upper"]], "upper", alternative,
                                 sideRule = lowerRule$sideRule)
  auc <- .rocBayesAuc(q)

  list(deltaQuantiles = q, median = auc[["median"]], lower = auc[["lower"]], upper = auc[["upper"]],
       mcse = mcseAuc, mcseMax = max(mcseAuc), digits = .rocBayesDigits(mcseAuc),
       lowerFew = !lowerRule$tailOk, upperFew = !upperRule$tailOk, sideShort = !lowerRule$sideOk,
       tailEss = c(lower = lowerRule$ess, upper = upperRule$ess),
       tailShare = c(lower = lowerRule$p, upper = upperRule$p),
       tailCount = c(lower = lowerRule$nAlpha, upper = upperRule$nAlpha), sideCount = lowerRule$nH,
       sideMcse = lowerRule$sideMcse,
       logTail = list(lower = lowerRule$logT, upper = upperRule$logT),
       logSide = if (alternative == "twoSided") NULL else .rocBayesLogSideMass(model$M, model$V, alternative))
}

# R-hat of every series behind a reported number ("Convergence and Monte Carlo error of the model"): the delta draws
# delta_s; the Savage-Dickey terms t_s (on the log scale); the tail masses T_s of the lower and upper limit; and under
# H+ or H- the side masses w_s and the terms x+_s or x-_s of the one-sided Bayes factor. A series constant up to
# rounding is skipped. rhat is the largest R-hat (the table's cell, NA when every series is skipped); rhatHigh is the
# convergence note's trigger: rhat above 1.01, or a bulk ESS below 400 for any series with a defined R-hat.
.rocBayesConvergence <- function(model, bf, post, alternative = c("twoSided", "greater", "less")) {
  alternative <- match.arg(alternative)
  chain <- model$chain
  series <- list(delta = .rocBayesSeriesConvergence(model$delta, chain),
                 logT0 = .rocBayesSeriesConvergence(bf$logT0, chain, .rocBayesScaled(bf$logT0)),
                 tailLower = .rocBayesSeriesConvergence(.rocBayesScaled(post$logTail$lower), chain),
                 tailUpper = .rocBayesSeriesConvergence(.rocBayesScaled(post$logTail$upper), chain))
  if (alternative != "twoSided") {
    logX <- if (alternative == "greater") bf$logXPlus else bf$logXMinus
    series$side <- .rocBayesSeriesConvergence(.rocBayesScaled(post$logSide), chain)
    series$oneSided <- .rocBayesSeriesConvergence(.rocBayesScaled(logX), chain)
  }
  table <- do.call(rbind, series)
  defined <- !is.na(table[, "rhat"])
  rhat <- if (any(defined)) max(table[defined, "rhat"]) else NA_real_
  rhatHigh <- any(defined) && (rhat > 1.01 || any(is.na(table[defined, "essBulk"]) | table[defined, "essBulk"] < 400))
  list(rhat = rhat, rhatHigh = rhatHigh, series = table)
}

# The table row of one marker: Bayes factor, error %, AUC median and limits, R-hat, MCSE and the flags behind
# the notes. A model with a problem gives NA cells and the problem: the only case without numbers.
.rocBayesMarkerRow <- function(model, alternative, ciLevel, bayesFactorType) {
  empty <- list(bf = NA_real_, error = NA_real_, median = NA_real_, lower = NA_real_, upper = NA_real_,
                rhat = NA_real_, mcse = NA_real_, problem = model$problem)
  if (!is.null(model$problem))
    return(empty)
  bf <- .rocBayesBayesFactors(model)
  flags <- .rocBayesBfFlags(bf, alternative)
  post <- .rocBayesPosteriorSummary(model, alternative, ciLevel)
  convergence <- .rocBayesConvergence(model, bf, post, alternative)
  value <- .rocBayesBfValue(bf$logBF[[alternative]], bayesFactorType)
  list(bf = value, logBF = bf$logBF[[alternative]], bfInfinite = is.infinite(value),
       error = bf$error[[alternative]], median = post$median, lower = post$lower, upper = post$upper,
       rhat = convergence$rhat, mcse = post$mcseMax, digits = post$digits, problem = NULL,
       imprecise = flags$imprecise, veryLarge = flags$veryLarge, rhatHigh = convergence$rhatHigh,
       lowerFew = post$lowerFew, upperFew = post$upperFew, sideShort = post$sideShort,
       separation = model$separation, separationNote = .rocBayesSeparationNote(model$separation, alternative))
}

# Robustness check ----
# The grid of jaspTTests' robustness plot.
.rocBayesRobustnessGrid <- function(priorWidth) {
  if (priorWidth > 1.5)
    return(seq(0.0005, 2, length.out = 535))
  seq(0.0005, 1.5, length.out = 400)
}

# The importance sampling diagnostics of a positive series x (weights omega_s(r) or one-sided terms x_s(r)), given
# on the log scale ("Robustness check", Warnings): the Kish ESS (sum x)^2 / sum x^2, R_eff = min(1, ESS(x) / S)
# with the ESS by .rocBayesEssBasic on the split chains (1 for a series constant up to rounding, or an NA ESS), the
# corrected ESS R_eff x Kish, and the Pareto k-hat of the right tail. flagged: the corrected ESS below 400 or k-hat
# above the threshold; never for a series constant up to rounding, and an NA k-hat does not flag. With
# shortCircuit = TRUE, k-hat (which costs two more ESS) is not computed (NA) once the corrected ESS has flagged.
.rocBayesWeightDiagnostics <- function(logX, chain, threshold, shortCircuit = FALSE) {
  x <- .rocBayesScaled(logX)
  S <- length(x)
  kish <- sum(x)^2 / sum(x^2)
  if (.rocBayesNearlyConstant(x))
    return(c(kish = kish, rEff = 1, ess = kish, khat = NA_real_, flagged = 0))
  draws <- .rocBayesDrawsMatrix(x, chain)
  essX <- .rocBayesEssBasic(draws)
  rEff <- if (is.na(essX)) 1 else min(1, essX / S)
  if (shortCircuit && rEff * kish < 400)
    return(c(kish = kish, rEff = rEff, ess = rEff * kish, khat = NA_real_, flagged = 1))
  khat <- .rocBayesParetoKhat(draws)
  flagged <- rEff * kish < 400 || (!is.na(khat) && khat > threshold)
  c(kish = kish, rEff = rEff, ess = rEff * kish, khat = khat, flagged = as.numeric(flagged))
}

# The Bayes factors at the prior widths `widths`, from the draws under r0 = priorWidth ("Robustness check"), with
# the y-only terms of .rocBayesBayesFactors.
#
# Two-sided: BF10(r) = BF10(r0) x mean_s omega_s(r), omega_s(r) = psi_r(d_s) / psi_r0(d_s). One-sided: Lambda(r) =
# log sum_s psi+_r(d_s) / psi_r0(d_s) - log sum_s psi-_r(d_s) / psi_r0(d_s), with log psi+-_r(d_s) = log psi_r(d_s) +
# plogis(+-LO_r(d_s), log.p = TRUE), LO_r interpolated by .rocBayesSideLogOddsInterpolated (at r0 the trapezoid at
# every d_s, the table's values); log BF+0(r) = log BF10(r) + log 2 + plogis(Lambda(r), log.p = TRUE), and BF-0(r)
# with -Lambda(r). No anchor: at r0 every weight is 1 and the curve is the table's value.
#
# Every width has a number. A width is flagged (warning only): two-sided, when the weights omega_s(r) fail
# .rocBayesWeightDiagnostics; one-sided, also when the terms x_s(r) on the hypothesis's side, or the table's terms
# x_s(r0), fail it. r0 is never flagged.
#
# oneSided names the one-sided hypotheses whose flags are computed. The flag column and the flaggedRuns entry of a
# one-sided hypothesis not named are NA and NULL, so a caller cannot read flags that were not computed. The plot
# passes the one hypothesis it shows.
#
# details = FALSE (the plot) computes only what the plot and its note need: the curves and the flags, with k-hat
# skipped once a width is flagged by the corrected ESS (the khat column is then NA there). details = TRUE (the
# validation and the tests) adds the MCSE columns (the delta method, which linearises each log Bayes factor into
# one series, and .rocBayesMcseMean; the plot shows no MCSE), the MCSE of the shape log BF(r) - log BF(r0) per
# hypothesis (mcseShape10, mcseShapePlus, mcseShapeMinus), and computes k-hat at every width. The flags are the
# same either way.
#
# Without `widths`: the plot's grid, then r0 (mark "user"), 1 ("wide") and sqrt(2) ("ultrawide"). flaggedRuns gives
# per hypothesis the runs of consecutive flagged grid widths (for the note), maximum the largest log Bayes factor
# over the grid, with its width, and allFinite whether exp(log BF) is finite at every grid width (else the plot error
# "Some Bayes factors were infinite"). levelUncertain gives per hypothesis whether the table's Bayes factor carries the
# very large or the imprecise-estimate note (.rocBayesBfFlags): the curve passes through it at r0, so its level
# carries that error while its shape, log BF(r) - log BF(r0), does not; the robustness plot then gets its own note.
.rocBayesRobustness <- function(model, bf = .rocBayesBayesFactors(model), widths = NULL,
                                oneSided = c("greater", "less"), details = FALSE) {
  oneSided <- intersect(oneSided, c("greater", "less"))
  r0 <- model$priorWidth
  if (is.null(widths)) {
    grid <- .rocBayesRobustnessGrid(r0)
    widths <- c(grid, r0, 1, sqrt(2))
    mark <- c(rep("grid", length(grid)), "user", "wide", "ultrawide")
  } else {
    mark <- rep("grid", length(widths))
  }
  S <- length(model$d)
  chain <- model$chain
  d <- model$d
  sigmaD <- sqrt(1 / model$m + 1 / model$n)
  logPsi0 <- bf$logPsi0
  threshold <- .rocBayesKhatThreshold(S)
  xGrid <- .rocBayesOddsGrid(d, sigmaD)
  h0 <- if (details) -.rocBayesRelative(bf$logT0) else NULL
  flagOf <- function(logX)
    .rocBayesWeightDiagnostics(logX, chain, threshold, shortCircuit = !details)[["flagged"]] == 1
  ownAtR0 <- c(greater = "greater" %in% oneSided && flagOf(bf$logXPlus),
               less = "less" %in% oneSided && flagOf(bf$logXMinus))

  n <- length(widths)
  out <- data.frame(r = widths, mark = mark, logBF10 = NA_real_, logBFPlus = NA_real_, logBFMinus = NA_real_,
                    logOdds = NA_real_, kish = NA_real_, rEff = NA_real_, weightEss = NA_real_, khat = NA_real_,
                    flagged = FALSE, flaggedGreater = if ("greater" %in% oneSided) FALSE else NA,
                    flaggedLess = if ("less" %in% oneSided) FALSE else NA, stringsAsFactors = FALSE)
  if (details) {
    out$mcseLogBF10 <- out$mcseLogBFPlus <- out$mcseLogBFMinus <- NA_real_
    out$mcseOneSidedPlus <- out$mcseOneSidedMinus <- NA_real_
    out$mcseShape10 <- out$mcseShapePlus <- out$mcseShapeMinus <- NA_real_
  }
  for (i in seq_len(n)) {
    r <- widths[i]
    atR0 <- r == r0
    if (atR0) {
      logOmega <- rep(0, S)
      logOdds <- bf$logOdds0
    } else {
      logOmega <- .rocBayesLogVoigt(d, r, sigmaD) - logPsi0
      logOdds <- .rocBayesSideLogOddsInterpolated(d, r, sigmaD, xGrid)
    }
    logXPlus <- logOmega + stats::plogis(logOdds, log.p = TRUE)
    logXMinus <- logOmega + stats::plogis(-logOdds, log.p = TRUE)
    logBF10 <- bf$logBF10 + .rocBayesLogSumExp(logOmega) - log(S)
    lambda <- .rocBayesLogSumExp(logXPlus) - .rocBayesLogSumExp(logXMinus)
    out$logBF10[i] <- logBF10
    out$logOdds[i] <- lambda
    out$logBFPlus[i] <- logBF10 + log(2) + stats::plogis(lambda, log.p = TRUE)
    out$logBFMinus[i] <- logBF10 + log(2) + stats::plogis(-lambda, log.p = TRUE)

    if (details) {
      # MCSE. log BF10(r) = const - log mean(t) + log mean(omega), linearised as h10; Lambda(r) = log mean(x+) -
      # log mean(x-), linearised as hOdds, with each side kept as a series of its own. The derivative of
      # log plogis(L) is plogis(-L), so the one-sided terms have the MCSEs plogis(-L) and plogis(L) times that of L.
      h10 <- h0 + .rocBayesRelative(logOmega)
      hOdds <- .rocBayesRelative(logXPlus) - .rocBayesRelative(logXMinus)
      mcseOdds <- .rocBayesMcseMean(hOdds, chain)
      out$mcseLogBF10[i] <- .rocBayesMcseMean(h10, chain)
      out$mcseLogBFPlus[i] <- .rocBayesMcseMean(h10 + stats::plogis(-lambda) * hOdds, chain)
      out$mcseLogBFMinus[i] <- .rocBayesMcseMean(h10 - stats::plogis(lambda) * hOdds, chain)
      out$mcseOneSidedPlus[i] <- stats::plogis(-lambda) * mcseOdds
      out$mcseOneSidedMinus[i] <- stats::plogis(lambda) * mcseOdds
      # The shape, log BF(r) - log BF(r0), without the table's error: log mean(omega) for BF10, and
      # log mean(x+(r)) - log mean(x+(r0)) for BF+0 (x+ + x- = omega), likewise for BF-0.
      out$mcseShape10[i] <- if (atR0) 0 else .rocBayesMcseMean(.rocBayesRelative(logOmega), chain)
      out$mcseShapePlus[i] <- if (atR0) 0 else
        .rocBayesMcseMean(.rocBayesRelative(logXPlus) - .rocBayesRelative(bf$logXPlus), chain)
      out$mcseShapeMinus[i] <- if (atR0) 0 else
        .rocBayesMcseMean(.rocBayesRelative(logXMinus) - .rocBayesRelative(bf$logXMinus), chain)
    }

    # Warnings; the user's width is never flagged. A one-sided width already flagged by the two-sided weights or by
    # the terms at r0 needs no diagnostics of its own terms.
    weights <- .rocBayesWeightDiagnostics(logOmega, chain, threshold, shortCircuit = !details)
    out$kish[i] <- weights[["kish"]]
    out$rEff[i] <- weights[["rEff"]]
    out$weightEss[i] <- weights[["ess"]]
    out$khat[i] <- weights[["khat"]]
    if (!atR0) {
      out$flagged[i] <- weights[["flagged"]] == 1
      if ("greater" %in% oneSided)
        out$flaggedGreater[i] <- out$flagged[i] || ownAtR0[["greater"]] || flagOf(logXPlus)
      if ("less" %in% oneSided)
        out$flaggedLess[i] <- out$flagged[i] || ownAtR0[["less"]] || flagOf(logXMinus)
    }
  }

  onGrid <- out$mark == "grid"
  columns <- c(twoSided = "logBF10", greater = "logBFPlus", less = "logBFMinus")
  flagColumns <- c(twoSided = "flagged", greater = "flaggedGreater", less = "flaggedLess")
  flaggedRuns <- lapply(names(flagColumns), function(h) {
    if (h != "twoSided" && !(h %in% oneSided))
      return(NULL)
    .rocBayesFlaggedRuns(out$r[onGrid], out[[flagColumns[[h]]]][onGrid])
  })
  names(flaggedRuns) <- names(flagColumns)
  maximum <- lapply(columns, function(column) {
    if (!any(onGrid))
      return(list(r = NA_real_, logBF = NA_real_))
    i <- which(onGrid)[which.max(out[[column]][onGrid])]
    list(r = out$r[i], logBF = out[[column]][i])
  })
  allFinite <- vapply(columns, function(column) all(is.finite(exp(out[[column]][onGrid]))), logical(1))

  levelUncertain <- vapply(names(columns), function(h) {
    flags <- .rocBayesBfFlags(bf, h)
    flags$imprecise || flags$veryLarge != "none"
  }, logical(1))

  list(curve = out, flaggedRuns = flaggedRuns, maximum = maximum, allFinite = allFinite,
       levelUncertain = levelUncertain,
       atPriorWidth = c(twoSided = bf$logBF[["twoSided"]], greater = bf$logBF[["greater"]],
                        less = bf$logBF[["less"]]))
}

# The runs of consecutive flagged widths, in the order of r: a data frame with the first and the last width of
# each run (equal for a single width). No rows when no width is flagged.
.rocBayesFlaggedRuns <- function(r, flagged) {
  ord <- order(r)
  r <- r[ord]
  on <- flagged[ord]
  if (!any(on))
    return(data.frame(from = numeric(0), to = numeric(0)))
  starts <- which(on & !c(FALSE, on[-length(on)]))
  ends <- which(on & !c(on[-1], FALSE))
  data.frame(from = r[starts], to = r[ends])
}

