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

# The binormal model with unequal variances behind the assumption checks of the Bayesian ROC Curve
# (dev/interface.md, "Assumption checks (opt-in)", "Binormal model with unequal variances"): the extended sampler,
# the slope table and the binormal plot with the model's curve and its posterior predictive band. Pure R.
#
# Conventions. The marker is oriented (higher values point to positive). Controls have latent values
# N(-mu / 2, 1) and cases N(mu / 2, sigma^2); b = 1 / sigma, t = log sigma, kappa = sqrt((1 + sigma^2) / 2) and
# delta = mu / kappa, which carries the Cauchy prior of the main model. vartheta = sigma^2 / (1 + sigma^2) ~ Beta(1, 1).

# The prior of t ----
# log pi_t(t) = log(2 vartheta (1 - vartheta)) with vartheta = logistic(2 t), written as log 2 - 2 log(1 + cosh(2 t))
# + log 2 ... in the stable form log(2) + plogis(2 t, log.p = TRUE) + plogis(-2 t, log.p = TRUE).
.rocBayesBinormalLogPriorT <- function(t) {
  log(2) + stats::plogis(2 * t, log.p = TRUE) + stats::plogis(-2 * t, log.p = TRUE)
}

# log N(mu; 0, g kappa^2) up to its constant -log(2 pi) / 2, with kappa2 = (1 + sigma^2) / 2.
.rocBayesBinormalLogMuPrior <- function(mu, g, kappa2) {
  -0.5 * log(g * kappa2) - mu * mu / (2 * g * kappa2)
}

# Weighted hinge moves ----
# The hinge moves of step 2 of the binormal sweep: the moves of .rocBayesHingeMoves with the latent precisions w_i
# (1 for a control, 1 / sigma^2 for a case) as weights, A_h = sum w_i u_i^2 and B_h = sum w_i u_i (m_i - z_j).
# Written so that with every w_i exactly 1 each sum is bitwise the existing one: (u * u) * 1 = u * u and
# (u * (m - z_j)) * 1 = u * (m - z_j) exactly.
.rocBayesBinormalHingeMoves <- function(z, mu, prec, u, e) {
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
    p <- prec[side]
    A <- sum(w * w * p)
    B <- sum(w * (mu[side] - zj) * p)
    lambda <- .rocBayesHingeMode(A, B, k)
    sdT <- 1 / sqrt(A * lambda * lambda + k)
    modeT <- log(lambda)
    t1 <- modeT + sdT * e[h]
    lambda1 <- exp(t1)
    logRatio <- k * t1 - A * (lambda1 * lambda1 - 1) / 2 + B * (lambda1 - 1) - (modeT^2 / sdT^2 - e[h]^2) / 2
    if (log(u[2L * H + h]) < logRatio) {
      z[side] <- zj + lambda1 * w
      accepted <- accepted + 1L
    }
  }
  list(z = z, accepted = accepted)
}

# The sigma step ----
# Step 3: an independence Metropolis-Hastings step for sigma given z, mu and g. The proposal sigma'^2 ~
# Inverse-Gamma(m / 2, SS / 2), SS = sum over cases of (z_i - mu / 2)^2, is the conditional from the cases' latent
# values alone under a flat prior on log sigma^2; the acceptance ratio is [pi_t(t') N(mu; 0, g kappa'^2)] /
# [pi_t(t) N(mu; 0, g kappa^2)]. Draws: rgamma(1), then runif(1).
.rocBayesBinormalSigmaStep <- function(sigma, zCases, mu, g) {
  m <- length(zCases)
  resid <- zCases - mu / 2
  SS <- sum(resid * resid)
  sigma2New <- 1 / stats::rgamma(1, shape = m / 2, rate = SS / 2)
  u <- stats::runif(1)
  if (!(is.finite(sigma2New) && sigma2New > 0))
    return(list(sigma = sigma, accepted = FALSE))
  tOld <- log(sigma)
  tNew <- 0.5 * log(sigma2New)
  logRatio <- .rocBayesBinormalLogPriorT(tNew) + .rocBayesBinormalLogMuPrior(mu, g, (1 + sigma2New) / 2) -
    .rocBayesBinormalLogPriorT(tOld) - .rocBayesBinormalLogMuPrior(mu, g, (1 + sigma * sigma) / 2)
  if (log(u) < logRatio)
    return(list(sigma = sqrt(sigma2New), accepted = TRUE))
  list(sigma = sigma, accepted = FALSE)
}

# The ASIS move ----
# Step 4, the candidate of decision Q4: the ancillary step of an ancillarity-sufficiency interweaving (Yu and Meng
# 2011), after the sufficient step 3. With x_i = (z_i - mu / 2) / sigma held fixed for the cases and the controls'
# latent values fixed, the conditional of sigma is the prior pi_t(t) times N(mu; 0, g kappa^2), restricted to the
# sigma that keep every case between the largest control value of the tie groups below its group and the smallest
# of the groups above (the cases keep their order among themselves under any sigma > 0). The Jacobian sigma^m of
# z -> x cancels the cases' normal densities. Under Beta(1, 1) the prior of vartheta is uniform, so
# vartheta' ~ U(vartheta_lo, vartheta_hi) is a draw from the restricted prior, and the step accepts it with
# N(mu; 0, g kappa'^2) / N(mu; 0, g kappa^2): an exact independence Metropolis-Hastings step for that conditional.
# Draws: runif(1), then runif(1). isCase, group and ends describe the sorted persons; caseMaxBelow and caseMinAbove
# are computed here from z.
.rocBayesBinormalAsisStep <- function(sigma, z, mu, g, isCase, group, ends, starts) {
  u <- stats::runif(2)
  zControl <- ifelse(isCase, -Inf, z)
  maxUpTo <- cummax(zControl)[ends]           # the largest control value up to the end of each group
  zControl2 <- ifelse(isCase, Inf, z)
  minFrom <- rev(cummin(rev(zControl2)))[starts]  # the smallest control value from the start of each group
  K <- length(ends)
  gCase <- group[isCase]
  lo <- c(-Inf, maxUpTo)[gCase]               # groups below: index g - 1 of maxUpTo, shifted by the leading -Inf
  hi <- c(minFrom[-1], Inf)[gCase]
  x <- (z[isCase] - mu / 2) / sigma
  a <- lo - mu / 2
  b <- hi - mu / 2
  sLo <- 0
  sHi <- Inf
  pos <- x > 0
  neg <- x < 0
  if (any(pos)) {
    sLo <- max(sLo, a[pos] / x[pos])
    sHi <- min(sHi, b[pos] / x[pos])
  }
  if (any(neg)) {
    sLo <- max(sLo, b[neg] / x[neg])
    sHi <- min(sHi, a[neg] / x[neg])
  }
  # The current sigma lies in [sLo, sHi] up to rounding.
  sLo <- min(sLo, sigma)
  sHi <- max(sHi, sigma)
  # vartheta = sigma^2 / (1 + sigma^2), on the logit scale 2 t, so that both ends keep their precision.
  lLo <- if (sLo > 0) 2 * log(sLo) else -Inf
  lHi <- if (is.finite(sHi)) 2 * log(sHi) else Inf
  pLo <- stats::plogis(lLo)
  pHi <- stats::plogis(lHi)
  qLo <- stats::plogis(-lLo)
  qHi <- stats::plogis(-lHi)
  # vartheta' uniform on (pLo, pHi): its logit, from the side that keeps precision.
  if (pHi <= 0.5) {
    v <- pLo + u[1] * (pHi - pLo)
    l <- stats::qlogis(v)
  } else if (pLo >= 0.5) {
    w <- qLo - u[1] * (qLo - qHi)       # 1 - vartheta'
    l <- -stats::qlogis(w)
  } else {
    v <- pLo + u[1] * (pHi - pLo)
    l <- stats::qlogis(v)
  }
  l <- min(max(l, lLo), lHi)
  sigmaNew <- exp(l / 2)
  if (!(is.finite(sigmaNew) && sigmaNew > 0))
    return(list(sigma = sigma, z = z, accepted = FALSE))
  logRatio <- .rocBayesBinormalLogMuPrior(mu, g, (1 + sigmaNew * sigmaNew) / 2) -
    .rocBayesBinormalLogMuPrior(mu, g, (1 + sigma * sigma) / 2)
  if (!(log(u[2]) < logRatio))
    return(list(sigma = sigma, z = z, accepted = FALSE))
  zNew <- mu / 2 + sigmaNew * x
  z[isCase] <- pmin(pmax(zNew, lo), hi)
  list(sigma = sigmaNew, z = z, accepted = TRUE)
}

# The sampler ----
# The binormal sweep of "The sampler" ("Binormal model with unequal variances"), for one marker. cases and controls
# are oriented, and .rocBayesProblem() must be NULL. The caller sets the seed (.setSeedJASP before each marker).
#
# One sweep: 1. latent values by blocks, standardised by s_i and clamped on the z scale where s_i != 1;
# 2. H weighted hinge moves; 3. the sigma step; 4. the extra move, if any ("asis"); 5. mu | y, g, sigma ~ N(M, V)
# with d the difference of the class means, sigma_d^2 = 1 / n + sigma^2 / m, P = g kappa^2, M = P d / (P + sigma_d^2),
# V = P sigma_d^2 / (P + sigma_d^2); 6. the weighted shift move; 6b. the interweaving move of mu
# (.rocBayesInterweaveStep), when on: with move = "auto", the default, exactly under perfect separation (decision S1);
# 7. g | delta ~ Inverse-Gamma(1, (delta^2 + r^2) / 2)
# with delta = mu / kappa; 8. the scale move on (z, mu).
#
# Random numbers per chain: rnorm(N) for the start values, rnorm(1) for mu; sigma = 1 and g = 1 with no draw. Per
# sweep: runif for the odd tie groups, runif for the even ones, runif(3 H) and rnorm(H) for the hinge moves,
# rgamma(1) and runif(1) for the sigma step, runif(2) for the ASIS move (when on), rnorm(1) for mu, rnorm(1) for
# the shift, runif(1) for the interweaving move of mu (step 6b, when on), rgamma(1) for g, rgamma(1) for the scale.
#
# fixSigma = TRUE switches off steps 3 and 4 and keeps sigma = 1: the sweep then draws the same random numbers in the
# same order as .rocBayesSampler and, by the bitwise forms below, gives identical draws (the nesting test).
#
# start (decision T1): a list with one state per chain (z, mu, sigma, g), as returned in $state. The chains then
# continue from those states: no start values are drawn and warmup should be 0, so the kept sweeps continue each chain
# where it stopped. The chains are still run one after the other.
#
# Returns, per kept sweep, chain after chain: delta (mu / kappa after step 5), t (log sigma), d, M / kappa^2... as
# "Chains, warm-up, seeds and states": delta, t, d, Mk = M / kappa, Vk = V / kappa^2; the chain index; and the
# acceptance rates of the sigma step, the extra move and the hinge moves.
.rocBayesBinormalSampler <- function(cases, controls, priorWidth, samples, nChains = .rocBayesChains,
                                     warmup = .rocBayesWarmup(samples), nHinges = .rocBayesHinges,
                                     fixSigma = FALSE, move = c("auto", "none", "asis", "interweave"), start = NULL) {
  move <- .rocBayesResolveMove(match.arg(move), cases, controls)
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
  group <- ties$group
  iOdd <- ties$odd
  iEven <- ties$even
  gOdd <- ties$group[iOdd]
  gEven <- ties$group[iEven]
  epsOdd <- eps[iOdd]
  epsEven <- eps[iEven]
  caseOdd <- isCase[iOdd]
  caseEven <- isCase[iEven]
  halfEps <- eps / 2
  r2 <- priorWidth^2
  shapeScale <- (N + 1) / 2
  useAsis <- !fixSigma && move == "asis"

  S <- nChains * samples
  out <- list(delta = numeric(S), t = numeric(S), d = numeric(S), Mk = numeric(S), Vk = numeric(S),
              chain = rep(seq_len(nChains), each = samples))

  pos <- 0L
  hingeAccepted <- 0
  sigmaAccepted <- 0
  moveAccepted <- 0
  state <- vector("list", nChains)
  for (chain in seq_len(nChains)) {
    if (is.null(start)) {
      z <- sort(stats::rnorm(N))[ties$startIndex]
      mu <- stats::rnorm(1)
      sigma <- 1
      g <- 1
    } else {
      z <- start[[chain]]$z
      mu <- start[[chain]]$mu
      sigma <- start[[chain]]$sigma
      g <- start[[chain]]$g
    }

    for (sweep in seq_len(warmup + samples)) {
      # The per-person SD s_i and precision w_i: 1 for a control, sigma and 1 / sigma^2 for a case. With sigma = 1
      # every value is exactly 1.
      sigma2 <- sigma * sigma
      s <- ifelse(isCase, sigma, 1)
      prec <- ifelse(isCase, 1 / sigma2, 1)

      # 1. Latent values, odd tie groups then even ones, standardised by s_i.
      groupMax <- cummax(z)[ends]
      groupMin <- rev(cummin(rev(z)))[starts]
      mOdd <- epsOdd * (mu / 2)
      sOdd <- s[iOdd]
      lo <- c(-Inf, groupMax)[gOdd]
      hi <- c(groupMin[-1], Inf)[gOdd]
      zNew <- mOdd + sOdd * .rocBayesRtnorm((lo - mOdd) / sOdd, (hi - mOdd) / sOdd)
      if (sigma != 1) {
        clamp <- caseOdd
        zNew[clamp] <- pmin(pmax(zNew[clamp], lo[clamp]), hi[clamp])
      }
      z[iOdd] <- zNew

      groupMax <- cummax(z)[ends]
      groupMin <- rev(cummin(rev(z)))[starts]
      mEven <- epsEven * (mu / 2)
      sEven <- s[iEven]
      lo <- c(-Inf, groupMax)[gEven]
      hi <- c(groupMin[-1], Inf)[gEven]
      zNew <- mEven + sEven * .rocBayesRtnorm((lo - mEven) / sEven, (hi - mEven) / sEven)
      if (sigma != 1) {
        clamp <- caseEven
        zNew[clamp] <- pmin(pmax(zNew[clamp], lo[clamp]), hi[clamp])
      }
      z[iEven] <- zNew

      # 2. Weighted hinge moves.
      if (nHinges > 0L) {
        hinge <- .rocBayesBinormalHingeMoves(z, halfEps * mu, prec, stats::runif(3L * nHinges),
                                             stats::rnorm(nHinges))
        z <- hinge$z
        hingeAccepted <- hingeAccepted + hinge$accepted
      }

      if (!fixSigma) {
        # 3. The sigma step.
        step <- .rocBayesBinormalSigmaStep(sigma, z[isCase], mu, g)
        sigma <- step$sigma
        sigmaAccepted <- sigmaAccepted + step$accepted

        # 4. The extra move.
        if (useAsis) {
          step <- .rocBayesBinormalAsisStep(sigma, z, mu, g, isCase, group, ends, starts)
          sigma <- step$sigma
          z <- step$z
          moveAccepted <- moveAccepted + step$accepted
        }
        sigma2 <- sigma * sigma
        prec <- ifelse(isCase, 1 / sigma2, 1)
      }

      # 5. mu | y, g, sigma ~ N(M, V). 1 / n + sigma^2 / m is 1 / m + 1 / n exactly at sigma = 1, and kappa^2 = 1.
      kappa2 <- (1 + sigma2) / 2
      kappa <- sqrt(kappa2)
      sigma2d <- 1 / n + sigma2 / m
      P <- g * kappa2
      d <- sum(z[isCase]) / m - sum(z[isControl]) / n
      M <- P * d / (P + sigma2d)
      V <- P * sigma2d / (P + sigma2d)
      mu <- stats::rnorm(1, M, sqrt(V))
      delta <- mu / kappa

      if (sweep > warmup) {
        pos <- pos + 1L
        out$delta[pos] <- delta
        out$t[pos] <- log(sigma)
        out$d[pos] <- d
        out$Mk[pos] <- M / kappa
        out$Vk[pos] <- V / kappa2
      }

      # 6. Shift move: c ~ N(-mean(w r) / mean(w), 1 / sum(w)), r = z - m; with w = 1 this is -mean(r), 1 / N.
      resid <- z - halfEps * mu
      shift <- stats::rnorm(1, -mean(prec * resid) / mean(prec), sqrt(1 / sum(prec)))
      z <- z + shift
      resid <- resid + shift

      # 6b. The interweaving move, when on: mu given the residuals, sigma and g (prior N(0, g kappa^2)); the
      # residuals stay, so step 8's Q uses them with the new delta.
      if (useInterweave) {
        step <- .rocBayesInterweaveStep(z, mu, sqrt(g * kappa2), halfEps, isCase, group, ends, starts)
        mu <- step$theta
        z <- step$z
        delta <- mu / kappa
      }

      # 7. g | delta ~ Inverse-Gamma(1, (delta^2 + r^2) / 2).
      g <- 1 / stats::rgamma(1, shape = 1, rate = (delta^2 + r2) / 2)

      # 8. Scale move on (z, mu): Q = sum w r^2 + delta^2 / g.
      Q <- sum(prec * resid^2) + delta^2 / g
      factor <- sqrt(stats::rgamma(1, shape = shapeScale, rate = Q / 2))
      z <- factor * z
      mu <- factor * mu
    }
    state[[chain]] <- list(z = z, mu = mu, sigma = sigma, g = g)
  }

  sweeps <- nChains * (warmup + samples)
  out$hingeAcceptance <- if (nHinges > 0L) hingeAccepted / (sweeps * nHinges) else NA_real_
  out$sigmaAcceptance <- if (fixSigma) NA_real_ else sigmaAccepted / sweeps
  out$moveAcceptance <- if (useAsis) moveAccepted / sweeps else NA_real_
  out$move <- if (fixSigma) "fixed" else move
  out$sweeps <- sweeps
  out$state <- state
  out$nChains <- nChains
  out$samples <- samples
  out$m <- m
  out$n <- n
  out$priorWidth <- priorWidth
  out
}

# The moves of the module's binormal sweep: no extra move in step 4 (decision Q4: ASIS failed the ESS per second
# rule; see "The sampler" and the validation row "Sampler moves"), and the interweaving move of step 6b exactly under
# perfect separation (decision S1). "auto" means both.
.rocBayesBinormalMove <- "auto"

# The cap of the extended run (decision T1): at most this many times the user's samples per chain.
.rocBayesBinormalExtendCap <- 4L

# One marker ----
# Orientation, the problem check, the sampler, the extended run of decision T1, and the flags behind the notes: the
# separation side (as the main model, .rocBayesSeparation), a marker with exactly two distinct values in the pooled
# data, and heavy ties. ciLevel is the level of the slope table's interval, whose tail rule is part of the trigger of
# the extension. Returns list(problem) when the model cannot run.
.rocBayesBinormalFitModel <- function(cases, controls, direction, priorWidth, samples, move = .rocBayesBinormalMove,
                                      ciLevel = 0.95, extend = TRUE) {
  values <- .rocBayesOrient(cases, controls, direction)
  problem <- .rocBayesProblem(values$cases, values$controls)
  if (!is.null(problem))
    return(list(problem = problem))
  model <- .rocBayesBinormalSampler(values$cases, values$controls, priorWidth, samples, move = move)
  model$separation <- .rocBayesSeparation(values$cases, values$controls)
  pooled <- c(values$cases, values$controls)
  model$twoValues <- length(unique(pooled)) == 2L
  model$heavyTies <- .rocBayesHeavyTies(pooled)
  model$convergence <- .rocBayesBinormalConvergence(model)
  model$requestedSamples <- samples
  model$extended <- FALSE
  if (extend) {
    factor <- .rocBayesBinormalExtendFactor(model, ciLevel)
    if (factor > 1L) {
      more <- .rocBayesBinormalSampler(values$cases, values$controls, priorWidth, (factor - 1L) * samples, warmup = 0L,
                                       move = move, start = model$state)
      model <- .rocBayesBinormalJoin(model, more)
      model$convergence <- .rocBayesBinormalConvergence(model)
      model$extended <- TRUE
    }
  }
  model
}

# Heavy ties, for the wording of the notes of decision T1 (provisional): the largest tie group holds more than half
# of the persons, or the pooled marker has at most three distinct values. The heavily tied data of the hardening
# measurements (three categories, a point mass of 80% or more) meet it; five or more equal-frequency categories do not.
.rocBayesHeavyTies <- function(pooled) {
  counts <- table(pooled)
  length(counts) <= 3L || max(counts) > length(pooled) / 2
}

# The run length of decision T1: samples x factor per chain in all, with factor = ceiling(400 / the smallest relevant
# ESS), at least 2 and at most .rocBayesBinormalExtendCap, when the binormal notes' condition holds after the default
# run; 1 otherwise. The condition is the one the notes check: the convergence note (Rhat above 1.01, or a bulk ESS of t
# or delta below 400 or not defined) or the tail rule failing on a limit of b at ciLevel. The relevant ESS are the bulk
# ESS of t and delta and, for each limit of b, min(ESS_T, 20 n_alpha), the ESS at which both parts of its tail rule
# (ESS_T >= 400, n_alpha >= 20) would pass if both grew in proportion to the draws. An ESS that is not defined counts
# as 0 (the cap). No extension where more draws cannot help: two distinct values (b is not identified), perfect
# separation, one case or one control.
.rocBayesBinormalExtendFactor <- function(model, ciLevel) {
  if (isTRUE(model$twoValues) || !identical(model$separation, "none") || model$m == 1L || model$n == 1L)
    return(1L)
  s <- .rocBayesBinormalSlopeSummary(model, ciLevel)
  if (!isTRUE(s$rhatHigh) && !s$lowerFew && !s$upperFew)
    return(1L)
  series <- model$convergence$series
  defined <- !is.na(series[, "rhat"])
  ess <- c(series[defined, "essBulk"], pmin(s$tailEss, 20 * s$tailCount))
  ess[is.na(ess)] <- 0
  factor <- if (all(ess > 0)) ceiling(400 / min(ess)) else Inf
  as.integer(min(.rocBayesBinormalExtendCap, max(2, factor)))
}

# The default run and its continuation as one run: per chain, the default run's kept draws and then the
# continuation's, chain after chain, so every summary uses all draws (the warm-up stays excluded).
.rocBayesBinormalJoin <- function(model, more) {
  nChains <- model$nChains
  joinChains <- function(a, b) unlist(lapply(seq_len(nChains), function(k) c(a[model$chain == k], b[more$chain == k])),
                                      use.names = FALSE)
  for (name in c("delta", "t", "d", "Mk", "Vk"))
    model[[name]] <- joinChains(model[[name]], more[[name]])
  samples <- model$samples + more$samples
  model$chain <- rep(seq_len(nChains), each = samples)
  weighted <- function(a, b) (a * model$sweeps + b * more$sweeps) / (model$sweeps + more$sweeps)
  model$hingeAcceptance <- weighted(model$hingeAcceptance, more$hingeAcceptance)
  model$sigmaAcceptance <- weighted(model$sigmaAcceptance, more$sigmaAcceptance)
  model$moveAcceptance <- weighted(model$moveAcceptance, more$moveAcceptance)
  model$sweeps <- model$sweeps + more$sweeps
  model$samples <- samples
  model$state <- more$state
  model
}

# Rhat of the binormal model (decision Q9): the larger of the Rhat of t_s and of delta_s (bulk and folded), and the
# trigger of its note: Rhat above 1.01, or a bulk ESS below 400 for either series. A series constant up to rounding
# is skipped, as in the main table.
.rocBayesBinormalConvergence <- function(model) {
  series <- rbind(t = .rocBayesSeriesConvergence(model$t, model$chain, exp(model$t - max(model$t))),
                  delta = .rocBayesSeriesConvergence(model$delta, model$chain))
  defined <- !is.na(series[, "rhat"])
  rhat <- if (any(defined)) max(series[defined, "rhat"]) else NA_real_
  rhatHigh <- any(defined) && (rhat > 1.01 || any(is.na(series[defined, "essBulk"]) | series[defined, "essBulk"] < 400))
  list(rhat = rhat, rhatHigh = rhatHigh, series = series)
}

# The state ----
# The data, the prior width, the samples and the seed ("Chains, warm-up, seeds and states"), as the main model's
# draws, and ciLevel, because the tail rule of b at that level is part of the trigger of the extended run (decision T1).
.rocBayesBinormalDependencies <- function(options) {
  c(.rocBayesModelDependencies(options), "ciLevel")
}

# Per marker the sampler's draws, with .setSeedJASP before each marker's sampler (rocBayesBinormalModelState). A
# marker without a curve in the classical sense gets list(problem = "noCurve").
.rocBayesBinormalModelState <- function(jaspResults, options) {
  restored <- .rocReadState(jaspResults, "rocBayesBinormalModelState")
  if (!is.null(restored))
    return(restored)

  results <- .rocBayesGetFits(jaspResults)
  usable <- Filter(function(marker) is.null(results$fits[[marker]]$problem), results$markers)

  models <- list()
  if (length(usable) > 0) {
    startProgressbar(length(usable), gettext("Sampling the binormal model"))
    for (marker in usable) {
      info <- results$fits[[marker]]
      .setSeedJASP(options)
      models[[marker]] <- .rocBayesBinormalFitModel(info$cases, info$controls, options[["direction"]],
                                                    options[["priorWidth"]], options[["samples"]],
                                                    ciLevel = options[["ciLevel"]])
      progressbarTick()
    }
  }
  for (marker in setdiff(results$markers, usable))
    models[[marker]] <- list(problem = "noCurve")

  .rocWriteState(jaspResults, "rocBayesBinormalModelState", models, .rocBayesBinormalDependencies(options))
}

# Summary of b ----
# The quantile MCSE of a Markov chain quantile ("Slope table", MCSE): the rule of "Monte Carlo error and digits" for
# a quantile of independent draws, (Q(alpha + 1.96 h) - Q(alpha - 1.96 h)) / (2 x 1.96) with the probabilities cut to
# [0, 1], with h = sqrt(alpha (1 - alpha) / ESS) and ESS the basic ESS of the indicator series 1[x_s <= q] on the
# split chains (posterior::mcse_quantile's ESS). An NA ESS (a constant indicator) counts as 1.
.rocBayesBinormalQuantileMcse <- function(x, chain, alpha, q) {
  ess <- .rocBayesEssBasic(.rocBayesDrawsMatrix((x <= q) * 1, chain))
  if (is.na(ess))
    ess <- 1
  h <- sqrt(alpha * (1 - alpha) / ess)
  p <- pmin(1, pmax(0, c(alpha + 1.96 * h, alpha - 1.96 * h)))
  Q <- stats::quantile(x, p, type = 7, names = FALSE)
  list(mcse = (Q[1] - Q[2]) / (2 * 1.96), ess = ess)
}

# The tail rule for a limit of b ("Slope table", Tail rule): T_s = 1[b_s <= q] for the lower limit and 1[b_s >= q]
# for the upper; it passes when ESS_T >= 400 and n_alpha = ESS_T x mean(T) >= 20 (.rocBayesEffectiveCount on the 0/1
# series). An NA ESS fails.
.rocBayesBinormalTailRule <- function(b, chain, q, side = c("lower", "upper")) {
  side <- match.arg(side)
  inTail <- if (side == "lower") b <= q else b >= q
  count <- .rocBayesEffectiveCount(ifelse(inTail, 0, -Inf), chain)
  list(ess = count$ess, nAlpha = count$n, ok = !is.na(count$ess) && count$ess >= 400 && count$n >= 20)
}

# The slope row of one marker at ciLevel: the type 7 quantiles of b_s = exp(-t_s) over the S kept draws, their MCSE,
# digits and the tail-rule flags; Rhat and its flag; the note flags (separation side, two distinct values). Every
# number is always computed.
.rocBayesBinormalSlopeSummary <- function(model, ciLevel) {
  b <- exp(-model$t)
  levels <- c(median = 0.5, lower = (1 - ciLevel) / 2, upper = (1 + ciLevel) / 2)
  q <- stats::quantile(b, levels, type = 7, names = FALSE)
  names(q) <- names(levels)
  mcse <- vapply(names(levels), function(name) {
    .rocBayesBinormalQuantileMcse(b, model$chain, levels[[name]], q[[name]])$mcse
  }, numeric(1))
  lowerRule <- .rocBayesBinormalTailRule(b, model$chain, q[["lower"]], "lower")
  upperRule <- .rocBayesBinormalTailRule(b, model$chain, q[["upper"]], "upper")
  convergence <- if (is.null(model$convergence)) .rocBayesBinormalConvergence(model) else model$convergence
  list(median = q[["median"]], lower = q[["lower"]], upper = q[["upper"]], mcse = mcse, mcseMax = max(mcse),
       digits = stats::setNames(.rocBayesDigits(mcse), names(levels)),
       lowerFew = !lowerRule$ok, upperFew = !upperRule$ok,
       tailEss = c(lower = lowerRule$ess, upper = upperRule$ess),
       tailCount = c(lower = lowerRule$nAlpha, upper = upperRule$nAlpha),
       rhat = convergence$rhat, rhatHigh = convergence$rhatHigh,
       separation = model$separation, twoValues = isTRUE(model$twoValues),
       extended = isTRUE(model$extended), samples = model$samples, nChains = model$nChains,
       heavyTies = isTRUE(model$heavyTies))
}

# Option check ----
# The band's level, only when the band is drawn ("Options (Bayesian)", option range errors).
.rocBayesBinormalCheckOptions <- function(options) {
  if (isTRUE(options[["binormalPlot"]]) && isTRUE(options[["binormalPlotBand"]]) &&
      !.rocInOpenUnit(options[["binormalPlotBandLevel"]]))
    .quitAnalysis(gettextf("The level of the posterior predictive band must lie between 0%% and 100%%, not at either end."))
}

# Assumption checks ----
# The container "Assumption Checks" (as jaspTTests), present when the slope table or the plot is on, with the slope
# table first and then the container "Binormal Plots". Position 7, after the ROC plot. The container depends only on
# the data, so turning one check on or off leaves the other as it is; it is removed when both are off.
.rocBayesAssumptionChecks <- function(jaspResults, options, ready) {
  wantTable <- isTRUE(options[["binormalSlopeTable"]])
  wantPlot  <- isTRUE(options[["binormalPlot"]])
  if (!wantTable && !wantPlot) {
    jaspResults[["assumptionChecks"]] <- NULL
    return()
  }

  plotMarkers <- .rocMarkers(options)
  if (ready) {
    results <- .rocBayesGetFits(jaspResults)
    plotMarkers <- Filter(function(marker) is.null(results$fits[[marker]]$problem), results$markers)
  }
  # As the inferential plots: no plot container when no marker has a curve, and no outer container when it would be
  # empty.
  if (!wantTable && length(plotMarkers) == 0) {
    jaspResults[["assumptionChecks"]] <- NULL
    return()
  }

  container <- jaspResults[["assumptionChecks"]]
  if (is.null(container)) {
    container <- createJaspContainer(title = gettext("Assumption Checks"))
    container$dependOn(.rocBayesDataDependencies)
    container$position <- 7
    jaspResults[["assumptionChecks"]] <- container
  }

  if (wantTable)
    .rocBayesBinormalSlopeTable(jaspResults, container, options, ready)
  else
    container[["binormalSlopeTable"]] <- NULL

  if (wantPlot && length(plotMarkers) > 0)
    .rocBayesBinormalPlots(jaspResults, container, options, ready, plotMarkers)
  else
    container[["binormalPlot"]] <- NULL
}

# The slope table ("Slope table"): Marker, Median b, Lower and Upper under the credible interval overtitle, Rhat, and
# the MCSE with monteCarloError. The notes sit on the marker cell (first app version, decision 6), the convergence note on the
# Rhat cell as in the main table.
.rocBayesBinormalSlopeTable <- function(jaspResults, container, options, ready) {
  if (!is.null(container[["binormalSlopeTable"]]))
    return()

  table <- createJaspTable(title = gettext("Binormal Slope"))
  table$dependOn(c(.rocBayesBinormalDependencies(options), "binormalSlopeTable", "ciLevel", "monteCarloError"))
  table$position <- 1
  ciTitle <- .rocBayesCiTitle(options[["ciLevel"]])
  table$addColumnInfo(name = "marker", title = gettext("Marker"),   type = "string")
  table$addColumnInfo(name = "median", title = gettext("Median b"), type = "mixed")
  table$addColumnInfo(name = "lower",  title = gettext("Lower"),    type = "mixed", overtitle = ciTitle)
  table$addColumnInfo(name = "upper",  title = gettext("Upper"),    type = "mixed", overtitle = ciTitle)
  table$addColumnInfo(name = "rhat",   title = gettext("Rhat"),     type = "number")
  if (isTRUE(options[["monteCarloError"]]))
    table$addColumnInfo(name = "mcse", title = gettext("MCSE"),     type = "number", format = "sf:2")
  container[["binormalSlopeTable"]] <- table

  table$addFootnote(gettext("b is the binormal slope, the ratio of the latent SDs (controls over cases), from a latent normal model with unequal variances. The main table assumes b = 1."))

  if (!ready) {
    for (marker in .rocMarkers(options))
      table$addRows(list(marker = decodeColNames(marker)), rowNames = marker)
    return()
  }

  results <- .rocBayesGetFits(jaspResults)
  models  <- .rocBayesBinormalModelState(jaspResults, options)

  parts <- list()
  notes <- list()
  addNote <- function(text, colName, marker) notes[[length(notes) + 1]] <<- list(text = text, col = colName, row = marker)

  for (marker in results$markers) {
    info  <- results$fits[[marker]]
    model <- models[[marker]]
    label <- decodeColNames(marker)
    part <- list(marker = label, median = list(.rocBayesDecimalCell(NA, 0)), lower = list(.rocBayesDecimalCell(NA, 0)),
                 upper = list(.rocBayesDecimalCell(NA, 0)), rhat = "", rowNames = marker)
    if (isTRUE(options[["monteCarloError"]]))
      part$mcse <- ""

    if (!is.null(info$problem)) {
      addNote(info$problem, "marker", marker)
    } else if (is.null(model$problem)) {
      s <- .rocBayesBinormalSlopeSummary(model, options[["ciLevel"]])
      part$median <- list(.rocBayesDecimalCell(s$median, s$digits[["median"]]))
      part$lower  <- list(.rocBayesDecimalCell(s$lower,  s$digits[["lower"]]))
      part$upper  <- list(.rocBayesDecimalCell(s$upper,  s$digits[["upper"]]))
      part$rhat   <- if (is.na(s$rhat)) "" else s$rhat
      if (isTRUE(options[["monteCarloError"]]))
        part$mcse <- s$mcseMax
      .rocBayesBinormalNotes(addNote, s, marker, label, options[["direction"]])
    }
    parts[[marker]] <- part
  }

  .rocSetTableColumns(table, parts)
  for (note in notes)
    table$addFootnote(note$text, colNames = note$col, rowNames = note$row)
}

# The caveat of the main table's separation note (decision S1 of "Decisions (hardening, 2026-12-04)"): the limit on
# the unbounded side ("upper" or "lower") follows the prior's Cauchy tail, where the linearised MCSE is not calibrated.
# The other limit and the median get no caveat, and neither does the slope table, whose limits of b behaved well under
# separation with the interweaving move.
.rocBayesSeparationCaveat <- function(side = c("upper", "lower")) {
  side <- match.arg(side)
  if (side == "upper")
    gettext("The upper limit follows the prior's tail; it and its MCSE may be approximate.")
  else
    gettext("The lower limit follows the prior's tail; it and its MCSE may be approximate.")
}

# The notes of one slope row ("Notes, summary"): the convergence note (on Rhat); then at most one of the separation
# note (either side) and the two-distinct-values note, in that order of precedence; then the tail-rule note per limit.
# Separation is found on the oriented values (the marker negated under "lower"), so the note states it on the raw
# values the user sees: under "lower", "upper" separation means no case value lies above a control value.
.rocBayesBinormalNotes <- function(addNote, s, marker, label, direction = "higher") {
  if (is.na(s$rhat))
    addNote(gettextf("%s: Rhat is not defined, because every series behind the row is constant.", label), "rhat", marker)
  else if (isTRUE(s$rhatHigh) && isTRUE(s$extended) && isTRUE(s$heavyTies))
    # Decision T1: the extended run still falls short on heavily tied data; the note gives the cause.
    addNote(gettextf("%s: the chains of the binormal model may not have converged (Rhat above 1.01, or fewer than 400 effective draws to judge it); most values are tied, so the binormal model mixes slowly. Increase the number of samples.",
                     label), "rhat", marker)
  else if (isTRUE(s$rhatHigh))
    addNote(gettextf("%s: the chains of the binormal model may not have converged (Rhat above 1.01, or fewer than 400 effective draws to judge it). Increase the number of samples.",
                     label), "rhat", marker)

  # Decision T1: the samples actually used, when the run was extended.
  if (isTRUE(s$extended))
    addNote(.rocBayesBinormalSamplesText(label, s$samples, s$nChains, s$heavyTies), "marker", marker)

  if (identical(s$separation, "upper") || identical(s$separation, "lower")) {
    casesHigh <- identical(s$separation, "upper") != identical(direction, "lower")
    text <- if (casesHigh)
      gettextf("%s: no case value lies below a control value, so the data say little about b; its interval mostly follows the prior.",
               label)
    else
      gettextf("%s: no case value lies above a control value, so the data say little about b; its interval mostly follows the prior.",
               label)
    addNote(text, "marker", marker)
  } else if (isTRUE(s$twoValues))
    addNote(gettextf("%s: the marker has only two distinct values, so the data cannot determine b; its interval follows the prior.",
                     label), "marker", marker)

  if (isTRUE(s$lowerFew))
    addNote(gettextf("%s: the lower limit of b rests on few effective draws and may be imprecise. Increase the number of samples.",
                     label), "marker", marker)
  if (isTRUE(s$upperFew))
    addNote(gettextf("%s: the upper limit of b rests on few effective draws and may be imprecise. Increase the number of samples.",
                     label), "marker", marker)
}

# The samples note of an extended binormal run (decision T1), with the chains and samples per chain of the run. The
# slope table shows it; with only the binormal plot on, the AUC table shows it, as it does the plot's band note.
.rocBayesBinormalSamplesText <- function(label, samples, nChains, heavyTies) {
  samplesText <- formatC(as.integer(samples), format = "d", big.mark = ",")
  if (isTRUE(heavyTies))
    gettextf("%1$s: most values are tied, so the binormal model was run longer: %2$d chains of %3$s samples each.",
             label, as.integer(nChains), samplesText)
  else
    gettextf("%1$s: the binormal model mixed slowly, so it was run longer: %2$d chains of %3$s samples each.",
             label, as.integer(nChains), samplesText)
}

# The band note of the AUC table ("Notes (Bayesian)"): with the plot and its band on, when S alpha / 2 < 20, with S =
# 4 x samples, the binormal model's draws; samples is the samples per chain the binormal model used (more than
# options$samples when its run was extended, decision T1). The band is drawn either way.
.rocBayesBinormalBandFew <- function(options, samples = options[["samples"]]) {
  if (!isTRUE(options[["binormalPlot"]]) || !isTRUE(options[["binormalPlotBand"]]))
    return(FALSE)
  alpha <- 1 - options[["binormalPlotBandLevel"]]
  S <- .rocBayesChains * samples
  S * alpha / 2 < 20
}

.rocBayesBinormalBandText <- function(label, level) {
  gettextf("%1$s: the band of the binormal plot at %2$s%% rests on few posterior draws and may be imprecise. Increase the number of samples.",
           label, .rocBayesLevelText(level))
}

# Binormal plots ----
# The container "Binormal Plots", one plot per marker with a curve, titled by the marker, 400 x 400. The container
# depends on the binormal model's draws; each plot on the band options.
.rocBayesBinormalPlots <- function(jaspResults, container, options, ready, markers) {
  plots <- container[["binormalPlot"]]
  if (is.null(plots)) {
    plots <- createJaspContainer(title = gettext("Binormal Plots"))
    plots$dependOn(c(.rocBayesBinormalDependencies(options), "binormalPlot"))
    plots$position <- 2
    container[["binormalPlot"]] <- plots
  }

  # A plot made in this run is always filled (.rocPlotToFill); one kept from the previous run only if it is empty.
  created <- character(0)
  for (k in seq_along(markers)) {
    marker <- markers[k]
    if (is.null(plots[[marker]])) {
      plot <- createJaspPlot(title = decodeColNames(marker), width = 400, height = 400, aspectRatio = 1)
      plot$dependOn(c("binormalPlotBand", "binormalPlotBandLevel"))
      plot$position <- k
      plots[[marker]] <- plot
      created <- c(created, marker)
    }
  }

  if (!ready)
    return()

  results <- .rocBayesGetFits(jaspResults)
  models  <- .rocBayesBinormalModelState(jaspResults, options)
  for (marker in markers) {
    plot <- plots[[marker]]
    if (.rocPlotToFill(plot, marker, created))
      .rocBayesBinormalFillPlot(plot, results$fits[[marker]], models[[marker]], options)
  }
}

# The operating points with both rates strictly between 0 and 1, at (Phi^-1(FPR), Phi^-1(TPR)), at pROC's thresholds.
.rocBayesBinormalPoints <- function(info) {
  counts <- .rocAllCounts(info)
  fpr <- counts$fp / info$nNegative
  tpr <- counts$tp / info$nPositive
  inside <- fpr > 0 & fpr < 1 & tpr > 0 & tpr < 1
  data.frame(x = stats::qnorm(fpr[inside]), y = stats::qnorm(tpr[inside]))
}

# The draws of (a, b) of the binormal model: b_s = exp(-t_s) and a_s = mu_s / sigma_s = delta_s sqrt((1 + b_s^2) / 2).
.rocBayesBinormalAB <- function(model) {
  b <- exp(-model$t)
  list(a = model$delta * sqrt((1 + b * b) / 2), b = b)
}

# The model's curve on normal quantile axes ("Binormal plot", The line): the pointwise posterior median of
# a_s + b_s x on a grid of 200 values of x across the axis limits, clipped to the square of the limits (the points
# where the curve crosses a limit are interpolated). NULL when no part of it lies inside.
.rocBayesBinormalCurve <- function(ab, limits, nGrid = 200L) {
  x <- seq(limits[1], limits[2], length.out = nGrid)
  y <- vapply(x, function(xx) stats::median(ab$a + ab$b * xx), numeric(1))
  .rocBayesBinormalClipLine(x, y, limits)
}

# A polyline clipped in y to [lo, hi] (x lies inside already): segments that cross a limit end at the crossing.
.rocBayesBinormalClipLine <- function(x, y, limits) {
  lo <- limits[1]
  hi <- limits[2]
  inside <- y >= lo & y <= hi
  outX <- numeric(0)
  outY <- numeric(0)
  for (i in seq_along(x)) {
    if (i > 1) {
      y0 <- y[i - 1]
      y1 <- y[i]
      for (edge in c(lo, hi)) {
        if ((y0 - edge) * (y1 - edge) < 0) {
          f <- (edge - y0) / (y1 - y0)
          outX <- c(outX, x[i - 1] + f * (x[i] - x[i - 1]))
          outY <- c(outY, edge)
        }
      }
    }
    if (inside[i]) {
      outX <- c(outX, x[i])
      outY <- c(outY, y[i])
    }
  }
  if (length(outX) < 2)
    return(NULL)
  ord <- order(outX)
  data.frame(x = outX[ord], y = outY[ord])
}

# The levels j of the band: every j from 1 to n - 1 when n <= 201, otherwise 200 levels j = round(n Phi(xi)) for xi
# equally spaced from Phi^-1(1/n) to Phi^-1((n - 1)/n), duplicates removed.
.rocBayesBinormalBandLevels <- function(n) {
  if (n <= 201)
    return(seq_len(n - 1))
  xi <- seq(stats::qnorm(1 / n), stats::qnorm((n - 1) / n), length.out = 200)
  unique(round(n * stats::pnorm(xi)))
}

# One draw of the count of cases above an order statistic of the controls, for the S draws of (a, b): beta from
# Beta(c, c') with the smaller shape drawn (if c > c', beta' ~ Beta(c', c), beta = 1 - beta' and -qnorm(beta') in
# place of qnorm(beta)), then rbinom(S, m, pnorm(a + b qnorm(beta))).
.rocBayesBinormalCountDraw <- function(ab, m, c1, c2) {
  S <- length(ab$a)
  z <- if (c1 <= c2) stats::qnorm(stats::rbeta(S, c1, c2)) else -stats::qnorm(stats::rbeta(S, c2, c1))
  stats::rbinom(S, m, stats::pnorm(ab$a + ab$b * z))
}

# The posterior predictive band under the binormal model ("Binormal plot", The band). The caller sets the seed
# (.setSeedJASP) first. The S draws of (a, b) in the stored order; for each level j in increasing order the draw for
# T-_j (Beta(j, n - j + 1)) and then for T+_j (Beta(j + 1, n - j)). Limits: Phi^-1 of the type 1 quantiles of the
# counts over m, at alpha / 2 for T-_j and 1 - alpha / 2 for T+_j. They can be infinite.
.rocBayesBinormalBand <- function(model, m, n, level) {
  ab <- .rocBayesBinormalAB(model)
  alpha <- 1 - level
  js <- .rocBayesBinormalBandLevels(n)
  lower <- upper <- numeric(length(js))
  for (i in seq_along(js)) {
    j <- js[i]
    minus <- .rocBayesBinormalCountDraw(ab, m, j, n - j + 1)
    plus  <- .rocBayesBinormalCountDraw(ab, m, j + 1, n - j)
    lower[i] <- stats::qnorm(.rocBayesBinormalQuantile1(minus, alpha / 2) / m)
    upper[i] <- stats::qnorm(.rocBayesBinormalQuantile1(plus, 1 - alpha / 2) / m)
  }
  data.frame(j = js, x = stats::qnorm(js / n), lower = lower, upper = upper)
}

# The type 1 quantile of x at p: the ceiling(S p)-th smallest, with S p taken with a relative tolerance of 1e-9
# (1 - 0.95 is 0.050000000000000044 in floating point).
.rocBayesBinormalQuantile1 <- function(x, p) {
  S <- length(x)
  k <- min(S, max(1, ceiling(S * p * (1 - 1e-9))))
  sort(x, partial = k)[k]
}

# The band clipped to the plot: levels whose x lies outside the limits are dropped; infinite or out-of-range limits are
# set to the axis limits. NULL when no level is left.
.rocBayesBinormalClipBand <- function(band, limits) {
  band <- band[band$x >= limits[1] & band$x <= limits[2], , drop = FALSE]
  if (nrow(band) == 0)
    return(NULL)
  band$lower <- pmin(limits[2], pmax(limits[1], band$lower))
  band$upper <- pmin(limits[2], pmax(limits[1], band$upper))
  band
}

.rocBayesBinormalFillPlot <- function(plot, info, model, options) {
  points <- .rocBayesBinormalPoints(info)
  if (nrow(points) == 0) {
    plot$setError(gettext("No operating point has both rates strictly between 0 and 1, so the binormal plot has no points."))
    return()
  }

  breaks <- jaspGraphs::getPrettyAxisBreaks(c(points$x, points$y))
  limits <- range(breaks)
  line <- .rocBayesBinormalCurve(.rocBayesBinormalAB(model), limits)

  band <- NULL
  if (isTRUE(options[["binormalPlotBand"]])) {
    .setSeedJASP(options)
    band <- .rocBayesBinormalClipBand(.rocBayesBinormalBand(model, info$nPositive, info$nNegative,
                                                            options[["binormalPlotBandLevel"]]), limits)
  }
  .rocSetPlotObject(plot, ".rocBayesBinormalPlotObject",
                    list(points = points, line = line, band = band, breaks = breaks))
}

# The ggplot of the binormal plot. Layers in plotQQnorm's order (line, band, points), its colours (line "darkred" with
# linewidth 1, band "steelblue" with alpha 0.25 and a black outline), identical axes and themeJasp; no legend and no
# text in the image. A square panel and a right margin of 15 points (decision 13 of the ROC-GLM slope).
.rocBayesBinormalPlotObject <- function(points, line, band, breaks) {
  limits <- range(breaks)
  p <- ggplot2::ggplot()
  if (!is.null(line))
    p <- p + ggplot2::geom_line(data = line, ggplot2::aes(x = .data[["x"]], y = .data[["y"]]), colour = "darkred",
                                linewidth = 1)
  if (!is.null(band))
    p <- p + ggplot2::geom_ribbon(data = band, ggplot2::aes(x = .data[["x"]], ymin = .data[["lower"]],
                                                            ymax = .data[["upper"]]),
                                  fill = "steelblue", alpha = 0.25, colour = "black")
  p <- p +
    jaspGraphs::geom_point(data = points, ggplot2::aes(x = .data[["x"]], y = .data[["y"]])) +
    jaspGraphs::scale_x_continuous(name = gettext("Normal quantile of 1 - Specificity"), breaks = breaks,
                                   limits = limits) +
    jaspGraphs::scale_y_continuous(name = gettext("Normal quantile of Sensitivity"), breaks = breaks,
                                   limits = limits)
  jaspGraphs::themeJasp(p) + ggplot2::theme(aspect.ratio = 1, plot.margin = ggplot2::margin(t = 5, r = 15, b = 5, l = 5))
}
