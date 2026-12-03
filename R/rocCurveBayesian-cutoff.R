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

# The cut-off table of the Bayesian ROC Curve (dev/interface.md, "Cut-off table (opt-in)"): the posterior of the
# accuracy at one threshold ("observed", the default) or of the population-best threshold and its accuracy
# ("optimal", from the Bayesian bootstrap). The table does not use the latent model.

# Options ----
# The estimand actually used: a typed threshold is the same in every draw, so it always uses "observed".
.rocBayesCutoffEstimand <- function(options) {
  if (identical(options[["cutoffPosterior"]], "optimal") && options[["cutoffCriterion"]] != "threshold")
    "optimal"
  else
    "observed"
}

# The options the cut-off draws depend on ("Seeds and states"): the data, the samples, the seed (its value only when
# set), the criterion and the value it uses, the estimand, the prior (only under "observed") and the prevalence (its
# value only when custom). Not the prior width, the credible level or monteCarloError.
.rocBayesCutoffStateDependencies <- function(options) {
  deps <- c(.rocBayesDataDependencies, "samples", "setSeed", "cutoffCriterion", "cutoffPosterior", "prevalence")
  if (isTRUE(options[["setSeed"]]))
    deps <- c(deps, "seed")
  deps <- c(deps, switch(options[["cutoffCriterion"]],
                         fixedSensitivity = "fixedSensitivityValue",
                         fixedSpecificity = "fixedSpecificityValue",
                         threshold        = "thresholdValue",
                         NULL))
  if (.rocBayesCutoffEstimand(options) == "observed")
    deps <- c(deps, "priorA", "priorB")
  if (identical(options[["prevalence"]], "custom"))
    deps <- c(deps, "prevalenceValue")
  deps
}

# Range checks of the cut-off options, only when the table is on and the option is used ("Options (Bayesian)"). The
# criterion and prevalence messages are the classical ones (.rocCheckOptions).
.rocBayesCheckCutoffOptions <- function(options) {
  if (!isTRUE(options[["cutoffTable"]]))
    return()

  criterion <- options[["cutoffCriterion"]]
  if (criterion == "fixedSensitivity" && !.rocInOpenUnit(options[["fixedSensitivityValue"]]))
    .quitAnalysis(gettext("The value for fixed sensitivity must lie between 0 and 1, not at either end."))
  if (criterion == "fixedSpecificity" && !.rocInOpenUnit(options[["fixedSpecificityValue"]]))
    .quitAnalysis(gettext("The value for fixed specificity must lie between 0 and 1, not at either end."))
  if (criterion == "threshold" && !.rocIsNumber(options[["thresholdValue"]]))
    .quitAnalysis(gettext("The threshold must be a number."))

  if (.rocBayesCutoffEstimand(options) == "observed") {
    inRange <- function(x) .rocIsNumber(x) && x >= 0.1 && x <= 10000
    if (!inRange(options[["priorA"]]) || !inRange(options[["priorB"]]))
      .quitAnalysis(gettext("The Beta prior parameters a and b must be from 0.1 to 10,000."))
  }

  if (identical(options[["prevalence"]], "custom") && !.rocInOpenUnit(options[["prevalenceValue"]]))
    .quitAnalysis(gettext("The custom prevalence must lie between 0 and 1, not at either end."))
}

# The fixed prevalence, or NULL for the sample prevalence.
.rocBayesCutoffPrevalence <- function(options) {
  if (identical(options[["prevalence"]], "custom")) options[["prevalenceValue"]] else NULL
}

# Draws: "observed" ----
# The rbeta draws of one (marker, threshold) block, after the seed the caller sets, in the order of the spec
# ("observed"): the sensitivity, then the specificity, then, under the sample prevalence, the prevalence. Of each
# proportion the side with the smaller shape is drawn and the other side is 1 minus it; with equal shapes se and sp
# are drawn ("Why the Beta prior starts at 0.1").
.rocBayesCutoffObservedDraws <- function(tp, fn, tn, fp, a, b, prevalence, B) {
  if (fn + b < tp + a) {
    fnr <- stats::rbeta(B, fn + b, tp + a)
    se  <- 1 - fnr
  } else {
    se  <- stats::rbeta(B, tp + a, fn + b)
    fnr <- 1 - se
  }
  if (fp + b < tn + a) {
    fpr <- stats::rbeta(B, fp + b, tn + a)
    sp  <- 1 - fpr
  } else {
    sp  <- stats::rbeta(B, tn + a, fp + b)
    fpr <- 1 - sp
  }
  prev <- if (is.null(prevalence)) stats::rbeta(B, tp + fn + a, tn + fp + b) else rep(prevalence, B)
  list(se = se, fnr = fnr, sp = sp, fpr = fpr, prev = prev)
}

# Draws: "optimal" ----
# The marker's pROC thresholds in increasing order (-Inf, the midpoints, Inf) and, for each value, the group of
# thresholds at which it is classed positive, with the classical rule (.rocCountsAtThreshold): for "higher" a value
# x is positive at t when x >= t, that is at thresholds 1 to g with g the number of thresholds at or below x; for
# "lower" when x <= t, that is at thresholds g to K with g - 1 the number of thresholds below x.
.rocBayesCutoffGrid <- function(info, direction) {
  thresholds <- sort(unique(info$fit$thresholds))
  group <- function(x) {
    if (direction == "lower") findInterval(x, thresholds, left.open = TRUE) + 1L else findInterval(x, thresholds)
  }
  list(thresholds = thresholds, caseGroup = group(info$cases), controlGroup = group(info$controls))
}

# The weighted rates of one sub-block of draws: a draws x K matrix with, in row b, the weight of the values
# classed positive at each threshold. w is a values x draws matrix of weights, g the group of each value.
.rocBayesCutoffRates <- function(w, g, K, direction) {
  sums <- rowsum(w, g, reorder = TRUE)
  W <- matrix(0, K, ncol(w))
  W[as.integer(rownames(sums)), ] <- sums
  # Cumulative sums per draw: from the top for "higher" (positive at thresholds 1 to g), from the bottom for
  # "lower". One cumsum per draw, so the cost does not grow with a loop over the K thresholds in R.
  order <- if (direction == "lower") seq_len(K) else rev(seq_len(K))
  W <- matrix(apply(W[order, , drop = FALSE], 2, cumsum), nrow = K)[order, , drop = FALSE]
  W <- t(W)
  # A threshold at which every value of the class is positive has a rate of exactly 1, whatever the rounding of the
  # sum: so the outer threshold and the thresholds that class the same values positive have exactly the same rate,
  # as the ties of the criteria need ("optimal", Ties within a draw). Where none is positive the sum is exactly 0.
  all <- if (direction == "lower") seq_len(K) >= max(g) else seq_len(K) <= min(g)
  W[, all] <- 1
  W
}

# The criterion in each draw ("optimal"), on draws x K matrices of TPR and FPR. Returns the chosen column per draw
# and whether the draw had a tie other than the two outer thresholds. Youden and closest to (0, 1): the two outer
# thresholds count as one candidate, the one where everyone is positive (-Inf, column 1, under "higher"; Inf,
# column K, under "lower"), so the column where nobody is positive is left out (decision Q2 of "Cut-off table
# statistics (2026-12-03)": a reflected marker with the direction flipped gives the same table). Fixed sensitivity: among
# the thresholds with TPR >= value, the smallest FPR, then the largest TPR; fixed specificity likewise with the roles
# swapped. Any remaining exact tie takes the lowest threshold (max.col with "first" compares exactly).
.rocBayesCutoffChoose <- function(tpr, fpr, criterion, value, direction = "higher") {
  rows <- seq_len(nrow(tpr))
  K <- ncol(tpr)
  nobody <- if (direction == "lower") 1L else K
  outerPair <- function(score) {
    score[, nobody] <- -Inf
    score
  }
  pick <- function(score) {
    idx  <- max.col(score, ties.method = "first")
    best <- score[cbind(rows, idx)]
    list(idx = idx, tie = rowSums(score == best) > 1)
  }
  switch(criterion,
    youden = pick(outerPair(tpr - fpr)),
    closestTopLeft = pick(outerPair(-((1 - tpr)^2 + fpr^2))),
    fixedSensitivity = {
      key1 <- -fpr
      key1[!(tpr >= value)] <- -Inf
      best1 <- key1[cbind(rows, max.col(key1, ties.method = "first"))]
      key2 <- tpr
      key2[key1 != best1 | key1 == -Inf] <- -Inf
      pick(key2)
    },
    fixedSpecificity = {
      key1 <- tpr
      key1[!((1 - fpr) >= value)] <- -Inf
      best1 <- key1[cbind(rows, max.col(key1, ties.method = "first"))]
      key2 <- -fpr
      key2[key1 != best1 | key1 == -Inf] <- -Inf
      pick(key2)
    })
}

# The per-draw cut-off results of one marker under "optimal": the Bayesian bootstrap weights (after the seed the
# caller sets, from the bootstrap's own generator .rocBayesBootstrapLoop in rocCurveBayesian-bootstrap.R), the
# criterion applied to the weighted ROC points of each draw, then, under the sample prevalence, one vector call
# rbeta(B, nPositive, nNegative) after all weight draws.
.rocBayesCutoffOptimalDraws <- function(info, direction, criterion, value, prevalence, B) {
  grid <- .rocBayesCutoffGrid(info, direction)
  K <- length(grid$thresholds)
  m <- length(info$cases)
  n <- length(info$controls)
  chosen <- integer(B)
  se  <- numeric(B)
  fpr <- numeric(B)
  ties <- logical(B)
  # Sub-blocks of the generator's blocks keep each draws x K matrix at about 1e6 doubles.
  sub <- max(1, floor(1e6 / K))
  done <- 0
  .rocBayesBootstrapLoop(n, m, B, function(q, p) {
    first <- done + 1
    Bc <- ncol(q)
    start <- 1
    while (start <= Bc) {
      cols <- start:min(Bc, start + sub - 1)
      tprM <- .rocBayesCutoffRates(p[, cols, drop = FALSE], grid$caseGroup, K, direction)
      fprM <- .rocBayesCutoffRates(q[, cols, drop = FALSE], grid$controlGroup, K, direction)
      pick <- .rocBayesCutoffChoose(tprM, fprM, criterion, value, direction)
      at <- first - 1 + cols
      rows <- seq_along(cols)
      chosen[at] <<- pick$idx
      se[at]     <<- tprM[cbind(rows, pick$idx)]
      fpr[at]    <<- fprM[cbind(rows, pick$idx)]
      ties[at]   <<- pick$tie
      start <- start + sub
    }
    done <<- done + Bc
    NULL
  })
  prev <- if (is.null(prevalence)) stats::rbeta(B, m, n) else rep(prevalence, B)
  list(threshold = grid$thresholds[chosen], outer = chosen == 1L | chosen == K, ties = sum(ties),
       se = se, fnr = 1 - se, sp = 1 - fpr, fpr = fpr, prev = prev)
}

# The criterion's value used in the draws.
.rocBayesCutoffValue <- function(options) {
  switch(options[["cutoffCriterion"]],
         fixedSensitivity = options[["fixedSensitivityValue"]],
         fixedSpecificity = options[["fixedSpecificityValue"]],
         NA_real_)
}

# The cut-off state ----
# Per marker, the per-draw cut-off results (rocBayesCutoffState). Under "observed": the chosen thresholds with their
# counts and one set of rbeta draws per threshold, each after its own seed. Under "optimal": the per-draw results of
# the Bayesian bootstrap after the marker's seed, and the thresholds the criterion chooses on these data (for the
# note). A marker without a curve gets its problem.
.rocBayesCutoffState <- function(jaspResults, options) {
  if (!is.null(jaspResults[["rocBayesCutoffState"]]))
    return(jaspResults[["rocBayesCutoffState"]]$object)

  results    <- .rocBayesGetFits(jaspResults)
  estimand   <- .rocBayesCutoffEstimand(options)
  prevalence <- .rocBayesCutoffPrevalence(options)
  B          <- 4 * options[["samples"]]
  criterion  <- options[["cutoffCriterion"]]

  usable <- Filter(function(marker) is.null(results$fits[[marker]]$problem), results$markers)
  if (estimand == "optimal" && length(usable) > 0)
    startProgressbar(length(usable), gettext("Drawing the Bayesian bootstrap"))

  out <- list()
  for (marker in results$markers) {
    info <- results$fits[[marker]]
    if (!is.null(info$problem)) {
      out[[marker]] <- list(problem = info$problem)
      next
    }
    chosen <- .rocSelectCutoff(info, options)
    if (estimand == "observed") {
      blocks <- lapply(seq_len(nrow(chosen)), function(k) {
        .setSeedJASP(options)
        list(threshold = chosen$threshold[k], tp = chosen$tp[k], fn = chosen$fn[k], tn = chosen$tn[k],
             fp = chosen$fp[k],
             draws = .rocBayesCutoffObservedDraws(chosen$tp[k], chosen$fn[k], chosen$tn[k], chosen$fp[k],
                                                  options[["priorA"]], options[["priorB"]], prevalence, B))
      })
      out[[marker]] <- list(estimand = "observed", blocks = blocks)
    } else {
      .setSeedJASP(options)
      draws <- .rocBayesCutoffOptimalDraws(info, options[["direction"]], criterion, .rocBayesCutoffValue(options),
                                           prevalence, B)
      out[[marker]] <- list(estimand = "optimal", draws = draws, dataChosen = chosen$threshold)
      progressbarTick()
    }
  }

  state <- createJaspState(out)
  state$dependOn(.rocBayesCutoffStateDependencies(options))
  jaspResults[["rocBayesCutoffState"]] <- state
  out
}

# Summaries ----
# The statistics of a set of draws, from the error rates ("observed", "Monte Carlo draws"; "optimal" uses the same
# classical formulas). Under "optimal" J is TPR - FPR of the draw, the criterion's own value.
.rocBayesCutoffStatistics <- function(draws, estimand) {
  pi <- draws$prev
  list(sensitivity = draws$se,
       specificity = draws$sp,
       ppv         = pi * draws$se / (pi * draws$se + (1 - pi) * draws$fpr),
       npv         = (1 - pi) * draws$sp / ((1 - pi) * draws$sp + pi * draws$fnr),
       lrPositive  = draws$se / draws$fpr,
       lrNegative  = draws$fnr / draws$sp,
       youden      = if (estimand == "optimal") draws$se - draws$fpr else 1 - draws$fnr - draws$fpr)
}

.rocBayesCutoffStatisticLabels <- function() {
  c(threshold   = gettext("Best threshold"),
    sensitivity = gettext("Sensitivity"),
    specificity = gettext("Specificity"),
    ppv         = gettext("PPV"),
    npv         = gettext("NPV"),
    lrPositive  = gettext("LR+"),
    lrNegative  = gettext("LR−"),
    youden      = gettext("Youden's J"))
}

# The MCSE of a type 7 quantile of B independent draws at tail probability alpha ("Monte Carlo error and digits"):
# (Q(alpha + 1.96 h) - Q(alpha - 1.96 h)) / (2 x 1.96), h = sqrt(alpha (1 - alpha) / B), the probabilities cut to
# [0, 1]. Infinite when a quantile it uses is infinite.
.rocBayesCutoffQuantileMcse <- function(x, alpha) {
  B <- length(x)
  h <- sqrt(alpha * (1 - alpha) / B)
  probs <- pmin(1, pmax(0, c(alpha - 1.96 * h, alpha + 1.96 * h)))
  q <- stats::quantile(x, probs, type = 7, names = FALSE)
  if (q[1] == q[2]) 0 else (q[2] - q[1]) / (2 * 1.96)
}

# Whether a limit at tail probability alpha lies on the edge of a point mass: a value that at least 0.1% of the
# draws, and at least two, take exactly, whose edge in probability (the share below it, or at or below it) lies within
# the bracket alpha +- 1.96 h of the quantile MCSE, h = sqrt(alpha (1 - alpha) / B) (the condition of the
# validation, decision Q1 of "Cut-off table statistics (2026-12-03)"). Such a limit can jump between that value and
# the next from run to run by more than its quantile MCSE says. A limit inside a point mass that holds every draw
# near it (for example a statistic equal in every draw) has no edge near alpha and does not move.
.rocBayesCutoffPointMass <- function(x, alpha) {
  B <- length(x)
  h <- sqrt(alpha * (1 - alpha) / B)
  u <- unique(x)
  if (length(u) == B)
    return(FALSE)
  counts <- tabulate(match(x, u))
  atoms <- u[counts >= max(2, ceiling(1e-3 * B))]
  for (v in atoms) {
    below <- mean(x < v)
    atOrBelow <- mean(x <= v)
    if ((below > 0 && abs(below - alpha) <= 1.96 * h) || (atOrBelow < 1 && abs(atOrBelow - alpha) <= 1.96 * h))
      return(TRUE)
  }
  FALSE
}

# The median and the limits of one statistic's draws. Type 7 quantiles with their MCSE, or, for the best threshold,
# type 1 quantiles (actual thresholds) with the MCSE of the posterior probability at each, sqrt(P (1 - P) / B), P the
# share of draws at or below the value. Undefined draws (0 / 0) are left out: the summary and its MCSE use the
# defined draws only (decision Q3 of "Cut-off table statistics (2026-12-03)"); with no defined draw there is no value.
# Returns the share left out and the number of draws used.
# The tail probabilities are rounded to 12 significant digits, so that (1 - 0.95) / 2 is 0.025 and not
# 0.025000000000000022: a type 1 quantile at 0.025 of 1,000 draws is then the 25th draw, not the 26th.
.rocBayesCutoffQuantiles <- function(x, ciLevel, threshold = FALSE) {
  alpha <- signif(c(median = 0.5, lower = (1 - ciLevel) / 2, upper = (1 + ciLevel) / 2), 12)
  undefined <- mean(is.nan(x))
  x <- x[!is.nan(x)]
  B <- length(x)
  if (B == 0)
    return(list(undefined = undefined, used = 0))
  if (threshold) {
    value <- stats::quantile(x, alpha, type = 1, names = FALSE)
    P <- vapply(value, function(v) mean(x <= v), numeric(1))
    mcse <- sqrt(P * (1 - P) / B)
  } else {
    value <- stats::quantile(x, alpha, type = 7, names = FALSE)
    mcse <- vapply(alpha, function(a) .rocBayesCutoffQuantileMcse(x, a), numeric(1))
  }
  names(value) <- names(mcse) <- names(alpha)
  # The point-mass check of the limits, for the type 7 rows (every limit of the best threshold is an actual threshold,
  # and its MCSE is already on the probability scale).
  pointMass <- if (threshold) c(lower = FALSE, upper = FALSE) else
    c(lower = .rocBayesCutoffPointMass(x, alpha[["lower"]]), upper = .rocBayesCutoffPointMass(x, alpha[["upper"]]))
  list(undefined = undefined, used = B, value = value, mcse = mcse, pointMass = pointMass)
}

# The share of the draws in a note, as a percentage with 3 significant digits.
.rocBayesCutoffShareText <- function(share) {
  gettextf("%s%%", trimws(formatC(100 * share, digits = 3, format = "fg")))
}

# A threshold in a note, with the classical digits; an outer threshold as -∞ or ∞.
.rocBayesCutoffThresholdText <- function(t, digits) {
  vapply(t, function(x) {
    if (x == -Inf) "-∞" else if (x == Inf) "∞" else trimws(formatC(x, digits = digits, format = "fg"))
  }, character(1))
}

.rocBayesCutoffJoin <- function(parts) {
  if (length(parts) == 1)
    return(parts)
  gettextf("%1$s and %2$s", paste(parts[-length(parts)], collapse = ", "), parts[length(parts)])
}

# Cut-off table ----
.rocBayesCutoffTable <- function(jaspResults, options, ready) {
  if (!isTRUE(options[["cutoffTable"]]))
    return()
  if (!is.null(jaspResults[["cutoffTable"]]))
    return()

  estimand <- .rocBayesCutoffEstimand(options)
  table <- createJaspTable(title = gettext("Posterior Summary at the Cut-off"))
  table$dependOn(c(.rocBayesCutoffStateDependencies(options), "cutoffTable", "ciLevel", "monteCarloError"))
  table$position <- 3

  ciTitle <- .rocBayesCiTitle(options[["ciLevel"]])
  table$addColumnInfo(name = "marker",    title = gettext("Marker"),    type = "string", combine = TRUE)
  table$addColumnInfo(name = "criterion", title = gettext("Criterion"), type = "string", combine = TRUE)
  if (estimand == "observed")
    table$addColumnInfo(name = "threshold", title = gettext("Threshold"), type = "mixed", combine = TRUE)
  table$addColumnInfo(name = "statistic", title = gettext("Statistic"), type = "string")
  table$addColumnInfo(name = "median",    title = gettext("Median"),    type = "mixed")
  table$addColumnInfo(name = "lower",     title = gettext("Lower"),     type = "mixed", overtitle = ciTitle)
  table$addColumnInfo(name = "upper",     title = gettext("Upper"),     type = "mixed", overtitle = ciTitle)
  if (isTRUE(options[["monteCarloError"]]))
    table$addColumnInfo(name = "mcse",    title = gettext("MCSE"),      type = "number", format = "sf:2")
  jaspResults[["cutoffTable"]] <- table

  if (!ready) {
    for (marker in .rocMarkers(options))
      table$addRows(list(marker = decodeColNames(marker)), rowNames = marker)
    return()
  }

  results   <- .rocBayesGetFits(jaspResults)
  cutoffs   <- .rocBayesCutoffState(jaspResults, options)
  criterion <- .rocCriterionLabel(options)
  ciLevel   <- options[["ciLevel"]]
  B         <- 4 * options[["samples"]]
  labels    <- .rocBayesCutoffStatisticLabels()
  mcseOn    <- isTRUE(options[["monteCarloError"]])
  empty     <- .rocBayesDecimalCell(NA, 0)

  parts <- list()
  notes <- list()
  addNote <- function(text, marker) notes[[length(notes) + 1]] <<- list(text = text, row = marker)

  emptyPart <- function(marker, label) {
    part <- list(marker = label, criterion = criterion, statistic = "", median = list(empty), lower = list(empty),
                 upper = list(empty), rowNames = marker)
    if (estimand == "observed")
      part$threshold <- list(empty)
    if (mcseOn)
      part$mcse <- ""
    part[c("marker", "criterion", if (estimand == "observed") "threshold", "statistic", "median", "lower", "upper",
           if (mcseOn) "mcse", "rowNames")]
  }

  for (marker in results$markers) {
    label <- decodeColNames(marker)
    res <- cutoffs[[marker]]
    if (!is.null(res$problem)) {
      parts[[marker]] <- emptyPart(marker, label)
      addNote(res$problem, marker)
      next
    }

    if (estimand == "observed") {
      blocks <- res$blocks
      if (length(blocks) == 0) {
        parts[[marker]] <- emptyPart(marker, label)
        addNote(gettextf("%s: no threshold meets this criterion.", label), marker)
        next
      }
      info <- results$fits[[marker]]
      thresholds <- vapply(blocks, `[[`, numeric(1), "threshold")
      if (options[["cutoffCriterion"]] == "threshold") {
        digits <- .rocTypedDigits(options[["thresholdValue"]])
      } else {
        thrDigits <- .rocThresholdDigits(thresholds, c(info$cases, info$controls))
        digits <- thrDigits$digits
        if (!thrDigits$exact)
          addNote(.rocRoundedThresholdsText(marker), marker)
      }
      if (length(blocks) > 1)
        addNote(gettextf("%1$s: %2$d thresholds are equally good under this criterion. Each has its own row.",
                         label, length(blocks)), marker)
      for (k in seq_along(blocks)) {
        block <- blocks[[k]]
        built <- .rocBayesCutoffRows(block$draws, "observed", ciLevel, mcseOn, labels, label,
                                     exact = list(tp = block$tp, fn = block$fn, tn = block$tn, fp = block$fp,
                                                  a = options[["priorA"]], b = options[["priorB"]]))
        # The threshold on the first row of its block only: JASP does not combine equal mixed cells (app check of
        # the cut-off table), so this shows what the spec's combined column means.
        built$part$threshold <- c(list(.rocThresholdCell(block$threshold, digits)),
                                  rep(list(empty), length(built$part$statistic) - 1))
        built$part$marker    <- rep(label, length(built$part$statistic))
        built$part$criterion <- rep(criterion, length(built$part$statistic))
        built$part$rowNames  <- c(if (k == 1) marker else paste0(marker, "_", k),
                                  paste0(marker, "_", k, "_", names(built$part$statistic)[-1]))
        parts[[paste0(marker, "_", k)]] <- built$part[c("marker", "criterion", "threshold", "statistic", "median",
                                                         "lower", "upper", if (mcseOn) "mcse", "rowNames")]
        for (text in built$notes)
          addNote(text, marker)
      }
    } else {
      info <- results$fits[[marker]]
      built <- .rocBayesCutoffRows(res$draws, "optimal", ciLevel, mcseOn, labels, label,
                                   values = c(info$cases, info$controls))
      n <- length(built$part$statistic)
      built$part$marker    <- rep(label, n)
      built$part$criterion <- rep(criterion, n)
      built$part$rowNames  <- c(marker, paste0(marker, "_", names(built$part$statistic)[-1]))
      parts[[marker]] <- built$part[c("marker", "criterion", "statistic", "median", "lower", "upper",
                                      if (mcseOn) "mcse", "rowNames")]
      for (text in built$notes)
        addNote(text, marker)
      # The thresholds the criterion chooses on these data, for reference (the always-shown note under "optimal").
      chosen <- sort(res$dataChosen)
      chosenDigits <- .rocThresholdDigits(chosen, c(info$cases, info$controls))$digits
      addNote(gettextf("Best threshold in the population, re-chosen in each draw. On these data the criterion chooses %s.",
                       .rocBayesCutoffJoin(.rocBayesCutoffThresholdText(chosen, chosenDigits))), marker)
    }
  }

  # Plain column vectors (the statistic names only served the row names).
  parts <- lapply(unname(parts), function(part) lapply(part, unname))
  .rocSetTableColumns(table, parts)

  # jaspBase keys footnotes on their text, so a text that several markers share (two markers whose chosen
  # thresholds print the same) is added once, with every such marker's row.
  texts <- vapply(notes, `[[`, "", "text")
  rows  <- vapply(notes, `[[`, "", "row")
  for (text in unique(texts))
    table$addFootnote(text, colNames = "marker", rowNames = unique(rows[texts == text]))

  prevalence <- .rocBayesCutoffPrevalence(options)
  if (!is.null(prevalence))
    table$addFootnote(.rocPrevalenceText(prevalence))
  if (estimand == "observed" && options[["cutoffCriterion"]] != "threshold")
    table$addFootnote(gettext("The threshold was chosen on these data, so its accuracy in new data is likely to be lower."))
}

# The rows of one block (one threshold under "observed", the marker under "optimal") and the notes they need.
# Under "observed" the sensitivity and specificity are exact Beta quantiles (exact: the counts and the prior), with
# JASP's default number format and no MCSE. Every draw-based number gets d decimals from its MCSE
# (.rocBayesDigits); an infinite value is shown as such and its MCSE does not enter the mcse cell; undefined draws
# (0 / 0) are left out with a note, and only a statistic with no defined draw gets an empty row. Under "optimal" the first row is the best threshold, with
# the classical threshold digits (values: the marker's observed values).
.rocBayesCutoffRows <- function(draws, estimand, ciLevel, mcseOn, labels, label, exact = NULL,
                                values = NULL) {
  stats <- .rocBayesCutoffStatistics(draws, estimand)
  if (estimand == "optimal")
    stats <- c(list(threshold = draws$threshold), stats)
  alpha <- c(median = 0.5, lower = (1 - ciLevel) / 2, upper = (1 + ciLevel) / 2)

  part <- list(statistic = character(0), median = list(), lower = list(), upper = list(), mcse = list())
  notes <- character(0)
  infiniteStats <- character(0)
  undefinedNotes <- character(0)
  fewStats <- character(0)
  massStats <- list(lower = character(0), upper = character(0))

  for (name in names(stats)) {
    cells <- list()
    mcseCell <- ""
    if (estimand == "observed" && name %in% c("sensitivity", "specificity")) {
      shapes <- if (name == "sensitivity") c(exact$tp + exact$a, exact$fn + exact$b) else
        c(exact$tn + exact$a, exact$fp + exact$b)
      for (side in names(alpha))
        cells[[side]] <- jaspBase::createMixedRow(stats::qbeta(alpha[[side]], shapes[1], shapes[2]), "number")
    } else {
      summary <- .rocBayesCutoffQuantiles(stats[[name]], ciLevel, threshold = name == "threshold")
      if (summary$undefined > 0)
        undefinedNotes <- c(undefinedNotes,
                            if (summary$used == 0)
                              gettextf("%1$s: %2$s is undefined (0 / 0) in every draw.", label, labels[[name]])
                            else
                              gettextf("%1$s: %2$s is undefined (0 / 0) in %3$s of the draws; the summary uses the other draws.",
                                       label, labels[[name]], .rocBayesCutoffShareText(summary$undefined)))
      if (summary$used > 0 && summary$used * (1 - ciLevel) / 2 < 20)
        fewStats <- c(fewStats, name)
      if (summary$used > 0)
        for (side in c("lower", "upper"))
          if (isTRUE(summary$pointMass[[side]]))
            massStats[[side]] <- c(massStats[[side]], name)
      if (summary$used == 0) {
        for (side in names(alpha))
          cells[[side]] <- .rocBayesDecimalCell(NA, 0)
      } else if (name == "threshold") {
        finite <- summary$value[is.finite(summary$value)]
        thrDigits <- .rocThresholdDigits(finite, values)
        if (!thrDigits$exact)
          notes <- c(notes, gettextf("%s: the thresholds are rounded for display. Even 15 significant digits cannot show each of them between the two observed values it separates.",
                                     label))
        for (side in names(alpha))
          cells[[side]] <- .rocThresholdCell(summary$value[[side]], thrDigits$digits)
        mcseCell <- max(summary$mcse)
      } else {
        finiteMcse <- summary$mcse[is.finite(summary$value) & is.finite(summary$mcse)]
        digits <- stats::setNames(.rocBayesDigits(summary$mcse), names(alpha))
        digits[!is.finite(digits)] <- 0
        for (side in names(alpha))
          cells[[side]] <- if (name %in% c("ppv", "npv"))
            # PPV and NPV in significant figures, as the classical cut-off table ("sf:4;dp:3"), so that a small value
            # at a low prevalence does not show as 0.000 (decision of 2026-12-03, option (b)).
            jaspBase::createMixedRow(summary$value[[side]], "number", list("sf:4;dp:3"))
          else
            .rocBayesDecimalCell(summary$value[[side]], digits[[side]])
        if (length(finiteMcse) > 0)
          mcseCell <- max(finiteMcse)
        if (any(is.infinite(summary$value)))
          infiniteStats <- c(infiniteStats, name)
      }
    }
    part$statistic <- c(part$statistic, stats::setNames(labels[[name]], name))
    part$median <- c(part$median, list(cells$median))
    part$lower  <- c(part$lower,  list(cells$lower))
    part$upper  <- c(part$upper,  list(cells$upper))
    part$mcse   <- c(part$mcse,   list(mcseCell))
  }

  for (name in infiniteStats)
    notes <- c(notes, gettextf("%1$s: the upper limit of %2$s is infinite.", label, labels[[name]]))
  notes <- c(notes, undefinedNotes)

  if (estimand == "optimal") {
    outer <- mean(draws$outer)
    if (outer > 0)
      notes <- c(notes, gettextf("%1$s: %2$s of the draws chose an outer threshold (everyone or nobody positive).",
                                 label, .rocBayesCutoffShareText(outer)))
    if (draws$ties > 0)
      notes <- c(notes, gettextf("%1$s: %2$s draws had equally good thresholds; the lowest was used.",
                                 label, formatC(draws$ties, format = "d", big.mark = ",")))
  }

  # Too few draws beyond a limit: B min(alpha, 1 - alpha) < 20, with B the statistic's defined draws.
  if (length(fewStats) > 0) {
    drawnText <- .rocBayesCutoffJoin(unname(labels[fewStats]))
    notes <- c(notes,
               gettextf("%1$s: the lower limit of %2$s rests on few draws beyond it, so it and its MCSE may be imprecise. Increase the number of samples.",
                        label, drawnText),
               gettextf("%1$s: the upper limit of %2$s rests on few draws beyond it, so it and its MCSE may be imprecise. Increase the number of samples.",
                        label, drawnText))
  }

  # A limit at a point mass (decision Q1 of 2026-12-03): one note per side, listing the
  # statistics, as the tail notes.
  level <- .rocBayesLevelText(ciLevel)
  for (side in c("lower", "upper")) {
    if (length(massStats[[side]]) == 0)
      next
    which <- .rocBayesCutoffJoin(unname(labels[massStats[[side]]]))
    notes <- c(notes, if (side == "lower")
      gettextf("%1$s: the lower limit of the %2$s%% credible interval of %3$s lies at a value that many draws share exactly, so it may change between runs more than its Monte Carlo error suggests.",
               label, level, which)
    else
      gettextf("%1$s: the upper limit of the %2$s%% credible interval of %3$s lies at a value that many draws share exactly, so it may change between runs more than its Monte Carlo error suggests.",
               label, level, which))
  }

  if (!mcseOn)
    part$mcse <- NULL
  list(part = part, notes = notes)
}
