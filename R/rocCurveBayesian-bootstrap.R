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

# The Bayesian bootstrap of the Bayesian ROC Curve (dev/interface.md, "Nonparametric AUC posterior: the Bayesian
# bootstrap (opt-in)" and "Paired comparison (opt-in)"): the exact posterior mean and SD of the half-count AUC, its
# draws in the spec's RNG order, the table "AUC without a Distributional Model (Bayesian Bootstrap)", and the paired
# comparison of markers with shared weights.
#
# Every marker is oriented first (.rocBayesOrient: "lower" negates the values), so the kernel is always the
# "higher" one, K_ij = 1 if x_i > y_j, 1/2 if x_i = y_j, 0 otherwise. For "lower" this is 1 minus the "higher"
# kernel of the raw values, as the spec defines it, and "lower" gives the same draws as the negated marker.

# The weights ----
# The chunk size of "One draw, and the draw order": at most about 2.5e7 doubles per chunk.
.rocBayesBootstrapChunkSize <- function(n, m) {
  max(1, floor(2.5e7 / (as.double(n) + m)))
}

# The weights of bc draws, in the spec's order: per draw rexp(n) for the controls in row order, then rexp(m) for the
# cases, as the one batched form the spec allows, matrix(rexp((n + m) * bc), nrow = n + m), filled column by column.
# q (n x bc) and p (m x bc) hold one draw per column, each column normalised to sum 1. A class of size 1 still
# consumes its rexp(1).
.rocBayesBootstrapWeights <- function(n, m, bc) {
  .rocBayesBootstrapNormalise(matrix(stats::rexp((n + m) * bc), nrow = n + m), n)
}

# Splits the exponential draws e ((n + m) x b) into the normalised control weights q and case weights p.
.rocBayesBootstrapNormalise <- function(e, n) {
  q <- e[seq_len(n), , drop = FALSE]
  p <- e[-seq_len(n), , drop = FALSE]
  list(q = q / rep(colSums(q), each = nrow(q)), p = p / rep(colSums(p), each = nrow(p)))
}

# Runs fun(q, p) on the weights of B draws in draw order and returns the list of its results, one per block. The
# exponential draws come in chunks of the spec's size Bc ("One draw, and the draw order"); each chunk is then used
# in blocks of columns of at most 2.5e6 values, so the copies made for the weights and the AUCs stay small next to
# the chunk itself (about 200 MB at most). The blocks do not change the draws. chunk overrides Bc (the validation
# checks that every chunk size gives the same draws).
.rocBayesBootstrapLoop <- function(n, m, B, fun, chunk = NULL) {
  bc <- if (is.null(chunk)) .rocBayesBootstrapChunkSize(n, m) else chunk
  block <- max(1, floor(2.5e6 / (as.double(n) + m)))
  out <- list()
  done <- 0
  while (done < B) {
    b <- min(bc, B - done)
    e <- stats::rexp((n + m) * b)
    dim(e) <- c(n + m, b)                                    # the batched form, without a copy
    for (first in seq(1, b, by = block)) {
      w <- .rocBayesBootstrapNormalise(e[, first:min(b, first + block - 1), drop = FALSE], n)
      out[[length(out) + 1]] <- fun(w$q, w$p)
    }
    rm(e)
    done <- done + b
  }
  out
}

# The number of blocks (calls of fun) that .rocBayesBootstrapLoop makes for B draws, for the progress bar.
.rocBayesBootstrapBlockCount <- function(n, m, B) {
  bc <- .rocBayesBootstrapChunkSize(n, m)
  block <- max(1, floor(2.5e6 / (as.double(n) + m)))
  full <- floor(B / bc)
  rest <- B - full * bc
  full * ceiling(bc / block) + if (rest > 0) ceiling(rest / block) else 0
}

# The AUC of one draw ----
# For oriented values: the controls sorted once, and for each case lo = the number of controls below it and hi =
# the number at or below it (findInterval, as .rocBootstrapAucs).
.rocBayesBootstrapPlacements <- function(cases, controls) {
  ord <- order(controls)
  sorted <- controls[ord]
  list(ord = ord, lo = findInterval(cases, sorted, left.open = TRUE), hi = findInterval(cases, sorted))
}

# Column-wise cumulative sums of a matrix, with a row of zeros on top (row k + 1 holds the sum of rows 1 to k).
.rocBayesBootstrapColCumsum <- function(Q) {
  if (nrow(Q) > ncol(Q)) {
    Q <- apply(Q, 2, cumsum)
    if (!is.matrix(Q))
      Q <- matrix(Q, nrow = 1)
  } else if (nrow(Q) > 1) {
    for (k in 2:nrow(Q))
      Q[k, ] <- Q[k - 1, ] + Q[k, ]
  }
  rbind(0, Q)
}

# AUC_b of the draws in the columns of q and p: with F_k the summed weight of the k smallest controls,
# s_i = (F_lo_i + F_hi_i) / 2 and AUC_b = sum_i p_i s_i ("One draw").
.rocBayesBootstrapAucDraws <- function(placements, q, p) {
  Fc <- .rocBayesBootstrapColCumsum(q[placements$ord, , drop = FALSE])
  s <- (Fc[placements$lo + 1, , drop = FALSE] + Fc[placements$hi + 1, , drop = FALSE]) / 2
  colSums(p * s)
}

# The weighted ROC points of one draw at the pROC thresholds (the midpoints of the distinct oriented values, with
# -Inf and Inf): TPR(t) = sum_i p_i [x_i > t], FPR(t) = sum_j q_j [y_j > t], from cumulative weights. p and q are
# vectors (one draw). Used by the checks of the draws (the area under each draw's curve is AUC_b).
.rocBayesBootstrapRocPoints <- function(cases, controls, p, q) {
  v <- sort(unique(c(cases, controls)))
  thresholds <- c(-Inf, (v[-1] + v[-length(v)]) / 2, Inf)
  pos <- function(values, w) {
    ord <- order(values)
    above <- rev(cumsum(rev(w[ord])))
    k <- findInterval(thresholds, values[ord]) + 1
    c(above, 0)[k]
  }
  list(threshold = thresholds, tpr = pos(cases, p), fpr = pos(controls, q))
}

# Exact moments ----
# The exact posterior variance of sum_ij p_i q_j K_ij for a kernel with these placement values ("Exact posterior
# mean and SD"): (n s10 + m s01 + kappa - A^2) / ((m + 1)(n + 1)), with divisors m and n in s10 and s01.
.rocBayesBootstrapVariance <- function(A, V10, V01, kappa, m, n) {
  m <- as.double(m)
  n <- as.double(n)
  s10 <- mean((V10 - A)^2)
  s01 <- mean((V01 - A)^2)
  (n * s10 + m * s01 + kappa - A^2) / ((m + 1) * (n + 1))
}

# The kernel sums of one marker, from lo and hi in O((m + n) log n): A, the placement values V10 and V01, kappa,
# and whether every K_ij is equal (no tie between the classes and no overlap, or its mirror). Counts are doubles.
.rocBayesBootstrapKernel <- function(cases, controls) {
  m <- as.double(length(cases))
  n <- as.double(length(controls))
  sc <- sort(controls)
  lo <- findInterval(cases, sc, left.open = TRUE)
  hi <- findInterval(cases, sc)
  sx <- sort(cases)
  casesBelow   <- findInterval(controls, sx, left.open = TRUE)
  casesAtBelow <- findInterval(controls, sx)
  R <- (lo + hi) / 2                                        # sum_j K_ij
  C <- (m - casesAtBelow) + (casesAtBelow - casesBelow) / 2 # sum_i K_ij
  A <- sum(R) / (m * n)
  kappa <- (sum(as.double(lo)) + sum(as.double(hi - lo)) / 4) / (m * n)
  list(A = A, V10 = R / n, V01 = C / m, kappa = kappa, m = m, n = n,
       constant = all(lo == n) || all(hi == 0))
}

# The exact mean and SD of one marker's AUC. With every K_ij equal the SD is 0 exactly.
.rocBayesBootstrapMoments <- function(kernel) {
  v <- .rocBayesBootstrapVariance(kernel$A, kernel$V10, kernel$V01, kernel$kappa, kernel$m, kernel$n)
  sd <- if (kernel$constant) 0 else sqrt(max(v, 0))
  list(mean = kernel$A, sd = sd)
}

# Quantiles of independent draws ----
# The type 7 quantile of B independent draws at alpha, its MCSE and the tail flag ("Monte Carlo error and digits"):
# MCSE = (Q(alpha + 1.96 h) - Q(alpha - 1.96 h)) / (2 x 1.96), h = sqrt(alpha (1 - alpha) / B), the probabilities
# cut to [0, 1]; the limit rests on few draws beyond it when B min(alpha, 1 - alpha) < 20.
.rocBayesBootstrapQuantile <- function(draws, alpha) {
  B <- length(draws)
  h <- sqrt(alpha * (1 - alpha) / B)
  probs <- c(alpha, max(0, alpha - 1.96 * h), min(1, alpha + 1.96 * h))
  q <- stats::quantile(draws, probs, type = 7, names = FALSE)
  list(value = q[1], mcse = (q[3] - q[2]) / (2 * 1.96), few = B * min(alpha, 1 - alpha) < 20)
}

# The central interval at ciLevel, with the MCSE and the decimals of each limit.
.rocBayesBootstrapInterval <- function(draws, ciLevel) {
  lower <- .rocBayesBootstrapQuantile(draws, (1 - ciLevel) / 2)
  upper <- .rocBayesBootstrapQuantile(draws, (1 + ciLevel) / 2)
  mcse <- c(lower = lower$mcse, upper = upper$mcse)
  # .rocBayesDigits drops the names.
  digits <- stats::setNames(as.numeric(.rocBayesDigits(mcse)), c("lower", "upper"))
  list(lower = lower$value, upper = upper$value, mcse = mcse, digits = digits,
       lowerFew = lower$few, upperFew = upper$few)
}

# One marker's draws ----
# The AUC draws of one marker (cases and controls in row order), oriented by direction. With every K_ij equal the
# draws are set to the exact value A, which they equal up to rounding (the weights sum to 1 up to rounding).
.rocBayesBootstrapMarker <- function(cases, controls, direction, B, chunk = NULL) {
  values <- .rocBayesOrient(cases, controls, direction)
  placements <- .rocBayesBootstrapPlacements(values$cases, values$controls)
  draws <- unlist(.rocBayesBootstrapLoop(length(values$controls), length(values$cases), B, function(q, p) {
    .rocBayesBootstrapAucDraws(placements, q, p)
  }, chunk = chunk), use.names = FALSE)
  kernel <- .rocBayesBootstrapKernel(values$cases, values$controls)
  if (kernel$constant)
    draws[] <- kernel$A
  c(list(draws = draws, constant = kernel$constant), .rocBayesBootstrapMoments(kernel))
}

# The state: per marker, the AUC draws and the exact mean and SD, after the marker's seed ("Seeds and states"). It
# depends on the data, the samples and the seed, not on the prior width, the level or the display options.
.rocBayesBootstrapDependencies <- function(options) {
  deps <- c(.rocBayesDataDependencies, "samples", "setSeed")
  if (isTRUE(options[["setSeed"]]))
    deps <- c(deps, "seed")
  deps
}

.rocBayesBootstrapState <- function(jaspResults, options) {
  if (!is.null(jaspResults[["rocBayesBootstrapState"]]))
    return(jaspResults[["rocBayesBootstrapState"]]$object)

  results <- .rocBayesGetFits(jaspResults)
  usable  <- Filter(function(marker) is.null(results$fits[[marker]]$problem), results$markers)
  B <- 4 * options[["samples"]]

  draws <- list()
  if (length(usable) > 0) {
    startProgressbar(length(usable), gettext("Bayesian bootstrap"))
    for (marker in usable) {
      info <- results$fits[[marker]]
      .setSeedJASP(options)
      draws[[marker]] <- .rocBayesBootstrapMarker(info$cases, info$controls, options[["direction"]], B)
      progressbarTick()
    }
  }

  state <- createJaspState(draws)
  state$dependOn(.rocBayesBootstrapDependencies(options))
  jaspResults[["rocBayesBootstrapState"]] <- state
  draws
}

# The too-few-tail-draws note ("Notes (Bayesian)"), for the limits of independent draws that rest on few draws
# beyond them: one note per row, naming both limits when both fire (provisional, decision 12). NULL when neither.
.rocBayesBootstrapTailText <- function(label, lowerFew, upperFew) {
  if (lowerFew && upperFew)
    gettextf("%s: the lower and upper limits rest on few draws beyond them, so they and their MCSEs may be imprecise. Increase the number of samples.", label)
  else if (lowerFew)
    gettextf("%s: the lower limit rests on few draws beyond it, so it and its MCSE may be imprecise. Increase the number of samples.", label)
  else if (upperFew)
    gettextf("%s: the upper limit rests on few draws beyond it, so it and its MCSE may be imprecise. Increase the number of samples.", label)
  else
    NULL
}

# Bayesian bootstrap table ----
.rocBayesBootstrapTable <- function(jaspResults, options, ready) {
  if (!isTRUE(options[["bayesianBootstrapTable"]]) || !is.null(jaspResults[["bayesianBootstrapTable"]]))
    return()

  table <- createJaspTable(title = gettext("AUC without a Distributional Model (Bayesian Bootstrap)"))
  table$dependOn(c(.rocBayesBootstrapDependencies(options), "bayesianBootstrapTable", "ciLevel", "monteCarloError"))
  table$position <- 2

  ciTitle <- .rocBayesCiTitle(options[["ciLevel"]])
  table$addColumnInfo(name = "marker",    title = gettext("Marker"),     type = "string")
  table$addColumnInfo(name = "nPositive", title = gettext("n Positive"), type = "integer")
  table$addColumnInfo(name = "nNegative", title = gettext("n Negative"), type = "integer")
  table$addColumnInfo(name = "mean",      title = gettext("Mean"),       type = "number")
  table$addColumnInfo(name = "sd",        title = gettext("SD"),         type = "number")
  table$addColumnInfo(name = "lower",     title = gettext("Lower"),      type = "mixed", overtitle = ciTitle)
  table$addColumnInfo(name = "upper",     title = gettext("Upper"),      type = "mixed", overtitle = ciTitle)
  if (isTRUE(options[["monteCarloError"]]))
    table$addColumnInfo(name = "mcse",    title = gettext("MCSE"),       type = "number", format = "sf:2")
  jaspResults[["bayesianBootstrapTable"]] <- table

  if (!ready) {
    for (marker in .rocMarkers(options))
      table$addRows(list(marker = decodeColNames(marker)), rowNames = marker)
    return()
  }

  results <- .rocBayesGetFits(jaspResults)
  draws   <- .rocBayesBootstrapState(jaspResults, options)

  parts <- list()
  notes <- list()
  addNote <- function(text, marker) notes[[length(notes) + 1]] <<- list(text = text, row = marker)

  for (marker in results$markers) {
    info  <- results$fits[[marker]]
    label <- decodeColNames(marker)
    part <- list(marker = label, nPositive = info$nPositive, nNegative = info$nNegative, mean = "", sd = "",
                 lower = list(.rocBayesDecimalCell(NA, 0)), upper = list(.rocBayesDecimalCell(NA, 0)),
                 rowNames = marker)
    if (isTRUE(options[["monteCarloError"]]))
      part$mcse <- ""

    bb <- draws[[marker]]
    if (is.null(info$problem) && !is.null(bb)) {
      ci <- .rocBayesBootstrapInterval(bb$draws, options[["ciLevel"]])
      part$mean  <- bb$mean
      part$sd    <- bb$sd
      part$lower <- list(.rocBayesDecimalCell(ci$lower, ci$digits[["lower"]]))
      part$upper <- list(.rocBayesDecimalCell(ci$upper, ci$digits[["upper"]]))
      if (isTRUE(options[["monteCarloError"]]))
        part$mcse <- max(ci$mcse)
      # The notes sit on the marker cell: JASP draws no footnote marker on the mixed lower and upper cells.
      if (bb$constant)
        addNote(gettextf("%s: the classes do not overlap, so every draw gives the same AUC. The Bayesian bootstrap cannot express values not seen in the data.",
                         label), marker)
      tail <- .rocBayesBootstrapTailText(label, ci$lowerFew, ci$upperFew)
      if (!is.null(tail))
        addNote(tail, marker)
    }

    # The classical marker notes, as the AUC table.
    if (!is.null(info$problem))
      addNote(info$problem, marker)
    if (isTRUE(info$nInfinite > 0))
      addNote(sprintf(ngettext(info$nInfinite,
                               "%1$s: %2$d infinite value was treated as missing.",
                               "%1$s: %2$d infinite values were treated as missing."),
                      label, info$nInfinite), marker)
    if (info$nRemoved > 0)
      addNote(sprintf(ngettext(info$nRemoved,
                               "%1$s: %2$d row with a missing value was left out.",
                               "%1$s: %2$d rows with a missing value were left out."),
                      label, info$nRemoved), marker)

    parts[[marker]] <- part
  }

  .rocSetTableColumns(table, parts)

  for (note in notes)
    table$addFootnote(note$text, colNames = "marker", rowNames = note$row)
  for (marker in results$textLevels)
    table$addFootnote(gettextf("%s has text labels. Its level order (1, 2, ...) is used as the marker value.",
                               decodeColNames(marker)), colNames = "marker", rowNames = marker)
  table$addFootnote(gettext("No distributional model: posterior from the Bayesian bootstrap, ties count one half. Can differ from the model's AUC."))
}

# Paired comparison: exact moments ----
# Dominance counts of one pair of markers on the same rows, oriented: for each of the four combinations of strict
# (">") and weak (">=") order on each marker, the number of case-control pairs (i, j) with x1_i op1 y1_j and
# x2_i op2 y2_j. Returned as c(gg, ge, eg, ee): gg = (>, >), ge = (>, >=), eg = (>=, >), ee = (>=, >=).

# By blocks of cases against all controls, at most 1e7 kernel values per block.
.rocBayesDominanceBlocks <- function(x1, x2, y1, y2) {
  m <- length(x1)
  n <- length(y1)
  size <- max(1, floor(1e7 / n))
  out <- c(gg = 0, ge = 0, eg = 0, ee = 0)
  for (start in seq(1, m, by = size)) {
    idx <- start:min(m, start + size - 1)
    g1 <- outer(x1[idx], y1, ">")
    e1 <- outer(x1[idx], y1, ">=")
    g2 <- outer(x2[idx], y2, ">")
    e2 <- outer(x2[idx], y2, ">=")
    out <- out + c(sum(g1 & g2), sum(g1 & e2), sum(e1 & g2), sum(e1 & e2))
  }
  out
}

# By a sweep in the order of marker 1 with a Fenwick tree over the ranks of marker 2, O((m + n) log(m + n)). Under a
# strict order on marker 1 the cases come before the controls of equal value (an equal control is not counted);
# under a weak order after them. Each case queries the controls inserted so far below its rank of marker 2 (strict)
# and at or below it (weak).
.rocBayesDominanceFenwick <- function(x1, x2, y1, y2) {
  m <- length(x1)
  n <- length(y1)
  levels2 <- sort(unique(c(x2, y2)))
  rx <- match(x2, levels2)
  ry <- match(y2, levels2)
  size <- length(levels2)
  value <- c(y1, x1)
  isCase <- c(rep(FALSE, n), rep(TRUE, m))
  rank2 <- c(ry, rx)

  sweep <- function(strict1) {
    ord <- order(value, if (strict1) !isCase else isCase)
    tree <- numeric(size)
    total <- c(strict = 0, weak = 0)
    for (e in ord) {
      r <- rank2[e]
      if (isCase[e]) {
        # Prefix sums up to r - 1 (strict on marker 2) and up to r (weak).
        s <- 0
        k <- r - 1
        while (k > 0) {
          s <- s + tree[k]
          k <- bitwAnd(k, k - 1L)
        }
        t <- 0
        k <- r
        while (k > 0) {
          t <- t + tree[k]
          k <- bitwAnd(k, k - 1L)
        }
        total <- total + c(s, t)
      } else {
        k <- r
        while (k <= size) {
          tree[k] <- tree[k] + 1
          k <- k + bitwAnd(k, -k)
        }
      }
    }
    total
  }
  strict <- sweep(TRUE)
  weak <- sweep(FALSE)
  c(gg = strict[["strict"]], ge = strict[["weak"]], eg = weak[["strict"]], ee = weak[["weak"]])
}

# The dominance counts, by blocks when m n <= 1e7 and by the Fenwick sweep above (as the spec requires).
.rocBayesDominance <- function(x1, x2, y1, y2) {
  if (as.double(length(x1)) * length(y1) > 1e7)
    .rocBayesDominanceFenwick(x1, x2, y1, y2)
  else
    .rocBayesDominanceBlocks(x1, x2, y1, y2)
}

# The exact summary of one pair (first minus second) from the two kernels and the dominance counts: the mean and SD
# of D, and the signs of L_ij = K1_ij - K2_ij. With the joint counts n(a, b) of the orders a of marker 1 and b of
# marker 2 (">", "=", "<"): the cross term sum_ij K1_ij K2_ij = n(>, >) + (n(>, =) + n(=, >)) / 2 + n(=, =) / 4;
# L_ij > 0 on (>, =), (>, <), (=, <), and L_ij < 0 on the mirror cells.
.rocBayesPairExact <- function(k1, k2, dominance) {
  m <- k1$m
  n <- k1$n
  gg <- dominance[["gg"]]
  ge <- dominance[["ge"]] - gg     # (>, =)
  eg <- dominance[["eg"]] - gg     # (=, >)
  ee <- dominance[["ee"]] - gg - ge - eg
  cross <- gg + (ge + eg) / 2 + ee / 4
  # (>, <) = n1(>) - (>, >) - (>, =) and (=, <) = n1(=) - (=, >) - (=, =); likewise for marker 2.
  positive <- ge + (k1$greater - gg - ge) + (k1$ties - eg - ee)
  negative <- eg + (k2$greater - gg - eg) + (k2$ties - ge - ee)
  sumSq1 <- k1$greater + k1$ties / 4
  sumSq2 <- k2$greater + k2$ties / 4
  kappa <- (sumSq1 + sumSq2 - 2 * cross) / (m * n)
  A <- k1$A - k2$A
  v <- .rocBayesBootstrapVariance(A, k1$V10 - k2$V10, k1$V01 - k2$V01, kappa, m, n)
  list(mean = A, sd = if (positive == 0 && negative == 0) 0 else sqrt(max(v, 0)), cross = cross,
       nPositive = positive, nNegative = negative)
}

# The kernel of one marker on the comparison's rows, with the numbers of case-control pairs ordered (case above) and
# tied.
.rocBayesComparisonKernel <- function(cases, controls) {
  kernel <- .rocBayesBootstrapKernel(cases, controls)
  sc <- sort(controls)
  lo <- findInterval(cases, sc, left.open = TRUE)
  kernel$greater <- sum(as.double(lo))
  kernel$ties <- sum(as.double(findInterval(cases, sc) - lo))
  kernel
}

# Paired comparison: the draws ----
# The comparison on the listwise rows: one set of weights (p, q) per draw, after the comparison's seed, shared by
# every marker and every pair. values is a list of the markers' values on these rows (oriented by the caller's
# direction here), isCase the class of each row. usable names the markers with a curve on these rows. Returns per
# marker the AUC draws (only for the usable markers) and the kernels.
.rocBayesComparisonDraws <- function(values, isCase, usable, direction, B, chunk = NULL, tick = NULL) {
  oriented <- lapply(values, function(v) .rocBayesOrient(v[isCase], v[!isCase], direction))
  placements <- lapply(oriented[usable], function(o) .rocBayesBootstrapPlacements(o$cases, o$controls))
  m <- sum(isCase)
  n <- sum(!isCase)
  chunks <- .rocBayesBootstrapLoop(n, m, B, function(q, p) {
    res <- lapply(placements, function(pl) .rocBayesBootstrapAucDraws(pl, q, p))
    if (!is.null(tick))
      tick()
    res
  }, chunk = chunk)
  draws <- lapply(stats::setNames(usable, usable), function(marker)
    unlist(lapply(chunks, `[[`, marker), use.names = FALSE))
  kernels <- lapply(oriented[usable], function(o) .rocBayesComparisonKernel(o$cases, o$controls))
  list(draws = draws, kernels = kernels, oriented = oriented[usable])
}

# The summary of one pair: exact mean and SD, the D draws and the exact cases of P(D > 0) ("Paired comparison").
# Every L_ij >= 0 with one > 0 gives P = 1; every L_ij <= 0 gives P = 0; every L_ij = 0 gives D = 0 in every draw.
.rocBayesComparisonPair <- function(draws, a, b) {
  k1 <- draws$kernels[[a]]
  k2 <- draws$kernels[[b]]
  o1 <- draws$oriented[[a]]
  o2 <- draws$oriented[[b]]
  exact <- .rocBayesPairExact(k1, k2, .rocBayesDominance(o1$cases, o2$cases, o1$controls, o2$controls))
  D <- draws$draws[[a]] - draws$draws[[b]]
  same <- exact$nPositive == 0 && exact$nNegative == 0
  if (same)
    D[] <- 0
  pExact <- if (exact$nNegative == 0 && exact$nPositive > 0) 1 else if (exact$nPositive == 0) 0 else NA
  c(exact, list(D = D, same = same, pExact = pExact))
}

# The state: the D draws and exact summaries of every pair, and the rows used ("Seeds and states"). Same
# dependencies as the bootstrap state.
.rocBayesComparisonState <- function(jaspResults, dataset, options) {
  if (!is.null(jaspResults[["rocBayesComparisonState"]]))
    return(jaspResults[["rocBayesComparisonState"]]$object)

  results <- .rocBayesGetFits(jaspResults)
  markers <- results$markers
  y <- results$outcome$y

  # The markers' values as the per-marker fits read them: infinite values as missing, text labels by level order.
  values <- lapply(stats::setNames(markers, markers), function(marker) {
    v <- .rocMarkerNumeric(dataset[[marker]])$values
    v[is.infinite(v)] <- NA_real_
    v
  })
  complete <- !is.na(y)
  for (marker in markers)
    complete <- complete & !is.na(values[[marker]])
  nComplete <- sum(complete)
  isCase <- y[complete] == results$outcome$positive
  nPos <- sum(isCase)
  nNeg <- sum(!isCase)

  out <- list(nComplete = nComplete, nRemoved = length(y) - nComplete, nPositive = nPos, nNegative = nNeg,
              listwiseProblem = NULL, problems = list(), pairs = list())

  if (nPos == 0 || nNeg == 0) {
    out$listwiseProblem <- gettextf(
      "The comparison uses only rows where the outcome and every marker are present. These rows hold %1$d positive and %2$d negative cases, and the comparison needs at least one in each class.",
      nPos, nNeg)
  } else {
    sub <- lapply(values, function(v) v[complete])
    # A marker without a curve on these rows: the classical texts, with the rows named.
    for (marker in markers) {
      v <- sub[[marker]]
      if (length(unique(v)) == 1)
        out$problems[[marker]] <- gettextf("No ROC curve for %s: the marker is constant.",
                                           gettextf("%s on the rows used for the comparison", decodeColNames(marker)))
    }
    usable <- setdiff(markers, names(out$problems))
    # Progress: one tick per block of draws (.rocBayesBootstrapLoop) and one per pair.
    B <- 4 * options[["samples"]]
    pairs <- Filter(function(pair) all(pair %in% usable), utils::combn(markers, 2, simplify = FALSE))
    if (length(usable) > 0)
      startProgressbar(.rocBayesBootstrapBlockCount(nNeg, nPos, B) + length(pairs),
                       gettext("Comparing markers (Bayesian bootstrap)"))
    .setSeedJASP(options)
    draws <- .rocBayesComparisonDraws(sub, isCase, usable, options[["direction"]], B,
                                      tick = if (length(usable) > 0) progressbarTick)
    for (pair in pairs) {
      out$pairs[[paste(pair, collapse = "_vs_")]] <- .rocBayesComparisonPair(draws, pair[1], pair[2])
      progressbarTick()
    }
  }

  state <- createJaspState(out)
  state$dependOn(.rocBayesBootstrapDependencies(options))
  jaspResults[["rocBayesComparisonState"]] <- state
  out
}

# Paired comparison table ----
.rocBayesComparisonTable <- function(jaspResults, dataset, options, ready) {
  if (!isTRUE(options[["comparisonTable"]]) || length(.rocMarkers(options)) < 2)
    return()
  if (!is.null(jaspResults[["comparisonTable"]]))
    return()

  table <- createJaspTable(title = gettext("Paired Comparison of AUCs (Bayesian Bootstrap)"))
  table$dependOn(c(.rocBayesBootstrapDependencies(options), "comparisonTable", "ciLevel", "monteCarloError"))
  table$position <- 4

  ciTitle <- .rocBayesCiTitle(options[["ciLevel"]])
  table$addColumnInfo(name = "marker1",   title = gettext("Marker 1"),          type = "string")
  table$addColumnInfo(name = "marker2",   title = gettext("Marker 2"),          type = "string")
  table$addColumnInfo(name = "n",         title = gettext("n"),                 type = "integer")
  table$addColumnInfo(name = "mean",      title = gettext("Mean"),              type = "number")
  table$addColumnInfo(name = "sd",        title = gettext("SD"),                type = "number")
  table$addColumnInfo(name = "lower",     title = gettext("Lower"),             type = "mixed", overtitle = ciTitle)
  table$addColumnInfo(name = "upper",     title = gettext("Upper"),             type = "mixed", overtitle = ciTitle)
  table$addColumnInfo(name = "pPositive", title = gettext("P(Δ > 0 | data)"), type = "mixed")
  if (isTRUE(options[["monteCarloError"]]))
    table$addColumnInfo(name = "mcse",    title = gettext("MCSE"),              type = "number", format = "sf:2")
  jaspResults[["comparisonTable"]] <- table

  pairs <- utils::combn(.rocMarkers(options), 2, simplify = FALSE)
  if (!ready) {
    for (pair in pairs)
      table$addRows(list(marker1 = decodeColNames(pair[1]), marker2 = decodeColNames(pair[2])),
                    rowNames = paste(pair, collapse = "_vs_"))
    return()
  }

  comparison <- .rocBayesComparisonState(jaspResults, dataset, options)
  B <- 4 * options[["samples"]]

  parts <- list()
  notes <- list()
  addNote <- function(text, rowName) notes[[length(notes) + 1]] <<- list(text = text, row = rowName)

  for (pair in pairs) {
    rowName <- paste(pair, collapse = "_vs_")
    labels <- decodeColNames(pair)
    pairLabel <- gettextf("%1$s - %2$s", labels[1], labels[2])
    part <- list(marker1 = labels[1], marker2 = labels[2], n = comparison$nComplete, mean = "", sd = "",
                 lower = list(.rocBayesDecimalCell(NA, 0)), upper = list(.rocBayesDecimalCell(NA, 0)),
                 pPositive = list(.rocBayesDecimalCell(NA, 0)), rowNames = rowName)
    if (isTRUE(options[["monteCarloError"]]))
      part$mcse <- ""

    res <- comparison$pairs[[rowName]]
    if (!is.null(res)) {
      ci <- .rocBayesBootstrapInterval(res$D, options[["ciLevel"]])
      if (!is.na(res$pExact)) {
        p <- res$pExact
        pMcse <- 0
        pCell <- jaspBase::createMixedRow(p, "number")
      } else {
        p <- mean(res$D > 0)
        # A share of 0 or 1 from the draws, while L has both signs: the rule of three, about 3 / B.
        pMcse <- if (p == 0 || p == 1) 3 / B else sqrt(p * (1 - p) / B)
        pCell <- .rocBayesDecimalCell(p, .rocBayesDigits(pMcse))
        if (p == 0 || p == 1)
          addNote(gettextf("%1$s: no draw fell on the other side of 0, so the probability is within about 3 / %2$s of %3$s (95%% bound).",
                           pairLabel, formatC(B, format = "d", big.mark = ","), if (p == 0) "0" else "1"), rowName)
      }
      part$mean      <- res$mean
      part$sd        <- res$sd
      part$lower     <- list(.rocBayesDecimalCell(ci$lower, ci$digits[["lower"]]))
      part$upper     <- list(.rocBayesDecimalCell(ci$upper, ci$digits[["upper"]]))
      part$pPositive <- list(pCell)
      if (isTRUE(options[["monteCarloError"]]))
        part$mcse <- max(ci$mcse, pMcse)
      if (res$same)
        addNote(gettextf("%1$s and %2$s order every case and control the same way, so the difference is 0 in every draw.",
                         labels[1], labels[2]), rowName)
      tail <- .rocBayesBootstrapTailText(pairLabel, ci$lowerFew, ci$upperFew)
      if (!is.null(tail))
        addNote(tail, rowName)
    } else if (!is.null(comparison$listwiseProblem)) {
      addNote(comparison$listwiseProblem, rowName)
    } else {
      for (marker in pair)
        if (!is.null(comparison$problems[[marker]]))
          addNote(comparison$problems[[marker]], rowName)
    }
    parts[[rowName]] <- part
  }

  .rocSetTableColumns(table, parts)

  # The notes sit on the Marker 1 cell: JASP draws no footnote marker on the mixed cells.
  for (note in notes)
    table$addFootnote(note$text, colNames = "marker1", rowNames = note$row)
  table$addFootnote(gettext("Difference = AUC of marker 1 - AUC of marker 2. These are the AUCs without a distributional model (ties count one half), from the Bayesian bootstrap, not the model's AUCs. No Bayes factor."))
  if (comparison$nRemoved > 0)
    table$addFootnote(sprintf(ngettext(comparison$nRemoved,
                                       "Only rows where the outcome and every marker are present are used: %d row was left out.",
                                       "Only rows where the outcome and every marker are present are used: %d rows were left out."),
                              comparison$nRemoved))
}
