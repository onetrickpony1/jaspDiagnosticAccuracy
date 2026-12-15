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

# The plots of the Bayesian ROC Curve (dev/interface.md, "Prior and posterior plot", "Robustness check" and
# "ROC plot").

# Inferential plots ----
# As jaspTTests (R/commonbayesianttest.R, .ttestBayesianInferentialPlots): a container "Inferential Plots" with
# one container per marker, titled with the marker's name, holding its "Prior and Posterior" and "Bayes Factor
# Robustness Check" plots in that order, each 530 x 400. A marker without a curve is left out (the AUC table says
# why).
.rocBayesInferentialPlots <- function(jaspResults, options, ready) {
  wanted <- c(priorAndPosteriorPlot = isTRUE(options[["priorAndPosteriorPlot"]]),
              bfRobustnessPlot = isTRUE(options[["bfRobustnessPlot"]]))

  markers <- .rocMarkers(options)
  if (ready) {
    results <- .rocBayesGetFits(jaspResults)
    models  <- .rocBayesGetModels(jaspResults)
    markers <- Filter(function(marker) is.null(results$fits[[marker]]$problem) && is.null(models[[marker]]$problem),
                      results$markers)
  }

  # No container without a plot in it: none with both plots off, or when no marker has a curve (the AUC table says
  # why). The container depends only on the draws, so one kept from an earlier run (a plot turned on, then both
  # off) is removed here, as JASP modules do (for example jaspDescriptives, R/timeSeriesInput.R).
  if (!any(wanted) || length(markers) == 0) {
    jaspResults[["inferentialPlots"]] <- NULL
    return()
  }

  # The container depends only on the draws, so turning one plot type on or off leaves the other's plots as they
  # are; each plot depends on its own options.
  outer <- jaspResults[["inferentialPlots"]]
  if (is.null(outer)) {
    outer <- createJaspContainer(title = gettext("Inferential Plots"))
    outer$dependOn(.rocBayesModelDependencies(options))
    outer$position <- 5
    jaspResults[["inferentialPlots"]] <- outer
  }

  titles <- c(priorAndPosteriorPlot = gettext("Prior and Posterior"),
              bfRobustnessPlot = gettext("Bayes Factor Robustness Check"))
  dependencies <- list(
    priorAndPosteriorPlot = c("alternative", "bayesFactorType", "priorAndPosteriorPlot",
                              "priorAndPosteriorPlotAdditionalInfo", "priorAndPosteriorPlotCiLevel"),
    bfRobustnessPlot      = c("alternative", "bayesFactorType", "bfRobustnessPlot", "bfRobustnessPlotAdditionalInfo"))

  # All empty plots first, then each is filled, so the output does not jump while the plots are computed. A plot made
  # in this run is always filled (.rocPlotToFill); one kept from the previous run is filled only if it is empty.
  created <- character(0)
  for (k in seq_along(markers)) {
    marker <- markers[k]
    container <- outer[[marker]]
    if (is.null(container)) {
      container <- createJaspContainer(title = decodeColNames(marker))
      container$position <- k
      outer[[marker]] <- container
    }
    for (i in seq_along(wanted)) {
      name <- names(wanted)[i]
      if (wanted[[name]] && is.null(container[[name]])) {
        plot <- createJaspPlot(title = titles[[name]], width = 530, height = 400)
        plot$dependOn(dependencies[[name]])
        plot$position <- i
        container[[name]] <- plot
        created <- c(created, paste(marker, name))
      }
    }
  }

  if (!ready)
    return()

  for (marker in markers) {
    container <- outer[[marker]]
    model <- models[[marker]]
    plot <- container[["priorAndPosteriorPlot"]]
    if (wanted[["priorAndPosteriorPlot"]] && .rocPlotToFill(plot, paste(marker, "priorAndPosteriorPlot"), created))
      .rocBayesFillPriorPosterior(plot, model, options)
    plot <- container[["bfRobustnessPlot"]]
    if (wanted[["bfRobustnessPlot"]] && .rocPlotToFill(plot, paste(marker, "bfRobustnessPlot"), created))
      .rocBayesFillRobustness(plot, .rocBayesRobustnessResult(jaspResults, options, marker, model), options)
  }
}

# The plot error for a Bayes factor that cannot be shown, as jaspTTests' .ttestBayesianCheckBFPlot
# (R/commonbayesianttest.R, lines 2386-2397 at 082d80f), from the log Bayes factor of the hypothesis so that
# neither direction overflows before the check.
.rocBayesBfPlotError <- function(logBF) {
  if (is.na(logBF))
    return(gettext("Bayes factor could not be calculated"))
  if (is.infinite(exp(logBF)))
    return(gettext("Bayes factor is infinite"))
  if (is.infinite(exp(-logBF)))
    return(gettext("The Bayes factor is too small"))
  NULL
}

# The y-only Rao-Blackwellised posterior density of delta at x ("Prior and posterior plot"): (1 / S) sum_s
# c(delta; r0) phi(d_s; delta, sigma_d^2) / psi_r0(d_s), on the log scale and in blocks of x, unrestricted. Its value
# at 0 is the table's density at 0 (bf$logDensity0).
.rocBayesLogPosteriorDensity <- function(x, model, block = 50L) {
  d <- model$d
  S <- length(d)
  sigmaD <- sqrt(1 / model$m + 1 / model$n)
  logPsi0 <- model$bf$logPsi0
  out <- numeric(length(x))
  for (start in seq(1L, length(x), by = block)) {
    idx <- start:min(length(x), start + block - 1L)
    X <- outer(x[idx], d, function(delta, dd) stats::dnorm(dd, delta, sigmaD, log = TRUE)) -
      matrix(logPsi0, nrow = length(idx), ncol = S, byrow = TRUE)
    out[idx] <- .rocBayesRowLogSumExp(X) - log(S)
  }
  out + stats::dcauchy(x, 0, model$priorWidth, log = TRUE)
}

# The data of the prior and posterior plot of one marker under the hypothesis: the lines on a grid of delta that
# contains 0, the two dots at delta = 0, and the median and limits of delta at the plot's level. Under H+ or H- both
# densities are restricted to the side and renormalised: the prior doubled, the posterior divided by the y-only
# side mass P_y+ or P_y- of the table's Bayes factor, so the drawn posterior integrates to 1 and its height at 0 over
# the prior's is the table's BF+0 or BF-0.
.rocBayesPriorPosteriorData <- function(model, alternative, level) {
  bf <- model$bf
  r0 <- model$priorWidth
  post <- .rocBayesPosteriorSummary(model, alternative, level)
  q <- post$deltaQuantiles

  # The x range as jaspTTests' Mann-Whitney plot: at least -2 to 2, and the 1% and 99% quantiles of the posterior
  # under the hypothesis; here also the limits shown, so the interval bar lies inside the axis.
  outerQ <- .rocBayesQuantile(c(0.01, 0.99), model$M, model$V, alternative)
  xlim <- c(min(-2, outerQ[1], q[["lower"]]), max(2, outerQ[2], q[["upper"]]))
  xticks <- pretty(xlim)
  x <- sort(unique(c(seq(min(xticks), max(xticks), length.out = 1000L), 0)))

  logPost <- .rocBayesLogPosteriorDensity(x, model)
  prior <- stats::dcauchy(x, 0, r0)
  priorAt0 <- stats::dcauchy(0, 0, r0)
  logPostAt0 <- bf$logDensity0
  if (alternative != "twoSided") {
    onSide <- if (alternative == "greater") x >= 0 else x <= 0
    logP <- if (alternative == "greater") bf$logPPlus else bf$logPMinus
    logPost <- ifelse(onSide, logPost - logP, -Inf)
    prior <- ifelse(onSide, 2 * prior, 0)
    priorAt0 <- 2 * priorAt0
    logPostAt0 <- logPostAt0 - logP
  }

  dfLines <- data.frame(x = c(x, x), y = c(exp(logPost), prior),
                        g = factor(rep(c(gettext("Posterior"), gettext("Prior")), each = length(x)),
                                   levels = c(gettext("Posterior"), gettext("Prior"))))
  dfPoints <- data.frame(x = 0, y = c(exp(logPostAt0), priorAt0), g = c(gettext("Posterior"), gettext("Prior")))
  list(dfLines = dfLines, dfPoints = dfPoints, median = q[["median"]], CRI = c(q[["lower"]], q[["upper"]]),
       xticks = xticks, post = post)
}

# The AUC breaks of the top axis that fall inside the delta range shown ("Prior and posterior plot"): the AUC values
# and their positions on the delta axis, delta = sqrt(2) Phi^-1(AUC).
.rocBayesAucAxisBreaks <- function(xRange) {
  auc <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  delta <- sqrt(2) * stats::qnorm(auc)
  keep <- delta >= xRange[1] & delta <= xRange[2]
  list(auc = auc[keep], delta = delta[keep])
}

# The delta axis with the AUC as a secondary axis at the top: the x scale of the main panel is replaced, with the
# axis name passed again, and the theme gets a frame line for the top axis and the label gap on its lower side
# (themeJasp draws the frame only at the bottom and left, and its axis.text.x margin is on top). The secondary axis
# is the identity on delta, with ticks at delta = sqrt(2) Phi^-1(AUC) labelled with the AUC. A transform
# pnorm(delta / sqrt(2)) would show the same scale, but ggplot2 requires a secondary-axis transform to be strictly
# monotonic in double precision, and pnorm rounds to exactly 1 above delta of about 12 (and to 0 below about -55),
# which the range reaches under perfect separation, where the upper tail follows the Cauchy prior.
.rocBayesAddAucAxis <- function(g, xRange) {
  xName <- "\u03b4"
  breaks <- .rocBayesAucAxisBreaks(xRange)
  g + jaspGraphs::scale_x_continuous(
        name = xName,
        sec.axis = ggplot2::sec_axis(.rocBayesIdentity(), name = gettext("AUC"), breaks = breaks$delta,
                                     labels = formatC(breaks$auc, format = "f", digits = 2))) +
    jaspGraphs::geom_rangeframe(sides = "t") +
    ggplot2::theme(axis.text.x.top = ggplot2::element_text(margin = ggplot2::margin(b = 7)),
                   axis.title.x.top = ggplot2::element_text(margin = ggplot2::margin(t = 6, b = 10)))
}

# The identity transform of the top axis, with the base environment as its enclosure, so that the plot does not
# carry the frame it was made in.
.rocBayesIdentity <- function() {
  transform <- function(x) x
  environment(transform) <- baseenv()
  transform
}

.rocBayesFillPriorPosterior <- function(plot, model, options) {
  alternative <- options[["alternative"]]
  logBF <- model$bf$logBF[[alternative]]
  error <- .rocBayesBfPlotError(logBF)
  if (!is.null(error)) {
    plot$setError(error)
    return()
  }

  level <- options[["priorAndPosteriorPlotCiLevel"]]
  data <- .rocBayesPriorPosteriorData(model, alternative, level)
  addInfo <- isTRUE(options[["priorAndPosteriorPlotAdditionalInfo"]])
  bfH1H0 <- options[["bayesFactorType"]] != "BF01"

  .rocSetPlotObject(plot, ".rocBayesPriorPosteriorPlotObject", list(
    dfLines    = data$dfLines,
    dfPoints   = data$dfPoints,
    BF         = if (addInfo) (if (bfH1H0) exp(logBF) else exp(-logBF)),
    CRI        = if (addInfo) data$CRI,
    median     = if (addInfo) data$median,
    CRItxt     = gettextf("%s%% CI: ", .rocBayesLevelText(level)),
    bfType     = if (bfH1H0) "BF10" else "BF01",
    hypothesis = .rocBayesGraphHypothesis(alternative),
    xRange     = range(data$xticks)
  ))
}

# The prior and posterior plot from its data only (.rocSetPlotObject): jaspGraphs::PlotPriorAndPosterior, called with
# evaluated arguments (an argument it never forces would otherwise keep a frame alive inside the plot), and the AUC
# axis on its main graph.
.rocBayesPriorPosteriorPlotObject <- function(dfLines, dfPoints, BF, CRI, median, CRItxt, bfType, hypothesis, xRange) {
  p <- do.call(jaspGraphs::PlotPriorAndPosterior, list(dfLines = dfLines, dfPoints = dfPoints, BF = BF, CRI = CRI,
                                                       median = median, CRItxt = CRItxt, bfType = bfType,
                                                       hypothesis = hypothesis, xName = "\u03b4"))
  if (inherits(p, "jaspGraphsPlot"))
    p[["mainGraph"]] <- .rocBayesAddAucAxis(p[["mainGraph"]], xRange)
  else
    p <- .rocBayesAddAucAxis(p, xRange)
  p
}

# Robustness plot ----
# As jaspTTests' .plotBF.robustnessCheck.ttest2 (R/commonbayesianttest.R, lines 1355-1487 at 082d80f): the log
# Bayes factor over the grid of widths, as one line, and with "Additional info" the maximum, the user's, the wide
# and the ultrawide prior marked. Under BF01 the curve is turned over, and the maximum is the largest BF01. The
# flagged widths are not marked in the image; the AUC table lists them.
.rocBayesFillRobustness <- function(plot, robust, options) {
  alternative <- options[["alternative"]]
  bfH1H0 <- options[["bayesFactorType"]] != "BF01"
  column <- switch(alternative, twoSided = "logBF10", greater = "logBFPlus", less = "logBFMinus")
  curve <- robust$curve
  onGrid <- curve$mark == "grid"
  sign <- if (bfH1H0) 1 else -1
  y <- sign * curve[[column]]

  # No non-finite value may reach PlotRobustnessSequential, and the Bayes factor must be representable at every
  # width in both directions (exp(log BF) and exp(-log BF) finite), else jaspTTests' plot error. The core's
  # allFinite covers exp(log BF) on the grid; the marks are checked as well.
  logBF <- curve[[column]]
  if (!isTRUE(robust$allFinite[[alternative]]) || !all(is.finite(logBF)) || !all(is.finite(exp(logBF))) ||
      !all(is.finite(exp(-logBF)))) {
    plot$setError(gettext("Some Bayes factors were infinite"))
    return()
  }

  dfLines <- data.frame(x = curve$r[onGrid], y = y[onGrid])
  iMax <- which(onGrid)[which.max(y[onGrid])]
  value <- function(mark) y[curve$mark == mark][1]

  sub <- switch(alternative,
                twoSided = if (bfH1H0) "[1][0]" else "[0][1]",
                greater  = if (bfH1H0) "['+'][0]" else "[0]['+']",
                less     = if (bfH1H0) "['-'][0]" else "[0]['-']")

  points <- NULL
  addInfo <- isTRUE(options[["bfRobustnessPlotAdditionalInfo"]])
  if (addInfo) {
    label1 <- c(gettextf("max BF%s", sub), gettext("user prior"), gettext("wide prior"), gettext("ultrawide prior"))
    label1[1] <- gsub(pattern = "\\s+", "~", label1[1])
    label1[-1] <- paste0("\"", label1[-1], "\"")
    label1 <- paste0("paste(", label1, ", ':')")
    bfName <- gsub(pattern = "\\s+", "~", gettextf("BF%s", sub))
    shown <- function(logValue) format(exp(logValue), digits = 4)
    label2 <- c(gettextf("%1$s at r==%2$s", shown(y[iMax]), format(curve$r[iMax], digits = 4)),
                paste0(bfName, "==", shown(value("user"))),
                paste0(bfName, "==", shown(value("wide"))),
                paste0(bfName, "==", shown(value("ultrawide"))))
    label2[1] <- gsub(pattern = "\\s+", "~", label2[1])
    points <- list(x = c(curve$r[iMax], options[["priorWidth"]], 1, sqrt(2)),
                   y = c(y[iMax], value("user"), value("wide"), value("ultrawide")),
                   label1 = label1, label2 = label2)
  }

  .rocSetPlotObject(plot, ".rocBayesRobustnessPlotObject", list(
    dfLines     = dfLines,
    points      = points,
    pointLegend = addInfo,
    xName       = gettext("Cauchy prior width"),
    hypothesis  = .rocBayesGraphHypothesis(alternative),
    bfType      = if (bfH1H0) "BF10" else "BF01"
  ))
}

# The robustness plot from its data only (.rocSetPlotObject). The labels of the marked widths come as text and are
# parsed here, so a recipe holds only text.
.rocBayesRobustnessPlotObject <- function(dfLines, points, pointLegend, xName, hypothesis, bfType) {
  dfPoints <- NULL
  if (!is.null(points))
    dfPoints <- data.frame(x = points$x, y = points$y, g = points$label1,
                           label1 = jaspGraphs::parseThis(points$label1),
                           label2 = jaspGraphs::parseThis(points$label2),
                           stringsAsFactors = FALSE)
  do.call(jaspGraphs::PlotRobustnessSequential, list(dfLines = dfLines, dfPoints = dfPoints, pointLegend = pointLegend,
                                                     xName = xName, hypothesis = hypothesis, bfType = bfType))
}

# ROC plot ----
# For each marker the observed ROC curve, as the classical plot (pROC's points joined by straight lines), the
# model's curve TPR = Phi(delta + Phi^-1(FPR)) at the posterior median of delta, dashed, and a band between the
# curves at the two credible limits of delta at ciLevel under the hypothesis ("ROC plot"). One plot for all markers,
# with a legend when more than one marker was asked for. A marker without a curve is left out.
.rocBayesRocPlot <- function(jaspResults, options, ready) {
  if (!isTRUE(options[["rocPlot"]]))
    return()
  if (!is.null(jaspResults[["rocPlot"]]))
    return()

  plot <- createJaspPlot(title = gettext("ROC Curve"), width = 520, height = 420)
  plot$dependOn(c(.rocBayesModelDependencies(options), "alternative", "ciLevel", "rocPlot"))
  plot$position <- 6
  jaspResults[["rocPlot"]] <- plot

  if (!ready)
    return()

  results <- .rocBayesGetFits(jaspResults)
  models  <- .rocBayesGetModels(jaspResults)
  fpr <- seq(0, 1, length.out = 201)
  curves <- list()
  bands  <- list()
  for (marker in results$markers) {
    info  <- results$fits[[marker]]
    model <- models[[marker]]
    if (!is.null(info$problem) || !is.null(model$problem))
      next
    label  <- decodeColNames(marker)
    counts <- .rocAllCounts(info)
    se <- counts$tp / info$nPositive
    sp <- counts$tn / info$nNegative
    ord <- order(1 - sp, se)
    curves[[paste0(marker, "_observed")]] <- data.frame(marker = label, kind = "observed", x = (1 - sp)[ord],
                                                       y = se[ord])

    q <- .rocBayesPosteriorSummary(model, options[["alternative"]], options[["ciLevel"]])$deltaQuantiles
    curves[[paste0(marker, "_model")]] <- data.frame(marker = label, kind = "model", x = fpr,
                                                    y = .rocBayesModelRoc(fpr, q[["median"]]))
    bands[[marker]] <- data.frame(marker = label, x = fpr, ymin = .rocBayesModelRoc(fpr, q[["lower"]]),
                                  ymax = .rocBayesModelRoc(fpr, q[["upper"]]))
  }

  if (length(curves) == 0) {
    plot$setError(gettext("No marker has an ROC curve. See the footnotes of the AUC table."))
    return()
  }

  curveData <- do.call(rbind, curves)
  bandData  <- do.call(rbind, bands)
  labels <- unique(curveData$marker)
  curveData$marker <- factor(curveData$marker, levels = labels)
  curveData$group  <- interaction(curveData$marker, curveData$kind)
  bandData$marker  <- factor(bandData$marker, levels = labels)
  showLegend <- length(results$markers) > 1

  margin <- NULL
  if (showLegend) {
    room <- .rocLegendRoom(c(labels, gettext("Marker")))
    plot$width <- room$width
    margin <- room$margin
  }
  .rocSetPlotObject(plot, ".rocBayesRocPlotObject",
                    list(curveData = curveData, bandData = bandData, showLegend = showLegend, margin = margin))
}

# The ggplot of the ROC plot, from its data only (.rocSetPlotObject).
.rocBayesRocPlotObject <- function(curveData, bandData, showLegend, margin) {
  breaks <- seq(0, 1, by = 0.2)
  p <- ggplot2::ggplot() +
    ggplot2::annotate("segment", x = 0, y = 0, xend = 1, yend = 1, linetype = "dotted", colour = "grey60") +
    ggplot2::geom_ribbon(data = bandData, ggplot2::aes(x = .data[["x"]], ymin = .data[["ymin"]], ymax = .data[["ymax"]],
                                                       fill = .data[["marker"]]), alpha = 0.2) +
    ggplot2::geom_path(data = curveData[curveData$kind == "model", ],
                       ggplot2::aes(x = .data[["x"]], y = .data[["y"]], colour = .data[["marker"]],
                                    group = .data[["group"]]), linewidth = 0.8, linetype = "dashed") +
    ggplot2::geom_path(data = curveData[curveData$kind == "observed", ],
                       ggplot2::aes(x = .data[["x"]], y = .data[["y"]], colour = .data[["marker"]],
                                    group = .data[["group"]]), linewidth = 1) +
    jaspGraphs::scale_JASPcolor_discrete(name = gettext("Marker")) +
    jaspGraphs::scale_JASPfill_discrete(name = gettext("Marker")) +
    jaspGraphs::scale_x_continuous(name = gettext("1 - Specificity"), breaks = breaks, limits = c(0, 1)) +
    jaspGraphs::scale_y_continuous(name = gettext("Sensitivity"), breaks = breaks, limits = c(0, 1)) +
    jaspGraphs::geom_rangeframe() +
    jaspGraphs::themeJaspRaw(legend.position = if (showLegend) "right" else "none")
  if (!is.null(margin))
    p <- p + ggplot2::theme(plot.margin = ggplot2::margin(r = margin))
  p
}

# The equal-variance binormal ROC curve at delta: TPR = Phi(delta + Phi^-1(FPR)), with TPR 0 at FPR 0 and 1 at FPR 1.
.rocBayesModelRoc <- function(fpr, delta) {
  stats::pnorm(delta + stats::qnorm(fpr))
}
