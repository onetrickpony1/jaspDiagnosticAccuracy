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

# The AUC table of the Bayesian ROC Curve (dev/interface.md, "Output elements (Bayesian)" and "Notes (Bayesian)").

# Helpers ----
# The overtitle of the credible limits: "{level}% Credible Interval", as the classical table formats its level.
.rocBayesCiTitle <- function(level) {
  gettextf("%s%% Credible Interval", format(100 * level, digits = 6))
}

# The level in a note, formatted as the overtitle.
.rocBayesLevelText <- function(level) {
  format(100 * level, digits = 6)
}

# The column title of the Bayes factor, as jaspTTests' .ttestBayesianGetBFTitle (R/commonbayesianttest.R, lines
# 322-357 at 082d80f).
.rocBayesBfTitle <- function(bayesFactorType, alternative) {
  sub <- switch(alternative, twoSided = "\u2081", greater = "\u208a", less = "\u208b")
  switch(bayesFactorType,
         BF10    = paste0("BF", sub, "\u2080"),
         BF01    = paste0("BF\u2080", sub),
         LogBF10 = paste0("Log(BF", sub, "\u2080)"))
}

# The Bayes factor of the alternative in note texts (before any conversion to BF01 or log BF10).
.rocBayesBfName <- function(alternative) {
  .rocBayesBfTitle("BF10", alternative)
}

# A credible limit or median as a mixed cell with d decimals ("Monte Carlo error and digits"), or an empty cell.
.rocBayesDecimalCell <- function(value, digits) {
  if (length(value) == 0 || is.na(value))
    return(jaspBase::createMixedRow("", "string"))
  jaspBase::createMixedRow(value, "number", list(sprintf("dp:%d", as.integer(digits))))
}

# The flagged widths in a note: "prior width {r1}" for one width, else "prior widths {runs}", each run "{r1}" or
# "{r1} to {r2}", joined by commas and a final "and" ("Robustness check", How the plot shows it).
.rocBayesWidthRuns <- function(runs) {
  fmt <- function(r) trimws(formatC(r, format = "fg", digits = 3))
  if (nrow(runs) == 1 && runs$from[1] == runs$to[1])
    return(gettextf("prior width %s", fmt(runs$from[1])))
  parts <- vapply(seq_len(nrow(runs)), function(i) {
    if (runs$from[i] == runs$to[i])
      fmt(runs$from[i])
    else
      gettextf("%1$s to %2$s", fmt(runs$from[i]), fmt(runs$to[i]))
  }, character(1))
  if (length(parts) > 1)
    parts <- gettextf("%1$s and %2$s", paste(parts[-length(parts)], collapse = ", "), parts[length(parts)])
  gettextf("prior widths %s", parts)
}

# The summary of one marker ----
# The table row and the flags of one marker, as the model core's .rocBayesMarkerRow, with the Bayes factor terms
# kept in the model state (model$bf) so that a new hypothesis, type or level computes them not again. Adds the
# posterior summary (with the quantiles of delta for the plots).
.rocBayesMarkerSummary <- function(model, alternative, ciLevel, bayesFactorType) {
  bf <- model$bf
  flags <- .rocBayesBfFlags(bf, alternative)
  post <- .rocBayesPosteriorSummary(model, alternative, ciLevel)
  convergence <- .rocBayesConvergence(model, bf, post, alternative)
  value <- .rocBayesBfValue(bf$logBF[[alternative]], bayesFactorType)
  # The decimals of the median, the lower and the upper limit, in that order (.rocBayesDigits drops the names).
  digits <- stats::setNames(as.numeric(post$digits), c("median", "lower", "upper"))
  list(bf = value, logBF = bf$logBF[[alternative]], bfInfinite = is.infinite(value),
       error = bf$error[[alternative]], median = post$median, lower = post$lower, upper = post$upper,
       rhat = convergence$rhat, mcse = post$mcseMax, digits = digits, problem = NULL,
       imprecise = flags$imprecise, veryLarge = flags$veryLarge, rhatHigh = convergence$rhatHigh,
       lowerFew = post$lowerFew, upperFew = post$upperFew, sideShort = post$sideShort,
       separation = model$separation, separationNote = .rocBayesSeparationNote(model$separation, alternative),
       post = post)
}

# AUC table ----
.rocBayesAucTable <- function(jaspResults, options, ready) {
  if (!is.null(jaspResults[["aucTable"]]))
    return()

  table <- createJaspTable(title = gettext("Bayes Factor and Posterior AUC"))
  table$dependOn(c(.rocBayesModelDependencies(options), "alternative", "bayesFactorType", "ciLevel",
                   "monteCarloError", "bfRobustnessPlot", "priorAndPosteriorPlot", "priorAndPosteriorPlotCiLevel",
                   # Assumption checks: the band note and, with only the plot on, the samples note.
                   "binormalPlot", "binormalPlotBand", "binormalPlotBandLevel", "binormalSlopeTable"))
  table$position <- 1
  table$addCitation("van Doorn, J., Ly, A., Marsman, M., & Wagenmakers, E.-J. (2020). Bayesian rank-based hypothesis testing for the rank sum test, the signed rank test, and Spearman's \u03c1. Journal of Applied Statistics, 47(16), 2984-3006.")

  alternative <- options[["alternative"]]
  ciTitle <- .rocBayesCiTitle(options[["ciLevel"]])
  table$addColumnInfo(name = "marker",    title = gettext("Marker"),     type = "string")
  table$addColumnInfo(name = "nPositive", title = gettext("n Positive"), type = "integer")
  table$addColumnInfo(name = "nNegative", title = gettext("n Negative"), type = "integer")
  table$addColumnInfo(name = "bf",        title = .rocBayesBfTitle(options[["bayesFactorType"]], alternative),
                      type = "number")
  table$addColumnInfo(name = "error",     title = gettextf("error %%"),  type = "number")
  table$addColumnInfo(name = "sampleAuc", title = gettext("Sample AUC"), type = "number")
  table$addColumnInfo(name = "median",    title = gettext("Median AUC"), type = "mixed")
  table$addColumnInfo(name = "lower",     title = gettext("Lower"),      type = "mixed", overtitle = ciTitle)
  table$addColumnInfo(name = "upper",     title = gettext("Upper"),      type = "mixed", overtitle = ciTitle)
  table$addColumnInfo(name = "rhat",      title = gettext("Rhat"),       type = "number")
  if (isTRUE(options[["monteCarloError"]]))
    table$addColumnInfo(name = "mcse",    title = gettext("MCSE"),       type = "number", format = "sf:2")
  jaspResults[["aucTable"]] <- table

  if (!ready) {
    for (marker in .rocMarkers(options))
      table$addRows(list(marker = decodeColNames(marker)), rowNames = marker)
    return()
  }

  results <- .rocBayesGetFits(jaspResults)
  models  <- .rocBayesGetModels(jaspResults)
  plotLevel <- options[["priorAndPosteriorPlotCiLevel"]]
  checkPlotLevel <- isTRUE(options[["priorAndPosteriorPlot"]]) && .rocIsNumber(plotLevel) &&
    plotLevel != options[["ciLevel"]]

  parts <- list()
  notes <- list()
  addNote <- function(text, colName, marker) notes[[length(notes) + 1]] <<- list(text = text, col = colName, row = marker)

  for (marker in results$markers) {
    info  <- results$fits[[marker]]
    model <- models[[marker]]
    label <- decodeColNames(marker)
    part <- list(marker = label, nPositive = info$nPositive, nNegative = info$nNegative, bf = "", error = "",
                 sampleAuc = "", median = list(.rocBayesDecimalCell(NA, 0)), lower = list(.rocBayesDecimalCell(NA, 0)),
                 upper = list(.rocBayesDecimalCell(NA, 0)), rhat = "", rowNames = marker)
    if (isTRUE(options[["monteCarloError"]]))
      part$mcse <- ""

    if (is.null(info$problem) && is.null(model$problem)) {
      row <- .rocBayesMarkerSummary(model, alternative, options[["ciLevel"]], options[["bayesFactorType"]])
      part$bf        <- row$bf
      part$error     <- row$error
      part$sampleAuc <- info$auc
      part$median    <- list(.rocBayesDecimalCell(row$median, row$digits[["median"]]))
      part$lower     <- list(.rocBayesDecimalCell(row$lower,  row$digits[["lower"]]))
      part$upper     <- list(.rocBayesDecimalCell(row$upper,  row$digits[["upper"]]))
      part$rhat      <- if (is.na(row$rhat)) "" else row$rhat
      if (is.na(row$rhat))
        addNote(gettextf("%s: Rhat is not defined, because every series behind the row is constant.", label),
                "rhat", marker)
      if (isTRUE(options[["monteCarloError"]]))
        part$mcse <- row$mcse

      .rocBayesMarkerNotes(addNote, row, marker, label, alternative, options[["ciLevel"]], options[["direction"]])

      if (checkPlotLevel) {
        plotPost <- .rocBayesPosteriorSummary(model, alternative, plotLevel)
        for (side in c("lower", "upper"))
          if (plotPost[[paste0(side, "Few")]])
            addNote(.rocBayesTailText(label, side, plotLevel), "marker", marker)
      }

      if (isTRUE(options[["bfRobustnessPlot"]])) {
        robust <- .rocBayesRobustnessResult(jaspResults, options, marker, model)
        runs <- robust$flaggedRuns[[alternative]]
        if (!is.null(runs) && nrow(runs) > 0)
          addNote(gettextf("%1$s: the robustness check at %2$s rests on few effective posterior draws and may be imprecise. Increase the number of samples.",
                           label, .rocBayesWidthRuns(runs)), "bf", marker)
        if (isTRUE(robust$levelUncertain[[alternative]])) {
          kind <- switch(row$veryLarge, strong = gettext("very large"), unreliable = gettext("unreliable"),
                         gettext("imprecise"))
          addNote(gettextf("%1$s: the robustness check passes through the Bayes factor of the table, which is %2$s; the level of its curve carries that Bayes factor's error, its shape does not.",
                           label, kind), "bf", marker)
        }
      }

      # Assumption checks: the band of the binormal plot rests on few posterior draws. Only when it would at the
      # user's samples is the binormal model fetched, to count the draws of an extended run (decision T1).
      if (.rocBayesBinormalBandFew(options)) {
        bnModel <- .rocBayesBinormalModelState(jaspResults, options)[[marker]]
        bnSamples <- if (is.null(bnModel$problem) && !is.null(bnModel$samples)) bnModel$samples else options[["samples"]]
        if (.rocBayesBinormalBandFew(options, bnSamples))
          addNote(.rocBayesBinormalBandText(label, options[["binormalPlotBandLevel"]]), "marker", marker)
      }

      # Assumption checks, decision T1: with the binormal plot on and the slope table off, the samples note of an
      # extended binormal run goes here, where the plot's band note goes (the plot carries no notes).
      if (isTRUE(options[["binormalPlot"]]) && !isTRUE(options[["binormalSlopeTable"]])) {
        bnModel <- .rocBayesBinormalModelState(jaspResults, options)[[marker]]
        if (is.null(bnModel$problem) && isTRUE(bnModel$extended))
          addNote(.rocBayesBinormalSamplesText(label, bnModel$samples, bnModel$nChains, bnModel$heavyTies), "marker", marker)
      }
    }

    # The classical marker notes: a marker without a curve, infinite values and rows left out.
    if (!is.null(info$problem))
      addNote(info$problem, "marker", marker)
    if (isTRUE(info$nInfinite > 0))
      addNote(sprintf(ngettext(info$nInfinite,
                               "%1$s: %2$d infinite value was treated as missing.",
                               "%1$s: %2$d infinite values were treated as missing."),
                      label, info$nInfinite), "marker", marker)
    if (info$nRemoved > 0)
      addNote(sprintf(ngettext(info$nRemoved,
                               "%1$s: %2$d row with a missing value was left out.",
                               "%1$s: %2$d rows with a missing value were left out."),
                      label, info$nRemoved), "marker", marker)

    parts[[marker]] <- part
  }

  .rocSetTableColumns(table, parts)

  for (note in notes)
    table$addFootnote(note$text, colNames = note$col, rowNames = note$row)
  for (marker in results$textLevels)
    table$addFootnote(gettextf("%s has text labels. Its level order (1, 2, ...) is used as the marker value.",
                               decodeColNames(marker)), colNames = "marker", rowNames = marker)

  # The general notes in the order of "Notes (Bayesian)". JASP 0.99 shows them sorted by text (app check of the first app version),
  # so the order on screen can differ.
  table$addFootnote(.rocDirectionText(results, options))
  table$addFootnote(gettextf("Latent normal model, data augmentation with 4 chains of %s samples each.",
                             formatC(as.integer(options[["samples"]]), format = "d", big.mark = ",")))
  if (alternative == "greater")
    table$addFootnote(gettext("H\u2081: AUC > 0.5 (the marker points the stated way)."))
  else if (alternative == "less")
    table$addFootnote(gettext("H\u2081: AUC < 0.5 (the marker points the opposite way)."))
}

# The text of the tail-rule note for a limit at a level ("Notes (Bayesian)").
.rocBayesTailText <- function(label, side, level) {
  if (side == "lower")
    gettextf("%1$s: the lower limit of the %2$s%% credible interval rests on few effective draws and may be imprecise. Increase the number of samples.",
             label, .rocBayesLevelText(level))
  else
    gettextf("%1$s: the upper limit of the %2$s%% credible interval rests on few effective draws and may be imprecise. Increase the number of samples.",
             label, .rocBayesLevelText(level))
}

# The notes of one marker's row that come from the model ("Notes (Bayesian)", flagging a problem), in the order of
# the spec: convergence, the Bayes factor (imprecise or very large), separation, the side rule, the tail rule.
.rocBayesMarkerNotes <- function(addNote, row, marker, label, alternative, ciLevel, direction = "higher") {
  if (isTRUE(row$rhatHigh))
    addNote(gettextf("%s: the chains may not have converged (Rhat above 1.01, or fewer than 400 effective draws to judge it). Increase the number of samples.",
                     label), "rhat", marker)

  if (row$veryLarge == "strong") {
    addNote(gettextf("%1$s: very large Bayes factor (%2$s above 10\u2076). At this size its estimate is unreliable; read it only as very strong evidence for H\u2081.",
                     label, .rocBayesBfName(alternative)), "bf", marker)
  } else if (row$veryLarge == "unreliable") {
    addNote(gettextf("%s: the Bayes factor estimate rests on a very small posterior density at \u03b4 = 0 and is unreliable.",
                     label), "bf", marker)
  } else if (isTRUE(row$imprecise)) {
    addNote(gettextf("%1$s: the Bayes factor estimate is imprecise (error %2$s%%).",
                     label, format(signif(row$error, 3), scientific = FALSE)), "error", marker)
  }

  # Separation is found on the oriented values (the marker negated under "lower"), so the note states it on the raw
  # values the user sees: under "lower", "upper" separation means no case value lies above a control value.
  if (!is.null(row$separationNote) && row$separationNote %in% c("upper", "lower")) {
    casesHigh <- identical(row$separationNote, "upper") != identical(direction, "lower")
    if (identical(row$separationNote, "upper")) {
      if (casesHigh)
        text <- gettextf("%1$s: no case value lies below a control value, so the data give no upper bound for \u03b4. %2$s",
                         label, .rocBayesSeparationCaveat("upper"))
      else
        text <- gettextf("%1$s: no case value lies above a control value, so the data give no upper bound for \u03b4. %2$s",
                         label, .rocBayesSeparationCaveat("upper"))
    } else {
      if (casesHigh)
        text <- gettextf("%1$s: no case value lies below a control value, so the data give no lower bound for \u03b4. %2$s",
                         label, .rocBayesSeparationCaveat("lower"))
      else
        text <- gettextf("%1$s: no case value lies above a control value, so the data give no lower bound for \u03b4. %2$s",
                         label, .rocBayesSeparationCaveat("lower"))
    }
    addNote(text, "marker", marker)
  }

  if (isTRUE(row$sideShort))
    addNote(gettextf("%s: the median and the credible limits rest on few effective draws on the side of the hypothesis and may be imprecise. Increase the number of samples.",
                     label), "marker", marker)

  if (isTRUE(row$lowerFew))
    addNote(.rocBayesTailText(label, "lower", ciLevel), "marker", marker)
  if (isTRUE(row$upperFew))
    addNote(.rocBayesTailText(label, "upper", ciLevel), "marker", marker)
}
