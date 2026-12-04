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

# The Bayesian ROC Curve (dev/interface.md, "Bayesian ROC Curve"). The model itself is in
# rocCurveBayesian-sampler.R; this file has the entry function, the option checks, the data and the states.

# Main entry point ----
rocCurveBayesian <- function(jaspResults, dataset, options) {
  ready <- options[["outcome"]] != "" && length(options[["tests"]]) > 0

  if (ready) {
    .rocBayesCheckOptions(options)
    .rocBayesCheckCutoffOptions(options)  # the cut-off table (rocCurveBayesian-cutoff.R)
    .rocBayesComputeFits(jaspResults, dataset, options)
    .rocBayesModelState(jaspResults, options)
  }

  .rocBayesAucTable(jaspResults, options, ready)
  # The Bayesian bootstrap table and the paired comparison (rocCurveBayesian-bootstrap.R).
  .rocBayesBootstrapTable(jaspResults, options, ready)
  .rocBayesComparisonTable(jaspResults, dataset, options, ready)
  .rocBayesInferentialPlots(jaspResults, options, ready)
  .rocBayesRocPlot(jaspResults, options, ready)
  .rocBayesCutoffTable(jaspResults, options, ready)  # the cut-off table (rocCurveBayesian-cutoff.R)
  # Assumption checks: the binormal model, its slope table and plots (rocCurveBayesian-binormalModel.R).
  .rocBayesAssumptionChecks(jaspResults, options, ready)

  return()
}

# Dependencies ----
# The data: as the classical analysis (.rocDataDependencies).
.rocBayesDataDependencies <- c("outcome", "positiveLevel", "tests", "direction")

# The model's draws ("Seeds and states"): the data, the prior width, the samples and the seed. The seed value only
# when it is set, so changing it while the box is off draws nothing again. Not alternative, bayesFactorType,
# ciLevel or monteCarloError.
.rocBayesModelDependencies <- function(options) {
  deps <- c(.rocBayesDataDependencies, "priorWidth", "samples", "setSeed")
  if (isTRUE(options[["setSeed"]]))
    deps <- c(deps, "seed")
  deps
}

# Option checks ----
# As the classical analysis (.rocCheckOptions): the form keeps every value within its range, but options can also
# come from a saved file or from R. Only the values the chosen output uses are checked ("Options (Bayesian)").
.rocBayesCheckOptions <- function(options) {
  if (!.rocInOpenUnit(options[["ciLevel"]]))
    .quitAnalysis(gettextf("The credible interval must lie between 0%% and 100%%, not at either end."))

  samples <- options[["samples"]]
  if (!.rocIsNumber(samples) || samples != round(samples) || samples < 250 || samples > 25000)
    .quitAnalysis(gettext("The number of samples per chain must be a whole number from 250 to 25,000."))

  width <- options[["priorWidth"]]
  if (!.rocIsNumber(width) || width <= 0 || width > 2)
    .quitAnalysis(gettext("The Cauchy prior scale must be above 0 and at most 2."))

  if (isTRUE(options[["priorAndPosteriorPlot"]]) && !.rocInOpenUnit(options[["priorAndPosteriorPlotCiLevel"]]))
    .quitAnalysis(gettextf("The credible interval of the prior and posterior plot must lie between 0%% and 100%%, not at either end."))

  # Assumption checks: the level of the band (rocCurveBayesian-binormalModel.R).
  .rocBayesBinormalCheckOptions(options)
}

# Data preparation ----
# The per-marker data, as the classical .rocComputeFits (complete cases per marker, infinite values as missing,
# text labels by their level order), in a state of its own (rocBayesFitsState). The classical fit
# (.rocFitMarker) gives the counts, the half-count AUC (the "Sample AUC" column), the observed ROC curve and the
# classical "no ROC curve" texts.
.rocBayesComputeFits <- function(jaspResults, dataset, options) {
  if (!is.null(jaspResults[["rocBayesFitsState"]]))
    return()

  outcome   <- .rocPrepareOutcome(dataset, options)
  direction <- .rocProcDirection(options)
  markers   <- .rocMarkers(options)

  fits <- list()
  textLevels <- character(0)
  for (marker in markers) {
    conv <- .rocMarkerNumeric(dataset[[marker]])
    infinite <- is.infinite(conv$values)
    conv$values[infinite] <- NA_real_
    if (conv$textLevels)
      textLevels <- c(textLevels, marker)
    fits[[marker]] <- .rocFitMarker(conv$values, outcome$y, outcome$positive, outcome$negative, direction,
                                    decodeColNames(marker))
    # Each left-out row is reported once, as in the classical analysis.
    infiniteOnly <- sum(infinite & !is.na(outcome$y))
    fits[[marker]]$nInfinite <- infiniteOnly
    fits[[marker]]$nRemoved  <- fits[[marker]]$nRemoved - infiniteOnly
  }

  state <- createJaspState(list(outcome = outcome, markers = markers, fits = fits, textLevels = textLevels))
  state$dependOn(.rocBayesDataDependencies)
  jaspResults[["rocBayesFitsState"]] <- state
}

.rocBayesGetFits <- function(jaspResults) {
  jaspResults[["rocBayesFitsState"]]$object
}

# The model state ----
# Per marker: the sampler's draws (delta_s, d_s, M_s, V_s, the chain index) from .rocBayesFitModels, which sets the
# seed before each marker's sampler. The Bayes factor terms (.rocBayesBayesFactors) depend only on these draws, so
# they are kept with them and a new hypothesis, Bayes factor type or credible level reads them without any new
# computation. A marker without a curve in the classical sense (no case or no control, a constant marker, or a
# curve pROC could not compute) gets list(problem) and no draws.
.rocBayesModelState <- function(jaspResults, options) {
  if (!is.null(jaspResults[["rocBayesModelState"]]))
    return(jaspResults[["rocBayesModelState"]]$object)

  results <- .rocBayesGetFits(jaspResults)
  usable  <- Filter(function(marker) is.null(results$fits[[marker]]$problem), results$markers)

  models <- list()
  if (length(usable) > 0) {
    startProgressbar(length(usable), gettext("Sampling the posterior"))
    for (marker in usable) {
      model <- .rocBayesFitModels(results$fits[marker], marker, options)[[marker]]
      if (is.null(model$problem))
        model$bf <- .rocBayesBayesFactors(model)
      models[[marker]] <- model
      progressbarTick()
    }
  }
  for (marker in setdiff(results$markers, usable))
    models[[marker]] <- list(problem = "noCurve")

  state <- createJaspState(models)
  state$dependOn(.rocBayesModelDependencies(options))
  jaspResults[["rocBayesModelState"]] <- state
  models
}

.rocBayesGetModels <- function(jaspResults) {
  jaspResults[["rocBayesModelState"]]$object
}

# The robustness check of one marker under the hypothesis shown (.rocBayesRobustness), kept in a state per marker
# because the curve and its flags take seconds. It depends on the model's draws and the hypothesis (the one-sided
# flags are computed for the hypothesis shown only); not on the Bayes factor type, the levels or "Additional info".
# Both the robustness plot and the notes of the AUC table read it.
.rocBayesRobustnessResult <- function(jaspResults, options, marker, model) {
  stateName <- paste0("rocBayesRobustnessState_", marker)
  if (!is.null(jaspResults[[stateName]]))
    return(jaspResults[[stateName]]$object)

  alternative <- options[["alternative"]]
  oneSided <- if (alternative == "twoSided") character(0) else alternative
  robust <- .rocBayesRobustness(model, model$bf, oneSided = oneSided)

  state <- createJaspState(robust)
  state$dependOn(c(.rocBayesModelDependencies(options), "alternative"))
  jaspResults[[stateName]] <- state
  robust
}

# The hypothesis names of jaspGraphs and jaspTTests' table titles.
.rocBayesGraphHypothesis <- function(alternative) {
  switch(alternative, twoSided = "equal", greater = "greater", less = "smaller")
}
