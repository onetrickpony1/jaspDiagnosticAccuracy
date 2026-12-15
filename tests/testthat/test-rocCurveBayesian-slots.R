context("Bayesian ROC Curve: plots and states kept between runs")

# JASP names the slot that holds a plot's or a state's object from a counter that starts again in every R process
# (jaspBase 5038e41, src/jaspPlot.cpp and src/jaspState.cpp, initEnvName), and keeps the slot names of the objects it
# restores from the previous run. When JASP replaces an R process that did not stop in time, a plot or a state made in
# the new process can get the slot of a restored one. These tests put another object in such a slot by hand: a plot
# made in this run must still be filled (R/rocCurve-plots.R, .rocPlotToFill), and a restored state that holds the
# object of another state must be computed again (R/rocCurve.R, "States"). Expected values are closed forms (the
# Cauchy prior) or a run of the same options without any kept state.

slotAnalysis <- "rocCurveBayesian"

slotOptions <- function(tests, ...) {
  options <- jaspTools::analysisOptions(slotAnalysis)
  options$outcome       <- "outcome"
  options$positiveLevel <- "Poor"
  options$tests         <- as.list(tests)
  options$setSeed       <- TRUE
  options$seed          <- 1
  options$samples       <- 250
  changes <- list(...)
  options[names(changes)] <- changes
  options
}

# Runs the analysis as JASP reruns it: the results and the states of each run are saved, and the next run starts from
# them (as the rerun tests of test-rocCurveBayesian.R). Returns a function of the data and the options.
slotRunner <- function(env = parent.frame()) {
  stateDir <- tempfile("rocslots")
  dir.create(stateDir)
  jaspBase:::setSaveLocation(stateDir, "jaspResults.json")
  jaspBase:::setWriteSealLocation(stateDir, "seal.txt")
  hadStateFile <- exists(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  oldStateFile <- if (hadStateFile) get(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  assign(".requestStateFileNameNative", function() list(root = stateDir, relativePath = "state.RData"), globalenv())
  withr::defer({
    jaspBase:::setSaveLocation("", "")
    jaspBase:::setWriteSealLocation("", "")
    if (hadStateFile)
      assign(".requestStateFileNameNative", oldStateFile, envir = globalenv())
    else
      rm(".requestStateFileNameNative", envir = globalenv())
    unlink(stateDir, recursive = TRUE)
  }, envir = env)
  function(df, options) {
    results <- jaspTools::runAnalysis(slotAnalysis, df, options, quiet = TRUE)
    state <- results[["state"]]
    save(state, file = file.path(stateDir, "state.RData"))
    results
  }
}

# Puts the object of the state whose object satisfies from() into the slot of the state whose object satisfies to(),
# in the environment where jaspResults keeps the objects of the states outside JASP (jaspBase, .plotStateStorage), as
# a new state that gets the slot of a restored one does. TRUE when both states were found once.
swapStateSlot <- function(results, from, to) {
  other <- results[["state"]][["other"]]
  isFrom <- vapply(other, from, TRUE)
  isTo   <- vapply(other, to, TRUE)
  if (sum(isFrom) != 1 || sum(isTo) != 1)
    return(FALSE)
  storage <- jaspBase:::.plotStateStorage
  assign(names(other)[isTo], get(names(other)[isFrom], envir = storage), envir = storage)
  TRUE
}

isFitsObject <- function(x) is.list(x) && all(c("outcome", "markers", "fits") %in% names(x))

isStale <- function(obj) isTRUE(ggplot2::is_ggplot(obj) && identical(obj$labels$title, "STALE"))

test_that("A plot made in this run is filled even when its slot already holds the object of another plot", {
  # Every new plot starts out holding a stale ggplot, as one that got the slot of a restored plot does. Before the fix
  # the prior and posterior, robustness and binormal plots kept it, because they were filled only when empty.
  stale <- ggplot2::ggplot() + ggplot2::ggtitle("STALE")
  testthat::local_mocked_bindings(createJaspPlot = function(...) {
    plot <- jaspBase::createJaspPlot(...)
    plot$plotObject <- stale
    plot
  }, .package = "jaspDiagnosticAccuracy")

  options <- slotOptions("s100b", alternative = "greater", priorAndPosteriorPlot = TRUE, bfRobustnessPlot = TRUE,
                         rocPlot = TRUE, binormalPlot = TRUE)
  results <- jaspTools::runAnalysis(slotAnalysis, asahData(), options, quiet = TRUE)
  expectNoError(results)
  figures <- results[["state"]][["figures"]]
  expect_length(figures, 4)
  for (name in names(figures))
    expect_false(isStale(materializePlot(figures[[name]][["obj"]])), label = paste(name, "is stale"))

  # The prior and posterior plot is the one of the new hypothesis: under H+ the prior is the Cauchy prior doubled on
  # delta >= 0 and 0 below.
  el <- findElement(results[["results"]], "priorAndPosteriorPlot")
  p <- materializePlot(figures[[el[["data"]]]][["obj"]])
  g <- if (inherits(p, "jaspGraphsPlot")) p[["mainGraph"]] else p
  prior <- g$data[g$data$g == "Prior", ]
  expect_gt(nrow(prior), 100)
  expect_equal(prior$y, ifelse(prior$x >= 0, 2 * stats::dcauchy(prior$x, 0, 0.707), 0), tolerance = 1e-12)
})

test_that("A plot kept from the previous run is used again; one made in this run is filled", {
  run <- slotRunner()
  fills <- new.env()
  fills$n <- 0
  ns <- asNamespace("jaspDiagnosticAccuracy")
  suppressMessages(trace(".rocBayesFillPriorPosterior", where = ns, print = FALSE,
                         tracer = bquote(assign("n", get("n", envir = .(fills)) + 1, envir = .(fills)))))
  on.exit(suppressMessages(untrace(".rocBayesFillPriorPosterior", where = ns)), add = TRUE)

  df <- asahData()
  options <- slotOptions("s100b", priorAndPosteriorPlot = TRUE)
  # Each step: the options changed and the prior and posterior plots filled.
  steps <- list(list(list(), 1), list(list(rocPlot = TRUE), 0), list(list(alternative = "greater"), 1),
                list(list(ciLevel = 0.9), 0))
  for (i in seq_along(steps)) {
    options[names(steps[[i]][[1]])] <- steps[[i]][[1]]
    before <- fills$n
    results <- run(df, options)
    expectNoError(results)
    expect_identical(fills$n - before, steps[[i]][[2]], label = paste("step", i, "fills"))
  }
})

test_that("A restored state that holds the object of another state is computed again", {
  # In JASP a new robustness state once took the slot of the restored per-marker data, so the ROC plot said that no
  # marker has an ROC curve. Here the robustness result is put in the slot of the per-marker data before the rerun.
  df <- asahData()
  first  <- slotOptions("s100b", bfRobustnessPlot = TRUE, rocPlot = TRUE)
  second <- first
  second$bayesFactorType <- "BF01"
  expected <- jaspTools::runAnalysis(slotAnalysis, df, second, quiet = TRUE)
  expectNoError(expected)

  run <- slotRunner()
  results <- run(df, first)
  expectNoError(results)
  expect_true(swapStateSlot(results, from = function(x) is.list(x) && "curve" %in% names(x), to = isFitsObject))
  results <- run(df, second)
  expectNoError(results)
  expect_identical(getRows(results, "aucTable"), getRows(expected, "aucTable"))
  roc <- findElement(results[["results"]], "rocPlot")
  expect_false(identical(roc[["status"]], "error"))
})

test_that("Each plot object holds only what it draws", {
  # With plot recipes the state keeps the builder's name and the plot's data. Before, each plot object came to about
  # 200 MB with the R packages of the JASP 0.98.1 Flatpak, because ggplot2 objects reach far beyond their data.
  skip_if_not(utils::getFromNamespace(".rocPlotRecipes", "jaspDiagnosticAccuracy")(),
              "this JASP cannot draw plot recipes (jaspGraphs::createJaspPlotRecipe)")
  options <- slotOptions(c("s100b", "ndka"), priorAndPosteriorPlot = TRUE, priorAndPosteriorPlotAdditionalInfo = TRUE,
                         bfRobustnessPlot = TRUE, bfRobustnessPlotAdditionalInfo = TRUE, rocPlot = TRUE,
                         binormalPlot = TRUE, binormalPlotBand = TRUE)
  results <- jaspTools::runAnalysis(slotAnalysis, asahData(), options, quiet = TRUE)
  expectNoError(results)
  figures <- results[["state"]][["figures"]]
  expect_length(figures, 7)
  for (name in names(figures)) {
    obj <- figures[[name]][["obj"]]
    expect_s3_class(obj, "jaspPlotRecipe")
    expect_lt(length(serialize(obj, NULL)), 2e5, label = paste(name, obj$fun, "bytes"))
  }
})

test_that("Without plot recipes the ROC and binormal plots are made in a frame that holds only their data", {
  testthat::local_mocked_bindings(.rocPlotRecipes = function() FALSE, .package = "jaspDiagnosticAccuracy")
  options <- slotOptions("s100b", rocPlot = TRUE, binormalPlot = TRUE)
  results <- jaspTools::runAnalysis(slotAnalysis, asahData(), options, quiet = TRUE)
  expectNoError(results)
  figures <- results[["state"]][["figures"]]
  expect_length(figures, 2)
  for (name in names(figures)) {
    p <- figures[[name]][["obj"]]
    expect_true(ggplot2::is_ggplot(p))
    held <- ls(p$plot_env, all.names = TRUE)
    expect_false(any(c("jaspResults", "options", "plot", "model", "models", "results") %in% held),
                 label = paste(name, "frame holds", paste(held, collapse = " ")))
  }
})
