context("Bayesian ROC Curve: the analysis")

# Tests of the analysis rocCurveBayesian (dev/interface.md, "Bayesian ROC Curve"): the AUC table, its notes, the
# prior and posterior plot, the robustness plot, the ROC plot, the option checks and the states.
#
# Expected values come from three independent places, never from the analysis's own output:
# - the model core called directly (R/rocCurveBayesian-sampler.R) with the same seed, data and settings: the table
#   must show exactly the core's numbers and flags, and its notes the spec's texts for exactly the core's flags;
# - the exact quadrature of dev/validation/bayes-reference.R, copied into bayes-reference.csv (as in
#   test-rocCurveBayesian-reference.R): the table's Bayes factors, medians and limits within 4 MCSE;
# - closed forms (the classical AUC of dev/validation/reference-values.csv, the Cauchy density at 0, the model's ROC
#   curve Phi(delta + Phi^-1(FPR))).

bayesFn <- function(name) utils::getFromNamespace(name, "jaspDiagnosticAccuracy")
coreFit        <- bayesFn(".rocBayesFitModel")
coreBf         <- bayesFn(".rocBayesBayesFactors")
coreRow        <- bayesFn(".rocBayesMarkerRow")
corePost       <- bayesFn(".rocBayesPosteriorSummary")
coreRobustness <- bayesFn(".rocBayesRobustness")
coreDigits     <- bayesFn(".rocBayesDigits")

bayesAnalysis <- "rocCurveBayesian"

bayesOptions <- function(tests, outcome = "outcome", positiveLevel = "Poor", ...) {
  options <- jaspTools::analysisOptions(bayesAnalysis)
  options$outcome       <- outcome
  options$positiveLevel <- positiveLevel
  options$tests         <- as.list(tests)
  options$setSeed       <- TRUE
  options$seed          <- 1
  changes <- list(...)
  options[names(changes)] <- changes
  options
}

runBayes <- function(df, options) {
  jaspTools::runAnalysis(bayesAnalysis, df, options, quiet = TRUE)
}

# The data sets of the reference: "<data set>.<column>" as in test-rocCurveBayesian-reference.R.
referenceTable <- utils::read.csv(testthat::test_path("bayes-reference.csv"), stringsAsFactors = FALSE)
reference <- function(id) {
  i <- match(id, referenceTable$id)
  if (is.na(i))
    stop("no reference value ", id)
  referenceTable$value[i]
}

bayesData <- function(set) {
  if (set == "hanleyMcNeil") {
    df <- readTestData("hanleyMcNeil1982.csv")
    return(data.frame(outcome = factor(ifelse(df$status == "abnormal", "positive", "negative"),
                                       levels = c("negative", "positive")), rating = df$rating))
  }
  df <- readTestData(paste0("bayes-", set, ".csv"))
  df$outcome <- factor(df$outcome, levels = c("negative", "positive"))
  df
}

# The core's model of one marker, as the analysis fits it: the seed set before the sampler, the classical complete
# cases (in the order of the data), the direction applied by the core.
coreModel <- function(df, marker, options) {
  x <- df[[marker]]
  if (is.factor(x)) x <- as.numeric(x)
  x[is.infinite(x)] <- NA
  ok <- !is.na(x) & !is.na(df[[options$outcome]])
  isCase <- as.character(df[[options$outcome]]) == options$positiveLevel
  set.seed(options$seed)
  coreFit(x[ok & isCase], x[ok & !isCase], options$direction, options$priorWidth, options$samples)
}

# Footnotes of a table element: a data frame of text, column and row (NA for a general note).
footnoteFrame <- function(el) {
  fn <- el[["footnotes"]]
  if (length(fn) == 0)
    return(data.frame(text = character(0), col = character(0), row = character(0), stringsAsFactors = FALSE))
  do.call(rbind, lapply(fn, function(f) {
    cols <- if (length(f$cols) == 0) NA_character_ else unlist(f$cols)
    rows <- if (length(f$rows) == 0) NA_character_ else unlist(f$rows)
    expand.grid(text = paste(unlist(f$text), collapse = " "), col = cols, row = rows, stringsAsFactors = FALSE)
  }))
}

rowNotes <- function(notes, marker) sort(unique(notes$text[!is.na(notes$row) & notes$row == marker]))
generalNotes <- function(notes) notes$text[is.na(notes$row)]

# The notes of "Notes (Bayesian)" that the core's flags call for on one marker's row, with the spec's texts.
bfName <- c(twoSided = "BF₁₀", greater = "BF₊₀", less = "BF₋₀")
levelText <- function(level) format(100 * level, digits = 6)
tailText <- function(label, side, level)
  sprintf("%s: the %s limit of the %s%% credible interval rests on few effective draws and may be imprecise. Increase the number of samples.",
          label, side, levelText(level))
# The separation note states the separation on the raw values: under direction "lower" the oriented "upper"
# separation means no case value lies above a control value.
separationText <- function(label, note, direction = "higher") {
  casesHigh <- identical(note, "upper") != identical(direction, "lower")
  sprintf("%s: no case value lies %s a control value, so the data give no %s bound for δ. The %s limit follows the prior's tail; it and its MCSE may be approximate.",
          label, if (casesHigh) "below" else "above", note, note)
}
expectedModelNotes <- function(label, row, alternative, ciLevel, direction = "higher") {
  out <- character(0)
  if (row$rhatHigh)
    out <- c(out, sprintf("%s: the chains may not have converged (Rhat above 1.01, or fewer than 400 effective draws to judge it). Increase the number of samples.", label))
  if (row$veryLarge == "strong")
    out <- c(out, sprintf("%s: very large Bayes factor (%s above 10⁶). At this size its estimate is unreliable; read it only as very strong evidence for H₁.", label, bfName[[alternative]]))
  else if (row$veryLarge == "unreliable")
    out <- c(out, sprintf("%s: the Bayes factor estimate rests on a very small posterior density at δ = 0 and is unreliable.", label))
  else if (row$imprecise)
    out <- c(out, sprintf("%s: the Bayes factor estimate is imprecise (error %s%%).", label, format(signif(row$error, 3), scientific = FALSE)))
  if (!is.null(row$separationNote))
    out <- c(out, separationText(label, row$separationNote, direction))
  if (row$sideShort)
    out <- c(out, sprintf("%s: the median and the credible limits rest on few effective draws on the side of the hypothesis and may be imprecise. Increase the number of samples.", label))
  if (row$lowerFew) out <- c(out, tailText(label, "lower", ciLevel))
  if (row$upperFew) out <- c(out, tailText(label, "upper", ciLevel))
  out
}

directionNote <- function(level, direction = "higher")
  sprintf("Positive level: %s. %s marker values indicate positive.", level, if (direction == "higher") "Higher" else "Lower")
samplerNote <- function(samples)
  sprintf("Latent normal model, data augmentation with 4 chains of %s samples each.", formatC(samples, format = "d", big.mark = ","))

# The robustness notes of "Notes (Bayesian)" for the core's robustness result of one marker under a hypothesis.
widthRunsNote <- function(label, runs) {
  fmt <- function(r) trimws(formatC(r, format = "fg", digits = 3))
  parts <- ifelse(runs$from == runs$to, fmt(runs$from), paste(fmt(runs$from), "to", fmt(runs$to)))
  ranges <- if (length(parts) == 1) parts else paste(paste(parts[-length(parts)], collapse = ", "), "and", parts[length(parts)])
  ranges <- if (nrow(runs) == 1 && runs$from[1] == runs$to[1]) paste("prior width", ranges) else paste("prior widths", ranges)
  sprintf("%s: the robustness check at %s rests on few effective posterior draws and may be imprecise. Increase the number of samples.",
          label, ranges)
}
levelNote <- function(label, veryLarge)
  sprintf("%s: the robustness check passes through the Bayes factor of the table, which is %s; the level of its curve carries that Bayes factor's error, its shape does not.",
          label, switch(veryLarge, strong = "very large", unreliable = "unreliable", "imprecise"))

# Checks one table row against the core's row: every number and the digits of the median and limits.
expectRowEqualsCore <- function(row, core, label) {
  expect_equal(as.numeric(row$bf), core$bf, tolerance = 1e-12, label = paste(label, "bf"))
  expect_equal(as.numeric(row$error), core$error, tolerance = 1e-12, label = paste(label, "error"))
  # The core's digits are per number, in the order median, lower, upper ("Monte Carlo error and digits").
  for (i in 1:3) {
    col <- c("median", "lower", "upper")[i]
    expect_equal(as.numeric(cellValue(row[[col]])), core[[col]], tolerance = 1e-12, label = paste(label, col))
    digits <- core$digits[[i]]
    expect_identical(row[[col]][["format"]], sprintf("dp:%d", as.integer(digits)), label = paste(label, col, "digits"))
  }
  expect_equal(as.numeric(row$rhat), core$rhat, tolerance = 1e-12, label = paste(label, "rhat"))
}

# ------------------------------------------------------------------------------------------- default output
test_that("Default output: the AUC table only, with the spec's columns, titles and always-shown notes", {
  df <- asahData()
  results <- runBayes(df, bayesOptions(c("s100b", "ndka")))
  expectNoError(results)
  for (name in c("inferentialPlots", "rocPlot", "priorAndPosteriorPlot", "bfRobustnessPlot"))
    expect_null(findElement(results$results, name), label = name)
  el <- getTableElement(results, "aucTable")
  expect_identical(el$title, "Bayes Factor and Posterior AUC")
  fields <- el$schema$fields
  expect_identical(vapply(fields, `[[`, "", "name"),
                   c("marker", "nPositive", "nNegative", "bf", "error", "sampleAuc", "median", "lower", "upper", "rhat"))
  expect_identical(vapply(fields, `[[`, "", "title"),
                   c("Marker", "n Positive", "n Negative", "BF₁₀", "error %", "Sample AUC", "Median AUC",
                     "Lower", "Upper", "Rhat"))
  expect_identical(fields[[8]]$overTitle, "95% Credible Interval")
  expect_identical(fields[[9]]$overTitle, "95% Credible Interval")
  expect_true(any(grepl("van Doorn", unlist(el$citation))))
  notes <- footnoteFrame(el)
  expect_setequal(generalNotes(notes), c(directionNote("Poor"), samplerNote(2500)))

  # n and the Sample AUC are the classical counts and half-count AUC (dev/validation/reference-values.csv).
  rows <- el$data
  for (marker in c("s100b", "ndka")) {
    ref <- refAuc[[paste0(marker, ".higher")]]
    row <- rowFor(rows, "marker", marker)
    expectCells(row, c(nPositive = ref[["nPositive"]], nNegative = ref[["nNegative"]], sampleAuc = ref[["auc"]]),
                tolerance = 1e-12, label = marker)
  }
})

# -------------------------------------------------------------------------------- the table is the core's
test_that("Every table cell and flag equals the model core called directly, for every option of the table", {
  df <- asahData()
  markers <- c("s100b", "ndka", "wfns")
  variants <- list(
    list(),
    list(alternative = "greater", samples = 500),
    list(alternative = "less", bayesFactorType = "BF01", samples = 500),
    list(bayesFactorType = "LogBF10", ciLevel = 0.9, samples = 500),
    list(direction = "lower", priorWidth = 1.2, seed = 5, samples = 500, monteCarloError = TRUE),
    list(alternative = "greater", direction = "lower", ciLevel = 0.5, samples = 400, monteCarloError = TRUE)
  )
  for (v in variants) {
    options <- do.call(bayesOptions, c(list(markers), v))
    results <- runBayes(df, options)
    expectNoError(results)
    el <- getTableElement(results, "aucTable")
    label <- paste(names(v), unlist(v), collapse = " ")
    title <- vapply(el$schema$fields, `[[`, "", "title")[4]
    sub <- c(twoSided = "₁", greater = "₊", less = "₋")[[options$alternative]]
    expect_identical(title, switch(options$bayesFactorType, BF10 = paste0("BF", sub, "₀"),
                                   BF01 = paste0("BF₀", sub), LogBF10 = paste0("Log(BF", sub, "₀)")),
                     label = paste(label, "BF title"))
    expect_identical(el$schema$fields[[8]]$overTitle, paste0(format(100 * options$ciLevel, digits = 6), "% Credible Interval"))
    expect_identical("mcse" %in% vapply(el$schema$fields, `[[`, "", "name"), isTRUE(options$monteCarloError))
    notes <- footnoteFrame(el)
    oneSided <- switch(options$alternative, twoSided = character(0),
                       greater = "H₁: AUC > 0.5 (the marker points the stated way).",
                       less = "H₁: AUC < 0.5 (the marker points the opposite way).")
    expect_setequal(generalNotes(notes), c(oneSided, samplerNote(options$samples), directionNote("Poor", options$direction)))

    for (marker in markers) {
      model <- coreModel(df, marker, options)
      core <- coreRow(model, options$alternative, options$ciLevel, options$bayesFactorType)
      row <- rowFor(el$data, "marker", marker)
      expectRowEqualsCore(row, core, paste(label, marker))
      if (isTRUE(options$monteCarloError))
        expect_equal(as.numeric(row$mcse), core$mcse, tolerance = 1e-12)
      ref <- refAuc[[paste(marker, options$direction, sep = ".")]]
      expect_equal(as.numeric(row$sampleAuc), ref[["auc"]], tolerance = 1e-12)
      expect_identical(rowNotes(notes, marker), sort(expectedModelNotes(marker, core, options$alternative, options$ciLevel, options$direction)),
                       label = paste(label, marker, "notes"))
    }
  }
})

test_that("Several markers: each marker's row is the row it gets alone (the seed is set again before each)", {
  df <- asahData()
  together <- getTableElement(runBayes(df, bayesOptions(c("ndka", "s100b"), samples = 300)), "aucTable")$data
  alone <- getTableElement(runBayes(df, bayesOptions("s100b", samples = 300)), "aucTable")$data
  expect_equal(rowFor(together, "marker", "s100b"), alone[[1]])
  # A marker listed twice is used once.
  twice <- getTableElement(runBayes(df, bayesOptions(c("s100b", "s100b"), samples = 300)), "aucTable")$data
  expect_length(twice, 1)
})

# ------------------------------------------------------------------------------------- against the exact values
# The table's log Bayes factors (shown with bayesFactorType = "LogBF10", whose error % is 100 x the MCSE of the log)
# and its median and limits (with the MCSE column) against the exact quadrature. Gates as
# test-rocCurveBayesian-reference.R: 4 MCSE plus the quadrature error; a looser 8 MCSE + 0.1 where the table shows
# the imprecise-estimate note; no gate under the very large note (the spec makes no claim there). A limit with its
# tail-rule note, and every quantile under the side-rule note, is shown but counted as flagged. Each test asserts how
# many numbers were gated, so a gate cannot vanish.
exactGate <- function(set, columns, alternatives = c("twoSided", "greater", "less"), samples = 2500) {
  df <- bayesData(set)
  hyp <- c(twoSided = "two", greater = "plus", less = "minus")
  bfId <- c(twoSided = "logBF10", greater = "logBFplus0", less = "logBFmin0")
  counts <- c(bfGated = 0, bfLoose = 0, bfSkipped = 0, qGated = 0, qFlagged = 0)
  for (alternative in alternatives) {
    options <- bayesOptions(columns, positiveLevel = "positive", alternative = alternative,
                            bayesFactorType = "LogBF10", monteCarloError = TRUE, samples = samples)
    results <- runBayes(df, options)
    expectNoError(results)
    el <- getTableElement(results, "aucTable")
    notes <- footnoteFrame(el)
    for (column in columns) {
      key <- paste(set, column, sep = ".")
      row <- rowFor(el$data, "marker", column)
      label <- paste(key, alternative)
      expect_equal(row$nPositive, reference(paste(key, "nPositive", sep = ".")), label = label)
      expect_equal(row$nNegative, reference(paste(key, "nNegative", sep = ".")), label = label)
      mine <- rowNotes(notes, column)

      exact <- reference(paste(key, bfId[[alternative]], sep = "."))
      quadErr <- reference(paste(key, "quadErr", bfId[[alternative]], sep = "."))
      mcse <- as.numeric(row$error) / 100
      if (any(grepl("very large Bayes factor|very small posterior density", mine))) {
        counts[["bfSkipped"]] <- counts[["bfSkipped"]] + 1
      } else if (any(grepl("estimate is imprecise", mine))) {
        counts[["bfLoose"]] <- counts[["bfLoose"]] + 1
        expect_lte(abs(as.numeric(row$bf) - exact), 8 * mcse + 0.1 + quadErr, label = paste(label, "log BF (loose)"))
      } else {
        counts[["bfGated"]] <- counts[["bfGated"]] + 1
        expect_lte(abs(as.numeric(row$bf) - exact), 4 * mcse + quadErr, label = paste(label, "log BF"))
      }

      sideShort <- any(grepl("side of the hypothesis", mine))
      mcseAuc <- as.numeric(row$mcse)
      for (q in list(c("lower", "0.025"), c("median", "0.5"), c("upper", "0.975"))) {
        flagged <- sideShort || (q[1] != "median" && any(grepl(paste0("the ", q[1], " limit of the 95%"), mine)))
        if (flagged) {
          counts[["qFlagged"]] <- counts[["qFlagged"]] + 1
          next
        }
        counts[["qGated"]] <- counts[["qGated"]] + 1
        qExact <- reference(paste(key, hyp[[alternative]], paste0("q", q[2]), sep = "."))
        dens <- reference(paste(key, hyp[[alternative]], paste0("dens", q[2]), sep = "."))
        cdfErr <- reference(paste(key, "quadErr.cdf", hyp[[alternative]], sep = "."))
        slope <- stats::dnorm(qExact / sqrt(2)) / sqrt(2)
        expect_lte(abs(as.numeric(cellValue(row[[q[1]]])) - stats::pnorm(qExact / sqrt(2))),
                   4 * mcseAuc + cdfErr / dens * slope + 1e-12, label = paste(label, q[1]))
      }
    }
  }
  counts
}

test_that("Against the exact quadrature: N = 20, no ties, ties, separation", {
  counts <- exactGate("n20", c("bfMin", "bf10", "bf1000", "separated", "tie5bf10", "tiedSeparated"))
  expect_gte(counts[["bfGated"]], 12)
  expect_gte(counts[["qGated"]], 36)
})

test_that("Against the exact quadrature: one case, N = 2, unequal classes and heavy ties (Hanley and McNeil)", {
  c1 <- exactGate("m1", "case15")
  c2 <- exactGate("n2", "caseAbove")
  c3 <- exactGate("n20split", "bf3")
  c4 <- exactGate("hanleyMcNeil", "rating")
  total <- c1 + c2 + c3 + c4
  # The Hanley and McNeil BF10 is about e^28.5, above 10^6, so its three Bayes factors carry the very large note.
  expect_gte(total[["bfGated"]] + total[["bfLoose"]], 9)
  expect_gte(total[["qGated"]], 24)
  # The Hanley and McNeil ratings flag the Bayes factor (k-hat of its terms above 1) and, under H-, the side rule.
  expect_gte(c4[["bfLoose"]] + c4[["bfSkipped"]], 1)
  expect_gte(c4[["qFlagged"]], 3)
})

test_that("Against the exact quadrature: N = 100, two-sided", {
  counts <- exactGate("n100", c("bf10", "bf1000", "tie5bf1000"), alternatives = "twoSided")
  expect_gte(counts[["bfGated"]], 3)
  expect_gte(counts[["qGated"]], 9)
})

# ------------------------------------------------------------------------------------------------------ notes
test_that("Problem notes fire exactly for the core's flags: convergence, tail rule, separation and its mirror", {
  df <- bayesData("n20")
  for (v in list(list(samples = 250),
                 list(samples = 250, direction = "lower"),
                 list(samples = 250, alternative = "less"),
                 list(samples = 250, alternative = "greater", ciLevel = 0.99))) {
    options <- do.call(bayesOptions, c(list(c("separated", "tiedSeparated", "bf10"), positiveLevel = "positive"), v))
    el <- getTableElement(runBayes(df, options), "aucTable")
    notes <- footnoteFrame(el)
    for (marker in c("separated", "tiedSeparated", "bf10")) {
      core <- coreRow(coreModel(df, marker, options), options$alternative, options$ciLevel, options$bayesFactorType)
      expect_identical(rowNotes(notes, marker), sort(expectedModelNotes(marker, core, options$alternative, options$ciLevel, options$direction)),
                       label = paste(marker, paste(names(v), unlist(v), collapse = " ")))
    }
  }
  # The notes this loop must have shown at least once (so the check above is not vacuous).
  options <- bayesOptions("separated", positiveLevel = "positive", samples = 250)
  core <- coreRow(coreModel(df, "separated", options), "twoSided", 0.95, "BF10")
  expect_identical(core$separationNote, "upper")
  expect_true(core$rhatHigh)
  expect_true(core$lowerFew || core$upperFew)
  options$direction <- "lower"
  core <- coreRow(coreModel(df, "separated", options), "twoSided", 0.95, "BF10")
  expect_identical(core$separationNote, "lower")
})

test_that("The separation note describes the raw values in both directions", {
  # Cases 11 to 20 lie above every control 1 to 10. Under "higher" no case value lies below a control value (no
  # upper bound for delta); under "lower" the marker is turned round, so delta has no lower bound, and the raw
  # values still have no case below a control.
  df <- data.frame(outcome = factor(rep(c("pos", "neg"), each = 10), levels = c("neg", "pos")), sep = c(11:20, 1:10))
  tail <- function(side) sprintf("The %s limit follows the prior's tail; it and its MCSE may be approximate.", side)
  higher <- footnoteFrame(getTableElement(runBayes(df, bayesOptions("sep", positiveLevel = "pos", samples = 250)), "aucTable"))
  expect_true(paste("sep: no case value lies below a control value, so the data give no upper bound for δ.",
                    tail("upper")) %in% rowNotes(higher, "sep"))
  lower <- footnoteFrame(getTableElement(runBayes(df, bayesOptions("sep", positiveLevel = "pos", samples = 250, direction = "lower")),
                                         "aucTable"))
  expect_true(paste("sep: no case value lies below a control value, so the data give no lower bound for δ.",
                    tail("lower")) %in% rowNotes(lower, "sep"))
  expect_false(any(grepl("no case value lies above", rowNotes(lower, "sep"), fixed = TRUE)))
  # The mirror: cases 1 to 10 below every control 11 to 20.
  mirror <- data.frame(outcome = df$outcome, sep = c(1:10, 11:20))
  higher <- footnoteFrame(getTableElement(runBayes(mirror, bayesOptions("sep", positiveLevel = "pos", samples = 250)), "aucTable"))
  expect_true(paste("sep: no case value lies above a control value, so the data give no lower bound for δ.",
                    tail("lower")) %in% rowNotes(higher, "sep"))
  lower <- footnoteFrame(getTableElement(runBayes(mirror, bayesOptions("sep", positiveLevel = "pos", samples = 250, direction = "lower")),
                                         "aucTable"))
  expect_true(paste("sep: no case value lies above a control value, so the data give no upper bound for δ.",
                    tail("upper")) %in% rowNotes(lower, "sep"))
})

test_that("The note is on the right cell, and never on the mixed median, lower and upper cells", {
  # JASP does not draw footnote markers on mixed cells (jasp-desktop Desktop/html/js/utils.js, lines 97-110: a mixed
  # column is formatted from its values only), so the notes on the median and the limits go to the marker cell.
  df <- bayesData("n20")
  el <- getTableElement(runBayes(df, bayesOptions("separated", positiveLevel = "positive", samples = 250,
                                                  bfRobustnessPlot = TRUE)), "aucTable")
  notes <- footnoteFrame(el)
  colOf <- function(notes, pattern) unique(notes$col[grepl(pattern, notes$text)])
  expect_identical(colOf(notes, "may not have converged"), "rhat")
  expect_identical(colOf(notes, "estimate is imprecise"), "error")
  expect_identical(colOf(notes, "no upper bound"), "marker")
  expect_true("separated: no case value lies below a control value, so the data give no upper bound for δ. The upper limit follows the prior's tail; it and its MCSE may be approximate." %in% notes$text)
  # Since decision S1 the interweaving move runs on these separated data: at this seed the lower limit passes its
  # tail rule at 250 samples and the upper limit does not, so exactly the upper limit's tail note shows.
  expect_identical(unique(notes$text[grepl("limit of the 95%", notes$text)]),
                   "separated: the upper limit of the 95% credible interval rests on few effective draws and may be imprecise. Increase the number of samples.")
  expect_identical(colOf(notes, "the upper limit of the 95%"), "marker")
  expect_identical(colOf(notes, "robustness check at prior width"), "bf")
  expect_identical(colOf(notes, "robustness check passes through"), "bf")
  hanley <- bayesData("hanleyMcNeil")
  notes <- footnoteFrame(getTableElement(runBayes(hanley, bayesOptions("rating", positiveLevel = "positive",
                                                                       alternative = "less")), "aucTable"))
  expect_identical(colOf(notes, "side of the hypothesis"), "marker")
  expect_identical(colOf(notes, "very large Bayes factor|very small posterior density"), "bf")
  all <- rbind(footnoteFrame(el), notes)
  expect_false(any(all$col %in% c("median", "lower", "upper")))
})

test_that("Very large Bayes factor notes: both texts, by BF10 and the chosen alternative", {
  df <- bayesData("n100")
  for (alternative in c("twoSided", "greater", "less")) {
    options <- bayesOptions("bf1e10", positiveLevel = "positive", alternative = alternative, samples = 500)
    el <- getTableElement(runBayes(df, options), "aucTable")
    core <- coreRow(coreModel(df, "bf1e10", options), alternative, 0.95, "BF10")
    expect_identical(core$veryLarge, if (alternative == "less") "unreliable" else "strong", label = alternative)
    expect_identical(rowNotes(footnoteFrame(el), "bf1e10"), sort(expectedModelNotes("bf1e10", core, alternative, 0.95)),
                     label = alternative)
  }
})

test_that("Side rule note under H- for the Hanley and McNeil ratings, imprecise-estimate note, and the level note", {
  df <- bayesData("hanleyMcNeil")
  options <- bayesOptions("rating", positiveLevel = "positive", alternative = "less", bfRobustnessPlot = TRUE)
  results <- runBayes(df, options)
  expectNoError(results)
  notes <- footnoteFrame(getTableElement(results, "aucTable"))
  model <- coreModel(df, "rating", options)
  core <- coreRow(model, "less", 0.95, "BF10")
  expect_true(core$sideShort)
  robust <- coreRobustness(model, coreBf(model), oneSided = "less")
  expected <- expectedModelNotes("rating", core, "less", 0.95)
  if (robust$levelUncertain[["less"]])
    expected <- c(expected, levelNote("rating", core$veryLarge))
  runs <- robust$flaggedRuns$less
  if (nrow(runs) > 0)
    expected <- c(expected, widthRunsNote("rating", runs))
  expect_identical(rowNotes(notes, "rating"), sort(expected))

  # Two-sided, the ratings carry the imprecise-estimate note and with it the level note.
  options$alternative <- "twoSided"
  notes <- footnoteFrame(getTableElement(runBayes(df, options), "aucTable"))
  core <- coreRow(coreModel(df, "rating", options), "twoSided", 0.95, "BF10")
  expect_true(core$imprecise || core$veryLarge != "none")
  expect_true(any(grepl("rating: the robustness check passes through the Bayes factor of the table", rowNotes(notes, "rating"))))
})

test_that("Robustness width note: one flagged width is singular, runs and several widths are plural", {
  widthRuns <- jaspDiagnosticAccuracy:::.rocBayesWidthRuns
  expect_identical(widthRuns(data.frame(from = 0.0005, to = 0.0005)), "prior width 0.0005")
  expect_identical(widthRuns(data.frame(from = 0.0005, to = 1.5)), "prior widths 0.0005 to 1.5")
  expect_identical(widthRuns(data.frame(from = c(0.0005, 0.1, 2), to = c(0.0005, 0.3, 2))),
                   "prior widths 0.0005, 0.1 to 0.3 and 2")
  for (runs in list(data.frame(from = 0.0005, to = 0.0005), data.frame(from = c(0.0005, 0.1), to = c(0.01, 0.1))))
    expect_identical(widthRunsNote("m", runs),
                     sprintf("m: the robustness check at %s rests on few effective posterior draws and may be imprecise. Increase the number of samples.",
                             widthRuns(runs)))
})

test_that("Robustness width note lists the core's runs of flagged widths, and only with the plot on", {
  df <- bayesData("n20")
  options <- bayesOptions("separated", positiveLevel = "positive", samples = 250, bfRobustnessPlot = TRUE)
  notes <- rowNotes(footnoteFrame(getTableElement(runBayes(df, options), "aucTable")), "separated")
  model <- coreModel(df, "separated", options)
  robust <- coreRobustness(model, coreBf(model), oneSided = character(0))
  runs <- robust$flaggedRuns$twoSided
  expect_gt(nrow(runs), 0)
  # Several runs here, so the text joins them with commas and a final "and".
  expect_gt(nrow(runs), 1)
  expect_true(widthRunsNote("separated", runs) %in% notes)

  options$bfRobustnessPlot <- FALSE
  notes <- rowNotes(footnoteFrame(getTableElement(runBayes(df, options), "aucTable")), "separated")
  expect_false(any(grepl("robustness check", notes)))
})

test_that("Tail-rule note at the plot's level when it differs from the table's", {
  # n20 bf1000 at 1,000 samples per chain: the 50% limits pass the tail rule, the 99.9% upper limit does not.
  df <- bayesData("n20")
  options <- bayesOptions("bf1000", positiveLevel = "positive", samples = 1000, ciLevel = 0.5,
                          priorAndPosteriorPlot = TRUE, priorAndPosteriorPlotCiLevel = 0.999)
  results <- runBayes(df, options)
  notes <- rowNotes(footnoteFrame(getTableElement(results, "aucTable")), "bf1000")
  model <- coreModel(df, "bf1000", options)
  table <- corePost(model, "twoSided", 0.5)
  expect_false(table$lowerFew || table$upperFew)
  post <- corePost(model, "twoSided", 0.999)
  expect_true(post$lowerFew || post$upperFew)
  expected <- c(if (post$lowerFew) tailText("bf1000", "lower", 0.999), if (post$upperFew) tailText("bf1000", "upper", 0.999))
  for (text in expected) expect_true(text %in% notes, label = text)
  options$priorAndPosteriorPlot <- FALSE
  notes <- rowNotes(footnoteFrame(getTableElement(runBayes(df, options), "aucTable")), "bf1000")
  expect_false(any(grepl("99.9%", notes)))
})

# ----------------------------------------------------------------------------------------------- edge cases
test_that("Edge cases: no case after filtering, constant, all missing, infinite and missing values, text labels", {
  df <- asahData()
  df$noCase <- ifelse(df$outcome == "Poor", NA, df$ndka)
  df$constant <- 1
  df$allMissing <- NA_real_
  df$gaps <- df$s100b
  df$gaps[c(1, 2, 50)] <- NA
  df$gaps[3] <- Inf
  df$gaps[4] <- -Inf
  df$grade <- factor(c("low", "mid", "high")[df$wfns %% 3 + 1], levels = c("low", "mid", "high"))
  options <- bayesOptions(c("noCase", "constant", "allMissing", "gaps", "grade"), samples = 300, rocPlot = TRUE,
                          priorAndPosteriorPlot = TRUE)
  # grade is ordinal, as in JASP: without a type the form pipeline of jaspTools (since jaspTools#91) reads it as scale,
  # and the text labels become missing values. The other markers are continuous, so scale.
  options$tests.types <- list("scale", "scale", "scale", "scale", "ordinal")
  results <- runBayes(df, options)
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  notes <- footnoteFrame(el)
  for (marker in c("noCase", "constant", "allMissing")) {
    row <- rowFor(el$data, "marker", marker)
    for (col in c("bf", "error", "sampleAuc", "rhat"))
      expect_true(isEmptyCell(row[[col]]), label = paste(marker, col))
    for (col in c("median", "lower", "upper"))
      expect_true(isEmptyCell(cellValue(row[[col]])), label = paste(marker, col))
  }
  expect_true("No ROC curve for noCase: it needs at least one complete case in each class." %in% rowNotes(notes, "noCase"))
  expect_true("No ROC curve for constant: the marker is constant." %in% rowNotes(notes, "constant"))
  expect_true("No ROC curve for allMissing: it needs at least one complete case in each class." %in% rowNotes(notes, "allMissing"))
  expect_true("gaps: 2 infinite values were treated as missing." %in% rowNotes(notes, "gaps"))
  expect_true("gaps: 3 rows with a missing value were left out." %in% rowNotes(notes, "gaps"))
  expect_true("grade has text labels. Its level order (1, 2, ...) is used as the marker value." %in% rowNotes(notes, "grade"))
  # The rows with a curve equal the core's on the complete cases.
  for (marker in c("gaps", "grade")) {
    core <- coreRow(coreModel(df, marker, options), "twoSided", 0.95, "BF10")
    expectRowEqualsCore(rowFor(el$data, "marker", marker), core, marker)
  }
  # Plots leave the markers without a curve out.
  outer <- findElement(results$results, "inferentialPlots")
  expect_setequal(vapply(outer$collection, `[[`, "", "title"), c("gaps", "grade"))
})

test_that("Edge cases: the model uses only the order, so a monotone transform and huge values give the same row", {
  df <- asahData()
  df$huge <- 1e300 * df$s100b
  df$logged <- log(df$s100b)
  el <- getTableElement(runBayes(df, bayesOptions(c("s100b", "huge", "logged"), samples = 300)), "aucTable")
  base <- rowFor(el$data, "marker", "s100b")
  for (marker in c("huge", "logged")) {
    row <- rowFor(el$data, "marker", marker)
    row$marker <- base$marker
    expect_equal(row, base, label = marker)
  }
})

test_that("Edge cases: one case, N = 2 and perfect separation give numbers, with their notes", {
  for (set in list(c("m1", "case15"), c("m1", "separated"), c("n2", "caseAbove"))) {
    df <- bayesData(set[1])
    options <- bayesOptions(set[2], positiveLevel = "positive", samples = 300, rocPlot = TRUE)
    results <- runBayes(df, options)
    expectNoError(results)
    row <- getTableElement(results, "aucTable")$data[[1]]
    expect_equal(row$nPositive, 1)
    core <- coreRow(coreModel(df, set[2], options), "twoSided", 0.95, "BF10")
    expectRowEqualsCore(row, core, paste(set, collapse = "."))
  }
})

test_that("Whole-analysis errors: the classical outcome checks", {
  df <- asahData()
  df$three <- factor(ifelse(df$age > 60, "old", as.character(df$outcome)))
  results <- runBayes(df, bayesOptions("s100b", outcome = "three"))
  expectValidationError(results, "exactly two levels")
  df$sub <- df$outcome
  df$sub[df$outcome == "Poor"] <- NA
  df$sub <- factor(as.character(df$sub))
  # "Good" is the only level left, so it is the positive level here: the form offers only the levels present in
  # the data (jaspTools sends the options through it since jaspTools#91) and would reject "Poor" before the analysis.
  results <- runBayes(df, bayesOptions("s100b", outcome = "sub", positiveLevel = "Good"))
  expectValidationError(results, "exactly two levels")
  # The form rejects a positive level that is not in the data with its own error. A saved file or R can still pass
  # it, and then the analysis stops.
  results <- tryCatch(runBayes(asahData(), bayesOptions("s100b", positiveLevel = "Missing")), error = function(e) e)
  if (inherits(results, "error")) {
    expect_match(conditionMessage(results), "Error when parsing options: positiveLevel: Unknown option Missing",
                 fixed = TRUE)
  } else {
    expectValidationError(results, "positive level 'Missing' is not among the levels")
  }
})

test_that("The analysis calls both option checks on every run with an outcome and a marker", {
  # The range tests accept the form's own error, which stops a run before the analysis; so this checks that the
  # analysis itself still calls the module's checks, under any pipeline. trace() counts the calls.
  ns <- asNamespace("jaspDiagnosticAccuracy")
  calls <- new.env()
  calls$main <- 0
  calls$cutoff <- 0
  suppressMessages({
    trace(".rocBayesCheckOptions", where = ns, print = FALSE,
          tracer = bquote(assign("main", get("main", envir = .(calls)) + 1, envir = .(calls))))
    trace(".rocBayesCheckCutoffOptions", where = ns, print = FALSE,
          tracer = bquote(assign("cutoff", get("cutoff", envir = .(calls)) + 1, envir = .(calls))))
  })
  on.exit(suppressMessages({
    untrace(".rocBayesCheckOptions", where = ns)
    untrace(".rocBayesCheckCutoffOptions", where = ns)
  }), add = TRUE)
  expectNoError(runBayes(asahData(), bayesOptions("s100b", samples = 250)))
  expect_identical(c(calls$main, calls$cutoff), c(1, 1))
  expectNoError(runBayes(asahData(), bayesOptions("s100b", samples = 250, cutoffTable = TRUE)))
  expect_identical(c(calls$main, calls$cutoff), c(2, 2))
})

test_that("Option range errors with the spec's messages, checked only when the output uses the option", {
  df <- asahData()
  bad <- list(
    list(list(samples = 100), "The number of samples per chain must be a whole number from 250 to 25,000."),
    list(list(samples = 25001), "The number of samples per chain must be a whole number from 250 to 25,000."),
    list(list(samples = 300.5), "The number of samples per chain must be a whole number from 250 to 25,000."),
    list(list(priorWidth = 0), "The Cauchy prior scale must be above 0 and at most 2."),
    list(list(priorWidth = 2.5), "The Cauchy prior scale must be above 0 and at most 2."),
    list(list(ciLevel = 1), "The credible interval must lie between 0% and 100%, not at either end."),
    list(list(priorAndPosteriorPlot = TRUE, priorAndPosteriorPlotCiLevel = 0),
         "The credible interval of the prior and posterior plot must lie between 0% and 100%, not at either end.")
  )
  # A value outside its range is stopped twice over, as in the classical tests: the form (min, max and inclusive in
  # inst/qml/RocCurveBayesian.qml) rejects it before the analysis runs, with its own error naming the option
  # (jaspTools sends the options through the form since jaspTools#91). Options from a saved file or from R can still
  # reach the analysis, so .rocBayesCheckOptions() stops it with the module's message, which is tested directly.
  check <- bayesFn(".rocBayesCheckOptions")
  for (b in bad) {
    options <- do.call(bayesOptions, c(list("s100b"), b[[1]]))
    option <- names(b[[1]])[length(b[[1]])]
    err <- tryCatch(check(options), validationError = function(e) e)
    expect_true(inherits(err, "validationError"), label = paste(b[[2]], "module check"))
    expect_true(grepl(b[[2]], conditionMessage(err), fixed = TRUE), label = paste(b[[2]], "module message"))
    results <- tryCatch(runBayes(df, options), error = function(e) e)
    if (inherits(results, "error")) {
      expect_match(conditionMessage(results), paste0("Error when parsing options: ", option, ": "), fixed = TRUE,
                   label = paste(b[[2]], "form error"))
    } else if (identical(results[["status"]], "complete")) {
      # The form's whole-number field turns 300.5 into a whole number in range, so the run may complete; the
      # module's own check of 300.5 is tested above.
      expect_identical(options[["samples"]], 300.5, label = paste(b[[2]], "only a fraction may run"))
    } else {
      expectValidationError(results)
      expect_true(grepl(b[[2]], as.character(results$results$errorMessage), fixed = TRUE), label = b[[2]])
    }
  }
  # The plot's level is not checked by the module while the plot is off (the form may still reject it with its own
  # error), and the widest allowed prior runs.
  options <- bayesOptions("s100b", samples = 250, priorAndPosteriorPlotCiLevel = 0)
  expect_silent(check(options))
  results <- tryCatch(runBayes(df, options), error = function(e) e)
  if (inherits(results, "error"))
    expect_match(conditionMessage(results), "Error when parsing options: priorAndPosteriorPlotCiLevel: ", fixed = TRUE)
  else
    expectNoError(results)
  expectNoError(runBayes(df, bayesOptions("s100b", samples = 250, priorWidth = 2)))
})

test_that("A Bayes factor beyond the double range: the cell is infinite, the plots get jaspTTests' errors", {
  n <- 1000
  df <- data.frame(outcome = factor(rep(c("neg", "pos"), each = n), levels = c("neg", "pos")), x = seq_len(2 * n))
  results <- runBayes(df, bayesOptions("x", positiveLevel = "pos", samples = 250, priorAndPosteriorPlot = TRUE,
                                       bfRobustnessPlot = TRUE))
  expectNoError(results)
  row <- getTableElement(results, "aucTable")$data[[1]]
  expect_true(identical(row$bf, "∞") || identical(as.numeric(row$bf), Inf))
  pp <- findElement(results$results, "priorAndPosteriorPlot")
  expect_identical(pp$error$errorMessage, "Bayes factor is infinite")
  rob <- findElement(results$results, "bfRobustnessPlot")
  expect_identical(rob$error$errorMessage, "Some Bayes factors were infinite")
  # The log Bayes factor is always finite; BF01 is 0.
  row <- getTableElement(runBayes(df, bayesOptions("x", positiveLevel = "pos", samples = 250, bayesFactorType = "LogBF10")),
                         "aucTable")$data[[1]]
  expect_true(is.finite(as.numeric(row$bf)) && as.numeric(row$bf) > 709.78)
  notes <- rowNotes(footnoteFrame(getTableElement(runBayes(df, bayesOptions("x", positiveLevel = "pos", samples = 250)),
                                                  "aucTable")), "x")
  expect_true(any(grepl("very large Bayes factor", notes)))
})

# ---------------------------------------------------------------------------------------------------- plots
plotObj <- function(results, el) materializePlot(results[["state"]][["figures"]][[el[["data"]]]][["obj"]])
# The top axis: the identity on delta with ticks at delta = sqrt(2) Phi^-1(AUC), labelled with the AUC, for the AUC
# values 0.1, 0.25, 0.5, 0.75 and 0.9 that fall inside the delta range of the plot.
expectAucAxis <- function(g) {
  scale <- g$scales$get_scales("x")
  sec <- scale$secondary.axis
  expect_identical(sec$name, "AUC")
  x <- range(g$data$x)
  auc <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  delta <- sqrt(2) * stats::qnorm(auc)
  keep <- delta >= x[1] & delta <= x[2]
  expect_equal(sec$breaks, delta[keep], tolerance = 1e-12)
  expect_identical(sec$labels, formatC(auc[keep], format = "f", digits = 2))
  expect_equal(sec$trans(c(-1, 0, 2)), c(-1, 0, 2))
}

layerData <- function(g, geom) {
  for (layer in g$layers)
    if (inherits(layer$geom, geom)) return(layer$data)
  NULL
}

test_that("Prior and posterior plot: layout, the dots at 0 give the table's BF, the restricted mixture, the AUC axis", {
  df <- asahData()
  for (alternative in c("twoSided", "greater", "less")) {
    options <- bayesOptions(c("s100b", "ndka"), alternative = alternative, samples = 500, priorAndPosteriorPlot = TRUE,
                            bayesFactorType = "LogBF10", priorAndPosteriorPlotCiLevel = 0.8)
    results <- runBayes(df, options)
    expectNoError(results)
    outer <- findElement(results$results, "inferentialPlots")
    expect_identical(outer$title, "Inferential Plots")
    expect_setequal(unname(vapply(outer$collection, `[[`, "", "title")), c("s100b", "ndka"))
    table <- getTableElement(results, "aucTable")$data
    for (marker in c("s100b", "ndka")) {
      el <- outer$collection[[paste0("inferentialPlots_", marker)]]$collection[[paste0("inferentialPlots_", marker, "_priorAndPosteriorPlot")]]
      expect_identical(el$title, "Prior and Posterior")
      expect_equal(c(el$width, el$height), c(530, 400))
      p <- plotObj(results, el)
      g <- p[["mainGraph"]]
      points <- layerData(g, "GeomPoint")
      logBF <- as.numeric(rowFor(table, "marker", marker)$bf)
      # Prior height over posterior height at delta = 0 is the table's Bayes factor for the hypothesis.
      prior0 <- points$y[points$g == "Prior"]
      post0 <- points$y[points$g == "Posterior"]
      expect_equal(log(prior0 / post0), logBF, tolerance = 1e-10)
      expect_equal(prior0, (if (alternative == "twoSided") 1 else 2) / (pi * 0.707), tolerance = 1e-12)
      lines <- g$data
      post <- lines[lines$g == "Posterior", ]
      if (alternative == "greater") expect_true(all(post$y[post$x < 0] == 0))
      if (alternative == "less") expect_true(all(post$y[post$x > 0] == 0))
      expect_true(all(is.finite(post$y)))
      # The interval and median of "Additional info" are the core's at the plot's level.
      model <- coreModel(df, marker, options)
      q <- corePost(model, alternative, 0.8)$deltaQuantiles
      bar <- layerData(g, "GeomErrorbarh")
      if (is.null(bar)) bar <- layerData(g, "GeomErrorbar")
      expect_equal(c(bar$xmin, bar$xmax), unname(q[c("lower", "upper")]), tolerance = 1e-12)
      # The top axis: the AUC at the same positions, named "AUC".
      expectAucAxis(g)
    }
  }
  # Without "Additional info" the plot is the ggplot itself, still with the AUC axis.
  options <- bayesOptions("s100b", samples = 300, priorAndPosteriorPlot = TRUE, priorAndPosteriorPlotAdditionalInfo = FALSE)
  results <- runBayes(df, options)
  el <- findElement(results$results, "priorAndPosteriorPlot")
  g <- plotObj(results, el)
  expect_true(inherits(g, "ggplot"))
  expectAucAxis(g)
})

test_that("Plots on, then both off: no Inferential Plots container is left (state kept between runs)", {
  df <- bayesData("n20")
  options <- bayesOptions("separated", positiveLevel = "positive", samples = 250)
  steps <- list(list(priorAndPosteriorPlot = TRUE), list(bfRobustnessPlot = TRUE), list(priorAndPosteriorPlot = FALSE),
                list(bfRobustnessPlot = FALSE), list(priorAndPosteriorPlot = TRUE))
  plots <- list("priorAndPosteriorPlot", c("priorAndPosteriorPlot", "bfRobustnessPlot"), "bfRobustnessPlot", NULL,
                "priorAndPosteriorPlot")
  # As the rerun test: the results and the states are saved between runs as JASP does.
  stateDir <- tempfile("rocbayesstate")
  dir.create(stateDir)
  jaspBase:::setSaveLocation(stateDir, "jaspResults.json")
  jaspBase:::setWriteSealLocation(stateDir, "seal.txt")
  # jaspTools (since jaspTools#91) or jaspSyntax may already have its own binding in globalenv, which every later
  # run needs to save its state: keep it and put it back afterwards.
  hadStateFile <- exists(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  oldStateFile <- if (hadStateFile) get(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  assign(".requestStateFileNameNative", function() list(root = stateDir, relativePath = "state.RData"), globalenv())
  on.exit({
    jaspBase:::setSaveLocation("", "")
    jaspBase:::setWriteSealLocation("", "")
    if (hadStateFile)
      assign(".requestStateFileNameNative", oldStateFile, envir = globalenv())
    else
      rm(".requestStateFileNameNative", envir = globalenv())
    unlink(stateDir, recursive = TRUE)
  }, add = TRUE)
  for (i in seq_along(steps)) {
    options[names(steps[[i]])] <- steps[[i]]
    results <- runBayes(df, options)
    expectNoError(results)
    state <- results[["state"]]; save(state, file = file.path(stateDir, "state.RData"))
    ip <- findElement(results$results, "inferentialPlots")
    expect_identical(is.null(ip), is.null(plots[[i]]), label = paste("step", i, "container"))
    if (!is.null(ip)) {
      expect_length(ip$collection, 1)
      shown <- vapply(names(ip$collection[[1]]$collection), function(n) sub(".*_", "", n), "")
      expect_setequal(shown, plots[[i]])
    }
  }
})

test_that("Prior and posterior plot under separation, N = 2 and the mirror at a wide prior: drawn, with the AUC axis", {
  # The upper (or lower) tail of delta follows the Cauchy prior here, so the delta axis reaches far out, where
  # pnorm(delta / sqrt(2)) is 1 (or 0) in double precision.
  cases <- list(list("n20", "separated", list()),
                list("n20", "separated", list(alternative = "greater")),
                list("n20", "tiedSeparated", list()),
                list("m1", "separated", list()),
                list("n2", "caseAbove", list()),
                list("n2", "caseAbove", list(alternative = "greater")),
                list("n20", "separated", list(direction = "lower", priorWidth = 2)),
                list("n20", "separated", list(direction = "lower", priorWidth = 2, alternative = "less")))
  for (case in cases) {
    df <- bayesData(case[[1]])
    options <- do.call(bayesOptions, c(list(case[[2]], positiveLevel = "positive", samples = 300,
                                            priorAndPosteriorPlot = TRUE, bfRobustnessPlot = TRUE, rocPlot = TRUE),
                                       case[[3]]))
    label <- paste(case[[1]], case[[2]], paste(names(case[[3]]), unlist(case[[3]]), collapse = " "))
    results <- runBayes(df, options)
    expectNoError(results)
    for (name in c("priorAndPosteriorPlot", "bfRobustnessPlot", "rocPlot")) {
      el <- findElement(results$results, name)
      expect_false(identical(el$status, "error"), label = paste(label, name, "drawn"))
    }
    el <- findElement(results$results, "priorAndPosteriorPlot")
    g <- plotObj(results, el)[["mainGraph"]]
    expectAucAxis(g)
    points <- layerData(g, "GeomPoint")
    logBF <- log(as.numeric(getTableElement(results, "aucTable")$data[[1]]$bf))
    expect_equal(log(points$y[points$g == "Prior"] / points$y[points$g == "Posterior"]), logBF, tolerance = 1e-10,
                 label = paste(label, "dots"))
  }
})

test_that("The drawn posterior density is the y-only mixture and integrates to 1 under each hypothesis", {
  df <- bayesData("n100")
  for (alternative in c("twoSided", "greater", "less")) {
    options <- bayesOptions("bf10", positiveLevel = "positive", alternative = alternative, samples = 300,
                            priorAndPosteriorPlot = TRUE)
    results <- runBayes(df, options)
    g <- plotObj(results, findElement(results$results, "priorAndPosteriorPlot"))[["mainGraph"]]
    post <- g$data[g$data$g == "Posterior", ]
    # The x range covers the posterior's 1% to 99% quantiles, so the trapezoid area is between 0.98 and 1.
    area <- sum(diff(post$x) * (head(post$y, -1) + tail(post$y, -1)) / 2)
    if (alternative != "twoSided") {
      # One jump at 0: the trapezoid over it is not part of the density.
      at0 <- which(post$x == 0)
      side <- if (alternative == "greater") at0 - 1 else at0
      area <- area - diff(post$x)[side] * (post$y[side] + post$y[side + 1]) / 2
    }
    expect_gt(area, 0.975)
    expect_lt(area, 1.0005)
  }
})

test_that("Robustness plot: the core's curve over the whole grid, the marks, BF01 turned over", {
  df <- asahData()
  for (v in list(list(alternative = "twoSided", bayesFactorType = "BF10"),
                 list(alternative = "less", bayesFactorType = "BF01"),
                 list(alternative = "greater", bayesFactorType = "LogBF10", priorWidth = 1.7))) {
    options <- do.call(bayesOptions, c(list("s100b", samples = 300, bfRobustnessPlot = TRUE), v))
    results <- runBayes(df, options)
    expectNoError(results)
    el <- findElement(results$results, "bfRobustnessPlot")
    expect_identical(el$title, "Bayes Factor Robustness Check")
    p <- plotObj(results, el)
    g <- if (inherits(p, "jaspGraphsPlot")) p$subplots[[length(p$subplots)]] else p
    model <- coreModel(df, "s100b", options)
    robust <- coreRobustness(model, coreBf(model), oneSided = if (v$alternative == "twoSided") character(0) else v$alternative)
    column <- c(twoSided = "logBF10", greater = "logBFPlus", less = "logBFMinus")[[v$alternative]]
    grid <- robust$curve[robust$curve$mark == "grid", ]
    expect_equal(nrow(grid), if (options$priorWidth > 1.5) 535 else 400)
    sign <- if (v$bayesFactorType == "BF01") -1 else 1
    lineData <- g$data
    expect_equal(lineData$x, grid$r, tolerance = 1e-12)
    # PlotRobustnessSequential draws on the log10 scale once the curve leaves log(100) (R/PlotRobustnessSequential.R,
    # line 78 at jaspGraphs acb0129), on the natural log scale otherwise.
    target <- sign * grid[[column]]
    expect_true(isTRUE(all.equal(lineData$y, target, tolerance = 1e-12)) ||
                isTRUE(all.equal(lineData$y, target / log(10), tolerance = 1e-12)))
    # The user's width passes through the table's Bayes factor.
    user <- robust$curve[robust$curve$mark == "user", column]
    expect_equal(user, robust$atPriorWidth[[v$alternative]], tolerance = 1e-12)
  }
})

test_that("ROC plot: the observed curve, the model curve at the median and the band at the limits", {
  df <- asahData()
  df$constant <- 1
  options <- bayesOptions(c("s100b", "wfns", "constant"), samples = 300, rocPlot = TRUE, alternative = "greater", ciLevel = 0.9)
  results <- runBayes(df, options)
  expectNoError(results)
  el <- findElement(results$results, "rocPlot")
  expect_identical(el$title, "ROC Curve")
  g <- plotObj(results, el)
  band <- layerData(g, "GeomRibbon")
  expect_setequal(unique(as.character(band$marker)), c("s100b", "wfns"))
  for (marker in c("s100b", "wfns")) {
    q <- corePost(coreModel(df, marker, options), "greater", 0.9)$deltaQuantiles
    b <- band[band$marker == marker, ]
    expect_equal(b$ymin, stats::pnorm(q[["lower"]] + stats::qnorm(b$x)), tolerance = 1e-12)
    expect_equal(b$ymax, stats::pnorm(q[["upper"]] + stats::qnorm(b$x)), tolerance = 1e-12)
  }
  paths <- Filter(function(layer) inherits(layer$geom, "GeomPath"), g$layers)
  model <- paths[[1]]$data
  q <- corePost(coreModel(df, "s100b", options), "greater", 0.9)$deltaQuantiles
  m <- model[model$marker == "s100b", ]
  expect_equal(m$y, stats::pnorm(q[["median"]] + stats::qnorm(m$x)), tolerance = 1e-12)
  observed <- paths[[2]]$data
  fit <- pROC::roc(df$outcome, df$s100b, levels = c("Good", "Poor"), direction = "<", quiet = TRUE)
  o <- observed[observed$marker == "s100b", ]
  expect_equal(sort(o$y), sort(fit$sensitivities), tolerance = 1e-12)

  # No marker with a curve: the classical plot error.
  results <- runBayes(df, bayesOptions("constant", rocPlot = TRUE))
  el <- findElement(results$results, "rocPlot")
  expect_identical(el$error$errorMessage, "No marker has an ROC curve. See the footnotes of the AUC table.")
})

# ------------------------------------------------------------------------------------------------- states
test_that("Reruns keep the draws: a new level, hypothesis, BF type or plot does not run the sampler again", {
  # As the classical rerun test: JASP keeps the objects whose dependencies did not change; jaspTools does not, so
  # the results and the states are saved between runs as JASP does.
  stateDir <- tempfile("rocbayesstate")
  dir.create(stateDir)
  jaspBase:::setSaveLocation(stateDir, "jaspResults.json")
  jaspBase:::setWriteSealLocation(stateDir, "seal.txt")
  # jaspTools (since jaspTools#91) or jaspSyntax may already have its own binding in globalenv, which every later
  # run needs to save its state: keep it and put it back afterwards.
  hadStateFile <- exists(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  oldStateFile <- if (hadStateFile) get(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  assign(".requestStateFileNameNative", function() list(root = stateDir, relativePath = "state.RData"), globalenv())
  counter <- new.env()
  counter$sampler <- 0
  counter$robust <- 0
  ns <- asNamespace("jaspDiagnosticAccuracy")
  suppressMessages({
    trace(".rocBayesSampler", where = ns, print = FALSE,
          tracer = bquote(assign("sampler", get("sampler", envir = .(counter)) + 1, envir = .(counter))))
    trace(".rocBayesRobustness", where = ns, print = FALSE,
          tracer = bquote(assign("robust", get("robust", envir = .(counter)) + 1, envir = .(counter))))
  })
  on.exit({
    suppressMessages({
      untrace(".rocBayesSampler", where = ns)
      untrace(".rocBayesRobustness", where = ns)
    })
    jaspBase:::setSaveLocation("", "")
    jaspBase:::setWriteSealLocation("", "")
    if (hadStateFile)
      assign(".requestStateFileNameNative", oldStateFile, envir = globalenv())
    else
      rm(".requestStateFileNameNative", envir = globalenv())
    unlink(stateDir, recursive = TRUE)
  }, add = TRUE)

  df <- asahData()
  options <- bayesOptions("s100b", samples = 250)
  first <- NULL
  # Each step: the options changed, then the sampler runs and robustness runs expected.
  steps <- list(
    list(list(),                                       1, 0),
    list(list(ciLevel = 0.8),                          0, 0),
    list(list(alternative = "greater"),                0, 0),
    list(list(bayesFactorType = "BF01"),               0, 0),
    list(list(monteCarloError = TRUE),                 0, 0),
    list(list(priorAndPosteriorPlot = TRUE),           0, 0),
    list(list(priorAndPosteriorPlotCiLevel = 0.9),     0, 0),
    list(list(rocPlot = TRUE),                         0, 0),
    list(list(bfRobustnessPlot = TRUE),                0, 1),
    list(list(ciLevel = 0.95),                         0, 0),
    list(list(bfRobustnessPlotAdditionalInfo = FALSE), 0, 0),
    list(list(alternative = "less"),                   0, 1),
    list(list(priorWidth = 1),                         1, 1),
    list(list(samples = 260),                          1, 1),
    list(list(seed = 2),                               1, 1),
    list(list(setSeed = FALSE),                        1, 1),
    list(list(seed = 3),                               0, 0),
    list(list(direction = "lower"),                    1, 1)
  )
  for (i in seq_along(steps)) {
    step <- steps[[i]]
    for (name in names(step[[1]]))
      options[[name]] <- step[[1]][[name]]
    before <- c(counter$sampler, counter$robust)
    results <- jaspTools::runAnalysis(bayesAnalysis, df, options, quiet = TRUE)
    expectNoError(results)
    state <- results[["state"]]
    save(state, file = file.path(stateDir, "state.RData"))
    expect_equal(counter$sampler - before[1], step[[2]], label = paste("step", i, "sampler runs"))
    expect_equal(counter$robust - before[2], step[[3]], label = paste("step", i, "robustness runs"))
    # The row after a rerun with kept draws is the row of a fresh run with the same options.
    if (i %in% c(2, 4, 10) && isTRUE(options$setSeed)) {
      kept <- getTableElement(results, "aucTable")$data[[1]]
      core <- coreRow(coreModel(df, "s100b", options), options$alternative, options$ciLevel, options$bayesFactorType)
      expectRowEqualsCore(kept, core, paste("step", i))
    }
  }
})
