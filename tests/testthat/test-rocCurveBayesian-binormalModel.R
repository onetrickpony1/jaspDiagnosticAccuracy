context("Bayesian ROC Curve: assumption checks (binormal model with unequal variances)")

# Tests of the assumption checks of rocCurveBayesian (dev/interface.md, "Assumption checks (opt-in)"): the binormal
# model's sampler, the slope table and its notes, the binormal plot with the model's curve and its band, the band note
# of the AUC table, the option check and the edge cases.
#
# Expected values never come from the analysis's own summaries:
# - bayes-binormal-model-reference.csv: the exact posterior quantiles of b and delta by quadrature
#   (dev/validation/bayes-binormal-model-quad.R, written by dev/validation/bayes-binormal-model.R, row "quad"), for
#   the data sets in bayes-binormal-model-data.csv;
# - the posterior package for the ESS, Rhat and quantile indicators behind the MCSE, the tail rule and Rhat;
# - the validated equal-variance sampler (.rocBayesSampler) for the nesting test;
# - re-implementations here of the band's draws and of the curve's pointwise median.

bmFn <- function(name) utils::getFromNamespace(name, "jaspDiagnosticAccuracy")
bmSampler     <- bmFn(".rocBayesBinormalSampler")
bmOldSampler  <- bmFn(".rocBayesSampler")
bmFitModel    <- bmFn(".rocBayesBinormalFitModel")
bmSummary     <- bmFn(".rocBayesBinormalSlopeSummary")
bmQuantMcse   <- bmFn(".rocBayesBinormalQuantileMcse")
bmBand        <- bmFn(".rocBayesBinormalBand")
bmBandLevels  <- bmFn(".rocBayesBinormalBandLevels")
bmCurve       <- bmFn(".rocBayesBinormalCurve")
bmAB          <- bmFn(".rocBayesBinormalAB")
bmFillPlot    <- bmFn(".rocBayesBinormalFillPlot")
bmDigits      <- bmFn(".rocBayesDigits")
bmMove        <- bmFn(".rocBayesBinormalMove")

bmReference <- utils::read.csv(testthat::test_path("bayes-binormal-model-reference.csv"), stringsAsFactors = FALSE)
bmData <- utils::read.csv(testthat::test_path("bayes-binormal-model-data.csv"), stringsAsFactors = FALSE)

bmDataFrame <- function(name) {
  d <- bmData[bmData$data == name, ]
  data.frame(outcome = factor(ifelse(d$class == "case", "positive", "negative"), levels = c("negative", "positive")),
             x = d$value)
}

bmAsah <- function() {
  df <- utils::read.csv(testthat::test_path("aSAH.csv"), stringsAsFactors = FALSE)
  df$outcome <- factor(df$outcome, levels = c("Good", "Poor"))
  df
}

bmOptions <- function(tests, outcome = "outcome", positiveLevel = "Poor", ...) {
  options <- jaspTools::analysisOptions("rocCurveBayesian")
  options$outcome       <- outcome
  options$positiveLevel <- positiveLevel
  options$tests         <- as.list(tests)
  options$setSeed       <- TRUE
  options$seed          <- 1
  options$samples       <- 250
  changes <- list(...)
  options[names(changes)] <- changes
  options
}

bmRun <- function(df, options) jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)

bmSlopeTable <- function(results) {
  results[["results"]][["assumptionChecks"]][["collection"]][["assumptionChecks_binormalSlopeTable"]]
}

bmPlots <- function(results) {
  results[["results"]][["assumptionChecks"]][["collection"]][["assumptionChecks_binormalPlot"]][["collection"]]
}

bmNotes <- function(el) {
  fn <- el[["footnotes"]]
  if (length(fn) == 0)
    return(data.frame(text = character(0), row = character(0), col = character(0), stringsAsFactors = FALSE))
  do.call(rbind, lapply(fn, function(f) data.frame(text = paste(unlist(f$text), collapse = " "),
                                                   row = if (length(f$rows)) unlist(f$rows)[1] else NA_character_,
                                                   col = if (length(f$cols)) unlist(f$cols)[1] else NA_character_,
                                                   stringsAsFactors = FALSE)))
}

bmRow <- function(table, marker) {
  hit <- Filter(function(r) identical(r$marker, marker), table$data)
  testthat::expect_length(hit, 1)
  hit[[1]]
}

generalNote <- "b is the binormal slope, the ratio of the latent SDs (controls over cases), from a latent normal model with unequal variances. The main table assumes b = 1."

# Default output ----
test_that("the default output has no assumption checks and the AUC table is unchanged", {
  df <- bmAsah()
  base <- bmRun(df, bmOptions(c("s100b", "ndka")))
  expect_null(base$results$assumptionChecks)
  off <- bmRun(df, bmOptions(c("s100b", "ndka"), binormalPlotBand = TRUE, binormalPlotBandLevel = 0.999))
  expect_null(off$results$assumptionChecks)
  expect_identical(off$results$aucTable$data, base$results$aucTable$data)
  expect_identical(bmNotes(off$results$aucTable)$text, bmNotes(base$results$aucTable)$text)
  defaults <- jaspTools::analysisOptions("rocCurveBayesian")
  expect_false(defaults$binormalPlot)
  expect_false(defaults$binormalPlotBand)
  expect_false(defaults$binormalSlopeTable)
  expect_equal(defaults$binormalPlotBandLevel, 0.95)
})

# The sampler ----
test_that("nesting: with sigma fixed at 1 the sampler gives the equal-variance sampler's draws exactly", {
  df <- bmAsah()
  for (marker in c("s100b", "wfns")) {
    cases <- df[[marker]][df$outcome == "Poor"]
    controls <- df[[marker]][df$outcome == "Good"]
    set.seed(3)
    a <- bmOldSampler(cases, controls, 0.707, 500)
    set.seed(3)
    b <- bmSampler(cases, controls, 0.707, 500, fixSigma = TRUE)
    expect_identical(b$delta, a$delta)
    expect_identical(b$d, a$d)
    expect_identical(b$Mk, a$M)
    expect_identical(b$Vk, a$V)
    expect_true(all(b$t == 0))
  }
})

test_that("the moves: no extra move in step 4 (decision Q4: ASIS failed), the interweaving move only under separation (S1)", {
  expect_identical(bmMove, "auto")
  set.seed(1)
  expect_identical(bmSampler(c(1, 4, 6), c(2, 3, 5), 0.707, 20)$move, "none")
  set.seed(1)
  expect_identical(bmSampler(4:6, 1:3, 0.707, 20)$move, "interweave")
  expect_true(is.na(bmSampler(4:6, 1:3, 0.707, 20)$moveAcceptance))     # no ASIS step
})

# The model against the quadrature ----
# Each quantile of b and of delta (median, 2.5% and 97.5%) from .rocBayesBinormalFitModel, against the exact quantile,
# in units of that quantile's own MCSE (z). Two checks: every |z| below 4, and the RMS of all z below 2 (the
# validation's band for the RMS over 20 seeds is 0.52 to 1.54). Checking delta as well as b, and t2x18 and the Hanley
# ratings at 10,000 samples, makes these checks fail when the sigma step drops the N(mu; 0, g kappa^2) ratio or when
# the prior variance of mu is g instead of g kappa^2 (both tried on purpose). The separated 10:10 set is in since
# decision S1 (the interweaving move under separation; before it, it was the known failure of decision 10).
test_that("the posterior quantiles of b and delta lie within 4 of their own MCSE of the exact quantiles (quadrature)", {
  runs <- list(t10x10 = 2500, t5x15 = 2500, t15x15 = 2500, cat20x20 = 2500, t2x18 = 10000, hanley = 10000, sep10x10 = 2500)
  levels <- c(0.025, 0.5, 0.975)
  z <- numeric(0)
  for (name in intersect(names(runs), bmReference$data)) {
    df <- bmDataFrame(name)
    set.seed(1)
    fit <- bmFitModel(df$x[df$outcome == "positive"], df$x[df$outcome == "negative"], "higher", 0.707, runs[[name]])
    for (quantity in c("b", "delta")) {
      draws <- if (quantity == "b") exp(-fit$t) else fit$delta
      exact <- bmReference[bmReference$data == name & bmReference$quantity == quantity, ]
      exact <- exact$exact[order(exact$level)]
      got <- stats::quantile(draws, levels, type = 7, names = FALSE)
      mcse <- vapply(1:3, function(k) bmQuantMcse(draws, fit$chain, levels[k], got[k])$mcse, numeric(1))
      zq <- (got - exact) / mcse
      expect_true(all(abs(zq) < 4), label = paste(name, quantity, "z =", paste(round(zq, 2), collapse = " ")))
      z <- c(z, zq)
    }
  }
  expect_length(z, 42)
  expect_lt(sqrt(mean(z^2)), 2)
})

test_that("the slope table shows the model's quantiles of b, within 4 MCSE of the exact quantiles (quadrature)", {
  res <- bmRun(bmDataFrame("t10x10"), bmOptions("x", positiveLevel = "positive", samples = 2500, binormalSlopeTable = TRUE,
                                                monteCarloError = TRUE))
  table <- bmSlopeTable(res)
  expect_equal(table$title, "Binormal Slope")
  row <- bmRow(table, "x")
  exact <- bmReference[bmReference$data == "t10x10" & bmReference$quantity == "b", ]
  got <- c(row$lower$value, row$median$value, row$upper$value)
  expect_true(all(abs(got - exact$exact[order(exact$level)]) < 4 * row$mcse),
              label = paste(paste(signif(got, 4), collapse = " "), "vs", paste(signif(exact$exact, 4), collapse = " ")))
  expect_true(is.numeric(row$rhat))
})

# MCSE, tail rule and Rhat against the posterior package ----
test_that("the quantile MCSE, the tail rule and Rhat follow posterior's ESS and Rhat", {
  skip_if_not_installed("posterior")
  df <- bmAsah()
  cases <- df$ndka[df$outcome == "Poor"]
  controls <- df$ndka[df$outcome == "Good"]
  set.seed(2)
  fit <- bmFitModel(cases, controls, "higher", 0.707, 500)
  b <- exp(-fit$t)
  s <- bmSummary(fit, 0.95)
  draws <- function(x) matrix(x, ncol = 4)
  for (k in 1:3) {
    alpha <- c(0.5, 0.025, 0.975)[k]
    q <- stats::quantile(b, alpha, type = 7, names = FALSE)
    ess <- posterior::ess_basic(draws((b <= q) * 1))
    h <- sqrt(alpha * (1 - alpha) / ess)
    Q <- stats::quantile(b, pmin(1, pmax(0, c(alpha + 1.96 * h, alpha - 1.96 * h))), type = 7, names = FALSE)
    expect_equal(s$mcse[[k]], (Q[1] - Q[2]) / (2 * 1.96), tolerance = 1e-10)
  }
  expect_equal(c(s$lower, s$median, s$upper), stats::quantile(b, c(0.025, 0.5, 0.975), type = 7, names = FALSE))
  essLo <- posterior::ess_basic(draws((b <= s$lower) * 1))
  essHi <- posterior::ess_basic(draws((b >= s$upper) * 1))
  expect_equal(s$tailEss[["lower"]], essLo, tolerance = 1e-10)
  expect_equal(s$tailEss[["upper"]], essHi, tolerance = 1e-10)
  expect_equal(s$tailCount[["lower"]], essLo * mean(b <= s$lower), tolerance = 1e-10)
  expect_equal(s$lowerFew, !(essLo >= 400 && essLo * mean(b <= s$lower) >= 20))
  expect_equal(s$upperFew, !(essHi >= 400 && essHi * mean(b >= s$upper) >= 20))
  rhat <- max(posterior::rhat(draws(fit$t)), posterior::rhat(draws(fit$delta)))
  expect_equal(s$rhat, rhat, tolerance = 1e-10)
  high <- rhat > 1.01 || min(posterior::ess_bulk(draws(fit$t)), posterior::ess_bulk(draws(fit$delta))) < 400
  expect_equal(s$rhatHigh, high)
})

test_that("the table shows the summary's cells with its digits, Rhat and the MCSE", {
  df <- bmAsah()
  res <- bmRun(df, bmOptions(c("s100b", "ndka"), binormalSlopeTable = TRUE, monteCarloError = TRUE))
  table <- bmSlopeTable(res)
  for (marker in c("s100b", "ndka")) {
    cases <- df[[marker]][df$outcome == "Poor"]
    controls <- df[[marker]][df$outcome == "Good"]
    set.seed(1)
    fit <- bmFitModel(cases, controls, "higher", 0.707, 250)
    s <- bmSummary(fit, 0.95)
    row <- bmRow(table, marker)
    expect_equal(row$median$value, s$median)
    expect_equal(row$lower$value, s$lower)
    expect_equal(row$upper$value, s$upper)
    expect_equal(row$mcse, s$mcseMax)
    expect_equal(row$rhat, s$rhat)
    for (cell in c("median", "lower", "upper"))
      expect_equal(row[[cell]]$format, sprintf("dp:%d", bmDigits(s$mcse[[cell]])))
  }
  notes <- bmNotes(table)
  expect_true(generalNote %in% notes$text)
  expect_true(is.na(notes$row[notes$text == generalNote]))
})

test_that("the slope does not depend on the hypothesis, the Bayes factor type or the credible level's draws", {
  df <- bmAsah()
  a <- bmRun(df, bmOptions("s100b", binormalSlopeTable = TRUE))
  b <- bmRun(df, bmOptions("s100b", binormalSlopeTable = TRUE, alternative = "less", bayesFactorType = "LogBF10"))
  expect_identical(bmSlopeTable(a)$data, bmSlopeTable(b)$data)
  # The prior width enters the model (decision Q3).
  c <- bmRun(df, bmOptions("s100b", binormalSlopeTable = TRUE, priorWidth = 1.5))
  expect_false(identical(bmSlopeTable(a)$data, bmSlopeTable(c)$data))
})

# Invariances ----
test_that("direction lower on the negated marker and an increasing transformation give identical tables", {
  df <- bmAsah()
  df$negNdka <- -df$ndka
  df$logNdka <- log(df$ndka)
  a <- bmRow(bmSlopeTable(bmRun(df, bmOptions("ndka", binormalSlopeTable = TRUE))), "ndka")
  b <- bmRow(bmSlopeTable(bmRun(df, bmOptions("negNdka", binormalSlopeTable = TRUE, direction = "lower"))), "negNdka")
  c <- bmRow(bmSlopeTable(bmRun(df, bmOptions("logNdka", binormalSlopeTable = TRUE))), "logNdka")
  for (cell in c("median", "lower", "upper", "rhat")) {
    expect_identical(b[[cell]], a[[cell]])
    expect_identical(c[[cell]], a[[cell]])
  }
})

test_that("class swap: the posterior of b after swapping the positive level and the direction is that of 1 / b", {
  df <- bmAsah()
  cases <- df$s100b[df$outcome == "Poor"]
  controls <- df$s100b[df$outcome == "Good"]
  set.seed(4)
  f1 <- bmFitModel(cases, controls, "higher", 0.707, 2500)
  set.seed(5)
  f2 <- bmFitModel(controls, cases, "lower", 0.707, 2500)
  b1 <- exp(-f1$t)
  inv2 <- exp(f2$t)
  for (alpha in c(0.025, 0.5, 0.975)) {
    q1 <- stats::quantile(b1, alpha, names = FALSE)
    q2 <- stats::quantile(inv2, alpha, names = FALSE)
    se <- sqrt(bmQuantMcse(b1, f1$chain, alpha, q1)$mcse^2 + bmQuantMcse(inv2, f2$chain, alpha, q2)$mcse^2)
    expect_lt(abs(q1 - q2), 4 * se)
  }
})

# Notes and edge cases ----
test_that("the tail-rule notes show at a 99.9% interval from 1,000 draws; the values are shown", {
  res <- bmRun(bmAsah(), bmOptions("s100b", binormalSlopeTable = TRUE, ciLevel = 0.999))
  table <- bmSlopeTable(res)
  row <- bmRow(table, "s100b")
  expect_true(is.numeric(row$lower$value) && is.numeric(row$upper$value))
  notes <- bmNotes(table)
  expect_true("s100b: the lower limit of b rests on few effective draws and may be imprecise. Increase the number of samples." %in% notes$text)
  expect_true("s100b: the upper limit of b rests on few effective draws and may be imprecise. Increase the number of samples." %in% notes$text)
  marked <- notes[!is.na(notes$row) & grepl("limit of b", notes$text), ]
  expect_true(all(marked$col == "marker"))
})

test_that("edge cases: separation, mirror, a tie at the boundary, two values, one case, one control, constant, no case", {
  df <- data.frame(
    outcome = factor(rep(c("negative", "positive"), c(6, 4)), levels = c("negative", "positive")),
    oneCase = c(1:6, 3.5, NA, NA, NA),
    oneControl = c(2.5, NA, NA, NA, NA, NA, 1, 2, 3, 4),
    twoValues = c(0, 0, 0, 0, 1, 1, 0, 1, 1, 1),
    twoSeparated = c(0, 0, 0, 0, 0, 0, 1, 1, 1, 1),
    threeValues = c(1, 2, 2, 3, 3, 3, 1, 2, 3, 3),
    separated = c(1:6, 7:10),
    mirror = c(5:10, 1:4),
    tiedBoundary = c(1, 2, 3, 4, 5, 6, 6, 7, 8, 9),
    constant = 1,
    noCase = c(1:6, NA, NA, NA, NA))
  markers <- setdiff(names(df), "outcome")
  res <- bmRun(df, bmOptions(markers, positiveLevel = "positive", binormalSlopeTable = TRUE, binormalPlot = TRUE))
  table <- bmSlopeTable(res)
  notes <- bmNotes(table)
  noteFor <- function(marker) notes$text[!is.na(notes$row) & notes$row == marker & notes$col == "marker"]
  # No caveat sentence in the slope table (decision S1: the limits of b behave well under separation with the move).
  sepUp <- function(m) paste0(m, ": no case value lies below a control value, so the data say little about b; its interval mostly follows the prior.")
  sepLow <- function(m) paste0(m, ": no case value lies above a control value, so the data say little about b; its interval mostly follows the prior.")
  two <- function(m) paste0(m, ": the marker has only two distinct values, so the data cannot determine b; its interval follows the prior.")
  # The tail-rule notes and the samples note of an extended run (decision T1) are tested elsewhere.
  noLimit <- function(x) x[!grepl("limit of b", x) & !grepl("run longer", x)]
  expect_equal(noLimit(noteFor("separated")), sepUp("separated"))
  expect_equal(noLimit(noteFor("tiedBoundary")), sepUp("tiedBoundary"))
  expect_equal(noLimit(noteFor("mirror")), sepLow("mirror"))
  expect_equal(noLimit(noteFor("twoValues")), two("twoValues"))
  expect_equal(noLimit(noteFor("twoSeparated")), sepUp("twoSeparated"))   # separation takes precedence
  expect_length(noLimit(noteFor("oneCase")), 0)                              # decision Q8: no note
  expect_length(noLimit(noteFor("oneControl")), 0)
  expect_length(noLimit(noteFor("threeValues")), 0)
  # Under direction "lower" the note still states the separation on the raw values.
  resLow <- bmRun(df, bmOptions(c("separated", "mirror"), positiveLevel = "positive", binormalSlopeTable = TRUE, direction = "lower"))
  notesLow <- bmNotes(bmSlopeTable(resLow))
  noteLow <- function(marker) noLimit(notesLow$text[!is.na(notesLow$row) & notesLow$row == marker & notesLow$col == "marker"])
  expect_equal(noteLow("separated"), sepUp("separated"))
  expect_equal(noteLow("mirror"), sepLow("mirror"))
  # Every marker with a curve has numbers.
  for (marker in c("oneCase", "oneControl", "twoValues", "twoSeparated", "threeValues", "separated", "mirror", "tiedBoundary")) {
    row <- bmRow(table, marker)
    expect_true(is.numeric(row$median$value) && is.numeric(row$lower$value) && is.numeric(row$upper$value), label = marker)
    expect_true(row$lower$value < row$median$value && row$median$value < row$upper$value, label = marker)
  }
  # No curve: empty cells and the classical footnote.
  for (marker in c("constant", "noCase")) {
    row <- bmRow(table, marker)
    expect_true(is.null(row$median$value) || is.na(row$median$value) || identical(row$median$value, ""), label = marker)
    expect_length(noteFor(marker), 1)
  }
  # Plots: an error without a point inside, one point for the two-valued marker, none for markers without a curve.
  plots <- bmPlots(res)
  errorOf <- function(marker) {
    e <- plots[[paste0("assumptionChecks_binormalPlot_", marker)]][["error"]]
    if (is.list(e)) e[["errorMessage"]] else NULL
  }
  for (marker in c("separated", "mirror", "tiedBoundary", "oneCase", "oneControl", "twoSeparated"))
    expect_match(errorOf(marker), "No operating point has both rates strictly between 0 and 1", fixed = TRUE)
  expect_null(errorOf("twoValues"))
  expect_null(plots[["assumptionChecks_binormalPlot_constant"]])
  expect_null(plots[["assumptionChecks_binormalPlot_noCase"]])
})

test_that("under separation the interval of b follows the prior (vartheta ~ Beta(1, 1): 95% interval 0.160 to 6.245)", {
  set.seed(6)
  fit <- bmFitModel(21:40, 1:20, "higher", 0.707, 2500)
  s <- bmSummary(fit, 0.95)
  # the prior quantiles of b: b = sqrt((1 - vartheta) / vartheta), vartheta uniform
  prior <- sqrt((1 - c(0.975, 0.5, 0.025)) / c(0.975, 0.5, 0.025))
  expect_equal(c(s$lower, s$median, s$upper), prior, tolerance = 0.25)
  expect_identical(s$separation, "upper")
})

# The band and the plot ----
bmInfo <- function(cases, controls) {
  fitMarker <- bmFn(".rocFitMarker")
  fitMarker(c(controls, cases), c(rep("n", length(controls)), rep("p", length(cases))), "p", "n", "<", "x")
}

bmPlotObject <- function(info, model, options) {
  fake <- new.env()
  fake$plotObject <- NULL
  fake$error <- NULL
  fake$setError <- function(e) fake$error <- e
  bmFillPlot(fake, info, model, options)
  fake$plotObject <- materializePlot(fake$plotObject)
  fake
}

# jaspGraphs names its point geom GeomJaspPoint in some versions and jaspGeomPoint in others; both count as one.
bmGeoms <- function(g) {
  geoms <- vapply(g$layers, function(l) class(l$geom)[1], character(1))
  geoms[geoms == "jaspGeomPoint"] <- "GeomJaspPoint"
  unname(geoms[!grepl("rangeframe", geoms, ignore.case = TRUE)])
}

test_that("the curve is the pointwise posterior median of a_s + b_s x, clipped to the axes", {
  df <- bmAsah()
  cases <- df$s100b[df$outcome == "Poor"]
  controls <- df$s100b[df$outcome == "Good"]
  set.seed(1)
  fit <- bmFitModel(cases, controls, "higher", 0.707, 250)
  b <- exp(-fit$t)
  a <- fit$delta * sqrt((1 + b^2) / 2)   # mu / sigma with mu = delta kappa
  ab <- bmAB(fit)
  expect_equal(ab$a, a)
  expect_equal(ab$b, b)
  limits <- c(-3, 3)
  curve <- bmCurve(ab, limits)
  inside <- curve$y > limits[1] & curve$y < limits[2]
  med <- vapply(curve$x[inside], function(x) stats::median(a + b * x), numeric(1))
  expect_equal(curve$y[inside], med, tolerance = 1e-12)
  expect_true(all(curve$y >= limits[1] & curve$y <= limits[2]))
  expect_false(is.unsorted(curve$y))

  info <- bmInfo(cases, controls)
  fake <- bmPlotObject(info, fit, list(binormalPlotBand = FALSE, binormalPlotBandLevel = 0.95))
  g <- fake$plotObject
  expect_equal(bmGeoms(g), c("GeomLine", "GeomJaspPoint"))
  se <- info$fit$sensitivities
  fpr <- 1 - info$fit$specificities
  keep <- se > 0 & se < 1 & fpr > 0 & fpr < 1
  pts <- g$layers[[2]]$data
  expect_equal(sort(pts$x), sort(stats::qnorm(fpr[keep])), tolerance = 1e-12)
  expect_equal(sort(pts$y), sort(stats::qnorm(se[keep])), tolerance = 1e-12)
  expect_equal(g$layers[[1]]$aes_params$colour, "darkred")
})

test_that("the band: re-implemented draws under the model's (a, b) give the same limits, in plotQQnorm's layer order", {
  df <- bmAsah()
  cases <- df$s100b[df$outcome == "Poor"]
  controls <- df$s100b[df$outcome == "Good"]
  info <- bmInfo(cases, controls)
  set.seed(1)
  fit <- bmFitModel(cases, controls, "higher", 0.707, 250)
  m <- length(cases)
  n <- length(controls)
  b <- exp(-fit$t)
  a <- fit$delta * sqrt((1 + b^2) / 2)
  S <- length(b)
  set.seed(1)
  ref <- t(vapply(seq_len(n - 1), function(j) {
    draw <- function(c1, c2) {
      z <- if (c1 <= c2) stats::qnorm(stats::rbeta(S, c1, c2)) else -stats::qnorm(stats::rbeta(S, c2, c1))
      stats::rbinom(S, m, stats::pnorm(a + b * z))
    }
    lo <- sort(draw(j, n - j + 1))
    up <- sort(draw(j + 1, n - j))
    # type 1 quantiles: the ceiling(S p)-th smallest (S is 1,000, or more when the run was extended, decision T1)
    c(stats::qnorm(lo[ceiling(round(S * 0.025, 9))] / m), stats::qnorm(up[ceiling(round(S * 0.975, 9))] / m))
  }, numeric(2)))
  set.seed(1)
  band <- bmBand(fit, m, n, 0.95)
  expect_equal(band$x, stats::qnorm(seq_len(n - 1) / n))
  expect_identical(band$lower, ref[, 1])
  expect_identical(band$upper, ref[, 2])

  fake <- bmPlotObject(info, fit, list(binormalPlotBand = TRUE, binormalPlotBandLevel = 0.95, setSeed = TRUE, seed = 1))
  g <- fake$plotObject
  expect_equal(bmGeoms(g), c("GeomLine", "GeomRibbon", "GeomJaspPoint"))
  ribbon <- g$layers[[2]]$data
  lim <- range(jaspGraphs::getPrettyAxisBreaks(c(g$layers[[3]]$data$x, g$layers[[3]]$data$y)))
  keep <- band$x >= lim[1] & band$x <= lim[2]
  expect_equal(ribbon$x, band$x[keep])
  expect_equal(ribbon$lower, pmin(lim[2], pmax(lim[1], band$lower[keep])))
  expect_equal(ribbon$upper, pmin(lim[2], pmax(lim[1], band$upper[keep])))
  expect_equal(g$layers[[2]]$aes_params$fill, "steelblue")
})

test_that("the band levels: all j up to n = 201, otherwise 200 levels on the normal quantile scale", {
  expect_equal(bmBandLevels(201), 1:200)
  lv <- bmBandLevels(5000)
  expect_true(length(lv) <= 200)
  expect_equal(range(lv), c(1, 4999))
})

test_that("the AUC table notes a band that rests on few draws (S alpha / 2 < 20), on the marker cell", {
  df <- bmAsah()
  res <- bmRun(df, bmOptions("s100b", binormalPlot = TRUE, binormalPlotBand = TRUE, binormalPlotBandLevel = 0.999))
  notes <- bmNotes(res$results$aucTable)
  text <- "s100b: the band of the binormal plot at 99.9% rests on few posterior draws and may be imprecise. Increase the number of samples."
  expect_true(text %in% notes$text)
  expect_equal(notes$col[notes$text == text], "marker")
  res <- bmRun(df, bmOptions("s100b", binormalPlot = TRUE, binormalPlotBand = TRUE, binormalPlotBandLevel = 0.95))
  expect_false(any(grepl("band of the binormal plot", bmNotes(res$results$aucTable)$text)))
})

test_that("the band level is checked only when the band is drawn", {
  df <- bmAsah()
  # As in test-rocCurveBayesian.R: the form (min and max of the CIField) may reject a level of 100% before the
  # analysis runs, with its own error naming the option (jaspTools sends the options through the form since
  # jaspTools#91). A saved file or R can still pass it, so the module's check is tested directly as well.
  check <- bmFn(".rocBayesBinormalCheckOptions")
  text <- "The level of the posterior predictive band must lie between 0% and 100%, not at either end."
  on <- bmOptions("s100b", binormalPlot = TRUE, binormalPlotBand = TRUE, binormalPlotBandLevel = 1)
  err <- tryCatch(check(on), validationError = function(e) e)
  expect_true(inherits(err, "validationError"))
  expect_true(grepl(text, conditionMessage(err), fixed = TRUE))
  res <- tryCatch(bmRun(df, on), error = function(e) e)
  if (inherits(res, "error")) {
    expect_match(conditionMessage(res), "Error when parsing options: binormalPlotBandLevel: ", fixed = TRUE)
  } else {
    expect_equal(res$status, "validationError")
    expect_match(res$results$errorMessage, text, fixed = TRUE)
  }
  off <- bmOptions("s100b", binormalPlot = TRUE, binormalPlotBand = FALSE, binormalPlotBandLevel = 1)
  expect_silent(check(off))
  res <- tryCatch(bmRun(df, off), error = function(e) e)
  if (inherits(res, "error"))
    expect_match(conditionMessage(res), "Error when parsing options: binormalPlotBandLevel: ", fixed = TRUE)
  else
    expect_false(identical(res$status, "validationError"))
})

test_that("the container: present with either check, absent with both off", {
  df <- bmAsah()
  res <- bmRun(df, bmOptions("s100b", binormalSlopeTable = TRUE))
  expect_false(is.null(res$results$assumptionChecks))
  expect_false(is.null(bmSlopeTable(res)))
  expect_null(bmPlots(res))
  res <- bmRun(df, bmOptions("s100b", binormalPlot = TRUE))
  expect_null(bmSlopeTable(res))
  expect_length(bmPlots(res), 1)
})
