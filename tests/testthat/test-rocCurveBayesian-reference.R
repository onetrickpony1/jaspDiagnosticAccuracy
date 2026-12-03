context("Bayesian ROC Curve: the model against the exact quadrature")

# The sampler's Bayes factors, posterior quantiles of delta and robustness curve against the exact quadrature of
# dev/validation/bayes-reference.R (dev/interface.md, "Validation (Bayesian)", "The model"). The reference is
# computed without the module's code: the rank likelihood by quadrature over the latent values, then integrate over
# delta. Its values are copied into bayes-reference.csv by dev/validation/bayes-test-values.R, so these tests read
# nothing in dev/. The data sets are the bayes-*.csv files written by the same script, and the Hanley and McNeil
# ratings.
#
# Gates, with a fixed seed per marker:
# - log BF10, log BF+0 and log BF-0: |module - exact| <= 4 x the module's MCSE of the log Bayes factor + the
#   reference's quadrature error. Not when the module shows the very large Bayes factor note (BF10 above 10^6),
#   where it makes no claim about the digits; the note itself is checked against the exact BF10. When it shows the
#   imprecise-estimate note (Pareto k-hat of the terms above 1, or an error above 20%), the error %
#   itself may understate the error, so those get a looser, stated bound: 8 x the MCSE + 0.1 + the quadrature
#   error. Each test asserts how many Bayes factors were gated each way, so a gate cannot vanish unnoticed.
# - Quantiles of delta at 0.025, 0.5 and 0.975, two-sided and under H+ and H-: |module - exact| <= 4 x the module's
#   MCSE of the quantile + the reference's quadrature error of the CDF divided by the exact density there. That is
#   the gate "posterior CDF at the module's median and limits within 4 SE of alpha" on the delta scale. Every
#   quantile is shown by the analysis; a limit that fails the module's tail rule, and under H+ or H- every quantile
#   when the side rule fails, carries a note that it may be imprecise, so it is counted as flagged and not gated.
# - Robustness curve, at every width that is not flagged: |module - exact| <= 4 x the module's MCSE at that width +
#   the quadrature error at r0 (the likelihood and its error are the same at every width), two-sided and one-sided
#   (the exact one-sided form needs no allowance). Where the table's Bayes factor for the hypothesis carries the very
#   large or the imprecise-estimate note, the curve's level carries that error and the robustness check returns a
#   level flag; there the shape log BF(r) - log BF(r0) is gated instead, against 4 x its MCSE + twice the
#   quadrature error. Every width has a finite number, flagged or not.
# For tie-free data at N = 100 and 300 the module's MCSE can be smaller than the spread of the estimates over seeds
# (up to about 2.5 times at N = 300 in runs of 40 seeds), because the chains of d have a long, small
# autocorrelation that the ESS of 2,500 draws per chain does not see. A gate of 4 MCSE is then nearer 2 SE.
# The Bayesian bootstrap and the Beta posteriors at a threshold are not checked here: their module code does not
# exist yet.

bayesFn <- function(name) utils::getFromNamespace(name, "jaspDiagnosticAccuracy")
fitModel      <- bayesFn(".rocBayesFitModel")
bayesFactors  <- bayesFn(".rocBayesBayesFactors")
bfFlags       <- bayesFn(".rocBayesBfFlags")
quantileDelta <- bayesFn(".rocBayesQuantile")
quantileMcse  <- bayesFn(".rocBayesQuantileMcse")
tailRule      <- bayesFn(".rocBayesTailRule")
robustness    <- bayesFn(".rocBayesRobustness")

r0 <- 0.707
samples <- 2500

referenceTable <- utils::read.csv(testthat::test_path("bayes-reference.csv"), stringsAsFactors = FALSE)
reference <- function(id) {
  i <- match(id, referenceTable$id)
  if (is.na(i))
    stop("no reference value ", id)
  referenceTable$value[i]
}

# The cases and controls of a reference marker, "<data set>.<column>".
markerData <- function(marker) {
  parts <- strsplit(marker, ".", fixed = TRUE)[[1]]
  if (parts[1] == "hanleyMcNeil") {
    df <- utils::read.csv(testthat::test_path("hanleyMcNeil1982.csv"), stringsAsFactors = FALSE)
    x <- df$rating
    isCase <- df$status == "abnormal"
  } else {
    df <- utils::read.csv(testthat::test_path(paste0("bayes-", parts[1], ".csv")), stringsAsFactors = FALSE)
    x <- df[[parts[2]]]
    isCase <- df$outcome == "positive"
  }
  list(cases = x[isCase], controls = x[!isCase])
}

hypotheses <- c(twoSided = "two", greater = "plus", less = "minus")
bfIds <- c(twoSided = "logBF10", greater = "logBFplus0", less = "logBFmin0")
alphas <- c(0.025, 0.5, 0.975)

# The exact value for the marker as fitted. negated: the marker was negated before the fit, so BF+0 and BF-0 swap,
# and the quantile at alpha is minus the exact quantile at 1 - alpha under the mirrored hypothesis.
mirror <- c(twoSided = "twoSided", greater = "less", less = "greater")
exactBf <- function(marker, hypothesis, negated) {
  h <- if (negated) mirror[[hypothesis]] else hypothesis
  c(value = reference(paste(marker, bfIds[[h]], sep = ".")),
    quadErr = reference(paste(marker, "quadErr", bfIds[[h]], sep = ".")))
}
exactQuantile <- function(marker, hypothesis, alpha, negated) {
  h <- hypotheses[[if (negated) mirror[[hypothesis]] else hypothesis]]
  a <- if (negated) 1 - alpha else alpha
  sign <- if (negated) -1 else 1
  c(value = sign * reference(sprintf("%s.%s.q%s", marker, h, format(a))),
    density = reference(sprintf("%s.%s.dens%s", marker, h, format(a))),
    quadErrCdf = reference(sprintf("%s.quadErr.cdf.%s", marker, h)))
}

# Fits the marker and checks the Bayes factors and the quantiles. Returns the model, its Bayes factors and the
# counts of what was checked.
checkMarker <- function(marker, seed, negated = FALSE) {
  data <- markerData(marker)
  expect_equal(c(length(data$cases), length(data$controls)),
               c(reference(paste0(marker, ".nPositive")), reference(paste0(marker, ".nNegative"))),
               label = paste(marker, "class sizes"))
  what <- sprintf("%s%s", marker, if (negated) " (negated)" else "")
  sign <- if (negated) -1 else 1
  set.seed(seed)
  model <- fitModel(sign * data$cases, sign * data$controls, "higher", r0, samples)
  bf <- bayesFactors(model)
  counts <- c(bf = 0, quantiles = 0, flagged = 0, imprecise = 0)
  exact10 <- exactBf(marker, "twoSided", negated)[["value"]]
  mcse10 <- bf$error[["twoSided"]] / 100
  for (h in names(hypotheses)) {
    exact <- exactBf(marker, h, negated)
    veryLarge <- bfFlags(bf, h)$veryLarge
    # The very large Bayes factor note: set when the exact BF10 is clearly above 10^6, not set when it is clearly
    # below, and its text ("strong" or "unreliable") follows the exact Bayes factor of the alternative.
    if (exact10 > log(1e6) + 4 * mcse10)
      expect_true(veryLarge != "none", label = paste(what, "very large note under", h))
    if (exact10 < log(1e6) - 4 * mcse10)
      expect_identical(veryLarge, "none", label = paste(what, "very large note under", h))
    if (veryLarge != "none" && abs(exact[["value"]] - log(1e6)) > 4 * bf$error[[h]] / 100)
      expect_identical(veryLarge, if (exact[["value"]] > log(1e6)) "strong" else "unreliable",
                       label = paste(what, "very large note text under", h))
    # Above 10^6 the module makes no claim about the digits ("Bayes factor"), so the value is not gated; nor with
    # the imprecise-estimate note.
    if (veryLarge != "none")
      next
    if (bfFlags(bf, h)$imprecise) {
      counts[["imprecise"]] <- counts[["imprecise"]] + 1
      expect_lte(abs(bf$logBF[[h]] - exact[["value"]]), 8 * bf$error[[h]] / 100 + 0.1 + exact[["quadErr"]],
                 label = sprintf("%s log %s (imprecise-estimate note)", what, bfIds[[h]]))
      next
    }
    counts[["bf"]] <- counts[["bf"]] + 1
    expect_lte(abs(bf$logBF[[h]] - exact[["value"]]), 4 * bf$error[[h]] / 100 + exact[["quadErr"]],
               label = sprintf("%s log %s", what, bfIds[[h]]))
  }
  for (h in names(hypotheses)) {
    q <- quantileDelta(alphas, model$M, model$V, h)
    expect_true(all(is.finite(q)), label = sprintf("%s quantiles under %s", what, h))
    # Under H+ or H- with the side rule failing, the module shows the median and both limits with a note that they
    # rest on few effective draws on the side of the hypothesis; they are not gated.
    if (!tailRule(model$M, model$V, model$chain, q[2], "lower", h)$sideOk) {
      counts[["flagged"]] <- counts[["flagged"]] + length(alphas)
      next
    }
    for (i in seq_along(alphas)) {
      alpha <- alphas[i]
      if (alpha != 0.5 && !tailRule(model$M, model$V, model$chain, q[i], if (alpha < 0.5) "lower" else "upper", h)$ok) {
        counts[["flagged"]] <- counts[["flagged"]] + 1
        next
      }
      counts[["quantiles"]] <- counts[["quantiles"]] + 1
      exact <- exactQuantile(marker, h, alpha, negated)
      mcse <- quantileMcse(q[i], alpha, model$M, model$V, model$chain, h)
      expect_lte(abs(q[i] - exact[["value"]]), 4 * mcse + exact[["quadErrCdf"]] / exact[["density"]],
                 label = sprintf("%s quantile %g of delta under %s", what, alpha, h))
    }
  }
  list(model = model, bf = bf, counts = counts)
}

# Fits and checks every marker; returns the summed counts.
checkMarkers <- function(markers, seeds, negated = FALSE) {
  counts <- c(bf = 0, quantiles = 0, flagged = 0, imprecise = 0)
  for (k in seq_along(markers))
    counts <- counts + checkMarker(markers[k], seeds[k], negated)$counts
  counts
}

# The robustness curve at the widths of the reference: the six widths of the validation table and, for the markers
# with a full reference curve, five points of the plot's grid. Returns the number of widths checked per hypothesis.
checkRobustness <- function(marker, fit, grid = FALSE) {
  widthIds <- c("0.01", "0.1", "0.3", "1", "1.414213562", "2")
  widths <- as.numeric(widthIds)
  ids <- sprintf("%s.r%s", marker, widthIds)
  if (grid) {
    points <- c(1, 40, 134, 267, 400)
    ids <- c(ids, sprintf("%s.grid%d", marker, points))
    widths <- c(widths, vapply(points, function(j) reference(sprintf("%s.grid%d.r", marker, j)), numeric(1)))
  }
  result <- robustness(fit$model, fit$bf, widths = widths, details = TRUE)
  curve <- result$curve
  columns <- c(twoSided = "logBF10", greater = "logBFPlus", less = "logBFMinus")
  mcseColumns <- c(twoSided = "mcseLogBF10", greater = "mcseLogBFPlus", less = "mcseLogBFMinus")
  shapeColumns <- c(twoSided = "mcseShape10", greater = "mcseShapePlus", less = "mcseShapeMinus")
  flagColumns <- c(twoSided = "flagged", greater = "flaggedGreater", less = "flaggedLess")
  checked <- c(twoSided = 0, greater = 0, less = 0, shapeOnly = 0)
  for (h in names(columns)) {
    expect_true(all(is.finite(curve[[columns[[h]]]])), label = sprintf("%s robustness curve under %s", marker, h))
    # The curve is the table's Bayes factor times the mean weight, so where the table shows the very large or the
    # imprecise-estimate note for this hypothesis, the curve's level carries the same error: the robustness check
    # says so with its level flag, and the shape is gated instead of the level.
    flags <- bfFlags(fit$bf, h)
    levelNote <- flags$veryLarge != "none" || flags$imprecise
    expect_identical(result$levelUncertain[[h]], levelNote, label = sprintf("%s level flag under %s", marker, h))
    if (levelNote)
      checked[["shapeOnly"]] <- checked[["shapeOnly"]] + 1
    quadErr <- reference(paste(marker, "quadErr", bfIds[[h]], sep = "."))
    exactR0 <- reference(paste(marker, bfIds[[h]], sep = "."))
    for (i in seq_along(widths)) {
      if (curve[[flagColumns[[h]]]][i])
        next
      checked[[h]] <- checked[[h]] + 1
      exact <- reference(paste(ids[i], bfIds[[h]], sep = "."))
      if (levelNote) {
        shapeError <- (curve[[columns[[h]]]][i] - fit$bf$logBF[[h]]) - (exact - exactR0)
        expect_lte(abs(shapeError), 4 * curve[[shapeColumns[[h]]]][i] + 2 * quadErr,
                   label = sprintf("%s robustness curve, shape of log %s at r = %.4g", marker, bfIds[[h]], widths[i]))
      } else {
        expect_lte(abs(curve[[columns[[h]]]][i] - exact), 4 * curve[[mcseColumns[[h]]]][i] + quadErr,
                   label = sprintf("%s robustness curve, log %s at r = %.4g", marker, bfIds[[h]], widths[i]))
      }
    }
  }
  checked
}

# --------------------------------------------------------------------------------------------------- Bayes factors

test_that("N = 2, m = 1 and N = 20: Bayes factors and quantiles match the exact quadrature", {
  markers <- c("n2.caseAbove", "m1.case15", "n20.bfMin", "n20.bf10", "n20.bf1000", "n20split.bf3")
  counts <- checkMarkers(markers, 20261200 + seq_along(markers))
  expect_identical(counts[c("bf", "imprecise")], c(bf = 18, imprecise = 0))
  expect_gte(counts[["quantiles"]], 45)
})

test_that("Perfect separation, with and without ties: Bayes factors and the quantiles shown match the quadrature", {
  markers <- c("n20.separated", "n20split.separated", "n20.tiedSeparated")
  counts <- checkMarkers(markers, 20261210 + seq_along(markers))
  expect_identical(counts[c("bf", "imprecise")], c(bf = 3, imprecise = 6))
  expect_gte(counts[["quantiles"]], 12)
})

test_that("Tied data, including the heavy ties of the Hanley and McNeil ratings, match the exact quadrature", {
  # Hanley and McNeil: BF10 is about 2.5 x 10^12, so only the note on the Bayes factors is checked, and under H-
  # the side rule fails (P(delta < 0 | data) is about e^-33).
  markers <- c("n20.tie5bf10", "n100.tie5bf1000", "n300.tie5bf1e6", "hanleyMcNeil.rating")
  counts <- checkMarkers(markers, 20261220 + seq_along(markers))
  expect_identical(counts[c("bf", "imprecise")], c(bf = 9, imprecise = 0))
  expect_gte(counts[["quantiles"]], 24)
})

test_that("N = 100 and N = 300, equal and unequal classes, BF10 from about 0.2 to 10^6, match the exact quadrature", {
  markers <- c("n100.bfMin", "n100.bf1", "n100.bf10", "n100.bf1000", "n100.bf1e6", "n100split.bf10", "n100r14.bf10",
               "n100r14.bf1000", "n300.bf10", "n300.bf1e6", "n300split.bf10")
  counts <- checkMarkers(markers, 20261230 + seq_along(markers))
  expect_identical(counts[c("bf", "imprecise")], c(bf = 30, imprecise = 0))
  expect_gte(counts[["quantiles"]], 80)
})

test_that("The negated marker swaps BF+0 and BF-0 and mirrors the quantiles of the exact quadrature", {
  markers <- c("n20.bf10", "n20.tie5bf10", "n100r14.bf1000")
  counts <- checkMarkers(markers, 20261250 + seq_along(markers), negated = TRUE)
  expect_identical(counts[c("bf", "imprecise")], c(bf = 9, imprecise = 0))
  expect_gte(counts[["quantiles"]], 24)
})

# --------------------------------------------------------------------------------------------- Robustness curve

test_that("The robustness curve matches the exact quadrature at the widths that are not flagged", {
  gridMarkers <- c("n20.bf10", "n20split.bf3", "n100.bf10", "n100split.bf10", "n100r14.bf10", "n100r14.bf1000")
  markers <- c(gridMarkers, "n20.tie5bf10", "n100.tie5bf1000", "n100.bf1000", "n300.bf10")
  checked <- c(twoSided = 0, greater = 0, less = 0, shapeOnly = 0)
  for (k in seq_along(markers)) {
    data <- markerData(markers[k])
    set.seed(20261260 + k)
    model <- fitModel(data$cases, data$controls, "higher", r0, samples)
    fit <- list(model = model, bf = bayesFactors(model))
    checked <- checked + checkRobustness(markers[k], fit, grid = markers[k] %in% gridMarkers)
  }
  # Every width of every marker is gated: none is flagged, and no table Bayes factor here carries a note.
  expect_identical(checked, c(twoSided = 90, greater = 90, less = 90, shapeOnly = 0))
})

test_that("One-sided curve with little mass on the hypothesis's side: H- for the Hanley and McNeil ratings", {
  # P(delta < 0 | data) is about e^-33. Every width has a finite number; at r0 the curve is the table's BF-0; the
  # widths that are not flagged match the quadrature within 4 MCSE; the flags under H- follow the rule on the terms
  # x-_s(r0), which here vary over many orders of magnitude between sweeps.
  set.seed(20261280)
  data <- markerData("hanleyMcNeil.rating")
  model <- fitModel(data$cases, data$controls, "higher", r0, samples)
  fit <- list(model = model, bf = bayesFactors(model))
  # BF10 is about 2.5 x 10^12, so the very large Bayes factor note applies under every hypothesis: the robustness
  # check sets the level flag for all three, and the shape is gated at the six widths two-sided and under H+ (none
  # flagged); under H- every width but r0 is flagged.
  checked <- checkRobustness("hanleyMcNeil.rating", fit)
  expect_identical(checked, c(twoSided = 6, greater = 6, less = 0, shapeOnly = 3))
  curve <- robustness(model, fit$bf, widths = c(0.0005, 0.01, r0, 2))$curve
  expect_true(all(is.finite(curve$logBFMinus)))
  expect_equal(curve$logBFMinus[3], fit$bf$logBF[["less"]], tolerance = 1e-12)
  expect_false(curve$flaggedLess[3])
  expect_true(all(curve$flaggedLess[-3]))
})
