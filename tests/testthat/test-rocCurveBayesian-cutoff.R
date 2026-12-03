context("Bayesian ROC Curve: the cut-off table")

# Tests of the cut-off table of rocCurveBayesian (dev/interface.md, "Cut-off table (opt-in)"). Expected values come
# from places independent of the module's cut-off code:
# - bayes-cutoff-reference.csv, written by dev/validation/bayes-cutoff.R: exact Beta quantiles (qbeta) of the
#   sensitivity and specificity, and the exact quantiles of PPV, NPV, LR+, LR- and J by integration (bayes-beta.R);
# - re-implementations in this file, written from the spec: the rbeta draws in the spec's order after the seed, and
#   the Bayesian bootstrap draws of the "optimal" rows with a loop over every threshold; their type 7 (type 1 for the
#   threshold) quantiles must equal the table to 1e-12, and the MCSE and digits follow the spec's formulas;
# - the classical reference values (the thresholds the criteria choose on aSAH).

cutAnalysis <- "rocCurveBayesian"

cutOptions <- function(tests, outcome = "outcome", positiveLevel = "Poor", ...) {
  options <- jaspTools::analysisOptions(cutAnalysis)
  options$outcome       <- outcome
  options$positiveLevel <- positiveLevel
  options$tests         <- as.list(tests)
  options$setSeed       <- TRUE
  options$seed          <- 1
  options$samples       <- 250
  options$cutoffTable   <- TRUE
  changes <- list(...)
  options[names(changes)] <- changes
  options
}

runCut <- function(df, options) jaspTools::runAnalysis(cutAnalysis, df, options, quiet = TRUE)
cutFn  <- function(name) utils::getFromNamespace(name, "jaspDiagnosticAccuracy")

cutReference <- utils::read.csv(testthat::test_path("bayes-cutoff-reference.csv"), stringsAsFactors = FALSE)
cutRef <- function(id) {
  i <- match(id, cutReference$id)
  if (is.na(i)) stop("no reference value ", id)
  cutReference$value[i]
}

# A cell's number; JASP's display of an infinite value ("∞", "-∞") as Inf and -Inf.
cellNumber <- function(x) {
  v <- cellValue(x)
  if (identical(v, "∞")) return(Inf)
  if (identical(v, "-∞")) return(-Inf)
  if (identical(v, "")) return(NA_real_)
  as.numeric(v)
}

cutFootnotes <- function(el) {
  fn <- el[["footnotes"]]
  if (length(fn) == 0)
    return(data.frame(text = character(0), row = character(0), col = character(0), stringsAsFactors = FALSE))
  do.call(rbind, lapply(fn, function(f) {
    rows <- if (length(f$rows) == 0) NA_character_ else unlist(f$rows)
    cols <- if (length(f$cols) == 0) NA_character_ else unlist(f$cols)
    expand.grid(text = paste(unlist(f$text), collapse = " "), row = rows, col = cols, stringsAsFactors = FALSE)
  }))
}

statLabels <- c(threshold = "Best threshold", sensitivity = "Sensitivity", specificity = "Specificity", ppv = "PPV",
                npv = "NPV", lrPositive = "LR+", lrNegative = "LR−", youden = "Youden's J")

# The rows of one marker, by statistic label.
markerRows <- function(rows, label) {
  # The marker column is combined: every row of the marker carries its label.
  hit <- Filter(function(r) identical(r$marker, label), rows)
  stats::setNames(hit, vapply(hit, function(r) r$statistic, ""))
}

# Reference: the draws of "observed", written from the spec (the side with the smaller shape; se, then sp, then pi).
refObservedDraws <- function(TP, FN, TN, FP, a, b, prevalence, B, seed) {
  set.seed(seed)
  if (FN + b < TP + a) { fnr <- rbeta(B, FN + b, TP + a); se <- 1 - fnr } else { se <- rbeta(B, TP + a, FN + b); fnr <- 1 - se }
  if (FP + b < TN + a) { fpr <- rbeta(B, FP + b, TN + a); sp <- 1 - fpr } else { sp <- rbeta(B, TN + a, FP + b); fpr <- 1 - sp }
  pi <- if (is.null(prevalence)) rbeta(B, TP + FN + a, TN + FP + b) else rep(prevalence, B)
  list(PPV = pi * se / (pi * se + (1 - pi) * fpr), NPV = (1 - pi) * sp / ((1 - pi) * sp + pi * fnr),
       `LR+` = se / fpr, `LR−` = fnr / sp, `Youden's J` = 1 - fnr - fpr)
}

# Reference: the "optimal" draws, written from the spec: per draw rexp(n) for the controls, rexp(m) for the cases;
# every threshold (midpoints, -Inf, Inf); a rate is 1 when every value of the class is positive; the criterion with
# the outer pair as one candidate, the threshold where everyone is positive (-Inf under "higher", Inf under
# "lower"), and the lowest threshold on any other tie; then rbeta(B, m, n) for the
# sample prevalence.
refOptimalDraws <- function(cases, controls, direction, criterion, value, prevalence, B, seed) {
  m <- length(cases); n <- length(controls)
  u <- sort(unique(c(cases, controls))); t <- (c(-Inf, u) + c(u, Inf)) / 2; K <- length(t)
  pos <- function(v, tk) if (direction == "higher") v >= tk else v <= tk
  rate <- function(v, w, tk) { k <- pos(v, tk); if (all(k)) 1 else sum(w[k]) }
  set.seed(seed)
  out <- matrix(0, B, 3, dimnames = list(NULL, c("t", "se", "fpr")))
  outer <- logical(B)
  for (b in seq_len(B)) {
    e0 <- rexp(n); e1 <- rexp(m); q <- e0 / sum(e0); p <- e1 / sum(e1)
    tpr <- vapply(t, function(tk) rate(cases, p, tk), 0); fpr <- vapply(t, function(tk) rate(controls, q, tk), 0)
    nobody <- if (direction == "lower") 1 else K
    cand <- if (criterion %in% c("youden", "closestTopLeft")) setdiff(seq_len(K), nobody) else seq_len(K)
    if (criterion == "fixedSensitivity") cand <- cand[tpr[cand] >= value]
    if (criterion == "fixedSpecificity") cand <- cand[1 - fpr[cand] >= value]
    k <- switch(criterion,
      youden = cand[which.max(tpr[cand] - fpr[cand])],
      closestTopLeft = cand[which.min((1 - tpr[cand])^2 + fpr[cand]^2)],
      fixedSensitivity = { e <- cand[fpr[cand] == min(fpr[cand])]; e[which.max(tpr[e])] },
      fixedSpecificity = { e <- cand[tpr[cand] == max(tpr[cand])]; e[which.min(fpr[e])] })
    out[b, ] <- c(t[k], tpr[k], fpr[k]); outer[b] <- k == 1 || k == K
  }
  pi <- if (is.null(prevalence)) rbeta(B, m, n) else rep(prevalence, B)
  se <- out[, "se"]; fpr <- out[, "fpr"]; sp <- 1 - fpr; fnr <- 1 - se
  list(draws = list(`Best threshold` = out[, "t"], Sensitivity = se, Specificity = sp,
                    PPV = pi * se / (pi * se + (1 - pi) * fpr), NPV = (1 - pi) * sp / ((1 - pi) * sp + pi * fnr),
                    `LR+` = se / fpr, `LR−` = fnr / sp, `Youden's J` = se - fpr),
       outer = mean(outer))
}

# The spec's quantile MCSE of independent draws and the digits rule ("Monte Carlo error and digits").
refMcse <- function(x, alpha) {
  h <- sqrt(alpha * (1 - alpha) / length(x))
  q <- quantile(x, pmin(1, pmax(0, c(alpha - 1.96 * h, alpha + 1.96 * h))), type = 7, names = FALSE)
  (q[2] - q[1]) / (2 * 1.96)
}
refDigits <- function(mcse) if (mcse == 0) 3 else max(0, min(3, floor(-log10(2 * mcse))))

# Checks the median and limits of a draw-based row against the reference draws: the value (type 7), the digits
# from the MCSE and, with monteCarloError, the mcse cell (the largest finite MCSE).
expectDrawRow <- function(row, x, ciLevel, label, mcseOn = FALSE) {
  alpha <- c(median = 0.5, lower = (1 - ciLevel) / 2, upper = (1 + ciLevel) / 2)
  mcse <- numeric(0)
  for (side in names(alpha)) {
    v <- quantile(x, alpha[[side]], type = 7, names = FALSE)
    expect_equal(cellNumber(row[[side]]), v, tolerance = 1e-12, label = paste(label, side))
    s <- refMcse(x, alpha[[side]])
    if (is.finite(v)) {
      # PPV and NPV in significant figures, as the classical table (decision of 2026-12-03); the others by the digits rule.
      format <- if (identical(row$statistic, "PPV") || identical(row$statistic, "NPV")) "sf:4;dp:3" else
        sprintf("dp:%d", as.integer(refDigits(s)))
      expect_identical(row[[side]][["format"]], format, label = paste(label, side, "digits"))
      if (is.finite(s)) mcse <- c(mcse, s)
    }
  }
  if (mcseOn)
    expect_equal(as.numeric(row$mcse), max(mcse), tolerance = 1e-12, label = paste(label, "mcse"))
}

# --------------------------------------------------------------------------------------------- default
test_that("Default output is unchanged: no cut-off table, and the AUC table does not depend on the cut-off options", {
  df <- asahData()
  base <- cutOptions(c("s100b", "ndka"), cutoffTable = FALSE)
  r0 <- runCut(df, base)
  expectNoError(r0)
  expect_null(findElement(r0$results, "cutoffTable"))
  defaults <- jaspTools::analysisOptions(cutAnalysis)
  expect_false(defaults$cutoffTable)
  expect_identical(defaults$cutoffPosterior, "observed")
  expect_identical(defaults$cutoffCriterion, "youden")
  expect_identical(defaults$prevalence, "sample")
  expect_equal(c(defaults$priorA, defaults$priorB, defaults$prevalenceValue), c(1, 1, 0.1))
  # With the table on (and under "optimal"), the AUC table shows the same numbers.
  for (est in c("observed", "optimal")) {
    r1 <- runCut(df, cutOptions(c("s100b", "ndka"), cutoffPosterior = est))
    expectNoError(r1)
    expect_identical(getRows(r1, "aucTable"), getRows(r0, "aucTable"), label = est)
  }
})

# ------------------------------------------------------------------------------------------- "observed"
test_that("observed, aSAH s100b at Youden: exact sensitivity and specificity, drawn statistics, notes and columns", {
  df <- asahData()
  for (prev in list("sample", 0.1)) {
    opts <- cutOptions(c("s100b", "ndka"), samples = 2500, monteCarloError = TRUE)
    if (is.numeric(prev)) { opts$prevalence <- "custom"; opts$prevalenceValue <- prev }
    res <- runCut(df, opts)
    expectNoError(res)
    el <- getTableElement(res, "cutoffTable")
    expect_identical(el$title, "Posterior Summary at the Cut-off")
    fields <- el$schema$fields
    expect_identical(vapply(fields, `[[`, "", "name"),
                     c("marker", "criterion", "threshold", "statistic", "median", "lower", "upper", "mcse"))
    expect_identical(vapply(fields, `[[`, "", "title"),
                     c("Marker", "Criterion", "Threshold", "Statistic", "Median", "Lower", "Upper", "MCSE"))
    expect_identical(fields[[6]]$overTitle, "95% Credible Interval")
    rows <- markerRows(el$data, "s100b")
    expect_identical(names(rows), unname(statLabels[-1]))
    # The threshold the classical Youden criterion chooses on aSAH s100b (dev/validation/reference-values.csv).
    expect_equal(cellNumber(rows[[1]]$threshold), 0.205, tolerance = 1e-12)
    expect_identical(rows[[1]]$criterion, "Youden")
    # Exact Beta(TP + 1, FN + 1) and Beta(TN + 1, FP + 1) quantiles (TP 26, FN 15, TN 58, FP 14): qbeta reference.
    for (st in c("se", "sp")) {
      row <- rows[[if (st == "se") "Sensitivity" else "Specificity"]]
      for (side in c("median", "lower", "upper")) {
        expect_equal(cellNumber(row[[side]]), cutRef(sprintf("s100bYouden.a1.b1.%s.l0.95.%s", st, side)), tolerance = 1e-12)
        expect_identical(row[[side]][["format"]], "sf:4;dp:3")
      }
      expect_identical(row$mcse, "")
    }
    # Draws: the re-implemented rbeta order after the seed (seed 1, B = 10,000).
    ref <- refObservedDraws(26, 15, 58, 14, 1, 1, if (is.numeric(prev)) prev else NULL, 10000, 1)
    for (st in names(ref))
      expectDrawRow(rows[[st]], ref[[st]], 0.95, paste("s100b", prev, st), mcseOn = TRUE)
    # Against the exact quantiles by integration: within 4 MCSE of the row.
    ptag <- if (is.numeric(prev)) "prev0.1" else "prevSample"
    exactStats <- c(PPV = "PPV", NPV = "NPV", `LR+` = "LRplus", `LR−` = "LRminus", `Youden's J` = "J")
    if (!is.numeric(prev)) exactStats <- exactStats[1:2]
    for (st in names(exactStats)) for (side in c("median", "lower", "upper")) {
      exact <- cutRef(sprintf("s100bYouden.a1.b1.%s.%s.%s", ptag, exactStats[[st]], side))
      expect_lte(abs(cellNumber(rows[[st]][[side]]) - exact), 4 * as.numeric(rows[[st]]$mcse),
                 label = paste(st, side, "against the exact quantile"))
    }
    # The ndka block has its own seed: the same reference draws for its counts at its threshold.
    ndka <- markerRows(el$data, "ndka")
    expect_equal(cellNumber(ndka[[1]]$threshold), 11.08, tolerance = 1e-12)
    notes <- cutFootnotes(el)
    general <- notes$text[is.na(notes$row)]
    expected <- "The threshold was chosen on these data, so its accuracy in new data is likely to be lower."
    if (is.numeric(prev)) expected <- c(expected, "PPV and NPV use a prevalence of 0.1.")
    expect_setequal(general, expected)
    expect_equal(sum(!is.na(notes$row)), 0)
  }
})

test_that("observed: a typed threshold, the direction, a Jeffreys prior, and equally good thresholds", {
  df <- asahData()
  # A typed threshold: no data-chosen note, and cutoffPosterior = "optimal" is not used.
  res <- runCut(df, cutOptions("s100b", cutoffCriterion = "threshold", thresholdValue = 0.3, cutoffPosterior = "optimal",
                               priorA = 0.5, priorB = 0.5, direction = "lower"))
  expectNoError(res)
  el <- getTableElement(res, "cutoffTable")
  expect_true("threshold" %in% vapply(el$schema$fields, `[[`, "", "name"))
  rows <- markerRows(el$data, "s100b")
  expect_identical(names(rows), unname(statLabels[-1]))
  expect_equal(cellNumber(rows[[1]]$threshold), 0.3)
  expect_identical(rows[[1]]$criterion, "Threshold")
  x <- df$s100b; cases <- x[df$outcome == "Poor"]; controls <- x[df$outcome == "Good"]
  TP <- sum(cases <= 0.3); FN <- length(cases) - TP; TN <- sum(controls > 0.3); FP <- length(controls) - TN
  for (side in c("median", "lower", "upper")) {
    a <- c(median = 0.5, lower = 0.025, upper = 0.975)[[side]]
    expect_equal(cellNumber(rows$Sensitivity[[side]]), qbeta(a, TP + 0.5, FN + 0.5), tolerance = 1e-12)
    expect_equal(cellNumber(rows$Specificity[[side]]), qbeta(a, TN + 0.5, FP + 0.5), tolerance = 1e-12)
  }
  ref <- refObservedDraws(TP, FN, TN, FP, 0.5, 0.5, NULL, 1000, 1)
  for (st in names(ref)) expectDrawRow(rows[[st]], ref[[st]], 0.95, paste("typed", st))
  expect_length(cutFootnotes(el)$text, 0)

  # Two thresholds equally good under Youden: one block each, with the classical note on the marker.
  tie <- data.frame(outcome = factor(c("Good", "Poor", "Good", "Poor"), levels = c("Good", "Poor")), m = c(1, 2, 3, 4))
  res <- runCut(tie, cutOptions("m"))
  expectNoError(res)
  el <- getTableElement(res, "cutoffTable")
  rows <- Filter(function(r) identical(r$marker, "m"), el$data)
  expect_length(rows, 14)
  # The threshold shows on the first row of each block only.
  shown <- vapply(rows, function(r) cellNumber(r$threshold), 0)
  expect_equal(shown[c(1, 8)], c(1.5, 3.5))
  expect_true(all(is.na(shown[-c(1, 8)])))
  notes <- cutFootnotes(el)
  expect_true("m: 2 thresholds are equally good under this criterion. Each has its own row." %in% notes$text[notes$row %in% "m"])
  # Each block draws after its own seed: the second block has the reference draws of its counts at seed 1.
  second <- rows[8:14]
  ref <- refObservedDraws(1, 1, 2, 0, 1, 1, NULL, 1000, 1)
  for (k in 3:7) expectDrawRow(second[[k]], ref[[second[[k]]$statistic]], 0.95, paste("tie block 2", second[[k]]$statistic))
})

# -------------------------------------------------------------------------------------------- "optimal"
test_that("optimal, aSAH: the Bayesian bootstrap rows against a loop over every threshold, notes and columns", {
  df <- asahData()
  for (criterion in c("youden", "closestTopLeft", "fixedSensitivity", "fixedSpecificity")) {
    res <- runCut(df, cutOptions(c("s100b", "ndka"), cutoffPosterior = "optimal", cutoffCriterion = criterion,
                                 fixedSensitivityValue = 0.8, fixedSpecificityValue = 0.7, monteCarloError = TRUE,
                                 prevalence = if (criterion == "closestTopLeft") "custom" else "sample", prevalenceValue = 0.2))
    expectNoError(res)
    el <- getTableElement(res, "cutoffTable")
    expect_identical(vapply(el$schema$fields, `[[`, "", "name"),
                     c("marker", "criterion", "statistic", "median", "lower", "upper", "mcse"))
    notes <- cutFootnotes(el)
    for (marker in c("s100b", "ndka")) {
      cases <- df[[marker]][df$outcome == "Poor"]; controls <- df[[marker]][df$outcome == "Good"]
      value <- switch(criterion, fixedSensitivity = 0.8, fixedSpecificity = 0.7, NA)
      ref <- refOptimalDraws(cases, controls, "higher", criterion, value, if (criterion == "closestTopLeft") 0.2 else NULL, 1000, 1)
      rows <- markerRows(el$data, marker)
      expect_identical(names(rows), unname(statLabels))
      # The best threshold: type 1 quantiles, the MCSE of the probability at each, the largest.
      thr <- ref$draws[["Best threshold"]]
      alpha <- c(median = 0.5, lower = 0.025, upper = 0.975)
      vals <- quantile(thr, alpha, type = 1, names = FALSE)
      for (k in 1:3) expect_equal(cellNumber(rows[[1]][[names(alpha)[k]]]), vals[k], tolerance = 1e-12)
      P <- vapply(vals, function(v) mean(thr <= v), 0)
      expect_equal(as.numeric(rows[[1]]$mcse), max(sqrt(P * (1 - P) / 1000)), tolerance = 1e-12)
      for (st in names(ref$draws)[-1]) {
        x <- ref$draws[[st]]
        if (all(is.nan(x))) {
          for (side in names(alpha)) expect_true(isEmptyCell(cellValue(rows[[st]][[side]])), label = paste(marker, st, side))
          expect_true(sprintf("%s: %s is undefined (0 / 0) in every draw.", marker, st) %in% notes$text)
        } else if (anyNA(x)) {
          # Undefined draws are left out: the summary and its MCSE use the defined draws only.
          expectDrawRow(rows[[st]], x[!is.nan(x)], 0.95, paste(criterion, marker, st, "defined draws"), mcseOn = TRUE)
          share <- trimws(formatC(100 * mean(is.nan(x)), digits = 3, format = "fg"))
          expect_true(sprintf("%s: %s is undefined (0 / 0) in %s%% of the draws; the summary uses the other draws.",
                              marker, st, share) %in% notes$text)
        } else {
          expectDrawRow(rows[[st]], x, 0.95, paste(criterion, marker, st), mcseOn = TRUE)
          if (any(is.infinite(quantile(x, alpha, type = 7))))
            expect_true(sprintf("%s: the upper limit of %s is infinite.", marker, st) %in% notes$text)
        }
      }
      if (ref$outer > 0)
        expect_true(sprintf("%s: %s%% of the draws chose an outer threshold (everyone or nobody positive).", marker,
                            trimws(formatC(100 * ref$outer, digits = 3, format = "fg"))) %in% notes$text)
    }
    # The always-shown "optimal" note with the threshold chosen on these data (classical values for aSAH).
    if (criterion == "youden") {
      expect_true("Best threshold in the population, re-chosen in each draw. On these data the criterion chooses 0.205." %in% notes$text[notes$row %in% "s100b"])
      expect_true("Best threshold in the population, re-chosen in each draw. On these data the criterion chooses 11.08." %in% notes$text[notes$row %in% "ndka"])
    }
    expect_false(any(grepl("chosen on these data, so its accuracy", notes$text)))
    expect_false(any(grepl("equally good thresholds; the lowest", notes$text)))
  }
})

test_that("optimal: the outer-threshold rule on an inverted marker, and the direction lower", {
  inv <- data.frame(outcome = factor(rep(c("Poor", "Good"), c(10, 20)), levels = c("Good", "Poor")), x = 1:30)
  res <- runCut(inv, cutOptions("x", cutoffPosterior = "optimal"))
  expectNoError(res)
  el <- getTableElement(res, "cutoffTable")
  rows <- markerRows(el$data, "x")
  # Every draw takes the outer pair as -Inf (everyone positive): the threshold shows as -∞, se 1, sp 0, J 0.
  for (side in c("median", "lower", "upper")) {
    expect_identical(cellNumber(rows[["Best threshold"]][[side]]), -Inf)
    expect_equal(cellNumber(rows$Sensitivity[[side]]), 1)
    expect_equal(cellNumber(rows$Specificity[[side]]), 0)
    expect_equal(cellNumber(rows[["Youden's J"]][[side]]), 0)
    expect_true(isEmptyCell(cellValue(rows$NPV[[side]])))
    expect_true(isEmptyCell(cellValue(rows[["LR−"]][[side]])))
  }
  notes <- cutFootnotes(el)$text
  expect_true("x: 100% of the draws chose an outer threshold (everyone or nobody positive)." %in% notes)
  expect_true("x: NPV is undefined (0 / 0) in every draw." %in% notes)
  expect_true("x: LR− is undefined (0 / 0) in every draw." %in% notes)
  expect_false(any(grepl("equally good", notes)))
  expect_true("Best threshold in the population, re-chosen in each draw. On these data the criterion chooses -∞ and ∞." %in% notes)

  # The reflected marker with the direction flipped gives the same table, with the outer pair shown as ∞
  # (everyone positive under "lower").
  inv$y <- -inv$x
  res2 <- runCut(inv, cutOptions("y", cutoffPosterior = "optimal", direction = "lower"))
  expectNoError(res2)
  el2 <- getTableElement(res2, "cutoffTable")
  rows2 <- markerRows(el2$data, "y")
  for (side in c("median", "lower", "upper")) {
    expect_identical(cellNumber(rows2[["Best threshold"]][[side]]), Inf)
    for (st in names(rows)[-1])
      expect_identical(cellValue(rows2[[st]][[side]]), cellValue(rows[[st]][[side]]), label = paste("reflected", st, side))
  }
  notes2 <- cutFootnotes(el2)$text
  expect_true("y: 100% of the draws chose an outer threshold (everyone or nobody positive)." %in% notes2)
  expect_true("y: NPV is undefined (0 / 0) in every draw." %in% notes2)

  # Direction lower on aSAH ndka: the loop reference with the lower rule.
  df <- asahData()
  res <- runCut(df, cutOptions("ndka", cutoffPosterior = "optimal", direction = "lower"))
  rows <- markerRows(getTableElement(res, "cutoffTable")$data, "ndka")
  ref <- refOptimalDraws(df$ndka[df$outcome == "Poor"], df$ndka[df$outcome == "Good"], "lower", "youden", NA, NULL, 1000, 1)
  expect_equal(cellNumber(rows[[1]]$median), quantile(ref$draws[[1]], 0.5, type = 1, names = FALSE), tolerance = 1e-12)
  for (st in c("Sensitivity", "Specificity", "Youden's J"))
    expectDrawRow(rows[[st]], ref$draws[[st]], 0.95, paste("lower", st))
})

# ------------------------------------------------------------------------------------------- edge cases
test_that("Edge cases: perfect separation, one case, a constant marker, an empty class, small priors", {
  sep <- data.frame(outcome = factor(rep(c("Poor", "Good"), c(10, 5)), levels = c("Good", "Poor")),
                    sep = c(11:20, 1:5), one = c(3, rep(NA, 9), 1, 2, 4, 5, 6), const = 7, code = c(rep(NA, 10), 1:5))
  # observed: Beta(m + a, b) and Beta(n + a, b), limits below 1.
  res <- runCut(sep, cutOptions(c("sep", "one", "const", "code"), monteCarloError = TRUE))
  expectNoError(res)
  el <- getTableElement(res, "cutoffTable")
  rows <- markerRows(el$data, "sep")
  expect_equal(cellNumber(rows$Sensitivity$upper), qbeta(0.975, 11, 1), tolerance = 1e-12)
  expect_equal(cellNumber(rows$Specificity$lower), qbeta(0.025, 6, 1), tolerance = 1e-12)
  expect_true(all(is.finite(vapply(rows, function(r) cellNumber(r$upper), 0))))
  # One case (row 1 is the only complete case of "one"): allowed, proper Beta posteriors.
  one <- markerRows(el$data, "one")
  expect_equal(cellNumber(one$Sensitivity$median), qbeta(0.5, 1 + 1, 0 + 1), tolerance = 1e-12)
  # A constant marker and a marker with no case: one empty row with the classical note on the marker.
  notes <- cutFootnotes(el)
  for (marker in c("const", "code")) {
    r <- Filter(function(x) identical(x$marker, marker), el$data)
    expect_length(r, 1)
    expect_true(isEmptyCell(cellValue(r[[1]]$median)))
    expect_identical(r[[1]]$statistic, "")
  }
  expect_true("No ROC curve for const: the marker is constant." %in% notes$text[notes$row %in% "const"])
  expect_true("No ROC curve for code: it needs at least one complete case in each class." %in% notes$text[notes$row %in% "code"])

  # optimal: the separating threshold in every draw, se = sp = 1, LR+ infinite with its note.
  res <- runCut(sep, cutOptions(c("sep", "one"), cutoffPosterior = "optimal"))
  expectNoError(res)
  el <- getTableElement(res, "cutoffTable")
  rows <- markerRows(el$data, "sep")
  for (side in c("median", "lower", "upper")) {
    expect_equal(cellNumber(rows[["Best threshold"]][[side]]), 8)
    expect_equal(cellNumber(rows$Sensitivity[[side]]), 1)
    expect_equal(cellNumber(rows$Specificity[[side]]), 1)
    expect_identical(cellNumber(rows[["LR+"]][[side]]), Inf)
  }
  expect_true("sep: the upper limit of LR+ is infinite." %in% cutFootnotes(el)$text)
  # One case: its side of each proportion is 0 or 1 in every draw.
  one <- markerRows(el$data, "one")
  expect_true(cellNumber(one$Sensitivity$median) %in% c(0, 1))

  # a = b = 0.1 with empty cells (the separated marker): every number shown, no undefined draw.
  res <- runCut(sep, cutOptions("sep", priorA = 0.1, priorB = 0.1))
  expectNoError(res)
  rows <- markerRows(getTableElement(res, "cutoffTable")$data, "sep")
  for (r in rows) for (side in c("median", "lower", "upper")) expect_false(is.na(cellNumber(r[[side]])))
})

test_that("Too few draws beyond a limit: at a 99.9% level from 1,000 draws the limits are shown with the note", {
  df <- asahData()
  for (est in c("observed", "optimal")) {
    res <- runCut(df, cutOptions("s100b", ciLevel = 0.999, cutoffPosterior = est, monteCarloError = TRUE))
    expectNoError(res)
    el <- getTableElement(res, "cutoffTable")
    expect_identical(el$schema$fields[[if (est == "observed") 6 else 5]]$overTitle, "99.9% Credible Interval")
    rows <- markerRows(el$data, "s100b")
    for (r in rows) for (side in c("lower", "upper")) expect_false(isEmptyCell(cellValue(r[[side]])))
    which <- if (est == "observed") "PPV, NPV, LR+, LR− and Youden's J" else
      "Best threshold, Sensitivity, Specificity, PPV, NPV, LR+, LR− and Youden's J"
    notes <- cutFootnotes(el)$text
    for (side in c("lower", "upper"))
      expect_true(sprintf("s100b: the %s limit of %s rests on few draws beyond it, so it and its MCSE may be imprecise. Increase the number of samples.",
                          side, which) %in% notes, label = paste(est, side))
  }
  # At 95% from 1,000 draws (25 beyond each limit) there is no such note.
  res <- runCut(df, cutOptions("s100b"))
  expect_false(any(grepl("rests on few draws", cutFootnotes(getTableElement(res, "cutoffTable"))$text)))
})

# ------------------------------------------------------------------------------------------ options, states
# A value outside its range is stopped twice over, as in the classical tests: the form (min, max and inclusive in
# inst/qml/RocCurveBayesian.qml) rejects it before the analysis runs, with its own error naming the option (jaspTools
# sends the options through the form since jaspTools#91). Options from a saved file or from R can still reach the
# analysis, so .rocBayesCheckCutoffOptions() stops it with the module's message, which is tested directly.
expectCutRangeError <- function(df, options, message, option) {
  err <- tryCatch(cutFn(".rocBayesCheckCutoffOptions")(options), validationError = function(e) e)
  expect_true(inherits(err, "validationError"), label = paste(option, "module check"))
  expect_match(conditionMessage(err), message, label = paste(option, "module message"))
  results <- tryCatch(runCut(df, options), error = function(e) e)
  if (inherits(results, "error"))
    expect_match(conditionMessage(results), paste0("Error when parsing options: ", option, ": "), fixed = TRUE,
                 label = paste(option, "form error"))
  else
    expectValidationError(results, message)
}

# A value the chosen output does not use is not checked by the module. The form may still reject it, with its own
# error for this option; otherwise the analysis runs.
expectCutNotChecked <- function(df, options, option) {
  expect_silent(cutFn(".rocBayesCheckCutoffOptions")(options))
  results <- tryCatch(runCut(df, options), error = function(e) e)
  if (inherits(results, "error"))
    expect_match(conditionMessage(results), paste0("Error when parsing options: ", option, ": "), fixed = TRUE)
  else
    expectNoError(results)
}

test_that("Option range errors, only for the options in use", {
  df <- asahData()
  expectCutRangeError(df, cutOptions("s100b", priorA = 0.05), "Beta prior parameters a and b must be from 0.1 to 10,000", "priorA")
  expectCutRangeError(df, cutOptions("s100b", priorB = 20000), "Beta prior parameters a and b must be from 0.1 to 10,000", "priorB")
  # Under "optimal" the prior is not used, so it is not checked; with a typed threshold it is.
  expectCutNotChecked(df, cutOptions("s100b", priorA = 0.05, cutoffPosterior = "optimal"), "priorA")
  expectCutRangeError(df, cutOptions("s100b", priorA = 0.05, cutoffPosterior = "optimal", cutoffCriterion = "threshold"),
                      "Beta prior", "priorA")
  expectCutRangeError(df, cutOptions("s100b", prevalence = "custom", prevalenceValue = 0), "custom prevalence", "prevalenceValue")
  expectCutNotChecked(df, cutOptions("s100b", prevalenceValue = 0), "prevalenceValue")
  expectCutRangeError(df, cutOptions("s100b", cutoffCriterion = "fixedSensitivity", fixedSensitivityValue = 1),
                      "fixed sensitivity", "fixedSensitivityValue")
  # With the table off nothing of it is checked by the module.
  options <- cutOptions("s100b", cutoffTable = FALSE, priorA = 0.05, prevalence = "custom", prevalenceValue = 0)
  expect_silent(cutFn(".rocBayesCheckCutoffOptions")(options))
  results <- tryCatch(runCut(df, options), error = function(e) e)
  if (inherits(results, "error"))
    expect_match(conditionMessage(results), "Error when parsing options: (priorA|prevalenceValue): ")
  else
    expectNoError(results)
})

test_that("States: the draws do not depend on the level, monteCarloError or the prior width", {
  deps <- utils::getFromNamespace(".rocBayesCutoffStateDependencies", "jaspDiagnosticAccuracy")
  base <- list(cutoffCriterion = "youden", cutoffPosterior = "observed", prevalence = "sample", setSeed = FALSE)
  d <- deps(base)
  expect_false(any(c("ciLevel", "monteCarloError", "priorWidth", "alternative", "bayesFactorType", "seed",
                     "fixedSensitivityValue", "prevalenceValue") %in% d))
  expect_true(all(c("outcome", "positiveLevel", "tests", "direction", "samples", "setSeed", "cutoffCriterion",
                    "cutoffPosterior", "priorA", "priorB", "prevalence") %in% d))
  d <- deps(modifyList(base, list(cutoffPosterior = "optimal", prevalence = "custom", setSeed = TRUE,
                                  cutoffCriterion = "fixedSpecificity")))
  expect_false(any(c("priorA", "priorB") %in% d))
  expect_true(all(c("seed", "prevalenceValue", "fixedSpecificityValue") %in% d))
  # A typed threshold is handled as "observed": the prior is used.
  d <- deps(modifyList(base, list(cutoffPosterior = "optimal", cutoffCriterion = "threshold")))
  expect_true(all(c("priorA", "priorB", "thresholdValue") %in% d))

  # Same seed, same numbers whether the level changes or not: the 95% cells equal those of a fresh run.
  df <- asahData()
  r1 <- runCut(df, cutOptions("s100b", cutoffPosterior = "optimal"))
  r2 <- runCut(df, cutOptions("s100b", cutoffPosterior = "optimal", priorWidth = 1.2, alternative = "greater"))
  expect_identical(getRows(r1, "cutoffTable"), getRows(r2, "cutoffTable"))
})

test_that("Decoded names with trap column names", {
  df <- asahData()
  # No column "x.scale" beside "x" here: that pair is in the skipped test below. The names still overlap the
  # letters of encoded column names.
  trap <- data.frame(outcome = df$outcome, m = df$s100b, n = df$ndka, x = df$s100b, xx = df$ndka)
  res <- runCut(trap, cutOptions(c("m", "n", "x"), cutoffPosterior = "optimal", ciLevel = 0.999))
  expectNoError(res)
  el <- getTableElement(res, "cutoffTable")
  expect_setequal(unique(vapply(el$data, `[[`, "", "marker")), c("m", "n", "x"))
  notes <- cutFootnotes(el)
  expect_true(all(grepl("^(m|n|x): |^Best threshold", notes$text)))
  expect_true(all(notes$row[!is.na(notes$row)] %in% c("m", "n", "x")))
})

test_that("Decoded names: a column x beside a column x.scale", {
  # A bug in JASP's column encoder, not in this module: ColumnEncoder::buildMint (jasp-desktop
  # Common/columnencoder.cpp, at fab9a328b) gives a data column x the qualified names x.scale, x.ordinal and
  # x.nominal, and a real column named x.scale then takes over the name x.scale. So the analysis reads the column
  # x.scale where x used as scale was meant, and the output names it "x.scale". The tests send the options
  # through JASP's encoder since jaspTools#91, so this pair cannot pass until JASP fixes it.
  skip("JASP bug: ColumnEncoder::buildMint lets a real column x.scale overwrite the qualified name of column x used as scale")
  df <- asahData()
  trap <- data.frame(outcome = df$outcome, x = df$s100b, x.scale = df$ndka)
  res <- runCut(trap, cutOptions("x", cutoffPosterior = "optimal"))
  expectNoError(res)
  el <- getTableElement(res, "cutoffTable")
  expect_setequal(unique(vapply(el$data, `[[`, "", "marker")), "x")
  ref <- runCut(data.frame(outcome = df$outcome, x = df$s100b), cutOptions("x", cutoffPosterior = "optimal"))
  expect_identical(getRows(res, "cutoffTable"), getRows(ref, "cutoffTable"))
})

test_that("A note text shared by two markers keeps both markers (footnotes are keyed on their text)", {
  # Two ordinal markers whose data-chosen thresholds print the same (found in review).
  set.seed(2); n <- 60
  df <- data.frame(outcome = factor(rep(c("Poor", "Good"), each = n / 2), levels = c("Good", "Poor")))
  df$r1 <- c(sample(2:5, n / 2, TRUE), sample(1:4, n / 2, TRUE))
  df$r2 <- df$r1; df$r2[1] <- 5
  res <- runCut(df, cutOptions(c("r1", "r2"), cutoffPosterior = "optimal"))
  expectNoError(res)
  notes <- cutFootnotes(getTableElement(res, "cutoffTable"))
  best <- notes[grepl("^Best threshold in the population", notes$text), ]
  expect_length(unique(best$text), 1)
  expect_setequal(best$row, c("r1", "r2"))
})


test_that("A limit on the edge of a point mass gets the note; ordinary limits do not", {
  df <- asahData()
  massText <- function(marker, side, stats)
    sprintf("%s: the %s limit of the 95%% credible interval of %s lies at a value that many draws share exactly, so it may change between runs more than its Monte Carlo error suggests.",
            marker, side, stats)
  # aSAH s100b under "optimal": about 2.5% of the draws choose a threshold above every control, where the
  # specificity and PPV are exactly 1 and LR+ is infinite, so the 97.5% limits lie on the edge of that point mass.
  res <- runCut(df, cutOptions(c("s100b", "ndka"), cutoffPosterior = "optimal", samples = 2500))
  expectNoError(res)
  notes <- cutFootnotes(getTableElement(res, "cutoffTable"))
  hit <- notes[grepl("many draws share exactly", notes$text), ]
  expect_true(any(grepl("^s100b: the upper limit of the 95% credible interval of .*Specificity", hit$text)))
  expect_true(all(hit$row %in% "s100b"))
  expect_true(all(hit$col %in% "marker"))
  # The reference draws: the share of draws with specificity exactly 1 lies within 1.96 h of 2.5%.
  ref <- refOptimalDraws(df$s100b[df$outcome == "Poor"], df$s100b[df$outcome == "Good"], "higher", "youden", NA, NULL, 10000, 1)
  expect_lte(abs(mean(ref$draws$Specificity < 1) - 0.975), 1.96 * sqrt(0.975 * 0.025 / 10000))
  # Ordinary limits: "observed" (continuous Beta draws), and a statistic equal in every draw (perfect separation).
  res <- runCut(df, cutOptions(c("s100b", "ndka"), samples = 2500))
  expect_false(any(grepl("many draws share exactly", cutFootnotes(getTableElement(res, "cutoffTable"))$text)))
  sep <- data.frame(outcome = factor(rep(c("Poor", "Good"), c(10, 5)), levels = c("Good", "Poor")), sep = c(11:20, 1:5))
  res <- runCut(sep, cutOptions("sep", cutoffPosterior = "optimal"))
  expect_false(any(grepl("many draws share exactly", cutFootnotes(getTableElement(res, "cutoffTable"))$text)))
})

test_that("PPV and NPV use significant figures, so a tiny PPV at a prevalence of 1e-6 is not shown as 0.000", {
  df <- asahData()
  res <- runCut(df, cutOptions("s100b", prevalence = "custom", prevalenceValue = 1e-6, monteCarloError = TRUE))
  expectNoError(res)
  rows <- markerRows(getTableElement(res, "cutoffTable")$data, "s100b")
  ref <- refObservedDraws(26, 15, 58, 14, 1, 1, 1e-6, 1000, 1)
  for (st in c("PPV", "NPV")) for (side in c("median", "lower", "upper")) {
    a <- c(median = 0.5, lower = 0.025, upper = 0.975)[[side]]
    expect_identical(rows[[st]][[side]][["format"]], "sf:4;dp:3", label = paste(st, side))
    expect_equal(cellNumber(rows[[st]][[side]]), quantile(ref[[st]], a, type = 7, names = FALSE), tolerance = 1e-12)
  }
  expect_lt(cellNumber(rows$PPV$median), 1e-5)
  expect_gt(cellNumber(rows$PPV$median), 0)
  # The MCSE cell keeps the largest MCSE of the row, as for every draw-based row.
  mcse <- vapply(c(0.5, 0.025, 0.975), function(a) refMcse(ref$PPV, a), 0)
  expect_equal(as.numeric(rows$PPV$mcse), max(mcse), tolerance = 1e-12)
  # The other draw-based rows keep the digits rule.
  expect_match(rows[["LR+"]]$median[["format"]], "^dp:[0-3]$")
})

