context("Bayesian ROC Curve: the Bayesian bootstrap and the paired comparison")

# Tests of the opt-in Bayesian bootstrap table and paired comparison of rocCurveBayesian (dev/interface.md,
# "Nonparametric AUC posterior: the Bayesian bootstrap (opt-in)" and "Paired comparison (opt-in)").
#
# Expected values never come from the analysis's own output:
# - bayes-bootstrap-reference.csv, written by dev/validation/bayes-bootstrap-module.R without the module's code:
#   the closed form of dev/validation/bayes-bootstrap.R for the mean and SD, per-draw loops over the m x n kernel in
#   the spec's RNG order after the same seed for the limits, P(D > 0) and the MCSEs, delong.R for the paired mean;
# - closed forms in this file (one case: Beta(k, n - k); perfect separation: every draw 1);
# - the spec's note texts.

bbFn <- function(name) utils::getFromNamespace(name, "jaspDiagnosticAccuracy")

bbOptions <- function(tests, outcome = "outcome", positiveLevel = "Poor", ...) {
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

runBb <- function(df, options) jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)

bbReference <- utils::read.csv(testthat::test_path("bayes-bootstrap-reference.csv"), stringsAsFactors = FALSE)
bbRef <- function(id) {
  i <- match(id, bbReference$id)
  if (is.na(i))
    stop("no reference value ", id)
  bbReference$value[i]
}

bbFootnotes <- function(el) {
  fn <- el[["footnotes"]]
  if (length(fn) == 0)
    return(data.frame(text = character(0), col = character(0), row = character(0), stringsAsFactors = FALSE))
  do.call(rbind, lapply(fn, function(f) {
    cols <- if (length(f$cols) == 0) NA_character_ else unlist(f$cols)
    rows <- if (length(f$rows) == 0) NA_character_ else unlist(f$rows)
    expand.grid(text = paste(unlist(f$text), collapse = " "), col = cols, row = rows, stringsAsFactors = FALSE)
  }))
}
bbRowNotes <- function(notes, row) sort(unique(notes$text[!is.na(notes$row) & notes$row == row]))
bbGeneralNotes <- function(notes) notes$text[is.na(notes$row)]

# The decimals of "Monte Carlo error and digits": d = max(0, min(3, floor(-log10(2 x MCSE)))), 3 for an MCSE of 0.
bbDigits <- function(mcse) if (mcse == 0) 3 else max(0, min(3, floor(-log10(2 * mcse))))
expectDecimalCell <- function(cell, value, mcse, label) {
  expect_equal(as.numeric(cellValue(cell)), value, tolerance = 1e-12, label = label)
  expect_identical(cell[["format"]], sprintf("dp:%d", as.integer(bbDigits(mcse))), label = paste(label, "digits"))
}

bbNote <- "No distributional model: posterior from the Bayesian bootstrap, ties count one half. Can differ from the model's AUC."
cmpNote <- "Difference = AUC of marker 1 - AUC of marker 2. These are the AUCs without a distributional model (ties count one half), from the Bayesian bootstrap, not the model's AUCs. No Bayes factor."
noOverlapNote <- function(label) sprintf("%s: the classes do not overlap, so every draw gives the same AUC. The Bayesian bootstrap cannot express values not seen in the data.", label)
tailNoteBoth <- function(label) sprintf("%s: the lower and upper limits rest on few draws beyond them, so they and their MCSEs may be imprecise. Increase the number of samples.", label)

# ------------------------------------------------------------------------------------------- default output
test_that("Default output is unchanged: no bootstrap or comparison table unless asked for", {
  results <- runBb(asahData(), bbOptions(c("s100b", "ndka")))
  expectNoError(results)
  expect_null(findElement(results$results, "bayesianBootstrapTable"))
  expect_null(findElement(results$results, "comparisonTable"))
  expect_false(is.null(findElement(results$results, "aucTable")))
  defaults <- jaspTools::analysisOptions("rocCurveBayesian")
  expect_false(defaults$bayesianBootstrapTable)
  expect_false(defaults$comparisonTable)
})

test_that("The comparison table needs two or more markers", {
  results <- runBb(asahData(), bbOptions("s100b", comparisonTable = TRUE))
  expectNoError(results)
  expect_null(findElement(results$results, "comparisonTable"))
})

# ----------------------------------------------------------------------------------------- bootstrap table
test_that("Bootstrap table: columns, titles and every value against the independent reference (default samples)", {
  options <- bbOptions(c("s100b", "ndka", "wfns"), samples = 2500, bayesianBootstrapTable = TRUE, monteCarloError = TRUE)
  results <- runBb(asahData(), options)
  expectNoError(results)
  el <- getTableElement(results, "bayesianBootstrapTable")
  expect_identical(el$title, "AUC without a Distributional Model (Bayesian Bootstrap)")
  fields <- el$schema$fields
  expect_identical(vapply(fields, `[[`, "", "name"), c("marker", "nPositive", "nNegative", "mean", "sd", "lower", "upper", "mcse"))
  expect_identical(vapply(fields, `[[`, "", "title"), c("Marker", "n Positive", "n Negative", "Mean", "SD", "Lower", "Upper", "MCSE"))
  expect_identical(fields[[6]]$overTitle, "95% Credible Interval")
  expect_identical(fields[[7]]$overTitle, "95% Credible Interval")
  notes <- bbFootnotes(el)
  expect_identical(bbGeneralNotes(notes), bbNote)
  expect_length(notes$text[!is.na(notes$row)], 0)
  for (marker in c("s100b", "ndka", "wfns")) {
    row <- rowFor(el$data, "marker", marker)
    tag <- paste0("default.", marker)
    expectCells(row, c(nPositive = 41, nNegative = 72, mean = bbRef(paste0(tag, ".mean")), sd = bbRef(paste0(tag, ".sd"))),
                tolerance = 1e-12, label = marker)
    # The mean is the classical sample AUC (dev/validation/reference-values.csv).
    expect_equal(row$mean, refAuc[[paste0(marker, ".higher")]][["auc"]], tolerance = 1e-12)
    expectDecimalCell(row$lower, bbRef(paste0(tag, ".lower")), bbRef(paste0(tag, ".lower.mcse")), paste(marker, "lower"))
    expectDecimalCell(row$upper, bbRef(paste0(tag, ".upper")), bbRef(paste0(tag, ".upper.mcse")), paste(marker, "upper"))
    expect_equal(row$mcse, max(bbRef(paste0(tag, ".lower.mcse")), bbRef(paste0(tag, ".upper.mcse"))), tolerance = 1e-10)
  }
})

test_that("Bootstrap table: direction lower, a 90% level and another seed", {
  options <- bbOptions(c("s100b", "ndka", "wfns"), direction = "lower", ciLevel = 0.9, samples = 500, seed = 3,
                       bayesianBootstrapTable = TRUE, monteCarloError = TRUE)
  el <- getTableElement(runBb(asahData(), options), "bayesianBootstrapTable")
  expect_identical(el$schema$fields[[6]]$overTitle, "90% Credible Interval")
  for (marker in c("s100b", "ndka", "wfns")) {
    row <- rowFor(el$data, "marker", marker)
    tag <- paste0("lower.", marker)
    expectCells(row, c(mean = bbRef(paste0(tag, ".mean")), sd = bbRef(paste0(tag, ".sd"))), tolerance = 1e-12, label = marker)
    expect_equal(row$mean, refAuc[[paste0(marker, ".lower")]][["auc"]], tolerance = 1e-12)
    expectDecimalCell(row$lower, bbRef(paste0(tag, ".lower")), bbRef(paste0(tag, ".lower.mcse")), paste(marker, "lower"))
    expectDecimalCell(row$upper, bbRef(paste0(tag, ".upper")), bbRef(paste0(tag, ".upper.mcse")), paste(marker, "upper"))
  }
})

test_that("Bootstrap table: missing values per marker, with the classical notes", {
  df <- asahData()
  df$ndka[1:5] <- NA
  df$s100b[6:8] <- NA
  df$outcome[9] <- NA
  options <- bbOptions(c("s100b", "ndka", "wfns"), ciLevel = 0.5, seed = 2, bayesianBootstrapTable = TRUE)
  el <- getTableElement(runBb(df, options), "bayesianBootstrapTable")
  notes <- bbFootnotes(el)
  for (marker in c("s100b", "ndka", "wfns")) {
    row <- rowFor(el$data, "marker", marker)
    tag <- paste0("missing.", marker)
    expectCells(row, c(mean = bbRef(paste0(tag, ".mean")), sd = bbRef(paste0(tag, ".sd")), lower = bbRef(paste0(tag, ".lower")),
                       upper = bbRef(paste0(tag, ".upper"))), tolerance = 1e-12, label = marker)
  }
  # The row with a missing outcome counts as left out for every marker, as in the AUC table and the classical analysis.
  expect_identical(bbRowNotes(notes, "s100b"), "s100b: 4 rows with a missing value were left out.")
  expect_identical(bbRowNotes(notes, "ndka"), "ndka: 6 rows with a missing value were left out.")
  expect_identical(bbRowNotes(notes, "wfns"), "wfns: 1 row with a missing value was left out.")
  expect_true(all(notes$col[!is.na(notes$row)] == "marker"))
})

test_that("Bootstrap table: one case, perfect separation, no case, constant, infinite values and text labels", {
  set.seed(4)
  df <- data.frame(outcome = factor(c("positive", rep("negative", 20)), levels = c("negative", "positive")),
                   oneCase = c(7.5, 1:20),            # the case lies above 7 of the 20 tie-free controls
                   caseTop = c(30, 1:20),             # above every control: every K_ij = 1
                   tiedTop = c(20, 1:20),             # tied with the highest control: draws vary
                   constant = 5,
                   noCase = c(NA, 1:20))
  df$grade <- factor(c("b", rep(c("a", "b", "c", "d"), 5)), levels = c("a", "b", "c", "d"))
  df$gaps <- c(9, 1:20)
  df$gaps[2] <- Inf
  df$gaps[3] <- NA
  options <- bbOptions(c("oneCase", "caseTop", "tiedTop", "constant", "noCase", "grade", "gaps"), positiveLevel = "positive",
                       bayesianBootstrapTable = TRUE, monteCarloError = TRUE)
  # grade is ordinal, as in JASP: without a type the form pipeline of jaspTools (since jaspTools#91) reads it as scale,
  # and the text labels become missing values. The other markers are continuous, so scale.
  options$tests.types <- list("scale", "scale", "scale", "scale", "scale", "ordinal", "scale")
  results <- runBb(df, options)
  expectNoError(results)
  el <- getTableElement(results, "bayesianBootstrapTable")
  notes <- bbFootnotes(el)
  # One case with k of n tie-free controls below it: AUC ~ Beta(k, n - k).
  row <- rowFor(el$data, "marker", "oneCase")
  k <- 7; n <- 20
  expectCells(row, c(nPositive = 1, nNegative = 20, mean = k / n, sd = sqrt(k * (n - k) / (n^2 * (n + 1)))), tolerance = 1e-12)
  # Every K_ij = 1: SD 0, every draw 1, interval [1, 1] with 3 decimals, the no-overlap note.
  row <- rowFor(el$data, "marker", "caseTop")
  expectCells(row, c(mean = 1, sd = 0, lower = 1, upper = 1, mcse = 0), tolerance = 0)
  expect_identical(row$lower$format, "dp:3")
  expect_identical(bbRowNotes(notes, "caseTop"), noOverlapNote("caseTop"))
  # A tie with the highest control: no note, the draws vary (K = 1/2 for that control).
  row <- rowFor(el$data, "marker", "tiedTop")
  expect_equal(row$mean, 19.5 / 20, tolerance = 1e-12)
  expect_gt(row$sd, 0)
  expect_length(bbRowNotes(notes, "tiedTop"), 0)
  for (marker in c("constant", "noCase")) {
    row <- rowFor(el$data, "marker", marker)
    for (col in c("mean", "sd", "mcse"))
      expect_true(isEmptyCell(row[[col]]), label = paste(marker, col))
    for (col in c("lower", "upper"))
      expect_true(isEmptyCell(cellValue(row[[col]])), label = paste(marker, col))
  }
  expect_true("No ROC curve for constant: the marker is constant." %in% bbRowNotes(notes, "constant"))
  expect_true("No ROC curve for noCase: it needs at least one complete case in each class." %in% bbRowNotes(notes, "noCase"))
  expect_true("grade has text labels. Its level order (1, 2, ...) is used as the marker value." %in% bbRowNotes(notes, "grade"))
  expect_equal(rowFor(el$data, "marker", "grade")$mean, (5 + 0.5 * 5) / 20, tolerance = 1e-12)
  expect_true("gaps: 1 infinite value was treated as missing." %in% bbRowNotes(notes, "gaps"))
  expect_true("gaps: 1 row with a missing value was left out." %in% bbRowNotes(notes, "gaps"))
  expect_equal(rowFor(el$data, "marker", "gaps")$nNegative, 18)
})

test_that("Tail rule: a 99.9% interval from 1,000 draws is shown with its MCSE, and both notes appear", {
  options <- bbOptions(c("s100b", "ndka"), ciLevel = 0.999, samples = 250, bayesianBootstrapTable = TRUE,
                       comparisonTable = TRUE, monteCarloError = TRUE)
  results <- runBb(asahData(), options)
  el <- getTableElement(results, "bayesianBootstrapTable")
  notes <- bbFootnotes(el)
  for (marker in c("s100b", "ndka")) {
    row <- rowFor(el$data, "marker", marker)
    expect_true(is.numeric(cellValue(row$lower)) && is.numeric(cellValue(row$upper)) && is.numeric(row$mcse))
    expect_identical(bbRowNotes(notes, marker), tailNoteBoth(marker))
  }
  cmp <- getTableElement(results, "comparisonTable")
  expect_identical(bbRowNotes(bbFootnotes(cmp), "s100b_vs_ndka"), tailNoteBoth("s100b - ndka"))
  # At 95% with the same draws: no tail note (B alpha = 25).
  options$ciLevel <- 0.95
  el <- getTableElement(runBb(asahData(), options), "bayesianBootstrapTable")
  expect_length(bbFootnotes(el)$text[!is.na(bbFootnotes(el)$row)], 0)
})

# ---------------------------------------------------------------------------------------- comparison table
test_that("Comparison table: columns, titles and every value against the shared-weight reference", {
  options <- bbOptions(c("s100b", "ndka", "wfns"), samples = 2500, comparisonTable = TRUE, monteCarloError = TRUE)
  results <- runBb(asahData(), options)
  expectNoError(results)
  el <- getTableElement(results, "comparisonTable")
  expect_identical(el$title, "Paired Comparison of AUCs (Bayesian Bootstrap)")
  fields <- el$schema$fields
  expect_identical(vapply(fields, `[[`, "", "name"),
                   c("marker1", "marker2", "n", "mean", "sd", "lower", "upper", "pPositive", "mcse"))
  expect_identical(vapply(fields, `[[`, "", "title"),
                   c("Marker 1", "Marker 2", "n", "Mean", "SD", "Lower", "Upper", "P(Δ > 0 | data)", "MCSE"))
  expect_identical(fields[[6]]$overTitle, "95% Credible Interval")
  notes <- bbFootnotes(el)
  expect_identical(bbGeneralNotes(notes), cmpNote)
  expect_length(notes$text[!is.na(notes$row)], 0)
  pairs <- list(c("s100b", "ndka"), c("s100b", "wfns"), c("ndka", "wfns"))
  expect_identical(lapply(el$data, function(r) c(r$marker1, r$marker2)), pairs)
  for (pr in pairs) {
    tag <- sprintf("default.%s_vs_%s", pr[1], pr[2])
    row <- Filter(function(r) r$marker1 == pr[1] && r$marker2 == pr[2], el$data)[[1]]
    expectCells(row, c(n = bbRef("default.n"), mean = bbRef(paste0(tag, ".mean")), sd = bbRef(paste0(tag, ".sd"))),
                tolerance = 1e-12, label = tag)
    expectDecimalCell(row$lower, bbRef(paste0(tag, ".lower")), bbRef(paste0(tag, ".lower.mcse")), paste(tag, "lower"))
    expectDecimalCell(row$upper, bbRef(paste0(tag, ".upper")), bbRef(paste0(tag, ".upper.mcse")), paste(tag, "upper"))
    expectDecimalCell(row$pPositive, bbRef(paste0(tag, ".p")), bbRef(paste0(tag, ".p.mcse")), paste(tag, "P"))
    expect_equal(row$mcse, max(bbRef(paste0(tag, ".lower.mcse")), bbRef(paste0(tag, ".upper.mcse")), bbRef(paste0(tag, ".p.mcse"))),
                 tolerance = 1e-10)
    # The mean is the difference of the classical sample AUCs on these (complete) rows.
    expect_equal(row$mean, refAuc[[paste0(pr[1], ".higher")]][["auc"]] - refAuc[[paste0(pr[2], ".higher")]][["auc"]], tolerance = 1e-12)
  }
})

test_that("Comparison table: direction lower, and listwise rows with missing values", {
  el <- getTableElement(runBb(asahData(), bbOptions(c("s100b", "ndka", "wfns"), direction = "lower", ciLevel = 0.9, samples = 500,
                                                    seed = 3, comparisonTable = TRUE)), "comparisonTable")
  for (row in el$data) {
    tag <- sprintf("lower.%s_vs_%s", row$marker1, row$marker2)
    expectCells(row, c(mean = bbRef(paste0(tag, ".mean")), sd = bbRef(paste0(tag, ".sd")), lower = bbRef(paste0(tag, ".lower")),
                       upper = bbRef(paste0(tag, ".upper")), pPositive = bbRef(paste0(tag, ".p"))), tolerance = 1e-12, label = tag)
  }
  df <- asahData()
  df$ndka[1:5] <- NA
  df$s100b[6:8] <- NA
  df$outcome[9] <- NA
  el <- getTableElement(runBb(df, bbOptions(c("s100b", "ndka", "wfns"), ciLevel = 0.5, seed = 2, comparisonTable = TRUE)),
                        "comparisonTable")
  for (row in el$data) {
    tag <- sprintf("missing.%s_vs_%s", row$marker1, row$marker2)
    expectCells(row, c(n = bbRef("missing.n"), mean = bbRef(paste0(tag, ".mean")), sd = bbRef(paste0(tag, ".sd")),
                       lower = bbRef(paste0(tag, ".lower")), upper = bbRef(paste0(tag, ".upper")),
                       pPositive = bbRef(paste0(tag, ".p"))), tolerance = 1e-12, label = tag)
  }
  expect_true("Only rows where the outcome and every marker are present are used: 9 rows were left out." %in%
                bbGeneralNotes(bbFootnotes(el)))
})

test_that("Comparison table: exact cases, the rule-of-three note and problems on the rows used", {
  set.seed(5)
  cases <- c(11:40); controls <- 1:30
  y <- factor(rep(c("positive", "negative"), each = 30), levels = c("negative", "positive"))
  df <- data.frame(outcome = y,
                   a = c(cases, controls),
                   aTimes = 10 * c(cases, controls),            # the same order as a: L = 0
                   aWorse = c(cases, controls))
  df$aWorse[1] <- 0.5                                          # one case drops below every control: L >= 0 for a - aWorse
  # Nearly separating, except one case below one control where the poor marker has it the other way round.
  df$good <- c(100 + 1:30, 1:30)
  df$good[1] <- 0.5                                            # case 1 below every control (K = 0 against control 1)
  df$poor <- c(sample(60), 0)[1:60]
  df$poor[1] <- 1000                                           # case 1 above every control on the poor marker
  options <- bbOptions(c("a", "aTimes", "aWorse"), positiveLevel = "positive", comparisonTable = TRUE, monteCarloError = TRUE)
  el <- getTableElement(runBb(df, options), "comparisonTable")
  notes <- bbFootnotes(el)
  row <- el$data[[1]]                                          # a - aTimes
  expectCells(row, c(mean = 0, sd = 0, lower = 0, upper = 0, pPositive = 0, mcse = 0), tolerance = 0)
  expect_identical(bbRowNotes(notes, "a_vs_aTimes"),
                   "a and aTimes order every case and control the same way, so the difference is 0 in every draw.")
  row <- el$data[[2]]                                          # a - aWorse: every L >= 0, one > 0
  expect_identical(cellValue(row$pPositive), 1)
  expect_identical(row$pPositive$format, "sf:4;dp:3")           # JASP's default number format: an exact value
  expect_gt(row$mean, 0)
  expect_length(bbRowNotes(notes, "a_vs_aWorse"), 0)
  row <- el$data[[3]]                                          # aTimes - aWorse: the same, P = 1
  expect_identical(cellValue(row$pPositive), 1)

  el <- getTableElement(runBb(df, bbOptions(c("good", "poor"), positiveLevel = "positive", comparisonTable = TRUE,
                                            monteCarloError = TRUE)), "comparisonTable")
  row <- el$data[[1]]
  expect_identical(cellValue(row$pPositive), 1)
  # The MCSE of the share is the rule-of-three bound 3 / B = 0.003, so 2 decimals.
  expect_identical(row$pPositive$format, "dp:2")
  expect_gte(row$mcse, 3 / 1000)
  expect_true("good - poor: no draw fell on the other side of 0, so the probability is within about 3 / 1,000 of 1 (95% bound)." %in%
                bbRowNotes(bbFootnotes(el), "good_vs_poor"))

  # Problems on the rows used: no positive case left, and a marker constant on these rows.
  df$noPos <- ifelse(df$outcome == "positive", NA, df$a)
  el <- getTableElement(runBb(df, bbOptions(c("a", "noPos"), positiveLevel = "positive", comparisonTable = TRUE)), "comparisonTable")
  row <- el$data[[1]]
  for (col in c("mean", "sd")) expect_true(isEmptyCell(row[[col]]))
  for (col in c("lower", "upper", "pPositive")) expect_true(isEmptyCell(cellValue(row[[col]])))
  expect_true("The comparison uses only rows where the outcome and every marker are present. These rows hold 0 positive and 30 negative cases, and the comparison needs at least one in each class." %in%
                bbRowNotes(bbFootnotes(el), "a_vs_noPos"))
  df$flat2 <- ifelse(seq_len(60) == 2, NA, 4)
  df$flat2[1] <- 8                                             # not constant on its own rows
  df$cut <- df$a
  df$cut[1] <- NA                                              # the listwise rows drop row 1, so flat2 is constant there
  el <- getTableElement(runBb(df, bbOptions(c("cut", "flat2", "a"), positiveLevel = "positive", comparisonTable = TRUE)),
                        "comparisonTable")
  notes <- bbFootnotes(el)
  msg <- "No ROC curve for flat2 on the rows used for the comparison: the marker is constant."
  # jaspResults lists a footnote text once, under the first row it marks (cut_vs_flat2); flat2_vs_a has the same.
  expect_true(msg %in% bbRowNotes(notes, "cut_vs_flat2"))
  expect_false(msg %in% bbRowNotes(notes, "cut_vs_a"))
  row <- Filter(function(r) r$marker1 == "flat2" && r$marker2 == "a", el$data)[[1]]
  expect_true(isEmptyCell(row$mean))
  expect_true(is.numeric(Filter(function(r) r$marker1 == "cut" && r$marker2 == "a", el$data)[[1]]$mean))
  expect_true(all(notes$col[!is.na(notes$row)] == "marker1"))
})

# --------------------------------------------------------------------------------------------- invariances
test_that("Invariances of the draws: monotone transform, lower = negated higher, 1 - AUC, permutation, ROC area", {
  marker <- bbFn(".rocBayesBootstrapMarker")
  weights <- bbFn(".rocBayesBootstrapWeights")
  aucDraws <- bbFn(".rocBayesBootstrapAucDraws")
  placements <- bbFn(".rocBayesBootstrapPlacements")
  rocPoints <- bbFn(".rocBayesBootstrapRocPoints")
  kernel <- bbFn(".rocBayesBootstrapKernel")
  moments <- bbFn(".rocBayesBootstrapMoments")
  df <- asahData()
  x <- df$s100b[df$outcome == "Poor"]
  y <- df$s100b[df$outcome == "Good"]
  B <- 3000
  set.seed(1); base <- marker(x, y, "higher", B)
  set.seed(1); expect_identical(marker(log(x), log(y), "higher", B)$draws, base$draws)
  set.seed(1); expect_identical(marker(x^3 + 7, y^3 + 7, "higher", B)$draws, base$draws)
  set.seed(1); low <- marker(x, y, "lower", B)
  set.seed(1); expect_identical(marker(-x, -y, "higher", B)$draws, low$draws)
  expect_equal(low$draws, 1 - base$draws, tolerance = 1e-14)
  expect_equal(low$sd, base$sd, tolerance = 1e-14)
  # Row permutation and a swap of the positive level with the direction: the same exact mean and SD.
  px <- sample(x); py <- sample(y)
  expect_equal(moments(kernel(px, py)), moments(kernel(x, y)), tolerance = 1e-14)
  swapped <- moments(kernel(-y, -x))
  expect_equal(swapped, moments(kernel(x, y)), tolerance = 1e-14)
  # The area under each draw's weighted ROC curve (straight lines, so ties count one half) equals AUC_b.
  set.seed(2)
  w <- weights(length(y), length(x), 50)
  a <- aucDraws(placements(x, y), w$q, w$p)
  areas <- vapply(1:50, function(b) {
    pts <- rocPoints(x, y, w$p[, b], w$q[, b])
    o <- order(pts$fpr, pts$tpr)
    f <- pts$fpr[o]; t <- pts$tpr[o]
    sum(diff(f) * (t[-1] + t[-length(t)]) / 2)
  }, numeric(1))
  expect_equal(areas, a, tolerance = 1e-12)
})

test_that("Invariances of the comparison: swapping the markers negates every draw", {
  draws <- bbFn(".rocBayesComparisonDraws")
  pair <- bbFn(".rocBayesComparisonPair")
  df <- asahData()
  isCase <- df$outcome == "Poor"
  vals <- list(s100b = df$s100b, wfns = df$wfns)
  set.seed(3)
  d <- draws(vals, isCase, c("s100b", "wfns"), "higher", 4000)
  ab <- pair(d, "s100b", "wfns")
  ba <- pair(d, "wfns", "s100b")
  expect_identical(ba$D, -ab$D)
  expect_equal(ba$sd, ab$sd, tolerance = 1e-14)
  expect_equal(mean(ba$D > 0), 1 - mean(ab$D > 0) - mean(ab$D == 0), tolerance = 1e-14)
  # The Fenwick sweep and the blocks give the same counts on tied data.
  fen <- bbFn(".rocBayesDominanceFenwick")
  blk <- bbFn(".rocBayesDominanceBlocks")
  x1 <- df$wfns[isCase]; y1 <- df$wfns[!isCase]; x2 <- df$s100b[isCase]; y2 <- df$s100b[!isCase]
  expect_identical(fen(x1, x2, y1, y2), blk(x1, x2, y1, y2))
})

test_that("The progress bar's block count equals the number of blocks the draw loop runs", {
  loop <- bbFn(".rocBayesBootstrapLoop")
  count <- bbFn(".rocBayesBootstrapBlockCount")
  for (nm in list(c(72, 41, 10000), c(12000, 8000, 10000), c(5e4, 5e4, 1000), c(3, 2, 7), c(1e5, 1e5, 2500))) {
    calls <- length(loop(nm[1], nm[2], nm[3], function(q, p) ncol(q)))
    expect_equal(count(nm[1], nm[2], nm[3]), calls, label = paste(nm, collapse = " "))
  }
})

test_that("The weights follow the spec's draw order, whatever the chunk size", {
  marker <- bbFn(".rocBayesBootstrapMarker")
  x <- c(2.5, 0.1, 3); y <- c(1, 2, 0, 4, 5)
  set.seed(8)
  ref <- vapply(1:17, function(b) {
    q <- stats::rexp(5); q <- q / sum(q); p <- stats::rexp(3); p <- p / sum(p)
    K <- outer(x, y, ">") + 0.5 * outer(x, y, "==")
    sum(K * outer(p, q))
  }, numeric(1))
  for (chunk in c(1, 4, 17)) {
    set.seed(8)
    expect_equal(marker(x, y, "higher", 17, chunk = chunk)$draws, ref, tolerance = 1e-14)
  }
})

# ---------------------------------------------------------------------------------------------------- states
test_that("Reruns keep the draws: the level, MCSE, prior, hypothesis do not draw again; samples and seed do", {
  stateDir <- tempfile("rocbbstate")
  dir.create(stateDir)
  jaspBase:::setSaveLocation(stateDir, "jaspResults.json")
  jaspBase:::setWriteSealLocation(stateDir, "seal.txt")
  # jaspTools (since jaspTools#91) or jaspSyntax may already have its own binding in globalenv, which every later
  # run needs to save its state: keep it and put it back afterwards.
  hadStateFile <- exists(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  oldStateFile <- if (hadStateFile) get(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  assign(".requestStateFileNameNative", function() list(root = stateDir, relativePath = "state.RData"), globalenv())
  counter <- new.env()
  counter$marker <- 0
  counter$pairs <- 0
  ns <- asNamespace("jaspDiagnosticAccuracy")
  suppressMessages({
    trace(".rocBayesBootstrapMarker", where = ns, print = FALSE,
          tracer = bquote(assign("marker", get("marker", envir = .(counter)) + 1, envir = .(counter))))
    trace(".rocBayesComparisonDraws", where = ns, print = FALSE,
          tracer = bquote(assign("pairs", get("pairs", envir = .(counter)) + 1, envir = .(counter))))
  })
  on.exit({
    suppressMessages({
      untrace(".rocBayesBootstrapMarker", where = ns)
      untrace(".rocBayesComparisonDraws", where = ns)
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
  options <- bbOptions(c("s100b", "ndka"), bayesianBootstrapTable = TRUE, comparisonTable = TRUE)
  steps <- list(
    list(list(),                          2, 1),
    list(list(ciLevel = 0.8),             0, 0),
    list(list(monteCarloError = TRUE),    0, 0),
    list(list(priorWidth = 1),            0, 0),
    list(list(alternative = "greater"),   0, 0),
    list(list(bayesFactorType = "BF01"),  0, 0),
    list(list(samples = 260),             2, 1),
    list(list(seed = 2),                  2, 1),
    list(list(direction = "lower"),       2, 1)
  )
  first <- NULL
  for (i in seq_along(steps)) {
    step <- steps[[i]]
    for (name in names(step[[1]]))
      options[[name]] <- step[[1]][[name]]
    before <- c(counter$marker, counter$pairs)
    results <- jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)
    expectNoError(results)
    state <- results[["state"]]
    save(state, file = file.path(stateDir, "state.RData"))
    expect_equal(counter$marker - before[1], step[[2]], label = paste("step", i, "bootstrap draws"))
    expect_equal(counter$pairs - before[2], step[[3]], label = paste("step", i, "comparison draws"))
  }
  # After the kept draws, a new level gives the limits of a fresh run (step 2 kept the draws of step 1).
  fresh <- getTableElement(runBb(df, bbOptions(c("s100b", "ndka"), bayesianBootstrapTable = TRUE, ciLevel = 0.8,
                                               samples = 260, seed = 2, direction = "lower", alternative = "greater",
                                               bayesFactorType = "BF01", priorWidth = 1, monteCarloError = TRUE)),
                           "bayesianBootstrapTable")
  expect_equal(getTableElement(results, "bayesianBootstrapTable")$data, fresh$data)
})
