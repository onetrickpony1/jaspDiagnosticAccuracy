context("ROC Curve: DeLong results against pROC's public functions")

# The module computes the DeLong placement values once per marker with pROC's internal delongPlacements
# (.rocDelongPlacements) and applies pROC's formulas to them (.rocDelongVar, .rocDelongCi, .rocPairedDelong). An
# internal function can change in a pROC update without notice. These tests compare the results with pROC's
# public var(), ci.auc() and roc.test(), so they fail as soon as the internal function gives other numbers, is
# renamed or is removed. They run on data with and without ties, in both directions.

delongData <- function() {
  # Unequal class sizes: with as many cases as controls the variance formulas are symmetric in the two sets of
  # placement values, so a swap of cases and controls would go unnoticed.
  set.seed(20261203)
  nNeg <- 25
  nPos <- 40
  y <- rep(c("neg", "pos"), c(nNeg, nPos))
  continuous1 <- c(rnorm(nNeg), rnorm(nPos, 0.8))
  continuous2 <- continuous1 + rnorm(nNeg + nPos, sd = 0.7)
  # Heavy ties within and between the classes: values 1 to 5 only.
  tied1 <- c(sample(1:5, nNeg, TRUE, prob = c(5, 4, 3, 2, 1)), sample(1:5, nPos, TRUE, prob = c(1, 2, 3, 4, 5)))
  tied2 <- pmin(5, pmax(1, tied1 + sample(-1:1, nNeg + nPos, TRUE)))
  list(y = y, markers = list(continuous1 = continuous1, continuous2 = continuous2, tied1 = tied1, tied2 = tied2))
}

moduleFit <- function(x, y, direction) {
  ensureModuleLoaded()
  jaspDiagnosticAccuracy:::.rocFitMarker(x, y, "pos", "neg", direction, "marker")
}

test_that("The data have unequal classes, and ties where they should and none where they should not", {
  d <- delongData()
  expect_false(sum(d$y == "pos") == sum(d$y == "neg"))
  expect_false(anyDuplicated(d$markers$continuous1) > 0)
  expect_true(anyDuplicated(d$markers$tied1) > 0)
  # Ties between a case and a control, which count one half in the AUC.
  expect_true(length(intersect(d$markers$tied1[d$y == "pos"], d$markers$tied1[d$y == "neg"])) > 0)
})

test_that("DeLong variance and interval equal pROC's var() and ci.auc(), with and without ties", {
  d <- delongData()
  for (name in names(d$markers)) for (direction in c("<", ">")) for (level in c(0.8, 0.95)) {
    x <- d$markers[[name]]
    label <- paste(name, direction, level)
    fit <- moduleFit(x, d$y, direction)
    r <- pROC::roc(response = d$y, predictor = x, levels = c("neg", "pos"), direction = direction, quiet = TRUE)
    expect_equal(fit$auc, as.numeric(pROC::auc(r)), tolerance = 1e-12, label = paste(label, "AUC"))
    expect_equal(fit$se^2, pROC::var(r, method = "delong"), tolerance = 1e-12, label = paste(label, "variance"))
    expect_equal(jaspDiagnosticAccuracy:::.rocDelongVar(fit$placements, fit$nPositive, fit$nNegative),
                 pROC::var(r, method = "delong"), tolerance = 1e-12, label = paste(label, ".rocDelongVar"))
    ci <- jaspDiagnosticAccuracy:::.rocDelongCi(fit$placements, fit$nPositive, fit$nNegative, level)
    expect_equal(as.numeric(ci), as.numeric(pROC::ci.auc(r, method = "delong", conf.level = level)),
                 tolerance = 1e-12, label = paste(label, "interval"))
  }
})

test_that("Paired DeLong result equals pROC's roc.test(), with and without ties", {
  d <- delongData()
  for (pair in list(c("continuous1", "continuous2"), c("tied1", "tied2"), c("continuous1", "tied1")))
    for (direction in c("<", ">")) for (level in c(0.8, 0.95)) {
      label <- paste(pair[1], pair[2], direction, level)
      a <- moduleFit(d$markers[[pair[1]]], d$y, direction)
      b <- moduleFit(d$markers[[pair[2]]], d$y, direction)
      test <- jaspDiagnosticAccuracy:::.rocPairedDelong(a, b, level)
      ra <- pROC::roc(response = d$y, predictor = d$markers[[pair[1]]], levels = c("neg", "pos"), direction = direction, quiet = TRUE)
      rb <- pROC::roc(response = d$y, predictor = d$markers[[pair[2]]], levels = c("neg", "pos"), direction = direction, quiet = TRUE)
      tt <- pROC::roc.test(ra, rb, method = "delong", paired = TRUE, conf.level = level)
      expect_equal(test$z, unname(tt$statistic), tolerance = 1e-12, label = paste(label, "z"))
      expect_equal(test$p, tt$p.value, tolerance = 1e-12, label = paste(label, "p"))
      expect_equal(c(test$lower, test$upper), as.numeric(tt$conf.int), tolerance = 1e-12, label = paste(label, "interval"))
      expect_equal(test$difference, unname(tt$estimate[1] - tt$estimate[2]), tolerance = 1e-12, label = paste(label, "difference"))
    }
})

test_that("pROC still has the internal delongPlacements that the module calls", {
  # Without it every SE would be missing (seFailed) and the tests above would fail on the variance. This test
  # names the cause directly.
  expect_true(exists("delongPlacements", envir = asNamespace("pROC"), inherits = FALSE))
})
