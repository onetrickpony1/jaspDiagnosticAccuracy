context("Bayesian ROC Curve: hardening decisions S1 (interweaving move under separation) and T1 (extended binormal run)")

# Tests of decisions S1 and T1 of "Decisions (hardening, 2026-12-04)" in dev/interface.md.
# S1: the interweaving move runs exactly when .rocBayesSeparation reports perfect separation, in both samplers; on
#     other data the draws are bit for bit those without the move.
# T1: after the binormal model's default run, when the binormal notes' condition holds, the chains continue from their
#     last state up to samples x ceiling(400 / the smallest relevant ESS) per chain, at most 4 x samples; never for
#     two distinct values, perfect separation, one case or one control.
# Expected values come from the posterior package (ESS, Rhat) and from the decision's formula, not from the module's
# summaries.

hdFn <- function(name) utils::getFromNamespace(name, "jaspDiagnosticAccuracy")
hdSampler    <- hdFn(".rocBayesSampler")
hdBnSampler  <- hdFn(".rocBayesBinormalSampler")
hdFit        <- hdFn(".rocBayesFitModel")
hdBnFit      <- hdFn(".rocBayesBinormalFitModel")
hdResolve    <- hdFn(".rocBayesResolveMove")

hdAsah <- function() {
  df <- utils::read.csv(testthat::test_path("aSAH.csv"), stringsAsFactors = FALSE)
  df$outcome <- factor(df$outcome, levels = c("Good", "Poor"))
  df
}

# Three equal-frequency categories of latent binormal data (20:20), the heavily tied data of the hardening runs.
hdThree <- function() {
  set.seed(13)
  x <- c(stats::rnorm(20, 1), stats::rnorm(20))
  k <- findInterval(x, stats::quantile(x, c(1 / 3, 2 / 3)))
  list(cases = k[1:20], controls = k[21:40])
}

# Continuous 10:40 data with a large AUC: no ties, and slow mixing of t at 250 samples per chain.
hdUntied <- function() {
  set.seed(11)
  list(cases = stats::rnorm(10, 2), controls = stats::rnorm(40))
}

# S1 ----
test_that("S1: the move is on exactly under perfect separation (either side, a tie at the boundary), else off", {
  expect_identical(hdResolve("auto", 11:20, 1:10), "interweave")              # no case below a control
  expect_identical(hdResolve("auto", 1:10, 11:20), "interweave")              # mirror
  expect_identical(hdResolve("auto", c(6, 7, 8, 9), c(1, 2, 3, 4, 5, 6)), "interweave")   # tie group holds both classes
  expect_identical(hdResolve("auto", c(5, 7, 8, 9), c(1, 2, 3, 4, 5, 6)), "none")         # one case below a control
  expect_identical(hdResolve("auto", c(0, 1, 1), c(0, 0, 1)), "none")
  expect_identical(hdResolve("none", 11:20, 1:10), "none")
  expect_identical(hdResolve("interweave", c(0, 1, 1), c(0, 0, 1)), "interweave")
  expect_identical(hdFn(".rocBayesMove"), "auto")
  expect_identical(hdFn(".rocBayesBinormalMove"), "auto")
  set.seed(1)
  expect_identical(hdSampler(11:20, 1:10, 0.707, 50)$move, "interweave")
  set.seed(1)
  expect_identical(hdSampler(c(1, 4, 6), c(2, 3, 5), 0.707, 50)$move, "none")
  set.seed(1)
  expect_identical(hdBnSampler(1:10, 11:20, 0.707, 50)$move, "interweave")
  set.seed(1)
  expect_identical(hdBnSampler(c(1, 4, 6), c(2, 3, 5), 0.707, 50)$move, "none")
  # The fitted models record it (the default path of the analysis).
  set.seed(1)
  expect_identical(hdFit(11:20, 1:10, "higher", 0.707, 50)$move, "interweave")
  set.seed(1)
  expect_identical(hdFit(11:20, 1:10, "lower", 0.707, 50)$move, "interweave")   # oriented: lower separation
  set.seed(1)
  expect_identical(hdBnFit(11:20, 1:10, "higher", 0.707, 50)$move, "interweave")
})

test_that("S1: on data without separation the default draws are bit for bit those without the move", {
  df <- hdAsah()
  sets <- list(
    s100b = list(cases = df$s100b[df$outcome == "Poor"], controls = df$s100b[df$outcome == "Good"]),
    wfns  = list(cases = df$wfns[df$outcome == "Poor"], controls = df$wfns[df$outcome == "Good"]),
    tiesAcross = list(cases = c(2, 3, 3, 5), controls = c(1, 2, 3, 4)),
    oneCase = list(cases = 3.5, controls = 1:6))
  for (name in names(sets)) {
    d <- sets[[name]]
    set.seed(8)
    a <- hdSampler(d$cases, d$controls, 0.707, 300)
    set.seed(8)
    b <- hdSampler(d$cases, d$controls, 0.707, 300, move = "none")
    expect_identical(a$delta, b$delta, label = name)
    expect_identical(a$d, b$d, label = name)
    expect_identical(a$M, b$M, label = name)
    expect_identical(a$V, b$V, label = name)
    set.seed(8)
    a <- hdBnSampler(d$cases, d$controls, 0.707, 300)
    set.seed(8)
    b <- hdBnSampler(d$cases, d$controls, 0.707, 300, move = "none")
    expect_identical(a$delta, b$delta, label = name)
    expect_identical(a$t, b$t, label = name)
    expect_identical(a$Mk, b$Mk, label = name)
  }
})

test_that("S1: on data without separation the draws at a fixed seed equal those of the code before S1 (599d478)", {
  # Literal values computed with the R files of commit 599d478 (before the interweaving move existed) in the JASP
  # 0.99.0 Flatpak's R 4.5.2. A random number added on every path would change them.
  cases <- c(2.1, 3.4, 3.4, 5.0, 6.2, 1.8, 4.4)
  controls <- c(1.0, 2.5, 3.4, 0.7, 2.2, 1.9, 3.0, 0.4)
  idx <- c(1, 50, 51, 123, 200)
  set.seed(20261204)
  a <- hdSampler(cases, controls, 0.707, 50)
  expect_equal(a$delta[idx], c(0.94069319998822654, 0.88065413909561552, 1.355503240965648, 0.022337584524871112,
                               0.35770074326940793), tolerance = 1e-12)
  set.seed(20261204)
  b <- hdBnSampler(cases, controls, 0.707, 50)
  expect_equal(b$delta[idx], c(0.12066810780048087, 1.3619103992604931, 0.45287283699416109, 2.0724819568206598,
                               1.8253256055833138), tolerance = 1e-12)
  expect_equal(b$t[idx], c(1.3317839134742389, 1.3916430599480358, 1.565748948190002, -1.1605297078095329,
                           0.36270225522769817), tolerance = 1e-12)
})

test_that("S1: under separation the default draws are those with the move switched on", {
  for (d in list(list(cases = 11:20, controls = 1:10), list(cases = 1:5, controls = 5:9))) {
    set.seed(9)
    a <- hdSampler(d$cases, d$controls, 0.707, 300)
    set.seed(9)
    b <- hdSampler(d$cases, d$controls, 0.707, 300, move = "interweave")
    expect_identical(a$delta, b$delta)
    set.seed(9)
    a <- hdBnSampler(d$cases, d$controls, 0.707, 300)
    set.seed(9)
    b <- hdBnSampler(d$cases, d$controls, 0.707, 300, move = "interweave")
    expect_identical(a$delta, b$delta)
    expect_identical(a$t, b$t)
  }
})

# T1 ----
# The factor of decision T1 from the posterior package, on the default run (extend = FALSE): the condition of the
# notes (Rhat above 1.01 or a bulk ESS below 400 for t or delta; the tail rule on b at the level) and
# ceiling(400 / the smallest of the bulk ESS and min(ESS_T, 20 n_alpha) per limit), at least 2, at most 4.
hdFactor <- function(fit, level = 0.95) {
  draws <- function(x) matrix(x, ncol = 4)
  b <- exp(-fit$t)
  lims <- stats::quantile(b, c((1 - level) / 2, (1 + level) / 2), type = 7, names = FALSE)
  essLo <- posterior::ess_basic(draws((b <= lims[1]) * 1))
  essHi <- posterior::ess_basic(draws((b >= lims[2]) * 1))
  nLo <- essLo * mean(b <= lims[1])
  nHi <- essHi * mean(b >= lims[2])
  bulk <- c(posterior::ess_bulk(draws(fit$t)), posterior::ess_bulk(draws(fit$delta)))
  rhat <- max(posterior::rhat(draws(fit$t)), posterior::rhat(draws(fit$delta)))
  fires <- rhat > 1.01 || any(bulk < 400) || !(essLo >= 400 && nLo >= 20) || !(essHi >= 400 && nHi >= 20)
  if (!fires)
    return(1L)
  as.integer(min(4, max(2, ceiling(400 / min(bulk, min(essLo, 20 * nLo), min(essHi, 20 * nHi))))))
}

test_that("T1: the run is extended by the decision's factor when the notes' condition holds (heavy ties)", {
  skip_if_not_installed("posterior")
  d <- hdThree()
  set.seed(3)
  base <- hdBnFit(d$cases, d$controls, "higher", 0.707, 250, extend = FALSE)
  factor <- hdFactor(base)
  expect_gt(factor, 1L)
  set.seed(3)
  fit <- hdBnFit(d$cases, d$controls, "higher", 0.707, 250)
  expect_true(fit$extended)
  expect_true(fit$heavyTies)
  expect_equal(fit$samples, 250 * factor)
  expect_equal(fit$requestedSamples, 250)
  expect_length(fit$t, 4L * 250L * factor)
  expect_identical(fit$chain, rep(1:4, each = 250L * factor))
  # Each chain starts with the default run's draws, unchanged.
  for (k in 1:4) {
    expect_identical(fit$t[fit$chain == k][1:250], base$t[base$chain == k], label = paste("chain", k))
    expect_identical(fit$delta[fit$chain == k][1:250], base$delta[base$chain == k], label = paste("chain", k))
  }
  # The summaries are recomputed from all draws.
  draws <- function(x) matrix(x, ncol = 4)
  expect_equal(fit$convergence$rhat, max(posterior::rhat(draws(fit$t)), posterior::rhat(draws(fit$delta))),
               tolerance = 1e-10)
})

test_that("T1: the RNG continues in order (chain 1 to 4 of the default run, then each chain's continuation)", {
  d <- hdThree()
  set.seed(3)
  fit <- hdBnFit(d$cases, d$controls, "higher", 0.707, 250)
  factor <- fit$samples / 250
  set.seed(3)
  first <- hdBnSampler(d$cases, d$controls, 0.707, 250)
  more <- hdBnSampler(d$cases, d$controls, 0.707, (factor - 1) * 250, warmup = 0L, start = first$state)
  for (k in 1:4)
    expect_identical(fit$t[fit$chain == k], c(first$t[first$chain == k], more$t[more$chain == k]))
  # Deterministic for a fixed seed.
  set.seed(3)
  again <- hdBnFit(d$cases, d$controls, "higher", 0.707, 250)
  expect_identical(again$t, fit$t)
  expect_identical(again$delta, fit$delta)
})

test_that("T1: no extension when the notes' condition does not hold; the draws are the default run's", {
  skip_if_not_installed("posterior")
  df <- hdAsah()
  cases <- df$ndka[df$outcome == "Poor"]
  controls <- df$ndka[df$outcome == "Good"]
  set.seed(2)
  base <- hdBnFit(cases, controls, "higher", 0.707, 2500, extend = FALSE)
  expect_identical(hdFactor(base), 1L)
  set.seed(2)
  fit <- hdBnFit(cases, controls, "higher", 0.707, 2500)
  expect_false(fit$extended)
  expect_equal(fit$samples, 2500)
  expect_identical(fit$t, base$t)
  expect_identical(fit$delta, base$delta)
})

test_that("T1: the tail rule at the table's level is part of the trigger", {
  skip_if_not_installed("posterior")
  df <- hdAsah()
  cases <- df$ndka[df$outcome == "Poor"]
  controls <- df$ndka[df$outcome == "Good"]
  set.seed(2)
  base <- hdBnFit(cases, controls, "higher", 0.707, 2500, extend = FALSE)
  expect_identical(hdFactor(base, 0.999), 4L)     # n_alpha >= 20 needs ESS_T >= 40,000 at 99.9%
  set.seed(2)
  fit <- hdBnFit(cases, controls, "higher", 0.707, 2500, ciLevel = 0.999)
  expect_true(fit$extended)
  expect_equal(fit$samples, 10000)
})

test_that("T1: no extension for two distinct values, perfect separation, one case or one control", {
  sets <- list(twoValues = list(cases = c(0, 0, 0, 1, 1, 1, 1, 1), controls = c(0, 0, 0, 0, 0, 0, 1, 1)),
               separated = list(cases = 7:10, controls = 1:6),
               mirror = list(cases = 1:4, controls = 5:10),
               oneCase = list(cases = 3.5, controls = 1:6),
               oneControl = list(cases = 1:4, controls = 2.5))
  for (name in names(sets)) {
    d <- sets[[name]]
    set.seed(1)
    base <- hdBnFit(d$cases, d$controls, "higher", 0.707, 250, extend = FALSE)
    set.seed(1)
    fit <- hdBnFit(d$cases, d$controls, "higher", 0.707, 250)
    # The notes' condition holds at 250 samples, so only the skip rule keeps the run at its length.
    s <- hdFn(".rocBayesBinormalSlopeSummary")(base, 0.95)
    expect_true(isTRUE(s$rhatHigh) || s$lowerFew || s$upperFew, label = name)
    expect_false(fit$extended, label = name)
    expect_identical(fit$t, base$t, label = name)
  }
})

test_that("T1: the slope table states the samples used and, when still short, the cause", {
  d <- hdThree()
  u <- hdUntied()
  df <- data.frame(outcome = factor(rep(c("positive", "negative"), c(20, 40)), levels = c("negative", "positive")),
                   tied = c(d$cases, d$controls, rep(NA, 20)),
                   untied = c(u$cases, rep(NA, 10), u$controls))
  options <- jaspTools::analysisOptions("rocCurveBayesian")
  options$outcome <- "outcome"
  options$positiveLevel <- "positive"
  options$tests <- list("tied", "untied")
  options$setSeed <- TRUE
  options$seed <- 1
  options$samples <- 250
  options$binormalSlopeTable <- TRUE
  res <- jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)
  table <- res[["results"]][["assumptionChecks"]][["collection"]][["assumptionChecks_binormalSlopeTable"]]
  notes <- do.call(rbind, lapply(table$footnotes, function(f) data.frame(
    text = paste(unlist(f$text), collapse = " "), row = if (length(f$rows)) unlist(f$rows)[1] else NA_character_,
    col = if (length(f$cols)) unlist(f$cols)[1] else NA_character_, stringsAsFactors = FALSE)))
  # The models the table used, with the analysis's seed.
  fits <- lapply(c(tied = "tied", untied = "untied"), function(m) {
    x <- df[[m]][!is.na(df[[m]])]
    cls <- df$outcome[!is.na(df[[m]])]
    set.seed(1)
    hdBnFit(x[cls == "positive"], x[cls == "negative"], "higher", 0.707, 250)
  })
  expect_true(fits$tied$extended && fits$untied$extended)
  expect_true(fits$tied$heavyTies)
  expect_false(fits$untied$heavyTies)
  used <- function(fit) formatC(as.integer(fit$samples), format = "d", big.mark = ",")
  tiedNote <- sprintf("tied: most values are tied, so the binormal model was run longer: 4 chains of %s samples each.", used(fits$tied))
  untiedNote <- sprintf("untied: the binormal model mixed slowly, so it was run longer: 4 chains of %s samples each.", used(fits$untied))
  expect_true(tiedNote %in% notes$text)
  expect_true(untiedNote %in% notes$text)
  expect_identical(notes$col[notes$text == tiedNote], "marker")
  expect_identical(notes$row[notes$text == tiedNote], "tied")
  # At 250 samples the cap (1,000) leaves both short: the convergence note gives the cause only for the tied marker.
  conv <- "the chains of the binormal model may not have converged (Rhat above 1.01, or fewer than 400 effective draws to judge it)"
  short <- function(fit) isTRUE(hdFn(".rocBayesBinormalSlopeSummary")(fit, 0.95)$rhatHigh)
  expect_true(short(fits$tied) && short(fits$untied))
  expect_true(sprintf("tied: %s; most values are tied, so the binormal model mixes slowly. Increase the number of samples.", conv) %in% notes$text)
  expect_true(sprintf("untied: %s. Increase the number of samples.", conv) %in% notes$text)
  expect_equal(fits$tied$samples, 1000)
})

test_that("T1: no samples note when the run was not extended", {
  df <- hdAsah()
  options <- jaspTools::analysisOptions("rocCurveBayesian")
  options$outcome <- "outcome"
  options$positiveLevel <- "Poor"
  options$tests <- list("ndka")
  options$setSeed <- TRUE
  options$seed <- 2
  options$samples <- 2500
  options$binormalSlopeTable <- TRUE
  res <- jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)
  table <- res[["results"]][["assumptionChecks"]][["collection"]][["assumptionChecks_binormalSlopeTable"]]
  texts <- vapply(table$footnotes, function(f) paste(unlist(f$text), collapse = " "), character(1))
  expect_false(any(grepl("run longer", texts, fixed = TRUE)))
})

test_that("T1: the band note of the AUC table counts the draws of an extended run", {
  d <- hdThree()
  df <- data.frame(outcome = factor(rep(c("positive", "negative"), each = 20), levels = c("negative", "positive")),
                   tied = c(d$cases, d$controls))
  options <- jaspTools::analysisOptions("rocCurveBayesian")
  options$outcome <- "outcome"
  options$positiveLevel <- "positive"
  options$tests <- list("tied")
  options$setSeed <- TRUE
  options$seed <- 1
  options$samples <- 250
  options$binormalPlot <- TRUE
  options$binormalPlotBand <- TRUE
  options$binormalPlotBandLevel <- 0.99
  set.seed(1)
  fit <- hdBnFit(d$cases, d$controls, "higher", 0.707, 250)
  # S alpha / 2: 4 x 250 x 0.005 = 5 at the user's samples; 4 x 1,000 x 0.005 = 20 after the extension (not below 20).
  expect_equal(fit$samples, 1000)
  res <- jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)
  texts <- vapply(res$results$aucTable$footnotes, function(f) paste(unlist(f$text), collapse = " "), character(1))
  expect_false(any(grepl("the band of the binormal plot", texts, fixed = TRUE)))
  # At 99.9% it still rests on few draws (4 x 1,000 x 0.0005 = 2).
  options$binormalPlotBandLevel <- 0.999
  res <- jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)
  texts <- vapply(res$results$aucTable$footnotes, function(f) paste(unlist(f$text), collapse = " "), character(1))
  expect_true("tied: the band of the binormal plot at 99.9% rests on few posterior draws and may be imprecise. Increase the number of samples." %in% texts)
})

test_that("T1: with only the binormal plot on, the AUC table states the samples of an extended run", {
  d <- hdThree()
  df <- data.frame(outcome = factor(rep(c("positive", "negative"), each = 20), levels = c("negative", "positive")),
                   tied = c(d$cases, d$controls))
  options <- jaspTools::analysisOptions("rocCurveBayesian")
  options$outcome <- "outcome"
  options$positiveLevel <- "positive"
  options$tests <- list("tied")
  options$setSeed <- TRUE
  options$seed <- 1
  options$samples <- 250
  options$binormalPlot <- TRUE
  note <- "tied: most values are tied, so the binormal model was run longer: 4 chains of 1,000 samples each."
  notesOf <- function(el) do.call(rbind, lapply(el$footnotes, function(f) data.frame(
    text = paste(unlist(f$text), collapse = " "), row = if (length(f$rows)) unlist(f$rows)[1] else NA_character_,
    col = if (length(f$cols)) unlist(f$cols)[1] else NA_character_, stringsAsFactors = FALSE)))
  res <- jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)
  notes <- notesOf(res$results$aucTable)
  expect_true(note %in% notes$text)
  expect_identical(notes$row[notes$text == note], "tied")
  expect_identical(notes$col[notes$text == note], "marker")
  # With the slope table on, the note is in the slope table only.
  options$binormalSlopeTable <- TRUE
  res <- jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)
  expect_false(note %in% notesOf(res$results$aucTable)$text)
  slope <- res[["results"]][["assumptionChecks"]][["collection"]][["assumptionChecks_binormalSlopeTable"]]
  expect_true(note %in% notesOf(slope)$text)
  # Plot off: no samples note anywhere in the AUC table.
  options$binormalPlot <- FALSE
  options$binormalSlopeTable <- FALSE
  res <- jaspTools::runAnalysis("rocCurveBayesian", df, options, quiet = TRUE)
  expect_false(any(grepl("run longer", notesOf(res$results$aucTable)$text, fixed = TRUE)))
})
