# Validation of the cut-off table of the Bayesian ROC Curve (R/rocCurveBayesian-cutoff.R, with the weights of
# .rocBayesBootstrapLoop in R/rocCurveBayesian-bootstrap.R) against references computed without the module's code:
# the rows of dev/interface.md, "Validation (Bayesian)", "Cut-off table", the simulation-based calibration of the
# Beta parts ("Simulation-based calibration of the Beta parts"), and, for the cut-off numbers, the MCSE estimates and the tail
# rule of "Monte Carlo error and digits". Like bayes-model.R, it runs the module's code: that is the code under test.
#
# The references:
#   - a re-implementation of the "optimal" draws in base R, written from the spec: one loop over every threshold per
#     draw, with the weights drawn one draw at a time (rexp(n), then rexp(m));
#   - ROCnReg 1.0-9, compute.threshold.YI.pooledROC.BB, run on the weights of pooledROC.BB after the same set.seed
#     (its own code, with the per-draw results returned instead of their summary), tie-free data;
#   - spatstat.univar's ewcdf, the weighted empirical CDFs that ROCnReg uses (ROCnReg R/pooledROC.BB.R and
#     R/compute.threshold.YI.pooledROC.BB.R at the CRAN mirror commit 9afa291b8ac265da36fb97043c032512020d502f),
#     for the closest-to-(0, 1) and the fixed criteria;
#   - bayes-beta.R: the exact posterior CDFs of PPV, NPV, LR+, LR- and J by integration, and qbeta with a second
#     route by integration and uniroot for the sensitivity and specificity;
#   - cutoffs.R: the thresholds (midpoints, -Inf and Inf) and the classical criteria with ties kept.
#
# Run from the repository root in the JASP Flatpak's R, with the module installed in a library of its own and
# ROCnReg in a private library (it is not in the JASP R):
#   flatpak run --filesystem=$HOME/Apps --command=Rscript org.jaspstats.JASP --vanilla -e \
#     '.libPaths(c("<module lib>", "<ROCnReg lib>", "<ROCnReg stub lib>", "/app/Modules/module_libs/jaspMetaAnalysis",
#                  .libPaths())); source("dev/validation/bayes-cutoff.R")'
# Settings by environment variable: CUTOFF_SBC_REPS (replications per SBC setting, default 10000), CUTOFF_MCSE_RUNS
# (runs of the MCSE check, default 500), CUTOFF_OUT (folder for bayes-cutoff-values.csv; default dev/validation).
# Each gate prints PASS or FAIL; the script stops with an error at the end if any gate failed. It also writes
# tests/testthat/bayes-cutoff-reference.csv, the exact quantiles the tests read.

local({
  env <- function(name, default) { v <- Sys.getenv(name); if (nzchar(v)) v else default }
  sbcReps  <- as.integer(env("CUTOFF_SBC_REPS", "10000"))
  mcseRuns <- as.integer(env("CUTOFF_MCSE_RUNS", "500"))
  outDir   <- env("CUTOFF_OUT", file.path("dev", "validation"))

  suppressPackageStartupMessages(library(jaspDiagnosticAccuracy))
  mod <- function(name) utils::getFromNamespace(name, "jaspDiagnosticAccuracy")
  optimalDraws  <- mod(".rocBayesCutoffOptimalDraws")
  observedDraws <- mod(".rocBayesCutoffObservedDraws")
  statistics    <- mod(".rocBayesCutoffStatistics")
  quantiles     <- mod(".rocBayesCutoffQuantiles")
  rates         <- mod(".rocBayesCutoffRates")
  choose        <- mod(".rocBayesCutoffChoose")
  grid          <- mod(".rocBayesCutoffGrid")
  selectCutoff  <- mod(".rocSelectCutoff")
  fitMarker     <- mod(".rocFitMarker")

  ref <- new.env()
  sys.source(file.path("dev", "validation", "bayes-beta.R"), envir = ref)
  sys.source(file.path("dev", "validation", "cutoffs.R"), envir = ref)
  hasRocnreg <- requireNamespace("ROCnReg", quietly = TRUE) && requireNamespace("spatstat.univar", quietly = TRUE)

  failures <- 0L
  nGates <- 0L
  values <- list()
  put <- function(id, value, source) values[[length(values) + 1]] <<- data.frame(id = id, value = value, source = source)
  gate <- function(ok, what, detail = "") {
    nGates <<- nGates + 1L
    if (!isTRUE(ok)) failures <<- failures + 1L
    cat(if (isTRUE(ok)) "PASS" else "FAIL", what, if (nzchar(detail)) paste0("(", detail, ")"), "\n")
  }
  section <- function(title) cat("\n==", title, "\n")

  # Data ----
  asah <- utils::read.csv(file.path("tests", "testthat", "aSAH.csv"), stringsAsFactors = FALSE)
  hm <- utils::read.csv(file.path("tests", "testthat", "hanleyMcNeil1982.csv"), stringsAsFactors = FALSE)
  set.seed(20261203)
  tieFree <- list(cases = round(stats::rnorm(30, 1), 6), controls = round(stats::rnorm(40), 6))
  stopifnot(length(unique(c(tieFree$cases, tieFree$controls))) == 70)
  markers <- list(
    s100b    = list(cases = asah$s100b[asah$outcome == "Poor"], controls = asah$s100b[asah$outcome == "Good"]),
    ndka     = list(cases = asah$ndka[asah$outcome == "Poor"],  controls = asah$ndka[asah$outcome == "Good"]),
    hanley   = list(cases = hm$rating[hm$status == "abnormal"], controls = hm$rating[hm$status == "normal"]),
    tieFree  = tieFree,
    oneCase  = list(cases = 0.3, controls = round(stats::rnorm(15), 6)),
    smallTieFree = list(cases = c(0.8, 1.9, 2.4, 0.1, 3.3), controls = c(0.2, -1.1, 0.5, 1.2, -0.4, 2.0, 0.9)),
    inverted = list(cases = 1:10, controls = 11:30))

  # The module's per-marker info (the classical fit gives the pROC thresholds).
  info <- function(mk, direction) {
    y <- c(rep("p", length(mk$cases)), rep("n", length(mk$controls)))
    fitMarker(c(mk$cases, mk$controls), y, "p", "n", if (direction == "lower") ">" else "<", "marker")
  }

  # Row 1 (1): re-implementation of the "optimal" draws ----
  # Written from "One draw, and the draw order" and "optimal": per draw rexp(n) for the controls and rexp(m) for the
  # cases, normalised; every pROC threshold (cutoffs.R: midpoints, -Inf, Inf); rates as direct weighted sums with
  # the classical rule; the criterion with the spec's tie rules, written as loops.
  refOptimal <- function(mk, direction, criterion, value, B) {
    x <- mk$cases; y <- mk$controls; m <- length(x); n <- length(y)
    t <- ref$coThresholds(c(x, y)); K <- length(t)
    pos <- function(v, tk) if (direction == "higher") v >= tk else v <= tk
    out <- data.frame(t = numeric(B), se = numeric(B), fpr = numeric(B), tie = logical(B))
    for (b in seq_len(B)) {
      e0 <- stats::rexp(n); e1 <- stats::rexp(m)
      q <- e0 / sum(e0); p <- e1 / sum(e1)
      # A rate is 1 exactly when every value of the class is positive (the weights sum to 1), 0 when none is.
      rate <- function(v, w, tk) { k <- pos(v, tk); if (all(k)) 1 else sum(w[k]) }
      tpr <- vapply(t, function(tk) rate(x, p, tk), 0)
      fpr <- vapply(t, function(tk) rate(y, q, tk), 0)
      cand <- seq_len(K)
      # The outer pair is one candidate: the threshold where everyone is positive (-Inf under "higher", Inf under
      # "lower"; decision Q2 of "Cut-off table statistics (2026-12-03)").
      nobody <- if (direction == "higher") K else 1
      if (criterion %in% c("youden", "closestTopLeft")) cand <- cand[-nobody]
      better <- function(i, j) {   # is candidate i strictly better than j?
        switch(criterion,
          youden = (tpr[i] - fpr[i]) > (tpr[j] - fpr[j]),
          closestTopLeft = ((1 - tpr[i])^2 + fpr[i]^2) < ((1 - tpr[j])^2 + fpr[j]^2),
          fixedSensitivity = (-fpr[i] > -fpr[j]) || (fpr[i] == fpr[j] && tpr[i] > tpr[j]),
          fixedSpecificity = (tpr[i] > tpr[j]) || (tpr[i] == tpr[j] && fpr[i] < fpr[j]))
      }
      if (criterion == "fixedSensitivity") cand <- cand[tpr[cand] >= value]
      if (criterion == "fixedSpecificity") cand <- cand[(1 - fpr[cand]) >= value]
      best <- cand[1]
      for (i in cand[-1]) if (better(i, best)) best <- i
      tied <- sum(vapply(cand, function(i) !better(best, i) && !better(i, best), TRUE)) > 1
      out[b, ] <- list(t[best], tpr[best], fpr[best], tied)
    }
    out
  }

  section("Row 1 (1): optimal draws against a loop over every threshold")
  B1 <- 400L
  for (nm in c("s100b", "ndka", "hanley", "oneCase", "inverted")) for (direction in c("higher", "lower")) {
    for (criterion in c("youden", "closestTopLeft", "fixedSensitivity", "fixedSpecificity")) {
      value <- if (criterion == "fixedSensitivity") 0.8 else if (criterion == "fixedSpecificity") 0.7 else NA
      set.seed(11); md <- optimalDraws(info(markers[[nm]], direction), direction, criterion, value, 0.3, B1)
      set.seed(11); rd <- refOptimal(markers[[nm]], direction, criterion, value, B1)
      err <- max(abs(md$se - rd$se), abs(md$fpr - rd$fpr), abs((md$se - md$fpr) - (rd$se - rd$fpr)))
      gate(identical(md$threshold, rd$t) && err <= 1e-12 && md$ties == sum(rd$tie),
           sprintf("optimal %s %s %s: threshold, se_b, sp_b, J_b and ties per draw", nm, direction, criterion),
           sprintf("max error %.2g, ties %d", err, md$ties))
    }
  }

  # Row 1 (2): ROCnReg ----
  section("Row 1 (2): optimal Youden draws against ROCnReg 1.0-9")
  if (!hasRocnreg) {
    gate(FALSE, "ROCnReg and spatstat.univar are installed")
  } else {
    # compute.threshold.YI.pooledROC.BB with its per-draw results returned (the statement that starts the summary,
    # alpha <- (1 - ci.level) / 2, is replaced by the return).
    rocnYI <- utils::getFromNamespace("compute.threshold.YI.pooledROC.BB", "ROCnReg")
    bd <- body(rocnYI)
    at <- which(vapply(as.list(bd), function(e) identical(deparse(e)[1], "alpha <- (1 - ci.level)/2"), TRUE))
    stopifnot(length(at) == 1)
    bd[[at]] <- quote(return(list(thresholds.s = thresholds.s, YI.s = YI.s, TPF.s = TPF.s, FPF.s = FPF.s)))
    body(rocnYI) <- bd
    B2 <- 2000L
    # Not one case: with a single case ROCnReg keeps its weights as a vector, and its Youden function stops.
    for (direction in c("higher", "lower")) for (nm in c("tieFree", "smallTieFree")) {
      mk <- markers[[nm]]
      sgn <- if (direction == "lower") -1 else 1
      d <- data.frame(y = sgn * c(mk$cases, mk$controls), g = c(rep(1, length(mk$cases)), rep(0, length(mk$controls))))
      set.seed(5); fit <- ROCnReg::pooledROC.BB(marker = "y", group = "g", tag.h = 0, data = d, B = B2)
      rr <- rocnYI(fit)
      set.seed(5); md <- optimalDraws(info(mk, direction), direction, "youden", NA, 0.3, B2)
      # Weights: ROCnReg keeps them (h: controls, d: cases); the module's are re-drawn with the same generator.
      set.seed(5); wq <- matrix(0, length(mk$controls), B2); wp <- matrix(0, length(mk$cases), B2)
      for (b in seq_len(B2)) { e0 <- stats::rexp(length(mk$controls)); e1 <- stats::rexp(length(mk$cases)); wq[, b] <- e0 / sum(e0); wp[, b] <- e1 / sum(e1) }
      gate(max(abs(fit$weights$h - wq), abs(fit$weights$d - wp)) <= 1e-15,
           sprintf("ROCnReg %s %s: the weights follow the spec's draw order", nm, direction))
      v <- sort(unique(d$y))
      # ROCnReg's threshold is an observed value v, positive above v; the module's is the midpoint above v.
      mapped <- vapply(rr$thresholds.s, function(c0) { i <- match(c0, v); if (i == length(v)) Inf else (v[i] + v[i + 1]) / 2 }, 0)
      mapped <- sgn * mapped
      ok <- rr$YI.s > 0
      err <- max(abs(rr$YI.s - (md$se - md$fpr)), abs(rr$TPF.s[ok] - md$se[ok]), abs(rr$FPF.s[ok] - md$fpr[ok]))
      gate(err <= 1e-12 && isTRUE(all.equal(mapped[ok], md$threshold[ok], tolerance = 1e-12)),
           sprintf("ROCnReg %s %s: YI.s = J_b, TPF.s = se_b, FPF.s = 1 - sp_b, threshold maps to the midpoint", nm, direction),
           sprintf("max error %.2g; %d draws with J = 0 compared on J only", err, sum(!ok)))
    }
  }

  # Row 1 (3): the fixed criteria and closest to (0, 1) from ROCnReg's weighted CDFs ----
  section("Row 1 (3): optimal fixed and closest criteria from the weighted CDFs (spatstat.univar::ewcdf)")
  if (hasRocnreg) {
    B3 <- 500L
    for (nm in c("tieFree", "s100b")) for (criterion in c("closestTopLeft", "fixedSensitivity", "fixedSpecificity")) {
      mk <- markers[[nm]]; value <- if (criterion == "fixedSensitivity") 0.85 else 0.75
      set.seed(9); md <- optimalDraws(info(mk, "higher"), "higher", criterion, value, 0.3, B3)
      set.seed(9)
      v <- sort(unique(c(mk$cases, mk$controls))); cs <- c(-Inf, v)
      tt <- c(-Inf, (v[-length(v)] + v[-1]) / 2, Inf)   # the module threshold of each c: positive above c
      bad <- 0
      for (b in seq_len(B3)) {
        e0 <- stats::rexp(length(mk$controls)); e1 <- stats::rexp(length(mk$cases))
        F0 <- spatstat.univar::ewcdf(mk$controls, e0 / sum(e0)); F1 <- spatstat.univar::ewcdf(mk$cases, e1 / sum(e1))
        # Positive above c; at c = -Inf and below every value of a class the rate is 1 exactly, above them 0.
        TPF <- ifelse(cs < min(mk$cases), 1, 1 - F1(cs)); FPF <- ifelse(cs < min(mk$controls), 1, 1 - F0(cs))
        TPF[cs >= max(mk$cases)] <- 0; FPF[cs >= max(mk$controls)] <- 0
        k <- switch(criterion,
          closestTopLeft = { d <- ((1 - TPF)^2 + FPF^2)[-length(cs)]; which(d == min(d))[1] },
          fixedSensitivity = { e <- which(TPF >= value); e <- e[FPF[e] == min(FPF[e])]; e[TPF[e] == max(TPF[e])][1] },
          fixedSpecificity = { e <- which(1 - FPF >= value); e <- e[TPF[e] == max(TPF[e])]; e[FPF[e] == min(FPF[e])][1] })
        if (abs(TPF[k] - md$se[b]) > 1e-12 || abs(FPF[k] - md$fpr[b]) > 1e-12 || tt[k] != md$threshold[b]) bad <- bad + 1
      }
      gate(bad == 0, sprintf("ewcdf %s %s: threshold, se_b and sp_b per draw", nm, criterion), sprintf("%d of %d draws differ", bad, B3))
    }
  }

  # Row 1 (3b): ROCnReg's FPF function for fixed specificity ----
  # compute.threshold.FPF.pooledROC.BB takes the type 1 quantile of the weighted control CDF at 1 - FPF: the lowest
  # control value c with specificity F0(c) >= 1 - FPF, positive above c. Its TPF.s is the largest sensitivity among
  # the thresholds with specificity >= 1 - FPF, the first key of the module's fixed specificity criterion, so TPF.s
  # must equal se_b in every draw (the second key, the largest specificity, can move the module's threshold up past
  # further controls, so the thresholds are not compared). ROCnReg's TPF function takes the threshold with TPF at
  # most the target (the type 1 quantile of F1 at 1 - TPF), not at least, so it does not match fixed sensitivity
  # and is not used.
  section("Row 1 (3b): optimal fixed specificity against ROCnReg's FPF function")
  if (hasRocnreg) {
    rocnFPF <- utils::getFromNamespace("compute.threshold.FPF.pooledROC.BB", "ROCnReg")
    bd <- body(rocnFPF)
    at <- which(vapply(as.list(bd), function(e) grepl("^thresholds <- matrix", deparse(e)[1]), TRUE))
    stopifnot(length(at) == 1)
    bd[[at]] <- quote(return(list(thresholds.s = as.numeric(thresholds.s), TPF.s = as.numeric(TPF.s))))
    body(rocnFPF) <- bd
    for (nm in c("tieFree", "smallTieFree")) for (spec in c(0.7, 0.9)) {
      mk <- markers[[nm]]
      d <- data.frame(y = c(mk$cases, mk$controls), g = c(rep(1, length(mk$cases)), rep(0, length(mk$controls))))
      set.seed(6); fit <- ROCnReg::pooledROC.BB(marker = "y", group = "g", tag.h = 0, data = d, B = 1000L)
      rr <- rocnFPF(fit, FPF = 1 - spec)
      set.seed(6); md <- optimalDraws(info(mk, "higher"), "higher", "fixedSpecificity", spec, 0.3, 1000L)
      err <- max(abs(rr$TPF.s - md$se))
      gate(err <= 1e-12, sprintf("ROCnReg FPF function, %s, specificity >= %g: TPF.s = se_b", nm, spec), sprintf("max error %.2g", err))
    }
  }

  # Row 1 (4): with all weights equal, the classical selection ----
  section("Row 1 (4): equal weights give the classical threshold")
  for (nm in c("s100b", "ndka", "hanley")) for (direction in c("higher", "lower")) {
    for (criterion in c("youden", "closestTopLeft", "fixedSensitivity", "fixedSpecificity")) {
      value <- if (criterion == "fixedSensitivity") 0.8 else if (criterion == "fixedSpecificity") 0.7 else NA
      inf <- info(markers[[nm]], direction)
      g <- grid(inf, direction); K <- length(g$thresholds)
      m <- length(inf$cases); n <- length(inf$controls)
      tpr <- rates(matrix(1 / m, m, 1), g$caseGroup, K, direction)
      fpr <- rates(matrix(1 / n, n, 1), g$controlGroup, K, direction)
      pick <- choose(tpr, fpr, criterion, value, direction)
      opts <- list(cutoffCriterion = criterion, fixedSensitivityValue = value, fixedSpecificityValue = value, direction = direction)
      classical <- min(selectCutoff(inf, opts)$threshold)
      # The reference with ties kept (cutoffs.R), on the same data.
      x <- c(inf$cases, inf$controls); isCase <- c(rep(TRUE, m), rep(FALSE, n))
      refT <- ref$coThresholds(x)
      cnt <- t(vapply(refT, function(tk) ref$coCounts(x, isCase, tk, direction), numeric(4)))
      se <- cnt[, "TP"] / m; sp <- cnt[, "TN"] / n
      keep <- switch(criterion,
        youden = { j <- cnt[, "TP"] * n + cnt[, "TN"] * m; j == max(j) },
        closestTopLeft = { d <- (cnt[, "FN"] * n)^2 + (cnt[, "FP"] * m)^2; d == min(d) },
        fixedSensitivity = { e <- se >= value; k <- e & cnt[, "TN"] == max(cnt[e, "TN"]); k & cnt[, "TP"] == max(cnt[k, "TP"]) },
        fixedSpecificity = { e <- sp >= value; k <- e & cnt[, "TP"] == max(cnt[e, "TP"]); k & cnt[, "TN"] == max(cnt[k, "TN"]) })
      refLowest <- min(refT[keep])
      # With equal weights the rates are sums of 1/m and 1/n in floating point, so a classical tie can be broken
      # by rounding; the module's choice must then be one of the tied thresholds.
      gate(g$thresholds[pick$idx] %in% refT[keep] && classical == refLowest,
           sprintf("equal weights %s %s %s", nm, direction, criterion),
           sprintf("module %.6g, classical lowest %.6g, tied %d", g$thresholds[pick$idx], refLowest, sum(keep)))
    }
  }

  # Row 2: ties ----
  section("Row 2: the outer-threshold rule and the tie count")
  for (criterion in c("youden", "closestTopLeft")) {
    set.seed(3); md <- optimalDraws(info(markers$inverted, "higher"), "higher", criterion, NA, NULL, 4000L)
    gate(all(md$threshold == -Inf) && all(md$outer) && md$ties == 0 && all(md$se - md$fpr == 0),
         sprintf("inverted marker, %s: every draw takes -Inf, J_b = 0, no other tie", criterion))
  }
  # A hand-made tie: two interior thresholds with the same J in a draw are counted, the lowest is used.
  tprH <- matrix(c(1, 0.8, 0.6, 0, 1, 0.9, 0.5, 0), nrow = 2, byrow = TRUE)
  fprH <- matrix(c(1, 0.3, 0.1, 0, 1, 0.2, 0.2, 0), nrow = 2, byrow = TRUE)
  pk <- choose(tprH, fprH, "youden", NA)
  gate(identical(pk$idx, c(2L, 2L)) && identical(pk$tie, c(TRUE, FALSE)), "hand-made tie: counted, lowest used")

  # Row 3: AUC = 0.5 ----
  section("Row 3: optimal at AUC = 0.5 (identical class distributions), reported")
  for (size in c(20, 100)) {
    set.seed(21); mk <- list(cases = stats::rnorm(size), controls = stats::rnorm(size))
    set.seed(4); md <- optimalDraws(info(mk, "higher"), "higher", "youden", NA, NULL, 10000L)
    J <- md$se - md$fpr
    qJ <- stats::quantile(J, c(0.025, 0.5, 0.975), type = 7, names = FALSE)
    qt <- stats::quantile(md$threshold, c(0.025, 0.5, 0.975), type = 1, names = FALSE)
    cat(sprintf("m = n = %d: J* median %.3f, 95%% interval %.3f to %.3f; best threshold median %.3f (%.3f to %.3f); outer share %.4f\n",
                size, qJ[2], qJ[1], qJ[3], qt[2], qt[1], qt[3], mean(md$outer)))
    put(sprintf("auc05.n%d.J.q%s", size, c("0.025", "0.5", "0.975")), qJ, "reported")
    put(sprintf("auc05.n%d.threshold.q%s", size, c("0.025", "0.5", "0.975")), qt, "reported")
    put(sprintf("auc05.n%d.outerShare", size), mean(md$outer), "reported")
  }

  # Rows 4 to 6: the "observed" posteriors ----
  section("Rows 4 to 6: observed sensitivity and specificity (qbeta, integration) and PPV, NPV, LR+, LR-, J (exact CDF)")
  sets <- list(
    s100bYouden      = list(TP = 26, FN = 15, TN = 58, FP = 14, priors = list(c(1, 1), c(0.5, 0.5))),
    wfns4.5          = list(TP = 18, FN = 23, TN = 68, FP = 4,  priors = list(c(1, 1))),
    s100bLowerYouden = list(TP = 1,  FN = 40, TN = 72, FP = 0,  priors = list(c(1, 1))),
    small            = list(TP = 3,  FN = 0,  TN = 2,  FP = 1,  priors = list(c(1, 1), c(0.5, 0.5))))
  levels <- c(0.5, 0.9, 0.95, 0.999)
  Bo <- 10000L
  testRef <- list()
  for (nm in names(sets)) for (pr in sets[[nm]]$priors) {
    s <- sets[[nm]]; sh <- ref$btShapes(s$TP, s$FN, s$TN, s$FP, pr[1], pr[2])
    tag <- sprintf("%s.a%g.b%g", nm, pr[1], pr[2])
    for (lev in levels) {
      al <- c(0.5, (1 - lev) / 2, (1 + lev) / 2)
      for (st in c("se", "sp")) {
        q1 <- stats::qbeta(al, sh[[st]][1], sh[[st]][2])
        q2 <- vapply(al, function(a) ref$btQuantileByIntegration(sh[[st]][1], sh[[st]][2], a), 0)
        gate(all(abs(q1 - q2) <= 1e-8 * pmax(q1, 1e-300)), sprintf("%s %s level %g: qbeta = integration + uniroot", tag, st, lev))
        testRef[[length(testRef) + 1]] <- data.frame(id = sprintf("%s.%s.l%g.%s", tag, st, lev, c("median", "lower", "upper")), value = q1)
      }
      for (pi in list(0.1, 0.3, "sample")) {
        ptag <- if (is.numeric(pi)) sprintf("prev%g", pi) else "prevSample"
        set.seed(17); dr <- observedDraws(s$TP, s$FN, s$TN, s$FP, pr[1], pr[2], if (is.numeric(pi)) pi else NULL, Bo)
        st <- statistics(dr, "observed")
        names(st) <- c("se", "sp", "PPV", "NPV", "LRplus", "LRminus", "J")
        use <- if (is.numeric(pi)) c("PPV", "NPV", "LRplus", "LRminus", "J") else c("PPV", "NPV")
        for (stt in use) {
          qq <- quantiles(st[[stt]], lev)$value
          Fq <- vapply(qq, function(v) ref$btCdf(stt, v, sh, pi), 0)
          tol <- 4 * sqrt(al * (1 - al) / Bo)
          gate(all(abs(Fq - al) <= tol), sprintf("%s %s %s level %g: exact CDF at the module's median and limits", tag, ptag, stt, lev),
               sprintf("F - alpha: %s", paste(sprintf("%.2g", Fq - al), collapse = ", ")))
        }
      }
    }
  }
  # Exact quantiles for the tests (s100b at Youden, aSAH, the default prior, fixed prevalence 0.1 and sample).
  sh <- ref$btShapes(26, 15, 58, 14, 1, 1)
  for (pi in list(0.1, "sample")) {
    ptag <- if (is.numeric(pi)) "prev0.1" else "prevSample"
    set.seed(17); dr <- observedDraws(26, 15, 58, 14, 1, 1, if (is.numeric(pi)) pi else NULL, 1e5)
    st <- statistics(dr, "observed"); names(st) <- c("se", "sp", "PPV", "NPV", "LRplus", "LRminus", "J")
    use <- if (is.numeric(pi)) c("PPV", "NPV", "LRplus", "LRminus", "J") else c("PPV", "NPV")
    for (stt in use) for (k in 1:3) {
      a <- c(0.5, 0.025, 0.975)[k]
      qe <- ref$btQuantile(stt, a, sh, pi, start = stats::quantile(st[[stt]], a, type = 7, names = FALSE))
      testRef[[length(testRef) + 1]] <- data.frame(id = sprintf("s100bYouden.a1.b1.%s.%s.%s", ptag, stt, c("median", "lower", "upper")[k]), value = qe)
    }
  }
  testRef <- do.call(rbind, testRef)
  utils::write.csv(testRef, file.path("tests", "testthat", "bayes-cutoff-reference.csv"), row.names = FALSE)
  for (i in seq_len(nrow(testRef))) put(testRef$id[i], testRef$value[i], "qbeta or integrate + uniroot")

  # Row 7: the draws, re-implemented with the same rbeta order ----
  section("Row 7: observed draws against a re-implementation of the rbeta order")
  refObserved <- function(TP, FN, TN, FP, a, b, prev, B) {
    # dev/interface.md, "observed", Monte Carlo draws: the side with the smaller shape, se then sp then pi.
    if (FN + b < TP + a) { fnr <- stats::rbeta(B, FN + b, TP + a); se <- 1 - fnr } else { se <- stats::rbeta(B, TP + a, FN + b); fnr <- 1 - se }
    if (FP + b < TN + a) { fpr <- stats::rbeta(B, FP + b, TN + a); sp <- 1 - fpr } else { sp <- stats::rbeta(B, TN + a, FP + b); fpr <- 1 - sp }
    pi <- if (is.null(prev)) stats::rbeta(B, TP + FN + a, TN + FP + b) else rep(prev, B)
    cbind(se = se, sp = sp, ppv = pi * se / (pi * se + (1 - pi) * fpr), npv = (1 - pi) * sp / ((1 - pi) * sp + pi * fnr),
          lrp = se / fpr, lrn = fnr / sp, j = 1 - fnr - fpr)
  }
  for (nm in names(sets)) for (prev in list(NULL, 0.2)) {
    s <- sets[[nm]]
    set.seed(8); md <- do.call(cbind, statistics(observedDraws(s$TP, s$FN, s$TN, s$FP, 1, 1, prev, 5000L), "observed"))
    set.seed(8); rd <- refObserved(s$TP, s$FN, s$TN, s$FP, 1, 1, prev, 5000L)
    err <- max(abs(md - rd) / pmax(1, abs(rd)))
    gate(err <= 1e-12, sprintf("draws %s, prevalence %s", nm, if (is.null(prev)) "sample" else prev), sprintf("max relative error %.2g", err))
  }

  # Row 8: small priors ----
  section("Row 8: small priors, no drawn value exactly 0 in 10^6")
  for (cnt in list(c(0, 10, 10, 0), c(10, 0, 0, 10), c(0, 1, 1, 0), c(1, 0, 0, 1))) {
    set.seed(1); dr <- observedDraws(cnt[1], cnt[2], cnt[3], cnt[4], 0.1, 0.1, NULL, 1e6)
    # Zeros on both sides: the error rates (used as divisors) and the drawn side, se or sp, when it is the one drawn.
    zeros <- sum(dr$fnr == 0) + sum(dr$fpr == 0) + sum(dr$se == 0) + sum(dr$sp == 0)
    gate(zeros == 0, sprintf("a = b = 0.1, TP %d FN %d TN %d FP %d: no se, sp, fnr or fpr exactly 0", cnt[1], cnt[2], cnt[3], cnt[4]),
         sprintf("se exactly 1 in %.2f%% of draws, sp in %.2f%%", 100 * mean(dr$se == 1), 100 * mean(dr$sp == 1)))
  }

  # Simulation-based calibration of the Beta parts ----
  section(sprintf("Simulation-based calibration, %d replications per setting", sbcReps))
  sbcGate <- function(ranks, what) {
    counts <- tabulate(ranks %/% 50 + 1, 20)
    p <- stats::chisq.test(counts)$p.value
    gate(p > 0.001, what, sprintf("chi-square p = %.3g", p))
    put(paste0("sbc.", gsub(" ", "", what)), p, "chi-square p, 20 bins")
  }
  for (pr in list(c(1, 1), c(0.5, 0.5), c(0.1, 0.1))) for (size in c(5, 30, 200)) {
    a <- pr[1]; b <- pr[2]
    set.seed(1000 + size)
    rk <- matrix(0L, sbcReps, 4, dimnames = list(NULL, c("se", "sp", "PPV", "NPV")))
    for (r in seq_len(sbcReps)) {
      se <- stats::rbeta(1, a, b); sp <- stats::rbeta(1, a, b)
      TP <- stats::rbinom(1, size, se); TN <- stats::rbinom(1, size, sp)
      dr <- observedDraws(TP, size - TP, TN, size - TN, a, b, 0.3, 999L)
      st <- statistics(dr, "observed")
      truth <- c(se, sp, 0.3 * se / (0.3 * se + 0.7 * (1 - sp)), 0.7 * sp / (0.7 * sp + 0.3 * (1 - se)))
      rk[r, ] <- c(sum(st$sensitivity < truth[1]), sum(st$specificity < truth[2]), sum(st$ppv < truth[3]), sum(st$npv < truth[4]))
    }
    for (k in colnames(rk)) sbcGate(rk[, k], sprintf("fixed classes a %g b %g m n %d %s", a, b, size, k))

    set.seed(2000 + size)
    rk <- matrix(0L, sbcReps, 2, dimnames = list(NULL, c("PPV", "NPV")))
    redrawn <- 0
    for (r in seq_len(sbcReps)) {
      repeat {
        pi <- stats::rbeta(1, a, b); m <- stats::rbinom(1, size, pi)
        if (m > 0 && m < size) break
        redrawn <- redrawn + 1
      }
      n <- size - m
      se <- stats::rbeta(1, a, b); sp <- stats::rbeta(1, a, b)
      TP <- stats::rbinom(1, m, se); TN <- stats::rbinom(1, n, sp)
      st <- statistics(observedDraws(TP, m - TP, TN, n - TN, a, b, NULL, 999L), "observed")
      truth <- c(pi * se / (pi * se + (1 - pi) * (1 - sp)), (1 - pi) * sp / ((1 - pi) * sp + pi * (1 - se)))
      rk[r, ] <- c(sum(st$ppv < truth[1]), sum(st$npv < truth[2]))
    }
    cat(sprintf("sample prevalence a %g b %g N %d: %d replications redrawn (m = 0 or n = 0)\n", a, b, size, redrawn))
    put(sprintf("sbc.redrawn.a%g.b%g.N%d", a, b, size), redrawn, "count")
    for (k in colnames(rk)) sbcGate(rk[, k], sprintf("sample prevalence a %g b %g N %d %s", a, b, size, k))
  }

  # MCSE estimates ----
  # For every median and limit of a draw-based row: the SD over runs against the mean reported MCSE (gate 0.85 to
  # 1.15). A limit whose bracket alpha +- 1.96 h reaches a point mass (a value that at least 0.1% of the reference
  # draws take exactly), and every limit of the best threshold (type 1, discrete), is judged instead on the
  # probability scale (decision Q1 of "Cut-off table statistics (2026-12-03)"), by two checks that must both pass:
  # (A) the SD over runs of the share of draws at the edge (below the point mass, or at or below it, whichever is
  # nearer alpha; for the best threshold at its modal value over the runs) against sqrt(P (1 - P) / B), the form of
  # the best threshold's reported MCSE, gate 0.85 to 1.15; (B) in every run the reference CDF at the module's limit brackets alpha within 4 h:
  # F(L-) - 4 h <= alpha <= F(L) + 4 h. The reference is 2 x 10^5 draws with another seed.
  section(sprintf("MCSE estimates: %d runs, samples = 500 (B = 2,000), aSAH s100b and ndka", mcseRuns))
  B <- 2000L
  alphas <- c(median = 0.5, lower = 0.025, upper = 0.975)
  drawStats <- function(est, inf, ch, Bn) {
    if (est == "observed")
      statistics(observedDraws(ch$tp, ch$fn, ch$tn, ch$fp, 1, 1, NULL, Bn), "observed")[c("ppv", "npv", "lrPositive", "lrNegative", "youden")]
    else {
      dr <- optimalDraws(inf, "higher", "youden", NA, NULL, Bn)
      c(list(threshold = dr$threshold), statistics(dr, "optimal"))
    }
  }
  for (est in c("observed", "optimal")) for (nm in c("s100b", "ndka")) {
    inf <- info(markers[[nm]], "higher")
    ch <- selectCutoff(inf, list(cutoffCriterion = "youden"))[1, ]
    set.seed(987654); refSt <- lapply(drawStats(est, inf, ch, 2e5L), function(x) x[!is.nan(x)])
    # The edge value of each limit with a point mass in its bracket (NA: none).
    edge <- list()
    for (st in names(refSt)) for (side in names(alphas)) {
      x <- refSt[[st]]; a <- alphas[[side]]; h <- sqrt(a * (1 - a) / B)
      br <- stats::quantile(x, pmin(1, pmax(0, c(a - 1.96 * h, a + 1.96 * h))), type = 7, names = FALSE)
      inside <- x[x >= br[1] & x <= br[2]]
      # The most frequent exact value (not through table(): its names round to 15 digits).
      v <- NA
      if (length(inside)) {
        u <- unique(inside); cnt <- tabulate(match(inside, u))
        if (max(cnt) / length(x) >= 1e-3) v <- u[which.max(cnt)]
      }
      if (st == "threshold" && is.na(v)) v <- br[1]   # discrete: the edge is set from the runs below
      edge[[paste(st, side)]] <- v
    }
    vals <- list(); mcses <- list(); runs <- list()
    for (r in seq_len(mcseRuns)) {
      set.seed(r)
      st <- drawStats(est, inf, ch, B)
      qs <- lapply(names(st), function(k) quantiles(st[[k]], ciLevel = 0.95, threshold = k == "threshold"))
      names(qs) <- names(st)
      vals[[r]]  <- unlist(lapply(qs, function(q) stats::setNames(if (q$used > 0) q$value else rep(NA, 3), names(alphas))))
      mcses[[r]] <- unlist(lapply(qs, function(q) stats::setNames(if (q$used > 0) q$mcse else rep(NA, 3), names(alphas))))
      runs[[r]] <- lapply(st, function(x) x[!is.nan(x)])
    }
    V <- do.call(rbind, vals); M <- do.call(rbind, mcses)
    for (st in names(refSt)) for (side in names(alphas)) {
      col <- paste(st, side, sep = ".")
      a <- alphas[[side]]; h <- sqrt(a * (1 - a) / B)
      v <- edge[[paste(st, side)]]
      if (st == "threshold") {
        u <- unique(V[, col]); v <- u[which.max(tabulate(match(V[, col], u)))]   # the modal limit over runs, exactly
      }
      if (is.na(v)) {
        if (any(!is.finite(V[, col]))) {
          cat(sprintf("%s %s %s: infinite or undefined in %d runs, not gated\n", est, nm, col, sum(!is.finite(V[, col]))))
          next
        }
        ratio <- stats::sd(V[, col]) / mean(M[, col])
        put(sprintf("mcse.%s.%s.%s", est, nm, col), ratio, "SD over runs / mean MCSE")
        gate(ratio >= 0.85 && ratio <= 1.15, sprintf("MCSE %s %s %s", est, nm, col), sprintf("SD / mean MCSE %.3f", ratio))
        next
      }
      ref <- refSt[[st]]
      Fle <- mean(ref <= v); Flt <- mean(ref < v)
      useLt <- Flt > 0 && Flt < 1 && abs(Flt - a) <= abs(Fle - a)
      P <- if (useLt) Flt else Fle
      share <- vapply(runs, function(rr) { x <- rr[[st]]; if (useLt) mean(x < v) else mean(x <= v) }, 0)
      Bd <- mean(vapply(runs, function(rr) length(rr[[st]]), 0))
      denom <- sqrt(P * (1 - P) / Bd)
      ratioA <- stats::sd(share) / denom
      L <- V[, col]
      okB <- vapply(L, function(l) mean(ref < l) - 4 * h <= a && a <= mean(ref <= l) + 4 * h, TRUE)
      put(sprintf("mcseP.%s.%s.%s.A", est, nm, col), ratioA, "probability scale: SD of the edge share / its MCSE")
      put(sprintf("mcseP.%s.%s.%s.B", est, nm, col), mean(okB), "probability scale: share of runs with F(L) bracketing alpha within 4 h")
      gate(is.finite(ratioA) && ratioA >= 0.85 && ratioA <= 1.15 && all(okB),
           sprintf("MCSE (probability scale) %s %s %s at %s %.6g", est, nm, col, if (useLt) "below" else "at or below", v),
           sprintf("(A) SD / MCSE %.3f with P %.4f; (B) %d of %d runs bracket alpha", ratioA, P, sum(okB), length(okB)))
    }
  }

  dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(do.call(rbind, values), file.path(outDir, "bayes-cutoff-values.csv"), row.names = FALSE)
  cat(sprintf("\n%d gates, %d failed\n", nGates, failures))
  if (failures > 0)
    stop(sprintf("%d of %d gates failed", failures, nGates))
})
