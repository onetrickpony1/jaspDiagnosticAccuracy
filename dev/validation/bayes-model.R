# Validation of the module's model core (R/rocCurveBayesian-sampler.R) against the exact quadrature and against
# independent computations: the rows of dev/interface.md, "Validation (Bayesian)", "The model", that concern the model
# core. Unlike bayes-reference.R, this script runs the module's code: it is the code under test. The references are
# bayes-exact.R (the exact rank likelihood), bayes-reference-values.csv and bayes-robustness-curves.csv (written by
# bayes-reference.R), stats::integrate, and the posterior and logspline packages.
#
# Rows covered:
#   1. Faddeeva function and Voigt profile.
#   2. One-sided pieces psi+_r and psi-_r (trapezoid against integrate, step and range, interpolation).
#   3. BF estimators: y-only (module), g-conditional and logspline on the same draws, many seeds per data set.
#   4. Sampler moves: the hinge moves on and off, against the quadrature; ESS per second and acceptance.
#   5. Robustness curve and the one-sided curve with little mass: the full grid against the exact curves.
#   6. Rhat and tail ESS against posterior on the same series.
#
# Run from the repository root, in an R that has posterior (1.7.0) and logspline, for example the JASP Flatpak's R:
#   flatpak run --filesystem=$PWD --command=Rscript org.jaspstats.JASP --vanilla -e \
#     '.libPaths(c("/app/Modules/module_libs/jaspMetaAnalysis", "/app/Modules/module_libs/jaspTTests", .libPaths()));
#      source("dev/validation/bayes-model.R")'
# Settings by environment variable: BAYES_MODEL_SEEDS (seeds per data set in row 3, default 200),
# BAYES_MODEL_CORES (parallel workers, default 8), BAYES_MODEL_ROWS (for example "1,2,5"; default all),
# BAYES_MODEL_OUT (folder for bayes-model-values.csv and the log; default dev/validation), BAYES_MODEL_RUNS (a saved
# bayes-model-bf-runs.csv: row 3 then reads its fits instead of refitting, and applies its gates to them).
# Each gate prints PASS or FAIL; the script stops with an error at the end if any gate failed.

local({
  env <- function(name, default) { v <- Sys.getenv(name); if (nzchar(v)) v else default }
  nSeeds <- as.integer(env("BAYES_MODEL_SEEDS", "200"))
  cores <- as.integer(env("BAYES_MODEL_CORES", "8"))
  rows <- as.integer(strsplit(env("BAYES_MODEL_ROWS", "1,2,3,4,5,6"), ",")[[1]])
  outDir <- env("BAYES_MODEL_OUT", file.path("dev", "validation"))
  savedRuns <- env("BAYES_MODEL_RUNS", "")
  r0 <- 0.707
  samples <- 2500L

  module <- new.env()
  sys.source(file.path("R", "rocCurveBayesian-sampler.R"), envir = module)
  exact <- new.env()
  sys.source(file.path("dev", "validation", "bayes-exact.R"), envir = exact)
  hasPosterior <- requireNamespace("posterior", quietly = TRUE)
  hasLogspline <- requireNamespace("logspline", quietly = TRUE)
  if (!hasPosterior) stop("bayes-model.R needs the posterior package")

  results <- data.frame(row = character(0), id = character(0), value = numeric(0), stringsAsFactors = FALSE)
  record <- function(row, id, value) {
    ids <- if (length(value) > 1 || !is.null(names(value))) paste(id, names(value), sep = ".") else id
    results <<- rbind(results, data.frame(row = row, id = ids, value = unname(as.numeric(value)), stringsAsFactors = FALSE))
  }
  failures <- character(0)
  gate <- function(ok, what, detail = "") {
    cat(sprintf("  %s  %s%s\n", if (isTRUE(ok)) "PASS" else "FAIL", what, if (nzchar(detail)) paste0(": ", detail) else ""))
    if (!isTRUE(ok)) failures <<- c(failures, what)
  }
  fmt <- function(x, d = 3) formatC(x, digits = d, format = "g")

  refValues <- utils::read.csv(file.path("dev", "validation", "bayes-reference-values.csv"), stringsAsFactors = FALSE)
  ref <- function(id) { i <- match(id, refValues$id); if (is.na(i)) stop("no reference value ", id); refValues$value[i] }
  markerData <- function(marker) {
    parts <- strsplit(marker, ".", fixed = TRUE)[[1]]
    if (parts[1] == "hanleyMcNeil") {
      df <- utils::read.csv(file.path("tests", "testthat", "hanleyMcNeil1982.csv"), stringsAsFactors = FALSE)
      return(list(cases = df$rating[df$status == "abnormal"], controls = df$rating[df$status != "abnormal"]))
    }
    df <- utils::read.csv(file.path("tests", "testthat", paste0("bayes-", parts[1], ".csv")), stringsAsFactors = FALSE)
    list(cases = df[[parts[2]]][df$outcome == "positive"], controls = df[[parts[2]]][df$outcome != "positive"])
  }
  refExact <- function(marker) {
    list(logBF = c(twoSided = ref(paste0(marker, ".logBF10")), greater = ref(paste0(marker, ".logBFplus0")),
                   less = ref(paste0(marker, ".logBFmin0"))),
         quadErr = c(twoSided = ref(paste0(marker, ".quadErr.logBF10")), greater = ref(paste0(marker, ".quadErr.logBFplus0")),
                     less = ref(paste0(marker, ".quadErr.logBFmin0"))),
         q = function(h, a) ref(sprintf("%s.%s.q%s", marker, c(twoSided = "two", greater = "plus", less = "minus")[[h]], format(a))),
         dens = function(h, a) ref(sprintf("%s.%s.dens%s", marker, c(twoSided = "two", greater = "plus", less = "minus")[[h]], format(a))),
         quadErrCdf = function(h) ref(sprintf("%s.quadErr.cdf.%s", marker, c(twoSided = "two", greater = "plus", less = "minus")[[h]])))
  }
  t0All <- proc.time()[["elapsed"]]

  # ------------------------------------------------------------------------------------------------ 1. Faddeeva
  if (1 %in% rows) {
    cat("1. Faddeeva function and Voigt profile\n")
    integralRe <- function(x, y) {
      # Re w(x + iy) = (y / pi) int exp(-t^2) / ((x - t)^2 + y^2) dt, split at the Lorentzian and at the Gaussian.
      f <- function(t) exp(-t^2) / ((x - t)^2 + y^2)
      br <- sort(unique(c(-Inf, min(0, x) - 10, x - 50 * y, x - y, x, x + y, x + 50 * y, max(0, x) + 10, Inf)))
      tot <- 0
      for (k in seq_len(length(br) - 1))
        tot <- tot + stats::integrate(f, br[k], br[k + 1], rel.tol = 1e-13, abs.tol = 0, subdivisions = 5000)$value
      y / pi * tot
    }
    # For |zeta| > 30, the asymptotic series Re w = Re( i / (sqrt(pi) z) sum_k (2k - 1)!! / (2 z^2)^k ), 12 terms.
    asymptoticRe <- function(x, y) {
      z <- complex(real = x, imaginary = y)
      s <- 1 + 0i; term <- 1 + 0i
      for (k in 1:12) { term <- term * (2 * k - 1) / (2 * z^2); s <- s + term }
      Re(1i / (sqrt(pi) * z) * s)
    }
    ys <- c(1e-4, 1e-3, 0.01, 0.1, 1, 3, 7.9, 20, 1e3)
    inner <- expand.grid(x = c(0, 0.5, 2, 4, 5, 6, 7, 7.5, 7.99), y = ys[ys < 8])
    inner <- inner[inner$x^2 + inner$y^2 < 64, ]
    circle <- data.frame(y = c(8e-5, 1e-4, 0.01, 1, 5, 7.9))
    circle$x <- sqrt(64 - circle$y^2) * (1 + 1e-12)
    outerNear <- expand.grid(x = c(8.01, 10, 15, 25), y = c(1e-4, 0.01, 1, 10))
    farPts <- expand.grid(x = c(40, 1e3, 1e5, 1e8), y = c(1e-4, 1, 1e3))
    errOf <- function(p, refFun) vapply(seq_len(nrow(p)), function(i) {
      a <- module$.rocBayesFaddeevaRe(p$x[i], p$y[i]); b <- refFun(p$x[i], p$y[i]); abs(a / b - 1) }, numeric(1))
    eInner <- max(errOf(inner, integralRe))
    eCircle <- max(errOf(circle[, c("x", "y")], integralRe))
    eOuter <- max(errOf(outerNear, integralRe))
    eFar <- max(errOf(farPts, asymptoticRe))
    record("faddeeva", "maxRelErr", c(weideman = eInner, circle8 = eCircle, cfNear = eOuter, cfFar = eFar))
    gate(max(eInner, eCircle, eOuter, eFar) <= 1e-8, "Re w within 1e-8 relative in every region",
         sprintf("Weideman %s, circle |zeta| = 8 %s, fraction 8 to 30 %s, fraction far %s", fmt(eInner), fmt(eCircle), fmt(eOuter), fmt(eFar)))
    # The Voigt profile against its normal scale mixture over log g (independent of w).
    mixture <- function(d, r, s) {
      f <- function(lg) { g <- exp(lg); exp(stats::dnorm(d, 0, sqrt(s^2 + g), log = TRUE) + 0.5 * log(r^2 / 2) - lgamma(0.5) - 0.5 * lg - r^2 / (2 * g)) }
      stats::integrate(f, log(r^2) - 30, 40, rel.tol = 1e-11, subdivisions = 5000)$value
    }
    cases <- expand.grid(d = c(0, 0.3, 2, 10), r = c(5e-4, 0.01, 0.707, 2), s = c(0.02, 0.26, 1.41))
    eV <- max(vapply(seq_len(nrow(cases)), function(i) with(cases[i, ], abs(exp(module$.rocBayesLogVoigt(d * s, r, s)) / mixture(d * s, r, s) - 1)), numeric(1)))
    record("faddeeva", "voigtMaxRelErr", eV)
    gate(eV <= 1e-8, "Voigt profile within 1e-8 relative of the scale mixture", fmt(eV))
    tm <- system.time(module$.rocBayesFaddeevaRe(stats::runif(5.35e6, 0, 30), stats::runif(5.35e6, 1e-4, 3)))[["elapsed"]]
    record("faddeeva", "seconds5.35e6", tm)
    cat(sprintf("  time for 5.35 x 10^6 evaluations: %.1f s\n", tm))
  }

  # ------------------------------------------------------------------------------------------ 2. One-sided pieces
  if (2 %in% rows) {
    cat("2. One-sided pieces\n")
    logHalf <- function(d, r, s, sign) {
      f <- function(x) exp((d * sign * x - x^2 / 2) / s^2) * stats::dcauchy(x, 0, r)
      centre <- max(0, sign * d)
      br <- sort(unique(c(0, r, 10 * r, 100 * r, max(0, centre - 8 * s), centre, centre + 8 * s, centre + 40 * s)))
      tot <- 0
      for (k in seq_len(length(br) - 1)) tot <- tot + stats::integrate(f, br[k], br[k + 1], rel.tol = 1e-13, abs.tol = 0, subdivisions = 5000)$value
      tot <- tot + stats::integrate(f, max(br), Inf, rel.tol = 1e-13, subdivisions = 5000)$value
      log(tot)
    }
    # Trapezoid against integrate, |d| up to 6 sigma_d.
    worst <- 0
    for (s in c(0.02, 0.26, 1.41)) for (r in c(5e-4, 0.01, 0.3, 1.5, 2)) {
      d <- s * c(-6, -3, -1, -0.2, 0, 0.1, 0.7, 2, 4.5, 6)
      ex <- vapply(d, function(x) logHalf(x, r, s, 1) - logHalf(x, r, s, -1), numeric(1))
      worst <- max(worst, abs(module$.rocBayesSideLogOdds(d, r, s) - ex))
    }
    record("pieces", "trapezoidVsIntegrate", worst)
    gate(worst <= 1e-7, "trapezoid LO_r within 1e-7 absolute of integrate", fmt(worst))
    # Step and range: a re-implementation of the trapezoid with half the step and a range wider by 8 below and 20 above.
    trapezoid <- function(d, r, s, dMax, step, below, above) {
      u <- seq(log(r^2) - below, max(log(r^2), log(s^2 + dMax^2)) + above, by = step)
      g <- exp(u); s2g <- s^2 + g
      lw <- -0.5 * u - (r^2 / 2) * exp(-u) - 0.5 * log(s2g); lw[c(1, length(u))] <- lw[c(1, length(u))] + log(0.5)
      z <- sqrt(g) / (s * sqrt(s2g))
      vapply(d, function(x) { b <- -x^2 / (2 * s2g) + lw; module$.rocBayesLogSumExp(b + stats::pnorm(x * z, log.p = TRUE)) - module$.rocBayesLogSumExp(b + stats::pnorm(-x * z, log.p = TRUE)) }, numeric(1))
    }
    worst <- 0
    for (s in c(0.02, 0.26, 1.41)) for (r in c(5e-4, 0.01, 0.3, 2)) {
      d <- s * c(-1e7, -1e4, -30, -3, 0.5, 2, 12, 300, 1e5, 1e7)
      a <- module$.rocBayesSideLogOdds(d, r, s)
      b <- trapezoid(d, r, s, max(abs(d)), 0.1, 20, 60)
      worst <- max(worst, abs(a - b) / pmax(1, abs(b)))
    }
    record("pieces", "stepRangeConvergence", worst)
    gate(worst <= 1e-12, "step 0.2 and range converged to 1e-12 relative to max(1, |LO|)", fmt(worst))
    # Interpolation against the trapezoid at the d_s of fitted data sets, every width of a coarse grid.
    worstAbs <- 0; worstRel <- 0; tInt <- 0
    set.seed(2026120201)
    for (marker in c("n20.bf10", "n100split.bf10", "n300.bf1e6", "n20.separated", "hanleyMcNeil.rating")) {
      x <- markerData(marker)
      model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, 1000L)
      s <- sqrt(1 / model$m + 1 / model$n)
      for (r in c(5e-4, 0.002, 0.01, 0.05, 0.3, 1, 2)) {
        direct <- module$.rocBayesSideLogOdds(model$d, r, s)
        tInt <- tInt + system.time(int <- module$.rocBayesSideLogOddsInterpolated(model$d, r, s))[["elapsed"]]
        small <- abs(direct) < 1e4
        if (any(small)) worstAbs <- max(worstAbs, abs(int - direct)[small])
        if (any(!small)) worstRel <- max(worstRel, abs(int / direct - 1)[!small])
      }
    }
    record("pieces", "interpolation", c(absSmall = worstAbs, relLarge = worstRel))
    gate(worstAbs <= 1e-4 && worstRel <= 1e-9, "interpolated LO_r within 1e-4 absolute (|LO| < 10^4) and 1e-9 relative (above)",
         sprintf("%s absolute, %s relative", fmt(worstAbs), fmt(worstRel)))
  }

  # --------------------------------------------------------------------------------- data sets for rows 3 and 4
  # Q1 data sets (the measurements behind the choice of the y-only estimator): built here with fixed seeds, the exact
  # values by bayes-exact.R.
  buildQ1 <- function() {
    target <- function(m, n, logTarget, seed) {
      best <- NULL
      for (k in 1:40) {
        set.seed(seed + k)
        shift <- stats::runif(1, 0, 2)
        v <- round(c(stats::rnorm(m, shift), stats::rnorm(n)), 6)
        isCase <- c(rep(TRUE, m), rep(FALSE, n))
        lb <- exact$bxQuickLogBF(exact$bxGroups(v, isCase))
        if (is.null(best) || abs(lb - logTarget) < abs(best$lb - logTarget)) best <- list(lb = lb, v = v, isCase = isCase)
      }
      list(cases = best$v[best$isCase], controls = best$v[!best$isCase])
    }
    set.seed(2026120210)
    equal0 <- list(cases = round(stats::rnorm(30), 6), controls = round(stats::rnorm(30), 6))
    list(q1.equal0 = equal0, q1.equal350 = target(30, 30, log(350), 2026120220), q1.split6 = target(6, 54, log(3), 2026120230),
         q1.one200 = list(cases = 190.5, controls = 1:200),
         q1.binary = list(cases = c(rep(0, 10), rep(1, 30)), controls = c(rep(0, 30), rep(1, 10))),
         q1.equal1e7 = target(30, 30, log(1e7), 2026120240))
  }
  exactOf <- function(x) {
    g <- exact$bxGroups(c(x$cases, x$controls), c(rep(TRUE, length(x$cases)), rep(FALSE, length(x$controls))))
    e <- exact$bxExact(g, r0 = r0, alphas = c(0.025, 0.5, 0.975), verbose = FALSE)
    list(logBF = c(twoSided = e$lbf[["logBF10"]], greater = e$lbf[["logBFplus0"]], less = e$lbf[["logBFmin0"]]),
         quadErr = setNames(e$quadErr[c("logBF10", "logBFplus0", "logBFmin0")], c("twoSided", "greater", "less")),
         q = function(h, a) e$q[format(a), c(twoSided = "two", greater = "plus", less = "minus")[[h]]],
         quadErrCdf = function(h) e$quadErrCdf[[c(twoSided = "two", greater = "plus", less = "minus")[[h]]]],
         seconds = e$seconds)
  }

  # ------------------------------------------------------------------------------------------- 3. BF estimators
  if (3 %in% rows) {
    cat(sprintf("3. BF estimators (%d seeds per data set, %d workers)\n", nSeeds, cores))
    refMarkers <- c("n20.bfMin", "n20.bf10", "n20.bf1000", "n100.bfMin", "n100.bf1", "n100.bf10", "n100.bf1000",
                    "n100.bf1e6", "n300.bfMin", "n300.bf10", "n300.bf1e6", "n100.bf1e10", "n100.bf1e20", "n300.bf1e10",
                    "n300.bf1e20")
    # Perfect separation at N = 20, with and without ties (the first validation review's cases for the k-hat cut of the
    # imprecise-estimate note): only the note gates apply to them, the other gates are reported.
    separatedMarkers <- c("n20.separated", "n20split.separated", "n20.tiedSeparated")
    refMarkers <- c(refMarkers, separatedMarkers)
    q1 <- buildQ1()
    sets <- c(setNames(lapply(refMarkers, markerData), refMarkers), q1)
    exacts <- c(setNames(lapply(refMarkers, refExact), refMarkers), lapply(q1, exactOf))
    fitOne <- function(name, seed) {
      x <- sets[[name]]
      set.seed(seed)
      t1 <- proc.time()[["elapsed"]]
      model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, samples)
      bf <- module$.rocBayesBayesFactors(model)
      seconds <- proc.time()[["elapsed"]] - t1
      S <- length(model$d)
      sdV <- sqrt(model$V)
      logC0 <- -log(pi * r0)
      # The g-conditional estimator of the earlier draft, on the same draws.
      lt <- stats::dnorm(0, model$M, sdV, log = TRUE)
      lp <- stats::pnorm(model$M / sdV, log.p = TRUE)
      lm <- stats::pnorm(-model$M / sdV, log.p = TRUE)
      g10 <- logC0 - (module$.rocBayesLogSumExp(lt) - log(S))
      gPlus <- g10 + log(2) + module$.rocBayesLogSumExp(lp) - log(S)
      gMinus <- g10 + log(2) + module$.rocBayesLogSumExp(lm) - log(S)
      h0 <- -module$.rocBayesRelative(lt)
      gErr <- 100 * c(module$.rocBayesMcseMean(h0, model$chain), module$.rocBayesMcseMean(h0 + module$.rocBayesRelative(lp), model$chain),
                      module$.rocBayesMcseMean(h0 + module$.rocBayesRelative(lm), model$chain))
      ls <- NA_real_
      if (hasLogspline) ls <- tryCatch({
        fit <- logspline::logspline(model$delta)
        logC0 - log(logspline::dlogspline(0, fit))
      }, error = function(e) NA_real_)
      c(seed = seed, y10 = bf$logBF[["twoSided"]], yPlus = bf$logBF[["greater"]], yMinus = bf$logBF[["less"]],
        yErr10 = bf$error[["twoSided"]], yErrPlus = bf$error[["greater"]], yErrMinus = bf$error[["less"]],
        g10 = g10, gPlus = gPlus, gMinus = gMinus, gErr10 = gErr[1], gErrPlus = gErr[2], gErrMinus = gErr[3],
        ls10 = ls, khat = bf$khat[["t0"]], khatPlus = bf$khat[["xPlus"]], khatMinus = bf$khat[["xMinus"]],
        share = bf$largestShare, sumP = exp(bf$logPPlus) + exp(bf$logPMinus) - 1,
        logPPlus = bf$logPPlus, logPMinus = bf$logPMinus, seconds = seconds,
        rho = stats::var(model$d) / stats::var(model$delta))
    }
    if (nzchar(savedRuns)) {
      runs <- utils::read.csv(savedRuns, stringsAsFactors = FALSE)
      if (!setequal(unique(runs$name), names(sets))) stop("the saved runs do not cover the data sets of row 3")
      cat(sprintf("  %d saved fits read from %s\n", nrow(runs), savedRuns))
    } else {
      jobs <- expand.grid(seed = seq_len(nSeeds), name = names(sets), stringsAsFactors = FALSE)
      t1 <- proc.time()[["elapsed"]]
      out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) fitOne(jobs$name[i], 2026120300 + jobs$seed[i]),
                                mc.cores = cores, mc.preschedule = FALSE)
      cat(sprintf("  %d fits in %.0f s\n", nrow(jobs), proc.time()[["elapsed"]] - t1))
      runs <- cbind(jobs["name"], do.call(rbind, out))
      utils::write.csv(runs, file.path(outDir, "bayes-model-bf-runs.csv"), row.names = FALSE)
    }
    rmsRatio <- function(err, logs) sqrt(mean((err / 100)^2)) / stats::sd(logs)
    sdDiffSe <- function(a, b) {
      set.seed(2026120299)
      boots <- replicate(400, { i <- sample.int(length(a), replace = TRUE); stats::sd(a[i]) - stats::sd(b[i]) })
      stats::sd(boots)
    }
    cat(sprintf("  %-18s %9s %9s %8s %8s %8s %7s %7s %7s %7s %7s\n", "data set", "exact", "bias y", "bias g", "bias ls", "sd y",
                "err/sd", "y/g se", "khat", ">1", "share"))
    for (name in names(sets)) {
      r <- runs[runs$name == name, ]
      ex <- exacts[[name]]
      e10 <- ex$logBF[["twoSided"]]
      thr <- module$.rocBayesBfKhatCut
      ratio <- rmsRatio(r$yErr10, r$y10)
      seRatio <- mean(r$yErr10) / mean(r$gErr10)
      cat(sprintf("  %-18s %9.3f %+9.4f %+8.4f %+8.4f %8.4f %7.2f %7.2f %7.2f %7.2f %7.2f\n", name, e10, mean(r$y10) - e10,
                  mean(r$g10) - e10, mean(r$ls10, na.rm = TRUE) - e10, stats::sd(r$y10), ratio, seRatio,
                  stats::median(r$khat, na.rm = TRUE), mean(r$khat > thr, na.rm = TRUE), stats::median(r$share)))
      record("bf", name, c(exactLogBF10 = e10, biasY = mean(r$y10) - e10, biasG = mean(r$g10) - e10,
                           biasLogspline = mean(r$ls10, na.rm = TRUE) - e10, sdY = stats::sd(r$y10), sdG = stats::sd(r$g10),
                           sdLogspline = stats::sd(r$ls10, na.rm = TRUE), errOverSd = ratio, mcseRatioYG = seRatio,
                           khatMedian = stats::median(r$khat, na.rm = TRUE), khatShareAbove1 = mean(r$khat > thr, na.rm = TRUE),
                           shareMedian = stats::median(r$share), skewY = mean((r$y10 - mean(r$y10))^3) / stats::sd(r$y10)^3,
                           rhoMedian = stats::median(r$rho), secondsMedian = stats::median(r$seconds)))
      gate(max(abs(r$sumP)) <= 1e-12, sprintf("%s: P_y+ + P_y- = 1 to 1e-12", name), fmt(max(abs(r$sumP))))
      # The gate for the y-only side masses: on the six Q1 data sets (including the one above 10^6), the SD of
      # log BF+0 and log BF-0 over seeds no larger than with the g-conditional masses, within one SE of the
      # difference (bootstrap over seeds). On the other data sets the comparison is reported.
      for (h in c("greater", "less")) {
        col <- c(greater = "yPlus", less = "yMinus")[[h]]
        gcol <- c(greater = "gPlus", less = "gMinus")[[h]]
        dSd <- stats::sd(r[[col]]) - stats::sd(r[[gcol]])
        seD <- sdDiffSe(r[[col]], r[[gcol]])
        record("bf", paste(name, h, "sdCompare", sep = "."), c(sdY = stats::sd(r[[col]]), sdG = stats::sd(r[[gcol]]),
                                                                seDiff = seD, differenceInSe = dSd / seD))
        detail <- sprintf("%s against %s, difference %+.1f SE", fmt(stats::sd(r[[col]]), 4), fmt(stats::sd(r[[gcol]]), 4), dSd / seD)
        if (startsWith(name, "q1."))
          gate(dSd <= seD, sprintf("%s: SD of log BF under %s with the y-only masses no larger than with the g-conditional (within 1 SE)", name, h), detail)
        else
          cat(sprintf("  reported  %s: SD of log BF under %s, y-only against g-conditional: %s\n", name, h, detail))
      }
      # The imprecise-estimate note (decision of 2026-12-02: error above 20% or k-hat above 1) and the very large note,
      # per run and hypothesis, by the module's rule on the recorded values. z is the error against the exact value
      # over the reported MCSE. A run "missed" has |z| > 4 and no note.
      for (h in c("twoSided", "greater", "less")) {
        cols <- list(twoSided = c("y10", "yErr10"), greater = c("yPlus", "yErrPlus"), less = c("yMinus", "yErrMinus"))[[h]]
        note <- vapply(seq_len(nrow(r)), function(j) {
          bfj <- list(logBF10 = r$y10[j], logBF = c(twoSided = r$y10[j], greater = r$yPlus[j], less = r$yMinus[j]),
                      error = c(twoSided = r$yErr10[j], greater = r$yErrPlus[j], less = r$yErrMinus[j]),
                      khat = c(t0 = r$khat[j], xPlus = r$khatPlus[j], xMinus = r$khatMinus[j]))
          fl <- module$.rocBayesBfFlags(bfj, h)
          c(imprecise = fl$imprecise, veryLarge = fl$veryLarge != "none")
        }, logical(2))
        khatH <- switch(h, twoSided = r$khat, greater = pmax(r$khat, r$khatPlus, na.rm = TRUE),
                        less = pmax(r$khat, r$khatMinus, na.rm = TRUE))
        z <- (r[[cols[1]]] - ex$logBF[[h]]) / (r[[cols[2]]] / 100)
        anyNote <- note["imprecise", ] | note["veryLarge", ]
        big <- abs(z) > 4
        missed <- big & !anyNote
        record("bf", paste(name, h, "notes", sep = "."),
               c(shareKhatAbove07 = mean(khatH > 0.7, na.rm = TRUE), shareKhatAbove1 = mean(khatH > 1, na.rm = TRUE),
                 shareErrorAbove20 = mean(r[[cols[2]]] > 20), shareImprecise = mean(note["imprecise", ]),
                 shareVeryLarge = mean(note["veryLarge", ]), shareAbsZAbove4 = mean(big), shareMissed = mean(missed),
                 rmsZNoNote = sqrt(mean(z[!anyNote]^2)), rmsZImprecise = if (any(note["imprecise", ])) sqrt(mean(z[note["imprecise", ]]^2)) else NA))
        cat(sprintf("  notes %-18s %-8s k>0.7 %5.3f  k>1 %5.3f  err>20 %5.3f  imprecise %5.3f  very large %5.3f  |z|>4 %5.3f  missed %5.3f  RMS z (no note) %5.2f\n",
                    name, h, mean(khatH > 0.7, na.rm = TRUE), mean(khatH > 1, na.rm = TRUE), mean(r[[cols[2]]] > 20),
                    mean(note["imprecise", ]), mean(note["veryLarge", ]), mean(big), mean(missed), sqrt(mean(z[!anyNote]^2))))
        # A one-sided hypothesis the data contradict (exact BF+0 or BF-0 below 1), every data set up to 10^6: no run
        # without a note misses the exact log BF by more than 0.2 (20%, JASP's acceptability line for the error).
        # There the error % can understate the error by about 2x (accepted, see "Decisions"); this bounds the size of
        # that miss. Under H1 and the supported side the error % is calibrated and the 4 MCSE gates apply instead.
        if (h != "twoSided" && ex$logBF[[h]] < 0 && e10 <= log(1e6) + 0.5) {
          dev <- r[[cols[1]]] - ex$logBF[[h]]
          worst <- if (any(!anyNote)) max(abs(dev[!anyNote])) else 0
          record("bf", paste(name, h, "maxAbsDeviationNoNote", sep = "."), worst)
          gate(sum(abs(dev) > 0.2 & !anyNote) == 0,
               sprintf("%s: under %s no run without a note misses the exact log BF by more than 0.2", name, h),
               sprintf("largest |deviation| without a note %s", fmt(worst)))
        }
        # Separated data: the notes catch the runs whose error is far outside the reported MCSE (at most 1% missed).
        if (name %in% separatedMarkers)
          gate(mean(missed) <= 0.01, sprintf("%s: under %s, runs with |error| > 4 MCSE and no note at most 1%%", name, h),
               sprintf("%d of %d runs above 4 MCSE, %d without a note", sum(big), length(z), sum(missed)))
        # Ordinary data at BF10 near 1,000 (exact 10^2.5 to 10^4): under H1 and H+ the count of runs with the
        # imprecise-estimate note is consistent with a true rate of 5% or less: one-sided binomial test at the 0.001
        # level, P(X >= count | n runs, 0.05) >= 0.001 (at 200 runs, at most 21 runs pass). Under H- (BF-0 below 1
        # here) the share is reported.
        if (!(name %in% separatedMarkers) && e10 > log(10^2.5) && e10 < log(1e4)) {
          if (h == "less")
            cat(sprintf("  reported  %s: imprecise-estimate note under H- in %.1f%% of runs\n", name, 100 * mean(note["imprecise", ])))
          else
            gate(stats::pbinom(sum(note["imprecise", ]) - 1, ncol(note), 0.05, lower.tail = FALSE) >= 0.001,
                 sprintf("%s: under %s the imprecise-estimate note count is consistent with a rate of at most 5%% (binomial, 0.001)", name, h),
                 sprintf("%d of %d runs (%.1f%%), P(X >= count | 5%%) %s", sum(note["imprecise", ]), ncol(note), 100 * mean(note["imprecise", ]),
                         fmt(stats::pbinom(sum(note["imprecise", ]) - 1, ncol(note), 0.05, lower.tail = FALSE))))
        }
      }
      if (name %in% separatedMarkers) next
      if (e10 > log(1e6) + 0.5) next
      # The density at 0: its mean over the seeds within 4 SE of the exact c(0; r0) / BF10.
      p0 <- exp(-log(pi * r0) - r$y10)
      p0Exact <- exp(-log(pi * r0) - e10)
      se <- stats::sd(p0) / sqrt(length(p0))
      gate(abs(mean(p0) - p0Exact) <= 4 * se + p0Exact * ex$quadErr[["twoSided"]],
           sprintf("%s: mean p(0 | data) within 4 SE of the exact value", name),
           sprintf("%s against %s, SE %s", fmt(mean(p0), 5), fmt(p0Exact, 5), fmt(se, 2)))
      gate(ratio >= 0.8 && ratio <= 1.25, sprintf("%s: reported error %% over the SD of log BF10 over seeds in 0.8 to 1.25", name), fmt(ratio))
      for (h in c("greater", "less")) {
        col <- c(greater = "yPlus", less = "yMinus")[[h]]
        gcol <- c(greater = "gPlus", less = "gMinus")[[h]]
        ecol <- c(greater = "yErrPlus", less = "yErrMinus")[[h]]
        pcol <- c(greater = "logPPlus", less = "logPMinus")[[h]]
        pExact <- exp(ex$logBF[[h]] - e10 - log(2))
        p <- exp(r[[pcol]])
        seP <- stats::sd(p) / sqrt(length(p))
        if (stats::sd(p) > 0)
          gate(abs(mean(p) - pExact) <= 4 * seP + pExact * (ex$quadErr[[h]] + ex$quadErr[["twoSided"]]),
               sprintf("%s: mean P_y under %s within 4 SE of the exact value", name, h),
               sprintf("%s against %s", fmt(mean(p), 5), fmt(pExact, 5)))
        ratioH <- rmsRatio(r[[ecol]], r[[col]])
        gate(ratioH >= 0.8 && ratioH <= 1.25, sprintf("%s: error %% of log BF under %s over its SD in 0.8 to 1.25", name, h), fmt(ratioH))
        record("bf", paste(name, h, sep = "."), c(biasY = mean(r[[col]]) - ex$logBF[[h]], errOverSd = ratioH))
      }
    }
  }

  # ---------------------------------------------------------------------------------------- 4. Sampler moves
  if (4 %in% rows) {
    cat("4. Sampler moves: the hinge moves on and off\n")
    q1 <- buildQ1()
    sets <- list(one200 = q1$q1.one200, split6 = q1$q1.split6, equal350 = q1$q1.equal350,
                 hanley = markerData("hanleyMcNeil.rating"))
    exacts <- list(one200 = exactOf(q1$q1.one200), split6 = exactOf(q1$q1.split6), equal350 = exactOf(q1$q1.equal350),
                   hanley = refExact("hanleyMcNeil.rating"))
    jobs <- expand.grid(seed = 1:3, hinges = c(4L, 0L), name = names(sets), stringsAsFactors = FALSE)
    out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
      x <- sets[[jobs$name[i]]]
      set.seed(2026120400 + jobs$seed[i])
      t1 <- proc.time()[["elapsed"]]
      model <- module$.rocBayesSampler(x$cases, x$controls, r0, samples, nHinges = jobs$hinges[i])
      seconds <- proc.time()[["elapsed"]] - t1
      bf <- module$.rocBayesBayesFactors(model)
      ess <- function(v) module$.rocBayesEssBasic(module$.rocBayesDrawsMatrix(v, model$chain))
      list(model = model[c("M", "V", "chain")], bf = bf[c("logBF", "logBF10", "error", "khat", "khatThreshold")],
           seconds = seconds, acceptance = model$hingeAcceptance,
           essDelta = ess(model$delta), essD = ess(model$d), essT = ess(bf$logT0))
    }, mc.cores = cores, mc.preschedule = FALSE)
    for (i in seq_len(nrow(jobs))) {
      o <- out[[i]]
      ex <- exacts[[jobs$name[i]]]
      what <- sprintf("%s, hinges %d, seed %d", jobs$name[i], jobs$hinges[i], jobs$seed[i])
      checked <- 0
      for (h in c("twoSided", "greater", "less")) {
        flags <- module$.rocBayesBfFlags(o$bf, h)
        if (flags$veryLarge != "none" || flags$imprecise) next
        checked <- checked + 1
        gate(abs(o$bf$logBF[[h]] - ex$logBF[[h]]) <= 4 * o$bf$error[[h]] / 100 + ex$quadErr[[h]],
             sprintf("%s: log BF under %s against the quadrature", what, h),
             sprintf("%+.4f, 4 MCSE %.4f", o$bf$logBF[[h]] - ex$logBF[[h]], 4 * o$bf$error[[h]] / 100))
        q <- module$.rocBayesQuantile(c(0.025, 0.5, 0.975), o$model$M, o$model$V, h)
        for (k in 1:3) {
          a <- c(0.025, 0.5, 0.975)[k]
          rule <- module$.rocBayesTailRule(o$model$M, o$model$V, o$model$chain, q[k], if (a < 0.5) "lower" else "upper", h)
          if ((a != 0.5 && !rule$ok) || !rule$sideOk) next
          mc <- module$.rocBayesQuantileMcse(q[k], a, o$model$M, o$model$V, o$model$chain, h)
          gate(abs(q[k] - ex$q(h, a)) <= 4 * mc + 1e-6, sprintf("%s: quantile %g under %s against the quadrature", what, a, h),
               sprintf("%+.4f, 4 MCSE %.4f", q[k] - ex$q(h, a), 4 * mc))
        }
      }
      record("moves", what, c(seconds = o$seconds, acceptance = o$acceptance, essDelta = o$essDelta, essD = o$essD,
                              essT = o$essT, essDeltaPerSecond = o$essDelta / o$seconds, essDPerSecond = o$essD / o$seconds,
                              essTPerSecond = o$essT / o$seconds, checkedHypotheses = checked))
    }
    cat(sprintf("  %-10s %6s %8s %6s %8s %8s %8s %8s %8s %8s\n", "data set", "hinges", "accept", "sec", "ESS d.", "ESS d", "ESS t",
                "d./s", "d/s", "t/s"))
    for (name in names(sets)) for (hn in c(4L, 0L)) {
      k <- which(jobs$name == name & jobs$hinges == hn)
      v <- function(f) mean(vapply(out[k], function(o) as.numeric(o[[f]]), numeric(1)))
      cat(sprintf("  %-10s %6d %8.3f %6.1f %8.0f %8.0f %8.0f %8.0f %8.0f %8.0f\n", name, hn, v("acceptance"), v("seconds"),
                  v("essDelta"), v("essD"), v("essT"), v("essDelta") / v("seconds"), v("essD") / v("seconds"), v("essT") / v("seconds")))
    }
  }

  # --------------------------------------------------------------------------------------- 5. Robustness curves
  if (5 %in% rows) {
    cat("5. Robustness curve (full grid) against the exact curves\n")
    curves <- utils::read.csv(file.path("dev", "validation", "bayes-robustness-curves.csv"), stringsAsFactors = FALSE)
    markers <- c(unique(curves$marker), "hanleyMcNeil.rating")
    columns <- c(twoSided = "logBF10", greater = "logBFPlus", less = "logBFMinus")
    exCols <- c(twoSided = "logBF10", greater = "logBFplus0", less = "logBFmin0")
    mcCols <- c(twoSided = "mcseLogBF10", greater = "mcseLogBFPlus", less = "mcseLogBFMinus")
    flagCols <- c(twoSided = "flagged", greater = "flaggedGreater", less = "flaggedLess")
    shapeCols <- c(twoSided = "mcseShape10", greater = "mcseShapePlus", less = "mcseShapeMinus")
    out <- parallel::mclapply(seq_along(markers), function(k) {
      x <- markerData(markers[k])
      set.seed(2026120500 + k)
      model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, samples)
      bf <- module$.rocBayesBayesFactors(model)
      seconds <- system.time(module$.rocBayesRobustness(model, bf))[["elapsed"]]
      secondsOne <- system.time(module$.rocBayesRobustness(model, bf, oneSided = "greater"))[["elapsed"]]
      rob <- module$.rocBayesRobustness(model, bf, details = TRUE)
      # The limit r -> 0 from the limit weights phi(d_s; 0, sigma_d^2) / psi_r0(d_s), and the curve at r = 1e-12 (reported:
      # where d_s lies many sigma_d from 0, the Cauchy tail r / (pi d^2) still dominates phi(d; 0, sigma_d^2) there).
      sigmaD <- sqrt(1 / model$m + 1 / model$n)
      limit <- bf$logBF10 + module$.rocBayesLogSumExp(stats::dnorm(model$d, 0, sigmaD, log = TRUE) - bf$logPsi0) - log(length(model$d))
      tiny <- module$.rocBayesRobustness(model, bf, widths = 1e-12)$curve$logBF10
      # The flags against posterior's ess_basic and pareto_khat on the same weights, at 12 grid widths.
      s <- sqrt(1 / model$m + 1 / model$n)
      S <- length(model$d)
      thr <- min(1 - 1 / log10(S), 0.7)
      flagCheck <- vapply(round(seq(1, 400, length.out = 12)), function(i) {
        r <- rob$curve$r[i]
        lw <- module$.rocBayesLogVoigt(model$d, r, s) - bf$logPsi0
        lo <- module$.rocBayesSideLogOddsInterpolated(model$d, r, s)
        diag <- function(logX) {
          w <- exp(logX - max(logX))
          if (diff(range(w)) <= 1e-10 * max(w)) return(FALSE)
          m <- matrix(w, ncol = 4)
          rEff <- min(1, posterior::ess_basic(m) / S)
          kh <- suppressWarnings(posterior::pareto_khat(m, tail = "right"))
          rEff * sum(w)^2 / sum(w^2) < 400 || (!is.na(kh) && kh > thr)
        }
        two <- diag(lw)
        plus <- two || diag(bf$logXPlus) || diag(lw + stats::plogis(lo, log.p = TRUE))
        minus <- two || diag(bf$logXMinus) || diag(lw + stats::plogis(-lo, log.p = TRUE))
        all(c(two, plus, minus) == unlist(rob$curve[i, flagCols]))
      }, logical(1))
      list(curve = rob$curve, flaggedRuns = rob$flaggedRuns, allFinite = rob$allFinite, levelUncertain = rob$levelUncertain, bf = bf[c("logBF", "logBF10", "error", "khat", "khatThreshold")],
           seconds = seconds, secondsOne = secondsOne, limit = limit, tiny = tiny, flagCheck = flagCheck,
           rho = stats::var(model$d) / stats::var(model$delta))
    }, mc.cores = min(cores, length(markers)), mc.preschedule = FALSE)
    for (k in seq_along(markers)) {
      o <- out[[k]]
      cur <- o$curve
      grid <- cur$mark == "grid"
      atR0 <- cur$mark == "user"
      name <- markers[k]
      gate(all(o$allFinite) && all(is.finite(as.matrix(cur[, columns]))), sprintf("%s: every width has a finite log BF", name))
      gate(max(abs(exp(cur$logBFPlus) / 2 + exp(cur$logBFMinus) / 2 - exp(cur$logBF10)) / exp(cur$logBF10)) <= 1e-12,
           sprintf("%s: BF+0(r) / 2 + BF-0(r) / 2 = BF10(r) at every width to 1e-12", name))
      gate(all(abs(unlist(cur[atR0, columns]) / o$bf$logBF - 1) <= 1e-12 | abs(unlist(cur[atR0, columns]) - o$bf$logBF) <= 1e-12),
           sprintf("%s: at r0 the table's BF10, BF+0 and BF-0 to 1e-12", name))
      gate(abs(o$limit) <= 1e-12, sprintf("%s: the limit of BF10(r) as r goes to 0, from the limit weights, is 1 to 1e-12", name),
           sprintf("%s; log BF10 at r = 1e-12: %s", fmt(o$limit), fmt(o$tiny)))
      gate(all(o$flagCheck), sprintf("%s: flags equal the rule with posterior's ess_basic and pareto_khat at 12 widths", name))
      exactCurve <- curves[curves$marker == name, ]
      for (h in names(columns)) {
        flags <- module$.rocBayesBfFlags(o$bf, h)
        nFlag <- sum(cur[[flagCols[[h]]]][grid])
        record("robustness", paste(name, h, sep = "."), c(flaggedWidths = nFlag, rho = o$rho, seconds = o$seconds, secondsOneSided = o$secondsOne))
        # Hanley and McNeil has exact values at six widths only; they are checked below.
        if (nrow(exactCurve) == 0)
          next
        err <- cur[[columns[[h]]]][grid] - exactCurve[[exCols[[h]]]]
        mc <- cur[[mcCols[[h]]]][grid]
        fl <- cur[[flagCols[[h]]]][grid]
        quad <- ref(sprintf("%s.quadErr.%s", name, exCols[[h]]))
        record("robustness", paste(name, h, "err", sep = "."),
               c(maxAbsErrUnflagged = if (any(!fl)) max(abs(err[!fl])) else NA, maxErrOverMcseUnflagged = if (any(!fl)) max(abs(err[!fl]) / mc[!fl]) else NA,
                 maxAbsErrFlagged = if (any(fl)) max(abs(err[fl])) else NA))
        gate(identical(o$levelUncertain[[h]], flags$veryLarge != "none" || flags$imprecise),
             sprintf("%s: the robustness level flag under %s equals the table's note", name, h))
        if (flags$veryLarge != "none" || flags$imprecise) {
          # The level carries the table's error, so the shape log BF(r) - log BF(r0) is gated instead.
          exR0 <- ref(sprintf("%s.%s", name, exCols[[h]]))
          shapeErr <- (cur[[columns[[h]]]][grid] - o$bf$logBF[[h]]) - (exactCurve[[exCols[[h]]]] - exR0)
          mcS <- cur[[shapeCols[[h]]]][grid]
          gate(all(abs(shapeErr[!fl]) <= 4 * mcS[!fl] + 2 * quad),
               sprintf("%s: the table shows the %s note under %s; the curve's shape within 4 MCSE of the exact shape at the %d unflagged widths", name,
                       if (flags$veryLarge != "none") "very large Bayes factor" else "imprecise-estimate", h, sum(!fl)),
               sprintf("level error at r0 %+.3f; max |shape error| %s", o$bf$logBF[[h]] - exR0, fmt(max(abs(shapeErr[!fl])))))
          next
        }
        gate(all(abs(err[!fl]) <= 4 * mc[!fl] + quad), sprintf("%s: curve under %s within 4 MCSE of the exact curve at the %d unflagged widths", name, h, sum(!fl)),
             sprintf("max |error| / MCSE %s; %d flagged widths, max |error| there %s", fmt(max(abs(err[!fl]) / mc[!fl])), sum(fl),
                     if (any(fl)) fmt(max(abs(err[fl]))) else "none"))
      }
      cat(sprintf("  %s: plot path %.1f s (both one-sided flag sets), %.1f s (one), rho %.3f, flagged widths (two-sided, H+, H-): %d, %d, %d\n", name, o$seconds, o$secondsOne, o$rho,
                  sum(cur$flagged[grid]), sum(cur$flaggedGreater[grid]), sum(cur$flaggedLess[grid])))
    }
    # Hanley and McNeil (BF10 about 2.5 x 10^12, the very large note under every hypothesis), 16 seeds, at its six exact
    # widths: the table's level error, which the curve inherits, against the curve's shape, log BF(r) - log BF(r0),
    # which is gated at the unflagged widths; every hypothesis carries the level flag. H- is the one-sided curve with
    # little mass (about e^-33): finite at every width, its flags reported.
    x <- markerData("hanleyMcNeil.rating")
    ws <- c("0.01", "0.1", "0.3", "1", "1.414213562", "2")
    exHm <- lapply(exCols, function(col) vapply(ws, function(w) ref(sprintf("hanleyMcNeil.rating.r%s.%s", w, col)), numeric(1)))
    exHmR0 <- vapply(exCols, function(col) ref(sprintf("hanleyMcNeil.rating.%s", col)), numeric(1))
    hm <- parallel::mclapply(1:16, function(seed) {
      set.seed(2026120550 + seed)
      model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, samples)
      bf <- module$.rocBayesBayesFactors(model)
      rob <- module$.rocBayesRobustness(model, bf, widths = as.numeric(ws), details = TRUE)
      list(curve = rob$curve, levelUncertain = rob$levelUncertain, logBF = bf$logBF)
    }, mc.cores = cores, mc.preschedule = FALSE)
    for (h in names(columns)) {
      level <- vapply(hm, function(o) o$logBF[[h]] - exHmR0[[h]], numeric(1))
      shape <- do.call(rbind, lapply(hm, function(o) (o$curve[[columns[[h]]]] - o$logBF[[h]]) - (exHm[[h]] - exHmR0[[h]])))
      mcS <- do.call(rbind, lapply(hm, function(o) o$curve[[shapeCols[[h]]]]))
      fl <- do.call(rbind, lapply(hm, function(o) o$curve[[flagCols[[h]]]]))
      quad <- ref(sprintf("hanleyMcNeil.rating.quadErr.%s", exCols[[h]]))
      record("robustness", paste("hanley16", h, sep = "."),
             c(levelErrorMin = min(level), levelErrorMax = max(level), levelErrorMean = mean(level),
               shapeErrorMaxUnflagged = if (any(!fl)) max(abs(shape[!fl])) else NA, flaggedShare = mean(fl)))
      cat(sprintf("  Hanley and McNeil, 16 seeds, %s: level error %+.2f to %+.2f; shape error at unflagged widths %s (max 4 MCSE %s); flagged %d of %d\n",
                  h, min(level), max(level), if (any(!fl)) sprintf("%+.4f to %+.4f", min(shape[!fl]), max(shape[!fl])) else "none",
                  if (any(!fl)) fmt(4 * max(mcS[!fl])) else "none", sum(fl), length(fl)))
      gate(all(vapply(hm, function(o) o$levelUncertain[[h]], logical(1))),
           sprintf("Hanley and McNeil, %s: the level flag is set in all 16 seeds", h))
      gate(all(is.finite(do.call(rbind, lapply(hm, function(o) o$curve[[columns[[h]]]])))),
           sprintf("Hanley and McNeil, %s: a finite number at every width in all 16 seeds", h))
      if (any(!fl))
        gate(all(abs(shape[!fl]) <= 4 * mcS[!fl] + 2 * quad),
             sprintf("Hanley and McNeil, %s: the shape within 4 MCSE of the exact shape at every unflagged width, 16 seeds", h))
    }
  }

  # ----------------------------------------------------------------------------------- 6. Rhat and tail ESS
  if (6 %in% rows) {
    cat("6. Rhat and tail ESS against posterior\n")
    worstR <- 0; worstE <- 0; worstT <- 0
    for (k in 1:4) {
      marker <- c("n20.bf10", "n100split.bf10", "n20.separated", "hanleyMcNeil.rating")[k]
      x <- markerData(marker)
      set.seed(2026120600 + k)
      model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, 1000L)
      bf <- module$.rocBayesBayesFactors(model)
      for (h in c("twoSided", "greater", "less")) {
        post <- module$.rocBayesPosteriorSummary(model, h, 0.95)
        conv <- module$.rocBayesConvergence(model, bf, post, h)
        series <- list(delta = model$delta, logT0 = bf$logT0, tailLower = exp(post$logTail$lower - max(post$logTail$lower)),
                       tailUpper = exp(post$logTail$upper - max(post$logTail$upper)))
        if (h != "twoSided") {
          series$side <- exp(post$logSide - max(post$logSide))
          lx <- if (h == "greater") bf$logXPlus else bf$logXMinus
          series$oneSided <- exp(lx - max(lx))
        }
        for (nm in names(series)) {
          if (is.na(conv$series[nm, "rhat"])) next
          m <- matrix(series[[nm]], ncol = 4)
          worstR <- max(worstR, abs(conv$series[nm, "rhat"] - posterior::rhat(m)))
          worstE <- max(worstE, abs(conv$series[nm, "essBulk"] / posterior::ess_bulk(m) - 1))
        }
        for (side in c("lower", "upper")) {
          lt <- post$logTail[[side]]
          if (!is.finite(max(lt))) next
          m <- matrix(exp(lt - max(lt)), ncol = 4)
          e <- suppressWarnings(posterior::ess_basic(m))
          if (is.na(e)) next
          worstT <- max(worstT, abs(post$tailEss[[side]] / e - 1))
        }
      }
    }
    record("rhat", "maxDiff", c(rhat = worstR, essBulkRel = worstE, tailEssRel = worstT))
    gate(worstR <= 1e-10 && worstE <= 1e-10, "R-hat and bulk ESS equal posterior's to 1e-10", sprintf("%s, %s", fmt(worstR), fmt(worstE)))
    gate(worstT <= 1e-8, "tail ESS equal to posterior's ess_basic to 1e-8 relative", fmt(worstT))
  }

  utils::write.csv(results, file.path(outDir, "bayes-model-values.csv"), row.names = FALSE)
  cat(sprintf("bayes-model.R: %d values written, %.0f s in all\n", nrow(results), proc.time()[["elapsed"]] - t0All))
  if (length(failures)) stop(length(failures), " gate(s) failed:\n", paste(failures, collapse = "\n"))
  cat("All gates passed.\n")
})
