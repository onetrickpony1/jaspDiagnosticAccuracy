# Second validation run of the module's model core (R/rocCurveBayesian-sampler.R): the model rows of dev/interface.md,
# "Validation (Bayesian)", that bayes-model.R (the first run) left open. Like bayes-model.R this script runs the module's code;
# the references are bayes-exact.R (the exact rank likelihood), bayes-reference-values.csv, the posterior package
# (1.7.0), stats::ks.test and stats::chisq.test, and an exponential-rejection sampler written here after Robert (1995).
#
# Parts (P2_PARTS, comma separated; default all, in this order):
#   exacts    exact quadrature for the data sets built here (cached): the Q1 data sets, aSAH and the paper's example.
#   rtnorm    truncated normal draws against the exact CDF and against Robert (1995).
#   paper     the paper's worked example (van Doorn et al. 2020, section 3), against the quadrature.
#   moves     sampler moves: the scale move on and off, and the earlier step 2 (N(M^z, V^z)), against the quadrature.
#   rhat      R-hat, bulk ESS, tail ESS, n_alpha, the side rule and the Bayes factor's MCSE and k-hat against posterior.
#   robust    robustness curve: separate sampler runs at six widths, the negative control, class splits 1:1, 1:4, 1:9,
#             full-z weights, the flag check at every grid width.
#   linear    linearised MCSE of the quantiles (200 seeds per data set).
#   mcse      MCSE estimates and digits on aSAH (500 seeds, samples = 500).
#   ordinary  how often each note shows on ordinary data at the default samples (the tail-rule share of Q7).
#   sbc       simulation-based calibration of delta (Talts et al. 2018), chi-square and ECDF tests.
#   coverage  coverage of the model's AUC interval, settings (a) to (c) of "Coverage (frequentist behaviour)".
#   time      run time at N = 100 to 100,000, with and without the robustness plot (run alone).
#
# Run from the repository root in the JASP Flatpak's R (posterior is in the jaspMetaAnalysis library):
#   flatpak run --filesystem=$HOME/Apps --command=Rscript org.jaspstats.JASP --vanilla -e \
#     '.libPaths(c("/app/Modules/module_libs/jaspMetaAnalysis", .libPaths())); source("dev/validation/bayes-phase2.R")'
# Settings: P2_PARTS, P2_CORES (parallel workers, default 8), P2_OUT (folder for the cached fits and the per-part
# results, default dev/validation/phase2-cache, not committed), P2_REPS (replications per setting, for a quick
# trial; default as the spec), P2_COVER_REPS (the coverage study's replications, see that part). Every part caches its fits in chunks under P2_OUT, so an interrupted run resumes.
# Each gate prints PASS or FAIL; values go to P2_OUT/<part>-values.csv. The script stops at the end if a gate failed.

local({
  env <- function(name, default) { v <- Sys.getenv(name); if (nzchar(v)) v else default }
  allParts <- c("exacts", "rtnorm", "paper", "moves", "rhat", "robust", "linear", "mcse", "ordinary", "sbc", "coverage", "time")
  parts <- strsplit(env("P2_PARTS", paste(allParts, collapse = ",")), ",")[[1]]
  cores <- as.integer(env("P2_CORES", "8"))
  outDir <- env("P2_OUT", file.path("dev", "validation", "phase2-cache"))
  repsOverride <- as.integer(env("P2_REPS", "0"))
  dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
  r0 <- 0.707
  samples <- 2500L

  module <- new.env()
  sys.source(file.path("R", "rocCurveBayesian-sampler.R"), envir = module)
  exact <- new.env()
  sys.source(file.path("dev", "validation", "bayes-exact.R"), envir = exact)
  if (!requireNamespace("posterior", quietly = TRUE)) stop("bayes-phase2.R needs the posterior package")

  results <- NULL
  record <- function(part, id, value) {
    ids <- if (length(value) > 1 || !is.null(names(value))) paste(id, names(value), sep = ".") else id
    results <<- rbind(results, data.frame(part = part, id = ids, value = unname(as.numeric(value)), stringsAsFactors = FALSE))
  }
  failures <- character(0)
  # known: a failure recorded in the README and dev/interface.md, awaiting a remedy; it is reported as a known failure
  # and does not stop the run. If a known failure passes, the run says so.
  knownFailures <- character(0); knownPassed <- character(0)
  gate <- function(ok, what, detail = "", known = FALSE) {
    cat(sprintf("  %s  %s%s\n", if (isTRUE(ok)) "PASS" else if (known) "FAIL (known)" else "FAIL", what, if (nzchar(detail)) paste0(": ", detail) else ""))
    if (!isTRUE(ok)) { if (known) knownFailures <<- c(knownFailures, what) else failures <<- c(failures, what) }
    else if (known) knownPassed <<- c(knownPassed, what)
    invisible(ok)
  }
  fmt <- function(x, d = 3) formatC(x, digits = d, format = "g")
  reps <- function(default) if (repsOverride > 0) min(default, repsOverride) else default
  hyps <- c("twoSided", "greater", "less")
  hypShort <- c(twoSided = "two", greater = "plus", less = "minus")
  exCols <- c(twoSided = "logBF10", greater = "logBFplus0", less = "logBFmin0")

  # Runs f over the jobs in chunks, in parallel, caching each chunk as an rds file (resumable).
  cached <- function(tag, n, f, chunk = 50L, workers = cores) {
    starts <- seq(1L, n, by = chunk)
    files <- file.path(outDir, sprintf("%s-%05d.rds", tag, seq_along(starts)))
    todo <- which(!file.exists(files))
    if (length(todo)) {
      res <- parallel::mclapply(todo, function(k) {
        idx <- starts[k]:min(n, starts[k] + chunk - 1L)
        res <- lapply(idx, f)
        saveRDS(res, paste0(files[k], ".tmp"))
        file.rename(paste0(files[k], ".tmp"), files[k])
        NULL
      }, mc.cores = workers, mc.preschedule = FALSE)
      for (r in res) if (inherits(r, "try-error")) cat("  chunk error:", r, "\n")
    }
    missing <- files[!file.exists(files)]
    if (length(missing)) stop("chunks failed: ", paste(basename(missing), collapse = ", "))
    do.call(c, lapply(files, readRDS))
  }
  cacheOne <- function(tag, f) {
    file <- file.path(outDir, paste0(tag, ".rds"))
    if (file.exists(file)) return(readRDS(file))
    v <- f()
    saveRDS(v, file)
    v
  }

  # Variants of the module's sampler, made from its source text by exact substitutions (each must match once), so they
  # follow the module's code: the scale move off (lambda = 1); mu = 2 eps'z / N stored at step 2 (the full-z
  # quantity of "Shift-free conditionals", for the full-z weights; this changes no random number); step 2 from the
  # earlier full-z conditional N(M^z, V^z), with d, M and V still stored as before.
  variantSampler <- function(scale = TRUE, storeMu = FALSE, fullZStep2 = FALSE) {
    src <- readLines(file.path("R", "rocCurveBayesian-sampler.R"))
    start <- grep("^\\.rocBayesSampler <- function", src)
    end <- start - 1L + which(src[start:length(src)] == "}")[1]
    txt <- src[start:end]
    swap <- function(old, new) {
      i <- grep(old, txt, fixed = TRUE)
      if (length(i) != 1) stop("variantSampler: no unique match for ", old)
      txt[i] <<- sub(old, new, txt[i], fixed = TRUE)
    }
    if (!scale) swap("factor <- sqrt(stats::rgamma(1, shape = shapeScale, rate = Q / 2))", "factor <- 1")
    if (storeMu) {
      swap("out <- list(delta = numeric(S),", "out <- list(mu = numeric(S), delta = numeric(S),")
      swap("out$V[pos] <- V", "out$V[pos] <- V; out$mu[pos] <- 2 * sum(eps * z) / N")
    }
    if (fullZStep2)
      swap("delta <- stats::rnorm(1, M, sqrt(V))",
           "muZ <- 2 * sum(eps * z) / N; delta <- stats::rnorm(1, g * muZ / (g + 4 / N), sqrt(4 * g / (g * N + 4)))")
    e <- new.env(parent = module)
    eval(parse(text = txt), envir = e)
    e$.rocBayesSampler
  }

  # Data ----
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
  refAlphaName <- function(a) format(a)
  refExact <- function(marker) {
    list(logBF = setNames(vapply(exCols, function(col) ref(paste0(marker, ".", col)), numeric(1)), hyps),
         quadErr = setNames(vapply(exCols, function(col) ref(paste0(marker, ".quadErr.", col)), numeric(1)), hyps),
         q = function(h, a) ref(sprintf("%s.%s.q%s", marker, hypShort[[h]], refAlphaName(a))),
         dens = function(h, a) ref(sprintf("%s.%s.dens%s", marker, hypShort[[h]], refAlphaName(a))),
         quadErrCdf = function(h) ref(sprintf("%s.quadErr.cdf.%s", marker, hypShort[[h]])),
         width = function(r, h) ref(sprintf("%s.r%s.%s", marker, r, exCols[[h]])))
  }
  # The Q1 data sets of bayes-model.R (same construction and seeds).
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
  # The paper's example (van Doorn, Ly, Marsman and Wagenmakers 2020, section 3, "Case 1: Wilcoxon rank sum test"):
  # self-reported workday alcohol intake (Dalc, 1 to 5) of the students who failed the math course (Math.T3 < 10,
  # n1 = 130) against those who passed (n2 = 265), from DataExampleStudentMath.csv of the paper's OSF material
  # (osf.io/gny35, file cha59). Only the counts per level enter the rank likelihood, so they are written out here:
  # failed 83, 31, 9, 5, 2 and passed 193, 44, 17, 4, 7 at Dalc = 1 to 5. Positive = failed, direction "higher".
  paperData <- function() list(cases = rep(1:5, c(83, 31, 9, 5, 2)), controls = rep(1:5, c(193, 44, 17, 4, 7)))
  asah <- function(marker) {
    df <- utils::read.csv(file.path("tests", "testthat", "aSAH.csv"), stringsAsFactors = FALSE)
    list(cases = df[[marker]][df$outcome == "Poor"], controls = df[[marker]][df$outcome == "Good"])
  }
  exactOf <- function(x, alphas = c(0.025, 0.05, 0.5, 0.95, 0.975), widths = numeric(0)) {
    g <- exact$bxGroups(c(x$cases, x$controls), c(rep(TRUE, length(x$cases)), rep(FALSE, length(x$controls))))
    e <- exact$bxExact(g, r0 = r0, alphas = alphas, widths = widths, verbose = FALSE)
    list(logBF = c(twoSided = e$lbf[["logBF10"]], greater = e$lbf[["logBFplus0"]], less = e$lbf[["logBFmin0"]]),
         quadErr = setNames(e$quadErr[c("logBF10", "logBFplus0", "logBFmin0")], hyps),
         qTable = e$q, densTable = `rownames<-`(e$dens, rownames(e$q)), quadErrCdfTable = e$quadErrCdf, widths = e$widths, seconds = e$seconds)
  }
  wrapExact <- function(e) {
    e$q <- function(h, a) e$qTable[format(a), hypShort[[h]]]
    e$dens <- function(h, a) e$densTable[format(a), hypShort[[h]]]
    e$quadErrCdf <- function(h) e$quadErrCdfTable[[hypShort[[h]]]]
    e
  }
  exactsFile <- file.path(outDir, "exacts.rds")
  getExacts <- function() {
    if (!file.exists(exactsFile)) stop("run the part 'exacts' first")
    lapply(readRDS(exactsFile), wrapExact)
  }

  # The Bayes factor gate of bayes-model.R: |log BF - exact| <= 4 MCSE + quadrature error where no note applies.
  bfCheck <- function(bf, ex, what, gateIt = TRUE) {
    out <- list()
    for (h in hyps) {
      flags <- module$.rocBayesBfFlags(bf, h)
      err <- bf$logBF[[h]] - ex$logBF[[h]]
      bound <- 4 * bf$error[[h]] / 100 + ex$quadErr[[h]]
      noted <- flags$veryLarge != "none" || flags$imprecise
      out[[h]] <- c(err = err, mcse = bf$error[[h]] / 100, noted = noted, ok = abs(err) <= bound)
      if (gateIt && !noted)
        gate(abs(err) <= bound, sprintf("%s: log BF under %s against the quadrature", what, h),
             sprintf("%+.4f, 4 MCSE %.4f", err, 4 * bf$error[[h]] / 100))
    }
    out
  }
  qCheck <- function(model, ex, what, alphas = c(0.025, 0.5, 0.975), gateIt = TRUE) {
    out <- list()
    for (h in hyps) {
      q <- module$.rocBayesQuantile(alphas, model$M, model$V, h)
      for (k in seq_along(alphas)) {
        a <- alphas[k]
        rule <- module$.rocBayesTailRule(model$M, model$V, model$chain, q[k], if (a < 0.5) "lower" else "upper", h)
        mc <- module$.rocBayesQuantileMcse(q[k], a, model$M, model$V, model$chain, h)
        noted <- (a != 0.5 && !rule$ok) || !rule$sideOk
        tol <- 4 * mc + ex$quadErrCdf(h) / ex$dens(h, a) + 1e-6
        out[[paste(h, a)]] <- c(err = q[k] - ex$q(h, a), mcse = mc, noted = noted)
        if (gateIt && !noted)
          gate(abs(q[k] - ex$q(h, a)) <= tol, sprintf("%s: quantile %g under %s against the quadrature", what, a, h),
               sprintf("%+.4f, 4 MCSE %.4f", q[k] - ex$q(h, a), 4 * mc))
      }
    }
    out
  }
  essOf <- function(v, chain) module$.rocBayesEssBasic(module$.rocBayesDrawsMatrix(v, chain))
  freeGb <- function() {
    x <- readLines("/proc/meminfo")
    as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", x[grepl("^MemAvailable", x)])) / 1024^2
  }
  t0All <- proc.time()[["elapsed"]]
  values <- function(part) {
    if (!is.null(results) && any(results$part == part))
      utils::write.csv(results[results$part == part, ], file.path(outDir, paste0(part, "-values.csv")), row.names = FALSE)
  }

  # ---------------------------------------------------------------------------------------------------------- exacts
  if ("exacts" %in% parts) {
    cat("exacts: quadrature for the data sets built here\n")
    q1 <- buildQ1()
    sets <- c(q1[c("q1.one200", "q1.split6", "q1.equal350", "q1.binary")],
              list(asah.s100b = asah("s100b"), asah.ndka = asah("ndka"), paper.dalc = paperData()))
    have <- if (file.exists(exactsFile)) readRDS(exactsFile) else list()
    todo <- setdiff(names(sets), names(have))
    if (length(todo)) {
      new <- parallel::mclapply(todo, function(nm) {
        exactOf(sets[[nm]], alphas = c(0.025, 0.05, 0.5, 0.95, 0.975),
                widths = if (nm == "paper.dalc") c(0.0005, 0.01, 0.1, 0.3, 1, sqrt(2)) else numeric(0))
      }, mc.cores = min(cores, length(todo)), mc.preschedule = FALSE)
      names(new) <- todo
      have <- c(have, new)
      saveRDS(have, exactsFile)
    }
    for (nm in names(have))
      cat(sprintf("  %s: log BF10 %.6f, BF+0 %.6f, BF-0 %.6f, quadrature error %s, %.0f s\n", nm, have[[nm]]$logBF[1],
                  have[[nm]]$logBF[2], have[[nm]]$logBF[3], fmt(max(have[[nm]]$quadErr)), have[[nm]]$seconds))
  }

  # ---------------------------------------------------------------------------------------------------------- rtnorm
  if ("rtnorm" %in% parts) {
    cat("rtnorm: truncated normal draws\n")
    # The exact CDF of N(0, 1) truncated to (a, b), on the side of the mean where the interval lies.
    cdf <- function(x, a, b) {
      x <- pmin(pmax(x, a), b)
      if (a >= 0) {
        la <- stats::pnorm(a, lower.tail = FALSE, log.p = TRUE)
        return(-expm1(stats::pnorm(x, lower.tail = FALSE, log.p = TRUE) - la) / -expm1(stats::pnorm(b, lower.tail = FALSE, log.p = TRUE) - la))
      }
      if (b <= 0) {
        lb <- stats::pnorm(b, log.p = TRUE)
        return((exp(stats::pnorm(x, log.p = TRUE) - lb) - exp(stats::pnorm(a, log.p = TRUE) - lb)) / -expm1(stats::pnorm(a, log.p = TRUE) - lb))
      }
      (stats::pnorm(x) - stats::pnorm(a)) / (stats::pnorm(b) - stats::pnorm(a))
    }
    # Robert (1995), Proposition 2.3: for a lower bound a > 0, the proposal a + Exp(alpha*), alpha* = (a + sqrt(a^2 + 4)) / 2,
    # accepted with probability exp(-(z - alpha*)^2 / 2); an upper bound b is handled by rejecting z > b. Negative
    # intervals by symmetry.
    robert <- function(n, a, b) {
      if (b <= 0) return(-robert(n, -b, -a))
      stopifnot(a > 0)
      al <- (a + sqrt(a^2 + 4)) / 2
      out <- numeric(0)
      while (length(out) < n) {
        z <- a + stats::rexp(4 * n, al)
        z <- z[stats::runif(4 * n) <= exp(-(z - al)^2 / 2) & z < b]
        out <- c(out, z)
      }
      out[seq_len(n)]
    }
    n <- 20000L
    moderate <- list(c(-1, 1), c(0.5, 2), c(-3, -1), c(-Inf, 0.3), c(-0.2, Inf), c(2, Inf), c(-Inf, -2.5), c(-4, 4), c(1.5, 1.6))
    far <- list(c(5, Inf), c(10, Inf), c(30, Inf), c(38, 40), c(-40, -38), c(35, 35.001), c(8, 8.5), c(-Inf, -20), c(39.999, 40))
    set.seed(2026121101)
    pMin <- 1
    for (ab in moderate) {
      x <- module$.rocBayesRtnorm(rep(ab[1], n), rep(ab[2], n))
      p <- suppressWarnings(stats::ks.test(x, function(v) cdf(v, ab[1], ab[2]))$p.value)
      pMin <- min(pMin, p)
      record("rtnorm", sprintf("moderate.%g.%g.ksP", ab[1], ab[2]), p)
      gate(p > 0.001 && all(is.finite(x)) && all(x >= ab[1] & x <= ab[2]),
           sprintf("moderate bounds (%g, %g): KS against the exact CDF", ab[1], ab[2]), sprintf("p = %s", fmt(p)))
    }
    for (ab in far) {
      x <- module$.rocBayesRtnorm(rep(ab[1], n), rep(ab[2], n))
      y <- robert(n, ab[1], ab[2])
      p1 <- suppressWarnings(stats::ks.test(x, function(v) cdf(v, ab[1], ab[2]))$p.value)
      p2 <- suppressWarnings(stats::ks.test(x, y)$p.value)
      p3 <- suppressWarnings(stats::ks.test(y, function(v) cdf(v, ab[1], ab[2]))$p.value)
      record("rtnorm", sprintf("far.%g.%g", ab[1], ab[2]), c(ksExactP = p1, ksRobertP = p2, robertVsExactP = p3))
      gate(p1 > 0.001 && p2 > 0.001 && all(is.finite(x)) && all(x >= ab[1] & x <= ab[2]),
           sprintf("far bounds (%g, %g): KS against the exact CDF and against Robert (1995)", ab[1], ab[2]),
           sprintf("p = %s and %s (Robert against the exact CDF: %s)", fmt(p1), fmt(p2), fmt(p3)))
    }
    # No NaN or Inf at bounds up to +-40, mixed in one call as the sampler does.
    bounds <- expand.grid(a = c(-Inf, -40, -39.9, -20, -1, 0, 1, 20, 39.9), b = c(-39.8, -19, 0, 2, 21, 40, Inf))
    bounds <- bounds[bounds$a < bounds$b, ]
    aa <- rep(bounds$a, each = 2000); bb <- rep(bounds$b, each = 2000)
    x <- module$.rocBayesRtnorm(aa, bb)
    ok <- all(is.finite(x)) && all(x >= aa & x <= bb)
    record("rtnorm", "boundsFinite", c(pairs = nrow(bounds), draws = length(x), ok = ok))
    gate(ok, sprintf("no NaN or Inf and every draw inside its bounds, %d bound pairs up to +-40, %d draws", nrow(bounds), length(x)))
    values("rtnorm")
  }

  # ----------------------------------------------------------------------------------------------------------- paper
  if ("paper" %in% parts) {
    cat("paper: van Doorn et al. (2020), rank sum example (Dalc, failed against passed)\n")
    ex <- getExacts()$paper.dalc
    x <- paperData()
    nSeeds <- reps(20L)
    fits <- cached("paper", nSeeds, function(i) {
      set.seed(2026121200 + i)
      t1 <- proc.time()[["elapsed"]]
      model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, samples)
      seconds <- proc.time()[["elapsed"]] - t1
      bf <- module$.rocBayesBayesFactors(model)
      rob <- module$.rocBayesRobustness(model, bf, widths = c(0.0005, 0.01, 0.1, 0.3, 1, sqrt(2)), details = TRUE)
      post <- module$.rocBayesPosteriorSummary(model, "twoSided", 0.95)
      list(model = model[c("M", "V", "chain", "delta", "d")], bf = bf[c("logBF", "logBF10", "error", "khat", "khatThreshold")],
           rob = rob$curve, levelUncertain = rob$levelUncertain, post = post[c("deltaQuantiles", "median", "lower", "upper", "mcse")],
           seconds = seconds)
    }, chunk = 1L)
    logBF <- t(vapply(fits, function(o) o$bf$logBF, numeric(3)))
    for (i in seq_along(fits)) {
      o <- fits[[i]]
      bfCheck(o$bf, ex, sprintf("paper example, seed %d", i))
      qCheck(o$model, ex, sprintf("paper example, seed %d", i))
      # The robustness curve at the six widths against the quadrature (widths unflagged, level or shape as F2).
      wex <- ex$widths
      for (h in hyps) {
        col <- c(twoSided = "logBF10", greater = "logBFPlus", less = "logBFMinus")[[h]]
        mcc <- c(twoSided = "mcseLogBF10", greater = "mcseLogBFPlus", less = "mcseLogBFMinus")[[h]]
        flc <- c(twoSided = "flagged", greater = "flaggedGreater", less = "flaggedLess")[[h]]
        err <- o$rob[[col]] - wex[, exCols[[h]]]
        fl <- o$rob[[flc]]
        if (!o$levelUncertain[[h]] && any(!fl))
          gate(all(abs(err[!fl]) <= 4 * o$rob[[mcc]][!fl] + ex$quadErr[[h]]),
               sprintf("paper example, seed %d: robustness curve under %s within 4 MCSE of the quadrature at the six widths", i, h),
               sprintf("max |error| / MCSE %s", fmt(max(abs(err[!fl]) / o$rob[[mcc]][!fl]))))
      }
    }
    q <- t(vapply(fits, function(o) o$post$deltaQuantiles, numeric(3)))
    auc <- t(vapply(fits, function(o) c(o$post$median, o$post$lower, o$post$upper), numeric(3)))
    record("paper", "exact", c(logBF10 = ex$logBF[[1]], BF01 = exp(-ex$logBF[[1]]), logBFplus0 = ex$logBF[[2]], logBFmin0 = ex$logBF[[3]],
                               q025 = ex$q("twoSided", 0.025), q50 = ex$q("twoSided", 0.5), q975 = ex$q("twoSided", 0.975),
                               quadErrLogBF10 = ex$quadErr[[1]]))
    record("paper", "module.mean", c(logBF10 = mean(logBF[, 1]), BF01 = mean(exp(-logBF[, 1])), sdLogBF10 = stats::sd(logBF[, 1]),
                                     meanError = mean(vapply(fits, function(o) o$bf$error[[1]], numeric(1))),
                                     q50 = mean(q[, 1]), q025 = mean(q[, 2]), q975 = mean(q[, 3]),
                                     aucMedian = mean(auc[, 1]), aucLower = mean(auc[, 2]), aucUpper = mean(auc[, 3]),
                                     seconds = mean(vapply(fits, `[[`, numeric(1), "seconds"))))
    cat(sprintf("  exact: BF01 %.4f (log BF10 %.5f), BF+0 %.4f, delta median %.4f, 95%% interval %.4f to %.4f\n", exp(-ex$logBF[[1]]),
                ex$logBF[[1]], exp(ex$logBF[[2]]), ex$q("twoSided", 0.5), ex$q("twoSided", 0.025), ex$q("twoSided", 0.975)))
    cat(sprintf("  module (%d seeds, mean): BF01 %.4f (log BF10 %.5f, SD %.4f, mean error %.2f%%), delta median %.4f, %.4f to %.4f\n",
                nSeeds, mean(exp(-logBF[, 1])), mean(logBF[, 1]), stats::sd(logBF[, 1]),
                mean(vapply(fits, function(o) o$bf$error[[1]], numeric(1))), mean(q[, 1]), mean(q[, 2]), mean(q[, 3])))
    values("paper")
  }

  # ----------------------------------------------------------------------------------------------------------- moves
  if ("moves" %in% parts) {
    cat("moves: the scale move on and off, and the earlier step 2\n")
    exs <- getExacts()
    q1 <- buildQ1()
    sets <- list(one200 = q1$q1.one200, split6 = q1$q1.split6, equal350 = q1$q1.equal350, hanley = markerData("hanleyMcNeil.rating"))
    exsets <- list(one200 = exs$q1.one200, split6 = exs$q1.split6, equal350 = exs$q1.equal350, hanley = refExact("hanleyMcNeil.rating"))
    variants <- list(default = list(scale = TRUE, hinges = 4L, fullZ = FALSE), noScale = list(scale = FALSE, hinges = 4L, fullZ = FALSE),
                     noScaleNoHinge = list(scale = FALSE, hinges = 0L, fullZ = FALSE), earlierStep2 = list(scale = TRUE, hinges = 4L, fullZ = TRUE))
    jobs <- expand.grid(seed = 1:3, variant = names(variants), name = names(sets), stringsAsFactors = FALSE)
    out <- cached("moves", nrow(jobs), function(i) {
      x <- sets[[jobs$name[i]]]
      v <- variants[[jobs$variant[i]]]
      sampler <- variantSampler(scale = v$scale, fullZStep2 = v$fullZ)
      set.seed(2026121300 + jobs$seed[i])
      t1 <- proc.time()[["elapsed"]]
      model <- sampler(x$cases, x$controls, r0, samples, nHinges = v$hinges)
      seconds <- proc.time()[["elapsed"]] - t1
      bf <- module$.rocBayesBayesFactors(model)
      list(model = model[c("M", "V", "chain")], bf = bf[c("logBF", "logBF10", "error", "khat", "khatThreshold")],
           seconds = seconds, acceptance = model$hingeAcceptance, essDelta = essOf(model$delta, model$chain),
           essD = essOf(model$d, model$chain), essT = essOf(bf$logT0, model$chain))
    }, chunk = 1L)
    # The default variant must equal the module's own sampler draw for draw (the substitution leaves it unchanged).
    set.seed(2026121301)
    same <- module$.rocBayesSampler(sets$split6$cases, sets$split6$controls, r0, samples)
    k <- which(jobs$name == "split6" & jobs$variant == "default" & jobs$seed == 1)
    gate(identical(same$M, out[[k]]$model$M), "the default variant reproduces the module's sampler exactly")
    for (i in seq_len(nrow(jobs))) {
      o <- out[[i]]
      ex <- exsets[[jobs$name[i]]]
      what <- sprintf("%s, %s, seed %d", jobs$name[i], jobs$variant[i], jobs$seed[i])
      bfCheck(o$bf, ex, what)
      qCheck(o$model, ex, what)
      record("moves", what, c(seconds = o$seconds, acceptance = o$acceptance, essDelta = o$essDelta, essD = o$essD, essT = o$essT,
                              essDeltaPerSecond = o$essDelta / o$seconds, essDPerSecond = o$essD / o$seconds, essTPerSecond = o$essT / o$seconds))
    }
    cat(sprintf("  %-9s %-15s %7s %6s %7s %7s %7s %7s %7s %7s\n", "data", "variant", "accept", "sec", "ESS d.", "ESS d", "ESS t", "d./s", "d/s", "t/s"))
    for (name in names(sets)) for (vn in names(variants)) {
      k <- which(jobs$name == name & jobs$variant == vn)
      v <- function(f) mean(vapply(out[k], function(o) as.numeric(o[[f]]), numeric(1)))
      cat(sprintf("  %-9s %-15s %7.3f %6.2f %7.0f %7.0f %7.0f %7.0f %7.0f %7.0f\n", name, vn, v("acceptance"), v("seconds"), v("essDelta"),
                  v("essD"), v("essT"), v("essDelta") / v("seconds"), v("essD") / v("seconds"), v("essT") / v("seconds")))
      record("moves", paste("mean", name, vn, sep = "."), c(seconds = v("seconds"), essDelta = v("essDelta"), essD = v("essD"), essT = v("essT"),
                                                         essDeltaPerSecond = v("essDelta") / v("seconds"), essDPerSecond = v("essD") / v("seconds"),
                                                         essTPerSecond = v("essT") / v("seconds")))
    }
    values("moves")
  }

  # ------------------------------------------------------------------------------------------------------------ rhat
  if ("rhat" %in% parts) {
    cat("rhat: R-hat, ESS, tail rule, side rule and the Bayes factor's MCSE and k-hat against posterior\n")
    q1 <- buildQ1()
    sets <- list(n20.bf10 = markerData("n20.bf10"), n100split.bf10 = markerData("n100split.bf10"), n20.separated = markerData("n20.separated"),
                 hanley = markerData("hanleyMcNeil.rating"), n20.tie5bf10 = markerData("n20.tie5bf10"), one200 = q1$q1.one200,
                 binary = q1$q1.binary, paper = paperData(), n100.bf1e10 = markerData("n100.bf1e10"))
    fits <- cached("rhat", length(sets), function(k) {
      set.seed(2026121400 + k)
      x <- sets[[k]]
      module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, samples)
    }, chunk = 1L)
    worst <- c(rhat = 0, essBulk = 0, tailEss = 0, nAlpha = 0, nH = 0, sideMcse = 0, bfMcse = 0, khat = 0)
    flagMismatch <- 0; checks <- 0; noteCounts <- c(rhatHigh = 0, tail = 0, side = 0)
    S <- 4L * samples
    mat <- function(v) matrix(v, ncol = 4)
    pe <- function(v) suppressWarnings(posterior::ess_basic(mat(v)))
    for (k in seq_along(sets)) {
      model <- fits[[k]]
      bf <- module$.rocBayesBayesFactors(model)
      # The Bayes factor's MCSE: posterior::mcse_mean of the linearised series.
      h0 <- -module$.rocBayesRelative(bf$logT0)
      series <- list(twoSided = h0, greater = h0 + module$.rocBayesRelative(bf$logXPlus), less = h0 + module$.rocBayesRelative(bf$logXMinus))
      for (h in hyps) {
        pm <- if (diff(range(series[[h]])) == 0) 0 else posterior::mcse_mean(mat(series[[h]]))
        worst[["bfMcse"]] <- max(worst[["bfMcse"]], if (pm == 0) abs(bf$error[[h]]) else abs(bf$error[[h]] / 100 / pm - 1))
      }
      for (nm in c("t0", "xPlus", "xMinus")) {
        lx <- bf[[c(t0 = "logT0", xPlus = "logXPlus", xMinus = "logXMinus")[[nm]]]]
        xs <- exp(lx - max(lx))
        if (is.na(bf$khat[[nm]])) next
        pk <- suppressWarnings(posterior::pareto_khat(mat(xs), tail = "right"))
        worst[["khat"]] <- max(worst[["khat"]], abs(bf$khat[[nm]] - pk))
      }
      for (h in hyps) for (level in c(0.5, 0.9, 0.95, 0.999)) {
        post <- module$.rocBayesPosteriorSummary(model, h, level)
        conv <- module$.rocBayesConvergence(model, bf, post, h)
        # R-hat and bulk ESS of every series, and the note's condition, recomputed with posterior.
        ser <- list(delta = model$delta, logT0 = bf$logT0, tailLower = exp(post$logTail$lower - max(post$logTail$lower)),
                    tailUpper = exp(post$logTail$upper - max(post$logTail$upper)))
        positive <- list(delta = model$delta, logT0 = exp(bf$logT0 - max(bf$logT0)), tailLower = ser$tailLower, tailUpper = ser$tailUpper)
        if (h != "twoSided") {
          ser$side <- exp(post$logSide - max(post$logSide))
          lx <- if (h == "greater") bf$logXPlus else bf$logXMinus
          ser$oneSided <- exp(lx - max(lx))
          positive$side <- ser$side; positive$oneSided <- ser$oneSided
        }
        rh <- c(); eb <- c()
        for (nm in names(ser)) {
          if (!all(is.finite(positive[[nm]])) || module$.rocBayesNearlyConstant(positive[[nm]])) {
            if (!is.na(conv$series[nm, "rhat"])) flagMismatch <- flagMismatch + 1
            next
          }
          rh[nm] <- posterior::rhat(mat(ser[[nm]]))
          eb[nm] <- posterior::ess_bulk(mat(ser[[nm]]))
          worst[["rhat"]] <- max(worst[["rhat"]], abs(conv$series[nm, "rhat"] - rh[nm]))
          worst[["essBulk"]] <- max(worst[["essBulk"]], abs(conv$series[nm, "essBulk"] / eb[nm] - 1))
        }
        high <- length(rh) > 0 && (max(rh) > 1.01 || any(is.na(eb) | eb < 400))
        checks <- checks + 1
        if (!identical(high, conv$rhatHigh)) flagMismatch <- flagMismatch + 1
        noteCounts[["rhatHigh"]] <- noteCounts[["rhatHigh"]] + high
        # The tail rule: ESS_T and n_alpha with posterior's ess_basic, and the side rule.
        tailFew <- c()
        for (side in c("lower", "upper")) {
          lt <- post$logTail[[side]]
          if (!is.finite(max(lt))) { tailFew[side] <- TRUE; next }
          tt <- exp(lt - max(lt))
          e <- pe(tt)
          nA <- e * sum(tt)^2 / (S * sum(tt^2))
          if (!is.na(e)) {
            worst[["tailEss"]] <- max(worst[["tailEss"]], abs(post$tailEss[[side]] / e - 1))
            worst[["nAlpha"]] <- max(worst[["nAlpha"]], abs(post$tailCount[[side]] / nA - 1))
          }
          tailFew[side] <- !( !is.na(e) && e >= 400 && nA >= 20)
        }
        sideShort <- FALSE
        if (h != "twoSided") {
          w <- ser$side
          e <- pe(w)
          nH <- e * sum(w)^2 / (S * sum(w^2))
          relMcse <- if (diff(range(w)) == 0) 0 else if (is.na(e)) stats::sd(w) / mean(w) else posterior::mcse_mean(mat(w)) / mean(w)
          if (!is.na(e)) {
            worst[["nH"]] <- max(worst[["nH"]], abs(post$sideCount / nH - 1))
            if (relMcse > 0) worst[["sideMcse"]] <- max(worst[["sideMcse"]], abs(post$sideMcse / relMcse - 1))
          }
          sideShort <- !(isTRUE(stats::sd(w) / mean(w) <= 0.05) || (!is.na(nH) && nH >= 20 && relMcse <= 0.05))
        }
        if (!identical(unname(tailFew[["lower"]]), post$lowerFew) || !identical(unname(tailFew[["upper"]]), post$upperFew) ||
            !identical(sideShort, post$sideShort)) {
          flagMismatch <- flagMismatch + 1
          cat(sprintf("    mismatch: %s, %s, level %g\n", names(sets)[k], h, level))
        }
        noteCounts[["tail"]] <- noteCounts[["tail"]] + any(tailFew)
        noteCounts[["side"]] <- noteCounts[["side"]] + sideShort
      }
    }
    record("rhat", "maxDiff", worst)
    record("rhat", "notes", c(checks = checks, mismatches = flagMismatch, noteCounts))
    gate(worst[["rhat"]] <= 1e-10 && worst[["essBulk"]] <= 1e-10, "R-hat and bulk ESS equal posterior's to 1e-10",
         sprintf("%s, %s", fmt(worst[["rhat"]]), fmt(worst[["essBulk"]])))
    gate(worst[["tailEss"]] <= 1e-8 && worst[["nAlpha"]] <= 1e-8 && worst[["nH"]] <= 1e-8,
         "tail ESS, n_alpha and n_h equal posterior's ess_basic to 1e-8 relative",
         sprintf("%s, %s, %s", fmt(worst[["tailEss"]]), fmt(worst[["nAlpha"]]), fmt(worst[["nH"]])))
    gate(worst[["sideMcse"]] <= 1e-8 && worst[["bfMcse"]] <= 1e-8, "side-rule MCSE and Bayes factor MCSE equal posterior::mcse_mean to 1e-8 relative",
         sprintf("%s, %s", fmt(worst[["sideMcse"]]), fmt(worst[["bfMcse"]])))
    gate(worst[["khat"]] <= 1e-8, "k-hat of the Savage-Dickey and side-mass terms equals posterior::pareto_khat to 1e-8", fmt(worst[["khat"]]))
    gate(flagMismatch == 0, sprintf("the convergence, tail-rule and side-rule notes show exactly when their conditions hold (%d cases: 9 data sets, 3 hypotheses, 4 levels)", checks),
         sprintf("%d mismatches; notes: R-hat %d, tail %d, side %d", flagMismatch, noteCounts[["rhatHigh"]], noteCounts[["tail"]], noteCounts[["side"]]))
    values("rhat")
  }

  # ---------------------------------------------------------------------------------------------------------- robust
  if ("robust" %in% parts) {
    cat("robust: separate runs at six widths, negative control, class splits, full-z weights, flags at every grid width\n")
    markers <- c("n100.bf10", "n100r14.bf10", "n100split.bf10", "n20.bf10", "n20split.bf3", "n100r14.bf1000", "n100split.bf1000",
                 "n100.tie5bf1000", "hanleyMcNeil.rating")
    split <- c(n100.bf10 = "1:1 (50:50)", n100r14.bf10 = "1:4 (20:80)", n100split.bf10 = "1:9 (10:90)", n20.bf10 = "1:1 (10:10)",
               n20split.bf3 = "1:9 (2:18)", n100r14.bf1000 = "1:4 (20:80)", n100split.bf1000 = "1:9 (10:90)",
               n100.tie5bf1000 = "1:1, 5 tie groups", hanleyMcNeil.rating = "51:58, 5 tie groups")
    ws <- c(0.0005, 0.01, 0.1, 0.3, 1, sqrt(2))
    wsId <- c("5e-04", "0.01", "0.1", "0.3", "1", "1.414213562")
    cols <- c(twoSided = "logBF10", greater = "logBFPlus", less = "logBFMinus")
    mcCols <- c(twoSided = "mcseLogBF10", greater = "mcseLogBFPlus", less = "mcseLogBFMinus")
    flagCols <- c(twoSided = "flagged", greater = "flaggedGreater", less = "flaggedLess")
    shapeCols <- c(twoSided = "mcseShape10", greater = "mcseShapePlus", less = "mcseShapeMinus")
    nSeeds <- 3L
    samplerMu <- variantSampler(storeMu = TRUE)
    # Curves from the run at r0, with the flag check at every grid width and the full-z weights.
    curveJobs <- expand.grid(seed = seq_len(nSeeds), marker = markers, stringsAsFactors = FALSE)
    curves <- cached("robust-curve", nrow(curveJobs), function(i) {
      x <- markerData(curveJobs$marker[i])
      set.seed(2026121500 + 10 * match(curveJobs$marker[i], markers) + curveJobs$seed[i])
      model <- samplerMu(x$cases, x$controls, r0, samples)
      bf <- module$.rocBayesBayesFactors(model)
      rob <- module$.rocBayesRobustness(model, bf, details = TRUE)
      at <- module$.rocBayesRobustness(model, bf, widths = ws, details = TRUE)$curve
      S <- length(model$d); N <- model$m + model$n
      sigmaD <- sqrt(1 / model$m + 1 / model$n)
      thr <- module$.rocBayesKhatThreshold(S)
      grid <- rob$curve$r[rob$curve$mark == "grid"]
      # Flags at every grid width against posterior's ess_basic and pareto_khat on the same weights and terms.
      diagP <- function(logX) {
        w <- exp(logX - max(logX))
        if (diff(range(w)) <= 1e-10 * max(w)) return(FALSE)
        m <- matrix(w, ncol = 4)
        e <- suppressWarnings(posterior::ess_basic(m))
        rEff <- if (is.na(e)) 1 else min(1, e / S)
        kh <- suppressWarnings(posterior::pareto_khat(m, tail = "right"))
        rEff * sum(w)^2 / sum(w^2) < 400 || (!is.na(kh) && kh > thr)
      }
      ownPlus <- diagP(bf$logXPlus); ownMinus <- diagP(bf$logXMinus)
      flagP <- t(vapply(seq_along(grid), function(j) {
        r <- grid[j]
        if (r == r0) return(c(FALSE, FALSE, FALSE))
        lw <- module$.rocBayesLogVoigt(model$d, r, sigmaD) - bf$logPsi0
        lo <- module$.rocBayesSideLogOddsInterpolated(model$d, r, sigmaD)
        two <- diagP(lw)
        c(two, two || ownPlus || diagP(lw + stats::plogis(lo, log.p = TRUE)), two || ownMinus || diagP(lw + stats::plogis(-lo, log.p = TRUE)))
      }, logical(3)))
      # Full-z weights: mu in place of d and 4 / N in place of sigma_d^2.
      sigmaZ <- 2 / sqrt(N)
      lz0 <- module$.rocBayesLogVoigt(model$mu, r0, sigmaZ)
      fullZ <- t(vapply(c(grid, 1, sqrt(2)), function(r) {
        module$.rocBayesWeightDiagnostics(module$.rocBayesLogVoigt(model$mu, r, sigmaZ) - lz0, model$chain, thr, FALSE)[1:4]
      }, numeric(4)))
      # Negative control: the unweighted average of p_r(delta = 0 | y_s), log BF(r) = log c(0; r) - log mean_s p_r(0 | y_s).
      naive <- t(vapply(ws, function(r) {
        lt <- -log(pi * r) + stats::dnorm(model$d, 0, sigmaD, log = TRUE) - module$.rocBayesLogVoigt(model$d, r, sigmaD)
        c(logBF10 = -log(pi * r) - (module$.rocBayesLogSumExp(lt) - log(S)),
          mcse = module$.rocBayesMcseMean(module$.rocBayesRelative(lt), model$chain))
      }, numeric(2)))
      list(curve = rob$curve, at = at, levelUncertain = rob$levelUncertain, flagP = flagP, fullZ = fullZ, naive = naive,
           bf = bf[c("logBF", "logBF10", "error", "khat", "khatThreshold")],
           rho = stats::var(model$d) / stats::var(model$delta), rhoZ = stats::var(model$mu) / stats::var(model$delta))
    }, chunk = 1L)
    sepJobs <- expand.grid(seed = seq_len(nSeeds), w = seq_along(ws), marker = markers, stringsAsFactors = FALSE)
    seps <- cached("robust-separate", nrow(sepJobs), function(i) {
      x <- markerData(sepJobs$marker[i])
      set.seed(2026121600 + 100 * match(sepJobs$marker[i], markers) + 10 * sepJobs$w[i] + sepJobs$seed[i])
      model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", ws[sepJobs$w[i]], samples)
      module$.rocBayesBayesFactors(model)[c("logBF", "logBF10", "error", "khat", "khatThreshold")]
    }, chunk = 3L)
    tab <- NULL
    for (mk in markers) {
      ex <- refExact(mk)
      exW <- t(vapply(wsId, function(w) vapply(hyps, function(h) ex$width(w, h), numeric(1)), numeric(3)))
      for (s in seq_len(nSeeds)) {
        o <- curves[[which(curveJobs$marker == mk & curveJobs$seed == s)]]
        grid <- o$curve$mark == "grid"
        what <- sprintf("%s, seed %d", mk, s)
        gate(all(o$flagP == as.matrix(o$curve[grid, flagCols])), sprintf("%s: flags equal the rule with posterior at all %d grid widths", what, sum(grid)))
        for (h in hyps) {
          fl <- o$at[[flagCols[[h]]]]
          cur <- o$at[[cols[[h]]]]
          mc <- o$at[[mcCols[[h]]]]
          quad <- ex$quadErr[[h]]
          errEx <- cur - exW[, h]
          # (1) The curve against the quadrature: the level, or the shape where the level flag is set (F2).
          if (o$levelUncertain[[h]]) {
            shapeErr <- (cur - o$bf$logBF[[h]]) - (exW[, h] - ex$logBF[[h]])
            if (any(!fl)) gate(all(abs(shapeErr[!fl]) <= 4 * o$at[[shapeCols[[h]]]][!fl] + 2 * quad),
                               sprintf("%s, %s: level flag set; the curve's shape within 4 MCSE of the exact shape at the unflagged widths", what, h),
                               sprintf("max |shape error| %s", fmt(max(abs(shapeErr[!fl])))))
          } else if (any(!fl)) {
            gate(all(abs(errEx[!fl]) <= 4 * mc[!fl] + quad), sprintf("%s, %s: curve within 4 MCSE of the quadrature at the unflagged widths", what, h),
                 sprintf("max |error| / MCSE %s", fmt(max(abs(errEx[!fl]) / mc[!fl]))))
          }
          # (2) Separate runs at each width: against the quadrature, and against the curve (4 combined MCSE).
          for (w in seq_along(ws)) {
            sp <- seps[[which(sepJobs$marker == mk & sepJobs$seed == s & sepJobs$w == w)]]
            spNoted <- { f <- module$.rocBayesBfFlags(sp, h); f$veryLarge != "none" || f$imprecise }
            spMc <- sp$error[[h]] / 100
            errSep <- sp$logBF[[h]] - exW[w, h]
            diffCS <- cur[w] - sp$logBF[[h]]
            comb <- sqrt(mc[w]^2 + spMc^2)
            okSep <- abs(errSep) <= 4 * spMc + quad
            okCS <- abs(diffCS) <= 4 * comb
            if (!spNoted)
              gate(okSep, sprintf("%s, %s, r = %g: separate run within 4 MCSE of the quadrature", what, h, ws[w]), sprintf("%+.4f, 4 MCSE %.4f", errSep, 4 * spMc))
            if (!spNoted && !o$levelUncertain[[h]] && !fl[w])
              gate(okCS, sprintf("%s, %s, r = %g: curve within 4 combined MCSE of the separate run", what, h, ws[w]), sprintf("%+.4f, 4 MCSE %.4f", diffCS, 4 * comb))
            tab <- rbind(tab, data.frame(marker = mk, seed = s, hypothesis = h, r = ws[w], flagged = fl[w], levelFlag = o$levelUncertain[[h]],
                                         separateNoted = spNoted, curveErr = errEx[w], curveMcse = mc[w], sepErr = errSep, sepMcse = spMc,
                                         curveMinusSep = diffCS, combinedMcse = comb, stringsAsFactors = FALSE))
          }
        }
        # (3) Negative control: the unweighted average must fail away from r0.
        nErr <- o$naive[, "logBF10"] - exW[, "twoSided"]
        fails <- abs(nErr) > 4 * o$naive[, "mcse"] + ex$quadErr[["twoSided"]]
        record("robust", paste("negative", mk, s, sep = "."), c(setNames(nErr, paste0("err.r", wsId)), setNames(o$naive[, "mcse"], paste0("mcse.r", wsId)), failingWidths = sum(fails)))
        if (!o$levelUncertain[["twoSided"]])
          gate(any(fails), sprintf("%s: the negative control (unweighted average) fails at one or more widths", what),
               sprintf("fails at %s; errors %s", paste(signif(ws[fails], 3), collapse = ", "), paste(sprintf("%+.3f", nErr), collapse = " ")))
        record("robust", paste("rho", mk, s, sep = "."), c(rho = o$rho, rhoFullZ = o$rhoZ))
        # Weight diagnostics with d and with mu (full z), at the six widths and the minimum over the grid.
        g <- o$curve[grid, ]
        fz <- o$fullZ[seq_len(sum(grid)), ]
        pick <- vapply(ws, function(w) which.min(abs(g$r - w)), integer(1))
        record("robust", paste("weights", mk, s, sep = "."),
               c(minEssW.d = min(g$weightEss), minEssW.fullZ = min(fz[, "ess"]), minKish.d = min(g$kish), minKish.fullZ = min(fz[, "kish"]),
                 maxKhat.d = max(g$khat, na.rm = TRUE), maxKhat.fullZ = max(fz[, "khat"], na.rm = TRUE),
                 flagged.d = sum(g$flagged), flagged.fullZ = sum(fz[, "ess"] < 400 | (!is.na(fz[, "khat"]) & fz[, "khat"] > module$.rocBayesKhatThreshold(10000))),
                 setNames(g$weightEss[pick], paste0("essW.d.r", wsId)), setNames(fz[pick, "ess"], paste0("essW.fullZ.r", wsId)),
                 setNames(g$rEff[pick], paste0("rEff.d.r", wsId)), setNames(fz[pick, "rEff"], paste0("rEff.fullZ.r", wsId)),
                 setNames(g$khat[pick], paste0("khat.d.r", wsId)), setNames(fz[pick, "khat"], paste0("khat.fullZ.r", wsId))))
        cat(sprintf("  %s [%s]: rho %.3f (full z %.3f); smallest ESS_w over the grid %.0f with d, %.0f with mu; widths flagged %d with d, %d with mu\n",
                    what, split[[mk]], o$rho, o$rhoZ, min(g$weightEss), min(fz[, "ess"]), sum(g$flagged),
                    sum(fz[, "ess"] < 400 | (!is.na(fz[, "khat"]) & fz[, "khat"] > 0.7))))
      }
    }
    utils::write.csv(tab, file.path(outDir, "robust-table.csv"), row.names = FALSE)
    u <- !tab$flagged & !tab$levelFlag
    record("robust", "summary", c(maxCurveErrOverMcse = max(abs(tab$curveErr[u]) / tab$curveMcse[u]),
                                   maxSepErrOverMcse = max(abs(tab$sepErr[!tab$separateNoted]) / tab$sepMcse[!tab$separateNoted]),
                                   maxCurveMinusSepOverComb = max(abs(tab$curveMinusSep[u & !tab$separateNoted]) / tab$combinedMcse[u & !tab$separateNoted]),
                                   flaggedRows = sum(tab$flagged), levelFlagRows = sum(tab$levelFlag), separateNotedRows = sum(tab$separateNoted)))
    values("robust")
  }

  # ---------------------------------------------------------------------------------------------------------- linear
  if ("linear" %in% parts) {
    cat("linear: linearised MCSE of the quantiles, 200 seeds per data set, default samples\n")
    R <- reps(200L)
    sets <- list(n2.caseAbove = list(marker = "n2.caseAbove", neg = FALSE, gated = "twoSided"),
                 n20.bf10 = list(marker = "n20.bf10", neg = FALSE, gated = "twoSided"),
                 n20.separated = list(marker = "n20.separated", neg = FALSE, gated = "twoSided"),
                 n20.tie5bf10 = list(marker = "n20.tie5bf10", neg = FALSE, gated = "twoSided"),
                 hanley = list(marker = "hanleyMcNeil.rating", neg = FALSE, gated = "twoSided"),
                 n20.bf10.negated = list(marker = "n20.bf10", neg = TRUE, gated = "greater"))
    alphas <- c(0.025, 0.05, 0.5, 0.95, 0.975)
    jobs <- expand.grid(seed = seq_len(R), set = names(sets), stringsAsFactors = FALSE)
    # Each run also stores the tail-rule notes of the two 95% limits under every hypothesis (cache tag "linear2"; the
    # quantiles and MCSEs equal those of the first run, tag "linear", which had no notes).
    out <- cached("linear2", nrow(jobs), function(i) {
      s <- sets[[jobs$set[i]]]
      x <- markerData(s$marker)
      set.seed(2026121700 + 1000 * match(jobs$set[i], names(sets)) + jobs$seed[i])
      model <- module$.rocBayesFitModel(x$cases, x$controls, if (s$neg) "lower" else "higher", r0, samples)
      t(vapply(hyps, function(h) {
        q <- module$.rocBayesQuantile(alphas, model$M, model$V, h)
        mc <- vapply(seq_along(alphas), function(k) module$.rocBayesQuantileMcse(q[k], alphas[k], model$M, model$V, model$chain, h), numeric(1))
        post <- module$.rocBayesPosteriorSummary(model, h, 0.95)
        c(q, mc, lowerFew = post$lowerFew, upperFew = post$upperFew)
      }, numeric(2 * length(alphas) + 2)))
    }, chunk = 20L)
    # The exact posterior CDF and density of delta for each data set (negated marker: the negated data with direction
    # "higher", which is what direction "lower" fits).
    linExFile <- file.path(outDir, "linear-exact.rds")
    linEx <- if (file.exists(linExFile)) readRDS(linExFile) else {
      e <- parallel::mclapply(names(sets), function(nm) {
        x <- markerData(sets[[nm]]$marker)
        if (sets[[nm]]$neg) x <- list(cases = -x$cases, controls = -x$controls)
        g <- exact$bxGroups(c(x$cases, x$controls), c(rep(TRUE, length(x$cases)), rep(FALSE, length(x$controls))))
        f <- exact$bxExact(g, r0 = r0, alphas = alphas, verbose = FALSE)
        list(M = f$M, lbf = f$lbf, q = f$q, quadErrCdf = f$quadErrCdf)
      }, mc.cores = min(cores, length(sets)), mc.preschedule = FALSE)
      names(e) <- names(sets)
      saveRDS(e, linExFile)
      e
    }
    # Gate (decision "Validation gates (2026-12-03)", Q2): on the posterior CDF scale after Vehtari et al. (2021,
    # section 4.4). Per run h_s = F(q_s) - alpha, with F the exact posterior CDF under the hypothesis, and the reported
    # MCSE carried to that scale as MCSE_s f(q_s), f the exact density. A limit whose tail-rule note fires in any run is
    # exempt from the RMS and bias gates; for it the note is gated instead: at most 1% of runs more than 4 MCSE off
    # (|h_s| > 4 MCSE_s f(q_s)) without a note, as in the Bayes factor row. Other cells: RMS of MCSE_s f(q_s) over the
    # SD of h_s in 0.8 to 1.25, and |mean h_s| within 3 SE(mean h) plus the quadrature error of the CDF.
    for (nm in names(sets)) {
      s <- sets[[nm]]
      ex <- linEx[[nm]]
      k <- which(jobs$set == nm)
      for (h in hyps) {
        hx <- hypShort[[h]]
        lZ <- exact$bxLogZ(ex$lbf, hx)
        for (j in seq_along(alphas)) {
          a <- alphas[j]
          qs <- vapply(out[k], function(o) o[h, j], numeric(1))
          ms <- vapply(out[k], function(o) o[h, length(alphas) + j], numeric(1))
          noteCol <- if (a == 0.025) "lowerFew" else if (a == 0.975) "upperFew" else NA
          noted <- if (is.na(noteCol)) rep(FALSE, length(k)) else vapply(out[k], function(o) o[h, noteCol] == 1, logical(1))
          Fq <- vapply(qs, function(t) exact$bxCdf(ex$M, t, hx, ex$lbf), numeric(1))
          fq <- exact$bxDensity(ex$M, qs, lZ)
          hs <- Fq - a
          mcF <- ms * fq
          sdh <- stats::sd(hs)
          ratio <- sqrt(mean(mcF^2)) / sdh
          bias <- mean(hs)
          biasTol <- 3 * sdh / sqrt(length(hs)) + ex$quadErrCdf[[hx]]
          far <- abs(hs) > 4 * mcF
          farNoNote <- mean(far & !noted)
          record("linear", sprintf("%s.%s.q%s", nm, h, a), c(ratio = ratio, bias = bias, biasTol = biasTol, sd = sdh, noted = sum(noted),
                                                          farWithoutNote = farNoNote, deltaBias = mean(qs) - ex$q[format(a), hx]))
          if (h == s$gated && a %in% c(0.025, 0.5, 0.975)) {
            if (any(noted)) {
              gate(farNoNote <= 0.01, sprintf("%s, %s, quantile %g (tail note in %d of %d runs, exempt from the RMS and bias gates): runs more than 4 MCSE off without a note at most 1%%",
                                             nm, h, a, sum(noted), length(noted)), sprintf("%.1f%%", 100 * farNoNote))
              cat(sprintf("  reported: %s, %s, quantile %g: CDF scale ratio %s, bias %+.5f (bound %.5f)\n", nm, h, a, fmt(ratio), bias, biasTol))
            } else {
              gate(ratio >= 0.8 && ratio <= 1.25, sprintf("%s, %s, quantile %g: RMS of the MCSE over the SD over seeds, CDF scale, in 0.8 to 1.25", nm, h, a), fmt(ratio))
              gate(abs(bias) <= biasTol, sprintf("%s, %s, quantile %g: mean of F(q) - alpha within 3 SE plus the quadrature error", nm, h, a),
                   sprintf("%+.5f, bound %.5f", bias, biasTol))
            }
          } else {
            cat(sprintf("  reported: %s, %s, quantile %g: CDF scale ratio %s, bias %+.5f (bound %.5f), tail note in %d runs, %.1f%% far without a note\n",
                        nm, h, a, fmt(ratio), bias, biasTol, sum(noted), 100 * farNoNote))
          }
        }
      }
    }
    values("linear")
  }

  # ------------------------------------------------------------------------------------------------------------ mcse
  if ("mcse" %in% parts) {
    cat("mcse: MCSE estimates and digits, aSAH, 500 seeds, samples = 500\n")
    exs <- getExacts()
    R <- reps(500L)
    markersA <- c("s100b", "ndka")
    jobs <- expand.grid(seed = seq_len(R), marker = markersA, stringsAsFactors = FALSE)
    out <- cached("mcse", nrow(jobs), function(i) {
      x <- asah(jobs$marker[i])
      set.seed(2026121800 + 1000 * match(jobs$marker[i], markersA) + jobs$seed[i])
      model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, 500L)
      bf <- module$.rocBayesBayesFactors(model)
      lapply(setNames(hyps, hyps), function(h) {
        post <- module$.rocBayesPosteriorSummary(model, h, 0.95)
        list(logBF = bf$logBF[[h]], mcseLogBF = bf$error[[h]] / 100, auc = c(post$median, post$lower, post$upper),
             mcse = unname(post$mcse), digits = unname(post$digits), flags = module$.rocBayesBfFlags(bf, h))
      })
    }, chunk = 25L)
    for (mk in markersA) {
      ex <- exs[[paste0("asah.", mk)]]
      k <- which(jobs$marker == mk)
      for (h in hyps) {
        lb <- vapply(out[k], function(o) o[[h]]$logBF, numeric(1))
        mlb <- vapply(out[k], function(o) o[[h]]$mcseLogBF, numeric(1))
        auc <- t(vapply(out[k], function(o) o[[h]]$auc, numeric(3)))
        mca <- t(vapply(out[k], function(o) o[[h]]$mcse, numeric(3)))
        ratios <- c(logBF = stats::sd(lb) / mean(mlb), median = stats::sd(auc[, 1]) / mean(mca[, 1]),
                    lower = stats::sd(auc[, 2]) / mean(mca[, 2]), upper = stats::sd(auc[, 3]) / mean(mca[, 3]))
        exAuc <- stats::pnorm(c(ex$q(h, 0.5), ex$q(h, 0.025), ex$q(h, 0.975)) / sqrt(2))
        record("mcse", paste(mk, h, sep = "."), c(ratios, biasLogBF = mean(lb) - ex$logBF[[h]], sdLogBF = stats::sd(lb),
                                                 setNames(colMeans(auc) - exAuc, c("biasMedian", "biasLower", "biasUpper")),
                                                 noted = mean(vapply(out[k], function(o) o[[h]]$flags$imprecise || o[[h]]$flags$veryLarge != "none", logical(1)))))
        for (nm in names(ratios))
          gate(ratios[[nm]] >= 0.85 && ratios[[nm]] <= 1.15, sprintf("aSAH %s, %s, %s: SD over seeds over the mean reported MCSE in 0.85 to 1.15", mk, h, nm), fmt(ratios[[nm]]))
      }
    }
    # Digits: the decimals follow the rule, and the count of shown values that differ from the exact value rounded to the
    # same decimals is compared with a prediction. Gate (decision "Validation gates (2026-12-03)", Q3): the position-aware
    # prediction from each run's own tau and d, P(round(X, d) != round(t, d)) for X ~ N(t, tau^2) with t the exact value,
    # summed over cells; the SE is clustered on the run (seed), since a run's cells share one set of chains; pass when
    # |O - E| / SE <= 4. The spec's first prediction, 0.8 tau / u per cell, is reported: it is the average over a uniform
    # position of t in its rounding cell, which fixed data sets do not give.
    for (hsetName in c("twoSided", "all")) {
      hset <- if (hsetName == "all") hyps else "twoSided"
      obs <- 0; pred <- 0; varSum <- 0; ruleOk <- TRUE; nCells <- 0; predOff <- 0; varOff <- 0
      runResid <- numeric(0)
      for (mk in markersA) {
        ex <- exs[[paste0("asah.", mk)]]
        k <- which(jobs$marker == mk)
        resid <- setNames(numeric(length(k)), paste(mk, k))
        for (h in hset) {
          exAuc <- stats::pnorm(c(ex$q(h, 0.5), ex$q(h, 0.025), ex$q(h, 0.975)) / sqrt(2))
          for (ii in seq_along(k)) {
            o <- out[[k[ii]]]
            d <- o[[h]]$digits; tau <- o[[h]]$mcse
            ruleOk <- ruleOk && all(d == pmax(0, pmin(3, floor(-log10(2 * tau)))))
            u <- 10^-d
            differ <- round(o[[h]]$auc, d) != round(exAuc, d)
            p <- pmin(1, sqrt(2 / pi) * tau / u)
            obs <- obs + sum(differ); pred <- pred + sum(p); varSum <- varSum + sum(p * (1 - p)); nCells <- nCells + 3
            # The same with the exact value's position within its rounding cell: P(round(X, d) != round(t, d)) for
            # X ~ N(t, tau^2). 0.8 tau / u is this probability averaged over a uniform position, which a fixed data set
            # does not have (reported, see the README).
            off <- exAuc - (round(exAuc, d) - u / 2)
            pOff <- ifelse(tau > 0, 1 - (stats::pnorm((u - off) / pmax(tau, 1e-300)) - stats::pnorm(-off / pmax(tau, 1e-300))), 0)
            predOff <- predOff + sum(pOff); varOff <- varOff + sum(pOff * (1 - pOff))
            resid[ii] <- resid[ii] + sum(differ) - sum(pOff)
          }
        }
        runResid <- c(runResid, resid)
      }
      z <- (obs - pred) / sqrt(varSum)
      seCluster <- sqrt(sum(runResid^2))
      zCluster <- (obs - predOff) / seCluster
      record("mcse", paste0("digits.", hsetName), c(cells = nCells, observed = obs, predicted = pred, se = sqrt(varSum), z = z,
                                                     predictedWithPosition = predOff, seWithPosition = sqrt(varOff),
                                                     zWithPosition = (obs - predOff) / sqrt(varOff), seCluster = seCluster, zCluster = zCluster))
      cat(sprintf("  reported: against the spec's 0.8 tau / u: observed %d, predicted %.1f, SE %.1f, z %+.2f\n", obs, pred, sqrt(varSum), z))
      gate(ruleOk, sprintf("digits follow d = max(0, min(3, floor(-log10(2 MCSE)))) in every cell (%s)", if (length(hset) == 1) "H1" else "all hypotheses"))
      gate(abs(zCluster) <= 4, sprintf("digits (%s, %d cells): shown values that differ from the exact value against the position-aware prediction, SE clustered on the run",
                                       if (length(hset) == 1) "H1" else "all hypotheses", nCells),
           sprintf("observed %d, predicted %.1f, SE %.1f (binomial %.1f), z %+.2f", obs, predOff, seCluster, sqrt(varOff), zCluster))
    }
    values("mcse")
  }

  # -------------------------------------------------------------------------------------------------------- ordinary
  if ("ordinary" %in% parts) {
    cat("ordinary: the notes on ordinary data at the default samples\n")
    R <- reps(50L)
    settings <- expand.grid(N = c(20L, 50L, 100L, 300L, 1000L), split = c("1:1", "1:4"), A = c(0.5, 0.6, 0.75, 0.9), stringsAsFactors = FALSE)
    jobs <- expand.grid(rep = seq_len(R), setting = seq_len(nrow(settings)))
    out <- cached("ordinary", nrow(jobs), function(i) {
      st <- settings[jobs$setting[i], ]
      m <- if (st$split == "1:1") st$N / 2 else st$N / 5
      n <- st$N - m
      set.seed(2026121900 + 1000 * jobs$setting[i] + jobs$rep[i])
      mu <- sqrt(2) * stats::qnorm(st$A)
      x <- list(cases = stats::rnorm(m, mu), controls = stats::rnorm(n))
      t1 <- proc.time()[["elapsed"]]
      model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, samples)
      res <- list()
      for (h in hyps) for (level in c(0.95, 0.999)) {
        row <- module$.rocBayesMarkerRow(model, h, level, "BF10")
        res[[paste(h, level)]] <- c(imprecise = row$imprecise, veryLarge = row$veryLarge != "none", rhatHigh = row$rhatHigh,
                                    lowerFew = row$lowerFew, upperFew = row$upperFew, sideShort = row$sideShort,
                                    separation = !is.null(row$separationNote),
                                    blank = any(!is.finite(c(row$bf, row$error, row$median, row$lower, row$upper, row$mcse))))
      }
      seconds <- proc.time()[["elapsed"]] - t1
      robFlag <- NA
      if (jobs$rep[i] <= 10) {
        rob <- module$.rocBayesRobustness(model, oneSided = character(0))
        robFlag <- c(anyWidth = nrow(rob$flaggedRuns$twoSided) > 0, level = rob$levelUncertain[["twoSided"]], finite = rob$allFinite[["twoSided"]])
      }
      list(flags = do.call(rbind, res), seconds = seconds, rob = robFlag)
    }, chunk = 10L)
    flagArr <- lapply(out, `[[`, "flags")
    share <- function(key, cols, rows = seq_along(out)) mean(vapply(flagArr[rows], function(f) any(f[key, cols] == 1), logical(1)))
    warnCols <- c("imprecise", "veryLarge", "rhatHigh", "lowerFew", "upperFew", "sideShort")
    tail95 <- share("twoSided 0.95", c("lowerFew", "upperFew"))
    any95 <- share("twoSided 0.95", warnCols)
    cat(sprintf("  H1, 95%%: tail-rule note in %.2f%% of %d runs; any warning note in %.2f%%\n", 100 * tail95, length(out), 100 * any95))
    for (h in hyps) for (level in c(0.95, 0.999)) {
      key <- paste(h, level)
      s <- vapply(c(warnCols, "separation"), function(cc) share(key, cc), numeric(1))
      record("ordinary", sprintf("%s.%g", h, level), c(s, tailRule = share(key, c("lowerFew", "upperFew")), anyWarning = share(key, warnCols),
                                                     tailOrSide = share(key, c("lowerFew", "upperFew", "sideShort"))))
      cat(sprintf("  %s, level %g: tail rule %.2f%%, side rule %.2f%%, imprecise %.2f%%, very large %.2f%%, R-hat %.2f%%, any warning %.2f%% (separation note %.2f%%)\n",
                  h, level, 100 * share(key, c("lowerFew", "upperFew")), 100 * s[["sideShort"]], 100 * s[["imprecise"]], 100 * s[["veryLarge"]],
                  100 * s[["rhatHigh"]], 100 * share(key, warnCols), 100 * s[["separation"]]))
    }
    for (N in unique(settings$N)) {
      rows <- which(settings$N[jobs$setting] == N)
      record("ordinary", sprintf("byN.%d", N), c(tailRule = share("twoSided 0.95", c("lowerFew", "upperFew"), rows),
                                                 anyWarning = share("twoSided 0.95", warnCols, rows),
                                                 seconds = mean(vapply(out[rows], `[[`, numeric(1), "seconds"))))
    }
    for (s in seq_len(nrow(settings))) {
      rows <- which(jobs$setting == s)
      record("ordinary", sprintf("setting.N%d.%s.A%g", settings$N[s], settings$split[s], settings$A[s]),
             c(tailRule = share("twoSided 0.95", c("lowerFew", "upperFew"), rows), anyWarning = share("twoSided 0.95", warnCols, rows)))
    }
    rob <- do.call(rbind, lapply(out, `[[`, "rob"))
    rob <- rob[!is.na(rob[, 1]), , drop = FALSE]
    record("ordinary", "robustness", c(runs = nrow(rob), anyWidthFlagged = mean(rob[, "anyWidth"]), levelFlag = mean(rob[, "level"]), allFinite = mean(rob[, "finite"])))
    cat(sprintf("  robustness plot (H1, %d runs): some width flagged in %.1f%%, level flag in %.1f%%, all finite in %.1f%%\n",
                nrow(rob), 100 * mean(rob[, "anyWidth"]), 100 * mean(rob[, "level"]), 100 * mean(rob[, "finite"])))
    blanks <- sum(vapply(flagArr, function(f) any(f[, "blank"] == 1), logical(1)))
    gate(blanks == 0, "no blank: every BF, error, median, limit and MCSE finite in every run", sprintf("%d runs with a blank", blanks))
    record("ordinary", "decision", c(tailRuleShareH1 = tail95, aboveFivePercent = tail95 > 0.05))
    values("ordinary")
  }

  # ------------------------------------------------------------------------------------------------------------- sbc
  if ("sbc" %in% parts) {
    cat("sbc: simulation-based calibration of delta\n")
    R <- reps(1000L)
    L <- 99L
    settings <- expand.grid(mn = c("10,10", "5,30", "30,30"), ties = c(FALSE, TRUE), r = c(0.707, 1), stringsAsFactors = FALSE)
    jobs <- expand.grid(rep = seq_len(R), setting = seq_len(nrow(settings)))
    cuts <- stats::qnorm(c(0.2, 0.4, 0.6, 0.8))
    # Stopping rule (decision "Validation gates (2026-12-03)", Q4): a fit runs until the smallest quantile ESS over the
    # indicators of the 19 quantiles 0.05, 0.10, ..., 0.95 of delta (posterior::ess_quantile, after Talts et al. 2018,
    # section 5.1) reaches L, with the samples per chain doubled up to 64 times 250; a fit still below L at the cap is
    # thinned and ranked as it is. The first run of this part used the bulk ESS (cache tag "sbc"); the tag "sbcq" keeps
    # the two apart. The data and the first fit of each replication are the same under both rules (same seed).
    qProbs <- seq(0.05, 0.95, by = 0.05)
    out <- cached("sbcq", nrow(jobs), function(i) {
      st <- settings[jobs$setting[i], ]
      mn <- as.integer(strsplit(st$mn, ",")[[1]])
      set.seed(2026122000 + 10000 * jobs$setting[i] + jobs$rep[i])
      redraws <- -1L
      repeat {
        redraws <- redraws + 1L
        delta <- stats::rcauchy(1, 0, st$r)
        zc <- stats::rnorm(mn[1], delta / 2); zn <- stats::rnorm(mn[2], -delta / 2)
        if (st$ties) { zc <- findInterval(zc, cuts); zn <- findInterval(zn, cuts) }
        if (is.null(module$.rocBayesProblem(zc, zn))) break
      }
      perChain <- 250L
      repeat {
        model <- module$.rocBayesSampler(zc, zn, st$r, perChain)
        dm <- module$.rocBayesDrawsMatrix(model$delta, model$chain)
        ess <- suppressWarnings(min(posterior::ess_quantile(dm, qProbs)))
        if ((!is.na(ess) && ess >= L) || perChain >= 250L * 64L) break
        perChain <- perChain * 2L
      }
      S <- length(model$delta)
      thin <- model$delta[floor(seq_len(L) * S / L)]
      c(rank = sum(thin < delta), delta = delta, perChain = perChain, ess = ess, essBulk = module$.rocBayesEssBulk(dm), redraws = redraws,
        separated = module$.rocBayesSeparation(zc, zn) != "none")
    }, chunk = 50L)
    ranks <- do.call(rbind, out)
    # The ECDF test of Saeilynoja, Buerkner and Vehtari (2022): the ranks 0 to L, with the count of ranks <= j for j = 0 to
    # L - 1 against Binomial(R, (j + 1) / (L + 1)); the statistic is the smallest two-sided pointwise tail probability over j,
    # and its null distribution is simulated from discrete uniform ranks, which gives the simultaneous band and a p-value.
    ecdfGamma <- function(rk, nR) {
      cnt <- vapply(0:(L - 1), function(j) sum(rk <= j), numeric(1))
      p <- (1:L) / (L + 1)
      min(2 * pmin(stats::pbinom(cnt, nR, p), 1 - stats::pbinom(cnt - 1, nR, p)))
    }
    set.seed(2026122099)
    nullCache <- list()
    for (s in seq_len(nrow(settings))) {
      rows <- which(jobs$setting == s)
      rk <- ranks[rows, "rank"]
      nR <- length(rk)
      key <- as.character(nR)
      if (is.null(nullCache[[key]])) nullCache[[key]] <- vapply(1:20000, function(b) ecdfGamma(sample.int(L + 1, nR, TRUE) - 1L, nR), numeric(1))
      g <- ecdfGamma(rk, nR)
      pEcdf <- mean(nullCache[[key]] <= g)
      bins <- tabulate(rk %/% 10 + 1, 10)
      pChi <- stats::chisq.test(bins)$p.value
      st <- settings[s, ]
      lab <- sprintf("(m, n) = (%s), %s, r = %g", st$mn, if (st$ties) "5 categories" else "continuous", st$r)
      record("sbc", sprintf("m%s.%s.r%g", sub(",", "n", st$mn), if (st$ties) "ties" else "cont", st$r),
             c(chisqP = pChi, ecdfP = pEcdf, gamma = g, setNames(bins, paste0("bin", 1:10)), extended = mean(ranks[rows, "perChain"] > 250),
               redraws = sum(ranks[rows, "redraws"]), separated = mean(ranks[rows, "separated"]), medianEss = stats::median(ranks[rows, "ess"])))
      gate(pChi > 0.001, sprintf("SBC %s: chi-square on 10 bins", lab), sprintf("p = %s; bins %s", fmt(pChi), paste(bins, collapse = " ")))
      gate(pEcdf > 0.001, sprintf("SBC %s: ECDF test (Saeilynoja et al. 2022)", lab), sprintf("p = %s", fmt(pEcdf)))
      cat(sprintf("    %d fits extended (ESS of delta below %d at 250 per chain), %d redraws (constant marker), %.1f%% separated\n",
                  sum(ranks[rows, "perChain"] > 250), L, sum(ranks[rows, "redraws"]), 100 * mean(ranks[rows, "separated"])))
    }
    # The replications with perfectly separated data, and the others, pooled over the settings (selecting on the data
    # keeps the ranks uniform). Under the bulk-ESS rule the separated ones showed a U shape. Gated like each setting
    # (decision of 2026-12-03, after Talts et al. 2018, section 5.1: a U shape under separation that persists
    # with the quantile-ESS rule is a failure).
    nullPooled <- list()
    for (sub in c("separated", "notSeparated")) {
      sel <- if (sub == "separated") ranks[, "separated"] == 1 else ranks[, "separated"] == 0
      rk <- ranks[sel, "rank"]; nR <- length(rk)
      bins <- tabulate(rk %/% 10 + 1, 10)
      pChi <- stats::chisq.test(bins)$p.value
      nullPooled[[sub]] <- vapply(1:20000, function(b) ecdfGamma(sample.int(L + 1, nR, TRUE) - 1L, nR), numeric(1))
      pEcdf <- mean(nullPooled[[sub]] <= ecdfGamma(rk, nR))
      ends <- (bins[1] + bins[10]) / 2 / mean(bins[2:9])
      capped <- sum(sel & ranks[, "perChain"] >= 250L * 64L & ranks[, "ess"] < L)
      record("sbc", paste0("pooled.", sub), c(n = nR, chisqP = pChi, ecdfP = pEcdf, endsOverMiddle = ends, capped = capped,
                                             setNames(bins, paste0("bin", 1:10))))
      cat(sprintf("  %s, pooled: n %d, ends / middle %.2f; %d fits at the cap below %d\n", sub, nR, ends, capped, L))
      lab <- if (sub == "separated") "perfectly separated replications, pooled" else "other replications, pooled"
      gate(pChi > 0.001, sprintf("SBC %s: chi-square on 10 bins", lab), sprintf("p = %s; bins %s", fmt(pChi), paste(bins, collapse = " ")))
      gate(pEcdf > 0.001, sprintf("SBC %s: ECDF test (Saeilynoja et al. 2022)", lab), sprintf("p = %s", fmt(pEcdf)))
      if (sub == "separated") {
        # The decision of 2026-12-03 made this row a known failure (the U shape of the separated ranks persisted after
        # the rerun with the minimum-quantile-ESS rule), to be cleared only by a sampler change followed by a new SBC run
        # that shows no U. Decision S1 (2026-12-04) is that change: the interweaving move runs exactly under perfect
        # separation, so these replications now run with it, and the rerun of the separated replications
        # (bayes-separated-tail.R, row sbc, the same settings, seeds, data and stopping rule) showed no U. The row is
        # now gated like the others (the chi-square and ECDF gates above). The binomial test of the extreme ranks
        # (0 or L) and the end-to-middle ratio are printed as information only.
        nExt <- sum(rk %in% c(0, L))
        pExt <- stats::binom.test(nExt, nR, 2 / (L + 1), alternative = "greater")$p.value
        record("sbc", "pooled.separated.extremes", c(observed = nExt, expected = nR * 2 / (L + 1), p = pExt))
        cat(sprintf("  information: separated, pooled: ranks 0 or %d %d against %.1f expected (one-sided binomial p = %s), ends / middle %.2f\n",
                    L, nExt, nR * 2 / (L + 1), fmt(pExt), ends))
      }
    }
    utils::write.csv(cbind(settings[jobs$setting, ], ranks), file.path(outDir, "sbc-ranks.csv"), row.names = FALSE)
    values("sbc")
  }

  # -------------------------------------------------------------------------------------------------------- coverage
  if ("coverage" %in% parts) {
    cat("coverage: the model's AUC interval, settings (a) to (c)\n")
    sizes <- list(c(1, 20), c(5, 5), c(10, 10), c(10, 40), c(30, 30), c(100, 100), c(300, 300))
    settings <- rbind(
      expand.grid(kind = "a", A = c(0.5, 0.6, 0.75, 0.9, 0.97), size = seq_along(sizes), stringsAsFactors = FALSE),
      expand.grid(kind = "b", A = c(0.5, 0.75, 0.9), size = seq_along(sizes), stringsAsFactors = FALSE),
      expand.grid(kind = "c", A = c(0.5, 0.6, 0.75, 0.9, 0.97), size = seq_along(sizes), stringsAsFactors = FALSE))
    # Replications: the spec's 2,000 per setting (1,000 for m, n >= 100), or fewer with P2_COVER_REPS, for example
    # "a:1000:500,b:500:250,c:500:250" (setting kind, then the count for the small and for the large class sizes). The
    # fits are cached per setting in chunks of 25 replications with seeds per (setting, replication), so a smaller run is
    # a prefix of a larger one and can be extended.
    coverReps <- list(a = c(2000L, 1000L), b = c(2000L, 1000L), c = c(2000L, 1000L))
    for (item in strsplit(env("P2_COVER_REPS", ""), ",")[[1]]) {
      v <- strsplit(item, ":")[[1]]
      coverReps[[v[1]]] <- as.integer(v[2:3])
    }
    settings$reps <- vapply(seq_len(nrow(settings)), function(s)
      reps(coverReps[[settings$kind[s]]][if (min(sizes[[settings$size[s]]]) >= 100) 2L else 1L]), integer(1))
    chunkSize <- 25L
    chunkJobs <- do.call(rbind, lapply(seq_len(nrow(settings)), function(s) {
      starts <- seq(1L, settings$reps[s], by = chunkSize)
      data.frame(setting = s, chunk = seq_along(starts), from = starts, to = pmin(settings$reps[s], starts + chunkSize - 1L))
    }))
    jobs <- do.call(rbind, lapply(seq_len(nrow(settings)), function(s) data.frame(setting = s, rep = seq_len(settings$reps[s]))))
    alphas <- c(0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975)
    cuts <- stats::qnorm(c(0.2, 0.4, 0.6, 0.8))
    # The data set of (setting, replication), from its own seed; the fit and the DeLong baseline both use it.
    dataOf <- function(setting, rep) {
      st <- settings[setting, ]
      mn <- sizes[[st$size]]
      set.seed(2026122100 + 10000 * setting + rep)
      redraws <- -1L
      repeat {
        redraws <- redraws + 1L
        if (st$kind == "b") {
          mu <- sqrt(5) * stats::qnorm(st$A); cases <- stats::rnorm(mn[1], mu, 2)
        } else {
          mu <- sqrt(2) * stats::qnorm(st$A); cases <- stats::rnorm(mn[1], mu, 1)
        }
        controls <- stats::rnorm(mn[2])
        if (st$kind == "c") { cases <- findInterval(cases, cuts); controls <- findInterval(controls, cuts) }
        if (is.null(module$.rocBayesProblem(cases, controls))) break
      }
      list(cases = cases, controls = controls, redraws = redraws)
    }
    fitOne <- function(setting, rep) {
      x <- dataOf(setting, rep)
      cases <- x$cases; controls <- x$controls; redraws <- x$redraws
      model <- module$.rocBayesFitModel(cases, controls, "higher", r0, 500L)
      q <- module$.rocBayesQuantile(alphas, model$M, model$V, "twoSided")
      sigmaD <- sqrt(1 / model$m + 1 / model$n)
      logT0 <- -log(pi * r0) + stats::dnorm(model$d, 0, sigmaD, log = TRUE) - module$.rocBayesLogVoigt(model$d, r0, sigmaD)
      c(q, logBF10 = -log(pi * r0) - (module$.rocBayesLogSumExp(logT0) - log(length(logT0))), redraws = redraws)
    }
    chunkFile <- function(k) file.path(outDir, sprintf("coverage-s%03d-c%03d.rds", chunkJobs$setting[k], chunkJobs$chunk[k]))
    todo <- which(!file.exists(vapply(seq_len(nrow(chunkJobs)), chunkFile, character(1))))
    cat(sprintf("  %d settings, %d fits, %d chunks to run\n", nrow(settings), nrow(jobs), length(todo)))
    if (length(todo)) {
      res <- parallel::mclapply(todo, function(k) {
        v <- do.call(rbind, lapply(chunkJobs$from[k]:chunkJobs$to[k], function(rep) fitOne(chunkJobs$setting[k], rep)))
        saveRDS(v, paste0(chunkFile(k), ".tmp"))
        file.rename(paste0(chunkFile(k), ".tmp"), chunkFile(k))
        NULL
      }, mc.cores = cores, mc.preschedule = FALSE)
      for (r in res) if (inherits(r, "try-error")) cat("  chunk error:", r, "\n")
    }
    res <- do.call(rbind, lapply(seq_len(nrow(chunkJobs)), function(k) readRDS(chunkFile(k))))
    # Baseline: the DeLong interval (AUC +- z SE, cut to [0, 1], as pROC's ci.auc with method "delong") on the same data
    # sets, against the half-count AUC: A in (a) and (b); in (c) P(case > control) + P(tie) / 2 from the category
    # probabilities. With one case the DeLong variance does not exist (NA, counted as not covering).
    zq <- stats::qnorm(c(0.75, 0.95, 0.975))
    delongFile <- file.path(outDir, sprintf("coverage-delong-%d.rds", nrow(jobs)))
    delong <- if (file.exists(delongFile)) readRDS(delongFile) else {
      d <- parallel::mclapply(seq_len(nrow(settings)), function(s) {
        t(vapply(seq_len(settings$reps[s]), function(rep) {
          x <- dataOf(s, rep)
          P <- outer(x$controls, x$cases, function(a, b) (b > a) + 0.5 * (b == a))
          v10 <- colMeans(P); v01 <- rowMeans(P)
          auc <- mean(v10)
          se <- if (length(v10) > 1 && length(v01) > 1) sqrt(stats::var(v10) / length(v10) + stats::var(v01) / length(v01)) else NA_real_
          c(auc, pmax(0, auc - zq * se), pmin(1, auc + zq * se))
        }, numeric(7)))
      }, mc.cores = cores)
      saveRDS(d, delongFile)
      d
    }
    halfCount <- function(st) {
      if (st$kind != "c") return(st$A)
      mu <- sqrt(2) * stats::qnorm(st$A)
      p1 <- diff(c(0, stats::pnorm(cuts - mu), 1)); p0 <- rep(0.2, 5)
      sum(p1 * (cumsum(p0) - p0 / 2))
    }
    tab <- NULL
    for (s in seq_len(nrow(settings))) {
      st <- settings[s, ]
      rows <- which(jobs$setting == s)
      auc <- stats::pnorm(res[rows, 1:7, drop = FALSE] / sqrt(2))
      truth <- st$A
      lev <- list(`0.5` = c(3, 5), `0.9` = c(2, 6), `0.95` = c(1, 7))
      row <- data.frame(kind = st$kind, A = st$A, m = sizes[[st$size]][1], n = sizes[[st$size]][2], reps = length(rows),
                        redraws = sum(res[rows, "redraws"]), stringsAsFactors = FALSE)
      for (nm in names(lev)) {
        lo <- auc[, lev[[nm]][1]]; hi <- auc[, lev[[nm]][2]]
        row[[paste0("cover", nm)]] <- mean(lo <= truth & truth <= hi)
        row[[paste0("missLow", nm)]] <- mean(truth < lo)
        row[[paste0("missHigh", nm)]] <- mean(truth > hi)
        row[[paste0("width", nm)]] <- mean(hi - lo)
      }
      dl <- delong[[s]]
      hc <- halfCount(st)
      row$halfCountAuc <- hc
      for (k in 1:3) {
        nm <- c("0.5", "0.9", "0.95")[k]
        lo <- dl[, 1 + k]; hi <- dl[, 4 + k]
        row[[paste0("delongCover", nm)]] <- mean(!is.na(lo) & lo <= hc & hc <= hi)
        row[[paste0("delongWidth", nm)]] <- if (all(is.na(lo))) NA else mean(hi - lo, na.rm = TRUE)
      }
      row$delongMissLow0.95 <- mean(!is.na(dl[, 4]) & hc < dl[, 4])
      row$delongMissHigh0.95 <- mean(!is.na(dl[, 7]) & hc > dl[, 7])
      row$delongUndefined <- mean(is.na(dl[, 4]))
      row$medianAucBias <- stats::median(auc[, 4]) - truth
      lb <- res[rows, "logBF10"]
      row$medianLogBF10 <- stats::median(lb)
      row$shareBF10above3 <- mean(lb > log(3))
      row$shareBF10below1over3 <- mean(lb < -log(3))
      tab <- rbind(tab, row)
    }
    utils::write.csv(tab, file.path(outDir, "coverage-model.csv"), row.names = FALSE)
    print(tab[, c("kind", "A", "m", "n", "reps", "cover0.95", "missLow0.95", "missHigh0.95", "width0.95", "cover0.9", "cover0.5", "delongCover0.95", "delongWidth0.95", "shareBF10above3", "shareBF10below1over3")], digits = 3)
    for (k in seq_len(nrow(tab))) record("coverage", sprintf("%s.A%g.m%dn%d", tab$kind[k], tab$A[k], tab$m[k], tab$n[k]), unlist(tab[k, -1]))
    values("coverage")
  }

  # ------------------------------------------------------------------------------------------------------------ time
  if ("time" %in% parts) {
    cat(sprintf("time: run time at the default samples, run alone (MemAvailable %.1f GB)\n", freeGb()))
    for (N in c(100L, 1000L, 10000L, 100000L)) {
      nRep <- if (N <= 1000L) 3L else 1L
      tt <- matrix(NA_real_, nRep, 8, dimnames = list(NULL, c("fit", "table", "plotTwoSided", "plotOneSided", "tailNote", "anyNote", "essD", "essDelta")))
      for (k in seq_len(nRep)) {
        set.seed(2026122200 + N + k)
        x <- list(cases = stats::rnorm(N / 2, sqrt(2) * stats::qnorm(0.75)), controls = stats::rnorm(N / 2))
        tt[k, "fit"] <- system.time(model <- module$.rocBayesFitModel(x$cases, x$controls, "higher", r0, samples))[["elapsed"]]
        tt[k, "table"] <- system.time(row <- module$.rocBayesMarkerRow(model, "twoSided", 0.95, "BF10"))[["elapsed"]]
        tt[k, "tailNote"] <- row$lowerFew || row$upperFew
        tt[k, "anyNote"] <- row$lowerFew || row$upperFew || row$imprecise || row$veryLarge != "none" || row$rhatHigh
        tt[k, "essD"] <- essOf(model$d, model$chain)
        tt[k, "essDelta"] <- essOf(model$delta, model$chain)
        tt[k, "plotTwoSided"] <- system.time(module$.rocBayesRobustness(model, oneSided = character(0)))[["elapsed"]]
        tt[k, "plotOneSided"] <- system.time(module$.rocBayesRobustness(model, oneSided = "greater"))[["elapsed"]]
      }
      med <- apply(tt, 2, stats::median)
      record("time", sprintf("N%d", N), med)
      cat(sprintf("  N = %d: fit %.1f s, table %.2f s, robustness plot %.1f s (H1) / %.1f s (H+); total without the plot %.1f s, with %.1f s; tail-rule note in %d of %d runs, ESS of d_s %.0f, of delta_s %.0f\n",
                  N, med[["fit"]], med[["table"]], med[["plotTwoSided"]], med[["plotOneSided"]], med[["fit"]] + med[["table"]],
                  med[["fit"]] + med[["table"]] + med[["plotTwoSided"]], sum(tt[, "tailNote"]), nRep, med[["essD"]], med[["essDelta"]]))
    }
    values("time")
  }

  cat(sprintf("bayes-phase2.R: %d values, %.0f s in all\n", if (is.null(results)) 0L else nrow(results), proc.time()[["elapsed"]] - t0All))
  if (length(knownPassed)) cat("Known failure(s) that now pass:\n", paste(knownPassed, collapse = "\n"), "\n")
  knownLine <- if (length(knownFailures)) sprintf("; %d known failure%s (SBC under separation)", length(knownFailures), if (length(knownFailures) > 1) "s" else "") else ""
  if (length(failures)) stop(length(failures), " gate(s) failed", knownLine, ":\n", paste(failures, collapse = "\n"))
  cat(if (length(knownFailures)) sprintf("All other gates passed%s.\n", knownLine) else "All gates passed.\n")
})
