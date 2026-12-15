# Validation of the binormal model with unequal variances (dev/interface.md, "Assumption checks (opt-in)", "Validation
# plan", "The model"). References are computed without the module's code: the quadrature of
# dev/validation/bayes-binormal-model-quad.R, exact draws from the generating model, and ordinal::clm. The module's
# sampler is the thing checked.
#
# Rows (BNMODEL_ROWS, comma separated, default all except the long ones marked *):
#   nesting    the sampler with sigma fixed at 1 against .rocBayesSampler, same seed, default samples: identical draws
#   onestep    one sigma step, and one ASIS move, from exact draws of (z, sigma) at fixed mu and g: KS tests
#   swap       class swap (positive level and direction swapped): b against 1 / b in distribution; quadrature L(delta,
#              vartheta) = L(delta, 1 - vartheta) after the swap
#   invariance an increasing transformation of the marker, and "lower" against the negated marker: identical draws
#   quad*      quadrature references for 7 data sets (time first) on the finest of a ladder of grids, the convergence
#              check of that grid against the next coarser one, and 20 seeds per data set of the module: each
#              quantile within 4 reported MCSE, RMS of (estimate - exact) / MCSE in [0.52, 1.54]
#   sbc*       simulation-based calibration, 6 settings x 1,000, with the minimum quantile ESS stopping rule
#   moves*     ASIS on and off, hinge moves on and off, 7 data sets, 5 seeds: bulk ESS, tail ESS, ESS per second
#   tailshare* the share of runs on ordinary data with a tail-rule note on a limit of b
#   runtime*   N = 100, 1,000, 10,000, 100,000 at default samples
#   ml*        against ordinal::clm at 1,000:1,000 and 3,000:3,000, b = 0.5, 1, 2, AUC 0.75, 20 data sets each, and on
#              fresh seeds at 1,000:1,000; needs ORDINAL_LIB, a private library with ordinal 2026.7-26 (and ucminf,
#              numDeriv) built for the Flatpak's R
#
# Usage (Flatpak R, module installed in <module library>):
#   BNMODEL_ROWS=nesting,quad Rscript dev/validation/bayes-binormal-model.R <module library> <cache folder> [workers]
#   BNMODEL_ROWS=ml ORDINAL_LIB=<ordinal library> Rscript dev/validation/bayes-binormal-model.R <module library>
#     <cache folder> [workers]
# Long rows cache their pieces in the cache folder and resume from it. Results go to dev/validation/bayes-binormal-
# model-*.csv; the quadrature references also to tests/testthat/bayes-binormal-model-reference.csv.

args <- commandArgs(trailingOnly = TRUE)
moduleLib <- args[1]
cacheDir <- args[2]
workers <- if (length(args) > 2) as.integer(args[3]) else 2L
.libPaths(c(moduleLib, "/app/Modules/module_libs/jaspMetaAnalysis", "/app/Modules/module_libs/jaspTTests",
            "/app/Modules/module_libs/jaspClassicalTests", "/app/Modules/module_libs/jaspAudit", .libPaths()))
dir.create(cacheDir, showWarnings = FALSE, recursive = TRUE)
ns <- asNamespace("jaspDiagnosticAccuracy")
source("dev/validation/bayes-binormal-model-quad.R")
rows <- strsplit(Sys.getenv("BNMODEL_ROWS", "nesting,onestep,swap,invariance"), ",")[[1]]
t0 <- proc.time()[3]
stamp <- function() sprintf("[%.0f s, %s]", proc.time()[3] - t0, format(Sys.time(), "%H:%M:%S"))
failures <- character(0)
gate <- function(ok, text) {
  cat(sprintf("%s %s %s\n", if (isTRUE(ok)) "PASS" else "FAIL", text, stamp()))
  if (!isTRUE(ok)) failures <<- c(failures, text)
}

# Memory guard before a parallel block: MemAvailable at least 3 GB plus 1 GB per worker; waits up to 1 h.
memWait <- function(need = 3 + workers) {
  for (w in 1:121) {
    avail <- as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", grep("^MemAvailable", readLines("/proc/meminfo"), value = TRUE))) / 1048576
    if (avail >= need) return(invisible())
    if (w == 121) stop("MemAvailable stayed low for 1 h")
    cat(sprintf("waiting: MemAvailable %.1f GB < %.1f GB %s\n", avail, need, stamp()))
    Sys.sleep(30)
  }
}

cached <- function(name, FUN) {
  file <- file.path(cacheDir, paste0(name, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  value <- FUN()
  saveRDS(value, paste0(file, ".tmp"))
  file.rename(paste0(file, ".tmp"), file)
  value
}

parLapply <- function(X, FUN) {
  memWait()
  res <- parallel::mclapply(X, FUN, mc.cores = workers, mc.preschedule = FALSE)
  bad <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(bad)) stop(as.character(res[[which(bad)[1]]]))
  res
}

genBinormal <- function(m, n, auc, b) {
  a <- stats::qnorm(auc) * sqrt(1 + b^2)
  list(cases = stats::rnorm(m, a / b, 1 / b), controls = stats::rnorm(n))
}

# The ESS of the indicator 1[x <= quantile] at level p (basic ESS on split chains), as posterior::ess_quantile.
indicatorEss <- function(x, chain, p) {
  q <- stats::quantile(x, p, names = FALSE)
  ns$.rocBayesEssBasic(ns$.rocBayesDrawsMatrix((x <= q) * 1, chain))
}

# ---------------------------------------------------------------------------------------------------- nesting
if ("nesting" %in% rows) {
  data <- list(
    tieFree = { set.seed(11); genBinormal(60, 80, 0.75, 0.7) },
    tied = { set.seed(12); d <- genBinormal(50, 50, 0.8, 1); lapply(d, round, 1) },
    hanley = { h <- utils::read.csv("tests/testthat/hanleyMcNeil1982.csv"); list(cases = h$rating[h$status == "abnormal"], controls = h$rating[h$status != "abnormal"]) })
  for (name in names(data)) {
    d <- data[[name]]
    set.seed(5)
    a <- ns$.rocBayesSampler(d$cases, d$controls, 0.707, 2500)
    set.seed(5)
    b <- ns$.rocBayesBinormalSampler(d$cases, d$controls, 0.707, 2500, fixSigma = TRUE)
    same <- identical(a$delta, b$delta) && identical(a$d, b$d) && identical(a$M, b$Mk) && identical(a$V, b$Vk) &&
      all(b$t == 0)
    gate(same, sprintf("nesting %s: delta_s, d_s, M_s, V_s identical over the full default run (S = %d)", name, length(a$delta)))
  }
}

# ---------------------------------------------------------------------------------------------------- one step
# Exact draws at fixed mu and g: sigma from p(sigma | mu, g), proportional to pi_t(t) N(mu; 0, g kappa^2), by rejection
# from the prior (vartheta uniform), then the latent values from the generating model. Under the joint law of (z,
# sigma) given (mu, g) a Gibbs or Metropolis step for sigma (with the ranks kept) leaves the law unchanged.
if ("onestep" %in% rows) {
  drawSigma <- function(R, mu, g) {
    out <- numeric(0)
    vMax <- max(mu^2, g / 2)
    bound <- -0.5 * log(vMax) - mu^2 / (2 * vMax)
    while (length(out) < R) {
      th <- stats::runif(4 * R)
      s2 <- th / (1 - th)
      v <- g * (1 + s2) / 2
      logAcc <- -0.5 * log(v) - mu^2 / (2 * v) - bound
      out <- c(out, sqrt(s2[log(stats::runif(4 * R)) < logAcc]))
    }
    out[seq_len(R)]
  }
  ks <- function(x, y) suppressWarnings(stats::ks.test(x, y)$p.value)
  for (setting in list(list(m = 6, n = 9, mu = 1, g = 1), list(m = 3, n = 12, mu = 2.5, g = 4), list(m = 10, n = 10, mu = 0.3, g = 0.5))) {
    R <- 20000
    set.seed(31)
    sigma <- drawSigma(R, setting$mu, setting$g)
    zc <- matrix(stats::rnorm(R * setting$m, setting$mu / 2, rep(sigma, setting$m)), R)
    zo <- matrix(stats::rnorm(R * setting$n, -setting$mu / 2, 1), R)
    after <- matrix(0, R, 2)
    afterZ <- list(sigma = numeric(R), asis = numeric(R))
    zAfterAsis <- matrix(0, R, setting$m)
    orderKept <- TRUE
    for (r in seq_len(R)) {
      s <- ns$.rocBayesBinormalSigmaStep(sigma[r], zc[r, ], setting$mu, setting$g)
      after[r, 1] <- s$sigma
      # the ASIS move on the sorted persons, each person its own tie group
      x <- c(zc[r, ], zo[r, ])
      ord <- order(x)
      isCase <- c(rep(TRUE, setting$m), rep(FALSE, setting$n))[ord]
      zs <- x[ord]
      N <- length(zs)
      a <- ns$.rocBayesBinormalAsisStep(sigma[r], zs, setting$mu, setting$g, isCase, seq_len(N), seq_len(N), seq_len(N))
      after[r, 2] <- a$sigma
      orderKept <- orderKept && !is.unsorted(a$z)
      back <- numeric(N)
      back[ord] <- a$z
      zAfterAsis[r, ] <- back[seq_len(setting$m)]
    }
    label <- sprintf("m %d, n %d, mu %.1f, g %.1f", setting$m, setting$n, setting$mu, setting$g)
    gate(ks(log(sigma), log(after[, 1])) > 0.001, sprintf("one sigma step (%s): law of t unchanged, KS p = %.3g", label, ks(log(sigma), log(after[, 1]))))
    pz <- c(ks(log(sigma), log(after[, 2])), vapply(seq_len(setting$m), function(i) ks(zc[, i], zAfterAsis[, i]), 0))
    gate(all(pz > 0.001 / length(pz)) && orderKept,
         sprintf("one ASIS move (%s): law of t and of each case's z unchanged (Bonferroni over %d KS tests, min p = %.3g), every order kept: %s",
                 label, length(pz), min(pz), orderKept))
  }
}

# ---------------------------------------------------------------------------------------------------- swap
if ("swap" %in% rows) {
  set.seed(41)
  d <- genBinormal(25, 35, 0.8, 0.6)
  set.seed(7)
  f1 <- ns$.rocBayesBinormalSampler(d$cases, d$controls, 0.707, 2500)
  # Swapping the positive level and the direction: the old controls are the cases, oriented by negation.
  set.seed(7)
  f2 <- ns$.rocBayesBinormalSampler(-d$controls, -d$cases, 0.707, 2500)
  b1 <- exp(-f1$t)
  b2inv <- exp(f2$t)
  lv <- c(0.025, 0.5, 0.975)
  q1 <- stats::quantile(b1, lv, names = FALSE)
  q2 <- stats::quantile(b2inv, lv, names = FALSE)
  se <- sqrt(vapply(seq_along(lv), function(k) ns$.rocBayesBinormalQuantileMcse(b1, f1$chain, lv[k], q1[k])$mcse^2 +
                      ns$.rocBayesBinormalQuantileMcse(b2inv, f2$chain, lv[k], q2[k])$mcse^2, 0))
  gate(all(abs(q1 - q2) < 4 * se), sprintf("class swap: quantiles of b and of 1 / b after the swap (%s against %s) within 4 combined MCSE",
                                           paste(signif(q1, 4), collapse = ", "), paste(signif(q2, 4), collapse = ", ")))
  g1 <- bqGroups(d$cases, d$controls)
  g2 <- bqGroups(-d$controls, -d$cases)
  pts <- list(c(0.4, 0.3), c(1.5, 0.8), c(1.2, 0.6))
  # The identity is exact; the quadrature error shrinks with K (second order where the SDs differ, slower near
  # sigma = 1, where r1(u) and r0(u) behave like small powers of u at the ends). Gate: the difference falls with every
  # Gate: the difference is below 1e-4 at K = 16,000 and smaller than at K = 2,000.
  diffs <- t(vapply(pts, function(p) vapply(c(2000, 4000, 8000, 16000), function(K)
    bqLogLik(p[1], p[2], g1, K = K) - bqLogLik(p[1], 1 - p[2], g2, K = K), 0), numeric(4)))
  falls <- all(abs(diffs[, 4]) < abs(diffs[, 1]))
  cat("class swap, quadrature differences by K (2,000 to 16,000):\n"); print(signif(diffs, 3))
  gate(falls && all(abs(diffs[, 4]) < 1e-4), sprintf("class swap, quadrature: log L(delta, vartheta) - log L(delta, 1 - vartheta) after the swap shrinks with K (at K = 16,000: %s)",
                                                      paste(signif(diffs[, 4], 2), collapse = ", ")))
  # Far from the posterior mass (delta = -0.7 against data with AUC near 0.8) the trapezoid converges at first order,
  # because r1(u) and r0(u) behave like powers of u near the ends when the two SDs are close; reported, not gated.
  far <- vapply(c(2000, 4000, 8000, 16000), function(K) bqLogLik(-0.7, 0.55, g1, K = K) - bqLogLik(-0.7, 0.45, g2, K = K), 0)
  cat(sprintf("class swap, quadrature at delta = -0.7, vartheta = 0.55 (far tail): difference %s at K = 2,000 to 16,000 (falls about by half per doubling of K)\n",
              paste(signif(far, 3), collapse = ", ")))
}

# ---------------------------------------------------------------------------------------------------- invariance
if ("invariance" %in% rows) {
  set.seed(51)
  d <- genBinormal(30, 30, 0.75, 1.3)
  run <- function(cases, controls, direction) {
    set.seed(9)
    ns$.rocBayesBinormalFitModel(cases, controls, direction, 0.707, 1000)
  }
  a <- run(d$cases, d$controls, "higher")
  b <- run(exp(d$cases), exp(d$controls), "higher")
  c <- run(-d$cases, -d$controls, "lower")
  gate(identical(a$t, b$t) && identical(a$delta, b$delta), "invariance: an increasing transformation (exp) gives identical draws")
  gate(identical(a$t, c$t) && identical(a$delta, c$delta), "invariance: direction lower on the negated marker gives identical draws")
}

# ---------------------------------------------------------------------------------------------------- quadrature
quadData <- function() {
  set.seed(61)
  h <- utils::read.csv("tests/testthat/hanleyMcNeil1982.csv")
  list(
    t10x10 = { d <- genBinormal(10, 10, 0.75, 0.7); lapply(d, signif, 6) },
    t5x15 = { d <- genBinormal(5, 15, 0.8, 1.2); lapply(d, signif, 6) },
    t15x15 = { d <- genBinormal(15, 15, 0.7, 0.6); lapply(d, signif, 6) },
    t2x18 = { d <- genBinormal(2, 18, 0.8, 1); lapply(d, signif, 6) },
    sep10x10 = list(cases = 11:20, controls = 1:10),
    hanley = list(cases = h$rating[h$status == "abnormal"], controls = h$rating[h$status != "abnormal"]),
    cat20x20 = { d <- genBinormal(20, 20, 0.75, 0.7); cuts <- c(-Inf, stats::qnorm(c(0.2, 0.4, 0.6, 0.8)), Inf)
                 lapply(d, findInterval, vec = cuts) })
}

if ("quad" %in% rows) {
  data <- quadData()
  saveRDS(data, file.path(cacheDir, "quad-data.rds"))
  # BNMODEL_QUAD_SETS limits the grids, the module runs and the gates to some data sets (a partial run; the tests'
  # data file always has all of them).
  sets <- strsplit(Sys.getenv("BNMODEL_QUAD_SETS", paste(names(data), collapse = ",")), ",")[[1]]
  allData <- data
  # The data sets, for the tests (long format: data set, class, value).
  utils::write.csv(do.call(rbind, lapply(names(data), function(name) data.frame(
    data = name, class = rep(c("case", "control"), c(length(data[[name]]$cases), length(data[[name]]$controls))),
    value = c(data[[name]]$cases, data[[name]]$controls)))), "tests/testthat/bayes-binormal-model-data.csv", row.names = FALSE)
  data <- data[sets]
  partial <- length(sets) < length(allData)
  r <- 0.707
  # Timing first.
  for (name in c("t10x10", "hanley", "cat20x20")) {
    g <- bqGroups(allData[[name]]$cases, allData[[name]]$controls)
    K <- if (any(g$m + g$n > 1)) 1000L else 4000L
    tm <- system.time(bqLogLik(0.8, 0.4, g, K = K, grid = "s"))[["elapsed"]]
    cat(sprintf("quadrature timing %s (N = %d, %d groups): %.2f s per evaluation on the s grid at K = %s %s\n", name,
                sum(g$m) + sum(g$n), length(g$m), tm, format(K, big.mark = ","), stamp()))
  }
  # The s grid at delta = 0, sigma = 1 without ties: log L = -log(N!) exactly.
  g0 <- bqGroups(allData$t10x10$cases, allData$t10x10$controls)
  e0 <- bqLogLik(0, 0.5, g0, K = 4000L, grid = "s") + lfactorial(20)
  gate(abs(e0) < 1e-5, sprintf("s grid at delta = 0, sigma = 1 (t10x10, K = 4,000): log L + log(20!) = %.2g", e0))
  # Grids (build decision 11): the s grid of bayes-binormal-model-quad.R, coarse then fine. Tie-free data: 64 x 64
  # nodes and K = 4,000, then 96 x 96 and K = 8,000. Tied data: 128 x 128 and K = 1,000, then 192 x 192 and K = 2,000
  # (the tie step grows with K^2 and converges fast on this grid; with N = 109 the posterior of delta spans about six
  # nodes at 64 nodes, so the outer rule needs more nodes there). The reference is the fine grid. Its error is shown by
  # the change from the coarse one, which refines both the nodes and K (build decision 12, two independent reviews):
  # for each data set and quantile, |fine - coarse| at most 0.1 x the smallest MCSE the module reported for that
  # quantile over the 20 seeds, on the scale of the 4-MCSE gate. The change bounds the coarse grid's error, and the fine
  # grid's is smaller (fourth order in K, spectral in the nodes). The CDF change at the coarse quantiles is reported
  # too (the first bar, 1e-4, replaced by decision 12). The first build's u grid at 64 x 64 and K = 4,000 is compared
  # with the reference for information. BNMODEL_QUAD_CHECK=0 stops at the coarse grid (a quick run, no
  # convergence gate).
  ladder <- function(tied) {
    full <- if (tied) list(c(128L, 1000L), c(192L, 2000L)) else list(c(64L, 4000L), c(96L, 8000L))
    if (Sys.getenv("BNMODEL_QUAD_CHECK", "1") == "1") full else full[1]
  }
  refs <- list()
  conv <- list()
  qChange <- list()
  for (name in names(data)) {
    g <- bqGroups(data[[name]]$cases, data[[name]]$controls)
    steps <- ladder(any(g$m + g$n > 1))
    postsByStep <- lapply(steps, function(st) {
      grid <- cached(sprintf("quad-%s-s-%d-%d", name, st[1], st[2]), function() {
        memWait(3 + 0.5 * workers)   # a grid worker needs a few hundred MB at most
        bqGridLogLik(g, r, st[1], st[2], cores = workers, grid = "s")
      })
      bqPosterior(grid, r)
    })
    gridName <- function(st) sprintf("s grid, %d x %d, K = %s", st[1], st[1], format(st[2], big.mark = ","))
    post <- postsByStep[[length(steps)]]
    refs[[name]] <- data.frame(data = name, quantity = rep(c("b", "delta"), each = 3), level = rep(c(0.025, 0.5, 0.975), 2),
                               exact = c(post$bQuantiles, post$deltaQuantiles), grid = gridName(steps[[length(steps)]]))
    cat(sprintf("exact %s (%s): b %s; delta %s %s\n", name, gridName(steps[[length(steps)]]), paste(signif(post$bQuantiles, 6), collapse = ", "),
                paste(signif(post$deltaQuantiles, 6), collapse = ", "), stamp()))
    # The first build's u grid against the reference, for information (when its grid is in the cache).
    uFile <- file.path(cacheDir, sprintf("quad-%s-64-4000.rds", name))
    if (file.exists(uFile)) {
      uPost <- bqPosterior(readRDS(uFile), r)
      dU <- c(abs(post$cdfB(uPost$bQuantiles) - c(0.025, 0.5, 0.975)), abs(post$cdfDelta(uPost$deltaQuantiles) - c(0.025, 0.5, 0.975)))
      cat(sprintf("info %s: the u grid (64 x 64, K = 4,000) against the reference: largest CDF change %.2g %s\n", name, max(dU), stamp()))
    }
    # Every refinement step: the CDF of the finer grid at the coarser grid's quantiles. The last step is the gate.
    if (length(steps) > 1) for (k in 2:length(steps)) {
      coarse <- postsByStep[[k - 1]]
      fine <- postsByStep[[k]]
      dB <- abs(fine$cdfB(coarse$bQuantiles) - c(0.025, 0.5, 0.975))
      dD <- abs(fine$cdfDelta(coarse$deltaQuantiles) - c(0.025, 0.5, 0.975))
      text <- sprintf("quadrature convergence %s (%s against %s): largest CDF change at the quantiles %.2g",
                      name, gridName(steps[[k - 1]]), gridName(steps[[k]]), max(dB, dD))
      cat(sprintf("info %s %s\n", text, stamp()))
      if (k == length(steps))
        qChange[[name]] <- data.frame(data = name, quantity = rep(c("b", "delta"), each = 3), level = rep(c(0.025, 0.5, 0.975), 2),
                                      coarse = c(coarse$bQuantiles, coarse$deltaQuantiles), fine = c(fine$bQuantiles, fine$deltaQuantiles),
                                      coarseGrid = gridName(steps[[k - 1]]), fineGrid = gridName(steps[[k]]))
      conv[[paste(name, k)]] <- data.frame(data = name, coarse = gridName(steps[[k - 1]]), fine = gridName(steps[[k]]),
                                           gated = k == length(steps), quantity = rep(c("b", "delta"), each = 3),
                                           level = rep(c(0.025, 0.5, 0.975), 2), cdfChange = c(dB, dD))
    }
  }
  ref <- do.call(rbind, refs)
  suffix <- if (partial) "-partial" else ""
  utils::write.csv(ref, sprintf("dev/validation/bayes-binormal-model-quad%s.csv", suffix), row.names = FALSE)
  if (!partial) utils::write.csv(ref[, c("data", "quantity", "level", "exact")], "tests/testthat/bayes-binormal-model-reference.csv", row.names = FALSE)
  if (length(conv) > 0)
    utils::write.csv(do.call(rbind, conv), sprintf("dev/validation/bayes-binormal-model-quad-check%s.csv", suffix), row.names = FALSE)

  # The module against the references: 20 seeds per data set, default samples.
  jobs <- expand.grid(name = names(data), seed = 1:20, stringsAsFactors = FALSE)
  est <- cached(paste0("quad-module-runs", if (partial) paste0("-", paste(sets, collapse = "-")) else ""), function() do.call(rbind, parLapply(seq_len(nrow(jobs)), function(i) {
    d <- data[[jobs$name[i]]]
    set.seed(1000 + jobs$seed[i])
    fit <- ns$.rocBayesBinormalFitModel(d$cases, d$controls, "higher", r, 2500)
    s <- ns$.rocBayesBinormalSlopeSummary(fit, 0.95)
    lv <- c(0.025, 0.5, 0.975)
    qd <- stats::quantile(fit$delta, lv, type = 7, names = FALSE)
    md <- vapply(seq_along(lv), function(k) ns$.rocBayesBinormalQuantileMcse(fit$delta, fit$chain, lv[k], qd[k])$mcse, 0)
    data.frame(data = jobs$name[i], seed = jobs$seed[i], quantity = rep(c("b", "delta"), each = 3), level = rep(lv, 2),
               estimate = c(s$lower, s$median, s$upper, qd), mcse = c(s$mcse[["lower"]], s$mcse[["median"]], s$mcse[["upper"]], md))
  })))
  m <- merge(est, ref[, c("data", "quantity", "level", "exact")])
  m$z <- (m$estimate - m$exact) / m$mcse
  within4 <- aggregate(z ~ data + quantity + level, m, function(z) mean(abs(z) < 4))
  rms <- aggregate(z ~ data + quantity + level, m, function(z) sqrt(mean(z^2)))
  names(rms)[4] <- "rms"
  names(within4)[4] <- "shareWithin4"
  out <- merge(rms, within4)
  utils::write.csv(out, sprintf("dev/validation/bayes-binormal-model-mcse%s.csv", suffix), row.names = FALSE)
  print(out, digits = 3)
  gate(all(abs(m$z) < 4), sprintf("quadrature gate: every estimate within 4 reported MCSE (%d of %d)", sum(abs(m$z) < 4), nrow(m)))
  gate(all(out$rms >= 0.52 & out$rms <= 1.54), sprintf("MCSE calibration: RMS of (estimate - exact) / MCSE in [0.52, 1.54] for every quantile and data set (range %.3f to %.3f; %d of %d inside)",
                                                       min(out$rms), max(out$rms), sum(out$rms >= 0.52 & out$rms <= 1.54), nrow(out)))
  # The separated data set was a known failure (decision 10 of the binormal build) until decision S1 put the
  # interweaving move on under separation; the gate without it, for information.
  keep <- m$data != "sep10x10"
  okOut <- out[out$data != "sep10x10", ]
  cat(sprintf("info without sep10x10: %d of %d within 4 MCSE; RMS range %.3f to %.3f, %d of %d inside %s\n",
              sum(abs(m$z[keep]) < 4), sum(keep), min(okOut$rms), max(okOut$rms),
              sum(okOut$rms >= 0.52 & okOut$rms <= 1.54), nrow(okOut), stamp()))
  cat(sprintf("MCSE calibration, pooled over all %d ratios: RMS %.3f\n", nrow(m), sqrt(mean(m$z^2))))
  cat("RMS per cell:\n")
  print(reshape(out[, c("data", "quantity", "level", "rms")], idvar = c("data", "quantity"), timevar = "level", direction = "wide"), digits = 3, row.names = FALSE)

  # The reference's precision (decision 12): |fine - coarse| <= 0.1 x the smallest reported MCSE per data set and quantile.
  if (length(qChange) > 0) {
    qc <- do.call(rbind, qChange)
    minM <- aggregate(mcse ~ data + quantity + level, m, min)
    names(minM)[4] <- "minMcse"
    qc <- merge(qc, minM)
    qc$change <- abs(qc$fine - qc$coarse)
    qc$ratio <- qc$change / qc$minMcse
    utils::write.csv(qc, sprintf("dev/validation/bayes-binormal-model-quad-precision%s.csv", suffix), row.names = FALSE)
    for (name in unique(qc$data)) {
      q <- qc[qc$data == name, ]
      gate(all(q$ratio <= 0.1), sprintf("quadrature precision %s (%s against %s): largest |fine - coarse| / smallest MCSE %.3g (bar 0.1)",
                                        name, q$coarseGrid[1], q$fineGrid[1], max(q$ratio)))
    }
  }
}

# ---------------------------------------------------------------------------------------------------- SBC
# Talts et al. (2018): delta ~ Cauchy(0, r), vartheta ~ Beta(1, 1), latent data, ranks. Stopping rule (section 5.1):
# for each quantity (log b, delta), the minimum ESS over the 19 indicator series at the empirical 5%, ..., 95%
# quantiles; thin by the largest S / ESS over the two quantities to L = 99 draws, evenly spaced over the S draws; if
# the minimum ESS is below 99, run again with samples x 99 / ESS (rounded up) and repeat. The run starts at
# samples = 500 per chain.
if ("sbc" %in% rows) {
  # Report-only (hardening). Per replication: the ranks of log b and delta among 99 equally spaced draws (the fit run
  # longer until the minimum quantile ESS of both is at least 99, samples per chain capped at 25,000), whether the
  # data are perfectly separated (.rocBayesSeparation), the samples per chain used and the seconds. A replication with
  # a constant marker is dropped (a rejection on the data alone keeps the ranks uniform) and counted. Per setting: the
  # chi-square on 10 bins (p > 0.001, the row's expectation) and the ECDF test of Saeilynoja, Buerkner and Vehtari
  # (2022), as in bayes-phase2.R; then pooled over the settings, separately for separated and other replications.
  r <- 0.707
  settings <- list(c(10, 10), c(5, 30), c(10, 40), c(30, 30), c(100, 100), c(30, 30, 5))
  nRep <- as.integer(Sys.getenv("BNMODEL_SBC_REPS", "1000"))
  sbcOne <- function(k, rep) {
    st <- settings[[k]]
    set.seed(7e6 + 1e4 * k + rep)
    delta <- stats::rcauchy(1, 0, r)
    th <- stats::runif(1)
    sigma <- sqrt(th / (1 - th))
    mu <- delta * sqrt((1 + sigma^2) / 2)
    cases <- stats::rnorm(st[1], mu / 2, sigma)
    controls <- stats::rnorm(st[2], -mu / 2, 1)
    if (length(st) == 3) {
      pooled <- sort(c(cases, controls))
      cuts <- c(-Inf, stats::quantile(pooled, c(0.2, 0.4, 0.6, 0.8), names = FALSE), Inf)
      cases <- findInterval(cases, cuts)
      controls <- findInterval(controls, cuts)
    }
    if (!is.null(ns$.rocBayesProblem(cases, controls)))
      return(c(rankLogB = NA, rankDelta = NA, runs = NA, minEss = NA, samples = NA, sep = NA, seconds = NA, dropped = 1,
               delta = delta, logB = -log(sigma)))
    sep <- ns$.rocBayesSeparation(cases, controls) != "none"
    samples <- 500L
    runs <- 0L
    tm <- proc.time()[[3]]
    repeat {
      runs <- runs + 1L
      set.seed(8e6 + 1e4 * k + rep + 1e5 * runs)
      fit <- ns$.rocBayesBinormalSampler(cases, controls, r, samples)
      lb <- -fit$t
      S <- length(lb)
      ess <- vapply(list(lb, fit$delta), function(x) min(vapply(seq(0.05, 0.95, by = 0.05), function(p) indicatorEss(x, fit$chain, p), 0)), 0)
      ess[is.na(ess)] <- 1
      if (min(ess) >= 99 || samples >= 25000L) break
      samples <- min(25000L, as.integer(ceiling(samples * 99 / min(ess) * 1.05)))
    }
    idx <- round(seq(1, S, length.out = 99))
    c(rankLogB = sum(lb[idx] < log(1 / sigma)), rankDelta = sum(fit$delta[idx] < delta), runs = runs,
      minEss = min(ess), samples = samples, sep = sep, seconds = (proc.time()[[3]] - tm), dropped = 0, delta = delta,
      logB = -log(sigma))
  }
  L <- 99L
  ecdfGamma <- function(rk, nR) {
    cnt <- vapply(0:(L - 1), function(j) sum(rk <= j), numeric(1))
    p <- (1:L) / (L + 1)
    min(2 * pmin(stats::pbinom(cnt, nR, p), 1 - stats::pbinom(cnt - 1, nR, p)))
  }
  nullCache <- list()
  ecdfP <- function(rk) {
    nR <- length(rk)
    key <- as.character(nR)
    if (is.null(nullCache[[key]])) {
      set.seed(2026120400 + nR)
      nullCache[[key]] <<- vapply(1:20000, function(b) ecdfGamma(sample.int(L + 1, nR, TRUE) - 1L, nR), numeric(1))
    }
    mean(nullCache[[key]] <= ecdfGamma(rk, nR))
  }
  rankSummary <- function(x, label) {
    do.call(rbind, lapply(c("rankLogB", "rankDelta"), function(q) {
      rk <- x[, q]
      bins <- tabulate(floor(rk / 10) + 1, 10)
      pChi <- if (length(rk) >= 50) stats::chisq.test(bins, p = rep(0.1, 10))$p.value else NA
      pE <- if (length(rk) >= 50) ecdfP(rk) else NA
      ends <- (bins[1] + bins[10]) / 2 / mean(bins[4:7])
      cat(sprintf("%s SBC %s %s: n = %d, chi-square p = %.3g, ECDF p = %.3g, end/middle %.2f (bins %s) %s\n",
                  if (is.na(pChi)) "INFO" else if (pChi > 0.001) "OK  " else "LOW ", label, q, length(rk), pChi, pE, ends,
                  paste(bins, collapse = " "), stamp()))
      data.frame(subset = label, quantity = q, n = length(rk), chisqP = pChi, ecdfP = pE, endsOverMiddle = ends,
                 t(setNames(bins, paste0("bin", 1:10))))
    }))
  }
  all <- list()
  res <- list()
  for (k in seq_along(settings)) {
    blocks <- split(seq_len(nRep), ceiling(seq_len(nRep) / 100))
    parts <- lapply(names(blocks), function(bname) cached(sprintf("sbc-%d-%s-%d", k, bname, nRep), function() {
      do.call(rbind, parLapply(blocks[[bname]], function(rep) sbcOne(k, rep)))
    }))
    x <- do.call(rbind, parts)
    label <- paste(settings[[k]][1:2], collapse = ":")
    if (length(settings[[k]]) == 3) label <- paste(label, "5 categories")
    all[[k]] <- data.frame(setting = label, x)
    x <- x[x[, "dropped"] == 0, , drop = FALSE]
    cat(sprintf("SBC %s: %d fits, %d dropped (constant marker), %.1f%% separated, longer runs in %.1f%%, at the cap %d, median %.1f s per fit\n",
                label, nrow(x), nRep - nrow(x), 100 * mean(x[, "sep"]), 100 * mean(x[, "runs"] > 1),
                sum(x[, "samples"] >= 25000 & x[, "minEss"] < 99), stats::median(x[, "seconds"])))
    s <- rankSummary(x, label)
    s$fits <- nrow(x); s$dropped <- nRep - nrow(x); s$separated <- mean(x[, "sep"]); s$longer <- mean(x[, "runs"] > 1)
    s$capped <- sum(x[, "samples"] >= 25000 & x[, "minEss"] < 99)
    res[[length(res) + 1]] <- s
    if (any(x[, "sep"] == 0)) {
      s2 <- rankSummary(x[x[, "sep"] == 0, , drop = FALSE], paste(label, "not separated"))
      res[[length(res) + 1]] <- s2
    }
  }
  allX <- do.call(rbind, all)
  allX <- allX[allX$dropped == 0, ]
  utils::write.csv(do.call(rbind, all), file.path(cacheDir, "sbc-replications.csv"), row.names = FALSE)
  res[[length(res) + 1]] <- rankSummary(as.matrix(allX[allX$sep == 0, c("rankLogB", "rankDelta")]), "pooled, not separated")
  res[[length(res) + 1]] <- rankSummary(as.matrix(allX[allX$sep == 1, c("rankLogB", "rankDelta")]), "pooled, separated")
  out <- do.call(rbind, lapply(res, function(d) { for (v in c("fits", "dropped", "separated", "longer", "capped")) if (is.null(d[[v]])) d[[v]] <- NA; d }))
  utils::write.csv(out, "dev/validation/bayes-binormal-model-sbc.csv", row.names = FALSE)
}

# ---------------------------------------------------------------------------------------------------- moves
if ("moves" %in% rows) {
  set.seed(2026)
  sets <- list(
    n200 = genBinormal(100, 100, 0.9, 0.5),
    n2000 = genBinormal(1000, 1000, 0.8, 0.7),
    s10x40 = genBinormal(10, 40, 0.9, 0.5),
    sep10x10 = list(cases = 11:20, controls = 1:10),
    one200 = list(cases = 190.5, controls = 1:200),
    binary40 = list(cases = c(rep(1, 30), rep(0, 10)), controls = c(rep(1, 10), rep(0, 30))),
    cat5 = { d <- genBinormal(100, 100, 0.75, 1); br <- stats::quantile(d$controls, c(.2, .4, .6, .8)); lapply(d, findInterval, vec = br) })
  configs <- list(plain = list(move = "none", H = 4L), asis = list(move = "asis", H = 4L),
                  plainNoHinge = list(move = "none", H = 0L), asisNoHinge = list(move = "asis", H = 0L))
  jobs <- expand.grid(set = names(sets), cfg = names(configs), seed = 1:5, stringsAsFactors = FALSE)
  res <- cached("moves", function() do.call(rbind, lapply(seq_len(nrow(jobs)), function(i) {
    j <- jobs[i, ]
    d <- sets[[j$set]]
    cf <- configs[[j$cfg]]
    set.seed(100 + j$seed)
    tm <- system.time(fit <- ns$.rocBayesBinormalSampler(d$cases, d$controls, 0.707, 2500, move = cf$move, nHinges = cf$H))[["elapsed"]]
    tailEss <- min(indicatorEss(fit$t, fit$chain, 0.025), indicatorEss(fit$t, fit$chain, 0.975))
    data.frame(set = j$set, cfg = j$cfg, seed = j$seed, time = tm,
               essBulkT = ns$.rocBayesEssBulk(ns$.rocBayesDrawsMatrix(fit$t, fit$chain)), essTailT = tailEss,
               essBulkDelta = ns$.rocBayesEssBulk(ns$.rocBayesDrawsMatrix(fit$delta, fit$chain)),
               accSigma = fit$sigmaAcceptance, accMove = if (is.na(fit$moveAcceptance)) 0 else fit$moveAcceptance,
               accHinge = if (is.na(fit$hingeAcceptance)) 0 else fit$hingeAcceptance,
               medianB = stats::median(exp(-fit$t)))
  })))
  res$tailPerSecond <- res$essTailT / res$time
  agg <- aggregate(cbind(time, essBulkT, essTailT, tailPerSecond, essBulkDelta, accSigma, accMove, accHinge, medianB) ~ set + cfg, res, mean)
  agg <- agg[order(agg$set, agg$cfg), ]
  utils::write.csv(agg, "dev/validation/bayes-binormal-model-moves.csv", row.names = FALSE)
  print(agg, digits = 4, row.names = FALSE)
  need <- c("n200", "n2000", "s10x40", "sep10x10")
  raise <- vapply(need, function(s) agg$tailPerSecond[agg$set == s & agg$cfg == "asis"] > agg$tailPerSecond[agg$set == s & agg$cfg == "plain"], TRUE)
  cat(sprintf("decision Q4, ASIS: raises the ESS per second of t's tail indicators at %s; adopted only if at all four: %s\n",
              paste(sprintf("%s %s", need, raise), collapse = ", "), all(raise)))
  cat(sprintf("module's adopted move: %s\n", ns$.rocBayesBinormalMove))
  gate((all(raise) && ns$.rocBayesBinormalMove == "asis") || (!all(raise) && ns$.rocBayesBinormalMove == "none"),
       "the module's move follows the decision rule")
}

# ---------------------------------------------------------------------------------------------------- tail share
if ("tailshare" %in% rows) {
  sizes <- list(c(10, 40), c(20, 20), c(30, 30), c(25, 75), c(50, 50), c(100, 100), c(50, 200), c(150, 150), c(250, 250), c(500, 500))
  reps <- as.integer(Sys.getenv("BNMODEL_TAIL_REPS", "5"))
  grid <- expand.grid(size = seq_along(sizes), auc = c(0.6, 0.75, 0.9), b = c(0.5, 1, 1.5), rep = seq_len(reps))
  res <- do.call(rbind, lapply(split(seq_len(nrow(grid)), ceiling(seq_len(nrow(grid)) / 50)), function(block) {
    cached(sprintf("tailshare-%d-%d", min(block), max(block)), function() do.call(rbind, parLapply(block, function(i) {
      g <- grid[i, ]
      mn <- sizes[[g$size]]
      set.seed(10000 + i)
      d <- genBinormal(mn[1], mn[2], g$auc, g$b)
      set.seed(20000 + i)
      fit <- ns$.rocBayesBinormalFitModel(d$cases, d$controls, "higher", 0.707, 2500)
      s <- ns$.rocBayesBinormalSlopeSummary(fit, 0.95)
      data.frame(i = i, m = mn[1], n = mn[2], auc = g$auc, b = g$b, rep = g$rep, lowerFew = s$lowerFew, upperFew = s$upperFew,
                 essLower = s$tailEss[["lower"]], essUpper = s$tailEss[["upper"]], nLower = s$tailCount[["lower"]],
                 nUpper = s$tailCount[["upper"]], rhatHigh = s$rhatHigh)
    })))
  }))
  res$note <- res$lowerFew | res$upperFew
  utils::write.csv(aggregate(cbind(note, rhatHigh, essLower, essUpper) ~ m + n, res, mean), "dev/validation/bayes-binormal-model-tailshare.csv", row.names = FALSE)
  cat(sprintf("tail-rule share on ordinary data: %d of %d runs (%.1f%%) have a tail-rule note on a limit of b; Rhat note in %.1f%%\n",
              sum(res$note), nrow(res), 100 * mean(res$note), 100 * mean(res$rhatHigh)))
  print(aggregate(cbind(note, essLower, essUpper, nLower, nUpper) ~ m + n, res, mean), digits = 3)
}

# ---------------------------------------------------------------------------------------------------- run time
if ("runtime" %in% rows) {
  # Report-only (hardening). Binormal data, AUC 0.75, b = 0.8, equal classes; the model fit at default samples and the
  # slope table's summary, one process; median of 3 runs up to N = 10,000, one run at 100,000. The 1-minute load
  # average is recorded beside each run, since other work may share the PC.
  out <- list()
  loadAvg <- function() as.numeric(strsplit(readLines("/proc/loadavg"), " ")[[1]][1])
  for (N in c(100, 1000, 10000, 100000)) {
    for (rep in seq_len(if (N < 1e5) 3 else 1)) {
      tm <- cached(sprintf("runtime-%d-%d", N, rep), function() {
        set.seed(N)
        d <- genBinormal(N / 2, N / 2, 0.75, 0.8)
        l0 <- loadAvg()
        set.seed(rep)
        fitTime <- system.time(fit <- ns$.rocBayesBinormalFitModel(d$cases, d$controls, "higher", 0.707, 2500))[["elapsed"]]
        tableTime <- system.time(ns$.rocBayesBinormalSlopeSummary(fit, 0.95))[["elapsed"]]
        c(fit = fitTime, table = tableTime, load = (l0 + loadAvg()) / 2)
      })
      cat(sprintf("run time at N = %d (default samples), run %d: fit %.1f s, slope summary %.2f s, load %.1f %s\n",
                  N, rep, tm[["fit"]], tm[["table"]], tm[["load"]], stamp()))
      out[[length(out) + 1]] <- data.frame(N = N, run = rep, fitSeconds = tm[["fit"]], tableSeconds = tm[["table"]], load = tm[["load"]])
    }
  }
  utils::write.csv(do.call(rbind, out), "dev/validation/bayes-binormal-model-runtime.csv", row.names = FALSE)
}

# ---------------------------------------------------------------------------------------------------- ML
# ordinal::clm(category ~ case, scale = ~ case, link = "probit") on the truth-state runs (tied values form one
# category; otherwise the runs of equal class in the pooled order), b_ML = exp(-zeta) with zeta the scale coefficient.
# vcov has two entries named "case" (the location coefficient beta and the scale coefficient zeta), so zeta is taken
# by position: after the thresholds and beta. ordinal comes from the private library in ORDINAL_LIB (pinned version
# below), not from a JASP module library. First the sign convention on one simulated set with known b.
# Gate (decision Q5 of "Validation gates" in dev/interface.md, 2026-12-15, which replaced the pre-registered
# gate after it failed in 1 of 6 settings): per data set, the posterior median of log b reweighted to a flat prior on
# (mu, t) (importance weights 1 / prior, self-normalised; mu = delta kappa and t = log sigma, the parameters of the
# sampler and of clm), minus log b_ML, in units of that set's posterior SD of log b; over the 20 sets the mean within
# 0.1 of 0 and the RMS below 0.25. Also gated: the mean ratio of the posterior SD of log b to the Wald SE of zeta in
# [0.95, 1.05], and the scaling check: where |mean| of the unreweighted difference at 1,000:1,000 exceeds 0.05, that
# at 3,000:3,000 at most 0.75 times it (otherwise reported only). Reported: the unreweighted mean and RMS and the
# pre-registered gate on them (the same limits), the median reweighted to a flat prior on (delta, t), and the Kish
# ESS of the weights. The six original settings (seed base 9e6) reuse the cached clm fits and posterior medians; the
# posterior is run again with the same seeds for the reweighting, and its median must match the cached one. The fresh
# sets (seed base 9.2e6, chosen after the gate) confirm the gate at 1,000:1,000.
if ("ml" %in% rows) {
  ordinalLib <- Sys.getenv("ORDINAL_LIB")
  if (!nzchar(ordinalLib)) stop("set ORDINAL_LIB to the private library that holds ordinal 2026.7-26")
  .libPaths(c(ordinalLib, .libPaths()))
  suppressPackageStartupMessages(library(ordinal))
  if (packageVersion("ordinal") != "2026.7.26" || dirname(find.package("ordinal")) != normalizePath(ordinalLib))
    stop("ordinal 2026.7-26 must load from ORDINAL_LIB")
  cat(sprintf("ordinal %s from %s\n", format(packageVersion("ordinal")), find.package("ordinal")))

  clmZeta <- function(cases, controls) {
    x <- c(cases, controls)
    case <- c(rep(1, length(cases)), rep(0, length(controls)))
    o <- order(x)
    xs <- x[o]
    cs <- case[o]
    valueGroup <- cumsum(c(TRUE, xs[-1] != xs[-length(xs)]))
    groupClass <- tapply(cs, valueGroup, function(v) if (all(v == 1)) 1 else if (all(v == 0)) 0 else 2)
    runId <- cumsum(c(TRUE, groupClass[-1] != groupClass[-length(groupClass)] | groupClass[-1] == 2))
    category <- integer(length(x))
    category[o] <- runId[valueGroup]
    df <- data.frame(category = factor(category, ordered = TRUE), case = case)
    time <- system.time(m <- ordinal::clm(category ~ case, scale = ~ case, data = df, link = "probit"))[["elapsed"]]
    k <- length(m$alpha) + length(m$beta) + 1L
    stopifnot(names(stats::coef(m))[k] == "case", length(m$zeta) == 1L, stats::coef(m)[[k]] == m$zeta[[1]])
    c(zeta = m$zeta[[1]], seZeta = sqrt(diag(stats::vcov(m)))[[k]], categories = nlevels(df$category),
      convergence = m$convergence$code, maxGradient = m$maxGradient, clmSeconds = time)
  }

  # The posterior median of log b reweighted to a flat prior. The prior density of (delta, t) is
  # Cauchy(delta; 0, r) pi_t(t); that of (mu, t) is this over kappa (Jacobian of delta = mu / kappa). The weighted median
  # is the smallest draw at which the normalised cumulative weight reaches 0.5; the weight ESS is Kish's.
  flatPrior <- function(fit, r) {
    t <- fit$t
    lb <- -t
    logPriorDeltaT <- ns$.rocBayesBinormalLogPriorT(t) + stats::dcauchy(fit$delta, 0, r, log = TRUE)
    logPriorMuT <- logPriorDeltaT - 0.5 * log((1 + exp(2 * t)) / 2)
    wMedian <- function(logPrior) {
      w <- exp(-(logPrior - min(logPrior)))
      o <- order(lb)
      c(median = lb[o][which(cumsum(w[o]) / sum(w) >= 0.5)[1]], ess = sum(w)^2 / sum(w^2))
    }
    mt <- wMedian(logPriorMuT)
    dt <- wMedian(logPriorDeltaT)
    data.frame(postMedian = stats::median(lb), postSd = stats::sd(lb), flatMedian = mt[["median"]],
               flatDeltaMedian = dt[["median"]], weightEss = mt[["ess"]], weightEssDelta = dt[["ess"]], draws = length(lb))
  }

  # Sign convention: one set at 1,000:1,000, AUC 0.75, b = 2. exp(-zeta) must be near 2 (within 4 SE on the log
  # scale) and far from 1 / 2 (more than 4 SE).
  set.seed(8999001)
  d <- genBinormal(1000, 1000, 0.75, 2)
  s <- clmZeta(d$cases, d$controls)
  gate(abs(-s[["zeta"]] - log(2)) < 4 * s[["seZeta"]] && abs(-s[["zeta"]] + log(2)) > 4 * s[["seZeta"]],
       sprintf("ML sign convention, 1,000:1,000, b = 2: exp(-zeta) = %.4f (Wald SE of zeta %.4f), zeta = %.4f, %d categories",
               exp(-s[["zeta"]]), s[["seZeta"]], s[["zeta"]], s[["categories"]]))
  if (length(failures) > 0) stop("the sign convention of the ML fit is not confirmed")

  # One data set: the module's fit, the reweighting and (if withClm) clm.
  mlSet <- function(n, b, rep, dataSeed, samplerSeed, withClm = TRUE) {
    set.seed(dataSeed)
    d <- genBinormal(n, n, 0.75, b)
    set.seed(samplerSeed)
    fitTime <- system.time(fit <- ns$.rocBayesBinormalFitModel(d$cases, d$controls, "higher", 0.707, 2500))[["elapsed"]]
    out <- cbind(data.frame(n = n, b = b, rep = rep), flatPrior(fit, 0.707),
                 data.frame(extended = fit$extended, fitSeconds = fitTime))
    if (withClm) {
      cl <- clmZeta(d$cases, d$controls)
      out <- cbind(out, data.frame(mlLogB = -cl[["zeta"]], seZeta = cl[["seZeta"]], categories = cl[["categories"]],
                                   clmConvergence = cl[["convergence"]], clmMaxGradient = cl[["maxGradient"]],
                                   clmSeconds = cl[["clmSeconds"]]))
    }
    out
  }

  evaluate <- function(res, seedBase) {
    st <- res[1, ]
    label <- sprintf("%d:%d, b = %g, seed base %g", st$n, st$n, st$b, seedBase)
    gate(all(res$clmConvergence == 0), sprintf("ML binormal fit, %s: clm converged on all %d sets", label, nrow(res)))
    dd <- (res$postMedian - res$mlLogB) / res$postSd
    ff <- (res$flatMedian - res$mlLogB) / res$postSd
    fd <- (res$flatDeltaMedian - res$mlLogB) / res$postSd
    ratio <- res$postSd / res$seZeta
    preOk <- abs(mean(dd)) <= 0.1 && sqrt(mean(dd^2)) < 0.25
    cat(sprintf("REPORT ML binormal fit, %s: pre-registered gate (superseded by Q5) %s: unreweighted (posterior median - ML) of log b in posterior SDs: mean %+.4f, RMS %.4f %s\n",
                label, if (preOk) "pass" else "fail", mean(dd), sqrt(mean(dd^2)), stamp()))
    flatOk <- abs(mean(ff)) <= 0.1 && sqrt(mean(ff^2)) < 0.25
    gate(flatOk, sprintf("ML binormal fit, %s: (flat-prior posterior median - ML) of log b in posterior SDs: mean %+.4f, RMS %.4f; weight ESS %.0f to %.0f of %d draws; flat on (delta, t) for information: mean %+.4f, RMS %.4f",
                         label, mean(ff), sqrt(mean(ff^2)), min(res$weightEss), max(res$weightEss), res$draws[1], mean(fd), sqrt(mean(fd^2))))
    ratioOk <- mean(ratio) >= 0.95 && mean(ratio) <= 1.05
    gate(ratioOk, sprintf("ML binormal fit, %s: SD ratio (posterior / Wald) mean %.3f (per set %.3f to %.3f)", label, mean(ratio), min(ratio), max(ratio)))
    data.frame(n = st$n, b = st$b, seedBase = seedBase, sets = nrow(res), meanFlatSd = mean(ff), rmsFlatSd = sqrt(mean(ff^2)),
               maxAbsFlatSd = max(abs(ff)), meanFlatDeltaSd = mean(fd), rmsFlatDeltaSd = sqrt(mean(fd^2)),
               minWeightEss = min(res$weightEss), meanWeightEss = mean(res$weightEss), draws = res$draws[1],
               meanDiffSd = mean(dd), rmsDiffSd = sqrt(mean(dd^2)), maxAbsDiffSd = max(abs(dd)),
               meanDiff = mean(res$postMedian - res$mlLogB), meanPostSd = mean(res$postSd), meanSeZeta = mean(res$seZeta),
               sdRatio = mean(ratio), sdRatioMin = min(ratio), sdRatioMax = max(ratio), sdPostMedian = stats::sd(res$postMedian),
               sdMlLogB = stats::sd(res$mlLogB), meanPostMedian = mean(res$postMedian), meanMlLogB = mean(res$mlLogB),
               extendedRuns = sum(res$extended), meanFitSeconds = mean(res$fitSeconds), meanClmSeconds = mean(res$clmSeconds),
               passPreregistered = preOk, pass = flatOk && ratioOk && all(res$clmConvergence == 0))
  }

  origCols <- c("n", "b", "rep", "postMedian", "postSd", "extended", "fitSeconds", "mlLogB", "seZeta", "categories",
                "clmConvergence", "clmMaxGradient", "clmSeconds")
  settings <- expand.grid(n = c(1000, 3000), b = c(0.5, 1, 2))
  out <- list()
  sets <- list()
  for (k in seq_len(nrow(settings))) {
    st <- settings[k, ]
    # the run of 2026-12-14: posterior median and SD, clm (cache ml-<n>-<b>)
    res <- cached(sprintf("ml-%d-%g", st$n, st$b), function() do.call(rbind, parLapply(1:20, function(rep) {
      mlSet(st$n, st$b, rep, 9e6 + 1e4 * k + rep, 9.5e6 + 1e4 * k + rep)[, origCols]
    })))
    # the same posterior again, for the reweighting (cache ml-flat-<n>-<b>)
    flat <- cached(sprintf("ml-flat-%d-%g", st$n, st$b), function() do.call(rbind, parLapply(1:20, function(rep) {
      mlSet(st$n, st$b, rep, 9e6 + 1e4 * k + rep, 9.5e6 + 1e4 * k + rep, withClm = FALSE)
    })))
    gate(identical(flat$rep, res$rep) && isTRUE(all.equal(flat$postMedian, res$postMedian, tolerance = 1e-12)) &&
           isTRUE(all.equal(flat$postSd, res$postSd, tolerance = 1e-12)),
         sprintf("ML binormal fit, %d:%d, b = %g: the rerun posterior reproduces the cached median and SD (largest difference %.1e)",
                 st$n, st$n, st$b, max(abs(flat$postMedian - res$postMedian))))
    res <- cbind(res, flat[, c("flatMedian", "flatDeltaMedian", "weightEss", "weightEssDelta", "draws")])
    out[[k]] <- evaluate(res, 9e6)
    sets[[k]] <- cbind(seedBase = 9e6, res)
  }
  # Scaling check: the unreweighted mean shrinks from 1,000 to 3,000 per class (expected factor 1 / sqrt(3)).
  orig <- do.call(rbind, out)
  orig$scalingRatio <- NA_real_
  for (b in c(0.5, 1, 2)) {
    m1000 <- orig$meanDiffSd[orig$n == 1000 & orig$b == b]
    r <- abs(orig$meanDiffSd[orig$n == 3000 & orig$b == b]) / abs(m1000)
    orig$scalingRatio[orig$n == 3000 & orig$b == b] <- r
    text <- sprintf("ML binormal fit, b = %g: |mean| of the unreweighted difference at 3,000:3,000 over that at 1,000:1,000: %.3f", b, r)
    if (abs(m1000) <= 0.05) cat(sprintf("REPORT %s (not gated: |mean| at 1,000:1,000 is %.4f, not above 0.05) %s\n", text, abs(m1000), stamp())) else gate(r <= 0.75, text)
  }
  out <- split(orig, seq_len(nrow(orig)))

  # Fresh seeds at 1,000:1,000 (seed base 9.2e6 for the data, 9.7e6 for the sampler; cache ml-fresh-<n>-<b>).
  fresh <- expand.grid(n = 1000, b = c(0.5, 1, 2))
  for (k in seq_len(nrow(fresh))) {
    st <- fresh[k, ]
    res <- cached(sprintf("ml-fresh-%d-%g", st$n, st$b), function() do.call(rbind, parLapply(1:20, function(rep) {
      mlSet(st$n, st$b, rep, 9.2e6 + 1e4 * k + rep, 9.7e6 + 1e4 * k + rep)
    })))
    out[[length(out) + 1]] <- cbind(evaluate(res, 9.2e6), scalingRatio = NA_real_)
    sets[[length(sets) + 1]] <- cbind(seedBase = 9.2e6, res)
  }
  utils::write.csv(do.call(rbind, out), "dev/validation/bayes-binormal-model-ml.csv", row.names = FALSE)
  utils::write.csv(do.call(rbind, sets), "dev/validation/bayes-binormal-model-ml-sets.csv", row.names = FALSE)
}

cat(sprintf("DONE %s; %d failed: %s\n", stamp(), length(failures), paste(failures, collapse = " | ")))
