# Reference values for the Bayesian ROC Curve tests, computed without the module's code.
# Run from the repository root, in base R (no packages needed):
#   Rscript --vanilla dev/validation/bayes-reference.R
# Writes the data sets tests/testthat/bayes-*.csv, dev/validation/bayes-reference-values.csv,
# dev/validation/bayes-robustness-curves.csv and, with bayes-test-values.R, the subset
# tests/testthat/bayes-reference.csv that the unit tests read. Stops on any failed check.
# BAYES_REF_FAST=1 runs a small tie-free subset for development; it writes only when
# BAYES_REF_OUT names a directory (used to show that a rerun reproduces the values).
repo <- normalizePath(".")
if (!file.exists(file.path(repo, "dev", "validation", "bayes-reference.R")))
  stop("run this script from the repository root")
here <- file.path(repo, "dev", "validation")
tdir <- file.path(repo, "tests", "testthat")
source(file.path(here, "bayes-exact.R")); source(file.path(here, "bayes-bootstrap.R"))
source(file.path(here, "bayes-beta.R")); source(file.path(here, "delong.R"))
fast <- nzchar(Sys.getenv("BAYES_REF_FAST"))
outDir <- Sys.getenv("BAYES_REF_OUT")
tdirIn <- tdir
if (fast && nzchar(outDir)) { here <- outDir; tdir <- outDir }
write <- !fast || nzchar(outDir)
cacheDir <- Sys.getenv("BAYES_REF_CACHE")
cat(R.version.string, if (fast) "| FAST subset" else "", "\n")
options(digits = 15, warn = 1)
tStart <- proc.time()[["elapsed"]]
section <- function(title) cat(sprintf("\n==== %s   [%.0f s]\n", title, proc.time()[["elapsed"]] - tStart))

ref <- list(); nChecks <- 0L
put <- function(id, value, source) {
  ref[[length(ref) + 1]] <<- data.frame(id = id, value = unname(as.numeric(value)), source = source, stringsAsFactors = FALSE)
}
check <- function(ok, what, detail = "") {
  nChecks <<- nChecks + 1L
  if (!isTRUE(ok)) { cat("CHECK FAILED:", what, detail, "\n"); stop("check failed: ", what) }
  if (nzchar(detail)) cat(sprintf("CHECK %-70s ok  %s\n", what, detail))
}
relDiff <- function(a, b) abs(a - b) / max(abs(b), 1e-300)

# ============================================================== 1. the recursion on tiny cases
section("1. recursion checks on tiny cases")
# (a) Without ties, the label sequences of m cases and n controls, each counted m! n!
# times (the person orders behind it), have total probability 1 at every delta.
for (mn in list(c(2, 2), c(2, 3), c(1, 4), c(3, 3))) {
  N <- sum(mn); pos <- combn(N, mn[1])
  for (d in c(0, 0.7, -2.5, 4)) {
    s <- sum(apply(pos, 2, function(p) {
      lab <- rep("o", N); lab[p] <- "x"; exp(bxLogLik1(d, bxGroupsFromString(paste(lab, collapse = ""))))
    })) * factorial(mn[1]) * factorial(mn[2])
    check(abs(s - 1) < 1e-9, sprintf("sum over orders = 1, m = %d, n = %d, delta = %g", mn[1], mn[2], d), format(s - 1, digits = 3))
  }
}
# (b) With ties: L(tied) = prod_k m_k! n_k! times the sum of L over the tie-free label
# sequences that break each group in every distinct way. This checks the tie step
# against the tie-free step, two different recursions.
expandTies <- function(s) {
  g <- bxGroupsFromString(s)
  per <- lapply(seq_along(g$m), function(k) {
    sz <- g$m[k] + g$n[k]
    if (g$m[k] == 0) return(list(rep("o", sz))); if (g$n[k] == 0) return(list(rep("x", sz)))
    apply(combn(sz, g$m[k]), 2, function(p) { l <- rep("o", sz); l[p] <- "x"; l }, simplify = FALSE)
  })
  combos <- expand.grid(lapply(per, seq_along))
  seqs <- apply(combos, 1, function(ix) paste(unlist(mapply(function(k, i) per[[k]][[i]], seq_along(per), ix)), collapse = ""))
  list(g = g, seqs = seqs, mult = prod(factorial(g$m)) * prod(factorial(g$n)))
}
for (s in c("(xo)x", "o(xxo)x", "(xo)(xo)", "x(xoo)o(xo)", "(oxo)(xxo)", "o(xxxoo)x(ox)")) {
  e <- expandTies(s)
  for (d in c(0, 1.1, -0.6, 3)) {
    a <- bxLogLik1(d, e$g)
    b <- log(e$mult * sum(vapply(e$seqs, function(q) exp(bxLogLik1(d, bxGroupsFromString(q))), numeric(1))))
    check(abs(a - b) < 1e-8, sprintf("ties = sum of tie-free orders, %s, delta = %g", s, d), format(a - b, digits = 3))
  }
  check(abs(bxLogLik1(0, e$g) - bxLogL0(e$g)) < 1e-9, paste("L(0) = prod |T_k|! / N!,", s), "")
}
# (c) N = 2: L(delta) = Phi(delta / sqrt(2)).
for (d in c(-3, 0, 0.5, 4))
  check(relDiff(exp(bxLogLik1(d, bxGroupsFromString("ox"))), pnorm(d / sqrt(2))) < 1e-10, sprintf("N = 2, L = Phi(delta / sqrt 2), delta = %g", d), "")
# (d) One case above k - 1 of n controls: a single integral, by integrate,
#   L = int phi(z - d/2) Phi(z + d/2)^(k-1) Phi-bar(z + d/2)^(n-k+1) dz / ((k-1)! (n-k+1)!).
m1Lik <- function(d, k, n) {
  f <- function(z) exp(dnorm(z, d / 2, log = TRUE) + (k - 1) * pnorm(z, -d / 2, log.p = TRUE) +
                       (n - k + 1) * pnorm(z, -d / 2, lower.tail = FALSE, log.p = TRUE))
  log(integrate(f, -Inf, Inf, rel.tol = 1e-13, abs.tol = 0)$value) - lfactorial(k - 1) - lfactorial(n - k + 1)
}
for (kn in list(c(15, 19), c(1, 19), c(20, 19), c(3, 5))) {
  lab <- c(rep("o", kn[1] - 1), "x", rep("o", kn[2] - kn[1] + 1))
  g <- bxGroupsFromString(paste(lab, collapse = ""))
  for (d in c(-1, 0, 1.5, 4)) {
    a <- bxLogLik1(d, g); b <- m1Lik(d, kn[1], kn[2])
    check(abs(a - b) < 1e-6, sprintf("m = 1 single integral, k = %d, n = %d, delta = %g", kn[1], kn[2], d), format(a - b, digits = 3))
  }
}
# (e) Brute Monte Carlo with another generator (L'Ecuyer-CMRG): simulate the latent
# values and count the draws whose group maxima lie below the next group's minima.
RNGkind("L'Ecuyer-CMRG"); set.seed(20261128)
mcLik <- function(s, d, B, chunk = 5e5) {
  g <- bxGroupsFromString(s); K <- length(g$m)
  eps <- unlist(lapply(seq_len(K), function(k) c(rep(1, g$m[k]), rep(-1, g$n[k]))))
  grp <- rep(seq_len(K), g$m + g$n); N <- length(eps); hits <- 0
  for (b0 in seq(1, B, by = chunk)) {
    b <- min(chunk, B - b0 + 1)
    Z <- matrix(rnorm(b * N), b, N) + matrix(eps * d / 2, b, N, byrow = TRUE)
    ok <- rep(TRUE, b)
    for (k in 1:(K - 1)) {
      mx <- apply(Z[, grp == k, drop = FALSE], 1, max); mn <- apply(Z[, grp == k + 1, drop = FALSE], 1, min)
      ok <- ok & mx < mn
    }
    hits <- hits + sum(ok)
  }
  hits / B
}
for (cs in list(list("oxxo", 1), list("(xo)x", -0.5), list("x(xoo)(ox)", 0.8), list("o(xxo)x", 1.5), list("(oo)x(xo)", 2))) {
  B <- if (fast) 4e5 else 4e6
  p <- mcLik(cs[[1]], cs[[2]], B); L <- exp(bxLogLik1(cs[[2]], bxGroupsFromString(cs[[1]])))
  z <- (p - L) / sqrt(L * (1 - L) / B)
  check(abs(z) < 4, sprintf("brute Monte Carlo, %s, delta = %g", cs[[1]], cs[[2]]), sprintf("L %.6f, MC %.6f, z %.2f", L, p, z))
}
RNGkind("default", "default", "default")

# ============================================================== 2. the data sets
section("2. data sets")
qnormRank <- function(rk, N) round(qnorm((rk - 0.5) / N), 7)
mkOutcome <- function(m, n, seed) { set.seed(seed); sample(rep(c("positive", "negative"), c(m, n))) }
# marker values that put the persons in the label sequence lab (TRUE = case, increasing)
fromSequence <- function(isCase, lab, seed) {
  set.seed(seed); N <- length(isCase); v <- numeric(N)
  v[isCase] <- qnormRank(which(lab), N)[sample(sum(isCase))]
  v[!isCase] <- qnormRank(which(!lab), N)[sample(sum(!isCase))]
  v
}
cut5 <- function(v) as.integer(cut(v, c(-Inf, quantile(v, c(0.2, 0.4, 0.6, 0.8), names = FALSE), Inf)))
# marker z0 + theta / 2 for cases, z0 - theta / 2 for controls, theta found by bisection
# so that the quick log BF10 is near log(target)
mkTarget <- function(isCase, target, seed, tied = FALSE) {
  for (s in seed + 1000 * (0:20)) {
    set.seed(s); z0 <- rnorm(length(isCase))
    val <- function(th) { v <- z0 + ifelse(isCase, th / 2, -th / 2); if (tied) cut5(v) else round(v, 7) }
    f <- function(th) bxQuickLogBF(bxGroups(val(th), isCase)) - log(target)
    a <- 0; fa <- f(a)
    if (fa < 0) break
  }
  if (fa >= 0) stop("no seed below the target")
  b <- 0.5; fb <- f(b)
  while (fb < 0) { a <- b; fa <- fb; b <- b * 1.6; if (b > 40) stop("target not reachable"); fb <- f(b) }
  for (it in 1:14) {
    if (min(abs(c(fa, fb))) < 0.05) break
    c0 <- (a + b) / 2; fc <- f(c0)
    if (fc < 0) { a <- c0; fa <- fc } else { b <- c0; fb <- fc }
  }
  th <- if (abs(fa) < abs(fb)) a else b
  v <- val(th)
  if (!tied && anyDuplicated(v)) stop("rounding made a tie")
  list(value = v, seed = s, theta = th)
}
# the smallest quick BF over structured sequences and random draws at theta = 0
mkMin <- function(isCase, seed, nRandom) {
  m <- sum(isCase); n <- sum(!isCase); N <- m + n
  cand <- list()
  if (m == n) {
    for (blk in c("xoox", "oxxo")) cand[[blk]] <- strsplit(strrep(blk, N / 4), "")[[1]] == "x"
  } else {
    per <- N / m
    for (sh in 0:1) { lab <- rep(FALSE, N); lab[round((seq_len(m) - 0.5) * per + sh * 0.5)] <- TRUE; cand[[paste0("even", sh)]] <- lab }
  }
  best <- list(lbf = Inf)
  for (nm in names(cand)) {
    v <- fromSequence(isCase, cand[[nm]], seed); lb <- bxQuickLogBF(bxGroups(v, isCase))
    if (lb < best$lbf) best <- list(lbf = lb, value = v, how = nm)
  }
  for (s in seq_len(nRandom)) {
    set.seed(seed + s); v <- round(rnorm(N), 7); lb <- bxQuickLogBF(bxGroups(v, isCase))
    if (lb < best$lbf) best <- list(lbf = lb, value = v, how = paste0("random", s))
  }
  best
}
separatedMarker <- function(isCase, seed) fromSequence(isCase, c(rep(FALSE, sum(!isCase)), rep(TRUE, sum(isCase))), seed)

specs <- list(
  n20 = list(m = 10, n = 10, seed = 2001, markers = list(
    bfMin = list(type = "min", nRandom = 60), bf1 = list(type = "target", target = 1), bf10 = list(type = "target", target = 10),
    bf1000 = list(type = "target", target = 1000), separated = list(type = "separated"),
    tie5bf10 = list(type = "target", target = 10, tied = TRUE),
    tiedSeparated = list(type = "fixed", case = c(2, 2, 2, 3, 3, 3, 3, 3, 3, 3), control = c(1, 1, 1, 1, 1, 1, 1, 2, 2, 2)))),
  n20split = list(m = 2, n = 18, seed = 2002, markers = list(
    bfMin = list(type = "min", nRandom = 60), bf1 = list(type = "target", target = 1), bf3 = list(type = "target", target = 3),
    separated = list(type = "separated"))),
  n100 = list(m = 50, n = 50, seed = 2003, markers = list(
    bfMin = list(type = "min", nRandom = 20), bf1 = list(type = "target", target = 1), bf10 = list(type = "target", target = 10),
    bf1000 = list(type = "target", target = 1e3), bf1e6 = list(type = "target", target = 1e6),
    bf1e10 = list(type = "target", target = 1e10), bf1e20 = list(type = "target", target = 1e20),
    tie5bf1000 = list(type = "target", target = 1e3, tied = TRUE))),
  n100split = list(m = 10, n = 90, seed = 2004, markers = list(
    bfMin = list(type = "min", nRandom = 20), bf1 = list(type = "target", target = 1), bf10 = list(type = "target", target = 10),
    bf1000 = list(type = "target", target = 1e3), bf1e6 = list(type = "target", target = 1e6),
    bf1e10 = list(type = "target", target = 1e10))),
  n100r14 = list(m = 20, n = 80, seed = 2005, markers = list(
    bf10 = list(type = "target", target = 10), bf1000 = list(type = "target", target = 1e3))),
  n300 = list(m = 150, n = 150, seed = 2006, markers = list(
    bfMin = list(type = "min", nRandom = 6), bf1 = list(type = "target", target = 1), bf10 = list(type = "target", target = 10),
    bf1000 = list(type = "target", target = 1e3), bf1e6 = list(type = "target", target = 1e6),
    bf1e10 = list(type = "target", target = 1e10), bf1e20 = list(type = "target", target = 1e20),
    tie5bf1e6 = list(type = "target", target = 1e6, tied = TRUE))),
  n300split = list(m = 30, n = 270, seed = 2007, markers = list(
    bf10 = list(type = "target", target = 10), bf1e6 = list(type = "target", target = 1e6))),
  m1 = list(m = 1, n = 19, seed = 2008, markers = list(
    case15 = list(type = "sequence", lab = c(rep(FALSE, 14), TRUE, rep(FALSE, 5))), separated = list(type = "separated"))),
  n2 = list(m = 1, n = 1, seed = 2009, markers = list(caseAbove = list(type = "separated"))))
if (fast) {
  specs <- list(n20 = specs$n20, n20split = specs$n20split, m1 = specs$m1, n2 = specs$n2)
  specs$n20$markers$tie5bf10 <- NULL; specs$n20$markers$tiedSeparated <- NULL
}

datasets <- list()
for (dn in names(specs)) {
  sp <- specs[[dn]]
  outcome <- mkOutcome(sp$m, sp$n, sp$seed); isCase <- outcome == "positive"
  df <- data.frame(outcome = outcome)
  info <- list()
  for (k in seq_along(sp$markers)) {
    mk <- names(sp$markers)[k]; s <- sp$markers[[k]]; mseed <- sp$seed * 100 + k
    v <- switch(s$type,
      target = { r <- mkTarget(isCase, s$target, mseed, isTRUE(s$tied)); info[[mk]] <- sprintf("seed %d, theta %.4f", r$seed, r$theta); r$value },
      min = { r <- mkMin(isCase, mseed, s$nRandom); info[[mk]] <- paste("smallest of the candidates:", r$how); r$value },
      separated = { info[[mk]] <- "every case above every control"; separatedMarker(isCase, mseed) },
      sequence = { info[[mk]] <- "fixed label sequence"; fromSequence(isCase, s$lab, mseed) },
      fixed = { set.seed(mseed); v <- numeric(length(isCase)); v[isCase] <- sample(s$case); v[!isCase] <- sample(s$control)
                info[[mk]] <- "fixed values"; v })
    df[[mk]] <- v
    cat(sprintf("  %s %-14s %s\n", dn, mk, info[[mk]]))
  }
  datasets[[dn]] <- list(df = df, isCase = isCase, info = info)
  if (write) write.csv(df, file.path(tdir, paste0("bayes-", dn, ".csv")), row.names = FALSE)
}

# ============================================================== 3. exact references
section("3. exact Bayes factors and posteriors")
r0 <- 0.707
widthsSel <- c(0.0005, 0.01, 0.1, 0.3, 1, sqrt(2), 2)
widthsGrid <- seq(0.0005, 1.5, length.out = 400)
curveMarkers <- c("n100.bf10", "n100split.bf10", "n100r14.bf10", "n100r14.bf1000", "n20.bf10", "n20split.bf3")
halfAuc <- function(v, isCase) { K <- bbKernel(v[isCase], v[!isCase]); mean(K) }
exactAll <- list(); curves <- list(); summ <- list()
addData <- function(dn, df, isCase, markers) {
  for (mk in markers) {
    v <- df[[mk]]; ok <- !is.na(v); v <- v[ok]; ic <- isCase[ok]
    g <- bxGroups(v, ic); id <- paste(dn, mk, sep = ".")
    cat(sprintf("%s (m %d, n %d, %d groups, h %.4f)\n", id, sum(ic), sum(!ic), length(g$m), bxDefaultH(g)))
    # optional cache of this marker's result (BAYES_REF_CACHE, a scratch folder); the
    # calculation is deterministic, so a cached result is the same as a new one
    cf <- if (nzchar(cacheDir)) file.path(cacheDir, paste0(id, ".rds")) else ""
    e <- if (nzchar(cf) && file.exists(cf)) readRDS(cf) else NULL
    if (is.null(e) || !identical(e$g, g)) {
      e <- bxExact(g, r0 = r0, widths = widthsSel)
      if (nzchar(cf)) saveRDS(e, cf)
    } else cat("  (cached)\n")
    exactAll[[id]] <<- e
    # internal checks
    tol0 <- 1.5 * abs(e$conv$h$dLogL0) + 1e-10
    check(abs(e$checks[["logL0"]]) <= tol0, paste(id, "L(0) = prod |T_k|! / N!, within the halving change"), format(e$checks[["logL0"]], digits = 3))
    if (!is.na(e$checks[["logLinf"]]))
      check(abs(e$checks[["logLinf"]]) <= 1e-12 + 1.5 * abs(e$conv$h$dLogL0) + 1e-10, paste(id, "L at delta* = L(Inf) (separation)"), format(e$checks[["logLinf"]], digits = 3))
    check(e$checks[["interp"]] < 1e-8, paste(id, "Chebyshev interpolant against direct evaluations"), format(e$checks[["interp"]], digits = 3))
    check(e$checks[["tailBound"]] < 1e-12, paste(id, "mass left out beyond the range (bound)"), format(e$checks[["tailBound"]], digits = 3))
    zsum <- exp(e$lbf[["logBFplus0"]] - e$lbf[["logBF10"]]) / 2 + exp(e$lbf[["logBFmin0"]] - e$lbf[["logBF10"]]) / 2
    check(abs(zsum - 1) < 1e-10, paste(id, "BF+0 / 2 + BF-0 / 2 = BF10 (sides integrated apart)"), format(zsum - 1, digits = 3))
    check(all(diff(e$q[, "two"]) > 0) && all(diff(e$q[, "plus"]) > 0) && all(diff(e$q[, "minus"]) > 0) &&
          all(e$q[, "plus"] > 0) && all(e$q[, "minus"] < 0), paste(id, "quantiles increasing and on their side"), "")
    check(max(e$quadErr) < 1e-3 && max(e$quadErrCdf) < 1e-4, paste(id, "grid convergence (log BF, CDF)"),
          sprintf("log BF %.1e, CDF %.1e", max(e$quadErr), max(e$quadErrCdf)))
    if (any(g$m + g$n > 1)) {
      # tied data: the tie kernel against the lattice route at 0, the median and the 97.5% limit
      for (d in c(0, e$q[c("0.5", "0.975"), "two"])) {
        if (d < e$rg$lo || d > e$rg$hi) next
        a <- bxEvalPieces(e$fit, d); b <- bxLogLikLattice(d, g)
        check(abs(a - b) < 1e-6, sprintf("%s tie kernel = lattice over within-group orders, delta = %.4f", id, d), format(a - b, digits = 3))
      }
    }
    # values
    src <- "exact quadrature (bayes-exact.R)"
    put(paste0(id, ".nPositive"), sum(ic), "count"); put(paste0(id, ".nNegative"), sum(!ic), "count")
    put(paste0(id, ".nGroups"), length(g$m), "count")
    put(paste0(id, ".sampleAuc"), halfAuc(v, ic), "half-count AUC")
    put(paste0(id, ".gridSpacing"), e$h, "quadrature grid")
    put(paste0(id, ".logL0"), e$checks[["logL0"]] + bxLogL0(g), src)
    for (k in c("logBF10", "logBFplus0", "logBFmin0", "logPpos", "logPneg")) put(paste0(id, ".", k), e$lbf[[k]], src)
    for (hyp in c("two", "plus", "minus")) for (i in seq_along(e$alphas)) {
      a <- format(e$alphas[i]); q <- e$q[i, hyp]
      put(sprintf("%s.%s.q%s", id, hyp, a), q, src)
      put(sprintf("%s.%s.auc%s", id, hyp, a), pnorm(q / sqrt(2)), "Phi(q / sqrt(2))")
      put(sprintf("%s.%s.dens%s", id, hyp, a), e$dens[i, hyp], src)
    }
    for (k in names(e$quadErr)) put(paste0(id, ".quadErr.", k), e$quadErr[[k]], "grid convergence")
    for (k in names(e$quadErrCdf)) put(paste0(id, ".quadErr.cdf.", k), e$quadErrCdf[[k]], "grid convergence")
    for (i in seq_along(widthsSel)) for (k in c("logBF10", "logBFplus0", "logBFmin0"))
      put(sprintf("%s.r%s.%s", id, format(signif(widthsSel[i], 10)), k), e$widths[i, k], src)
    summ[[id]] <<- data.frame(id = id, m = sum(ic), n = sum(!ic), K = length(g$m), h = e$h, sampleAuc = halfAuc(v, ic),
      logBF10 = e$lbf[["logBF10"]], BF10 = exp(e$lbf[["logBF10"]]), logBFplus0 = e$lbf[["logBFplus0"]], logBFmin0 = e$lbf[["logBFmin0"]],
      q025 = e$q["0.025", "two"], q50 = e$q["0.5", "two"], q975 = e$q["0.975", "two"],
      auc50 = pnorm(e$q["0.5", "two"] / sqrt(2)), quadErr = max(e$quadErr), seconds = e$seconds, nEval = e$nEval)
    if (id %in% curveMarkers) {
      l0 <- bxEvalPieces(e$fit, 0); lInf <- bxLogLinf(g)
      cv <- t(vapply(widthsGrid, function(r) bxLogBF(bxMasses(e$fit, e$rg, r, l0, lInf))[1:3], numeric(3)))
      curves[[id]] <<- data.frame(marker = id, r = widthsGrid, cv)
      # BF10(r) - 1 is proportional to r as r -> 0, so it falls tenfold from 5e-4 to 5e-5
      lbA <- cv[which.min(abs(widthsGrid - 0.0005)), "logBF10"]
      lbB <- bxLogBF(bxMasses(e$fit, e$rg, 0.00005, l0, lInf))[["logBF10"]]
      check(abs(expm1(lbB) / expm1(lbA) - 0.1) < 0.01, paste(id, "BF10(r) -> 1 as r -> 0, linearly in r"),
            sprintf("BF10 - 1: %.4g at 5e-4, %.4g at 5e-5", expm1(lbA), expm1(lbB)))
    }
  }
}
for (dn in names(datasets)) {
  d <- datasets[[dn]]; mks <- setdiff(names(d$df), "outcome")
  addData(dn, d$df, d$isCase, mks)
}
# classical data sets: heavy ties
hm <- read.csv(file.path(tdirIn, "hanleyMcNeil1982.csv"))
if (!fast) addData("hanleyMcNeil", hm, hm$status == "abnormal", "rating")

# ---- invariances: the mirror (negated marker) and the swap of positive level and direction
section("3b. invariances")
mirrorIds <- intersect(c("n20.bf10", "n20split.bf3", "n20.tie5bf10", "n20.tiedSeparated", "m1.case15", "n20.separated", "n100.tie5bf1000"), names(exactAll))
for (id in mirrorIds) {
  e <- exactAll[[id]]; g <- e$g
  gm <- list(m = rev(g$m), n = rev(g$n))                      # negated marker
  gs <- list(m = rev(g$n), n = rev(g$m))                      # swap of positive level and direction
  if (any(g$m + g$n > 1)) {
    # tied: pointwise, L_negated(delta) = L(-delta) and L_swapped(delta) = L(delta)
    for (d in c(-1, 0.5, 2)) {
      # the mirrored problem runs the recursion from the other end, so the two agree to
      # the grid error (O(h^4)), not to rounding
      a <- bxLogLik1(d, g, h = e$h)
      dm <- bxLogLik1(-d, gm, h = e$h) - a; ds <- bxLogLik1(d, gs, h = e$h) - a
      check(abs(dm) < 1e-6 && abs(ds) < 1e-6,
            sprintf("%s negated marker and swapped level: same likelihood, delta = %g", id, d), sprintf("%.2g, %.2g", dm, ds))
    }
    next
  }
  em <- bxExact(gm, r0 = r0, conv = FALSE, verbose = FALSE)
  check(abs(em$lbf[["logBF10"]] - e$lbf[["logBF10"]]) < 1e-9 && abs(em$lbf[["logBFplus0"]] - e$lbf[["logBFmin0"]]) < 1e-9 &&
        max(abs(em$q[, "two"] + rev(e$q[, "two"]))) < 1e-8 && max(abs(em$q[, "plus"] + rev(e$q[, "minus"]))) < 1e-8,
        paste(id, "negated marker: BF10 same, BF+0 <-> BF-0, quantiles mirrored"), "")
  es <- bxExact(gs, r0 = r0, conv = FALSE, verbose = FALSE)
  check(abs(es$lbf[["logBF10"]] - e$lbf[["logBF10"]]) < 1e-9 && max(abs(es$q - e$q)) < 1e-8,
        paste(id, "swapped positive level and direction: same reference"), "")
}
if ("n2.caseAbove" %in% names(exactAll)) {
  e <- exactAll[["n2.caseAbove"]]
  # BF10 = 2 E[Phi(delta / sqrt 2)] = 1 exactly, since Phi(d / sqrt 2) - 1/2 is odd
  check(abs(e$lbf[["logBF10"]]) < 1e-10, "N = 2: BF10 = 1 exactly", format(e$lbf[["logBF10"]], digits = 3))
  bp <- 4 * integrate(function(d) pnorm(d / sqrt(2)) * dcauchy(d, 0, r0), 0, Inf, rel.tol = 1e-13)$value
  check(abs(e$lbf[["logBFplus0"]] - log(bp)) < 1e-9, "N = 2: BF+0 = 4 int_0^Inf Phi(d / sqrt 2) c(d) dd", format(e$lbf[["logBFplus0"]] - log(bp), digits = 3))
}

# ============================================================== 4. prior on the AUC scale
section("4. prior on the AUC scale (help page table)")
priorTab <- rbind(c(0.351, 0.242, 0.171, 0.118, 0.299), c(0.390, 0.297, 0.222, 0.160, 0.219), c(0.421, 0.346, 0.277, 0.211, 0.158))
for (i in 1:3) {
  r <- c(0.707, 1, sqrt(2))[i]
  pa <- function(a) pcauchy(sqrt(2) * qnorm(a), 0, r, lower.tail = FALSE)
  v <- c(pa(0.6), pa(0.7), pa(0.8), pa(0.9), 1 - 2 * pa(0.6))
  check(all(abs(v - priorTab[i, ]) <= 0.0005 + 1e-12), sprintf("prior table row r = %.3f (3 decimals)", r), paste(format(round(v, 4)), collapse = " "))
  for (j in 1:5) put(sprintf("priorAuc.r%s.%s", format(signif(r, 10)), c("gt0.6", "gt0.7", "gt0.8", "gt0.9", "in0.4to0.6")[j]), v[j], "pcauchy, qnorm")
}
check(abs(pnorm(0.707 / sqrt(2)) - 0.691) < 0.0005, "prior: half the mass between AUC 0.309 and 0.691", format(pnorm(0.707 / sqrt(2))))

# ============================================================== 5. Bayesian bootstrap
section("5. Bayesian bootstrap: exact mean and SD, brute force, Monte Carlo")
# (a) brute force on small data, m != n, with and without ties
small <- list(tied = list(x = c(1, 2, 2, 3, 5), y = c(0, 2, 3, 3, 4, 6, 1)),
              tieFree = list(x = c(0.3, 1.2, 2.5), y = c(-1, 0.1, 0.5, 1.4, 2, 3.1)),
              heavy = list(x = c(1, 1, 2, 2, 2, 3, 3, 3), y = c(1, 1, 1, 2, 2, 3)))
for (nm in names(small)) {
  x <- small[[nm]]$x; y <- small[[nm]]$y
  a <- bbMoments(x, y); b <- bbBrute(x, y); c4 <- bbMomentsSums(x, y)
  check(relDiff(a[["mean"]], b[["mean"]]) < 1e-12 && relDiff(a[["var"]], b[["var"]]) < 1e-12 && relDiff(c4[["var"]], b[["var"]]) < 1e-12,
        paste("BB closed form = brute-force m x n x m x n sum,", nm), sprintf("SD %.12f", a[["sd"]]))
  put(paste0("bb.small.", nm, ".mean"), a[["mean"]], "closed form = brute force"); put(paste0("bb.small.", nm, ".sd"), a[["sd"]], "closed form = brute force")
}
# (b) hand cases
for (mk in list(c(5, 2), c(7, 7), c(4, 0))) {
  m <- mk[1]; k <- mk[2]; x <- seq_len(m); y <- m - k + 0.5     # one control, k cases above it
  a <- bbMoments(x, y); A <- k / m
  check(abs(a[["var"]] - A * (1 - A) / (m + 1)) < 1e-14, sprintf("BB hand case: one control, m = %d, k = %d: Beta(k, m - k)", m, k), "")
}
check(relDiff(bbMoments(1, c(1, 0))[["var"]], 1 / 48) < 1e-12, "BB hand case: m = 1, n = 2, K = (1/2, 1): variance 1/48", "")
# (c) Monte Carlo with normalised rgamma draws
RNGkind("L'Ecuyer-CMRG"); set.seed(20261129)
asah <- read.csv(file.path(tdirIn, "aSAH.csv")); poor <- asah$outcome == "Poor"
mcSets <- list(aSAH.s100b = list(x = asah$s100b[poor], y = asah$s100b[!poor]),
               aSAH.wfns = list(x = asah$wfns[poor], y = asah$wfns[!poor]),
               hanleyMcNeil.rating = list(x = hm$rating[hm$status == "abnormal"], y = hm$rating[hm$status == "normal"]),
               small.tied = small$tied)
if ("n20split" %in% names(datasets)) { d <- datasets$n20split; mcSets$n20split.bf3 <- list(x = d$df$bf3[d$isCase], y = d$df$bf3[!d$isCase]) }
B <- if (fast) 1e5 else 1e6
for (nm in names(mcSets)) {
  x <- mcSets[[nm]]$x; y <- mcSets[[nm]]$y
  ex <- bbMoments(x, y); dr <- bbDraws(x, y, B); mc <- bbMcCheck(dr, ex)
  check(abs(mc[["zMean"]]) < 4 && abs(mc[["zSd"]]) < 4, paste("BB Monte Carlo (", B, " draws),", nm),
        sprintf("mean %.6f / %.6f (z %.2f), SD %.6f / %.6f (z %.2f)", mc[["mcMean"]], ex[["mean"]], mc[["zMean"]], mc[["mcSd"]], ex[["sd"]], mc[["zSd"]]))
}
# (d) Dirichlet aggregation: the case weight at or above a threshold is Beta(TP, FN)
x <- asah$s100b[poor]; m <- length(x); tp <- sum(x >= 0.205)
P <- matrix(rgamma(B * m, 1), B, m); w <- rowSums(P[, x >= 0.205, drop = FALSE]) / rowSums(P); rm(P)
for (al in c(0.025, 0.5, 0.975)) {
  qe <- quantile(w, al, type = 7, names = FALSE)
  check(abs(pbeta(qe, tp, m - tp) - al) <= 4 * sqrt(al * (1 - al) / B), sprintf("Dirichlet aggregation: case weight at s100b >= 0.205 is Beta(%d, %d), level %g", tp, m - tp, al), "")
}
RNGkind("default", "default", "default")
# (e) closed form for every reference data set, and the ratio to the DeLong SE
for (dn in names(datasets)) {
  d <- datasets[[dn]]
  for (mk in setdiff(names(d$df), "outcome")) {
    x <- d$df[[mk]][d$isCase]; y <- d$df[[mk]][!d$isCase]; ex <- bbMoments(x, y)
    put(sprintf("bb.%s.%s.mean", dn, mk), ex[["mean"]], "closed form"); put(sprintf("bb.%s.%s.sd", dn, mk), ex[["sd"]], "closed form")
  }
}
ex <- bbMoments(hm$rating[hm$status == "abnormal"], hm$rating[hm$status == "normal"])
put("bb.hanleyMcNeil.rating.mean", ex[["mean"]], "closed form"); put("bb.hanleyMcNeil.rating.sd", ex[["sd"]], "closed form")
for (mk in c("s100b", "ndka", "wfns")) {
  ex <- bbMoments(asah[[mk]][poor], asah[[mk]][!poor])
  put(sprintf("bb.aSAH.%s.mean", mk), ex[["mean"]], "closed form"); put(sprintf("bb.aSAH.%s.sd", mk), ex[["sd"]], "closed form")
}
ratioTab <- list()
set.seed(20261130)
for (mn in list(c(5, 5), c(10, 40), c(30, 30), c(100, 100), c(1000, 1000))) for (A in c(0.5, 0.75, 0.9, 0.97)) for (tied in c(FALSE, TRUE)) {
  if (fast && mn[1] > 100) next
  mu <- sqrt(2) * qnorm(A); x <- rnorm(mn[1], mu); y <- rnorm(mn[2])
  if (tied) { br <- c(-Inf, qnorm(c(0.2, 0.4, 0.6, 0.8)), Inf); x <- as.integer(cut(x, br)); y <- as.integer(cut(y, br)) }
  ex <- bbMoments(x, y); dl <- dlAuc(c(x, y), rep(c(TRUE, FALSE), mn))
  rt <- ex[["sd"]] / dl[["se"]]
  if (!is.finite(rt)) next                       # separated data: both are 0
  ratioTab[[length(ratioTab) + 1]] <- data.frame(m = mn[1], n = mn[2], A = A, tied = tied, sampleAuc = ex[["mean"]], bbSd = ex[["sd"]], delongSe = dl[["se"]], ratio = rt)
  put(sprintf("bb.ratioDeLong.m%d.n%d.A%g.%s", mn[1], mn[2], A, if (tied) "tied" else "continuous"), rt, "closed form / delong.R")
}
ratioTab <- do.call(rbind, ratioTab); print(ratioTab, row.names = FALSE)

# ============================================================== 6. Beta posteriors at a fixed threshold
section("6. Beta posteriors at a fixed threshold")
betaSets <- list(
  s100bYouden = list(TP = 26, FN = 15, TN = 58, FP = 14, priors = list(c(1, 1), c(0.5, 0.5))),
  wfns4.5 = list(TP = 18, FN = 23, TN = 68, FP = 4, priors = list(c(1, 1))),
  s100bLowerYouden = list(TP = 1, FN = 40, TN = 72, FP = 0, priors = list(c(1, 1), c(0.1, 0.1))),
  perfect = list(TP = 10, FN = 0, TN = 5, FP = 0, priors = list(c(1, 1), c(0.5, 0.5), c(0.1, 0.1))))
alphasB <- c(0.025, 0.5, 0.975)
RNGkind("L'Ecuyer-CMRG"); set.seed(20261131)
Bb <- if (fast) 2e5 else 1e6
for (nm in names(betaSets)) for (pr in betaSets[[nm]]$priors) {
  bs <- betaSets[[nm]]; sh <- btShapes(bs$TP, bs$FN, bs$TN, bs$FP, pr[1], pr[2])
  tag <- sprintf("beta.%s.a%g.b%g", nm, pr[1], pr[2])
  qs <- btSeSpQuantiles(sh, c(0.0005, alphasB, 0.9995))
  for (st in c("se", "sp")) for (i in seq_len(ncol(qs))) {
    al <- c(0.0005, alphasB, 0.9995)[i]
    q2 <- btQuantileByIntegration(sh[[st]][1], sh[[st]][2], al)
    check(abs(q2 - qs[st, i]) < 1e-8 * max(1e-300, qs[st, i]) + 1e-15, sprintf("%s %s level %g: qbeta = integrate + uniroot", tag, st, al), "")
    put(sprintf("%s.%s.q%s", tag, st, format(al)), qs[st, i], "qbeta")
  }
  # with a = b = 0.1 and an empty cell the upper limits of PPV and LR+ lie within 1e-16 of 1
  # or near 1e16, beyond what a draw on the plain scale can show; only se and sp there
  if (pr[2] < 0.5) next
  for (pi in list(0.1, "sample")) {
    ptag <- if (is.numeric(pi)) "prev0.1" else "prevSample"
    dr <- btDraws(sh, pi, Bb)
    stats <- if (is.numeric(pi)) c("PPV", "NPV", "LRplus", "LRminus", "J") else c("PPV", "NPV")
    for (stt in stats) for (al in alphasB) {
      qm <- quantile(dr[[stt]], al, type = 7, names = FALSE)
      qe <- btQuantile(stt, al, sh, pi, start = qm)
      Fm <- btCdf(stt, qm, sh, pi)
      check(abs(Fm - al) <= 4 * sqrt(al * (1 - al) / Bb), sprintf("%s %s %s level %g: exact CDF at the draws' quantile", tag, ptag, stt, al),
            sprintf("exact %.6g, draws %.6g, F %.5f", qe, qm, Fm))
      put(sprintf("%s.%s.%s.q%s", tag, ptag, stt, format(al)), qe, if (is.numeric(pi)) "integrate (one dimension) + uniroot" else "integrate (two dimensions) + uniroot")
    }
  }
}
# zero draws and draws of exactly 1 with small shapes (dev/interface.md, "Why the Beta prior starts at 0.1")
z0 <- sum(rbeta(1e6, 0.1, 10.1) == 0); o1 <- mean(rbeta(1e6, 11, 0.1) == 1); o2 <- mean(rbeta(1e6, 0.1, 0.1) == 1)
cat(sprintf("rbeta(1e6, 0.1, 10.1) == 0: %d draws; rbeta(11, 0.1) == 1: share %.4f; rbeta(0.1, 0.1) == 1: share %.4f\n", z0, o1, o2))
check(z0 == 0, "no exact zero in 1e6 draws of Beta(0.1, 10.1)", "")
RNGkind("default", "default", "default")

# ============================================================== write
section("write")
refDf <- do.call(rbind, ref)
stopifnot(!anyDuplicated(refDf$id), all(is.finite(refDf$value)))
summDf <- do.call(rbind, summ)
print(summDf[, c("id", "m", "n", "K", "h", "sampleAuc", "logBF10", "BF10", "logBFplus0", "logBFmin0", "q025", "q50", "q975", "auc50", "quadErr", "seconds", "nEval")], row.names = FALSE, digits = 6)
if (write) {
  write.csv(refDf, file.path(here, "bayes-reference-values.csv"), row.names = FALSE)
  write.csv(do.call(rbind, curves), file.path(here, "bayes-robustness-curves.csv"), row.names = FALSE)
  # the subset that the unit tests read (the fast subset lacks most of its markers)
  if (!fast) { btvIn <- here; btvOut <- tdir; source(file.path(repo, "dev", "validation", "bayes-test-values.R")) }
}
cat(sprintf("\n%d checks passed, %d values, %.0f s in total\n", nChecks, nrow(refDf), proc.time()[["elapsed"]] - tStart))
