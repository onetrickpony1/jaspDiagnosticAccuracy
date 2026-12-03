# The module's Bayesian bootstrap (R/rocCurveBayesian-bootstrap.R) against independent references: the rows
# "The Bayesian bootstrap" of dev/interface.md, "Validation (Bayesian)", and its rows of "Monte Carlo error and
# digits" (MCSE estimates, digits, tail rule). It prints PASS or FAIL for each gate and stops at the end if any
# gate failed. It also writes tests/testthat/bayes-bootstrap-reference.csv, the reference values of
# tests/testthat/test-rocCurveBayesian-bootstrap.R, computed here without the module's code.
#
# The references:
# - dev/validation/bayes-bootstrap.R (base R, written without the module's code): the closed form re-implemented,
#   the four sums before the algebra, the brute-force m x n x m x n sum, normalised rgamma draws;
# - dev/validation/delong.R and pROC 1.19.0.1 for the sample AUC;
# - ROCnReg 1.0-9, pooledROC.BB (its own weights and draws), and spatstat.univar's ewcdf, which it uses;
# - in this file: per-draw loops over the m x n kernel in the spec's RNG order, and the exact Beta laws.
#
# Run from the repository root in an R with ROCnReg 1.0-9 and pROC 1.19.0.1 (see the README, "The Bayesian
# bootstrap against the references"):
#   Rscript --vanilla dev/validation/bayes-bootstrap-module.R
# ROCNREG_LIB puts library folders in front of .libPaths(), separated by ":" (for example a private library with
# ROCnReg and its stand-in packages); unset, the script uses .libPaths() only.
# BB_MCSE_RUNS (default 500) sets the runs of the MCSE check; BB_OUT the folder of bayes-bootstrap-module-values.csv.

libs <- strsplit(Sys.getenv("ROCNREG_LIB"), ":")[[1]]
libs <- libs[nzchar(libs)]
.libPaths(c(libs, .libPaths()))
suppressPackageStartupMessages({ library(ROCnReg); library(pROC) })
stopifnot(packageVersion("ROCnReg") == "1.0.9", packageVersion("pROC") == "1.19.0.1")

here <- file.path("dev", "validation")
source(file.path(here, "bayes-bootstrap.R"))
source(file.path(here, "delong.R"))
# The module's code, sourced into its own environment (pure functions; no jaspBase needed for these).
mod <- new.env()
sys.source(file.path("R", "rocCurveBayesian-sampler.R"), mod)
sys.source(file.path("R", "rocCurveBayesian-bootstrap.R"), mod)

outDir <- Sys.getenv("BB_OUT", here)
mcseRuns <- as.integer(Sys.getenv("BB_MCSE_RUNS", "500"))
t0 <- proc.time()

nPass <- 0; nFail <- 0
values <- list()
check <- function(ok, what, detail = "") {
  if (isTRUE(ok)) nPass <<- nPass + 1 else nFail <<- nFail + 1
  cat(if (isTRUE(ok)) "PASS" else "FAIL", what, detail, "\n")
}
put <- function(id, value, source) values[[length(values) + 1]] <<- data.frame(id = id, value = value, source = source)
relDiff <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-300))
section <- function(s) cat("\n==== ", s, "\n", sep = "")

# The kernel matrix with direction (the spec: for "lower", 1 minus the "higher" kernel).
kernelDir <- function(x, y, direction) if (direction == "higher") bbKernel(x, y) else 1 - bbKernel(x, y)

# The spec's draws, written out per draw: rexp(n) for the controls, then rexp(m) for the cases, AUC_b over the
# m x n kernel. Returns the draws and, if asked, the weights.
perDraw <- function(x, y, B, direction = "higher", keepWeights = FALSE) {
  K <- kernelDir(x, y, direction); m <- length(x); n <- length(y)
  out <- numeric(B); P <- Q <- NULL
  if (keepWeights) { P <- matrix(0, m, B); Q <- matrix(0, n, B) }
  for (b in seq_len(B)) {
    q <- rexp(n); q <- q / sum(q); p <- rexp(m); p <- p / sum(p)
    out[b] <- sum(K * outer(p, q))
    if (keepWeights) { P[, b] <- p; Q[, b] <- q }
  }
  list(draws = out, p = P, q = Q)
}

# The module's whole marker: draws, exact mean and SD (cases, controls in row order).
moduleMarker <- function(x, y, direction, B, chunk = NULL) mod$.rocBayesBootstrapMarker(x, y, direction, B, chunk)

# ------------------------------------------------------------------------------------------------ data
tdir <- file.path("tests", "testthat")
asah <- read.csv(file.path(tdir, "aSAH.csv")); poor <- asah$outcome == "Poor"
hm <- read.csv(file.path(tdir, "hanleyMcNeil1982.csv")); hmCase <- hm$status == "abnormal"
ov <- read.csv(file.path(tdir, "delongOvarian.csv")); ovCase <- ov$popind == 0
sets <- list(
  aSAH.s100b = list(v = asah$s100b, case = poor), aSAH.ndka = list(v = asah$ndka, case = poor),
  aSAH.wfns = list(v = asah$wfns, case = poor), aSAH.age = list(v = asah$age, case = poor),
  hanleyMcNeil.rating = list(v = hm$rating, case = hmCase),
  delong.totscore = list(v = ov$totscore, case = ovCase))
set.seed(20261203)
for (n in c(2, 5, 20, 100, 1000, 20000)) for (kind in c("continuous", "ties", "rounded")) {
  repeat {
    yv <- rbinom(n, 1, 0.4); if (n == 2) yv <- c(0, 1)
    if (sum(yv) >= 1 && sum(1 - yv) >= 1) break
  }
  v <- switch(kind, continuous = rnorm(n) + 0.4 * yv, ties = sample(1:4, n, replace = TRUE) + 0.4 * yv,
              rounded = round(rnorm(n) + 0.4 * yv, 1))
  if (length(unique(v)) > 1) sets[[sprintf("random.n%d.%s", n, kind)]] <- list(v = v, case = yv == 1)
}

# The half-count AUC of large data without the m x n matrix: delong.R's psi summed through sorted controls.
aucSorted <- function(x, y) {
  ys <- sort(y)
  sum(findInterval(x, ys, left.open = TRUE) + 0.5 * (findInterval(x, ys) - findInterval(x, ys, left.open = TRUE))) /
    (as.double(length(x)) * length(y))
}

# ======================================================================== 1. posterior mean = sample AUC
section("1. Posterior mean: the sample AUC by delong.R and pROC, with ties, both directions")
for (nm in names(sets)) for (direction in c("higher", "lower")) {
  s <- sets[[nm]]; x <- s$v[s$case]; y <- s$v[!s$case]
  mk <- mod$.rocBayesBootstrapMoments(mod$.rocBayesBootstrapKernel(mod$.rocBayesOrient(x, y, direction)$cases,
                                                                     mod$.rocBayesOrient(x, y, direction)$controls))
  sv <- if (direction == "higher") s$v else -s$v
  ref1 <- if (length(s$v) <= 2000) dlAuc(sv, s$case)[["auc"]] else aucSorted(sv[s$case], sv[!s$case])
  ref2 <- as.numeric(pROC::auc(pROC::roc(response = s$case, predictor = s$v, levels = c(FALSE, TRUE),
                                         direction = if (direction == "higher") "<" else ">", quiet = TRUE)))
  check(relDiff(mk$mean, ref1) < 1e-12 && relDiff(mk$mean, ref2) < 1e-12, sprintf("mean = sample AUC, %s, %s", nm, direction),
        sprintf("%.15f / delong.R %.15f / pROC %.15f", mk$mean, ref1, ref2))
}

# ======================================================================== 2. posterior SD
section("2. Posterior SD: closed form re-implemented, brute force, hand cases, 10^6 rgamma draws")
moduleSd <- function(x, y, direction = "higher") {
  o <- mod$.rocBayesOrient(x, y, direction)
  mod$.rocBayesBootstrapMoments(mod$.rocBayesBootstrapKernel(o$cases, o$controls))
}
# (1) re-implementation (bayes-bootstrap.R bbMoments and the four sums), both directions
for (nm in names(sets)) for (direction in c("higher", "lower")) {
  s <- sets[[nm]]; x <- s$v[s$case]; y <- s$v[!s$case]
  if (length(s$v) > 2000) next
  xx <- if (direction == "higher") x else -x; yy <- if (direction == "higher") y else -y
  a <- moduleSd(x, y, direction); r <- bbMoments(xx, yy); r4 <- bbMomentsSums(xx, yy)
  check(relDiff(a$sd^2, r[["var"]]) < 1e-12 && relDiff(a$sd^2, r4[["var"]]) < 1e-12 || (a$sd == 0 && abs(r[["var"]]) < 1e-15),
        sprintf("SD = closed form re-implemented = four sums, %s, %s", nm, direction), sprintf("%.15f", a$sd))
}
# (2) brute force, m, n <= 8, m != n, with ties
set.seed(11)
nBrute <- 0
for (it in 1:60) {
  m <- sample(1:8, 1); n <- sample(setdiff(1:8, m), 1)
  x <- sample(0:4, m, TRUE); y <- sample(0:4, n, TRUE)
  if (length(unique(c(x, y))) == 1) next
  a <- moduleSd(x, y); b <- bbBrute(x, y)
  ok <- relDiff(a$mean, b[["mean"]]) < 1e-12 && (abs(a$sd^2 - b[["var"]]) <= 1e-12 * max(b[["var"]], 1e-300) || (a$sd == 0 && abs(b[["var"]]) < 1e-15))
  if (!ok) check(FALSE, sprintf("brute force m = %d, n = %d", m, n), paste(x, collapse = " "))
  nBrute <- nBrute + 1
}
check(TRUE, sprintf("SD = brute-force m x n x m x n sum on %d random tied data sets (m != n, m, n <= 8); a failure prints above", nBrute))
for (nm in c("tied", "tieFree", "heavy")) {
  d <- list(tied = list(x = c(1, 2, 2, 3, 5), y = c(0, 2, 3, 3, 4, 6, 1)),
            tieFree = list(x = c(0.3, 1.2, 2.5), y = c(-1, 0.1, 0.5, 1.4, 2, 3.1)),
            heavy = list(x = c(1, 1, 2, 2, 2, 3, 3, 3), y = c(1, 1, 1, 2, 2, 3)))[[nm]]
  a <- moduleSd(d$x, d$y); b <- bbBrute(d$x, d$y)
  check(relDiff(a$sd^2, b[["var"]]) < 1e-12, paste("SD = brute force,", nm), sprintf("%.15f", a$sd))
}
# (3) hand cases
for (mk in list(c(5, 2), c(7, 7), c(9, 4), c(4, 0))) {
  m <- mk[1]; k <- mk[2]; x <- seq_len(m); y <- m - k + 0.5
  A <- k / m; a <- moduleSd(x, y)
  check(abs(a$sd^2 - A * (1 - A) / (m + 1)) < 1e-14, sprintf("hand case: one control, m = %d, k = %d above it: Var = A (1 - A) / (m + 1)", m, k))
}
check(abs(moduleSd(1, c(1, 0))$sd^2 - 1 / 48) < 1e-15, "hand case: m = 1, n = 2, K = (1/2, 1): variance 1/48")
# (4) 10^6 draws from normalised rgamma, another generator (L'Ecuyer-CMRG)
RNGkind("L'Ecuyer-CMRG"); set.seed(20261203)
for (nm in c("aSAH.s100b", "aSAH.wfns", "hanleyMcNeil.rating")) {
  s <- sets[[nm]]; x <- s$v[s$case]; y <- s$v[!s$case]
  a <- moduleSd(x, y); dr <- bbDraws(x, y, 1e6)
  mc <- bbMcCheck(dr, c(mean = a$mean, sd = a$sd))
  check(abs(mc[["zMean"]]) < 4 && abs(mc[["zSd"]]) < 4, paste("SD against 10^6 rgamma draws,", nm),
        sprintf("SD %.6f / draws %.6f (z %.2f), mean z %.2f", a$sd, mc[["mcSd"]], mc[["zSd"]], mc[["zMean"]]))
}
RNGkind("default", "default", "default")

# ======================================================================== 3. ratio to DeLong (reported)
section("3. SD / DeLong SE (reported)")
set.seed(20261204)
ratio <- list()
for (mn in list(c(5, 5), c(5, 20), c(10, 40), c(30, 30), c(100, 100), c(1000, 1000))) for (A in c(0.5, 0.6, 0.75, 0.9, 0.97)) for (tied in c(FALSE, TRUE)) {
  r <- replicate(20, {
    x <- rnorm(mn[1], sqrt(2) * qnorm(A)); y <- rnorm(mn[2])
    if (tied) { br <- c(-Inf, qnorm(c(0.2, 0.4, 0.6, 0.8)), Inf); x <- as.integer(cut(x, br)); y <- as.integer(cut(y, br)) }
    sdv <- moduleSd(x, y)$sd
    v <- c(x, y); isC <- rep(c(TRUE, FALSE), mn)
    se <- if (length(v) <= 2000) dlAuc(v, isC)[["se"]] else NA
    sdv / se
  })
  r <- r[is.finite(r)]
  ratio[[length(ratio) + 1]] <- data.frame(m = mn[1], n = mn[2], A = A, tied = tied, ratioMedian = median(r),
                                           ratioMin = min(r), ratioMax = max(r), sets = length(r))
}
ratio <- do.call(rbind, ratio)
print(format(ratio, digits = 3), row.names = FALSE)
for (i in seq_len(nrow(ratio)))
  put(sprintf("ratioDeLong.m%d.n%d.A%g.%s", ratio$m[i], ratio$n[i], ratio$A[i], if (ratio$tied[i]) "tied" else "continuous"),
      ratio$ratioMedian[i], "median of 20 data sets, module SD / delong.R SE")

# ======================================================================== 4. draws and interval
section("4. AUC draws and interval: per-draw re-implementation, ROCnReg pooledROC.BB, one case against qbeta")
levels <- c(0.5, 0.9, 0.95, 0.999)
# (1) re-implementation with the same RNG order, both directions, every level
for (nm in c("aSAH.s100b", "aSAH.ndka", "aSAH.wfns", "hanleyMcNeil.rating", "delong.totscore", "random.n20.ties", "random.n100.rounded")) {
  s <- sets[[nm]]; x <- s$v[s$case]; y <- s$v[!s$case]
  for (direction in c("higher", "lower")) {
    B <- 4000
    set.seed(1); a <- moduleMarker(x, y, direction, B)
    set.seed(1); r <- perDraw(x, y, B, direction)
    okDraw <- max(abs(a$draws - r$draws)) < 1e-12
    okLim <- all(vapply(levels, function(l) {
      ia <- mod$.rocBayesBootstrapInterval(a$draws, l)
      qr <- quantile(r$draws, c((1 - l) / 2, (1 + l) / 2), type = 7, names = FALSE)
      max(abs(c(ia$lower, ia$upper) - qr)) < 1e-12
    }, logical(1)))
    check(okDraw && okLim, sprintf("draws and limits = per-draw re-implementation, %s, %s, levels %s", nm, direction, paste(levels, collapse = "/")),
          sprintf("largest draw difference %.2e", max(abs(a$draws - r$draws))))
  }
}
# (2) ROCnReg pooledROC.BB: same B after the same set.seed, tie-free data; "lower" as the negated marker
rocnregDraws <- function(fit, yh, yd) {
  wh <- fit$weights$h; wd <- fit$weights$d
  vapply(seq_len(ncol(wh)), function(b) {
    u <- 1 - spatstat.univar::ewcdf(yh, wh[, b])(yd)
    sum((1 - u) * wd[, b])
  }, numeric(1))
}
for (nm in c("aSAH.age.tieFree", "delong.tieFree", "random.n100.continuous", "random.n1000.continuous", "random.n5.continuous")) {
  if (nm == "aSAH.age.tieFree") {
    set.seed(7); v <- asah$age + runif(length(asah$age), -0.4, 0.4); case <- poor
  } else if (nm == "delong.tieFree") {
    set.seed(8); v <- ov$totscore + runif(length(ov$totscore), -0.3, 0.3); case <- ovCase
  } else { v <- sets[[nm]]$v; case <- sets[[nm]]$case }
  stopifnot(!anyDuplicated(v))
  for (direction in c("higher", "lower")) {
    sv <- if (direction == "higher") v else -v
    x <- v[case]; y <- v[!case]
    B <- 2000
    df <- data.frame(marker = sv, group = ifelse(case, "d", "h"))
    set.seed(5); fit <- pooledROC.BB(marker = "marker", group = "group", tag.h = "h", data = df, B = B, ci.level = 0.95)
    set.seed(5); a <- moduleMarker(x, y, direction, B)
    set.seed(5); w <- mod$.rocBayesBootstrapWeights(sum(!case), sum(case), B)
    rd <- rocnregDraws(fit, sv[!case], sv[case])
    okW <- max(abs(w$q - fit$weights$h)) < 1e-12 && max(abs(w$p - fit$weights$d)) < 1e-12
    ia <- mod$.rocBayesBootstrapInterval(a$draws, 0.95)
    okL <- max(abs(c(ia$lower, ia$upper) - fit$AUC[c("ql", "qh")])) < 1e-12 && abs(mean(a$draws) - fit$AUC[["est"]]) < 1e-12
    check(okW && max(abs(a$draws - rd)) < 1e-12 && okL, sprintf("= ROCnReg pooledROC.BB (weights, draws, limits), %s, %s", nm, direction),
          sprintf("largest draw difference %.2e, limits %.6f %.6f", max(abs(a$draws - rd)), ia$lower, ia$upper))
  }
}
# (3) one case and tie-free controls: AUC ~ Beta(k, n - k)
for (k in c(3, 10, 17)) {
  n <- 20; y <- seq_len(n); x <- k + 0.5
  B <- 40000
  set.seed(9); a <- moduleMarker(x, y, "higher", B)
  ok <- all(vapply(c(0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975), function(al) {
    lim <- mod$.rocBayesBootstrapQuantile(a$draws, al)$value
    abs(pbeta(lim, k, n - k) - al) <= 4 * sqrt(al * (1 - al) / B)
  }, logical(1)))
  check(ok, sprintf("one case, %d of 20 tie-free controls below it: limits against qbeta(Beta(%d, %d))", k, k, n - k))
}

# ======================================================================== 5. draw order
section("5. Draw order: every chunk size from 1 to B against per-draw rexp(n), rexp(m); classes of size 1")
for (sz in list(c(5, 3), c(1, 6), c(6, 1), c(1, 1))) {
  m <- sz[1]; n <- sz[2]; set.seed(3); x <- rnorm(m); y <- rnorm(n)
  if (m == 1 && n == 1) y <- x + 1
  B <- 23
  set.seed(4); ref <- perDraw(x, y, B)$draws
  set.seed(4); one <- moduleMarker(x, y, "higher", B, chunk = 1)$draws
  ok <- all(vapply(1:B, function(bc) { set.seed(4); identical(moduleMarker(x, y, "higher", B, chunk = bc)$draws, one) }, logical(1)))
  set.seed(4); a <- moduleMarker(x, y, "higher", B)$draws
  check(ok && max(abs(a - ref)) < 1e-12, sprintf("chunks 1 to %d identical, = per-draw draws, m = %d, n = %d", B, m, n))
}
# The spec's chunk size: Bc = max(1, floor(2.5e7 / (n + m))).
check(mod$.rocBayesBootstrapChunkSize(1e4, 1e4) == 1250 && mod$.rocBayesBootstrapChunkSize(3e7, 1) == 1 &&
        mod$.rocBayesBootstrapChunkSize(72, 41) == floor(2.5e7 / 113), "chunk size Bc = max(1, floor(2.5e7 / (n + m)))")

# ======================================================================== 6. ties against ROCnReg
section("6. Ties: ROCnReg's draw minus the module's = (1/2) sum p q [x = y]")
for (nm in c("aSAH.s100b", "aSAH.wfns", "hanleyMcNeil.rating")) {
  s <- sets[[nm]]; x <- s$v[s$case]; y <- s$v[!s$case]; B <- 2000
  df <- data.frame(marker = s$v, group = ifelse(s$case, "d", "h"))
  set.seed(6); fit <- pooledROC.BB(marker = "marker", group = "group", tag.h = "h", data = df, B = B)
  set.seed(6); a <- moduleMarker(x, y, "higher", B)
  rd <- rocnregDraws(fit, y, x)
  E <- outer(x, y, "==") * 1
  half <- vapply(seq_len(B), function(b) 0.5 * sum(E * outer(fit$weights$d[, b], fit$weights$h[, b])), numeric(1))
  check(max(abs(rd - a$draws - half)) < 1e-12, paste("ROCnReg - module = half the tied weight,", nm), sprintf("%.2e", max(abs(rd - a$draws - half))))
}

# ======================================================================== 7. weights
section("7. Weights: sums 1 in every draw; m != n in the SD checks; tied data in the mean checks")
set.seed(12)
w <- mod$.rocBayesBootstrapWeights(7, 3, 5000)
check(max(abs(colSums(w$q) - 1)) < 1e-12 && max(abs(colSums(w$p) - 1)) < 1e-12 && nrow(w$q) == 7 && nrow(w$p) == 3,
      "sum q = 1 (7 controls) and sum p = 1 (3 cases) in each of 5,000 draws")

# ======================================================================== 8. weighted proportion at a threshold
section("8. Weighted proportion at a fixed threshold: Beta(TP, FN) by Dirichlet aggregation")
x <- asah$s100b[poor]; y <- asah$s100b[!poor]; t <- 0.205
tp <- sum(x > t); fn <- sum(x <= t); B <- 1e5
set.seed(13)
tpr <- unlist(mod$.rocBayesBootstrapLoop(length(y), length(x), B, function(q, p) {
  vapply(seq_len(ncol(p)), function(b) {
    pts <- mod$.rocBayesBootstrapRocPoints(x, y, p[, b], q[, b])
    pts$tpr[which.min(abs(pts$threshold - t))]
  }, numeric(1))
}))
pts <- mod$.rocBayesBootstrapRocPoints(x, y, rep(1 / length(x), length(x)), rep(1 / length(y), length(y)))
check(min(abs(pts$threshold - t)) < 1e-12, "0.205 is a threshold of s100b (a midpoint)")
ok <- all(vapply(c(0.025, 0.25, 0.5, 0.75, 0.975), function(al) {
  abs(pbeta(quantile(tpr, al, type = 7, names = FALSE), tp, fn) - al) <= 4 * sqrt(al * (1 - al) / B)
}, logical(1)))
check(ok, sprintf("case weight above s100b 0.205 is Beta(%d, %d) (10^5 draws)", tp, fn))

# ======================================================================== 9. paired difference: mean, SD
section("9. Paired difference: mean by delong.R, SD by the closed form with L, cross term two ways, brute force")
pairModule <- function(x1, x2, y1, y2, direction = "higher", fenwick = NA) {
  o1 <- mod$.rocBayesOrient(x1, y1, direction); o2 <- mod$.rocBayesOrient(x2, y2, direction)
  k1 <- mod$.rocBayesComparisonKernel(o1$cases, o1$controls); k2 <- mod$.rocBayesComparisonKernel(o2$cases, o2$controls)
  dom <- if (is.na(fenwick)) mod$.rocBayesDominance(o1$cases, o2$cases, o1$controls, o2$controls)
         else if (fenwick) mod$.rocBayesDominanceFenwick(o1$cases, o2$cases, o1$controls, o2$controls)
         else mod$.rocBayesDominanceBlocks(o1$cases, o2$cases, o1$controls, o2$controls)
  mod$.rocBayesPairExact(k1, k2, dom)
}
# The closed form with L, written out over the m x n matrix L.
pairClosed <- function(L) {
  m <- nrow(L); n <- ncol(L); A <- mean(L); V10 <- rowMeans(L); V01 <- colMeans(L)
  (n * mean((V10 - A)^2) + m * mean((V01 - A)^2) + mean(L^2) - A^2) / ((m + 1) * (n + 1))
}
pairBrute <- function(L) {
  m <- nrow(L); n <- ncol(L); e2 <- 0
  for (i in 1:m) for (j in 1:n) for (k in 1:m) for (l in 1:n)
    e2 <- e2 + (1 + (i == k)) / (m * (m + 1)) * (1 + (j == l)) / (n * (n + 1)) * L[i, j] * L[k, l]
  e2 - mean(L)^2
}
for (pr in list(c("s100b", "ndka"), c("s100b", "wfns"), c("ndka", "wfns"), c("wfns", "age"))) for (direction in c("higher", "lower")) {
  v1 <- asah[[pr[1]]]; v2 <- asah[[pr[2]]]
  x1 <- v1[poor]; y1 <- v1[!poor]; x2 <- v2[poor]; y2 <- v2[!poor]
  L <- kernelDir(x1, y1, direction) - kernelDir(x2, y2, direction)
  sgn <- if (direction == "higher") 1 else -1
  dl <- dlPaired(sgn * v1, sgn * v2, poor)
  pa <- pairModule(x1, x2, y1, y2, direction, fenwick = FALSE); pb <- pairModule(x1, x2, y1, y2, direction, fenwick = TRUE)
  cross <- sum(kernelDir(x1, y1, direction) * kernelDir(x2, y2, direction))
  check(relDiff(pa$mean, dl[["difference"]]) < 1e-12 && relDiff(pa$sd^2, pairClosed(L)) < 1e-12 &&
          relDiff(pa$cross, cross) < 1e-12 && relDiff(pb$cross, cross) < 1e-12 && pa$nPositive == sum(L > 0) &&
          pa$nNegative == sum(L < 0) && pb$nPositive == sum(L > 0),
        sprintf("pair %s - %s, %s: mean = delong.R, SD = closed form with L, cross term = double sum (blocks and Fenwick)", pr[1], pr[2], direction),
        sprintf("mean %.6f, SD %.6f", pa$mean, pa$sd))
}
set.seed(14)
nPB <- 0
for (it in 1:40) {
  m <- sample(1:6, 1); n <- sample(setdiff(1:6, m), 1)
  x1 <- sample(0:3, m, TRUE); y1 <- sample(0:3, n, TRUE); x2 <- sample(0:2, m, TRUE); y2 <- sample(0:2, n, TRUE)
  L <- bbKernel(x1, y1) - bbKernel(x2, y2)
  pa <- pairModule(x1, x2, y1, y2, fenwick = FALSE); pb <- pairModule(x1, x2, y1, y2, fenwick = TRUE)
  vb <- pairBrute(L)
  ok <- abs(pa$sd^2 - max(vb, 0)) < 1e-13 && abs(pb$sd^2 - max(vb, 0)) < 1e-13 && abs(pa$mean - mean(L)) < 1e-14
  if (!ok) check(FALSE, sprintf("paired brute force m = %d n = %d", m, n))
  nPB <- nPB + 1
}
check(TRUE, sprintf("paired SD = brute force on %d small tied data sets (m != n); a failure prints above", nPB))
# The Fenwick sweep against the double sum where the module would use it (m n > 10^7), on a subsample check of
# the counts: 4,000 x 3,000 with ties.
set.seed(15)
x1 <- sample(1:50, 4000, TRUE); y1 <- sample(1:50, 3000, TRUE); x2 <- round(x1 + rnorm(4000, 0, 5)); y2 <- round(y1 + rnorm(3000, 0, 5))
f <- mod$.rocBayesDominanceFenwick(x1, x2, y1, y2); b <- mod$.rocBayesDominanceBlocks(x1, x2, y1, y2)
check(all(f == b), "Fenwick counts = block counts, 4,000 x 3,000 with ties (1.2e7 pairs)")
tf <- system.time(mod$.rocBayesDominanceFenwick(rnorm(5e4), rnorm(5e4), rnorm(5e4), rnorm(5e4)))[["elapsed"]]
cat(sprintf("Fenwick sweep, 50,000 cases and 50,000 controls: %.1f s\n", tf))
put("fenwick.seconds.n1e5", tf, "timing")

# ======================================================================== 10. paired draws, interval, P(D > 0)
section("10. Paired difference: shared-weight draws re-implemented, exact cases, 10^6 rgamma draws")
pairDrawsRef <- function(xs, ys, B) {
  # xs, ys: lists of case and control values of each marker on the same rows; one weight set per draw.
  Ks <- mapply(bbKernel, xs, ys, SIMPLIFY = FALSE); m <- length(xs[[1]]); n <- length(ys[[1]])
  out <- matrix(0, length(Ks), B)
  for (b in seq_len(B)) {
    q <- rexp(n); q <- q / sum(q); p <- rexp(m); p <- p / sum(p); W <- outer(p, q)
    out[, b] <- vapply(Ks, function(K) sum(K * W), numeric(1))
  }
  out
}
mk <- c("s100b", "ndka", "wfns")
B <- 4000
set.seed(1)
modDraws <- mod$.rocBayesComparisonDraws(lapply(setNames(mk, mk), function(k) asah[[k]]), poor, mk, "higher", B)
set.seed(1)
refDraws <- pairDrawsRef(lapply(mk, function(k) asah[[k]][poor]), lapply(mk, function(k) asah[[k]][!poor]), B)
for (i in 1:2) for (j in (i + 1):3) {
  res <- mod$.rocBayesComparisonPair(modDraws, mk[i], mk[j])
  Dref <- refDraws[i, ] - refDraws[j, ]
  okLim <- all(vapply(levels, function(l) {
    ia <- mod$.rocBayesBootstrapInterval(res$D, l)
    max(abs(c(ia$lower, ia$upper) - quantile(Dref, c((1 - l) / 2, (1 + l) / 2), type = 7, names = FALSE))) < 1e-12
  }, logical(1)))
  check(max(abs(res$D - Dref)) < 1e-12 && okLim && mean(res$D > 0) == mean(Dref > 0),
        sprintf("D draws, limits and P(D > 0) = shared-weight re-implementation, %s - %s", mk[i], mk[j]),
        sprintf("P = %.4f", mean(res$D > 0)))
}
# exact cases
x <- c(3, 5, 7, 9); y <- c(1, 4, 6, 8, 2)
same <- list(cases = list(x, x * 10), controls = list(y, y * 10))   # identical orders: L = 0
dom <- list(cases = list(x, ifelse(x == 5, 3.5, x)), controls = list(y, y))  # case 5 drops below control 4 on marker 2: L >= 0
exactSet <- function(cs, ct, B = 3000) {
  vals <- list(a = c(cs[[1]], ct[[1]]), b = c(cs[[2]], ct[[2]])); isC <- c(rep(TRUE, length(cs[[1]])), rep(FALSE, length(ct[[1]])))
  set.seed(2); dr <- mod$.rocBayesComparisonDraws(vals, isC, c("a", "b"), "higher", B)
  mod$.rocBayesComparisonPair(dr, "a", "b")
}
r1 <- exactSet(same$cases, same$controls)
check(r1$same && all(r1$D == 0) && r1$pExact == 0 && r1$sd == 0 && r1$mean == 0, "identical orders: D = 0 in every draw, P = 0, SD 0")
r2 <- exactSet(dom$cases, dom$controls)
L2 <- bbKernel(dom$cases[[1]], dom$controls[[1]]) - bbKernel(dom$cases[[2]], dom$controls[[2]])
check(all(L2 >= 0) && any(L2 > 0) && identical(r2$pExact, 1) && all(r2$D > 0), "every L >= 0, one > 0: P = 1, every D_b > 0")
r3 <- exactSet(rev(dom$cases), rev(dom$controls))
check(identical(r3$pExact, 0) && all(r3$D < 0), "every L <= 0, one < 0: P = 0, every D_b < 0")
# 10^6 independent rgamma draws (L'Ecuyer-CMRG) for P(D > 0)
RNGkind("L'Ecuyer-CMRG"); set.seed(20261205)
Bbig <- 1e6
Ks <- lapply(mk, function(k) bbKernel(asah[[k]][poor], asah[[k]][!poor]))
m <- sum(poor); n <- sum(!poor); big <- matrix(0, 3, 0)
for (ch in 1:10) {
  P <- matrix(rgamma(1e5 * m, 1), 1e5, m); P <- P / rowSums(P); Q <- matrix(rgamma(1e5 * n, 1), 1e5, n); Q <- Q / rowSums(Q)
  big <- cbind(big, t(vapply(Ks, function(K) rowSums((P %*% K) * Q), numeric(1e5))))
}
RNGkind("default", "default", "default")
for (i in 1:2) for (j in (i + 1):3) {
  res <- mod$.rocBayesComparisonPair(modDraws, mk[i], mk[j])
  p <- mean(res$D > 0); pb <- mean(big[i, ] - big[j, ] > 0)
  se <- sqrt(pb * (1 - pb) * (1 / B + 1 / Bbig))
  check(abs(p - pb) <= 4 * se, sprintf("P(D > 0) against 10^6 rgamma draws, %s - %s", mk[i], mk[j]), sprintf("%.4f / %.4f (SE %.4f)", p, pb, se))
}

# ======================================================================== 11. Monte Carlo error and digits
section(sprintf("11. MCSE estimates and digits: %d runs, aSAH s100b and ndka, samples 500 (B = 2,000)", mcseRuns))
B <- 2000
cells <- list()
x1 <- asah$s100b[poor]; y1 <- asah$s100b[!poor]; x2 <- asah$ndka[poor]; y2 <- asah$ndka[!poor]
# The value at 10^6 draws of each cell, as the limit to compare with.
set.seed(99)
inf1 <- moduleMarker(x1, y1, "higher", 1e6)$draws; inf2 <- moduleMarker(x2, y2, "higher", 1e6)$draws
set.seed(98)
infC <- mod$.rocBayesComparisonDraws(list(s100b = asah$s100b, ndka = asah$ndka), poor, c("s100b", "ndka"), "higher", 1e6)
infD <- mod$.rocBayesComparisonPair(infC, "s100b", "ndka")$D
truth <- c(s100b.lower = quantile(inf1, 0.025, type = 7, names = FALSE), s100b.upper = quantile(inf1, 0.975, type = 7, names = FALSE),
           ndka.lower = quantile(inf2, 0.025, type = 7, names = FALSE), ndka.upper = quantile(inf2, 0.975, type = 7, names = FALSE),
           pair.lower = quantile(infD, 0.025, type = 7, names = FALSE), pair.upper = quantile(infD, 0.975, type = 7, names = FALSE),
           pair.p = mean(infD > 0))
runs <- t(vapply(seq_len(mcseRuns), function(r) {
  set.seed(100000 + r)
  a1 <- moduleMarker(x1, y1, "higher", B); a2 <- moduleMarker(x2, y2, "higher", B)
  dr <- mod$.rocBayesComparisonDraws(list(s100b = asah$s100b, ndka = asah$ndka), poor, c("s100b", "ndka"), "higher", B)
  D <- mod$.rocBayesComparisonPair(dr, "s100b", "ndka")$D
  i1 <- mod$.rocBayesBootstrapInterval(a1$draws, 0.95); i2 <- mod$.rocBayesBootstrapInterval(a2$draws, 0.95)
  iD <- mod$.rocBayesBootstrapInterval(D, 0.95); p <- mean(D > 0)
  c(i1$lower, i1$upper, i2$lower, i2$upper, iD$lower, iD$upper, p,
    i1$mcse, i2$mcse, iD$mcse, sqrt(p * (1 - p) / B))
}, numeric(14)))
nm <- names(truth)
est <- runs[, 1:7]; mcse <- runs[, 8:14]
colnames(est) <- colnames(mcse) <- nm
for (k in seq_along(nm)) {
  rt <- sd(est[, k]) / mean(mcse[, k])
  check(rt >= 0.85 && rt <= 1.15, sprintf("MCSE: SD over runs / mean reported MCSE, %s", nm[k]), sprintf("%.3f", rt))
  put(paste0("mcseRatio.", nm[k]), rt, sprintf("%d runs", mcseRuns))
}
# Digits: the share of shown values that differ from the value at 10^6 draws, against 0.8 tau / u per cell.
digitsOf <- function(t) pmax(0, pmin(3, floor(-log10(2 * t))))
pred <- 0; obs <- 0; varSum <- 0
for (k in seq_along(nm)) {
  d <- digitsOf(mcse[, k]); u <- 10^-d
  pk <- pmin(1, 0.8 * mcse[, k] / u)
  shown <- round(est[, k], d); limit <- round(truth[[k]], d)
  pred <- pred + sum(pk); obs <- obs + sum(abs(shown - limit) > 1e-12); varSum <- varSum + sum(pk * (1 - pk))
}
check(abs(obs - pred) <= 4 * sqrt(varSum), "digits: shown values that differ from the 10^6-draw value, against the prediction 0.8 tau / u summed over cells",
      sprintf("observed %d, predicted %.1f, 4 SE %.1f", obs, pred, 4 * sqrt(varSum)))
put("digits.observed", obs, "count"); put("digits.predicted", pred, "sum of 0.8 tau / u")
# Tail rule: ciLevel 0.999 with samples 250 (B = 1,000): the limits and MCSE are numbers, and the flag is set.
set.seed(1); a <- moduleMarker(x1, y1, "higher", 1000); ia <- mod$.rocBayesBootstrapInterval(a$draws, 0.999)
check(is.finite(ia$lower) && is.finite(ia$upper) && all(is.finite(ia$mcse)) && ia$lowerFew && ia$upperFew,
      "tail rule at 0.999 and B = 1,000: limits and MCSE shown, both flags set")
ia <- mod$.rocBayesBootstrapInterval(a$draws, 0.95)
check(!ia$lowerFew && !ia$upperFew, "tail rule at 0.95 and B = 1,000: no flag (B alpha = 25)")

# ======================================================================== 12. reference values for the tests
section("12. Reference values for tests/testthat/test-rocCurveBayesian-bootstrap.R")
# Computed here without the module: the closed form of bayes-bootstrap.R for the mean and SD, the per-draw
# loops after set.seed(seed) for the limits (the analysis sets the seed again before each marker's draws, and once
# before the comparison's), delong.R for the paired mean, the closed form with L for the paired SD.
ref <- list()
add <- function(id, value) ref[[length(ref) + 1]] <<- data.frame(id = id, value = value)
# The MCSE of a limit of independent draws, as "Monte Carlo error and digits" states it.
mcseRef <- function(d, a) {
  h <- sqrt(a * (1 - a) / length(d))
  diff(quantile(d, c(max(0, a - 1.96 * h), min(1, a + 1.96 * h)), type = 7, names = FALSE)) / (2 * 1.96)
}
asahNa <- asah
asahNa$ndka[1:5] <- NA; asahNa$s100b[6:8] <- NA; asahNa$outcome[9] <- NA
cases <- list(
  list(tag = "default", df = asah, markers = c("s100b", "ndka", "wfns"), direction = "higher", samples = 2500, level = 0.95, seed = 1),
  list(tag = "lower", df = asah, markers = c("s100b", "ndka", "wfns"), direction = "lower", samples = 500, level = 0.9, seed = 3),
  list(tag = "missing", df = asahNa, markers = c("s100b", "ndka", "wfns"), direction = "higher", samples = 250, level = 0.5, seed = 2))
for (cs in cases) {
  df <- cs$df; B <- 4 * cs$samples; al <- c((1 - cs$level) / 2, (1 + cs$level) / 2)
  okY <- !is.na(df$outcome); isC <- df$outcome == "Poor"
  for (k in cs$markers) {
    ok <- okY & !is.na(df[[k]])
    x <- df[[k]][ok & isC]; y <- df[[k]][ok & !isC]
    xx <- if (cs$direction == "higher") x else -x; yy <- if (cs$direction == "higher") y else -y
    mo <- bbMoments(xx, yy)
    set.seed(cs$seed); dr <- perDraw(x, y, B, cs$direction)$draws
    q <- quantile(dr, al, type = 7, names = FALSE)
    add(sprintf("%s.%s.mean", cs$tag, k), mo[["mean"]]); add(sprintf("%s.%s.sd", cs$tag, k), mo[["sd"]])
    add(sprintf("%s.%s.lower", cs$tag, k), q[1]); add(sprintf("%s.%s.upper", cs$tag, k), q[2])
    add(sprintf("%s.%s.lower.mcse", cs$tag, k), mcseRef(dr, al[1])); add(sprintf("%s.%s.upper.mcse", cs$tag, k), mcseRef(dr, al[2]))
  }
  complete <- okY
  for (k in cs$markers) complete <- complete & !is.na(df[[k]])
  sgn <- if (cs$direction == "higher") 1 else -1
  xsL <- lapply(cs$markers, function(k) sgn * df[[k]][complete & isC]); ysL <- lapply(cs$markers, function(k) sgn * df[[k]][complete & !isC])
  set.seed(cs$seed); pd <- pairDrawsRef(xsL, ysL, B)
  add(sprintf("%s.n", cs$tag), sum(complete))
  for (i in 1:2) for (j in (i + 1):3) {
    L <- bbKernel(xsL[[i]], ysL[[i]]) - bbKernel(xsL[[j]], ysL[[j]])
    D <- pd[i, ] - pd[j, ]
    dl <- dlPaired(sgn * df[[cs$markers[i]]][complete], sgn * df[[cs$markers[j]]][complete], isC[complete])
    tag <- sprintf("%s.%s_vs_%s", cs$tag, cs$markers[i], cs$markers[j])
    add(paste0(tag, ".mean"), dl[["difference"]]); add(paste0(tag, ".sd"), sqrt(pairClosed(L)))
    q <- quantile(D, al, type = 7, names = FALSE)
    add(paste0(tag, ".lower"), q[1]); add(paste0(tag, ".upper"), q[2]); add(paste0(tag, ".p"), mean(D > 0))
    add(paste0(tag, ".lower.mcse"), mcseRef(D, al[1])); add(paste0(tag, ".upper.mcse"), mcseRef(D, al[2]))
    add(paste0(tag, ".p.mcse"), sqrt(mean(D > 0) * (1 - mean(D > 0)) / B))
  }
}
ref <- do.call(rbind, ref)
write.csv(ref, file.path(tdir, "bayes-bootstrap-reference.csv"), row.names = FALSE)
cat(sprintf("%d reference values written to %s\n", nrow(ref), file.path(tdir, "bayes-bootstrap-reference.csv")))

vals <- do.call(rbind, values)
write.csv(vals, file.path(outDir, "bayes-bootstrap-module-values.csv"), row.names = FALSE)
cat(sprintf("\n%d gates passed, %d failed, %.0f s\n", nPass, nFail, (proc.time() - t0)[["elapsed"]]))
if (nFail > 0) stop(nFail, " gate(s) failed")
