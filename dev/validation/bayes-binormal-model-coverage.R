# Coverage at fixed b of the binormal model with unequal variances (dev/interface.md, "Assumption checks (opt-in)",
# "Coverage at fixed b").
#
# Data, as the run of the replaced ROC-GLM slope (its script is not in the repository; the same grid, setting ids and
# seeds, so the data sets are the same; its results are kept for the record in the old... columns of the CSV): controls N(0, 1), cases N(a / b, 1 / b^2), b = 0.5,
# 0.75, 1, 1.5, the binormal AUC 0.6, 0.75 or 0.9; continuous, and cut into 5 categories at the controls' quintiles;
# (m, n) = (10, 10), (30, 30), (10, 40), (50, 200), (100, 100), (300, 300). samples = 500 per chain (S = 2,000), the
# module's sampler, prior width 0.707, vartheta ~ Beta(1, 1) (fixed in the spec before this run).
#
# Per data set: the 95% and 90% intervals and the median of b (type 7 quantiles of b_s), the row's note flags (any of
# separation, two distinct values, tail rule, Rhat); and ordinal::clm(category ~ case, scale = ~ case, link = "probit")
# on the truth-state runs, with the Wald interval exp(-(zeta +- z SE)) for b (NA when clm fails or does not converge).
#
# Phases:
#   gated   the 24 gated settings (continuous, 100:100 and 300:300). Gate (decision Q10, fixed before the run): 95%
#           coverage in [0.918, 0.982] in each setting and in [0.935, 0.965] pooled, at 2,000 replications.
#   small   continuous 10:40, 10:10, 30:30, 50:200 (48 settings), reported beside the old slope (from its cache) on the
#           same data sets; the data sets on which the old slope had no row (separation) are reported separately.
#   cat     the same sizes and the gated sizes cut into 5 categories, reported.
#
# Blocks of 100 replications are cached; a restarted run resumes. Summaries go to
# dev/validation/bayes-binormal-model-coverage-<phase>.csv after each phase.
#
# Usage (Flatpak R): Rscript dev/validation/bayes-binormal-model-coverage.R <module library> <cache folder>
#   <old slope cache folder> [replications] [workers] [phases]

args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(args[1], "/app/Modules/module_libs/jaspMetaAnalysis", "/app/Modules/module_libs/jaspTTests",
            "/app/Modules/module_libs/jaspClassicalTests", .libPaths()))
cacheDir <- args[2]
oldCache <- args[3]
reps <- if (length(args) > 3) as.integer(args[4]) else 2000L
workers <- if (length(args) > 4) as.integer(args[5]) else 4L
phases <- if (length(args) > 5) strsplit(args[6], ",")[[1]] else c("gated", "small", "cat")
dir.create(cacheDir, showWarnings = FALSE, recursive = TRUE)
ns <- asNamespace("jaspDiagnosticAccuracy")
suppressPackageStartupMessages(library(ordinal))
blockSize <- 100L

grid <- expand.grid(b = c(0.5, 0.75, 1, 1.5), auc = c(0.6, 0.75, 0.9),
                    size = c("10:10", "30:30", "10:40", "50:200", "100:100", "300:300"),
                    data = c("continuous", "categories"), stringsAsFactors = FALSE)
grid$id <- seq_len(nrow(grid))
grid$gated <- grid$data == "continuous" & grid$size %in% c("100:100", "300:300")

simulate <- function(setting, rep) {
  mn <- as.integer(strsplit(setting$size, ":")[[1]])
  b <- setting$b
  a <- stats::qnorm(setting$auc) * sqrt(1 + b^2)
  set.seed(1e6 * setting$id + rep)
  cases <- stats::rnorm(mn[1], a / b, 1 / b)
  controls <- stats::rnorm(mn[2])
  if (setting$data == "categories") {
    cuts <- c(-Inf, stats::qnorm(c(0.2, 0.4, 0.6, 0.8)), Inf)
    cases <- findInterval(cases, cuts)
    controls <- findInterval(controls, cuts)
  }
  list(cases = cases, controls = controls)
}

clmFit <- function(cases, controls) {
  x <- c(cases, controls)
  case <- c(rep(1, length(cases)), rep(0, length(controls)))
  o <- order(x)
  # truth-state runs: tied values form one category; runs of equal class in the pooled order otherwise
  xs <- x[o]
  cs <- case[o]
  valueGroup <- cumsum(c(TRUE, xs[-1] != xs[-length(xs)]))
  groupClass <- tapply(cs, valueGroup, function(v) if (all(v == 1)) 1 else if (all(v == 0)) 0 else 2)
  runId <- cumsum(c(TRUE, groupClass[-1] != groupClass[-length(groupClass)] | groupClass[-1] == 2))
  cat <- integer(length(x))
  cat[o] <- runId[valueGroup]
  if (length(unique(cat)) < 3) return(c(lo95 = NA, hi95 = NA, lo90 = NA, hi90 = NA, est = NA))
  df <- data.frame(category = factor(cat, ordered = TRUE), case = case)
  m <- try(suppressWarnings(ordinal::clm(category ~ case, scale = ~ case, data = df, link = "probit")), silent = TRUE)
  if (inherits(m, "try-error") || !isTRUE(m$convergence$code == 0)) return(c(lo95 = NA, hi95 = NA, lo90 = NA, hi90 = NA, est = NA))
  k <- which(names(stats::coef(m)) == "case")
  k <- k[length(k)]
  zeta <- stats::coef(m)[[k]]
  se <- sqrt(diag(stats::vcov(m)))[[k]]
  if (!is.finite(se)) return(c(lo95 = NA, hi95 = NA, lo90 = NA, hi90 = NA, est = exp(-zeta)))
  c(lo95 = exp(-(zeta + 1.959964 * se)), hi95 = exp(-(zeta - 1.959964 * se)),
    lo90 = exp(-(zeta + 1.644854 * se)), hi90 = exp(-(zeta - 1.644854 * se)), est = exp(-zeta))
}

modelOne <- function(setting, rep) {
  d <- simulate(setting, rep)
  if (!is.null(ns$.rocBayesProblem(d$cases, d$controls)))
    return(c(ok = 0, lo95 = NA, hi95 = NA, lo90 = NA, hi90 = NA, med = NA, note = NA, sep = NA,
             clmLo95 = NA, clmHi95 = NA, clmLo90 = NA, clmHi90 = NA, clmEst = NA))
  set.seed(5e6 + 1e6 * setting$id + rep)
  fit <- ns$.rocBayesBinormalFitModel(d$cases, d$controls, "higher", 0.707, 500)
  b <- exp(-fit$t)
  q <- stats::quantile(b, c(0.025, 0.975, 0.05, 0.95, 0.5), type = 7, names = FALSE)
  s <- ns$.rocBayesBinormalSlopeSummary(fit, 0.95)
  note <- s$lowerFew || s$upperFew || s$rhatHigh || s$separation != "none" || s$twoValues
  cl <- clmFit(d$cases, d$controls)
  c(ok = 1, lo95 = q[1], hi95 = q[2], lo90 = q[3], hi90 = q[4], med = q[5], note = note, sep = s$separation != "none",
    clmLo95 = cl[["lo95"]], clmHi95 = cl[["hi95"]], clmLo90 = cl[["lo90"]], clmHi90 = cl[["hi90"]], clmEst = cl[["est"]])
}

t0 <- proc.time()[3]
stamp <- function() sprintf("[%.0f s, %s]", proc.time()[3] - t0, format(Sys.time(), "%H:%M:%S"))

block <- function(setting, from, to) {
  file <- file.path(cacheDir, sprintf("model-s%03d-r%04d-%04d.rds", setting$id, from, to))
  if (file.exists(file))
    return(readRDS(file))
  # Memory guard: MemAvailable at least 3 GB plus 1 GB per worker (waits up to 1 h, then stops).
  for (w in 1:121) {
    avail <- as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", grep("^MemAvailable", readLines("/proc/meminfo"), value = TRUE))) / 1048576
    if (avail >= 3 + workers) break
    if (w == 121) stop("MemAvailable stayed low for 1 h")
    cat(sprintf("waiting: MemAvailable %.1f GB %s\n", avail, stamp()))
    Sys.sleep(30)
  }
  res <- parallel::mclapply(from:to, function(r) modelOne(setting, r), mc.cores = workers, mc.preschedule = TRUE)
  failed <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(failed))
    stop(sprintf("setting %d: %d replications failed: %s", setting$id, sum(failed), as.character(res[[which(failed)[1]]])))
  res <- do.call(rbind, res)
  saveRDS(res, paste0(file, ".tmp"))
  file.rename(paste0(file, ".tmp"), file)
  res
}

runSetting <- function(setting) {
  starts <- seq(1L, reps, by = blockSize)
  do.call(rbind, lapply(starts, function(from) block(setting, from, min(reps, from + blockSize - 1L))))
}

# The old slope's per-replication results (c(empty, lo95, hi95, lo90, hi90, med)), in replication order, or NULL.
oldSlope <- function(setting) {
  files <- list.files(oldCache, pattern = sprintf("^(gated|slope)-s%03d-r", setting$id), full.names = TRUE)
  if (length(files) == 0) return(NULL)
  files <- sort(files)
  x <- do.call(rbind, unlist(lapply(files, readRDS), recursive = FALSE))
  if (nrow(x) < reps) return(NULL)
  x[seq_len(reps), , drop = FALSE]
}

cover <- function(lo, hi, b) mean(lo <= b & b <= hi, na.rm = TRUE)

summarise <- function(setting, res) {
  b <- setting$b
  r <- res[res[, "ok"] == 1, , drop = FALSE]
  old <- oldSlope(setting)
  out <- data.frame(setting[c("data", "size", "auc", "b")], gated = setting$gated, reps = nrow(res), fits = nrow(r),
                    cover95 = cover(r[, "lo95"], r[, "hi95"], b), missLow95 = mean(r[, "hi95"] < b), missHigh95 = mean(r[, "lo95"] > b),
                    cover90 = cover(r[, "lo90"], r[, "hi90"], b), medianBias = stats::median(r[, "med"]) - b,
                    meanLogWidth95 = mean(log(r[, "hi95"]) - log(r[, "lo95"])),
                    exclude1_95 = mean(r[, "lo95"] > 1 | r[, "hi95"] < 1), noteShare = mean(r[, "note"]),
                    clmFits = sum(!is.na(r[, "clmLo95"])), clmCover95 = cover(r[, "clmLo95"], r[, "clmHi95"], b),
                    clmCover90 = cover(r[, "clmLo90"], r[, "clmHi90"], b),
                    clmMedianBias = stats::median(r[, "clmEst"], na.rm = TRUE) - b,
                    clmExclude1_95 = mean(r[, "clmLo95"] > 1 | r[, "clmHi95"] < 1, na.rm = TRUE))
  if (!is.null(old)) {
    okOld <- old[, "empty"] == 0
    out$oldRows <- sum(okOld)
    out$oldCover95 <- cover(old[okOld, "lo95"], old[okOld, "hi95"], b)
    out$oldCover90 <- cover(old[okOld, "lo90"], old[okOld, "hi90"], b)
    out$oldMedianBias <- stats::median(old[okOld, "med"]) - b
    # the model on the same data sets as the old slope's rows, and on the data sets where the old slope had none
    sameRows <- okOld & res[, "ok"] == 1
    noOld <- !okOld & res[, "ok"] == 1
    out$modelCover95OnOldRows <- cover(res[sameRows, "lo95"], res[sameRows, "hi95"], b)
    out$noOldRows <- sum(noOld)
    out$modelCover95NoOldRow <- if (any(noOld)) cover(res[noOld, "lo95"], res[noOld, "hi95"], b) else NA
  }
  out
}

phaseSettings <- function(phase) {
  small <- c("10:40", "10:10", "30:30", "50:200")
  switch(phase,
         gated = grid[grid$gated, ],
         small = { s <- grid[grid$data == "continuous" & grid$size %in% small, ]; s[order(match(s$size, small), s$id), ] },
         cat = { s <- grid[grid$data == "categories", ]; s[order(match(s$size, c(small, "100:100", "300:300")), s$id), ] })
}

status <- 0L
for (phase in phases) {
  settings <- phaseSettings(phase)
  rows <- list()
  for (i in seq_len(nrow(settings))) {
    setting <- settings[i, ]
    row <- summarise(setting, runSetting(setting))
    rows[[i]] <- row
    cat(sprintf("%s %-10s %-7s AUC %.2f b %.2f: cover95 %.4f (low %.4f high %.4f) cover90 %.4f bias %+.4f logwidth %.3f excl1 %.3f notes %.3f | clm %d cover95 %.4f | old %s %s\n",
                phase, row$data, row$size, row$auc, row$b, row$cover95, row$missLow95, row$missHigh95, row$cover90,
                row$medianBias, row$meanLogWidth95, row$exclude1_95, row$noteShare, row$clmFits, row$clmCover95,
                if (is.null(row$oldCover95)) "none" else sprintf("rows %d cover95 %.4f bias %+.4f; model on old rows %.4f, no-old-row %d cover95 %s",
                                                                  row$oldRows, row$oldCover95, row$oldMedianBias, row$modelCover95OnOldRows,
                                                                  row$noOldRows, format(round(row$modelCover95NoOldRow, 4))),
                stamp()))
  }
  tab <- do.call(rbind, lapply(rows, function(r) { r[setdiff(names(rows[[which.max(lengths(rows))]]), names(r))] <- NA; r }))
  utils::write.csv(tab, sprintf("dev/validation/bayes-binormal-model-coverage-%s.csv", phase), row.names = FALSE)
  if (phase == "gated") {
    pooled <- mean(tab$cover95)
    each <- tab$cover95 >= 0.918 & tab$cover95 <= 0.982
    cat(sprintf("GATE (%d replications): settings in [0.918, 0.982]: %d of %d; pooled %.4f in [0.935, 0.965]: %s\n",
                reps, sum(each), length(each), pooled, pooled >= 0.935 && pooled <= 0.965))
    if (reps == 2000) {
      if (all(each) && pooled >= 0.935 && pooled <= 0.965) cat("GATE PASSED\n") else { cat("GATE FAILED\n"); status <- 1L }
    } else cat("GATE NOT APPLIED (needs 2,000 replications)\n")
  }
}
cat("DONE", stamp(), "\n")
quit(status = status)
