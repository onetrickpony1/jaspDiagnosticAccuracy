# Hardening (roadmap 0.2.0): the separated tail and heavy ties. Runs the module's samplers with the extra move off
# (move = "none") and on (move = "interweave", .rocBayesInterweaveStep), against the exact references in
# tests/testthat (bayes-reference.csv from bayes-exact.R; bayes-binormal-model-reference.csv from the quadrature).
# Since decision S1 the module's default is move = "auto": the move runs exactly under perfect separation, so on the
# separated data sets "auto" gives the draws of "interweave" and on the others those of "none".
#
# Rows (SEPTAIL_ROWS, comma separated):
#   main      main model, H1 and H+: n20.separated, n20.tiedSeparated, n20split.separated, n2.caseAbove; quantiles of delta
#             at 2.5%, 50%, 97.5% against the exact ones, z = (estimate - exact) / linearised MCSE; RMS of z, share within
#             4 MCSE, the tail-rule flag, and the ESS of the tail indicators of delta_s
#   binormal  binormal model, sep10x10: the quadrature gate of bayes-binormal-model.R (seeds 1000 + 1..20) and more seeds
#   ordinary  ESS per second of the tail indicators of delta_s (and of t for the binormal model) on ordinary data
#   sbc       SBC of delta on the separated replications of bayes-phase2.R part "sbc" (same settings, seeds and data;
#             stopping rule of that part), move as SEPTAIL_MOVE (default "auto", the module's default)
#   ties      the convergence and tail-rule notes of both models at the default samples on heavily tied data; the
#             binormal model with the extended run of decision T1 (whether it was extended is the note's condition
#             after the default run, for data it does not skip). SEPTAIL_TIES_K limits the K values (comma separated:
#             2, 3, 5, 10, 0 continuous, -1 and -2 point masses of 80% and 95%); SEPTAIL_TIES_MAIN=0 skips the main model
#
# Usage (Flatpak R, module installed in <module library>):
#   SEPTAIL_ROWS=main,binormal Rscript dev/validation/bayes-separated-tail.R <module library> <out folder> [workers] [seeds]

args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(args[1], "/app/Modules/module_libs/jaspAudit", .libPaths()))
outDir <- args[2]
workers <- if (length(args) > 2) as.integer(args[3]) else 2L
nSeeds <- if (length(args) > 3) as.integer(args[4]) else 100L
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
ns <- asNamespace("jaspDiagnosticAccuracy")
rows <- strsplit(Sys.getenv("SEPTAIL_ROWS", "main,binormal"), ",")[[1]]
par <- function(X, FUN) {
  res <- parallel::mclapply(X, FUN, mc.cores = workers, mc.preschedule = FALSE)
  bad <- vapply(res, inherits, logical(1), what = "try-error")
  if (any(bad)) stop(as.character(res[[which(bad)[1]]]))
  res
}
indicatorEss <- function(x, chain, p) {
  q <- stats::quantile(x, p, names = FALSE)
  ns$.rocBayesEssBasic(ns$.rocBayesDrawsMatrix((x <= q) * 1, chain))
}
summ <- function(x, key) {
  x$z <- (x$estimate - x$exact) / x$mcse
  f <- stats::as.formula(paste("z ~", paste(key, collapse = " + ")))
  a <- stats::aggregate(f, x, function(z) c(rms = sqrt(mean(z^2)), within4 = mean(abs(z) < 4), meanZ = mean(z), n = length(z)))
  do.call(data.frame, a)
}
tt <- "tests/testthat"
ref <- utils::read.csv(file.path(tt, "bayes-reference.csv"))
refv <- stats::setNames(ref$value, ref$id)
readSet <- function(file, col) {
  d <- utils::read.csv(file.path(tt, file))
  list(cases = d[[col]][d$outcome == "positive"], controls = d[[col]][d$outcome == "negative"])
}
moves <- c("none", "interweave")

if ("main" %in% rows) {
  sets <- list(n20.separated = readSet("bayes-n20.csv", "separated"), n20.tiedSeparated = readSet("bayes-n20.csv", "tiedSeparated"),
               n20split.separated = readSet("bayes-n20split.csv", "separated"), n2.caseAbove = readSet("bayes-n2.csv", "caseAbove"))
  jobs <- expand.grid(set = names(sets), seed = seq_len(nSeeds), move = moves, stringsAsFactors = FALSE)
  res <- do.call(rbind, par(seq_len(nrow(jobs)), function(i) {
    j <- jobs[i, ]; d <- sets[[j$set]]
    set.seed(1000 + j$seed)
    tm <- system.time(fit <- ns$.rocBayesSampler(d$cases, d$controls, 0.707, 2500, move = j$move))[["elapsed"]]
    do.call(rbind, lapply(c("twoSided", "greater"), function(alt) {
      post <- ns$.rocBayesPosteriorSummary(fit, alt, 0.95)
      q <- post$deltaQuantiles
      lv <- c(0.5, 0.025, 0.975)
      mcse <- vapply(1:3, function(k) ns$.rocBayesQuantileMcse(q[[k]], lv[k], fit$M, fit$V, fit$chain, alt), 0)
      data.frame(set = j$set, move = j$move, seed = j$seed, alt = alt, level = lv, estimate = unname(q), mcse = mcse,
                 exact = unname(refv[sprintf("%s.%s.q%s", j$set, if (alt == "twoSided") "two" else "plus", c("0.5", "0.025", "0.975"))]),
                 flagged = c(post$sideShort, post$lowerFew, post$upperFew), time = tm,
                 essTailLo = indicatorEss(fit$delta, fit$chain, 0.025), essTailUp = indicatorEss(fit$delta, fit$chain, 0.975))
    }))
  }))
  res <- res[!is.na(res$exact), ]
  utils::write.csv(res, file.path(outDir, "septail-main.csv"), row.names = FALSE)
  print(summ(res, c("set", "alt", "level", "move")), digits = 3, row.names = FALSE)
  res$z <- (res$estimate - res$exact) / res$mcse
  print(stats::aggregate(cbind(flagged, offUnflagged = abs(z) > 4 & !flagged) ~ set + alt + level + move, res, mean), row.names = FALSE)
}

if ("binormal" %in% rows) {
  bref <- utils::read.csv(file.path(tt, "bayes-binormal-model-reference.csv"))
  bref <- bref[bref$data == "sep10x10", ]
  lv <- c(0.025, 0.5, 0.975)
  jobs <- expand.grid(seed = seq_len(nSeeds), move = moves, stringsAsFactors = FALSE)
  res <- do.call(rbind, par(seq_len(nrow(jobs)), function(i) {
    set.seed(1000 + jobs$seed[i])
    tm <- system.time(fit <- ns$.rocBayesBinormalSampler(11:20, 1:10, 0.707, 2500, move = jobs$move[i]))[["elapsed"]]
    fit$separation <- "upper"; fit$twoValues <- FALSE
    s <- ns$.rocBayesBinormalSlopeSummary(fit, 0.95)
    qd <- stats::quantile(fit$delta, lv, type = 7, names = FALSE)
    md <- vapply(seq_along(lv), function(k) ns$.rocBayesBinormalQuantileMcse(fit$delta, fit$chain, lv[k], qd[k])$mcse, 0)
    data.frame(move = jobs$move[i], seed = jobs$seed[i], quantity = rep(c("b", "delta"), each = 3), level = rep(lv, 2),
               estimate = c(s$lower, s$median, s$upper, qd), mcse = c(s$mcse[["lower"]], s$mcse[["median"]], s$mcse[["upper"]], md),
               exact = c(bref$exact[bref$quantity == "b"], bref$exact[bref$quantity == "delta"]), time = tm,
               essTailT = min(indicatorEss(fit$t, fit$chain, 0.025), indicatorEss(fit$t, fit$chain, 0.975)),
               essTailDelta = min(indicatorEss(fit$delta, fit$chain, 0.025), indicatorEss(fit$delta, fit$chain, 0.975)))
  }))
  utils::write.csv(res, file.path(outDir, "septail-binormal.csv"), row.names = FALSE)
  for (mv in moves) {
    y <- res[res$move == mv & res$seed <= 20, ]
    y$z <- (y$estimate - y$exact) / y$mcse
    r <- stats::aggregate(z ~ quantity + level, y, function(z) sqrt(mean(z^2)))
    cat(sprintf("quadrature gate, sep10x10, move %s, seeds 1-20: %d of %d within 4 MCSE; RMS %s; all in [0.52, 1.54]: %s\n", mv,
                sum(abs(y$z) < 4), nrow(y), paste(sprintf("%s %.3g: %.3f", r$quantity, r$level, r$z), collapse = ", "),
                all(r$z >= 0.52 & r$z <= 1.54)))
  }
  print(summ(res, c("quantity", "level", "move")), digits = 3, row.names = FALSE)
}

if ("ordinary" %in% rows) {
  genBinormal <- function(m, n, auc, b) {
    a <- stats::qnorm(auc) * sqrt(1 + b^2)
    list(cases = stats::rnorm(m, a / b, 1 / b), controls = stats::rnorm(n))
  }
  set.seed(2026)
  sets <- list(n200 = genBinormal(100, 100, 0.9, 0.5), n2000 = genBinormal(1000, 1000, 0.8, 0.7), s10x40 = genBinormal(10, 40, 0.9, 0.5),
               n200eq = genBinormal(100, 100, 0.75, 1), one200 = list(cases = 190.5, controls = 1:200),
               binary40 = list(cases = c(rep(1, 30), rep(0, 10)), controls = c(rep(1, 10), rep(0, 30))),
               sep10x10 = list(cases = 11:20, controls = 1:10))
  jobs <- expand.grid(set = names(sets), model = c("main", "binormal"), move = moves, seed = seq_len(min(nSeeds, 5L)), stringsAsFactors = FALSE)
  res <- do.call(rbind, par(seq_len(nrow(jobs)), function(i) {
    j <- jobs[i, ]; d <- sets[[j$set]]
    set.seed(100 + j$seed)
    sampler <- if (j$model == "main") ns$.rocBayesSampler else ns$.rocBayesBinormalSampler
    tm <- system.time(fit <- sampler(d$cases, d$controls, 0.707, 2500, move = j$move))[["elapsed"]]
    data.frame(j, time = tm, essTailDelta = min(indicatorEss(fit$delta, fit$chain, 0.025), indicatorEss(fit$delta, fit$chain, 0.975)),
               essTailT = if (is.null(fit$t)) NA else min(indicatorEss(fit$t, fit$chain, 0.025), indicatorEss(fit$t, fit$chain, 0.975)))
  }))
  utils::write.csv(res, file.path(outDir, "septail-ordinary.csv"), row.names = FALSE)
  a <- stats::aggregate(cbind(time, essTailDelta, essTailT) ~ set + model + move, res, mean, na.action = stats::na.pass)
  a$deltaPerSecond <- a$essTailDelta / a$time
  a$tPerSecond <- a$essTailT / a$time
  print(a[order(a$model, a$set, a$move), ], digits = 4, row.names = FALSE)
}

if ("sbc" %in% rows) {
  move <- Sys.getenv("SEPTAIL_MOVE", "auto")
  L <- 99L
  settings <- expand.grid(mn = c("10,10", "5,30", "30,30"), ties = c(FALSE, TRUE), r = c(0.707, 1), stringsAsFactors = FALSE)
  jobs <- expand.grid(rep = seq_len(1000L), setting = seq_len(nrow(settings)))
  cuts <- stats::qnorm(c(0.2, 0.4, 0.6, 0.8))
  qProbs <- seq(0.05, 0.95, by = 0.05)
  gen <- function(i) {
    st <- settings[jobs$setting[i], ]
    mn <- as.integer(strsplit(st$mn, ",")[[1]])
    set.seed(2026122000 + 10000 * jobs$setting[i] + jobs$rep[i])
    repeat {
      delta <- stats::rcauchy(1, 0, st$r)
      zc <- stats::rnorm(mn[1], delta / 2); zn <- stats::rnorm(mn[2], -delta / 2)
      if (st$ties) { zc <- findInterval(zc, cuts); zn <- findInterval(zn, cuts) }
      if (is.null(ns$.rocBayesProblem(zc, zn))) break
    }
    list(zc = zc, zn = zn, delta = delta, r = st$r, seedState = .Random.seed)
  }
  sep <- which(vapply(seq_len(nrow(jobs)), function(i) { g <- gen(i); ns$.rocBayesSeparation(g$zc, g$zn) != "none" }, TRUE))
  res <- do.call(rbind, par(sep, function(i) {
    g <- gen(i)
    assign(".Random.seed", g$seedState, envir = globalenv())
    perChain <- 250L
    repeat {
      model <- ns$.rocBayesSampler(g$zc, g$zn, g$r, perChain, move = move)
      dm <- ns$.rocBayesDrawsMatrix(model$delta, model$chain)
      ess <- suppressWarnings(min(posterior::ess_quantile(dm, qProbs)))
      if ((!is.na(ess) && ess >= L) || perChain >= 250L * 64L) break
      perChain <- perChain * 2L
    }
    thin <- model$delta[floor(seq_len(L) * length(model$delta) / L)]
    c(i = i, rank = sum(thin < g$delta), perChain = perChain, ess = ess, setting = jobs$setting[i])
  }))
  utils::write.csv(res, file.path(outDir, sprintf("septail-sbc-%s.csv", move)), row.names = FALSE)
  ecdfGamma <- function(rk, nR) {
    cnt <- vapply(0:(L - 1), function(j) sum(rk <= j), numeric(1))
    p <- (1:L) / (L + 1)
    min(2 * pmin(stats::pbinom(cnt, nR, p), 1 - stats::pbinom(cnt - 1, nR, p)))
  }
  rk <- res[, "rank"]; nR <- length(rk)
  set.seed(2026122099)
  null <- vapply(1:20000, function(b) ecdfGamma(sample.int(L + 1, nR, TRUE) - 1L, nR), numeric(1))
  bins <- tabulate(rk %/% 10 + 1, 10)
  cat(sprintf("SBC, separated replications, move %s: %d fits; bins %s; chi-square p %.4g; ECDF p %.4g; end bins over bins 2 to 9 %.3f; ranks 0 or 99: %d (expected %.1f); extended %d; at the cap with ESS < 99: %d\n",
              move, nR, paste(bins, collapse = " "), stats::chisq.test(bins)$p.value, mean(null <= ecdfGamma(rk, nR)),
              mean(bins[c(1, 10)]) / mean(bins[2:9]), sum(rk == 0 | rk == 99), nR * 2 / 100, sum(res[, "perChain"] > 250),
              sum(res[, "perChain"] >= 16000 & res[, "ess"] < 99)))
}

if ("ties" %in% rows) {
  sizes <- list(c(20, 20), c(100, 100), c(40, 160), c(500, 500))
  aucs <- c(0.5, 0.75, 0.9)
  samples <- as.integer(Sys.getenv("SEPTAIL_SAMPLES", "2500"))
  # K = number of equal-frequency categories of the pooled latent data; 0 = continuous; -1 and -2: the lowest 80% or
  # 95% of the pooled values set to one value (a point mass), the rest continuous.
  Ks <- as.numeric(strsplit(Sys.getenv("SEPTAIL_TIES_K", "2,3,5,10,0,-1,-2"), ",")[[1]])
  withMain <- Sys.getenv("SEPTAIL_TIES_MAIN", "1") != "0"
  jobs <- expand.grid(size = seq_along(sizes), K = Ks, auc = aucs, rep = seq_len(min(nSeeds, 6L)))
  res <- do.call(rbind, par(seq_len(nrow(jobs)), function(i) {
    j <- jobs[i, ]; st <- sizes[[j$size]]
    set.seed(1e5 + 1e4 * j$size + 1e3 * (j$K + 3) + 100 * match(j$auc, aucs) + j$rep)
    mu <- sqrt(2) * stats::qnorm(j$auc)
    cases <- stats::rnorm(st[1], mu, 1); controls <- stats::rnorm(st[2]); pooled <- c(cases, controls)
    if (j$K > 0) {
      br <- stats::quantile(pooled, seq_len(j$K - 1) / j$K, names = FALSE)
      cases <- findInterval(cases, br); controls <- findInterval(controls, br)
    } else if (j$K < 0) {
      cut <- stats::quantile(pooled, if (j$K == -1) 0.8 else 0.95, names = FALSE)
      cases[cases < cut] <- 0; controls[controls < cut] <- 0
    }
    if (!is.null(ns$.rocBayesProblem(cases, controls))) return(NULL)
    mainNote <- NA
    if (withMain) {
      set.seed(500 + i)
      fit <- ns$.rocBayesFitModel(cases, controls, "higher", 0.707, samples)
      bf <- ns$.rocBayesBayesFactors(fit)
      post <- ns$.rocBayesPosteriorSummary(fit, "twoSided", 0.95)
      conv <- ns$.rocBayesConvergence(fit, bf, post, "twoSided")
      mainNote <- conv$rhatHigh || post$lowerFew || post$upperFew
    }
    set.seed(500 + i)
    tm <- system.time(bn <- ns$.rocBayesBinormalFitModel(cases, controls, "higher", 0.707, samples))[["elapsed"]]
    sb <- ns$.rocBayesBinormalSlopeSummary(bn, 0.95)
    data.frame(m = st[1], n = st[2], K = j$K, auc = j$auc, distinct = length(unique(c(cases, controls))),
               separated = ns$.rocBayesSeparation(cases, controls) != "none", mainNote = mainNote,
               bnNote = sb$rhatHigh || sb$lowerFew || sb$upperFew, bnRhatNote = sb$rhatHigh,
               extended = isTRUE(bn$extended), factor = bn$samples / samples, heavyTies = isTRUE(bn$heavyTies),
               bEssT = bn$convergence$series["t", "essBulk"], bEssDelta = bn$convergence$series["delta", "essBulk"],
               timeBn = tm)
  }))
  utils::write.csv(res, file.path(outDir, sprintf("septail-ties-%d.csv", samples)), row.names = FALSE)
  ok <- res[!res$separated, ]
  # For data the extension does not skip, "extended" is the binormal note's condition after the default run.
  print(stats::aggregate(cbind(mainNote, extended, bnNote, factor, bEssT, bEssDelta, timeBn) ~ K + m + n, ok, mean,
                         na.action = stats::na.pass), digits = 3, row.names = FALSE)
}
