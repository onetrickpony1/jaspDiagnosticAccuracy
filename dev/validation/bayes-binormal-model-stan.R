# Stan as an independent MCMC beside the quadrature (dev/interface.md, "Assumption checks", "Independent MCMC, small
# cases"; report only). The model is dev/validation/bayes-binormal-model-stan.stan, run by CmdStan's command line
# (dev/validation/bayes-binormal-model-stan.sh); this script writes the data and reads the draws. It runs in the JASP
# Flatpak's R and does not use the module's code: the data sets are rebuilt as quadData() in bayes-binormal-model.R.
#
# Usage (Flatpak R, from the repository root):
#   Rscript dev/validation/bayes-binormal-model-stan.R data <work folder>
#   Rscript dev/validation/bayes-binormal-model-stan.R analyse <work folder> [output csv]
# "data" writes <work folder>/<set>.json for the five tie-free data sets of the quadrature row. "analyse" reads
# <work folder>/<set>-<chain>.csv, computes the 2.5%, 50% and 97.5% quantiles of b and delta with their MCSE
# (posterior::mcse_quantile), and compares them with the quadrature references (bayes-binormal-model-quad.csv) in
# units of the combined MCSE, sqrt(MCSE^2 + q^2) with q the quadrature reference's change between its two grids
# (bayes-binormal-model-quad-precision.csv). Writes dev/validation/bayes-binormal-model-stan.csv.

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
work <- args[2]
r <- 0.707
sets <- c("t10x10", "t5x15", "t15x15", "t2x18", "sep10x10")

genBinormal <- function(m, n, auc, b) {
  a <- stats::qnorm(auc) * sqrt(1 + b^2)
  list(cases = stats::rnorm(m, a / b, 1 / b), controls = stats::rnorm(n))
}

# The same seed and the same order of draws as quadData() in bayes-binormal-model.R.
quadData <- function() {
  set.seed(61)
  list(
    t10x10 = { d <- genBinormal(10, 10, 0.75, 0.7); lapply(d, signif, 6) },
    t5x15 = { d <- genBinormal(5, 15, 0.8, 1.2); lapply(d, signif, 6) },
    t15x15 = { d <- genBinormal(15, 15, 0.7, 0.6); lapply(d, signif, 6) },
    t2x18 = { d <- genBinormal(2, 18, 0.8, 1); lapply(d, signif, 6) },
    sep10x10 = list(cases = 11:20, controls = 1:10))
}

if (mode == "data") {
  dir.create(work, showWarnings = FALSE, recursive = TRUE)
  data <- quadData()
  for (s in sets) {
    d <- data[[s]]
    x <- c(d$cases, d$controls)
    stopifnot(!anyDuplicated(x))
    lab <- c(rep(1L, length(d$cases)), rep(0L, length(d$controls)))[order(x)]
    writeLines(sprintf('{"N": %d, "isCase": [%s], "r": %s}', length(x), paste(lab, collapse = ", "), format(r)),
               file.path(work, paste0(s, ".json")))
    cat(s, ": N =", length(x), "\n")
  }
}

if (mode == "analyse") {
  .libPaths(c("/app/Modules/module_libs/jaspMetaAnalysis", .libPaths()))
  suppressPackageStartupMessages(library(posterior))
  ref <- utils::read.csv("dev/validation/bayes-binormal-model-quad.csv")
  prec <- utils::read.csv("dev/validation/bayes-binormal-model-quad-precision.csv")
  out <- list()
  for (s in sets) {
    files <- sort(list.files(work, pattern = sprintf("^%s-[0-9]+\\.csv$", s), full.names = TRUE))
    if (length(files) == 0) next
    chains <- lapply(files, function(f) utils::read.csv(f, comment.char = "#"))
    diag <- vapply(chains, function(ch) c(divergent = sum(ch$divergent__), treedepthMax = max(ch$treedepth__),
                                          draws = nrow(ch)), numeric(3))
    for (q in c("b", "delta")) {
      x <- do.call(cbind, lapply(chains, function(ch) ch[[q]]))
      for (p in c(0.025, 0.5, 0.975)) {
        est <- stats::quantile(x, p, type = 7, names = FALSE)
        mc <- posterior::mcse_quantile(x, probs = p)
        exact <- ref$exact[ref$data == s & ref$quantity == q & ref$level == p]
        pr <- prec[prec$data == s & prec$quantity == q & prec$level == p, ]
        qerr <- if (nrow(pr) == 1 && "change" %in% names(pr)) abs(pr$change) else 0
        z <- (est - exact) / sqrt(mc^2 + qerr^2)
        out[[length(out) + 1]] <- data.frame(data = s, quantity = q, level = p, stan = est, mcse = unname(mc),
                                             exact = exact, quadChange = qerr, zCombined = unname(z),
                                             essBulk = posterior::ess_bulk(x), essTail = posterior::ess_tail(x),
                                             rhat = posterior::rhat(x), chains = length(chains),
                                             drawsPerChain = diag["draws", 1], divergent = sum(diag["divergent", ]),
                                             treedepthMax = max(diag["treedepthMax", ]))
        cat(sprintf("%-9s %-5s %5.3f: Stan %.5g (MCSE %.2g) exact %.5g, z %+.2f; ESS bulk %.0f tail %.0f, Rhat %.4f, divergent %d\n",
                    s, q, p, est, mc, exact, z, posterior::ess_bulk(x), posterior::ess_tail(x), posterior::rhat(x),
                    as.integer(sum(diag["divergent", ]))))
      }
    }
  }
  utils::write.csv(do.call(rbind, out), if (length(args) > 2) args[3] else "dev/validation/bayes-binormal-model-stan.csv", row.names = FALSE)
}
