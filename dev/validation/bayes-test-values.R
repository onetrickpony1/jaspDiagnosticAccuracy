# The reference values that the unit tests use, copied from bayes-reference-values.csv and
# bayes-robustness-curves.csv into tests/testthat/bayes-reference.csv, so that the tests
# (test-rocCurveBayesian-reference.R) read nothing in dev/. Base R only. bayes-reference.R
# runs it after it writes its values; it can also be run on its own from the repository root:
#   Rscript --vanilla dev/validation/bayes-test-values.R
# It only selects values: every number is the one in the two files.
btvIn <- if (exists("btvIn")) btvIn else file.path("dev", "validation")
btvOut <- if (exists("btvOut")) btvOut else file.path("tests", "testthat")
local({
  ref <- read.csv(file.path(btvIn, "bayes-reference-values.csv"), stringsAsFactors = FALSE)
  curves <- read.csv(file.path(btvIn, "bayes-robustness-curves.csv"), stringsAsFactors = FALSE)
  markers <- c("n2.caseAbove", "m1.case15", "n20.bfMin", "n20.bf10", "n20.bf1000", "n20.separated",
               "n20.tie5bf10", "n20.tiedSeparated", "n20split.bf3", "n20split.separated", "n100.bfMin",
               "n100.bf1", "n100.bf10", "n100.bf1000", "n100.bf1e6", "n100.tie5bf1000", "n100split.bf10",
               "n100r14.bf10", "n100r14.bf1000", "n300.bf10", "n300.bf1e6", "n300.tie5bf1e6", "n300split.bf10",
               "hanleyMcNeil.rating")
  hyps <- c("two", "plus", "minus")
  levels <- c("0.025", "0.5", "0.975")
  widths <- c("0.01", "0.1", "0.3", "1", "1.414213562", "2")
  bfs <- c("logBF10", "logBFplus0", "logBFmin0")
  ids <- unlist(lapply(markers, function(mk) c(
    paste(mk, c("nPositive", "nNegative", "nGroups"), sep = "."),
    paste(mk, bfs, sep = "."),
    paste(mk, "quadErr", bfs, sep = "."),
    paste(mk, "quadErr.cdf", hyps, sep = "."),
    as.vector(outer(hyps, levels, function(h, a) sprintf("%s.%s.q%s", mk, h, a))),
    as.vector(outer(hyps, levels, function(h, a) sprintf("%s.%s.dens%s", mk, h, a))),
    as.vector(outer(widths, bfs, function(r, k) sprintf("%s.r%s.%s", mk, r, k))))))
  missing <- setdiff(ids, ref$id)
  if (length(missing)) stop("not in bayes-reference-values.csv: ", paste(head(missing), collapse = ", "))
  out <- ref[match(ids, ref$id), c("id", "value")]
  # five points of each robustness curve on the plot's grid
  rows <- curves[curves$r %in% unique(curves$r)[c(1, 40, 134, 267, 400)], ]
  for (i in seq_len(nrow(rows))) {
    j <- match(rows$r[i], unique(curves$r))
    out <- rbind(out, data.frame(id = sprintf("%s.grid%d.%s", rows$marker[i], j, c("r", bfs)),
                                 value = c(rows$r[i], rows$logBF10[i], rows$logBFplus0[i], rows$logBFmin0[i])))
  }
  write.csv(out, file.path(btvOut, "bayes-reference.csv"), row.names = FALSE)
  cat(sprintf("bayes-test-values.R: %d values written to %s\n", nrow(out), file.path(btvOut, "bayes-reference.csv")))
})
