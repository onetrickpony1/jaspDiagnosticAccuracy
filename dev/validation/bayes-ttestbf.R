# Sanity check, not a gate: the exact rank-based log BF10 beside BayesFactor's two-sample
# t-test Bayes factor (ttestBF, Cauchy prior of the same width on the standardised effect).
# The t-test is the parametric analogue: on normal data the two should be close, and the
# rank likelihood should give a little less evidence. Run after bayes-reference.R, from the
# repository root, in an R that has BayesFactor:
#   Rscript -e 'source("dev/validation/bayes-ttestbf.R")'
suppressMessages(library(BayesFactor))
ref <- read.csv("dev/validation/bayes-reference-values.csv", stringsAsFactors = FALSE)
val <- setNames(ref$value, ref$id)
files <- c("n20", "n20split", "n100", "n100split", "n100r14", "n300", "n300split")
rows <- list()
for (dn in files) {
  df <- read.csv(file.path("tests", "testthat", paste0("bayes-", dn, ".csv")))
  isCase <- df$outcome == "positive"
  for (mk in setdiff(names(df), "outcome")) {
    v <- df[[mk]]
    if (anyDuplicated(v)) next                     # tie-free markers only
    id <- paste(dn, mk, sep = ".")
    tb <- ttestBF(x = v[isCase], y = v[!isCase], rscale = 0.707)
    rows[[length(rows) + 1]] <- data.frame(marker = id, m = sum(isCase), n = sum(!isCase),
      exactLogBF10 = val[[paste0(id, ".logBF10")]], ttestLogBF10 = extractBF(tb, logbf = TRUE)$bf,
      exactMedianDelta = val[[paste0(id, ".two.q0.5")]])
  }
}
out <- do.call(rbind, rows)
out$difference <- out$exactLogBF10 - out$ttestLogBF10
cat("BayesFactor", format(packageVersion("BayesFactor")), "|", R.version.string, "\n")
print(out, row.names = FALSE, digits = 4)
