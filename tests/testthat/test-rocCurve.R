context("ROC Curve")

# Reference values come from dev/validation/reference.R (hand-coded DeLong and confusion counts in base R,
# checked against pROC 1.19.0.1, its own test files, ROCR 1.0-11, Hanley & McNeil (1982) and the SAS
# reproduction of the DeLong et al. (1988) example). See dev/validation/README.md for every source.
# Option, element and column names follow dev/interface.md.
#
# Tests marked "ASSUMPTION" depend on behaviour that dev/interface.md does not fix exactly; the note next
# to each says what is assumed.

# The helpers (rocOptions, getRows, expectCells, ...) and refAuc are in helper-rocCurve.R.

# ---------------------------------------------------------------------------------------------- AUC table

test_that("AUC table matches pROC and the hand-coded DeLong (aSAH, higher values positive)", {
  options <- rocOptions(c("s100b", "ndka", "wfns"))
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  rows <- getRows(results, "aucTable")
  expect_equal(length(rows), 3L)
  for (m in c("s100b", "ndka", "wfns"))
    expectCells(rowFor(rows, "marker", m), refAuc[[paste0(m, ".higher")]], label = m)
})

test_that("AUC table with lower values indicating positive gives 1 - AUC and the same SE", {
  options <- rocOptions(c("s100b", "ndka", "wfns"))
  options$direction <- "lower"
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  rows <- getRows(results, "aucTable")
  for (m in c("s100b", "ndka", "wfns"))
    expectCells(rowFor(rows, "marker", m), refAuc[[paste0(m, ".lower")]], label = m)
})

test_that("Default AUC table: one footnote, the positive level and the direction", {
  # dev/interface.md, "Footnotes": with the default options and complete data the AUC table has only this
  # note. The DeLong interval and the test of AUC = 0.5 are explained in the help, not in a note.
  options <- rocOptions("s100b")
  options$cutoffTable <- FALSE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expect_identical(footnoteText(getTableElement(results, "aucTable")),
                   "Positive level: Poor. Higher marker values indicate positive.")

  options$direction <- "lower"
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expect_identical(footnoteText(getTableElement(results, "aucTable")),
                   "Positive level: Poor. Lower marker values indicate positive.")
})

test_that("Ties between the classes get no footnote", {
  # aSAH s100b has values shared by cases and controls; the help says ties count as one half.
  results <- jaspTools::runAnalysis(analysisName, asahData(), rocOptions(c("s100b", "wfns")))
  fn <- footnoteText(getTableElement(results, "aucTable"))
  expect_false(grepl("tied", fn, fixed = TRUE))
  expect_false(grepl("DeLong", fn, fixed = TRUE))
  expect_false(grepl("Wald", fn, fixed = TRUE))
})

test_that("Default cut-off and coordinates tables: only notes that apply; the prevalence note in each", {
  # The classification rule, the Clopper-Pearson intervals and pROC's thresholds are explained in the help.
  # s100b and ndka at the Youden index give one row each and no undefined cell. The Youden threshold is chosen
  # from the data, so the cut-off table says its statistics are optimistic (issue #1). The sample prevalence gets
  # a warning about case-control data in both tables (issue #3).
  options <- rocOptions(c("s100b", "ndka"))
  options$coordinatesTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  # jaspResults gives the table-wide notes in its own order, which here puts the prevalence note first.
  expect_identical(footnoteText(getTableElement(results, "cutoffTable")),
                   paste(samplePrevalenceNote, "|", dataDrivenNote))
  # The coordinates table runs from -Inf to Inf. At one end every case is positive (NPV is 0 / 0), at the other
  # none is (PPV is 0 / 0), so its note on undefined cells applies.
  undefinedNote <- "Empty PPV or NPV cells are undefined (a division by zero)."
  expect_identical(footnoteText(getTableElement(results, "coordinatesTable")),
                   paste(undefinedNote, "|", samplePrevalenceNote))

  options$prevalence <- "custom"
  options$prevalenceValue <- 0.1
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expect_identical(footnoteText(getTableElement(results, "cutoffTable")),
                   paste("PPV and NPV use a prevalence of 0.1.", "|", dataDrivenNote))
  expect_identical(footnoteText(getTableElement(results, "coordinatesTable")),
                   paste(undefinedNote, "|", "PPV and NPV use a prevalence of 0.1."))
})

test_that("Cut-off table: the note on a threshold chosen from the data appears for every criterion but Threshold", {
  # Ewald (2006), Leeflang et al. (2008): a threshold chosen on the same data makes its statistics optimistic.
  # Only a threshold set in advance (the Threshold criterion) is free of this.
  options <- rocOptions("wfns")
  for (criterion in c("youden", "closestTopLeft", "fixedSensitivity", "fixedSpecificity")) {
    options$cutoffCriterion <- criterion
    results <- jaspTools::runAnalysis(analysisName, asahData(), options)
    expectNoError(results)
    fn <- footnoteText(getTableElement(results, "cutoffTable"))
    expect_true(grepl(dataDrivenNote, fn, fixed = TRUE), label = paste(criterion, "has the note"))
  }
  options$cutoffCriterion <- "threshold"
  options$thresholdValue <- 4.5
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expect_identical(footnoteText(getTableElement(results, "cutoffTable")), samplePrevalenceNote)
})

test_that("The sample prevalence note is absent with a custom prevalence and present for every criterion", {
  options <- rocOptions("s100b")
  options$coordinatesTable <- TRUE
  for (criterion in c("youden", "threshold")) {
    options$cutoffCriterion <- criterion
    options$prevalence <- "sample"
    results <- jaspTools::runAnalysis(analysisName, asahData(), options)
    for (name in c("cutoffTable", "coordinatesTable"))
      expect_true(grepl(samplePrevalenceNote, footnoteText(getTableElement(results, name)), fixed = TRUE),
                  label = paste(criterion, name))
    options$prevalence <- "custom"
    results <- jaspTools::runAnalysis(analysisName, asahData(), options)
    for (name in c("cutoffTable", "coordinatesTable"))
      expect_false(grepl("sample prevalence", footnoteText(getTableElement(results, name)), fixed = TRUE),
                   label = paste(criterion, name, "custom"))
  }
})

test_that("Comparison table: the left-out rows note appears only when rows are left out", {
  options <- rocOptions(c("s100b", "ndka"))
  options$cutoffTable <- FALSE
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expect_identical(footnoteText(getTableElement(results, "comparisonTable")),
                   "DeLong's test for two paired ROC curves. Difference = AUC of marker 1 - AUC of marker 2.")

  df <- asahData()
  df$ndka[1] <- NA
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expect_match(footnoteText(getTableElement(results, "comparisonTable")),
               "Only rows where the outcome and every marker are present are used: 1 row was left out.", fixed = TRUE)
})

test_that("AUC CI at level 0.90 matches pROC", {
  options <- rocOptions("s100b")
  options$ciLevel <- 0.90
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  row <- rowFor(getRows(results, "aucTable"), "marker", "s100b")
  expectCells(row, c(auc = 0.731368563685637, se = 0.0516592920700373,
                     lower = 0.64639658975857, upper = 0.816340537612704))
})

test_that("Hanley & McNeil (1982) CT ratings: AUC equals their W = 0.893", {
  # Table I (p. 30) counts; W = 2642 / (58 * 51) (Table II, p. 31). Their SE (0.032) uses their own
  # formula; the module reports the DeLong SE (0.0307), checked against pROC.
  df <- readTestData("hanleyMcNeil1982.csv")
  df$status <- factor(df$status, levels = c("abnormal", "normal"))
  options <- rocOptions("rating", outcome = "status", positiveLevel = "abnormal")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  row <- rowFor(getRows(results, "aucTable"), "marker", "rating")
  expectCells(row, c(nPositive = 51, nNegative = 58, auc = 2642 / (58 * 51), se = 0.0307244083794146,
                     lower = 0.832952327657925, upper = 0.953389795398409, z = 12.7967008077653))
  expect_equal(round(as.numeric(row[["auc"]]), 3), 0.893)
})

test_that("DeLong et al. (1988) example via SAS: AUC, SE and CI match SAS to 4 decimals (first level positive)", {
  # popind = 0 is the event (SAS: event='0'), the first level, so this also checks a non-default positive level.
  df <- readTestData("delongOvarian.csv")
  df$popind <- factor(df$popind, levels = c("0", "1"))
  options <- rocOptions(c("alb", "totscore", "tp"), outcome = "popind", positiveLevel = "0")
  options$direction <- "lower"
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  rows <- getRows(results, "aucTable")
  sas <- list(alb = c(0.7366, 0.0927, 0.5549, 0.9182), totscore = c(0.7258, 0.1028, 0.5243, 0.9273),
              tp = c(0.6478, 0.1000, 0.4518, 0.8439))
  for (m in names(sas)) {
    row <- rowFor(rows, "marker", m)
    got <- round(as.numeric(c(row[["auc"]], row[["se"]], row[["lower"]], row[["upper"]])), 4)
    expect_equal(got, sas[[m]], label = paste(m, "vs SAS Output 53.8.9"))
    expectCells(row, c(nPositive = 12, nNegative = 31))
  }
  expectCells(rowFor(rows, "marker", "alb"), c(auc = 0.736559139784946, se = 0.0926943460524027,
                                               z = 2.55203418395349, p = 0.0107096010579456))
})

# ---------------------------------------------------------------------------------------------- comparison table

test_that("Paired DeLong comparison matches roc.test and pROC's own test values (aSAH)", {
  # ASSUMPTION: with markers s100b, ndka, wfns the table has the three pairs in the order given
  # ((1,2), (1,3), (2,3)), difference = first - second.
  options <- rocOptions(c("s100b", "ndka", "wfns"))
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  rows <- getRows(results, "comparisonTable")
  expect_equal(length(rows), 3L)
  pick <- function(a, b) { hit <- Filter(function(r) r$marker1 == a && r$marker2 == b, rows); expect_equal(length(hit), 1L); hit[[1]] }
  expectCells(pick("s100b", "ndka"), c(n = 113, difference = 0.119410569105691, lower = -0.0488706064228094,
                                       upper = 0.2876917446341914, z = 1.39077002573558, p = 0.164295175223054))
  expectCells(pick("s100b", "wfns"), c(n = 113, difference = -0.0923102981029811, lower = -0.174214419249478,
                                       upper = -0.0104061769564846, z = -2.20898359144091, p = 0.0271757822291882))
  expectCells(pick("ndka", "wfns"), c(n = 113, difference = -0.211720867208672, lower = -0.3600405634833566,
                                      upper = -0.0634011709339876, z = -2.79777591868904, p = 0.00514557970691098))
})

test_that("Paired comparison, lower direction, matches the SAS DeLong contrasts (DeLong et al. 1988 data)", {
  df <- readTestData("delongOvarian.csv")
  df$popind <- factor(df$popind, levels = c("0", "1"))
  options <- rocOptions(c("alb", "totscore", "tp"), outcome = "popind", positiveLevel = "0")
  options$direction <- "lower"
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  rows <- getRows(results, "comparisonTable")
  pick <- function(a, b) { hit <- Filter(function(r) r$marker1 == a && r$marker2 == b, rows); expect_equal(length(hit), 1L); hit[[1]] }
  # SAS Output 53.8.12: Albumin - K-G Score = 0.0108 (CI -0.1761, 0.1976), Chi-square 0.0127
  r1 <- pick("alb", "totscore")
  expectCells(r1, c(n = 43, difference = 0.010752688172043, lower = -0.176117368734695, upper = 0.197622745078781,
                    z = 0.112778269044526, p = 0.910206347201035))
  expect_equal(round(as.numeric(c(r1$difference, r1$lower, r1$upper)), 4), c(0.0108, -0.1761, 0.1976))
  # SAS: Total Protein - K-G Score = -0.0780 (CI -0.2830, 0.1271); here the pair is (totscore, tp), so the sign flips
  r2 <- pick("totscore", "tp")
  expectCells(r2, c(difference = 0.0779569892473119, lower = -0.127074037077776, upper = 0.282988015572399,
                    z = 0.745218389657994, p = 0.456139707507473))
  expectCells(pick("alb", "tp"), c(difference = 0.0887096774193548, lower = -0.0206391109204, upper = 0.198058465759,
                                   z = 1.59002925832, p = 0.111828210121), tolerance = 1e-5)
})

test_that("Missing values: per-marker complete cases in the AUC table, listwise in the comparison table", {
  df <- asahData()
  df$ndka[1:5] <- NA; df$s100b[6:8] <- NA; df$outcome[9] <- NA
  options <- rocOptions(c("s100b", "ndka"))
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  rows <- getRows(results, "aucTable")
  expectCells(rowFor(rows, "marker", "s100b"), c(nPositive = 39, nNegative = 70, auc = 0.745787545787546,
                                                 se = 0.0524284631977964, lower = 0.643029646155081, upper = 0.84854544542001))
  expectCells(rowFor(rows, "marker", "ndka"), c(nPositive = 40, nNegative = 67, auc = 0.59589552238806,
                                                se = 0.0582826716286214, lower = 0.481663585073187, upper = 0.710127459702932))
  cmp <- getRows(results, "comparisonTable")
  expect_equal(length(cmp), 1L)
  expectCells(cmp[[1]], c(n = 104, difference = 0.15829346092504, lower = -0.0190855602361505,
                          upper = 0.33567248208623, z = 1.7490765275976, p = 0.0802777919805899))
  # ASSUMPTION: the footnote gives the number of removed cases as a digit (113 - 104 = 9 rows)
  expect_match(footnoteText(getTableElement(results, "comparisonTable")), "9")
})

# ---------------------------------------------------------------------------------------------- cut-off table

cutRef <- list(
  s100b.youden = c(threshold = 0.205, sensitivity = 0.634146341463415, sensitivityLower = 0.469362548032833,
                   sensitivityUpper = 0.778772137938935, specificity = 0.805555555555556, specificityLower = 0.695331066701317,
                   specificityUpper = 0.88941621332151, ppv = 0.65, npv = 0.794520547945206, lrPositive = 3.26132404181185,
                   lrNegative = 0.454163162321278, accuracy = 0.743362831858407, youden = 0.43970189701897),
  wfns.youden  = c(threshold = 3.5, sensitivity = 0.634146341463415, sensitivityLower = 0.469362548032833,
                   sensitivityUpper = 0.778772137938935, specificity = 0.833333333333333, specificityLower = 0.726960721088069,
                   specificityUpper = 0.910803593991874, ppv = 0.684210526315789, npv = 0.8, lrPositive = 3.80487804878049,
                   lrNegative = 0.439024390243902, accuracy = 0.761061946902655, youden = 0.467479674796748),
  ndka.youden  = c(threshold = 11.08, sensitivity = 0.707317073170732, sensitivityLower = 0.544626016834637,
                   sensitivityUpper = 0.838701430285692, specificity = 0.513888888888889, specificityLower = 0.393100046479662,
                   specificityUpper = 0.633499721180767, ppv = 0.453125, npv = 0.755102040816326, lrPositive = 1.45505226480836,
                   lrNegative = 0.569545154911009, accuracy = 0.584070796460177, youden = 0.221205962059621),
  wfns.closestTopLeft = c(threshold = 2.5, sensitivity = 0.658536585365854, sensitivityLower = 0.494052526394267,
                   sensitivityUpper = 0.799165886282918, specificity = 0.791666666666667, specificityLower = 0.679770488870628,
                   specificityUpper = 0.878448797092192, ppv = 0.642857142857143, npv = 0.802816901408451,
                   lrPositive = 3.1609756097561, lrNegative = 0.431322207958922, accuracy = 0.743362831858407, youden = 0.45020325203252),
  s100b.fixedSensitivity = c(threshold = 0.075, sensitivity = 0.902439024390244, sensitivityLower = 0.768685450690539,
                   sensitivityUpper = 0.972772533201639, specificity = 0.222222222222222, specificityLower = 0.132682384787841,
                   specificityUpper = 0.335636627854693, ppv = 0.397849462365591, npv = 0.8, lrPositive = 1.1602787456446,
                   lrNegative = 0.439024390243902, accuracy = 0.469026548672566, youden = 0.124661246612466),
  s100b.fixedSpecificity = c(threshold = 0.435, sensitivity = 0.390243902439024, sensitivityLower = 0.242010967178689,
                   sensitivityUpper = 0.554952176629311, specificity = 0.902777777777778, specificityLower = 0.809889659554441,
                   specificityUpper = 0.960010499066397, ppv = 0.695652173913044, npv = 0.722222222222222,
                   lrPositive = 4.01393728222997, lrNegative = 0.675422138836773, accuracy = 0.716814159292035, youden = 0.293021680216802),
  wfns.threshold4.5 = c(threshold = 4.5, sensitivity = 0.439024390243902, sensitivityLower = 0.284687076807926,
                   sensitivityUpper = 0.602501562619241, specificity = 0.944444444444444, specificityLower = 0.863821350687076,
                   specificityUpper = 0.984657462888869, ppv = 0.818181818181818, npv = 0.747252747252747,
                   lrPositive = 7.90243902439024, lrNegative = 0.593974175035868, accuracy = 0.761061946902655, youden = 0.383468834688347),
  wfns.lower.threshold2 = c(threshold = 2, sensitivity = 0.341463414634146, sensitivityLower = 0.200834113717082,
                   sensitivityUpper = 0.505947473605733, specificity = 0.208333333333333, specificityLower = 0.121551202907808,
                   specificityUpper = 0.320229511129372, ppv = 0.197183098591549, npv = 0.357142857142857,
                   lrPositive = 0.431322207958922, lrNegative = 3.1609756097561, accuracy = 0.256637168141593, youden = -0.45020325203252)
)

test_that("Cut-off table, Youden criterion, matches the confusion counts and binom.test CIs", {
  options <- rocOptions(c("s100b", "ndka", "wfns"))
  options$cutoffCriterion <- "youden"
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  rows <- getRows(results, "cutoffTable")
  expect_equal(length(rows), 3L)
  for (m in c("s100b", "ndka", "wfns"))
    expectCells(rowFor(rows, "marker", m), cutRef[[paste0(m, ".youden")]], label = m)
})

test_that("Cut-off table, closest to (0, 1), differs from Youden for wfns", {
  options <- rocOptions("wfns")
  options$cutoffCriterion <- "closestTopLeft"
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectCells(rowFor(getRows(results, "cutoffTable"), "marker", "wfns"), cutRef$wfns.closestTopLeft)
})

test_that("Cut-off table, fixed sensitivity 0.9", {
  options <- rocOptions("s100b")
  options$cutoffCriterion <- "fixedSensitivity"
  options$fixedSensitivityValue <- 0.9
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectCells(rowFor(getRows(results, "cutoffTable"), "marker", "s100b"), cutRef$s100b.fixedSensitivity)
})

test_that("Cut-off table, fixed specificity 0.9", {
  options <- rocOptions("s100b")
  options$cutoffCriterion <- "fixedSpecificity"
  options$fixedSpecificityValue <- 0.9
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectCells(rowFor(getRows(results, "cutoffTable"), "marker", "s100b"), cutRef$s100b.fixedSpecificity)
})

test_that("Cut-off table, user threshold: 4.5 for wfns (the cut-off in Robin et al. 2011)", {
  options <- rocOptions("wfns")
  options$cutoffCriterion <- "threshold"
  options$thresholdValue <- 4.5
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectCells(rowFor(getRows(results, "cutoffTable"), "marker", "wfns"), cutRef$wfns.threshold4.5)
})

test_that("Cut-off table, user threshold equal to an observed value counts that value as positive", {
  # Rule from pROC man/roc.Rd (v1.19.0.1, lines 83-87): positive when >= the threshold for "higher", <= for "lower":
  # wfns >= 4 is the same split as wfns >= 3.5; with "lower", wfns <= 2 is the same split as wfns <= 2.5.
  options <- rocOptions("wfns")
  options$cutoffCriterion <- "threshold"
  options$thresholdValue <- 4
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  ref <- cutRef$wfns.youden; ref[["threshold"]] <- 4
  expectCells(rowFor(getRows(results, "cutoffTable"), "marker", "wfns"), ref)

  options$direction <- "lower"
  options$thresholdValue <- 2
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectCells(rowFor(getRows(results, "cutoffTable"), "marker", "wfns"), cutRef$wfns.lower.threshold2)
})

test_that("Cut-off table with a custom prevalence changes only PPV and NPV", {
  options <- rocOptions("s100b")
  options$prevalence <- "custom"
  options$prevalenceValue <- 0.1
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  ref <- cutRef$s100b.youden
  ref[["ppv"]] <- 0.265984654731458
  ref[["npv"]] <- 0.951961569255404
  expectCells(rowFor(getRows(results, "cutoffTable"), "marker", "s100b"), ref)
})

test_that("Cut-off table CIs at level 0.90 are Clopper-Pearson at 0.90", {
  options <- rocOptions("s100b")
  options$ciLevel <- 0.90
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectCells(rowFor(getRows(results, "cutoffTable"), "marker", "s100b"),
              c(sensitivityLower = 0.493875690387087, sensitivityUpper = 0.759191040250843,
                specificityLower = 0.712844343059353, specificityUpper = 0.878441994872762))
})

test_that("Cut-off table, lower direction, Youden for s100b: LR+ undefined is an empty cell with a footnote", {
  # Specificity is 1 at the best threshold (0.035), so LR+ = se / 0 is undefined (dev/interface.md).
  options <- rocOptions("s100b")
  options$direction <- "lower"
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  el <- getTableElement(results, "cutoffTable")
  row <- rowFor(el[["data"]], "marker", "s100b")
  expectCells(row, c(threshold = 0.035, sensitivity = 0.024390243902439, specificity = 1, ppv = 1,
                     npv = 0.642857142857143, lrNegative = 0.975609756097561, accuracy = 0.646017699115044,
                     youden = 0.024390243902439, sensitivityLower = 0.000617316893286519, sensitivityUpper = 0.128554020384146,
                     specificityLower = 0.950055916294145, specificityUpper = 1))
  expect_true(isEmptyCell(row[["lrPositive"]]), label = "LR+ cell is empty")
  expect_true(nchar(footnoteText(el)) > 0, label = "cut-off table has a footnote")
})

test_that("Tied optimal thresholds give one row each, with a footnote (Youden and closest to (0, 1))", {
  # x = 1, 2, 3, 4 with cases at 2 and 4. Hand counts at pROC's thresholds (higher values positive):
  #   t      -Inf   1.5   2.5   3.5   Inf
  #   se      1     1     0.5   0.5   0
  #   sp      0     0.5   0.5   1     1
  # Youden J = se + sp - 1: 0, 0.5, 0, 0.5, 0, so 1.5 and 3.5 tie at 0.5.
  # Closest to (0, 1), (1 - se)^2 + (1 - sp)^2: 1, 0.25, 0.5, 0.25, 1, so 1.5 and 3.5 tie at 0.25.
  df <- data.frame(outcome = factor(c("neg", "pos", "neg", "pos"), levels = c("neg", "pos")), x = c(1, 2, 3, 4))
  for (criterion in c("youden", "closestTopLeft")) {
    options <- rocOptions("x", positiveLevel = "pos")
    options$cutoffCriterion <- criterion
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    el <- getTableElement(results, "cutoffTable")
    rows <- rowsFor(el[["data"]], "marker", "x")
    expect_equal(length(rows), 2L, label = paste(criterion, "rows"))
    rows <- rows[order(vapply(rows, function(r) as.numeric(cellValue(r[["threshold"]])), 0))]
    expectCells(rows[[1]], c(threshold = 1.5, sensitivity = 1, specificity = 0.5, youden = 0.5), label = criterion)
    expectCells(rows[[2]], c(threshold = 3.5, sensitivity = 0.5, specificity = 1, youden = 0.5), label = criterion)
    expect_match(footnoteText(el), "x: 2 thresholds are equally good under this criterion. Each has its own row.",
                 fixed = TRUE, label = criterion)
    expectNoFootnoteOnMixedColumn(el, criterion)
  }
})

test_that("Ties at the ends: wfns with lower direction has J = 0 at -Inf and Inf only", {
  # ASSUMPTION: -Inf and Inf are candidate thresholds (dev/interface.md: thresholds include them). Every finite
  # wfns threshold has J < 0 in this direction, so the two infinite ones tie.
  options <- rocOptions("wfns")
  options$direction <- "lower"
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  rows <- getRows(results, "cutoffTable")
  expect_equal(length(rows), 2L)
  se <- sort(vapply(rows, function(r) as.numeric(r[["sensitivity"]]), 0))
  expect_equal(se, c(0, 1))
  for (r in rows) expect_equal(as.numeric(r[["youden"]]), 0)
})

# ---------------------------------------------------------------------------------------------- coordinates table

test_that("Coordinates table lists every pROC threshold with sensitivity, specificity, PPV and NPV (wfns)", {
  options <- rocOptions("wfns")
  options$coordinatesTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  rows <- getRows(results, "coordinatesTable")
  # ASSUMPTION: the table includes the -Inf and Inf thresholds (6 rows for wfns: -Inf, 1.5, 2.5, 3.5, 4.5, Inf).
  expect_equal(length(rows), 6L)
  finite <- Filter(function(r) is.finite(suppressWarnings(as.numeric(cellValue(r[["threshold"]])))), rows)
  expect_equal(length(finite), 4L)
  ref <- list(
    "1.5" = c(sensitivity = 0.951219512195122, specificity = 0.513888888888889, ppv = 0.527027027027027, npv = 0.948717948717949),
    "2.5" = c(sensitivity = 0.658536585365854, specificity = 0.791666666666667, ppv = 0.642857142857143, npv = 0.802816901408451),
    "3.5" = c(sensitivity = 0.634146341463415, specificity = 0.833333333333333, ppv = 0.684210526315789, npv = 0.8),
    "4.5" = c(sensitivity = 0.439024390243902, specificity = 0.944444444444444, ppv = 0.818181818181818, npv = 0.747252747252747))
  for (t in names(ref)) {
    hit <- Filter(function(r) isTRUE(all.equal(as.numeric(cellValue(r[["threshold"]])), as.numeric(t))), finite)
    expect_equal(length(hit), 1L, label = paste("row for threshold", t))
    if (length(hit) == 1) expectCells(hit[[1]], ref[[t]], label = paste("threshold", t))
  }
})

test_that("Coordinates table with a custom prevalence: PPV and NPV by Bayes' rule at that prevalence (wfns)", {
  # dev/validation/reference.R, aSAH.wfns.coord<k>.prev0.2: se = TP / 41 and sp = TN / 72 at each threshold, then
  # PPV = se p / (se p + (1 - sp)(1 - p)) and NPV = sp (1 - p) / (sp (1 - p) + (1 - se) p) with p = 0.2.
  options <- rocOptions("wfns")
  options$cutoffTable <- FALSE
  options$coordinatesTable <- TRUE
  options$prevalence <- "custom"
  options$prevalenceValue <- 0.2
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  rows <- getRows(results, "coordinatesTable")
  expect_equal(length(rows), 6L)
  # pROC's order for higher values positive: -Inf, 1.5, 2.5, 3.5, 4.5, Inf.
  finite <- suppressWarnings(vapply(rows, function(r) as.numeric(cellValue(r[["threshold"]])), 0))
  expect_equal(finite[2:5], c(1.5, 2.5, 3.5, 4.5))
  ppv <- c(0.2, 0.328497894244268, 0.44141689373297, 0.4875, 0.663934426229508, NA)
  npv <- c(NA, 0.976819059884095, 0.902665121668598, 0.901098901098901, 0.870705808869457, 0.8)
  for (k in seq_along(rows)) {
    for (col in c("ppv", "npv")) {
      expected <- if (col == "ppv") ppv[k] else npv[k]
      if (is.na(expected))
        expect_true(isEmptyCell(rows[[k]][[col]]), label = paste("row", k, col, "is empty"))
      else
        expect_equal(as.numeric(rows[[k]][[col]]), expected, tolerance = 1e-12, label = paste("row", k, col))
    }
  }
})

# ---------------------------------------------------------------------------------------------- bootstrap

test_that("Bootstrap CI with a seed equals pROC's stratified ci.auc on each run, and keeps the DeLong SE", {
  # jaspBase runs analyses with RNGkind(sample.kind = "Rounding") (setLegacyRng in runJaspResults), so pROC's
  # reference draws use the same sampler. Both runs of the analysis must give pROC's interval, so a seed set
  # once per run (not carried over from an earlier run) gives the same result each time.
  df <- asahData()
  oldKind <- RNGkind()[3]
  on.exit(suppressWarnings(RNGkind(sample.kind = oldKind)), add = TRUE)
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  fit <- pROC::roc(df$outcome, df$s100b, levels = c("Good", "Poor"), direction = "<", quiet = TRUE)
  set.seed(1)
  expected <- as.numeric(pROC::ci.auc(fit, method = "bootstrap", boot.n = 200, boot.stratified = TRUE))

  options <- rocOptions("s100b")
  options$aucCiMethod <- "bootstrap"
  options$bootstrapSamples <- 200
  options$setSeed <- TRUE
  options$seed <- 1
  for (run in 1:2) {
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    row <- rowFor(getRows(results, "aucTable"), "marker", "s100b")
    expectCells(row, c(auc = 0.731368563685637, se = 0.0516592920700373, z = 4.47874050174668,
                       lower = expected[1], upper = expected[3]), tolerance = 1e-12, label = paste("run", run))
    expect_match(footnoteText(getTableElement(results, "aucTable")),
                 "Percentile bootstrap interval from 200 stratified bootstrap samples.", fixed = TRUE)
  }
})

test_that("The bootstrap footnote gives the number of samples with a thousands separator", {
  options <- rocOptions("s100b")
  options$cutoffTable <- FALSE
  options$aucCiMethod <- "bootstrap"
  options$bootstrapSamples <- 2000
  options$setSeed <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  # The note also says that the SE, z, p and the comparison stay DeLong (issue #4).
  expect_identical(footnoteText(getTableElement(results, "aucTable")),
                   paste("Percentile bootstrap interval from 2,000 stratified bootstrap samples.", bootstrapDelongNote, "|",
                         "Positive level: Poor. Higher marker values indicate positive."))

  # Under DeLong there is no such note.
  options$aucCiMethod <- "delong"
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expect_false(grepl("normal approximation", footnoteText(getTableElement(results, "aucTable")), fixed = TRUE))
})

# ---------------------------------------------------------------------------------------------- cross-checks

test_that("Fitted probabilities of a one-predictor logistic regression have the marker's AUC", {
  df <- asahData()
  df$fitted <- stats::fitted(stats::glm(outcome ~ s100b, family = stats::binomial, data = df))
  options <- rocOptions(c("s100b", "fitted"))
  results <- jaspTools::runAnalysis(analysisName, df, options)
  rows <- getRows(results, "aucTable")
  expectCells(rowFor(rows, "marker", "fitted"), refAuc$s100b.higher[c("auc", "se", "lower", "upper")])
})

test_that("An ordinal marker gives the same results as its numeric codes", {
  # ASSUMPTION: an ordinal test variable is used through its level order (wfns levels 1 < ... < 5).
  df <- asahData()
  df$wfnsOrd <- factor(df$wfns, levels = 1:5, ordered = TRUE)
  options <- rocOptions("wfnsOrd")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  expectCells(rowFor(getRows(results, "aucTable"), "marker", "wfnsOrd"), refAuc$wfns.higher)
})

test_that("Default positive level is the second level", {
  # ASSUMPTION: the option as analysisOptions() gives it (empty or the second level) leads to "Poor".
  options <- jaspTools::analysisOptions(analysisName)
  options$outcome <- "outcome"
  options$tests <- "s100b"
  options$rocPlot <- FALSE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  expectCells(rowFor(getRows(results, "aucTable"), "marker", "s100b"), refAuc$s100b.higher)
})

test_that("Plots are made without error", {
  options <- rocOptions(c("s100b", "wfns"))
  options$rocPlot <- TRUE
  options$thresholdPlot <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  for (p in c("rocPlot", "thresholdPlot")) {
    el <- findElement(results[["results"]], p)
    expect_false(is.null(el), label = paste(p, "exists"))
    expect_false(identical(el[["status"]], "error"), label = paste(p, "has no error"))
  }
})

# ---------------------------------------------------------------------------------------------- awkward data

test_that("Constant marker: empty cells and a footnote for that marker, the other marker still runs", {
  df <- asahData()
  df$constant <- 1
  options <- rocOptions(c("s100b", "constant"))
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  expectCells(rowFor(el[["data"]], "marker", "s100b"), refAuc$s100b.higher)
  # ASSUMPTION: a constant marker counts as a per-marker problem (dev/interface.md), so its AUC cell is empty
  # rather than 0.5.
  rc <- rowFor(el[["data"]], "marker", "constant")
  expect_true(isEmptyCell(rc[["auc"]]), label = "constant marker AUC is empty")
  expect_true(nchar(footnoteText(el)) > 0)
})

test_that("Marker with no positive cases after removing missing values: per-marker footnote", {
  df <- asahData()
  df$noPositive <- ifelse(df$outcome == "Poor", NA, df$s100b)
  options <- rocOptions(c("s100b", "noPositive"))
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  expectCells(rowFor(el[["data"]], "marker", "s100b"), refAuc$s100b.higher)
  expect_true(isEmptyCell(rowFor(el[["data"]], "marker", "noPositive")[["auc"]]))
  expect_true(nchar(footnoteText(el)) > 0)
})

test_that("Marker with every value missing: per-marker footnote, the other marker still runs", {
  # ASSUMPTION: an all-missing marker is a per-marker problem (no cases in either class), not an analysis error.
  df <- asahData()
  df$allMissing <- NA_real_
  options <- rocOptions(c("s100b", "allMissing"))
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  expectCells(rowFor(el[["data"]], "marker", "s100b"), refAuc$s100b.higher)
  expect_true(isEmptyCell(rowFor(el[["data"]], "marker", "allMissing")[["auc"]]))
  expect_true(nchar(footnoteText(el)) > 0)
})

test_that("Outcome with one class left after removing missing values stops with an error naming the level", {
  df <- asahData()
  df$outcome[df$outcome == "Poor"] <- NA
  # "Good" is the only level left, so it is the positive level here: the form offers only the levels present in
  # the data (jaspTools sends the options through it since jaspTools#91) and rejects "Poor" before the analysis.
  options <- rocOptions("s100b", positiveLevel = "Good")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectValidationError(results, "Levels found: Good.")
})

test_that("Tied marker values: AUC counts ties as one half and the DeLong SE matches", {
  df <- data.frame(outcome = factor(c("n", "p", "n", "p", "n", "n", "p", "p"), levels = c("n", "p")),
                   x = c(1, 1, 2, 2, 3, 3, 3, 4))
  options <- rocOptions("x", positiveLevel = "p")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  expectCells(rowFor(getRows(results, "aucTable"), "marker", "x"),
              c(nPositive = 4, nNegative = 4, auc = 0.5625, se = 0.228217732293819))
})

test_that("One positive case: the AUC is shown and the analysis does not stop", {
  # The DeLong variance needs at least 2 cases in each class (var() of one placement value is NA).
  # ASSUMPTION: the SE, CI, z and p cells are empty (or NaN) with a footnote rather than an error.
  df <- data.frame(outcome = factor(c("p", "n", "n", "n", "n"), levels = c("n", "p")), x = c(4, 1, 2, 3, 5))
  options <- rocOptions("x", positiveLevel = "p")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  row <- rowFor(el[["data"]], "marker", "x")
  expectCells(row, c(nPositive = 1, nNegative = 4, auc = 0.75))
  expect_true(isEmptyCell(row[["se"]]), label = "SE is empty with one positive case")
  expect_true(nchar(footnoteText(el)) > 0)
})

test_that("Huge values: s100b times 1e12 gives the same AUC, SE and cut-off statistics", {
  df <- asahData()
  df$huge <- df$s100b * 1e12
  options <- rocOptions("huge")
  options$comparisonTable <- FALSE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  expectCells(rowFor(getRows(results, "aucTable"), "marker", "huge"), refAuc$s100b.higher)
  ref <- cutRef$s100b.youden
  ref[["threshold"]] <- 0.205e12
  expectCells(rowFor(getRows(results, "cutoffTable"), "marker", "huge"), ref)
})

test_that("Outcome with 3 levels stops with an error naming the levels", {
  df <- asahData()
  df$three <- factor(c("a1", "b2", "c3")[(seq_len(nrow(df)) %% 3) + 1])
  options <- rocOptions("s100b", outcome = "three", positiveLevel = "b2")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectValidationError(results)
  msg <- as.character(results[["results"]][["errorMessage"]])
  for (l in c("a1", "b2", "c3")) expect_match(msg, l)
})

test_that("Positive level not among the levels present stops with an error", {
  df <- asahData()
  df$outcome3 <- factor(as.character(df$outcome), levels = c("Good", "Poor", "Unknown"))  # "Unknown" unused
  options <- rocOptions("s100b", outcome = "outcome3", positiveLevel = "Unknown")
  # The form offers only the levels present in the data and rejects "Unknown" with its own error (jaspTools sends
  # the options through it since jaspTools#91). A saved file or R can still pass it, and then the analysis stops.
  results <- tryCatch(jaspTools::runAnalysis(analysisName, df, options), error = function(e) e)
  if (inherits(results, "error")) {
    expect_match(conditionMessage(results), "Error when parsing options: positiveLevel: Unknown option Unknown",
                 fixed = TRUE)
  } else {
    expectValidationError(results, "The positive level 'Unknown' is not among the levels")
  }
  # The module's own check, called directly, so it is tested whichever way the run above went. decodeColNames
  # gives the name back unchanged here (no column names are encoded).
  ensureModuleLoaded()
  testthat::local_mocked_bindings(decodeColNames = function(x, ...) x, .package = "jaspDiagnosticAccuracy")
  err <- tryCatch(jaspDiagnosticAccuracy:::.rocPrepareOutcome(df, options), validationError = function(e) e)
  expect_true(inherits(err, "validationError"))
  expect_identical(conditionMessage(err),
                   "The positive level 'Unknown' is not among the levels of the outcome 'outcome3' in the data (Good, Poor). Choose another positive level.")
})

test_that("Empty unused outcome level is dropped: the analysis runs with the two levels present", {
  # ASSUMPTION: levels are counted after dropping unused ones ("exactly 2 levels after removing missing values").
  df <- asahData()
  df$outcome3 <- factor(as.character(df$outcome), levels = c("Good", "Poor", "Unknown"))
  options <- rocOptions("s100b", outcome = "outcome3", positiveLevel = "Poor")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  expectCells(rowFor(getRows(results, "aucTable"), "marker", "s100b"), refAuc$s100b.higher)
})

# ---------------------------------------------------------------------------------------------- trap column names

# In plain jaspTools the column names reach R unencoded, so these tests check that labels are built from the
# option values and that names which collide with JASP's encoded names ("JaspColumn_<n>_Encoded") or with each
# other (m, n, a, code, digits) do not mix up markers. The test "Encoded column names" further down runs the
# analysis on encoded names, as JASP does.

trapRun <- function(map, compare = TRUE) {
  df <- asahData()[, c("outcome", "s100b", "ndka", "wfns")]
  names(df) <- unname(map[names(df)])
  options <- rocOptions(unname(map[c("s100b", "ndka", "wfns")]), outcome = map[["outcome"]])
  options$comparisonTable <- compare
  options$coordinatesTable <- TRUE
  jaspTools::runAnalysis(analysisName, df, options)
}

checkTrap <- function(results, map) {
  expectNoError(results)
  auc <- getRows(results, "aucTable")
  for (m in c("s100b", "ndka", "wfns"))
    expectCells(rowFor(auc, "marker", map[[m]]), refAuc[[paste0(m, ".higher")]], label = paste(m, "as", map[[m]]))
  cut <- getRows(results, "cutoffTable")
  for (m in c("s100b", "ndka", "wfns"))
    expectCells(rowFor(cut, "marker", map[[m]]), cutRef[[paste0(m, ".youden")]], label = paste(m, "as", map[[m]]))
  cmp <- getRows(results, "comparisonTable")
  labels <- sort(unique(unlist(lapply(cmp, function(r) c(r$marker1, r$marker2)))))
  expect_equal(labels, sort(unname(map[c("s100b", "ndka", "wfns")])))
  pick <- function(a, b) Filter(function(r) r$marker1 == a && r$marker2 == b, cmp)[[1]]
  expectCells(pick(map[["s100b"]], map[["wfns"]]), c(difference = -0.0923102981029811, z = -2.20898359144091))
  coordMarkers <- unique(vapply(getRows(results, "coordinatesTable"), function(r) as.character(r$marker), ""))
  coordMarkers <- coordMarkers[nzchar(coordMarkers)]
  expect_true(all(coordMarkers %in% map[c("s100b", "ndka", "wfns")]))
  txt <- paste(unlist(results[["results"]]), collapse = " ")
  expect_false(grepl("JaspColumn_[0-9]+_Encoded", txt), label = "no encoded column name in the output")
}

test_that("Trap names m, n, a and outcome code: labels show the names and markers are not mixed up", {
  map <- c(outcome = "code", s100b = "m", ndka = "n", wfns = "a")
  checkTrap(trapRun(map), map)
})

test_that("Trap names that are prefixes of each other (x, xx, x1)", {
  map <- c(outcome = "x10", s100b = "x", ndka = "xx", wfns = "x1")
  checkTrap(trapRun(map), map)
})

test_that("Digit names (0, 1, 10, 2)", {
  # Column names that are numbers must not be taken for row or column positions anywhere in the output.
  map <- c(outcome = "0", s100b = "1", ndka = "10", wfns = "2")
  checkTrap(trapRun(map), map)
})

# ---------------------------------------------------------------------------------------------- defaults, threshold plot steps, cut-off selection, bootstrap, data handling

# Every expected value below comes from hand counts, base R or pROC called directly.

test_that("Default options with the variables assigned give the AUC table and nothing else", {
  options <- jaspTools::analysisOptions(analysisName)
  options$outcome       <- "outcome"
  options$positiveLevel <- "Poor"
  options$tests         <- c("s100b", "ndka")
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  outputs <- setdiff(names(results[["results"]]), c(".meta", "title", "errorMessage"))
  outputs <- Filter(function(nm) is.list(results[["results"]][[nm]]), outputs)
  expect_identical(outputs, "aucTable")
})

# Step curve value at x from the path returned by .rocThresholdSteps (flat pieces joined by vertical jumps).
stepValueAt <- function(path, x) {
  i <- which(head(path$threshold, -1) < x & x < tail(path$threshold, -1))
  stopifnot(length(i) == 1)
  path$value[i]
}
stepJumps <- function(path) {
  n <- nrow(path)
  same <- path$threshold[-n] == path$threshold[-1] & path$value[-n] != path$value[-1]
  path$threshold[-n][same]
}

test_that("Threshold plot: steps are flat between observed values and jump exactly at them (uneven spacing)", {
  # x = 1, 2, 10, 11, 30, 31; cases 10, 30, 31; controls 1, 2, 11. pROC's thresholds are 1.5, 6, 10.5, 20.5,
  # 30.5, but the counts only change at observed values. Hand counts, higher values positive
  # (case positive when x >= t, control negative when x < t):
  #   t in (1, 2]: se 3/3, sp 1/3   (2, 10]: 3/3, 2/3   (10, 11]: 2/3, 2/3   (11, 30]: 2/3, 3/3   (30, 31]: 1/3, 3/3
  info <- list(cases = c(10, 30, 31), controls = c(1, 2, 11), nPositive = 3, nNegative = 3)
  steps <- jaspDiagnosticAccuracy:::.rocThresholdSteps(info, list(direction = "higher"), "x")
  se <- steps[steps$measure == "Sensitivity", ]
  sp <- steps[steps$measure == "Specificity", ]
  probes <- c(1.5, 6, 10.5, 20.5, 30.5, 3.75, 8.25, 15.5, 25.5)
  seHand <- c(3, 3, 2, 2, 1, 3, 3, 2, 2) / 3
  spHand <- c(1, 2, 2, 3, 3, 2, 2, 3, 3) / 3
  expect_equal(vapply(probes, stepValueAt, 0, path = se), seHand)
  expect_equal(vapply(probes, stepValueAt, 0, path = sp), spHand)
  expect_equal(sort(stepJumps(se)), c(10, 30, 31))
  expect_equal(sort(stepJumps(sp)), c(1, 2, 11))
  # Outer pieces: below 1 every case is positive and no control negative; above 31 the reverse.
  expect_equal(c(se$value[1], sp$value[1]), c(1, 0))
  expect_equal(c(tail(se$value, 1), tail(sp$value, 1)), c(0, 1))

  # Lower values positive: case positive when x <= t, control negative when x > t.
  #   t in (11, 30): se 1/3 (case 10), sp 0/3.   (2, 10): se 0, sp 1/3 (control 11).
  low <- jaspDiagnosticAccuracy:::.rocThresholdSteps(info, list(direction = "lower"), "x")
  expect_equal(stepValueAt(low[low$measure == "Sensitivity", ], 20), 1 / 3)
  expect_equal(stepValueAt(low[low$measure == "Specificity", ], 20), 0)
  expect_equal(stepValueAt(low[low$measure == "Specificity", ], 5), 1 / 3)
  expect_equal(sort(stepJumps(low[low$measure == "Sensitivity", ])), c(10, 30, 31))
})

test_that("Cut-off selection compares exactly on counts: J values 1e-9 apart are not tied (n = 60001)", {
  # Controls: 29999 at 1 and 1 at 5. Cases: 1 at 5 and 30000 at 10. Hand counts:
  #   threshold 3:   tp 30001, tn 29999: J = 29999 / 30000 - 0     = 1 - 1/30000
  #   threshold 7.5: tp 30000, tn 30000: J = 30000 / 30001 + 1 - 1 = 1 - 1/30001 (higher, by 1.1e-9)
  # Closest to (0, 1): (1/30000)^2 at 3 against (1/30001)^2 at 7.5, so 7.5 again.
  df <- data.frame(outcome = factor(c(rep("n", 30000), rep("p", 30001)), levels = c("n", "p")),
                   x = c(rep(1, 29999), 5, 5, rep(10, 30000)))
  best <- pROC::coords(pROC::roc(df$outcome, df$x, levels = c("n", "p"), direction = "<", quiet = TRUE),
                       "best", best.method = "youden", ret = "threshold", transpose = FALSE)
  expect_equal(nrow(best), 1L)
  expect_equal(best$threshold, 7.5)
  for (criterion in c("youden", "closestTopLeft")) {
    options <- rocOptions("x", positiveLevel = "p")
    options$cutoffCriterion <- criterion
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    rows <- getRows(results, "cutoffTable")
    expect_equal(length(rows), 1L, label = paste(criterion, "number of rows"))
    expectCells(rows[[1]], c(threshold = 7.5, sensitivity = 30000 / 30001, specificity = 1), tolerance = 1e-12,
                label = criterion)
  }
})

test_that("Closest to (0, 1): an exact tie is kept when the double-precision sums differ (n = 35440143)", {
  # (p^2 + q^2)(r^2 + s^2) = (pr - qs)^2 + (ps + qr)^2 = (pr + qs)^2 + (ps - qr)^2. With p = 4092, q = 4285,
  # r = 4767, s = 3669, the points (fn, fp) = (3784899, 35440143) and (35228229, 5413047) have the same
  # fn^2 + fp^2, so the same squared distance to (0, 1). With n positive and n negative cases,
  # (fn * n)^2 + (fp * n)^2 is the same whole number for both (each product is below 2^53), but its two double
  # sums differ by one unit in the last place. Hand rule: both points are closest, so both are kept; a third
  # point (fn = fp = n) is farther.
  n  <- 35440143
  fn <- c(4092 * 4767 - 4285 * 3669, 4092 * 4767 + 4285 * 3669, n)
  fp <- c(4092 * 3669 + 4285 * 4767, 4092 * 3669 - 4285 * 4767, n)
  fp <- abs(fp)
  expect_identical(fn[1:2], c(3784899, 35228229))
  expect_identical(fp[1:2], c(35440143, 5413047))
  expect_false(((fn[1] * n)^2 + (fp[1] * n)^2) == ((fn[2] * n)^2 + (fp[2] * n)^2))
  info <- list(nPositive = n, nNegative = n,
               fit = list(thresholds = c(1, 2, 3), sensitivities = (n - fn) / n, specificities = (n - fp) / n))
  chosen <- jaspDiagnosticAccuracy:::.rocSelectCutoff(info, list(cutoffCriterion = "closestTopLeft"))
  expect_equal(chosen$threshold, c(1, 2))
  expect_equal(chosen$fn, fn[1:2])
})

test_that("Fixed sensitivity: a sensitivity equal to the value typed counts (7/10 and 0.7)", {
  # Cases 0.5, 0.6, 0.7 and 20 to 26; controls 1 to 10. With sensitivity at least 0.7, the best specificity is
  # 1 at threshold 15 (tp 7, tn 10). Without equality, sensitivity 0.8 would be needed: threshold 0.65, sp 0.
  df <- data.frame(outcome = factor(c(rep("n", 10), rep("p", 10)), levels = c("n", "p")),
                   x = c(1:10, 0.5, 0.6, 0.7, 20:26))
  options <- rocOptions("x", positiveLevel = "p")
  options$cutoffCriterion <- "fixedSensitivity"
  options$fixedSensitivityValue <- 0.7
  results <- jaspTools::runAnalysis(analysisName, df, options)
  rows <- getRows(results, "cutoffTable")
  expect_equal(length(rows), 1L)
  expectCells(rows[[1]], c(threshold = 15, sensitivity = 0.7, specificity = 1))
})

test_that("Fixed sensitivity and fixed specificity break ties, so they give one row", {
  # Controls 1, 2; cases 3, 4, 5; higher positive. Hand counts at pROC's thresholds:
  #   t    -Inf  1.5  2.5  3.5  4.5  Inf
  #   se    1    1    1    2/3  1/3  0
  #   sp    0    1/2  1    1    1    1
  # Sensitivity >= 0.5: -Inf to 3.5 qualify; the top specificity 1 is shared by 2.5 and 3.5; the higher
  # sensitivity among them is at 2.5. Specificity >= 0.5: 1.5 to Inf qualify; the top sensitivity 1 is shared
  # by 1.5 and 2.5; the higher specificity among them is at 2.5. Both give one row at 2.5.
  df <- data.frame(outcome = factor(c("n", "n", "p", "p", "p"), levels = c("n", "p")), x = 1:5)
  for (criterion in c("fixedSensitivity", "fixedSpecificity")) {
    options <- rocOptions("x", positiveLevel = "p")
    options$cutoffCriterion <- criterion
    options$fixedSensitivityValue <- 0.5
    options$fixedSpecificityValue <- 0.5
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    el <- getTableElement(results, "cutoffTable")
    expect_equal(length(el$data), 1L, label = paste(criterion, "number of rows"))
    expectCells(el$data[[1]], c(threshold = 2.5, sensitivity = 1, specificity = 1), label = criterion)
    expect_false(grepl("equally good", footnoteText(el)), label = paste(criterion, "no tie footnote"))
  }
})

test_that("Comparison with a zero SE of the difference: z and p are empty, with a footnote", {
  # a and b are the same values (identical placements); c and d both separate the classes perfectly (AUC 1).
  # pROC's roc.test reports z = 0 and p = 1 for both pairs (delong.paired.test sets z = 0 when d = sig = 0).
  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 6), levels = c("n", "p")),
                   a = c(1, 3, 2, 5, 4, 6, 4, 7, 5, 8, 9, 3))
  df$b <- df$a
  df$c <- c(1:6, 11:16)
  df$d <- c(2, 4, 6, 8, 10, 12, 20, 21, 22, 23, 24, 25)
  rocOf <- function(x) pROC::roc(df$outcome, x, levels = c("n", "p"), direction = "<", quiet = TRUE)
  for (pair in list(c("a", "b"), c("c", "d"))) {
    direct <- suppressWarnings(pROC::roc.test(rocOf(df[[pair[1]]]), rocOf(df[[pair[2]]]), method = "delong", paired = TRUE))
    expect_equal(unname(direct$statistic), 0)

    options <- rocOptions(pair, positiveLevel = "p")
    options$comparisonTable <- TRUE
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    el <- getTableElement(results, "comparisonTable")
    expect_equal(length(el$data), 1L)
    row <- el$data[[1]]
    expect_equal(as.numeric(row$difference), 0)
    expect_true(isEmptyCell(row$z), label = paste(pair[1], pair[2], "z is empty"))
    expect_true(isEmptyCell(row$p), label = paste(pair[1], pair[2], "p is empty"))
    expect_match(footnoteText(el), "standard error of the difference is zero")
  }
})

test_that("Bootstrap CI equals pROC's ci.auc (stratified) with the same seed, to 1e-12", {
  df <- asahData()
  for (marker in c("s100b", "wfns")) for (direction in c("<", ">")) for (level in c(0.95, 0.8)) {
    fit <- pROC::roc(df$outcome, df[[marker]], levels = c("Good", "Poor"), direction = direction, quiet = TRUE)
    set.seed(123)
    expected <- as.numeric(pROC::ci.auc(fit, conf.level = level, method = "bootstrap", boot.n = 300,
                                        boot.stratified = TRUE))
    set.seed(123)
    got <- jaspDiagnosticAccuracy:::.rocBootstrapAucCi(fit$cases, fit$controls, direction, 300, level)
    expect_equal(got, expected, tolerance = 1e-12, label = paste(marker, direction, level))
  }

  # jaspBase runs analyses with RNGkind(sample.kind = "Rounding") unless options(jaspLegacyRngKind = FALSE)
  # (setLegacyRng in runJaspResults), so pROC's reference draws below use the same sampler.
  oldKind <- RNGkind()[3]
  on.exit(suppressWarnings(RNGkind(sample.kind = oldKind)), add = TRUE)
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  fit <- pROC::roc(df$outcome, df$s100b, levels = c("Good", "Poor"), direction = "<", quiet = TRUE)
  set.seed(5)
  expected <- as.numeric(pROC::ci.auc(fit, method = "bootstrap", boot.n = 300, boot.stratified = TRUE))
  set.seed(5)
  got <- jaspDiagnosticAccuracy:::.rocBootstrapAucCi(fit$cases, fit$controls, "<", 300, 0.95)
  expect_equal(got, expected, tolerance = 1e-12, label = "sample.kind Rounding")

  # Through the analysis, with JASP's seed control (seed 7 is set again before each marker).
  options <- rocOptions(c("s100b", "ndka"))
  options$aucCiMethod <- "bootstrap"
  options$bootstrapSamples <- 250
  options$setSeed <- TRUE
  options$seed <- 7
  results <- jaspTools::runAnalysis(analysisName, df, options)
  rows <- getRows(results, "aucTable")
  for (marker in c("s100b", "ndka")) {
    fit <- pROC::roc(df$outcome, df[[marker]], levels = c("Good", "Poor"), direction = "<", quiet = TRUE)
    set.seed(7)
    ci <- as.numeric(pROC::ci.auc(fit, method = "bootstrap", boot.n = 250, boot.stratified = TRUE))
    expectCells(rowFor(rows, "marker", marker), c(lower = ci[1], upper = ci[3]), tolerance = 1e-12, label = marker)
  }
})

test_that("Reruns keep the bootstrap replicates until the data, the replicates or the seed change", {
  # JASP reruns an analysis with the results and the state objects of the run before, and jaspResults keeps
  # the objects whose dependencies did not change (jaspBase src/jaspResults.cpp: loadResults and
  # pruneInvalidatedData). jaspTools does not, so this test saves both between runs, as JASP does: the results
  # through jaspResults' own save location, the state objects in the file .retrieveState() reads.
  stateDir <- tempfile("rocstate")
  dir.create(stateDir)
  jaspBase:::setSaveLocation(stateDir, "jaspResults.json")
  jaspBase:::setWriteSealLocation(stateDir, "seal.txt")
  # jaspTools (since jaspTools#91) or jaspSyntax may already have its own binding in globalenv, which every later
  # run needs to save its state: keep it and put it back afterwards.
  hadStateFile <- exists(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  oldStateFile <- if (hadStateFile) get(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  assign(".requestStateFileNameNative", function() list(root = stateDir, relativePath = "state.RData"), globalenv())
  draws <- new.env()
  draws$n <- 0
  suppressMessages(trace(".rocBootstrapAucs", where = asNamespace("jaspDiagnosticAccuracy"), print = FALSE,
                         tracer = bquote(assign("n", get("n", envir = .(draws)) + 1, envir = .(draws)))))
  on.exit({
    suppressMessages(untrace(".rocBootstrapAucs", where = asNamespace("jaspDiagnosticAccuracy")))
    jaspBase:::setSaveLocation("", "")
    jaspBase:::setWriteSealLocation("", "")
    if (hadStateFile)
      assign(".requestStateFileNameNative", oldStateFile, envir = globalenv())
    else
      rm(".requestStateFileNameNative", envir = globalenv())
    unlink(stateDir, recursive = TRUE)
  }, add = TRUE)
  oldKind <- RNGkind()[3]
  on.exit(suppressWarnings(RNGkind(sample.kind = oldKind)), add = TRUE)
  suppressWarnings(RNGkind(sample.kind = "Rounding"))

  df <- asahData()
  rerun <- function(options) {
    before <- draws$n
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    state <- results[["state"]]
    save(state, file = file.path(stateDir, "state.RData"))
    list(drawn = draws$n - before, row = getRows(results, "aucTable")[[1]])
  }
  procCi <- function(direction, seed, reps, level) {
    fit <- pROC::roc(df$outcome, df$s100b, levels = c("Good", "Poor"), direction = direction, quiet = TRUE)
    set.seed(seed)
    ci <- as.numeric(pROC::ci.auc(fit, method = "bootstrap", boot.n = reps, boot.stratified = TRUE, conf.level = level))
    c(lower = ci[1], upper = ci[3])
  }

  options <- rocOptions("s100b")
  options$cutoffTable <- FALSE
  options$aucCiMethod <- "bootstrap"
  options$bootstrapSamples <- 250
  options$setSeed <- TRUE
  options$seed <- 7
  # Each step: the options changed, the number of markers bootstrapped again, and pROC's interval for s100b with
  # the direction, seed, replicates and level of that step (NULL: not checked).
  steps <- list(
    list(list(),                             1, list("<", 7, 250, 0.95)),
    list(list(rocPlot = TRUE),               0, list("<", 7, 250, 0.95)),
    list(list(ciLevel = 0.8),                0, list("<", 7, 250, 0.8)),
    list(list(aucCiMethod = "delong"),       0, NULL),
    list(list(aucCiMethod = "bootstrap"),    0, list("<", 7, 250, 0.8)),
    list(list(seed = 8),                     1, list("<", 8, 250, 0.8)),
    list(list(bootstrapSamples = 260),    1, list("<", 8, 260, 0.8)),
    list(list(direction = "lower"),          1, list(">", 8, 260, 0.8)),
    list(list(tests = c("s100b", "ndka")),   2, list(">", 8, 260, 0.8)),
    list(list(setSeed = FALSE),              2, NULL),
    list(list(seed = 9),                     0, NULL),
    list(list(setSeed = TRUE),               2, list(">", 9, 260, 0.8))
  )
  for (i in seq_along(steps)) {
    step <- steps[[i]]
    for (name in names(step[[1]]))
      options[[name]] <- step[[1]][[name]]
    got <- rerun(options)
    expect_equal(got$drawn, step[[2]], label = paste("step", i, "markers bootstrapped"))
    if (!is.null(step[[3]]))
      expectCells(got$row, do.call(procCi, step[[3]]), tolerance = 1e-12, label = paste("step", i))
  }
})

test_that("Large data (50,000 cases and 50,000 controls): every table agrees with pROC, with no missing cell", {
  # nPositive * nNegative = 2.5e9 is above 2^31 - 1, the largest integer R stores. As an integer product it would
  # be NA, and every bootstrap AUC with it. Expected values: pROC run directly on the same data (auc, var,
  # ci.auc with the bootstrap and the same seed under sample.kind "Rounding", coords, roc.test).
  oldKind <- RNGkind()[3]
  on.exit(suppressWarnings(RNGkind(sample.kind = oldKind)), add = TRUE)
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  set.seed(31)
  n <- 100000
  isCase <- rep(c(FALSE, TRUE), each = n / 2)
  df <- data.frame(outcome = factor(ifelse(isCase, "p", "n"), levels = c("n", "p")))
  df$x1 <- round(rnorm(n) + 0.5 * isCase, 2)
  df$x2 <- round(df$x1 + rnorm(n), 2)
  expect_true(as.numeric(sum(isCase)) * sum(!isCase) > 2^31)
  rocOf <- function(x) pROC::roc(df$outcome, x, levels = c("n", "p"), direction = "<", quiet = TRUE)
  fits <- list(x1 = rocOf(df$x1), x2 = rocOf(df$x2))

  options <- rocOptions(c("x1", "x2"), positiveLevel = "p")
  options$aucCiMethod      <- "bootstrap"
  options$bootstrapSamples <- 100
  options$setSeed          <- TRUE
  options$seed             <- 11
  options$coordinatesTable <- TRUE
  options$comparisonTable  <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)

  aucEl <- getTableElement(results, "aucTable")
  expect_false(grepl("could not be computed", footnoteText(aucEl), fixed = TRUE))
  cutRows <- getRows(results, "cutoffTable")
  coordRows <- getRows(results, "coordinatesTable")
  for (marker in c("x1", "x2")) {
    fit <- fits[[marker]]
    set.seed(11)
    boot <- as.numeric(pROC::ci.auc(fit, method = "bootstrap", boot.n = 100, boot.stratified = TRUE))
    auc <- as.numeric(pROC::auc(fit))
    se <- sqrt(as.numeric(pROC::var(fit)))
    expectCells(rowFor(aucEl$data, "marker", marker),
                c(nPositive = 50000, nNegative = 50000, auc = auc, se = se, lower = boot[1], upper = boot[3],
                  z = (auc - 0.5) / se), tolerance = 1e-12, label = marker)

    best <- pROC::coords(fit, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"),
                         transpose = FALSE)
    expect_equal(nrow(best), 1L, label = paste(marker, "pROC best rows"))
    expectCells(rowFor(cutRows, "marker", marker), unlist(best[1, ]), tolerance = 1e-12, label = paste(marker, "cut-off"))

    all <- pROC::coords(fit, "all", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)
    rows <- rowsFor(coordRows, "marker", marker)
    expect_equal(length(rows), nrow(all), label = paste(marker, "coordinate rows"))
    # The first and last thresholds are -Inf and Inf; the others are compared as numbers.
    got <- t(vapply(rows, function(r) suppressWarnings(as.numeric(c(cellValue(r$threshold), r$sensitivity, r$specificity))),
                    numeric(3)))
    inner <- 2:(nrow(all) - 1)
    expect_equal(unname(got[inner, ]), unname(as.matrix(all)[inner, ]), tolerance = 1e-12, label = paste(marker, "coordinates"))
    expect_equal(unname(got[, 2:3]), unname(as.matrix(all)[, 2:3]), tolerance = 1e-12, label = paste(marker, "end rows"))
  }

  test <- pROC::roc.test(fits$x1, fits$x2, method = "delong", paired = TRUE)
  expectCells(getRows(results, "comparisonTable")[[1]],
              c(n = n, difference = unname(test$estimate[1] - test$estimate[2]), lower = test$conf.int[1],
                upper = test$conf.int[2], z = unname(test$statistic), p = test$p.value),
              tolerance = 1e-9, label = "comparison")
})

test_that("Bootstrap replicate AUCs with a missing value give an empty interval, not an error", {
  # quantile() stops on a missing value. The interval is then left empty and the AUC table gives a footnote.
  info <- list(nPositive = 10, nNegative = 10)
  options <- list(aucCiMethod = "bootstrap", ciLevel = 0.95)
  expect_null(jaspDiagnosticAccuracy:::.rocAucCi(info, options, c(0.6, NA, 0.7)))
  expect_equal(jaspDiagnosticAccuracy:::.rocAucCi(info, options, c(0.6, 0.8, 0.7)),
               as.numeric(stats::quantile(c(0.6, 0.8, 0.7), c(0.025, 0.5, 0.975))))
})

test_that("A failed DeLong computation gets its own footnote, not the one about too few cases", {
  # pROC's delongPlacements checks that the mean placement value equals the AUC and stops otherwise. Here it is
  # made to stop. The AUC (pROC's) is still shown; the SE and the interval are empty, with their own footnote.
  suppressMessages(trace(".rocDelongPlacements", where = asNamespace("jaspDiagnosticAccuracy"), print = FALSE,
                         tracer = quote(stop("check failed"))))
  on.exit(suppressMessages(untrace(".rocDelongPlacements", where = asNamespace("jaspDiagnosticAccuracy"))), add = TRUE)
  df <- asahData()
  results <- jaspTools::runAnalysis(analysisName, df, rocOptions("s100b"))
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  row <- rowFor(el$data, "marker", "s100b")
  expectCells(row, c(auc = refAuc$s100b.higher[["auc"]]), tolerance = 1e-12)
  for (col in c("se", "lower", "upper", "z", "p"))
    expect_true(isEmptyCell(row[[col]]), label = paste(col, "is empty"))
  expect_match(footnoteText(el), "s100b: the standard error and the confidence interval could not be computed.", fixed = TRUE)
  expect_false(grepl("at least two cases", footnoteText(el), fixed = TRUE))
})

test_that("Paired DeLong: a variance that rounds below zero gives NaN without a warning", {
  # Placement values chosen so that the variance of the difference, computed term by term as pROC does, is
  # -2.8e-17 instead of 0. pROC's sqrt() gives NaN with a warning "NaNs produced". The module keeps NaN (the
  # table then shows empty z, p and CI, with a footnote) and gives no warning.
  X  <- c(0x1.58103e58p-1, 0x1.9a6ccf8p-6, 0x1.9aba3bp-2, 0x1.998d4b8p-3)
  Y  <- c(0x1.b68a71e6p-1, 0x1.f16a7862p-1, 0x1.4b7de4fcp-2, 0x1.7764de18p-1)
  X2 <- c(0x1.58103e5800003p-1, 0x1.9a6ccf8p-6, 0x1.9aba3b0000003p-2, 0x1.998d4b8000003p-3)
  Y2 <- c(0x1.b68a71e5ffffdp-1, 0x1.f16a786200004p-1, 0x1.4b7de4fbffffdp-2, 0x1.7764de17fffffp-1)
  # The rounding depends on the platform: sum() adds in long double where R has it, and in double where it does
  # not (macOS on Apple silicon), where this input gives exactly 0. So the variance is worked out here as the
  # module does (.rocPairedDelong), and when it is not negative, nearby inputs (the second marker moved by a few
  # units in the last place) are tried until one gives a negative variance.
  fit <- function(X, Y) list(nPositive = 4, nNegative = 4, auc = mean(X), placements = list(X = X, Y = Y, theta = mean(X)))
  variance <- function(a, b) {
    VR <- a$placements
    VS <- b$placements
    SX <- matrix(c(sum((VR$X - VR$theta) * (VR$X - VR$theta)), sum((VS$X - VS$theta) * (VR$X - VR$theta)),
                   sum((VR$X - VR$theta) * (VS$X - VS$theta)), sum((VS$X - VS$theta) * (VS$X - VS$theta))), 2) / 3
    SY <- matrix(c(sum((VR$Y - VR$theta) * (VR$Y - VR$theta)), sum((VS$Y - VS$theta) * (VR$Y - VR$theta)),
                   sum((VR$Y - VR$theta) * (VS$Y - VS$theta)), sum((VS$Y - VS$theta) * (VS$Y - VS$theta))), 2) / 3
    L <- c(1, -1)
    (L %*% (SX / 4 + SY / 4) %*% L)[[1]]
  }
  a <- fit(X, Y)
  b <- fit(X2, Y2)
  tries <- 0
  while (variance(a, b) >= 0 && tries < 5000) {
    tries <- tries + 1
    set.seed(tries)
    b <- fit(X * (1 + sample(-4:4, 4, TRUE) * 2^-52), Y * (1 + sample(-4:4, 4, TRUE) * 2^-52))
  }
  skip_if(variance(a, b) >= 0, "no input near this one gives a negative variance on this platform")
  expect_silent(test <- jaspDiagnosticAccuracy:::.rocPairedDelong(a, b, 0.95))
  expect_true(is.nan(test$lower) && is.nan(test$upper) && is.nan(test$z) && is.nan(test$p))
})

test_that("Outcome-levels error shows at most 10 levels, then 'and N more'", {
  df <- asahData()
  df$many <- factor(sprintf("L%02d", (seq_len(nrow(df)) %% 15) + 1))
  options <- rocOptions("s100b", outcome = "many", positiveLevel = "L02")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectValidationError(results)
  msg <- as.character(results[["results"]][["errorMessage"]])
  for (l in sprintf("L%02d", 1:10)) expect_match(msg, l)
  for (l in sprintf("L%02d", 11:15)) expect_false(grepl(l, msg), label = paste(l, "not listed"))
  expect_match(msg, "and 5 more")
})

test_that("Infinite values are treated as missing for that marker only, with a footnote", {
  df <- asahData()
  df$withInf <- df$s100b
  df$withInf[c(1, 5, 60)] <- c(Inf, -Inf, Inf)
  finite <- is.finite(df$withInf)
  fit <- pROC::roc(df$outcome[finite], df$withInf[finite], levels = c("Good", "Poor"), direction = "<", quiet = TRUE)
  counts <- table(df$outcome[finite])
  options <- rocOptions(c("withInf", "s100b"))
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  expectCells(rowFor(el$data, "marker", "withInf"),
              c(nPositive = counts[["Poor"]], nNegative = counts[["Good"]], auc = as.numeric(fit$auc),
                se = sqrt(pROC::var(fit, method = "delong"))))
  expectCells(rowFor(el$data, "marker", "s100b"), refAuc$s100b.higher)
  expect_match(footnoteText(el), "3 infinite values were treated as missing")
})

test_that("A marker listed twice is used once: no duplicate rows and no self-comparison", {
  options <- rocOptions(c("s100b", "s100b", "wfns"))
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  auc <- getRows(results, "aucTable")
  expect_equal(length(auc), 2L)
  expectCells(rowFor(auc, "marker", "s100b"), refAuc$s100b.higher)
  expectCells(rowFor(auc, "marker", "wfns"), refAuc$wfns.higher)
  expect_equal(length(getRows(results, "cutoffTable")), 2L)
  cmp <- getRows(results, "comparisonTable")
  expect_equal(length(cmp), 1L)
  expectCells(cmp[[1]], c(difference = -0.0923102981029811, z = -2.20898359144091))
})

# ---------------------------------------------------------------------------------------------- missing and infinite values, listwise comparison, extreme thresholds, dependencies

test_that("Infinite values are reported once: not also counted as rows with a missing value", {
  # x = 1:5, Inf, 3:7, -Inf. Hand count: 2 infinite values, no other missing value.
  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 6), levels = c("n", "p")),
                   x = c(1:5, Inf, 3:7, -Inf))
  results <- jaspTools::runAnalysis(analysisName, df, rocOptions("x", positiveLevel = "p"))
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  expectCells(rowFor(el$data, "marker", "x"), c(nPositive = 5, nNegative = 5))
  expect_match(footnoteText(el), "x: 2 infinite values were treated as missing")
  expect_false(grepl("missing value", footnoteText(el)), label = "no missing-value footnote")

  # Two more rows: a missing x (outcome present), and Inf with a missing outcome. Hand count: 2 infinite values
  # (rows 6 and 12) and 2 rows left out as missing (rows 13 and 14). Each of the 4 rows is reported once.
  df2 <- data.frame(outcome = factor(c(rep(c("n", "p"), each = 6), "n", NA), levels = c("n", "p")),
                    x = c(1:5, Inf, 3:7, -Inf, NA, Inf))
  results <- jaspTools::runAnalysis(analysisName, df2, rocOptions("x", positiveLevel = "p"))
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  expectCells(rowFor(el$data, "marker", "x"), c(nPositive = 5, nNegative = 5))
  expect_match(footnoteText(el), "x: 2 infinite values were treated as missing")
  expect_match(footnoteText(el), "x: 2 rows with a missing value were left out")
})

test_that("Comparison footnote names the listwise rows and the marker that empties a class, not another marker", {
  # x has no positive case of its own (missing for every positive row), so the rows with every marker present
  # hold 0 positive and 6 negative cases. y and z are complete. Every pair fails because of x.
  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 6), levels = c("n", "p")),
                   x = c(1:6, rep(NA, 6)), y = c(1, 3, 2, 5, 4, 6, 4, 7, 5, 8, 9, 3),
                   z = c(2, 1, 4, 3, 6, 5, 8, 7, 3, 9, 10, 6))
  options <- rocOptions(c("x", "y", "z"), positiveLevel = "p")
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "comparisonTable")
  expect_equal(length(el$data), 3L)
  for (row in el$data) {
    expect_equal(as.numeric(row$n), 6)
    expect_true(isEmptyCell(row$difference))
  }
  fn <- footnoteText(el)
  expect_match(fn, "These rows hold 0 positive and 6 negative cases")
  expect_match(fn, "x has fewer than two positive cases even on its own rows")
  expect_false(grepl("No ROC curve for y", fn), label = "y is not blamed")
  expect_false(grepl("No ROC curve for z", fn), label = "z is not blamed")
  expect_false(grepl("y has fewer", fn), label = "y is not named as a cause")

  # No single marker to blame: x is missing on positive rows 7 to 9 and y on 10 to 12. Each has 3 positive
  # cases on its own rows, but none are left when both must be present.
  df2 <- df[, c("outcome", "y", "z")]
  df2$y[10:12] <- NA
  df2$x <- c(1:6, NA, NA, NA, 7, 8, 9)
  options <- rocOptions(c("x", "y"), positiveLevel = "p")
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df2, options)
  expectNoError(results)
  fn <- footnoteText(getTableElement(results, "comparisonTable"))
  expect_match(fn, "These rows hold 0 positive and 6 negative cases")
  expect_false(grepl("even on its own rows", fn), label = "no marker named")
  expect_false(grepl("No ROC curve", fn))
})

test_that("Threshold plot: values one unit in the last place apart keep their own piece (pROC thresholds)", {
  # Cases 1 + 2^-52 and 2, controls 0 and 1, higher values positive. No double lies strictly between 1 and
  # 1 + 2^-52, so (1 + 1 + 2^-52) / 2 rounds onto one of them. Hand counts for t in (1, 1 + 2^-52]:
  # cases >= t: both, so se 1; controls < t: both, so sp 1.
  eps <- 2^-52
  info <- list(cases = c(1 + eps, 2), controls = c(0, 1), nPositive = 2, nNegative = 2)
  fit <- pROC::roc(response = c("n", "n", "p", "p"), predictor = c(0, 1, 1 + eps, 2), levels = c("n", "p"),
                   direction = "<", quiet = TRUE)
  expect_equal(fit$specificities[fit$thresholds == 1 + eps], 1)
  expect_equal(fit$sensitivities[fit$thresholds == 1 + eps], 1)

  steps <- jaspDiagnosticAccuracy:::.rocThresholdSteps(info, list(direction = "higher"), "x")
  se <- steps[steps$measure == "Sensitivity", ]
  sp <- steps[steps$measure == "Specificity", ]
  # Path rows: start, 0, 0, 1, 1, 1 + eps, 1 + eps, 2, 2, end. The piece (1, 1 + eps] runs from row 5 to row 6.
  expect_identical(sp$threshold[5:6], c(1, 1 + eps))
  expect_equal(c(se$value[5:6], sp$value[5:6]), c(1, 1, 1, 1))
  expect_equal(sp$value, c(0, 0, 0.5, 0.5, 1, 1, 1, 1, 1, 1))
  expect_equal(se$value, c(1, 1, 1, 1, 1, 1, 0.5, 0.5, 0, 0))

  # Lower values positive: case positive when x <= t, control negative when x > t. Hand counts for t in
  # [1, 1 + eps): cases <= t: none, se 0; controls > t: none, sp 0.
  low <- jaspDiagnosticAccuracy:::.rocThresholdSteps(info, list(direction = "lower"), "x")
  expect_equal(low$value[low$measure == "Sensitivity"][5:6], c(0, 0))
  expect_equal(low$value[low$measure == "Specificity"][5:6], c(0, 0))

  # Every threshold gives the counts of its open interval: the midpoint where it lies strictly between, else
  # the neighbour with the same counts (pROC's roc_utils_thresholds).
  expect_identical(jaspDiagnosticAccuracy:::.rocPieceThresholds(c(0, 1, 1 + eps, 2), "higher"),
                   c(-Inf, 0.5, 1 + eps, 1.5, Inf))
  expect_identical(jaspDiagnosticAccuracy:::.rocPieceThresholds(c(0, 1, 1 + eps, 2), "lower"),
                   c(-Inf, 0.5, 1, 1.5, Inf))
})

test_that("Threshold plot: values near the largest double keep finite axis limits", {
  big <- .Machine$double.xmax
  info <- list(cases = c(0.9 * big, big), controls = c(-big, -0.9 * big), nPositive = 2, nNegative = 2)
  for (direction in c("higher", "lower")) {
    steps <- jaspDiagnosticAccuracy:::.rocThresholdSteps(info, list(direction = direction), "x")
    expect_true(all(is.finite(steps$threshold)), label = paste(direction, "all path points finite"))
    expect_equal(range(steps$threshold), c(-big, big))
    expect_true(all(is.finite(jaspDiagnosticAccuracy:::.rocPieceThresholds(sort(c(info$cases, info$controls)),
                                                                           direction)[2:4])))
  }
  # Two values 2^14 apart near 1e20: the axis shows the threshold minus the offset 1e20, and the path runs
  # from the first to the last pretty break of 0 to 2^14 = 16384 (base R pretty(): 0, 5000, ..., 20000).
  one <- list(cases = c(1e20 + 2^14), controls = c(1e20), nPositive = 1, nNegative = 1)
  steps <- jaspDiagnosticAccuracy:::.rocThresholdSteps(one, list(direction = "higher"), "x")
  expect_identical(attr(steps, "axis")$offset, 1e20)
  expect_equal(range(steps$threshold), range(pretty(c(0, 2^14))))
  expect_true(all(c(0, 2^14) %in% steps$threshold))

  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 3), levels = c("n", "p")),
                   x = c(-big, -0.9 * big, 0, 0.5 * big, 0.9 * big, big))
  options <- rocOptions("x", positiveLevel = "p")
  options$thresholdPlot <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- findElement(results[["results"]], "thresholdPlot")
  expect_false(is.null(el))
  expect_false(identical(el[["status"]], "error"), label = "threshold plot has no error")
})

test_that("AUC table depends on the replicates and the seed only under the bootstrap", {
  deps <- jaspDiagnosticAccuracy:::.rocAucTableDependencies
  delong <- deps(list(aucCiMethod = "delong", setSeed = TRUE))
  expect_false(any(c("bootstrapSamples", "setSeed", "seed") %in% delong))
  expect_true(all(c("outcome", "positiveLevel", "tests", "direction", "aucCiMethod", "ciLevel") %in% delong))
  boot <- deps(list(aucCiMethod = "bootstrap", setSeed = TRUE))
  expect_true(all(c("aucCiMethod", "ciLevel", "bootstrapSamples", "setSeed", "seed") %in% boot))
  bootNoSeed <- deps(list(aucCiMethod = "bootstrap", setSeed = FALSE))
  expect_true(all(c("aucCiMethod", "bootstrapSamples", "setSeed") %in% bootNoSeed))
  expect_false("seed" %in% bootNoSeed)
})

test_that("Exact ties: three Youden thresholds where pROC coords('best') returns two", {
  # Direction lower: case positive when x <= t, control negative when x > t. 12 cases, 12 controls, so
  # tp * nNeg + tn * nPos = 12 * (tp + tn). Hand counts at every pROC threshold:
  #   t     -Inf 1.5 2.5 3.5 4.5 5.5 6.5 7.5 Inf
  #   tp       0   3   5   7   7   8  10  12  12
  #   tn      12  11   8   7   6   3   3   2   0
  #   tp+tn   12  14  13  14  13  11  13  14  12
  # The best is 14 (score 168) at 1.5, 3.5 and 7.5.
  cases    <- c(1, 3, 3, 5, 7, 1, 2, 6, 2, 7, 1, 6)
  controls <- c(4, 2, 8, 8, 5, 1, 2, 2, 7, 5, 5, 3)
  for (t in c(1.5, 3.5, 7.5))
    expect_equal(sum(cases <= t) + sum(controls > t), 14, label = paste("tp + tn at", t))
  for (t in c(2.5, 4.5, 5.5, 6.5))
    expect_lt(sum(cases <= t) + sum(controls > t), 14)

  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 12), levels = c("n", "p")), x = c(controls, cases))
  fit <- pROC::roc(df$outcome, df$x, levels = c("n", "p"), direction = ">", quiet = TRUE)
  best <- pROC::coords(fit, "best", best.method = "youden", ret = "threshold", transpose = FALSE)
  expect_equal(sort(best$threshold), c(3.5, 7.5))   # pROC misses 1.5 on a floating-point near-tie

  options <- rocOptions("x", positiveLevel = "p")
  options$direction <- "lower"
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  rows <- getRows(results, "cutoffTable")
  expect_equal(length(rows), 3L)
  expect_equal(sort(vapply(rows, function(r) as.numeric(cellValue(r$threshold)), 0)), c(1.5, 3.5, 7.5))
  for (r in rows)
    expect_equal(as.numeric(r$youden), 14 / 12 - 1, tolerance = 1e-12)
})

# ---------------------------------------------------------------------------------------------- display: p values, threshold digits, plots

# Expected values below come from jaspBase's source, hand arithmetic, base R or pROC called directly.

schemaField <- function(results, table, column) {
  fields <- getTableElement(results, table)[["schema"]][["fields"]]
  hit <- Filter(function(f) identical(f[["name"]], column), fields)
  testthat::expect_equal(length(hit), 1L, label = paste(table, column, "in the schema"))
  if (length(hit) == 0) list() else hit[[1]]
}

test_that("Every p column uses JASP's p-value format, so a tiny p shows as < .001", {
  # jaspBase R/zzzWrappers.R (addColumnInfo, commit 5038e41): type "pvalue" gets the format "dp:3;p:.001".
  options <- rocOptions(c("s100b", "wfns"))
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  for (table in c("aucTable", "comparisonTable")) {
    field <- schemaField(results, table, "p")
    expect_identical(field[["type"]], "pvalue", label = paste(table, "p type"))
    expect_identical(field[["format"]], "dp:3;p:.001", label = paste(table, "p format"))
  }
})

test_that("A p that underflows to 0 gets a footnote", {
  # 3000 controls 0, 1, ..., 2999 and 3000 cases 2000.5, ..., 4999.5. Case 2000.5 + j is below 999 - j controls
  # (j < 999), so 999 * 1000 / 2 pairs are discordant and AUC = 1 - (999 * 1000 / 2) / 3000^2. With a small
  # DeLong SE, z is far beyond 38.5, where 2 * pnorm(-z) is 0 in double precision.
  controls <- 0:2999
  cases    <- 2000.5 + 0:2999
  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 3000), levels = c("n", "p")), x = c(controls, cases))
  fit <- pROC::roc(df$outcome, df$x, levels = c("n", "p"), direction = "<", quiet = TRUE)
  expect_equal(as.numeric(fit$auc), 1 - (999 * 1000 / 2) / 3000^2)
  z <- (as.numeric(fit$auc) - 0.5) / sqrt(pROC::var(fit, method = "delong"))
  expect_gt(z, 40)
  expect_identical(2 * stats::pnorm(-z), 0)

  options <- rocOptions("x", positiveLevel = "p")
  options$cutoffTable <- FALSE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  expect_equal(as.numeric(el[["data"]][[1]][["p"]]), 0)
  expect_match(footnoteText(el), "below the smallest positive number R can store", fixed = TRUE)
})

# Each finite threshold is a midpoint between two neighbouring observed values. The digits are the fewest (4 to
# 15) with which the rounded threshold lies strictly between those two values. Hand reasoning:
# fine: values 10.001, 10.003, ..., 10.019, thresholds 10.002, ..., 10.018. With 4 digits 10.002 shows as
#   10.00, below 10.001; with 5 it shows as 10.002. So sf:5.
# coarse: values 1, ..., 10, thresholds 1.5, ..., 9.5: 4 digits show them exactly. So sf:4.
# tiny: values 1 + k * 1e-12, thresholds about 1 + (k + 0.5) * 1e-12. With 13 digits (steps of 1e-12) the
#   second threshold, the double 1.00000000000150013..., shows as 1.000000000002, above its upper value, the
#   double 1.00000000000199995... (sprintf("%.25f")). With 14 digits (steps of 1e-13) every threshold shows
#   as 1.0000000000005, 1.0000000000015 and so on, strictly between its values. So sf:14.
# tooClose: values 1 + k * 1e-15: the thresholds need 16 digits, so the cap of 15 applies, with a footnote.
coordinatesDigitsData <- function() {
  data.frame(outcome = factor(rep(c("n", "p"), 5), levels = c("n", "p")), fine = 10.001 + 0.002 * (0:9),
             coarse = 1:10, tiny = 1 + (0:9) * 1e-12, tooClose = 1 + (0:9) * 1e-15)
}

# Runs the coordinates table for the markers and checks the digits of every threshold cell and the footnote.
checkCoordinatesDigits <- function(expected, footnoted) {
  options <- rocOptions(names(expected), positiveLevel = "p")
  # The markers are continuous, so scale, as in JASP. Without a type the form pipeline of jaspTools (since
  # jaspTools#91) guesses one, and it reads tiny and tooClose as ordinal columns with the single label "1".
  options$tests.types <- as.list(rep("scale", length(expected)))
  options$coordinatesTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, coordinatesDigitsData(), options)
  expectNoError(results)
  expect_identical(schemaField(results, "coordinatesTable", "threshold")[["type"]], "mixed")
  el <- getTableElement(results, "coordinatesTable")
  rows <- el[["data"]]
  for (m in names(expected)) {
    mine <- rowsFor(rows, "marker", m)
    # 10 values give 9 midpoints plus -Inf and Inf.
    expect_equal(length(mine), 11L, label = paste(m, "rows"))
    for (r in mine) {
      expect_identical(r[["threshold"]][["type"]], "number", label = paste(m, "cell type"))
      expect_identical(r[["threshold"]][["format"]], expected[[m]], label = paste(m, "cell format"))
    }
  }
  if (length(footnoted) > 0)
    expectNoFootnoteOnMixedColumn(el, "coordinatesTable")
  fn <- footnoteText(el)
  for (m in names(expected)) {
    if (m %in% footnoted)
      expect_match(fn, paste0(m, ": the thresholds are rounded for display"), fixed = TRUE)
    else
      expect_false(grepl(paste0(m, ": the thresholds are rounded"), fn, fixed = TRUE), label = paste(m, "no footnote"))
  }
  rows
}

test_that("Coordinates thresholds get enough significant digits per marker to show them between their values", {
  expect_identical(signif(10.002, 4), 10)
  expect_identical(signif(10.002, 5), 10.002)
  rows <- checkCoordinatesDigits(c(fine = "sf:5", coarse = "sf:4"), footnoted = character(0))
  # The values are unchanged: the fine marker's finite thresholds are the midpoints 10.002, ..., 10.018.
  fineValues <- vapply(rowsFor(rows, "marker", "fine"), function(r) as.character(cellValue(r[["threshold"]])), "")
  finiteFine <- suppressWarnings(as.numeric(fineValues))
  finiteFine <- sort(finiteFine[is.finite(finiteFine)])
  expect_equal(finiteFine, 10.002 + 0.002 * (0:8), tolerance = 1e-12)
})

test_that("Coordinates thresholds of values 1e-12 and 1e-15 apart: 14 digits, and the cap of 15 with a footnote", {
  # Skipped while the data bridge of jaspTools' form pipeline turns these values into 1 (bridgeKeepsStep in
  # helper-rocCurve.R; https://github.com/onetrickpony1/jaspDiagnosticAccuracy/actions/runs/47011196724).
  skipIfBridgeLosesStep(1e-12)
  skipIfBridgeLosesStep(1e-15)
  checkCoordinatesDigits(c(fine = "sf:5", coarse = "sf:4", tiny = "sf:14", tooClose = "sf:15"), footnoted = "tooClose")
})

test_that("Coordinates thresholds near 1e10 and near timestamps get enough digits", {
  # big: values 1e10, 1e10 + 1, 1e10 + 2, 1e10 + 3; thresholds 1e10 + 0.5 and so on. With 11 digits (steps
  #   of 1) 10000000000.5 is exactly halfway and JASP rounds it away from zero, onto 10000000001, one of its
  #   values. With 12 digits (steps of 0.1) it shows exactly. So sf:12 (the old cap of 10 showed all as 1e10).
  # stamp: values 1.7e12, 1.7e12 + 1000, 1.7e12 + 2000; thresholds 1.7e12 + 500 and + 1500. With 10 digits
  #   (steps of 1000) 1700000000500 is halfway and rounds up onto 1700000001000, a value. With 11 digits (steps
  #   of 100) it shows exactly. So sf:11.
  df <- data.frame(outcome = factor(c("n", "p", "n", "p"), levels = c("n", "p")),
                   big = 1e10 + 0:3, stamp = 1.7e12 + c(0, 1000, 2000, 2000))
  options <- rocOptions(c("big", "stamp"), positiveLevel = "p")
  options$coordinatesTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  rows <- getRows(results, "coordinatesTable")
  expected <- c(big = "sf:12", stamp = "sf:11")
  for (m in names(expected)) {
    mine <- rowsFor(rows, "marker", m)
    expect_true(length(mine) > 0, label = paste(m, "rows"))
    for (r in mine)
      expect_identical(r[["threshold"]][["format"]], expected[[m]], label = paste(m, "cell format"))
  }
})

test_that("JASP's rounding is mirrored exactly: halfway goes away from zero on the exact double", {
  # JASP formats sf with Intl.NumberFormat (rounding mode halfExpand) or toExponential, both on the exact value
  # of the double. 0.125 and 2000.5 are exact doubles, so they are exactly halfway: 0.13 and 2001 at 2 and 4
  # digits, and -0.13 for -0.125. R's signif() gives 0.12 for 0.125. 2.675 is the double
  # 2.67499999999999982236431605997495353221893310546875, below halfway, so 2.67 at 3 digits.
  shown <- function(x, d) {
    r <- jaspDiagnosticAccuracy:::.rocRoundDecimal(jaspDiagnosticAccuracy:::.rocDecimal(x), d)
    r$sign * r$head * 10^(r$exp - 14)
  }
  expect_identical(signif(0.125, 2), 0.12)
  expect_equal(shown(0.125, 2), 0.13, tolerance = 1e-15)
  expect_equal(shown(-0.125, 2), -0.13, tolerance = 1e-15)
  expect_equal(shown(2000.5, 4), 2001)
  expect_identical(sprintf("%.50f", 2.675), "2.67499999999999982236431605997495353221893310546875")
  expect_equal(shown(2.675, 3), 2.67, tolerance = 1e-15)
  expect_equal(shown(9999.5, 4), 10000)
  expect_equal(shown(0, 4), 0)

  # Below 10^d JASP uses Intl.NumberFormat, which rounds the shortest decimal that reads back as the same
  # double, halfway away from zero. 1234.55 is the double 1234.549999999999954525..., but its shortest decimal
  # is "1234.55", so 5 digits give 1234.6 (toExponential(4) gives 1.2345e+3). 1.005 (the double
  # 1.00499999999999989...) gives 1.01 at 3 digits; toPrecision(3) gives 1.00.
  shownIntl <- function(x, d) {
    r <- jaspDiagnosticAccuracy:::.rocRoundDecimal(jaspDiagnosticAccuracy:::.rocShortestDecimal(x), d)
    r$sign * r$head * 10^(r$exp - 14)
  }
  expect_identical(sprintf("%.30f", 1234.55), "1234.549999999999954525264911353588")
  expect_equal(shown(1234.55, 5), 1234.5, tolerance = 1e-15)
  expect_equal(shownIntl(1234.55, 5), 1234.6, tolerance = 1e-15)
  expect_equal(shownIntl(-1234.55, 5), -1234.6, tolerance = 1e-15)
  expect_equal(shownIntl(1.005, 3), 1.01, tolerance = 1e-15)
  expect_equal(shown(1.005, 3), 1, tolerance = 1e-15)
  expect_equal(shownIntl(0.1 + 0.2, 15), 0.3, tolerance = 1e-15)  # shortest "0.30000000000000004"
  # The shortest decimals "1234.55", "0.30000000000000004", "5e-324" and "1e+300": the first 15 digits, the 16th
  # digit, and whether any digit after the 15th is non-zero.
  # 1e300 is written in hex (the double nearest 1e300): R on macOS (Apple silicon), which has no long double,
  # parses the literal 1e300 as a different double.
  sd <- jaspDiagnosticAccuracy:::.rocShortestDecimal(c(1234.55, 0.1 + 0.2, 5e-324, 0x1.7e43c8800759cp+996))
  expect_identical(sd$head, c(123455000000000, 300000000000000, 500000000000000, 100000000000000))
  expect_identical(sd$following, c(0L, 0L, 0L, 0L))
  expect_identical(sd$tail, c(FALSE, TRUE, FALSE, FALSE))
  expect_identical(sd$exp, c(3L, -1L, -324L, 300L))
})

test_that("Threshold digits: a threshold must show between its values under the rounding JASP uses", {
  # 1234.55 between 1234.5 and 1234.6 is below 10^5 and 1e6, so JASP uses Intl.NumberFormat. At 5 digits Intl
  # (shortest "1234.55", halfway, away from zero) gives 1234.6, on the upper value. At 6 digits it gives
  # 1234.55. So 6.
  expect_identical(jaspDiagnosticAccuracy:::.rocThresholdDigits(1234.55, c(1234.5, 1234.6)),
                   list(digits = 6L, exact = TRUE))
  # 1.0045 is the double 1.00449999999999994848... (sprintf("%.25f")), shortest "1.0045". Between 1.0039 and
  # 1.00455, at 4 digits the exact digits would give 1.004 (between), but Intl, which JASP uses here, gives 1.005
  # (above 1.00455). At 5 digits Intl gives 1.0045. So 5: a check with the exact digits would stop at 4.
  expect_identical(sprintf("%.25f", 1.0045), "1.0044999999999999484856517")
  expect_identical(jaspDiagnosticAccuracy:::.rocThresholdDigits(1.0045, c(1.0039, 1.00455)),
                   list(digits = 5L, exact = TRUE))
  # 12345.5 between 12345 and 12346: at 4 digits it is at or above 10^4, so JASP uses toExponential, which gives
  # 1.235e+4, above 12346. At 5 digits it is below 10^5 and 1e6, so Intl: exactly halfway, away from zero, so
  # 12346, a value. At 6 digits it shows as 12345.5. So 6.
  expect_identical(jaspDiagnosticAccuracy:::.rocThresholdDigits(12345.5, c(12345, 12346)),
                   list(digits = 6L, exact = TRUE))
})

test_that("Cut-off thresholds get the digits that show them between their values (ties and a halfway case)", {
  # Controls 1, 1234.5, 1234.6; cases 1234.6, 1234.7, 3000; higher values positive. 3 cases and 3 controls, so
  # Youden ranks thresholds by tp + tn. Hand counts at pROC's thresholds:
  #   t       617.75  1234.55  1234.65  2117.35
  #   tp + tn  3 + 1    3 + 2    2 + 3    1 + 3
  # So 1234.55 and 1234.65 tie. With 4 digits both show as 1235. With 5, 1234.55 shows as 1234.6 in JASP
  # (Intl.NumberFormat rounds the shortest decimal "1234.55" halfway up), one of its values; toExponential
  # would give 1234.5, the other. With 6 both show exactly. So sf:6.
  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 3), levels = c("n", "p")),
                   x = c(1, 1234.5, 1234.6, 1234.6, 1234.7, 3000))
  options <- rocOptions("x", positiveLevel = "p")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  expect_identical(schemaField(results, "cutoffTable", "threshold")[["type"]], "mixed")
  rows <- getRows(results, "cutoffTable")
  expect_equal(length(rows), 2L)
  expect_equal(sort(vapply(rows, function(r) cellValue(r[["threshold"]]), 0)), c(1234.55, 1234.65))
  for (r in rows)
    expect_identical(r[["threshold"]][["format"]], "sf:6")

  # One control at 2000.4, one case at 2000.6: the threshold 2000.5 is exactly halfway at 4 digits and shows as
  # 2001, above the case. With 5 digits it shows as 2000.5. So sf:5.
  df2 <- data.frame(outcome = factor(c("n", "p"), levels = c("n", "p")), x = c(2000.4, 2000.6))
  results <- jaspTools::runAnalysis(analysisName, df2, options)
  expectNoError(results)
  row <- getRows(results, "cutoffTable")[[1]]
  expect_equal(cellValue(row[["threshold"]]), 2000.5)
  expect_identical(row[["threshold"]][["format"]], "sf:5")

  # A threshold you type is shown with all its digits: 1234.5678 has 8 significant digits.
  options$cutoffCriterion <- "threshold"
  options$thresholdValue <- 1234.5678
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  row <- getRows(results, "cutoffTable")[[1]]
  expect_equal(cellValue(row[["threshold"]]), 1234.5678)
  expect_identical(row[["threshold"]][["format"]], "sf:8")
})

test_that("Cut-off table: thresholds that even 15 digits cannot show get a footnote naming the marker", {
  # Skipped while the data bridge of jaspTools' form pipeline turns 1 + k * 1e-15 into 1 (bridgeKeepsStep in
  # helper-rocCurve.R; https://github.com/onetrickpony1/jaspDiagnosticAccuracy/actions/runs/47011196724).
  skipIfBridgeLosesStep(1e-15)
  # Values 1 + k * 1e-15 for k = 0, ..., 3, controls k = 0, 2 and cases k = 1, 3: the finite Youden thresholds
  # lie about 0.5e-15 from their values and need 16 significant digits.
  df <- data.frame(outcome = factor(c("n", "p", "n", "p"), levels = c("n", "p")), close = 1 + (0:3) * 1e-15)
  options <- rocOptions("close", positiveLevel = "p")
  # Scale, as in JASP: without a type the form pipeline of jaspTools reads it as one ordinal label "1".
  options$tests.types <- list("scale")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "cutoffTable")
  finite <- Filter(function(r) is.finite(as.numeric(cellValue(r[["threshold"]]))), el[["data"]])
  expect_true(length(finite) > 0)
  for (r in el[["data"]])
    expect_identical(r[["threshold"]][["format"]], "sf:15")
  expect_match(footnoteText(el), "close: the thresholds are rounded for display", fixed = TRUE)
  expectNoFootnoteOnMixedColumn(el, "cutoffTable rounded")
})

test_that("Coordinates table: a marker without a curve has an empty threshold cell", {
  df <- asahData()
  df$constant <- 1
  options <- rocOptions(c("wfns", "constant"))
  options$coordinatesTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  row <- rowFor(getRows(results, "coordinatesTable"), "marker", "constant")
  expect_true(isEmptyCell(cellValue(row[["threshold"]])))
})

plotObject <- function(results, name) {
  el <- findElement(results[["results"]], name)
  testthat::expect_false(is.null(el), label = paste(name, "exists"))
  testthat::expect_false(identical(el[["status"]], "error"), label = paste(name, "has no error"))
  materializePlot(results[["state"]][["figures"]][[el[["data"]]]][["obj"]])
}

test_that("Plots render without captions, and a marker without a curve is left out", {
  # JASP's own plots carry no text inside the image. A marker without a curve is left out of both plots; the
  # AUC table names it in a footnote on its row.
  df <- asahData()
  df$beta <- ifelse(df$outcome == "Poor", NA, df$ndka)
  options <- rocOptions(c("s100b", "beta"))
  options$rocPlot <- TRUE
  options$thresholdPlot <- TRUE
  for (criterion in c("youden", "threshold")) {
    options$cutoffCriterion <- criterion
    options$thresholdValue <- 0.2
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    for (name in c("rocPlot", "thresholdPlot")) {
      p <- plotObject(results, name)
      expect_true(ggplot2::is_ggplot(p), label = paste(name, "is a ggplot"))
      expect_silent(ggplot2::ggplotGrob(p))
      expect_null(p$labels$caption, label = paste(name, criterion, "caption"))
      expect_identical(levels(p$data$marker), "s100b", label = paste(name, "markers drawn"))
    }
    # Two markers were asked for, so the ROC plot keeps its legend: the remaining curve is named.
    built <- ggplot2::ggplot_build(plotObject(results, "rocPlot"))
    expect_identical(built$plot$theme$legend.position, "right")
    expect_identical(unname(built$plot$scales$get_scales("colour")$get_labels()), "s100b")
    expect_match(footnoteText(getTableElement(results, "aucTable")),
                 "No ROC curve for beta: it needs at least one complete case in each class.", fixed = TRUE)
  }
})

test_that("ROC plot: tied cut-offs each get a circle", {
  # x = 1, 2, 3, 4 with cases at 2 and 4 (higher positive): by hand, Youden is 0.5 at 1.5 (tp 2, tn 1) and at
  # 3.5 (tp 1, tn 2), below that elsewhere. So two circles: (1 - sp, se) = (0.5, 1) and (0, 0.5).
  df <- data.frame(outcome = factor(c("n", "p", "n", "p"), levels = c("n", "p")), x = 1:4)
  options <- rocOptions("x", positiveLevel = "p")
  options$rocPlot <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  built <- ggplot2::ggplot_build(plotObject(results, "rocPlot"))
  pts <- Filter(function(d) "shape" %in% names(d) && all(d$shape == 21), built$data)
  expect_equal(length(pts), 1L)
  got <- pts[[1]][order(pts[[1]]$x), c("x", "y")]
  expect_equal(unname(as.matrix(got)), rbind(c(0, 0.5), c(0.5, 1)))
})

# The rightmost column with ink in the top quarter (the legend) of a plot drawn the way JASP draws it: jaspBase's
# decodeplot builds it on a png() device and writeImageJaspResults draws it on a ragg device (300 ppi), here
# ragg's capture device. extra adds that many points of right margin and plot width, so the panel and legend
# stay where they are and only the room at the right grows.
legendInkRight <- function(p, width, height, extra = 0) {
  if (extra > 0) {
    right <- p$theme$plot.margin[2]
    testthat::expect_equal(grid::unitType(right), "points")
    p <- p + ggplot2::theme(plot.margin = ggplot2::margin(r = as.numeric(right) + extra))
  }
  g <- jaspBase:::decodeplot(p)
  ppi <- 300
  cap <- ragg::agg_capture(width = (width + extra) * ppi / 96, height = height * ppi / 96, res = 72 * ppi / 96)
  on.exit(grDevices::dev.off())
  grid::grid.draw(g)
  img <- cap(native = FALSE)
  top <- img[seq_len(nrow(img) %/% 4), , drop = FALSE]
  rgb <- grDevices::col2rgb(top, alpha = TRUE)
  ink <- matrix(rgb["alpha", ] > 0 & colSums(rgb[1:3, , drop = FALSE]) < 600, nrow = nrow(top))
  max(which(colSums(ink) > 0))
}

test_that("ROC plot: the legend shows marker names in full, and the plot grows for long names", {
  testthat::skip_if_not_installed("ragg")
  # Names of 1, 7, 15 and 30 characters, and names with letters outside ASCII. Each plot is also drawn with 200
  # points more room at the right: if nothing is cut off, the legend's ink ends at the same column.
  df0 <- asahData()
  nameSets <- list(c("A", "B"), c("markerA", "markerB"), c("serum_ferritin1", "serum_ferritin2"),
                   c("a_very_long_marker_name_here_1", "a_very_long_marker_name_here_2", "a_very_long_marker_name_here_3"),
                   c("Ferritinkonzentration \u00e4\u00f6\u00fc\u00df \u00e9", "\u0412\u0438\u0442\u0430\u043c\u0438\u043d D"))
  widths <- numeric(0)
  for (names in nameSets) {
    df <- data.frame(outcome = df0$outcome)
    for (i in seq_along(names)) df[[names[i]]] <- df0[[c("s100b", "ndka", "wfns")[i]]]
    options <- rocOptions(names)
    options$rocPlot <- TRUE
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    el <- findElement(results[["results"]], "rocPlot")
    p <- plotObject(results, "rocPlot")
    label <- paste(names, collapse = " ")
    # Up to 4 pixels (about 1 point) apart: the wider device rounds to whole pixels differently. A cut-off letter
    # is about 30 pixels.
    expect_gte(legendInkRight(p, el$width, el$height), legendInkRight(p, el$width, el$height, extra = 200) - 4,
               label = paste(label, "legend ink ends at"))
    widths[label] <- el$width
  }
  expect_equal(unname(widths[1:2]), c(520, 520))
  expect_true(all(diff(widths[2:4]) > 0), label = "the plot grows with the name length")
})

test_that("ROC plot chance line runs from (0, 0) to (1, 1) only", {
  options <- rocOptions("s100b")
  options$rocPlot <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  built <- ggplot2::ggplot_build(plotObject(results, "rocPlot"))
  segments <- Filter(function(d) all(c("xend", "yend") %in% names(d)), built$data)
  expect_equal(length(segments), 1L)
  expect_equal(unlist(segments[[1]][1, c("x", "y", "xend", "yend")], use.names = FALSE), c(0, 0, 1, 1))
})

test_that("Threshold plot: each panel's x axis runs from the first to the last pretty break of its data", {
  # As jaspLearnBayes .bcFillPlotTestCharacteristics (commit 700b1e7): breaks = pretty() of the data range with
  # the default n, limits = range(breaks), ggplot2's default 5% expansion. The expected breaks come from base
  # R pretty() on the range of each marker's values: s100b 0.03 to 2.07 gives 0, 0.5, ..., 2.5 (before this
  # change the axis ran from -1 to 3).
  df <- asahData()
  expect_equal(pretty(c(0.03, 2.07)), seq(0, 2.5, by = 0.5))
  for (tests in list(c("s100b", "ndka", "wfns"), "ndka")) {
    options <- rocOptions(tests)
    options$cutoffTable <- FALSE
    options$thresholdPlot <- TRUE
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    p <- plotObject(results, "thresholdPlot")
    expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomRangeFrame"), TRUE)), label = "rangeframe")
    built <- ggplot2::ggplot_build(p)
    for (k in seq_along(tests)) {
      x <- df[[tests[k]]][!is.na(df$outcome)]
      wanted <- pretty(range(x, na.rm = TRUE))
      pp <- built$layout$panel_params[[k]]
      breaks <- pp$x$breaks
      breaks <- breaks[!is.na(breaks)]
      shown  <- pp$x$continuous_range
      unpadded <- shown + c(1, -1) * diff(shown) * 0.05 / 1.1
      label <- paste(paste(tests, collapse = " "), tests[k])
      expect_equal(breaks, wanted, tolerance = 1e-9, label = paste(label, "breaks"))
      expect_equal(unpadded, range(wanted), tolerance = 1e-9, label = paste(label, "limits"))
    }
  }
})

test_that("Threshold plot: when the tick labels of pretty() would not fit, fewer breaks are asked for", {
  # Values from -3e300 to 4e300: base R pretty() with its default n = 5 gives 8 breaks, -3e+300 to 4e+300,
  # with 50 characters of labels plus 2 per label, more than the 48 that fit. With n = 4 it gives 5 breaks,
  # -4e+300 to 4e+300, 31 characters plus 10.
  lim <- c(-3e300, 4e300)
  # Where R has long doubles. Without them (macOS on Apple silicon) pretty() gives the 5 breaks of n = 4 already,
  # which fit, and the module keeps them: the checks after this one hold on both.
  if (capabilities("long.double"))
    expect_equal(length(pretty(lim)), 8L)
  expect_equal(pretty(lim, n = 4), c(-4e300, -2e300, 0, 2e300, 4e300))
  expect_equal(jaspDiagnosticAccuracy:::.rocPrettyBreaks(lim), pretty(lim, n = 4))
  # aSAH ndka (3.01 to 419.19) keeps the default: 0, 100, ..., 500.
  expect_equal(jaspDiagnosticAccuracy:::.rocPrettyBreaks(c(3.01, 419.19)), seq(0, 500, by = 100))
})

test_that("Threshold plot: a tiny spread at a large magnitude is shown against threshold minus an offset", {
  # 1e15 plus whole numbers within about 10: the spread is about 2e-14 of the size, below what ggplot2 can
  # show (scales::zero_range collapses the axis). The axis shows the threshold minus 1e15, with breaks from
  # pretty() of that range. Timestamps 1.7e12 plus whole numbers within about 4000: labels of the raw values
  # would all read 1.7e+12. Both need distinct tick labels.
  set.seed(5)
  z <- c(rnorm(30), rnorm(30, 1))
  y <- factor(rep(c("n", "p"), each = 30), levels = c("n", "p"))
  cluster <- 1e15 + round(z * 3)
  stamp   <- 1.7e12 + round(z * 1000)
  # Negative values: the axis shows the threshold plus a round number (-1e15 subtracted).
  for (case in list(list(x = cluster, offset = 1e15, title = "Threshold − 1e+15"),
                    list(x = stamp, offset = 1.7e12, title = "Threshold − 1.7e+12"),
                    list(x = -cluster, offset = -1e15, title = "Threshold + 1e+15"))) {
    df <- data.frame(outcome = y, x = case$x)
    options <- rocOptions("x", positiveLevel = "p")
    options$cutoffTable <- FALSE
    options$thresholdPlot <- TRUE
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    p <- plotObject(results, "thresholdPlot")
    expect_identical(p$scales$get_scales("x")$name, case$title)
    built <- ggplot2::ggplot_build(p)
    pp <- built$layout$panel_params[[1]]
    wanted <- pretty(range(case$x - case$offset))
    expect_equal(pp$x$breaks[!is.na(pp$x$breaks)], wanted, label = paste(case$title, "breaks"))
    labels <- pp$x$get_labels()
    labels <- labels[!is.na(labels)]
    expect_equal(anyDuplicated(labels), 0L, label = paste(case$title, "distinct labels"))
    expect_silent(ggplot2::ggplotGrob(p))
  }

  # Two panels: the offset goes into the panel title.
  df <- data.frame(outcome = y, x = cluster, z = z)
  options <- rocOptions(c("x", "z"), positiveLevel = "p")
  options$cutoffTable <- FALSE
  options$thresholdPlot <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  p <- plotObject(results, "thresholdPlot")
  expect_identical(levels(p$data$marker), c("x (Threshold − 1e+15)", "z"))
  expect_identical(p$scales$get_scales("x")$name, "Threshold")
})

test_that("An ordinal marker with text labels uses its level order, with a footnote", {
  # Levels low < mid < high are used as 1, 2, 3. Expected AUC and SE from pROC on those codes directly.
  codes <- c(1, 2, 2, 3, 1, 1, 2, 3, 3, 3)
  out   <- factor(rep(c("n", "p"), each = 5), levels = c("n", "p"))
  df <- data.frame(outcome = out, grade = factor(c("low", "mid", "high")[codes], levels = c("low", "mid", "high"),
                                                 ordered = TRUE))
  fit <- pROC::roc(out, codes, levels = c("n", "p"), direction = "<", quiet = TRUE)
  options <- rocOptions("grade", positiveLevel = "p")
  # Ordinal, as in JASP: without a type the form pipeline of jaspTools (since jaspTools#91) reads it as scale,
  # and the text labels become missing values.
  options$tests.types <- list("ordinal")
  options$cutoffTable <- FALSE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  expectCells(rowFor(el[["data"]], "marker", "grade"),
              c(auc = as.numeric(fit$auc), se = sqrt(pROC::var(fit, method = "delong"))), tolerance = 1e-12)
  expect_match(footnoteText(el), "grade has text labels. Its level order (1, 2, ...) is used as the marker value.",
               fixed = TRUE)
})

test_that("AUC table: a zero DeLong SE leaves z and p empty, with a footnote", {
  # Controls 1, 2, 3 and cases 4, 5, 6 (higher positive): every case is above every control, so every
  # placement value is 1, both DeLong variance terms are 0 and the SE is 0 (hand reasoning). AUC = 1.
  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 3), levels = c("n", "p")), x = 1:6)
  fit <- pROC::roc(df$outcome, df$x, levels = c("n", "p"), direction = "<", quiet = TRUE)
  expect_warning(v <- pROC::var(fit, method = "delong"), "AUC == 1 is always 0", fixed = TRUE)
  expect_equal(v, 0)
  options <- rocOptions("x", positiveLevel = "p")
  options$cutoffTable <- FALSE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  el <- getTableElement(results, "aucTable")
  row <- el$data[[1]]
  expect_equal(as.numeric(row$auc), 1)
  expect_equal(as.numeric(row$se), 0)
  expect_true(isEmptyCell(row$z))
  expect_true(isEmptyCell(row$p))
  expect_match(footnoteText(el), "When the DeLong standard error is zero (the classes do not overlap), z and p are not defined.",
               fixed = TRUE)
})

test_that("Plots: when no marker has a curve, both plots show an error message", {
  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 3), levels = c("n", "p")), k = 1)
  options <- rocOptions("k", positiveLevel = "p")
  options$rocPlot <- TRUE
  options$thresholdPlot <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  for (name in c("rocPlot", "thresholdPlot")) {
    el <- findElement(results[["results"]], name)
    expect_identical(el[["status"]], "error", label = paste(name, "status"))
    expect_match(paste(unlist(el[["error"]]), collapse = " "),
                 "No marker has an ROC curve. See the footnotes of the AUC table.", fixed = TRUE, label = name)
  }
})

# ---------------------------------------------------------------------------------------------- threshold plot offsets, plot notes, exact decimals

# Every expected value below comes from hand reasoning, base R or pROC called directly.

test_that("Threshold plot: values next to the largest double get a finite offset", {
  # x = max * (1 - k * 1e-12), k = 0, ..., 5, with max the largest double: they span about 9e296, below 1e-5 of
  # their size, so the axis gets an offset. The step is 10^(ceiling(log10(9e296)) + 1) = 1e298, and the middle
  # over the step is 17976931348.58 (max is 1.7976931348623157e308). Rounding gives 17976931349e298, above the
  # largest double, so Inf. Rounding toward zero gives 17976931348e298, which prints as 1.7976931348e+308.
  big <- .Machine$double.xmax
  x <- big * (1 - (0:5) * 1e-12)
  axis <- jaspDiagnosticAccuracy:::.rocThresholdAxis(sort(x))
  expect_true(is.finite(axis$offset))
  expect_identical(format(axis$offset, digits = 15), "1.7976931348e+308")
  expect_true(all(is.finite(axis$breaks)) && length(axis$breaks) >= 2)

  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 3), levels = c("n", "p")), x = x)
  options <- rocOptions("x", positiveLevel = "p")
  options$cutoffTable <- FALSE
  options$thresholdPlot <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  p <- plotObject(results, "thresholdPlot")
  expect_identical(p$scales$get_scales("x")$name, "Threshold − 1.7976931348e+308")
  expect_true(all(is.finite(p$data$threshold)))
  # The values minus the offset span the same 9e296 or so: not one vertical line.
  expect_gt(diff(range(p$data$threshold)), 8e296)
})

test_that("Threshold plot: the offset in the axis title is the number subtracted", {
  # v = 1e-10 + k * 2^-86, k = 0, ..., 5. 2^-34 <= 1e-10 < 2^-33, so one unit in the last place of 1e-10 is
  # 2^-86 and the values are 1e-10 and its next five doubles. They span 5 * 2^-86 (about 6.5e-26), so the step
  # is 1e-24 and the nearest multiple of the step is about 1e14 * 1e-24, which as a double is not 1e-10. The
  # title states "1e-10", so 1e-10 itself is subtracted, and the values become exactly k * 2^-86.
  v <- 1e-10 + (0:5) * 2^-86
  expect_identical(v[1], 1e-10)
  expect_false(identical(1e14 * 1e-24, 1e-10))
  axis <- jaspDiagnosticAccuracy:::.rocThresholdAxis(v)
  expect_identical(axis$offset, 1e-10)
  expect_identical(jaspDiagnosticAccuracy:::.rocOffsetText(axis$offset), "Threshold − 1e-10")
  info <- list(cases = v[c(2, 4, 6)], controls = v[c(1, 3, 5)], nPositive = 3, nNegative = 3)
  steps <- jaspDiagnosticAccuracy:::.rocThresholdSteps(info, list(direction = "higher"), "x")
  path <- steps$threshold[steps$measure == "Sensitivity"]
  expect_identical(path[2:13], rep((0:5) * 2^-86, each = 2))
})

test_that("Threshold plot: a tiny negative minimum still gives plain tick labels", {
  # x = -1e-14, 0.2, ..., 1. Base R pretty() of that range has the step 0.2, but its breaks carry rounding noise
  # (-1e-14 and 0.19999999999999202), which print in exponent form. The cleaned breaks are 0, 0.2, ..., 1, and
  # the axis still reaches the smallest value, -1e-14.
  x <- c(-1e-14, 0.2, 0.4, 0.6, 0.8, 1)
  expect_true(any(grepl("e", format(pretty(range(x))))))
  axis <- jaspDiagnosticAccuracy:::.rocThresholdAxis(x)
  expect_identical(axis$offset, 0)
  expect_identical(axis$breaks, c(0, 0.2, 0.4, 0.6, 0.8, 1))
  expect_identical(axis$limits, c(-1e-14, 1))

  df <- data.frame(outcome = factor(rep(c("n", "p"), 3), levels = c("n", "p")), x = x)
  options <- rocOptions("x", positiveLevel = "p")
  options$cutoffTable <- FALSE
  options$thresholdPlot <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  p <- plotObject(results, "thresholdPlot")
  expect_silent(built <- ggplot2::ggplot_build(p))
  labels <- built$layout$panel_params[[1]]$x$get_labels()
  labels <- labels[!is.na(labels)]
  expect_identical(labels, c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"))
  # Every point of the paths is kept: none lies outside the axis.
  expect_true(all(c(-1e-14, 1) %in% p$data$threshold))
  expect_silent(ggplot2::ggplotGrob(p))
})

test_that("The plots' .data pronoun comes from ggplot2, so the package has no undefined global", {
  ns <- asNamespace("jaspDiagnosticAccuracy")
  expect_true(".data" %in% ls(parent.env(ns), all.names = TRUE))
  expect_identical(get(".data", envir = parent.env(ns)), ggplot2::.data)
})

test_that("An AUC of 1 gives no pROC warning from the module", {
  # Controls 1, 2, 3 and cases 4, 5, 6: AUC = 1, and pROC::var() warns that its variance is always 0 (see the
  # zero SE test above). The module keeps the SE of 0 and muffles only that warning.
  expect_warning(jaspDiagnosticAccuracy:::.rocFitMarker(c(1:6, NA), c(rep("n", 3), rep("p", 3), "p"), "p", "n", "<", "x"),
                 NA)
  fit <- jaspDiagnosticAccuracy:::.rocFitMarker(1:6, rep(c("n", "p"), each = 3), "p", "n", "<", "x")
  expect_equal(fit$auc, 1)
  expect_equal(fit$se, 0)
})

test_that("Exact decimals: the fields of the full exact expansion, on every platform", {
  # Fields written out from the exact values (printed with 60 digits by glibc's sprintf, which prints the exact
  # value of a double): 9999.5 is exact; 1234.55 is 1.234549999999999954525...e+03; 2^-1074 is
  # 4.940656458412465441765...e-324; 0.1 + 0.2 is 3.000000000000000444089...e-01; 1e300 is
  # 1.000000000000000052504...e+300; the largest double is 1.797693134862315708145...e+308; 2^-1022 is
  # 2.225073858507201383090...e-308.
  # 1e300 in hex, as R on macOS (Apple silicon) parses the literal 1e300 as a different double.
  x <- c(9999.5, 1234.55, 2^-1074, 0.1 + 0.2, 0x1.7e43c8800759cp+996, .Machine$double.xmax, -2^-1022, 0)
  expect_identical(jaspDiagnosticAccuracy:::.rocDecimal(x),
                   list(sign = c(1, 1, 1, 1, 1, 1, -1, 0), exp = c(3L, 3L, -324L, -1L, 300L, 308L, -308L, 0L),
                        head = c(999950000000000, 123454999999999, 494065645841246, 300000000000000, 100000000000000,
                                 179769313486231, 222507385850720, 0),
                        following = c(0L, 9L, 5L, 0L, 0L, 5L, 1L, 0L),
                        tail = c(FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE)))
  # m and k with a = m * 2^k: 1 = 2^52 * 2^-52, 0.1 = 7205759403792794 * 2^-56, 2^-1074 = 1 * 2^-1074 (subnormal),
  # 2^-1022 = 2^52 * 2^-1074, the largest double = (2^53 - 1) * 2^971, 3 = (3 * 2^51) * 2^-51.
  expect_identical(jaspDiagnosticAccuracy:::.rocBinary(c(1, 0.1, 2^-1074, 2^-1022, .Machine$double.xmax, 3)),
                   list(m = c(2^52, 7205759403792794, 1, 2^52, 2^53 - 1, 3 * 2^51), k = c(-52, -56, -1074, -1074, 971, -51)))
  # The midpoints next to 1: 1 + 2^-53 above, and below 1 - 2^-54 (a power of 2, so twice as close), written as
  # (2 * 2^53 - 1) * 2^-54. 1 - 2^-53 is the midpoint below for a double that is not a power of 2.
  expect_identical(jaspDiagnosticAccuracy:::.rocExactDigits(c(2^52, 2^53, 2^52), c(-52, -53, -52), c(1, -1, -1), keep = Inf),
                   list(digits = c("100000000000000011102230246251565404236316680908203125",
                                   "999999999999999944488848768742172978818416595458984375",
                                   "99999999999999988897769753748434595763683319091796875"),
                        exp = c(0L, -1L, -1L), more = c(FALSE, FALSE, FALSE)))

  # Where sprintf prints the exact value (glibc on Linux, and macOS), many more doubles are checked against the
  # full expansion with 800 digits. R 4.5.2 on Windows does not print it, so there only the values above count.
  if (identical(sprintf("%.39e", 9999.5), "9.999500000000000000000000000000000000000e+03")) {
    fromFull <- function(x) {
      s <- sprintf("%.799e", abs(x))
      digits <- sub(".", "", sub("e.*", "", s), fixed = TRUE)
      list(sign = sign(x), exp = as.integer(sub(".*e", "", s)), head = as.numeric(substr(digits, 1, 15)),
           following = as.integer(substr(digits, 16, 16)), tail = grepl("[1-9]", substring(digits, 16)))
    }
    set.seed(3)
    x <- c(0, 5e-324, -5e-324, 2^-1022, .Machine$double.xmax, 1e300, -1e-300, 0.1, 0.1 + 0.2, 1234.55, 2.675, 0.125,
           2000.5, 9999.5, 1e15 + 0.5, 1e40, 2^-57, 2^-60, 2^140, (1:50) + 0.5, rnorm(200),
           rnorm(200) * 10^runif(200, -300, 300), 2^runif(100, -1074, 1023), 2^seq(-1074, 1023, by = 7))
    expect_identical(jaspDiagnosticAccuracy:::.rocDecimal(x), fromFull(x))
  }
})

test_that("Exact and shortest decimals equal a reference table made with Python's decimal module, on every platform", {
  # tests/testthat/exactDecimals.csv, written by dev/validation/exact-decimals.py: 1,394 doubles (random bit
  # patterns, subnormals, powers of 2 and their neighbours, values near powers of 10, short decimals and ties),
  # stored as hex so that every platform reads the same doubles. The exact fields come from decimal.Decimal(x),
  # the shortest from repr(x).
  ref <- utils::read.csv(testthat::test_path("exactDecimals.csv"), colClasses = c(hex = "character"))
  x <- as.numeric(ref$hex)
  expect_false(anyNA(x))
  expect_identical(sprintf("%a", x[2]), "0x1.387cp+13")  # the hex reads back: 9999.5
  dec <- jaspDiagnosticAccuracy:::.rocDecimal(x)
  expect_identical(dec$sign, as.numeric(ref$sign))
  expect_identical(dec$exp, ref$exactExp)
  expect_identical(dec$head, as.numeric(ref$exactHead))
  expect_identical(dec$following, ref$exactFollowing)
  expect_identical(dec$tail, ref$exactTail)
  sd <- jaspDiagnosticAccuracy:::.rocShortestDecimal(x)
  expect_identical(sd$sign, as.numeric(ref$sign))
  expect_identical(sd$exp, ref$shortestExp)
  expect_identical(sd$head, as.numeric(ref$shortestHead))
  expect_identical(sd$following, ref$shortestFollowing)
  expect_identical(sd$tail, ref$shortestTail)
})

test_that("Shortest decimals: the digits JavaScript and ICU give, without reading decimals back with as.numeric", {
  # Expected digits from JavaScript's String(x) (the same as Python's repr, both the shortest decimal that reads
  # back, the closest one when several are as short):
  # - 0.1678137214472291 has 16 digits, although R's as.numeric("0.1678137214472291") is not this double;
  # - 1.0494900450045619 needs 17, although R's as.numeric("1.049490045004562") gives this double;
  # - 2^-1017 is 7.120236347223045e-307: the nearest 16-digit decimal, 7.120236347223044e-307, lies below the
  #   midpoint to the double below (a power of 2, so that one is only a quarter of a unit away), and the next one
  #   up reads back;
  # - 1e300 is "1e+300" (R 4.5.2 on macOS on Apple silicon reads "1.00000000000000e+300" as another double);
  # Doubles with 17 digits or a large exponent are written in hex: R on macOS (Apple silicon), which has no long
  # double, parses such literals as other doubles (1.0494900450045619 as 1.0494900450045621).
  # - the subnormal 5e-324 is "5e-324", and 3 * 2^-1074 is "1.5e-323".
  x <- c(0.1678137214472291, 0x1.0cab612cc5ac6p+0, 2^-1017, 0x1.7e43c8800759cp+996, 5e-324, 3 * 2^-1074, -1234.55,
         0.1 + 0.2)
  if (capabilities("long.double"))  # where R parses the literals exactly
    expect_identical(x[c(2, 4)], c(1.0494900450045619, 1e300))
  sd <- jaspDiagnosticAccuracy:::.rocShortestDecimal(x)
  expect_identical(sd$exp, c(-1L, 0L, -307L, 300L, -324L, -323L, 3L, -1L))
  expect_identical(sd$head, c(167813721447229, 104949004500456, 712023634722304, 1e14, 5e14, 1.5e14, 1.23455e14, 3e14))
  expect_identical(sd$following, c(1L, 1L, 5L, 0L, 0L, 0L, 0L, 0L))
  expect_identical(sd$tail, c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_identical(sd$sign, c(1, 1, 1, 1, 1, 1, -1, 1))
})

test_that("Threshold digits follow JASP's own choice of rounding: Intl.NumberFormat below 10^d and 1e6, else toExponential", {
  # jasp-desktop utils.js (development at 4e7f434, lines 347-357): toExponential(d - 1) when |x| >= 10^d or
  # |x| >= 1e6, Intl.NumberFormat with d significant digits otherwise.
  # 1234.55 (the double 1234.5499999..., shortest "1234.55") between 1234.5 and 1234.65: below 10^5 and 1e6, so
  # JASP uses Intl.NumberFormat, which gives 1234.6 at 5 digits, strictly between. At 4 digits it gives 1235,
  # above 1234.65. So 5 (toExponential would give 1.2345e+3, on 1234.5, but JASP does not use it here).
  expect_identical(sprintf("%.20f", 1234.55), "1234.54999999999995452526")
  expect_identical(jaspDiagnosticAccuracy:::.rocThresholdDigits(1234.55, c(1234.5, 1234.65)),
                   list(digits = 5L, exact = TRUE))
  # 1000000.45 (the double 1000000.4499999999534..., shortest "1000000.45") between 1000000.35 and 1000000.5: at or
  # above 1e6, so JASP uses toExponential, which gives 1.0000004e+6 at 8 digits, strictly between. At 7 digits it
  # gives 1.000000e+6, below 1000000.35. So 8 (Intl.NumberFormat would give 1000000.5, the upper value, but JASP
  # does not use it here).
  expect_identical(sprintf("%.20f", 1000000.45), "1000000.44999999995343387127")
  expect_identical(jaspDiagnosticAccuracy:::.rocThresholdDigits(1000000.45, c(1000000.35, 1000000.5)),
                   list(digits = 8L, exact = TRUE))
})

# ---------------------------------------------------------------------------------------------- option ranges, empty outcome cells, encoded column names

# The ranges are those of dev/interface.md. Options outside them stop the analysis with a message, instead of a
# crash or output that means nothing.

rangeData <- function() {
  data.frame(y = factor(c(rep("1", 4), rep("0", 4)), levels = c("0", "1")), a = c(5, 6, 7, 2, 1, 2, 3, 8))
}

rangeOptions <- function(...) {
  options <- rocOptions("a", outcome = "y", positiveLevel = "1")
  options$coordinatesTable <- TRUE
  options$rocPlot <- TRUE
  changes <- list(...)
  options[names(changes)] <- changes
  options
}

# A value outside its range is stopped twice over. The form (min, max and inclusive in inst/qml/RocCurve.qml)
# rejects it before the analysis runs; jaspTools sends the options through the form since jaspTools#91, and then
# runAnalysis() stops with the form's error, which names the option. Options from a saved file or from R can
# still reach the analysis, so .rocCheckOptions() stops it with the module's own message. The module's check is
# tested directly, so it is covered whether or not the form lets the value through. The run must stop in one of
# the two ways: with the form's error for this option, or with the module's message.
expectRangeError <- function(options, message, option) {
  label <- paste(option, "=", format(options[[option]]))
  err <- tryCatch(jaspDiagnosticAccuracy:::.rocCheckOptions(options), validationError = function(e) e)
  expect_true(inherits(err, "validationError"), label = paste(label, "stops the module's check"))
  expect_identical(conditionMessage(err), message, label = paste(label, "module message"))

  results <- tryCatch(jaspTools::runAnalysis(analysisName, rangeData(), options), error = function(e) e)
  if (inherits(results, "error")) {
    expect_match(conditionMessage(results), paste0("Error when parsing options: ", option, ": "), fixed = TRUE,
                 label = paste(label, "form error"))
  } else {
    expect_identical(results[["status"]], "validationError", label = paste(label, "status"))
    expect_identical(as.character(results[["results"]][["errorMessage"]]), message, label = paste(label, "message"))
  }
}

# A value the chosen output does not use is not checked by the module. The form may still reject it, with its
# own error for this option; otherwise the analysis runs.
expectNotChecked <- function(options, option) {
  expect_silent(jaspDiagnosticAccuracy:::.rocCheckOptions(options))
  results <- tryCatch(jaspTools::runAnalysis(analysisName, rangeData(), options), error = function(e) e)
  if (inherits(results, "error"))
    expect_match(conditionMessage(results), paste0("Error when parsing options: ", option, ": "), fixed = TRUE)
  else
    expectNoError(results)
}

test_that("Fixed sensitivity outside (0, 1) stops with a message", {
  msg <- "The value for fixed sensitivity must lie between 0 and 1, not at either end."
  for (v in c(0, 1, 1.2, -1))
    expectRangeError(rangeOptions(cutoffCriterion = "fixedSensitivity", fixedSensitivityValue = v), msg, "fixedSensitivityValue")
})

test_that("Fixed specificity outside (0, 1) stops with a message", {
  msg <- "The value for fixed specificity must lie between 0 and 1, not at either end."
  for (v in c(0, 1, 1.2))
    expectRangeError(rangeOptions(cutoffCriterion = "fixedSpecificity", fixedSpecificityValue = v), msg, "fixedSpecificityValue")
})

test_that("A confidence level of 0, 1 or more stops with a message", {
  msg <- "The confidence level must lie between 0% and 100%, not at either end."
  for (v in c(0, 1, 1.5))
    expectRangeError(rangeOptions(ciLevel = v), msg, "ciLevel")
})

test_that("A threshold that is not a number stops with a message", {
  msg <- "The threshold must be a number."
  for (v in list(NaN, NA_real_))
    expectRangeError(rangeOptions(cutoffCriterion = "threshold", thresholdValue = v), msg, "thresholdValue")
})

test_that("Bootstrap samples that are not a whole number from 100 to 100000 stop with a message", {
  msg <- "The number of bootstrap samples must be a whole number from 100 to 100,000."
  for (v in c(0, -5, 1, 50.5, 99, 100001))
    expectRangeError(rangeOptions(aucCiMethod = "bootstrap", bootstrapSamples = v, setSeed = TRUE), msg, "bootstrapSamples")
  # Under DeLong the replicates are not used, so the module does not check them.
  expectNotChecked(rangeOptions(bootstrapSamples = 0), "bootstrapSamples")
})

test_that("A custom prevalence outside (0, 1) stops with a message", {
  msg <- "The custom prevalence must lie between 0 and 1, not at either end."
  for (v in c(0, 1, -0.5, 2))
    expectRangeError(rangeOptions(prevalence = "custom", prevalenceValue = v), msg, "prevalenceValue")
  # With the sample prevalence the custom value is not used, so the module does not check it.
  expectNotChecked(rangeOptions(prevalenceValue = 2), "prevalenceValue")
})

test_that("Values inside the ranges run: fixed values near 0 and 1, 100 replicates, an infinite threshold", {
  for (o in list(rangeOptions(cutoffCriterion = "fixedSensitivity", fixedSensitivityValue = 0.001),
                 rangeOptions(cutoffCriterion = "fixedSpecificity", fixedSpecificityValue = 0.999),
                 rangeOptions(aucCiMethod = "bootstrap", bootstrapSamples = 100, setSeed = TRUE),
                 rangeOptions(cutoffCriterion = "threshold", thresholdValue = Inf))) {
    results <- jaspTools::runAnalysis(analysisName, rangeData(), o)
    expectNoError(results)
    expect_equal(length(rowsFor(getRows(results, "cutoffTable"), "marker", "a")), 1L)
  }
})

test_that("Empty outcome cells count as missing, as in JASP", {
  # JASP treats an empty cell as missing (jasp-desktop CommonData/emptyvalues.cpp). The two rows with an empty
  # outcome are left out, so the AUC is pROC's on the other six rows.
  x <- c(1, 5, 2, 4, 3, 6, 10, 0)
  y <- c("neg", "neg", "neg", "pos", "pos", "pos", "", "")
  fit <- pROC::roc(y[1:6], x[1:6], levels = c("neg", "pos"), direction = "<", quiet = TRUE)
  expectedAuc <- as.numeric(pROC::auc(fit))
  expectedSe  <- sqrt(as.numeric(pROC::var(fit)))
  for (outcome in list(y, factor(y, levels = c("", "neg", "pos")))) {
    df <- data.frame(x = x)
    df$outcome <- outcome
    # No positive level chosen: the form picks the second level of those present, pos, and the module does the
    # same for an empty value (for options that do not come through the form). An empty value given to the
    # form picks its first level instead, so the option is left out here.
    options <- rocOptions("x")
    options$positiveLevel <- NULL
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    el <- getTableElement(results, "aucTable")
    expectCells(rowFor(el[["data"]], "marker", "x"),
                c(nPositive = 3, nNegative = 3, auc = expectedAuc, se = expectedSe), tolerance = 1e-12)
    expect_match(footnoteText(el), "x: 2 rows with a missing value were left out.", fixed = TRUE)
    expect_match(footnoteText(el), "Positive level: pos.", fixed = TRUE)
  }

  # An empty positive level (from a saved file or R, not through the form) also means "not chosen": the module
  # takes the second level present, pos, for both kinds of outcome column.
  ensureModuleLoaded()
  for (outcome in list(y, factor(y, levels = c("", "neg", "pos")))) {
    df <- data.frame(x = x)
    df$outcome <- outcome
    prepared <- jaspDiagnosticAccuracy:::.rocPrepareOutcome(df, list(outcome = "outcome", positiveLevel = ""))
    expect_identical(prepared$positive, "pos")
    expect_identical(prepared$negative, "neg")
    expect_identical(sum(is.na(prepared$y)), 2L)
  }

  # Only one level left after the empty cells: the outcome error, not a message from pROC.
  df <- data.frame(outcome = c("", "", "", "x", "x", "x"), m = 1:6, stringsAsFactors = FALSE)
  results <- jaspTools::runAnalysis(analysisName, df, rocOptions("m", positiveLevel = "x"))
  expectValidationError(results)
  expect_identical(as.character(results[["results"]][["errorMessage"]]),
                   "The outcome 'outcome' must have exactly two levels after rows with a missing outcome are removed. Levels found: x.")
})

test_that("Encoded column names: every label, footnote, plot label and error shows the decoded name", {
  # JASP gives the analysis encoded column names and decodes them through .decodeColNamesLax, which
  # jaspBase::decodeColNames finds by name. Two ways to run this, depending on the jaspTools version:
  # - since jaspTools#91, runAnalysis() encodes the names itself through the form (JASPColumn_..._Encoded) and
  #   supplies the decoder; encodeOptionsAndDataset() gives the options and data back unchanged;
  # - before it, encodeOptionsAndDataset() encodes the names (jaspColumn1, ...) but jaspTools provides no
  #   decoder, so this test supplies one that replaces each encoded name anywhere in a string, as JASP's does.
  # Either way, any text built without decodeColNames would keep an encoded name ("jaspcolumn", any case). With a
  # jaspBase before 0.20.6 (as in renv.lock), jaspTools#91 also decodes the results text afterwards
  # (collectRunResults), so there only the plot labels, which it does not decode, catch a missing decodeColNames.
  df <- data.frame(`out come` = factor(c(rep("pos", 6), rep("neg", 6)), levels = c("neg", "pos")),
                   `my marker` = c(1, 2, 3, 9, 9, 9, 1, 1, 1, 1, 1, 1), `k k` = rep(3, 12), `w w` = c(Inf, NA, 1:10),
                   check.names = FALSE)
  options <- rocOptions(list("my marker", "k k", "w w"), outcome = "out come", positiveLevel = "pos")
  options$outcome.types <- "nominal"
  options$tests.types   <- list("scale", "scale", "scale")
  options$comparisonTable   <- TRUE
  options$coordinatesTable <- TRUE
  options$rocPlot          <- TRUE
  options$thresholdPlot    <- TRUE
  encoded <- jaspTools:::encodeOptionsAndDataset(options, df)
  map <- encoded$encodingMap
  if (is.null(map)) {
    # Since jaspTools#91, runAnalysis() encodes the names itself, through the form (JASPColumn_..._Encoded), and
    # supplies the decoder; encodeOptionsAndDataset() gives the options and the data back unchanged.
    results <- jaspTools::runAnalysis(analysisName, df, options)
  } else {
    expect_setequal(map$original, c("out come", "my marker", "k k", "w w"))
    expect_true(all(grepl("^jaspColumn[0-9]+$", map$encoded)))

    decode <- function(x) {
      for (i in order(-nchar(map$encoded)))
        x <- gsub(map$encoded[i], map$original[i], x, fixed = TRUE)
      x
    }
    # jaspTools may already have its own binding in globalenv: keep it and put it back afterwards.
    hadDecoder <- exists(".decodeColNamesLax", envir = globalenv(), inherits = FALSE)
    oldDecoder <- if (hadDecoder) get(".decodeColNamesLax", envir = globalenv(), inherits = FALSE)
    assign(".decodeColNamesLax", decode, envir = globalenv())
    on.exit({
      if (hadDecoder)
        assign(".decodeColNamesLax", oldDecoder, envir = globalenv())
      else
        rm(".decodeColNamesLax", envir = globalenv())
    }, add = TRUE)

    results <- jaspTools::runAnalysis(analysisName, encoded$dataset, encoded$options, encodedDataset = TRUE)
  }
  expectNoError(results)
  # Footnotes point at rows by their row names, which are internal keys built from the encoded names and are
  # never shown, so they are left out here.
  shown <- unlist(results[["results"]])
  shown <- shown[!grepl("\\.rows$", names(shown))]
  text <- paste(shown, collapse = " ")
  expect_false(grepl("jaspColumn", text, ignore.case = TRUE), label = "no encoded name in tables and footnotes")
  for (name in c("my marker", "k k", "w w"))
    expect_true(grepl(name, text, fixed = TRUE), label = paste(name, "appears"))
  markers <- unique(vapply(getRows(results, "aucTable"), function(r) as.character(r$marker), ""))
  expect_identical(markers, c("my marker", "k k", "w w"))

  for (plot in c("rocPlot", "thresholdPlot")) {
    p <- plotObject(results, plot)
    labels <- c(levels(p$data$marker), unlist(p$labels))
    expect_false(any(grepl("jaspColumn", labels, ignore.case = TRUE)), label = paste(plot, "labels"))
    expect_true(any(grepl("my marker", labels, fixed = TRUE)), label = paste(plot, "names the marker"))
    expect_false(any(grepl("k k", levels(p$data$marker), fixed = TRUE)), label = paste(plot, "leaves out the marker with no curve"))
  }

  # The outcome error names the decoded outcome.
  df3 <- data.frame(`out "x"` = factor(c("a", "b", "c", "a")), `m m` = 1:4, check.names = FALSE)
  options3 <- rocOptions(list("m m"), outcome = 'out "x"', positiveLevel = "b")
  options3$outcome.types <- "nominal"
  options3$tests.types   <- list("scale")
  encoded <- jaspTools:::encodeOptionsAndDataset(options3, df3)
  map <- encoded$encodingMap
  results <- jaspTools::runAnalysis(analysisName, encoded$dataset, encoded$options, encodedDataset = TRUE)
  expectValidationError(results)
  expect_identical(as.character(results[["results"]][["errorMessage"]]),
                   "The outcome 'out \"x\"' must have exactly two levels after rows with a missing outcome are removed. Levels found: a, b, c.")
})

# ---------------------------------------------------------------------------------------------- logit interval, Holm, notes on cut-offs, prevalence and the bootstrap
# Expected values come from dev/validation/reference.R, sections 14 and 15 (hand DeLong SE with the logit written
# out in log() and exp(); Holm written out and checked against stats::p.adjust).

refLogit <- list(
  s100b.higher = c(lower = 0.619216938992709, upper = 0.820085749913473),
  ndka.higher  = c(lower = 0.497330565621015, upper = 0.715404233940336),
  wfns.higher  = c(lower = 0.735764096647305, upper = 0.886841844332612),
  s100b.lower  = c(lower = 0.179914250086527, upper = 0.380783061007291),
  wfns.lower   = c(lower = 0.113158155667388, upper = 0.264235903352695)
)

test_that("Logit interval matches the hand values, keeps the DeLong SE, z and p, and gets its note", {
  for (direction in c("higher", "lower")) {
    options <- rocOptions(c("s100b", "ndka", "wfns"))
    options$cutoffTable <- FALSE
    options$direction <- direction
    options$aucCiMethod <- "delongLogit"
    results <- jaspTools::runAnalysis(analysisName, asahData(), options)
    expectNoError(results)
    rows <- getRows(results, "aucTable")
    for (m in c("s100b", "ndka", "wfns")) {
      key <- paste0(m, ".", direction)
      row <- rowFor(rows, "marker", m)
      expectCells(row, refAuc[[key]][c("auc", "se", "z", "p")], tolerance = 1e-10, label = key)
      if (!is.null(refLogit[[key]]))
        expectCells(row, refLogit[[key]], tolerance = 1e-10, label = paste(key, "logit"))
    }
    expect_identical(footnoteText(getTableElement(results, "aucTable")),
                     paste("DeLong interval on the logit scale, transformed back.", "|",
                           sprintf("Positive level: Poor. %s marker values indicate positive.",
                                   if (direction == "lower") "Lower" else "Higher")))
  }
})

test_that("Logit interval at level 0.90 matches the hand values", {
  options <- rocOptions("s100b")
  options$aucCiMethod <- "delongLogit"
  options$ciLevel <- 0.90
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectCells(rowFor(getRows(results, "aucTable"), "marker", "s100b"),
              c(lower = 0.638551029562056, upper = 0.807535251270995), tolerance = 1e-10)
})

test_that("Logit interval near AUC = 1 stays below 1, where the DeLong interval is cut to 1", {
  # Controls 1 to 10, cases 8 and 11 to 19: AUC 0.975 (dev/validation/reference.R, section 14).
  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 10)), x = c(1:10, 8, 11:19))
  options <- rocOptions("x", positiveLevel = "p")
  options$cutoffTable <- FALSE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectCells(rowFor(getRows(results, "aucTable"), "marker", "x"),
              c(auc = 0.975, se = 0.0283823106098773, upper = 1), tolerance = 1e-10)
  options$aucCiMethod <- "delongLogit"
  results <- jaspTools::runAnalysis(analysisName, df, options)
  row <- rowFor(getRows(results, "aucTable"), "marker", "x")
  expectCells(row, c(auc = 0.975, lower = 0.799211693787454, upper = 0.997389887898171), tolerance = 1e-10)
})

test_that("Logit interval at AUC = 1 or 0: empty interval with a footnote, the other marker still runs", {
  # dev/interface.md: the logit of 0 or 1 is not defined, so the interval is left empty with a footnote.
  # Controls 1, 2, 3 and cases 4, 5, 6 separate perfectly: AUC 1 when higher values are positive, 0 when lower.
  df <- data.frame(outcome = factor(rep(c("n", "p"), each = 6)), sep = c(1, 2, 3, 1, 2, 3, 4, 5, 6, 4, 5, 6),
                   mixed = c(1, 5, 2, 6, 3, 4, 2, 6, 5, 3, 4, 7))
  options <- rocOptions(c("sep", "mixed"), positiveLevel = "p")
  options$cutoffTable <- FALSE
  options$aucCiMethod <- "delongLogit"
  for (direction in c("higher", "lower")) {
    options$direction <- direction
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    rows <- getRows(results, "aucTable")
    sepRow <- rowFor(rows, "marker", "sep")
    expect_equal(as.numeric(sepRow$auc), if (direction == "higher") 1 else 0)
    expect_true(isEmptyCell(sepRow$lower) && isEmptyCell(sepRow$upper))
    fn <- footnoteText(getTableElement(results, "aucTable"))
    expect_match(fn, "sep: the logit interval is not defined when the AUC is 0 or 1.", fixed = TRUE)
    expect_false(grepl("mixed: the logit", fn, fixed = TRUE))
    # The other marker has an AUC inside (0, 1), so its interval is there and lies inside (0, 1).
    mixedRow <- rowFor(rows, "marker", "mixed")
    auc <- as.numeric(mixedRow$auc)
    expect_true(auc > 0 && auc < 1)
    expect_true(as.numeric(mixedRow$lower) > 0 && as.numeric(mixedRow$upper) < 1)
  }
  # Unit level: the function returns no interval at 0 and 1.
  expect_null(jaspDiagnosticAccuracy:::.rocDelongLogitCi(1, 0, 0.95))
  expect_null(jaspDiagnosticAccuracy:::.rocDelongLogitCi(0, 0, 0.95))
})

test_that("Holm column: absent by default, Holm-adjusted p values with a footnote when on", {
  options <- rocOptions(c("s100b", "ndka", "wfns"))
  options$cutoffTable <- FALSE
  options$comparisonTable <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  fields <- vapply(getTableElement(results, "comparisonTable")[["schema"]][["fields"]], `[[`, "", "name")
  expect_false("pHolm" %in% fields)

  options$comparisonTableCorrectionHolm <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  table <- getTableElement(results, "comparisonTable")
  fields <- table[["schema"]][["fields"]]
  holmField <- Filter(function(f) f$name == "pHolm", fields)
  expect_equal(length(holmField), 1L)
  expect_identical(holmField[[1]]$title, "p<sub>Holm</sub>")
  expect_identical(holmField[[1]]$type, "pvalue")
  rows <- table[["data"]]
  pick <- function(a, b) Filter(function(r) r$marker1 == a && r$marker2 == b, rows)[[1]]
  # Unadjusted p stays as it was; pHolm from dev/validation/reference.R section 15.
  expectCells(pick("s100b", "ndka"), c(p = 0.164295175223054, pHolm = 0.164295175223054))
  expectCells(pick("s100b", "wfns"), c(p = 0.0271757822291882, pHolm = 0.0543515644583767))
  expectCells(pick("ndka", "wfns"), c(p = 0.00514557970691098, pHolm = 0.015436739120733))
  expect_identical(footnoteText(table),
                   paste("DeLong's test for two paired ROC curves. Difference = AUC of marker 1 - AUC of marker 2.", "|",
                         "Holm's method adjusts p for 3 comparisons."))
})

test_that("Holm with one pair equals the unadjusted p", {
  options <- rocOptions(c("s100b", "ndka"))
  options$cutoffTable <- FALSE
  options$comparisonTable <- TRUE
  options$comparisonTableCorrectionHolm <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  table <- getTableElement(results, "comparisonTable")
  expectCells(table[["data"]][[1]], c(p = 0.164295175223054, pHolm = 0.164295175223054))
  expect_match(footnoteText(table), "Holm's method adjusts p for 1 comparison.", fixed = TRUE)
})

test_that("Holm leaves out a pair without a p value and says so", {
  # a and b order the cases the same way, so their difference has SE 0 and no p (the comparison footnote). The
  # family is the two other pairs. Expected: p.adjust(method = "holm") on the module's two unadjusted p values,
  # whose own values are checked against roc.test in other tests.
  set.seed(11)
  y <- factor(rep(c("n", "p"), each = 15))
  a <- c(rnorm(15), rnorm(15, 1))
  df <- data.frame(outcome = y, a = a, b = 2 * a + 1, c = c(rnorm(15), rnorm(15, 0.5)))
  options <- rocOptions(c("a", "b", "c"), positiveLevel = "p")
  options$cutoffTable <- FALSE
  options$comparisonTable <- TRUE
  options$comparisonTableCorrectionHolm <- TRUE
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  table <- getTableElement(results, "comparisonTable")
  rows <- table[["data"]]
  pick <- function(m1, m2) Filter(function(r) r$marker1 == m1 && r$marker2 == m2, rows)[[1]]
  expect_true(isEmptyCell(pick("a", "b")$p) && isEmptyCell(pick("a", "b")$pHolm))
  pAc <- as.numeric(pick("a", "c")$p); pBc <- as.numeric(pick("b", "c")$p)
  expected <- stats::p.adjust(c(pAc, pBc), method = "holm")
  expect_equal(as.numeric(pick("a", "c")$pHolm), expected[1], tolerance = 1e-12)
  expect_equal(as.numeric(pick("b", "c")$pHolm), expected[2], tolerance = 1e-12)
  expect_match(footnoteText(table), "Holm's method adjusts p for 2 comparisons. Pairs without a p value are not counted.",
               fixed = TRUE)
})

# Plots and states kept between runs ----
# As test-rocCurveBayesian-slots.R: a plot made in this run is filled even when its slot already holds the object of
# another plot, and a restored state that holds the object of another state is computed again.
test_that("ROC and threshold plots made in this run are filled even when their slot holds another plot's object", {
  stale <- ggplot2::ggplot() + ggplot2::ggtitle("STALE")
  testthat::local_mocked_bindings(createJaspPlot = function(...) {
    plot <- jaspBase::createJaspPlot(...)
    plot$plotObject <- stale
    plot
  }, .package = "jaspDiagnosticAccuracy")
  options <- rocOptions("s100b")
  options$rocPlot <- TRUE
  options$thresholdPlot <- TRUE
  results <- jaspTools::runAnalysis(analysisName, asahData(), options)
  expectNoError(results)
  for (name in c("rocPlot", "thresholdPlot")) {
    p <- plotObject(results, name)
    expect_false(identical(p$labels$title, "STALE"), label = paste(name, "is stale"))
  }
  # The ROC plot draws the curve of s100b: the area under the drawn path is pROC's AUC.
  fit <- pROC::roc(asahData()$outcome, asahData()$s100b, levels = c("Good", "Poor"), direction = "<", quiet = TRUE)
  curve <- ggplot2::ggplot_build(plotObject(results, "rocPlot"))$data[[2]]
  area <- sum(diff(curve$x) * (utils::head(curve$y, -1) + utils::tail(curve$y, -1)) / 2)
  expect_equal(area, as.numeric(pROC::auc(fit)), tolerance = 1e-12)
})

test_that("A restored state that holds the object of another state is computed again (classical)", {
  # The bootstrap AUCs take the slot of the per-marker data before the rerun, as when a new state gets the slot of a
  # restored one in JASP. The rerun must give the AUC table of a run without kept states.
  df <- asahData()
  first <- rocOptions("s100b")
  first$cutoffTable <- FALSE
  first$aucCiMethod <- "bootstrap"
  first$bootstrapSamples <- 200
  first$setSeed <- TRUE
  second <- first
  second$ciLevel <- 0.9
  expected <- jaspTools::runAnalysis(analysisName, df, second)
  expectNoError(expected)

  stateDir <- tempfile("rocslots")
  dir.create(stateDir)
  jaspBase:::setSaveLocation(stateDir, "jaspResults.json")
  jaspBase:::setWriteSealLocation(stateDir, "seal.txt")
  hadStateFile <- exists(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  oldStateFile <- if (hadStateFile) get(".requestStateFileNameNative", envir = globalenv(), inherits = FALSE)
  assign(".requestStateFileNameNative", function() list(root = stateDir, relativePath = "state.RData"), globalenv())
  on.exit({
    jaspBase:::setSaveLocation("", "")
    jaspBase:::setWriteSealLocation("", "")
    if (hadStateFile)
      assign(".requestStateFileNameNative", oldStateFile, envir = globalenv())
    else
      rm(".requestStateFileNameNative", envir = globalenv())
    unlink(stateDir, recursive = TRUE)
  }, add = TRUE)

  results <- jaspTools::runAnalysis(analysisName, df, first)
  expectNoError(results)
  state <- results[["state"]]
  save(state, file = file.path(stateDir, "state.RData"))
  # The bootstrap AUCs go into the slot of the per-marker data, in the environment where jaspResults keeps the objects
  # of the states outside JASP (jaspBase, .plotStateStorage), as a new state that gets the slot of a restored one.
  other <- state[["other"]]
  isFits <- vapply(other, function(x) is.list(x) && all(c("outcome", "markers", "fits") %in% names(x)), TRUE)
  isBoot <- vapply(other, function(x) is.list(x) && identical(names(x), "s100b"), TRUE)
  expect_identical(c(sum(isFits), sum(isBoot)), c(1L, 1L))
  storage <- jaspBase:::.plotStateStorage
  assign(names(other)[isFits], get(names(other)[isBoot], envir = storage), envir = storage)

  results <- jaspTools::runAnalysis(analysisName, df, second)
  expectNoError(results)
  expect_identical(getRows(results, "aucTable"), getRows(expected, "aucTable"))
})

test_that("Each plot object holds only what it draws (classical)", {
  options <- rocOptions(c("s100b", "ndka"))
  options$rocPlot <- TRUE
  options$thresholdPlot <- TRUE
  df <- asahData()
  if (utils::getFromNamespace(".rocPlotRecipes", "jaspDiagnosticAccuracy")()) {
    results <- jaspTools::runAnalysis(analysisName, df, options)
    expectNoError(results)
    for (name in c("rocPlot", "thresholdPlot")) {
      el <- findElement(results[["results"]], name)
      obj <- results[["state"]][["figures"]][[el[["data"]]]][["obj"]]
      expect_s3_class(obj, "jaspPlotRecipe")
      expect_lt(length(serialize(obj, NULL)), 2e5, label = paste(name, "bytes"))
    }
  }
  # Without recipes the plots are made in a frame that holds only their data.
  testthat::local_mocked_bindings(.rocPlotRecipes = function() FALSE, .package = "jaspDiagnosticAccuracy")
  results <- jaspTools::runAnalysis(analysisName, df, options)
  expectNoError(results)
  for (name in c("rocPlot", "thresholdPlot")) {
    p <- plotObject(results, name)
    expect_true(ggplot2::is_ggplot(p))
    held <- ls(p$plot_env, all.names = TRUE)
    expect_false(any(c("jaspResults", "options", "plot", "results") %in% held),
                 label = paste(name, "frame holds", paste(held, collapse = " ")))
  }
})
