# Changelog

## Unreleased

- New analysis, experimental: **Bayesian ROC Curve**, in a new Bayesian group of the module's menu. For each marker it gives the AUC table (Bayes factor for δ = 0, which is AUC = 0.5 in the model, against the alternative, its error, the posterior median of the AUC with its credible interval, Rhat and, as an option, the Monte Carlo error), a prior and posterior plot of δ with an AUC axis at the top, a Bayes factor robustness check over the prior width and an ROC plot with the model curve and its band. The model is the latent normal rank-sum model of JASP's Bayesian Mann-Whitney test. Results, notes and wording may still change.
- Bayesian ROC Curve (experimental), two opt-in tables: **AUC without a distributional model (Bayesian bootstrap)**, with the exact posterior mean (the sample AUC) and SD and a credible interval from the bootstrap draws, and **Compare markers (Bayesian bootstrap)**, the posterior of the difference between two markers' AUCs without a distributional model (ties counted one half), from the Bayesian bootstrap with shared weights for every marker, its interval and P(Δ > 0 | data), with no Bayes factor. Results, notes and wording may still change.
- Bayesian ROC Curve, experimental: an optional cut-off table, "Posterior Summary at the Cut-off". For the threshold the criterion chooses on the data (or the threshold you type) it gives the posterior median and credible interval of the sensitivity and specificity (Beta posteriors under a Beta prior you can set) and of PPV, NPV, the likelihood ratios and Youden's J. As an option it gives instead the best threshold in the population and its accuracy, from Bayesian bootstrap draws. Part of the experimental analysis: results, notes and wording may still change.
- Bayesian ROC Curve, experimental: optional assumption checks. A **binormal slope** table gives the posterior median, credible interval and Rhat of the binormal slope b from a latent normal rank model in which cases and controls may have unequal variances (same rank likelihood and same prior on δ as the main model). A **binormal plot** shows each marker's operating points on normal quantile axes with that model's curve and an optional posterior predictive band. Both are off by default. Part of the experimental analysis: results, notes and wording may still change.
- The help page says how to check the normal approximation: compare the DeLong interval with the bootstrap interval.
- Fixes #1. Under the Youden index, closest to (0, 1), fixed sensitivity and fixed specificity criteria, the cut-off table has a footnote. It says the threshold was chosen from these data, so the statistics are optimistic, and their intervals assume a threshold fixed in advance. The help page explains why and how to avoid it, with sources (Ewald, 2006; Leeflang et al., 2008).
- Fixes #2. The paired comparison has a new option, **Holm correction**, off by default. It adds a column p<sub>Holm</sub> with the p values adjusted by Holm's method, and a footnote with the number of comparisons. The R name is `comparisonTableCorrectionHolm`.
- Fixes #3. With the sample prevalence, the cut-off and coordinates tables have a footnote: PPV and NPV apply only if the data are a random sample from the population where the test will be used, not to case-control data. The tooltip and the help page say the same.
- Fixes #4. Under the bootstrap, the AUC table's footnote now also says that the SE, z and p, and the comparison of AUCs, use the DeLong method and the normal approximation. The tooltips and the help page say the same.
- Fixes #5. A third AUC interval, **DeLong (logit)**: the DeLong interval on the logit scale, transformed back. Its limits always lie between 0 and 1. At an AUC of 0 or 1 it is not defined, so the interval is left empty with a footnote. The default interval is unchanged. The R value is `aucCiMethod = "delongLogit"`.
- Fixes #6. A new test file compares the module's DeLong variance, interval and paired test, built on pROC's internal `delongPlacements`, with pROC's public `var()`, `ci.auc()` and `roc.test()`, on data with and without ties. It runs with the other tests, so it fails when pROC's internal function is removed, renamed or returns different values.
- Files saved with 0.1.1 open with their settings unchanged. The new option is off and the default interval is still DeLong.
- Threshold digits on Windows and macOS: the number of significant digits chosen for the thresholds now comes from the exact value of each number on every platform. R on Windows does not print the exact value of a number, and R on macOS (Apple silicon) does not always read a number back exactly, so some thresholds could get one digit too few or too many there. On Linux nothing changes, apart from rare numbers that R read back wrongly.
- The unit tests run on GitHub Actions on every push to `dev` and `main` and on every pull request to them. A second job runs the validation script with pROC 1.19.0.1 and ROCR 1.0-11 and checks that the reference values are unchanged. The README shows the status of both on `dev`.
- Fixes #29. Cut-off and coordinates tables: notes about a marker's threshold (rounded thresholds, tied thresholds, no threshold for the criterion) now sit on the marker's name, so JASP draws their marker. It draws none on the threshold cells, which are mixed cells.

## 0.1.1 - 2026-11-27

- Three example files in `examples/`: the aSAH biomarkers, the CT ratings of Hanley and McNeil (1982), and a simulated screening study. The aSAH example is saved again with this version.
- Screenshots in the README.
- Installable module files (`.JASPModule`) for Linux (Flatpak), Windows and macOS (Apple silicon), on the releases page. The README describes how to install them. In JASP 0.99.0 the **Install Local Module** item needs Developer mode.
- Clear error messages when an option is outside its range (confidence level, number of bootstrap samples, fixed sensitivity or specificity, threshold, custom prevalence), instead of a crash or a missing row.
- Empty outcome cells count as missing, as elsewhere in JASP.
- Footnotes use the module's own messages when pROC cannot compute a curve, interval or comparison.
- Faster coordinates table for large data sets. Its time now grows in line with the number of rows, not with its square.
- Faster sensitivity and specificity by threshold plot for large data sets.
- DESCRIPTION has a `Website` field. JASP takes the module's website from it, for example in the message shown for a saved file whose module is not installed.
- Version 0.1.1. Two options have new names: `bootstrapReplicates` is now `bootstrapSamples`, and `compareMarkers` is now `comparisonTable`. This matters for R syntax and scripts that set options by name. Files saved with 0.1.0 keep their settings: `inst/Upgrades.qml` renames the two options when JASP opens them.
- The help page is rewritten, in the format of JASP's own modules. It now has a section on the assumptions, gives the default of every option, and lists all the notes each table can show and when they appear. It also explains what the removed notes said, and what the circles on the ROC plot mark.
- A new confidence level, or a switch to DeLong and back, no longer draws the bootstrap samples again, so the interval updates at once. The analysis keeps the bootstrap AUCs while the file is open, and draws them again only when the variables, the positive level, the direction, the number of bootstrap samples, the "Set seed" option or the seed change. So without a seed, a new level uses the same random samples. If "Store analysis state and plot in jasp-files" is on in JASP's preferences, a saved file holds the bootstrap AUCs too: up to about 800 KB per marker with 100,000 bootstrap samples.
- Faster cut-off table and paired comparison for large data sets. For 10 markers and 100,000 rows (Youden index, closest to (0, 1) and the comparison), about 1 to 1.5 s instead of 5 to 7.5 s, timed in R on one Linux machine.
- The tooltip of the cut-off criterion is shorter. Its other facts are now on the help page.
- The field for the number of bootstrap samples is labelled "Samples" instead of "Replicates".
- The bootstrap interval is now computed for large data sets. In 0.1.0 it was empty, with an R error message, once the number of cases times the number of controls passed 2,147,483,647 (for example 46,341 of each).
- When the DeLong standard error cannot be computed for a marker that has two or more cases in each class, the AUC table gives a footnote that says so.
- A new module icon, drawn in the style of the icons of JASP's own modules: an ROC curve above the chance diagonal, with a cut-off point.
- Fewer notes, as in JASP's own modules. By default the AUC table has one note: the positive level and the direction. These notes are gone, and the help page explains each instead: the DeLong interval, the test of AUC = 0.5, ties between the classes, the classification rule, the Clopper-Pearson intervals, the sample prevalence and pROC's thresholds. The bootstrap note now reads "Percentile bootstrap interval from 2,000 stratified bootstrap samples." A custom prevalence gets a note in the cut-off and coordinates tables. The comparison table's note on left-out rows appears only when rows were left out.
- The plots no longer have text inside the image. A marker without a curve is left out of the plots, and the AUC table gives the reason in a footnote, as before. With more than one marker, the ROC plot has a legend even when only one curve remains, so that curve is named. The help page says what the circles on the ROC plot mark.
- The legend of the ROC plot no longer cuts off the end of marker names (before, a name such as "markerA" lost its last letter). The plot now has room at the right of the legend, and grows wider for names longer than 7 characters, so the curves keep their size.

## 0.1.0 - 2026-11-26

- New analysis: ROC Curve, for one or more markers and an outcome with two levels.
- AUC table with the DeLong standard error, a confidence interval and a test of AUC = 0.5.
- Choice of DeLong or stratified bootstrap confidence interval for the AUC, with a seed option.
- Choice of direction: higher or lower marker values indicate positive.
- Cut-off table with sensitivity and specificity (Clopper-Pearson intervals), PPV, NPV, likelihood ratios, accuracy and Youden's J.
- Five cut-off criteria: Youden index, closest to (0, 1), fixed sensitivity, fixed specificity and a threshold you enter. Under the Youden index and closest to (0, 1), tied thresholds each get a row; the fixed criteria break ties.
- Sample or custom prevalence for PPV and NPV.
- Paired DeLong comparison of the AUCs of each pair of markers.
- Coordinates table with every threshold.
- Thresholds in the cut-off and coordinates tables get enough significant digits (up to 15) to show each one between the observed values it separates.
- ROC curve plot and sensitivity and specificity by threshold plot.
- Help page and help text on every option.
- Example file `examples/rocCurve-aSAH.jasp` with the aSAH data.
