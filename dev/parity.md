# Feature parity with other ROC software

Checked on 2026-12-03. This file compares what the module offers for ROC curves and diagnostic accuracy with IBM SPSS Statistics, R packages, MedCalc, Stata, SAS and the jamovi modules, with short notes on GraphPad Prism, NCSS and Analyse-it. It is a planning aid for `ROADMAP.md`: it shows where the module matches the others, where it does more, and what it lacks.

Every claim about another product comes from its manual, help page, CRAN reference manual or, for jamovi, the module's option definitions and source, at the version given below. Stata's community (SSC) commands come from their RePEc pages, and JASP's own tests from its GitHub source. The sources are listed at the end.

## What was compared

| Product | Version read | What it was |
|---|---|---|
| This module, classical | 0.1.1 (`main`) plus the fixes on `dev` (CHANGELOG, Unreleased) | ROC Curve |
| This module, Bayesian | experimental, not released | Bayesian ROC Curve, as built on 2026-12-03 (see `dev/interface.md`, from "Bayesian ROC Curve") |
| IBM SPSS Statistics | 31 (the ROC chapters of 32 are the same) | `ROC` (syntax only since 29.0.1) and `ROC ANALYSIS` (Analyze > Classify > ROC Analysis, since 26.0), both in Base |
| R | CRAN on 2026-12-03 | pROC 1.19.1, ROCR 1.0-12, OptimalCutpoints 1.1-5, cutpointr 1.2.1, epiR 3.0.2, ROCit 2.1.2, precrec 0.24.0, nsROC 1.1, auRoc 0.2-1, DTComPair 1.2.6, ThresholdROC 2.10.0, fbroc 0.5.0, ROCnReg 1.0-9, timeROC 0.4.1, MRMCaov 0.3.1, RJafroc 2.1.2, dcurves 0.5.1, rms 8.2-1, DescTools 0.99.60, MKmisc 2.0, verification 1.45, PRROC 1.4 |
| MedCalc | 24 (online manual) | the ROC menu (13 procedures), the 2x2 diagnostic test and the sample size procedures |
| Stata | 19 | `roctab`, `roccomp`, `rocgold`, `rocfit`, `rocreg`, `lroc`, `lsens`, `estat classification`; community commands `cutpt`, `diagt`, `senspec` (SSC) noted only |
| SAS | SAS Viya, SAS/STAT docset v_041 (2026) | PROC LOGISTIC: `ROC`, `ROCCONTRAST`, `ROCOPTIONS`, `ROCCI`, `CTABLE`; the `%ROCPLOT` macro on SAS 9.4 |
| jamovi | library index R4.6.0 | meddecide 1.1.2 (Balci), DiagROC 0.9.4, deval 0.2.0; read from the option definitions in the module files, not from running them |

The module uses pROC 1.19.0.1, the version inside JASP 0.99.0. CRAN now has 1.19.1; the R column describes pROC 1.19.1.

## Summary

**Where the module matches the common core.** Every product in the feature matrix gives the empirical ROC curve and AUC, a confidence interval, a test or interval against 0.5, a criterion table and a plot of several markers' ROC curves (overlaid in all but SPSS, whose manuals do not say). Prism gives one curve per analysis. The module has all of these. Its DeLong interval matches pROC to a relative 1e-12, and its paired DeLong test to 1e-9 (the difference to 1e-12). It matches SAS's printed DeLong example (SAS/STAT 9.3) to SAS's 4 decimals (`dev/validation/README.md`).

**Where the module does more than most.**

- Three AUC intervals in one place: DeLong, DeLong on the logit scale, and a stratified percentile bootstrap. Of the other products, jamovi's meddecide and R (across packages) document all three; SPSS has neither the logit nor the bootstrap interval.
- Direction is always set by the user. pROC's default (`direction = "auto"`), cutpointr's default, Prism, jamovi's DiagROC and jamovi's deval (default "Auto") choose it from the data.
- Under the Youden index and closest to (0, 1), every tied best cut-off is listed, found with exact integer counts. The fixed sensitivity and fixed specificity criteria break ties, so they give one row. pROC, cutpointr (`break_ties = c`), jamovi's meddecide and SAS can also list ties. pROC compares floating-point values and can miss a tie (README, "Known differences from pROC"). cutpointr uses a tolerance (`tol_metric`, default 1e-6). SAS does not say how it compares. SPSS and MedCalc do not document their rule. The official Stata manuals read document no best cut-off.
- A footnote when the cut-off was chosen from the same data, and a warning that PPV and NPV at the sample prevalence do not apply to case-control data. (Whether other products give such notes was not checked.)
- Holm correction for the paired comparisons. Of the products examined, only Stata's `rocgold` (Bonferroni, Šidák) and cutpointr's `boot_test` document an adjustment; SPSS's comparison extension says it does not.
- The Bayesian analysis (experimental). No product examined documents a Bayes factor for AUC = 0.5. The nearest is JASP's own Bayesian Mann-Whitney test, which tests δ = 0 under the same model. Its other parts have few counterparts.
  - A posterior of the AUC: R's ROCnReg (Dirichlet process mixture, or Bayesian bootstrap after Gu et al., 2008), auRoc (a parametric MCMC model) and, in part, Stata's `bayesboot` with `rocreg`.
  - A Bayesian bootstrap best threshold: ROCnReg only, of those examined.
  - Beta posteriors for sensitivity and specificity: none found packaged; SPSS's Bayesian binomial test, the Jeffreys interval and ROCnReg's posterior sensitivity and specificity at its thresholds (not Beta) come closest.
  - The paired Bayesian bootstrap comparison of AUCs was not found elsewhere.

**Where the module lacks what others have.** The main gaps, with the release of `ROADMAP.md` that plans each (gaps 9 to 13 were added to the roadmap after this comparison):

1. Intervals for PPV, NPV and the likelihood ratios (MedCalc, jamovi, epiR, OptimalCutpoints; NCSS for PPV and NPV). Roadmap 0.3.0, #11.
2. The 2x2 table at the cut-off (MedCalc, Stata, SAS, jamovi, NCSS, R). Roadmap 0.3.0 (STARD).
3. A confidence interval for the best threshold and Youden's J (MedCalc BCa, cutpointr, ThresholdROC, ROCnReg, pROC `ci.coords`). Classical: #11. The Bayesian analysis has it under "optimal".
4. Partial AUC (MedCalc, Stata, jamovi, pROC, fbroc, precrec). #12.
5. Comparison of independent groups (SPSS, MedCalc, Stata, NCSS, Analyse-it, pROC). #14.
6. Binormal (smoothed) ROC (Stata `rocfit`, SAS, NCSS, jamovi, pROC, ROCit). #13.
7. Precision-recall curve (SPSS, MedCalc, SAS, jamovi, precrec, PRROC). #18.
8. Sample size for an AUC study (MedCalc, NCSS/PASS, jamovi, pROC). #16.
9. A cost and prevalence based cut-off criterion (MedCalc, SAS, NCSS, jamovi, OptimalCutpoints, pROC `best.weights`, ThresholdROC; Analyse-it's reference page gives a cost-only slope). Roadmap 0.4.0, #32.
10. A plot of the marker values by class, with the cut-off (MedCalc's interactive dot diagram, jamovi, cutpointr). Roadmap 0.4.0, #33.
11. Predictive values across prevalence, as a plot (MedCalc, jamovi). Roadmap 0.4.0, #34.
12. Comparing two tests' sensitivity and specificity at their cut-offs (jamovi and DTComPair by McNemar; Analyse-it by a score Z test). Roadmap 0.6.0, #36.
13. Equivalence and non-inferiority tests for two AUCs (NCSS, Analyse-it). Roadmap 0.6.0, #37.

The diagnostic odds ratio (roadmap 0.3.0, #31) and a Hanley and McNeil SE option (roadmap 0.5.0, #35) are smaller gaps; see "Gaps added to the roadmap" below.

## Feature matrix

Key: **Yes**; **Part** (partly, see the note); **No** (the manual lists the full option set and the feature is not in it); **n.f.** (not found in the manuals read; the product may still have it). For the module, an issue number means the feature is planned there. "Cl." is the classical analysis, "Bay." the Bayesian one.

### AUC

| Feature | Module | SPSS 31 | R | MedCalc 24 | Stata 19 | SAS Viya | jamovi |
|---|---|---|---|---|---|---|---|
| Empirical ROC curve and AUC | Yes | Yes | Yes (pROC and others) | Yes | Yes `roctab` | Yes | Yes |
| DeLong SE | Yes (Cl.) | Part: paired design only (note 1) | Yes pROC | Yes (recommended) | Yes (default) | Yes | Yes |
| Hanley and McNeil (1982) SE | No (#35) | Yes (default, `DISTRIBUTION=FREE`) | Yes ROCit (default), MKmisc; not pROC | Yes | Yes `hanley` | n.f. | n.f. |
| Exact binomial or other SE or CI | No | No | Yes auRoc (Newcombe, jackknife and others) | Yes exact binomial | Yes `binomial`, `bamber` | No (Wald only) | n.f. |
| Logit-scale CI | Yes (Cl.) | No | Yes ROCit; not pROC | n.f. | n.f. | No | Yes (default) |
| Bootstrap CI | Yes (Cl.: percentile, stratified) | No | Yes pROC, fbroc, ROCit | Yes (BCa) | Yes `rocreg` | n.f. | Yes |
| BCa bootstrap CI | No (#9) | No | Yes auRoc; DescTools `CstatCI(type = "bca")` (for a fitted glm) | Yes (shown in the manual's example output) | No (normal, percentile, BC) | n.f. | Yes |
| Test of AUC = 0.5 | Yes (Cl.: DeLong z; Bay.: Bayes factor) | Yes (z with SE under H0) | Yes: verification, MKmisc, nsROC; not pROC | Yes | n.f. in `roctab` | n.f. | Yes |
| Direction set by the user, never from the data | Yes | Yes (`TESTPOS`) | Part: pROC default is `"auto"` | n.f. | Part: fixed, higher values = positive | model based | Part: DiagROC and deval `"auto"` |
| Several markers in one run | Yes | Yes | Yes | Yes (2 to 6 in comparison) | Yes | Yes | Yes |
| Missing values per marker, listwise for the comparison | Yes | n.f. | Part: pROC per curve, `are.paired` | n.f. | Part: listwise (`roccomp`) | n.f. | n.f. |
| Binormal (smoothed) ROC | No (#13) | No | Yes pROC `smooth`, ROCit, MRMCaov | n.f. | Yes `rocfit` (Dorfman-Alf ML) | Yes `METHOD=BINORMAL` | Yes |
| Partial AUC | No (#12) | No | Yes pROC (McClish), fbroc, precrec | Yes | Yes `rocreg pauc()` | n.f. | Yes |
| Posterior of the AUC | Yes (Bay.: latent normal model and Bayesian bootstrap) | No | Yes ROCnReg (DP mixture, Bayesian bootstrap), auRoc (parametric) | No | Part: `bayesboot` with `rocreg` | n.f. | No (note 6) |

### Cut-offs

| Feature | Module | SPSS 31 | R | MedCalc 24 | Stata 19 | SAS Viya | jamovi |
|---|---|---|---|---|---|---|---|
| Youden index | Yes | Yes (`YOUDEN`; Max K-S) | Yes | Yes | Part: SSC `cutpt` only | Yes `OPTIMAL=YOUDEN` | Yes |
| Closest to (0, 1) | Yes | No | Yes | n.f. | Part: SSC `cutpt` | Yes `DIST01` | Yes |
| Fixed sensitivity or specificity | Yes | No | Yes | Yes (with BCa CI) | Part: `rocreg roc()`, `invroc()` | n.f. | Yes |
| Threshold typed by the user | Yes | No (note 2) | Yes | Part: dot diagram, 2x2 | Part: a probability cut-off after `logistic` (`estat classification, cutoff()`) | Part: a probability cut-off (`CTABLE PPROB=`) | Yes |
| Cost and prevalence weighted | No (#32) | No | Yes pROC `best.weights`, OptimalCutpoints, ThresholdROC | Yes | n.f. | Yes `OPTIMAL=COST`, `PEVENT=` | Yes |
| Other criteria | No | No | Yes (OptimalCutpoints over 30, cutpointr any metric) | n.f. | Part: `cutpt` (Liu) | Yes (MCC, F, accuracy, others) | Yes (cutpointr metrics) |
| One threshold criterion per marker | No (#7) | not checked | not checked | not checked | not checked | not checked | not checked |
| CI for the best threshold or Youden's J | Part: Bay. ("optimal"); Cl. no (#11) | No | Yes cutpointr, ThresholdROC, ROCnReg, pROC `ci.coords` | Yes (BCa) | Part: `cutpt` with bootstrap | n.f. | Part |
| Tied best thresholds | Yes (Youden, closest to (0, 1)): all listed, exact counts | n.f. | Yes: pROC lists all (floating-point compare, may miss one); cutpointr `break_ties = c` (default median, tolerance 1e-6) | n.f. | n.f. | Yes (marks all) | Yes: `break_ties = c` (all tied cut-points; default mean) |
| Optimism of a data-chosen cut-off | Part: footnote; correction #8 | No | Part: cutpointr out-of-bag | n.f. | n.f. | Part: `CROSSVALIDATE` | Part: for the AUC, not the cut-off |

### Statistics at a cut-off

| Feature | Module | SPSS 31 | R | MedCalc 24 | Stata 19 | SAS Viya | jamovi |
|---|---|---|---|---|---|---|---|
| Sensitivity, specificity with CI | Yes (Clopper-Pearson; Wilson #10; Bay. Beta posterior) | Part: no CI in ROC (note 3) | Yes epiR, OptimalCutpoints, DescTools (many methods) | Yes (Clopper-Pearson) | n.f. in the ROC commands | n.f. | Yes (Wilson; DiagROC Clopper-Pearson) |
| PPV, NPV at a prevalence you enter | Yes | No | Yes OptimalCutpoints, ThresholdROC, DTComPair | Yes | No (sample only) | Yes `PEVENT=` | Yes |
| CI for PPV, NPV | Part: Bay. only; Cl. #11 | No | Yes | Yes (logit) | n.f. | n.f. | Yes |
| LR+, LR- | Yes (Cl. no CI, #11; Bay. credible interval) | No | Yes (with CI: epiR, OptimalCutpoints) | Yes (log CI) | Yes (no CI) | n.f. | Yes (log CI) |
| Accuracy, Youden's J | Yes (Cl.; Bay. J only) | Part: J only | Yes | Yes | Part: % correct only (`estat classification`) | Yes | Yes |
| Diagnostic odds ratio | No (#31) | Part: by hand in Crosstabs | Yes epiR, OptimalCutpoints | n.f. | n.f. | n.f. | Yes |
| 2x2 table at the cut-off | No (roadmap 0.3.0) | Part: by hand in Crosstabs | Yes | Yes | Yes `estat classification` | Yes `CTABLE` | Yes |
| Table of every threshold | Yes (Cl.) | Yes | Yes | Yes | Yes `roctab, detail` | Yes `OUTROC=` | Yes |
| Predictive values across prevalence | No (#34) | No | Part: DTComPair `pv.prev` (no plot) | Yes (plot) | n.f. | n.f. | Yes (plot) |

### Comparing ROC curves

| Feature | Module | SPSS 31 | R | MedCalc 24 | Stata 19 | SAS Viya | jamovi |
|---|---|---|---|---|---|---|---|
| Paired, DeLong | Yes (Cl.) | Yes (two curves; note 1) | Yes pROC | Yes | Yes `roccomp` | Yes `ROCCONTRAST` | Yes |
| Paired, bootstrap | Part: Bay. (Bayesian bootstrap, P(Δ > 0)) | No | Yes pROC, fbroc, precrec | Part: partial AUC only | Yes `rocreg` | n.f. | Yes |
| Paired, Hanley and McNeil (1983) | No | No | n.f. | Yes | n.f. | n.f. | n.f. |
| Venkatraman test | No (#15) | No | Yes pROC, nsROC | n.f. | n.f. | n.f. | Yes |
| Independent groups | No (#14) | Yes `/DESIGN GROUP=` | Yes pROC, nsROC | Yes | Yes `roccomp, by()` | n.f. | n.f. |
| Adjustment for several comparisons | Yes (Cl.: Holm) | No | Part: cutpointr `boot_test`; pROC by hand | n.f. | Yes `rocgold` (Bonferroni, Šidák) | n.f. | n.f. |
| Two tests' sensitivity and specificity (McNemar) | No (#36) | Part: by hand | Yes DTComPair | n.f. | n.f. | n.f. | Yes |
| Equivalence or non-inferiority of AUCs | No (#37) | No | n.f. | n.f. | n.f. | n.f. | No |

### Plots

| Feature | Module | SPSS 31 | R | MedCalc 24 | Stata 19 | SAS Viya | jamovi |
|---|---|---|---|---|---|---|---|
| Overlaid ROC curves | Yes | Part: several test variables plotted, one chart not stated | Yes | Yes | Yes | Yes | Yes |
| Best cut-off marked | Yes | No | Yes | Yes | n.f. | Yes | Yes |
| Band on the ROC curve | Part: Bay. model band; Cl. #17 | No | Yes pROC, ROCit, nsROC (simultaneous) | Yes | Yes `rocplot, confband` | n.f. | Yes |
| Sensitivity and specificity by threshold | Yes (Cl.) | No | Yes cutpointr, ROCR | Yes | Part: `lsens` after `logistic` | n.f. | Yes |
| Marker values by class (dot plot) | No (#33) | No | Yes cutpointr `plot_x`; nsROC density only | Yes (interactive) | n.f. | n.f. | Yes |
| Precision-recall curve | No (#18) | Yes | Yes precrec, PRROC | Yes (with comparison) | n.f. | Yes `PLOTS=PR` | Yes |
| Prior and posterior, Bayes factor robustness | Yes (Bay.) | No | n.f. | No | n.f. | n.f. | No |

### Larger designs

| Feature | Module | SPSS 31 | R | MedCalc 24 | Stata 19 | SAS Viya | jamovi |
|---|---|---|---|---|---|---|---|
| Sample size or power for the AUC | No (#16) | No | Yes pROC `power.roc.test` | Yes | n.f. | n.f. | Part |
| Covariate-adjusted ROC, ROC regression | No (#20) | No | Yes ROCnReg | n.f. | Yes `rocreg` | n.f. | n.f. |
| Time-dependent ROC | No (#21) | n.f. | Yes timeROC, nsROC | n.f. | n.f. | n.f. | n.f. |
| Clustered data, multi-reader multi-case | No (#19) | No | Yes MRMCaov, RJafroc | n.f. | Part: `rocreg, cluster()` | n.f. | Part |
| Calibration, decision curves | No (#22) | Part: Hosmer-Lemeshow | Yes dcurves, rms | n.f. | not checked | n.f. | Yes |
| ROC of a fitted logistic model | in JASP's logistic regression, not here | Part: save probabilities, then ROC | Yes | n.f. | Yes `lroc` | Yes | Yes |

### Practical

| Feature | Module | SPSS 31 | R | MedCalc 24 | Stata 19 | SAS Viya | jamovi |
|---|---|---|---|---|---|---|---|
| Cost and interface | free (GPL), menus in JASP | commercial, menus and syntax | free, code only | commercial, menus | commercial, commands and menus | commercial, code | free, menus |
| Help for STARD reporting | No (roadmap 0.3.0) | No | n.f. | n.f. | n.f. | n.f. | Part: indeterminate results in one procedure |

### Notes to the tables

1. SPSS `ROC ANALYSIS` uses DeLong's placement values for the variances and the covariance only in the paired design (`/DESIGN PAIR=TRUE`), and its algorithm describes two curves. A single curve or independent groups use the Hanley and McNeil formula. So one marker can get a different SE alone than in a paired run. The algorithm chapter cites Hanley and McNeil (1982), not DeLong.
2. SPSS: "the user cannot choose the cutoff values"; `CUTOFF=INCLUDE/EXCLUDE` changes no output.
3. SPSS: the One-Sample Proportions procedure gives Clopper-Pearson, Wilson and other intervals, after the cases are split by hand.
4. SAS: optimal cut-offs (`OPTIMAL=`) are in SAS Viya since 2022.10. On SAS 9.4 the `%ROCPLOT` macro has them.
5. jamovi: the meddecide options cover most rows; DiagROC and deval add little. psychoPDA is no longer in the current library index.
6. jamovi meddecide's `bayesianAnalysis` option is described in its own definition as "NOT full Bayesian MCMC"; it is a bootstrap with prior weights.
7. "R" means at least one CRAN package. No single package does everything: pROC covers the core, and the rest come from the packages named.

## Other products, briefly

- **GraphPad Prism 11.** One ROC curve per analysis, with the direction flipped so that the AUC is at least 0.5. Hanley and McNeil SE (FAQ 1191), z test against 0.5, Clopper-Pearson intervals for sensitivity and specificity, a table of cut-offs. Its guide says Prism does not compare ROC curves. Logistic regression also gives an ROC curve.
- **NCSS (with PASS).** Empirical (DeLong) and binormal AUC with a transformed interval, a one-sided test against 0.5, exact intervals at each cut-off, PPV and NPV at a known prevalence, Youden and a cost index. Paired and independent comparisons, with equivalence and non-inferiority tests. PASS gives the sample size for one ROC curve.
- **Analyse-it 6.24.** DeLong Wald interval cut to [0, 1], paired and independent AUC differences with equivalence and non-inferiority tests, and a cost-based decision threshold.

## Gaps added to the roadmap

These came out of this comparison and are now planned in `ROADMAP.md`, as issues #31 to #37. Where one is a statistical choice, it needs a recorded decision in `dev/interface.md`.

- **Cost and prevalence based cut-off.** The criterion that minimises expected misclassification cost, with the slope (1 - p) / p x cost ratio (Zweig and Campbell, 1993). MedCalc, SAS, NCSS, jamovi, pROC (`best.weights`), OptimalCutpoints and ThresholdROC have it; Analyse-it's reference page gives a cost-only slope. It fits the existing criterion list and the existing prevalence field.
- **Dot plot of the marker by class.** MedCalc's interactive dot diagram and jamovi's dot plot show the raw values of each class with the chosen cut-off. It is the simplest way to see overlap, ties and outliers. It would fit beside the threshold plot.
- **Predictive values across prevalence.** MedCalc and jamovi plot PPV and NPV against prevalence. The module already computes both from sensitivity, specificity and a prevalence, so this is a plot over a grid of prevalences.
- **Diagnostic odds ratio** at the cut-off (epiR, OptimalCutpoints, jamovi). It is one more column. It goes with the intervals of roadmap 0.3.0.
- **Comparing two markers at their cut-offs.** McNemar's test for sensitivity and specificity (DTComPair, jamovi), or a score Z test (Analyse-it). The comparison table now compares AUCs only.
- **Equivalence and non-inferiority of two AUCs.** NCSS and Analyse-it. A margin on the DeLong difference.
- **Hanley and McNeil SE as an option.** SPSS, MedCalc, Stata, Prism and ROCit use or offer it, and SPSS uses it by default. Offering it would let users reproduce numbers from those programs. DeLong is the default in pROC and Stata, and in jamovi's meddecide (on the logit scale), the method MedCalc recommends, and the method SAS documents, so this is low priority.

## Sources

### IBM SPSS Statistics

- Algorithms, v31, "ROC Algorithms" and "ROC ANALYSIS Algorithms": https://www.ibm.com/docs/SSLVMB_31.0.0/pdf/IBM_SPSS_Statistics_Algorithms.pdf (v32: https://www.ibm.com/docs/SSLVMB_32.0.0/pdf/IBM_SPSS_Statistics_Algorithms.pdf)
- Base, v31 (ROC Analysis, ROC Curve, Power Analysis, One-Sample Proportions, Crosstabs): https://www.ibm.com/docs/en/SSLVMB_31.0.0/pdf/IBM_SPSS_Statistics_Base.pdf
- Command syntax, `ROC ANALYSIS`: https://www.ibm.com/docs/SSLVMB_sub/statistics_reference_project_ddita/spss/base/syn_roc_analysis.html (subcommands `CRITERIA`, `DESIGN`, `PRINT`, `PLOT`, `MISSING` on the pages linked from it)
- Command syntax, `ROC`: https://www.ibm.com/docs/SSLVMB_sub/statistics_reference_project_ddita/spss/base/syn_roc.html
- Bootstrapping, v31 (procedures that support it): https://www.ibm.com/docs/en/SSLVMB_31.0.0/pdf/IBM_SPSS_Bootstrapping.pdf
- Advanced Statistics, v31 (Bayesian procedures): https://www.ibm.com/docs/en/SSLVMB_31.0.0/pdf/IBM_SPSS_Advanced_Statistics.pdf
- Regression, v31: https://www.ibm.com/docs/en/SSLVMB_31.0.0/pdf/IBM_SPSS_Regression.pdf
- Extension STATS_ROC_COMPARE_INDEPENDENT: https://github.com/IBMPredictiveAnalytics/STATS_ROC_COMPARE_INDEPENDENT

### R (CRAN reference manuals, versions as in "What was compared")

https://cran.r-project.org/web/packages/NAME/NAME.pdf for each package named, for example https://cran.r-project.org/web/packages/pROC/pROC.pdf. ROCit's interval methods also from its vignette: https://cran.r-project.org/web/packages/ROCit/vignettes/my-vignette.Rmd

### MedCalc (v24)

- ROC curve analysis: https://www.medcalc.org/en/manual/roc-curves.php
- Comparison of ROC curves: https://www.medcalc.org/en/manual/comparison-of-roc-curves.php
- Independent ROC curves: https://www.medcalc.org/en/manual/comparison-of-independent-roc-curves.php
- Partial area: https://www.medcalc.org/en/manual/roc-curve-partial-area.php
- Interactive dot diagram: https://www.medcalc.org/en/manual/interactive-dot-diagram.php
- Plot versus criterion values: https://www.medcalc.org/en/manual/plot-versus-criterion.php
- Plot versus prevalence: https://www.medcalc.org/en/manual/plot-versus-prevalence.php
- Diagnostic test (2x2 table): https://www.medcalc.org/en/manual/diagnostic-test-2x2table.php
- Precision-recall: https://www.medcalc.org/en/manual/precision-recall.php
- Sample size: https://www.medcalc.org/en/manual/sample-size-ROC-AUC.php
- Version history: https://www.medcalc.org/en/history.php

### Stata 19 (https://www.stata.com/manuals/)

`rroc.pdf`, `rroctab.pdf`, `rroccomp.pdf`, `rrocfit.pdf`, `rrocfitpostestimation.pdf`, `rrocreg.pdf`, `rrocregpostestimation.pdf`, `rrocregplot.pdf`, `rlroc.pdf`, `rlsens.pdf`, `restatclassification.pdf`, `pss-2power.pdf`. SSC: `cutpt` https://ideas.repec.org/c/boc/bocode/s457719.html, `diagt` https://ideas.repec.org/c/boc/bocode/s423401.html, `senspec` https://ideas.repec.org/c/boc/bocode/s439801.html

### SAS (SAS/STAT User's Guide, docset v_041)

Under https://go.documentation.sas.com/api/docsets/statug/v_041/content/: `statug_logistic_syntax01.htm` (`ROCOPTIONS`, `PLOTS`), `statug_logistic_syntax23.htm` (`MODEL`: `ROCCI`, `OUTROC=`, `CTABLE`, `PPROB=`, `PEVENT=`), `statug_logistic_syntax30.htm` (`ROC`), `statug_logistic_syntax31.htm` (`ROCCONTRAST`), `statug_logistic_details47.htm` (ROC curves and their comparison), `statug_logistic_details50.htm` (precision-recall). `%ROCPLOT`: https://support.sas.com/kb/25/018.html

### jamovi

Option definitions (`jamovi-full.yaml`) inside meddecide 1.1.2, DiagROC 0.9.4 and deval 0.2.0 from the library index https://library.jamovi.org/win64/R4.6.0-x64/index; DiagROC and deval methods also from https://github.com/altunokmd/DiagROC and https://github.com/apessina/jamovi-deval (`main`).

### Other

- Prism: https://www.graphpad.com/guides/prism/latest/statistics/sensitivity_and_specificity.htm, https://www.graphpad.com/support/faqid/1191/, https://www.graphpad.com/guides/prism/latest/statistics/stat_comparing_roc_curves.htm, https://www.graphpad.com/guides/prism/latest/curve-fitting/reg_logistic_roc_curves.htm
- NCSS: https://www.ncss.com/wp-content/themes/ncss/pdf/Procedures/NCSS/One_ROC_Curve_and_Cutoff_Analysis.pdf, `Comparing_Two_ROC_Curves-Paired_Design.pdf`, `Comparing_Two_ROC_Curves-Independent_Groups_Design.pdf`; PASS: `PASS/Tests_for_One_ROC_Curve.pdf`
- Analyse-it: https://analyse-it.com/docs/user-guide/diagnostic-performance and its pages `.../auc`, `.../auc-difference`, `.../decision-threshold`, `.../testing-se-sp`

### References

- Gu, J., Ghosal, S., & Roy, A. (2008). Bayesian bootstrap estimation of ROC curve. *Statistics in Medicine, 27*(26), 5407-5420. https://doi.org/10.1002/sim.3366
- Zweig, M. H., & Campbell, G. (1993). Receiver-operating characteristic (ROC) plots: A fundamental evaluation tool in clinical medicine. *Clinical Chemistry, 39*(4), 561-577. https://doi.org/10.1093/clinchem/39.4.561
