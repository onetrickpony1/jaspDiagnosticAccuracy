# Roadmap

This is the plan for the module. It can change. Each item names its issue where one exists. Work reaches `dev` first, and `main` only at a release (see `RELEASING.md`). A release goes from `dev` to `main` when the maintainer decides, once its checks pass. An urgent fix can go out sooner as a patch from `main`.

The order comes from two things: what users ask for most, and the gaps found in a comparison with SPSS, R, MedCalc, Stata, SAS and jamovi (`dev/parity.md`). Features are grouped into releases by theme, so that each release adds one coherent set of tools with its own help section.

## At a glance

| Release | Theme | Planned |
|---|---|---|
| 0.2.0 | The Bayesian ROC Curve, plus the classical fixes on `dev` | release candidate; released when the maintainer decides |
| 0.3.0 | Intervals on every estimate, and support for STARD reporting | late December 2026 |
| 0.4.0 | Choosing and checking a cut-off | early January 2027 |
| 0.5.0 | More from one ROC curve | late January 2027 |
| 0.6.0 | Comparing tests | February 2027 |
| Later | Larger designs, each with its own spec | from March 2027 |

The dates are targets, not promises. Each release takes a few days to build and validate; the long validation runs set the pace. Where a feature has a sensible Bayesian counterpart, it is listed with the release.

## 0.2.0: the Bayesian ROC Curve

A second analysis, based on the latent normal model of JASP's Bayesian Mann-Whitney test (van Doorn, Ly, Marsman and Wagenmakers, 2020). Its spec is `dev/interface.md`, from "Bayesian ROC Curve". The release also carries the classical fixes already on `dev` (CHANGELOG, Unreleased).

| Part | State |
|---|---|
| Model core: sampler, Bayes factors, credible intervals | built and validated |
| AUC table, prior and posterior plot, robustness check, ROC plot | on `dev` |
| Bayesian bootstrap table and paired comparison of markers | on `dev` |
| Cut-off table | on `dev` |
| Binormal slope and plot (unequal-variance latent normal model) | on `dev` |
| Hardening | on `dev` |
| Help page and documentation | on `dev` |
| Release | release candidate; released when the maintainer decides |

**The binormal slope.** The two groups' latent scores may have different spreads, so the slope is a model parameter with a prior and a posterior. An earlier version estimated it from the bootstrapped ROC curve; with small samples its intervals were too narrow, so it was replaced. Over 24 simulated settings with 100 or 300 cases and as many controls, the new model's 95% intervals covered the true slope 95.0% of the time.

**Hardening** covers:
- **Edge cases:** very large data sets, constant markers, missing values, and the speed of each part.
- **Heavy ties:** on data that is almost all ties, the binormal model (the slope table) mixes slowly; the main table is not affected. Done (on `dev`): the binormal model now runs longer, up to 4 times the samples, when its notes would show, and says so in a note.
- **Separated data:** when no case lies on the wrong side of any control, the effect size mixed slowly in its tail. Done (on `dev`): the sampler adds an extra move in that case. The limit on that side still follows the prior's tail, so the note says that it and its Monte Carlo error may be approximate. The other limit and the median are not affected.
- **Validation:** simulation-based calibration of the binormal model, its coverage with small samples and with rating categories, a comparison with Stan and running times are done (`dev/validation/README.md`). A comparison with maximum likelihood at large samples is done too. Its pre-registered gate failed in 1 of 6 settings; the gate was corrected after that run, on 2026-12-15, and the comparison passes it, also on fresh seeds. These are reported; they do not hold back `dev`.

**Classical items in this release:**
- Bug #29: a cut-off table footnote without its marker.
- Issue #23: the macOS module file has to be tried in JASP.

## 0.3.0: intervals and STARD reporting

Once 0.2.0 is released: listing in the JASP Module Library (#24).

1. **Intervals on every estimate at a cut-off** (#11): PPV, NPV, the likelihood ratios, accuracy, Youden's J and the threshold. The Wilson interval for sensitivity and specificity (#10). The diagnostic odds ratio with its interval, as one more column (#31).
2. **Support for STARD reporting.** STARD 2015 is the reporting guideline for diagnostic accuracy studies. Most of its items describe how the study was designed and run, and only the paper can meet them. The module covers the items that come from the data:
   - the cross-tabulation of index test and reference standard (2×2 table) at the chosen cut-off, for each marker (item 23);
   - counts of missing and inconclusive results, for the outcome and each marker, instead of dropping those rows without a note (items 16 and 19);
   - intervals on every estimate, from point 1 (item 24);
   - a participant flow diagram: the user enters the counts from before the data file (assessed for eligibility, excluded, not given the index test), and the module adds the counts it finds in the data (item 19);
   - a help page section that names the STARD item each output answers.

   The help page and other public text say the module supports STARD reporting, never that it makes a study STARD compliant.

The Bayesian analysis already has posteriors for these estimates. This release adds its 2×2 table and the missing and inconclusive counts.

## 0.4.0: choosing and checking a cut-off

1. **A threshold criterion for each marker** (#7).
2. **A cost and prevalence based criterion:** the cut-off that minimises the expected cost of errors, from the prevalence field the module already has and a cost ratio (Zweig and Campbell, 1993). MedCalc, SAS, jamovi and pROC have it (#32).
3. **A dot plot of the marker by class,** with the chosen cut-off. It shows overlap, ties and outliers at a glance (#33).
4. **Predictive values across prevalence:** a plot of PPV and NPV over a range of prevalences (#34).
5. **Optimism-corrected sensitivity and specificity** for cut-offs chosen from the same data (#8). Today the module only flags this in a footnote.

## 0.5.0: more from one ROC curve

1. **Partial AUC** (#12).
2. **BCa bootstrap interval for the AUC** (#9).
3. **Smoothed (binormal) ROC curve** (#13). It shares its model with the Bayesian binormal slope from 0.2.0.
4. **Confidence band on the ROC curve** (#17). The Bayesian analysis has a band from its model; this adds the classical one.
5. **Precision-recall curve** (#18).
6. **The Hanley and McNeil SE as an option,** so that numbers from SPSS, MedCalc, Stata and Prism can be reproduced. DeLong stays the default. Low priority (#35).

## 0.6.0: comparing tests

1. **Comparison of AUCs from independent groups** (#14).
2. **Venkatraman test** for comparing whole ROC curves (#15).
3. **Comparing two markers at their cut-offs:** McNemar's test for sensitivity and specificity. Today the comparison table compares AUCs only (#36).
4. **Equivalence and non-inferiority tests for two AUCs,** with a margin on the DeLong difference (#37).

## Later

Larger features, each needing its own spec before work starts:
- Power and sample size for an AUC study (#16).
- Calibration and decision curve analysis (#22).
- Covariate-adjusted ROC (#20).
- Time-dependent ROC (#21).
- Clustered and multi-reader multi-case designs (#19).
