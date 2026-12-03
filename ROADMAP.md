# Roadmap

This is the plan for the module. It can change; each item links to its issue where one exists. Work reaches `dev` first and `main` only at a release (see `RELEASING.md`).

## Now: the classical ROC Curve, next release

- The fixes from the outside review are on `dev` (issues #1 to #6, #26 and others in the CHANGELOG under Unreleased).
- Automatic tests on Windows, macOS and Linux run on every change to `dev` and `main`.
- Open bug: #29 (a cut-off table footnote without its marker).
- Before the release: the macOS module file has to be tried in JASP (#23).

## Now: the Bayesian ROC Curve (experimental)

A second analysis, based on the latent normal model of JASP's Bayesian Mann-Whitney test (van Doorn, Ly, Marsman and Wagenmakers, 2020). Its spec is `dev/interface.md`, from "Bayesian ROC Curve".

| Part | State |
|---|---|
| Model core: sampler, Bayes factors, credible intervals | built and validated |
| First app version: AUC table, prior and posterior plot, robustness check, ROC plot | built |
| Bayesian bootstrap table and paired comparison of markers | built |
| Cut-off table | built |
| Binormal assumption checks: binormal plot and slope | being rebuilt (see below) |
| Hardening: edge cases, speed, large data | next |
| Help page and documentation | after hardening |
| Release | after about a week on `dev` |

**Binormal slope, rebuilt as a Bayesian model.** The first version estimated the slope from the bootstrapped ROC curve. With small samples its intervals were too narrow, and for nearly separated data it gave no slope at all. The rebuild lets the two groups' latent scores have different spreads in the module's own latent normal model, so the slope becomes a model parameter with a prior and a posterior. It goes to `dev` only once it has passed its own validation.

## Next: classical features, in proposed order

Smaller and most asked for first.

1. Intervals for PPV, NPV, likelihood ratios, accuracy, Youden's J and the threshold (#11), and the Wilson interval for sensitivity and specificity (#10).
2. A threshold criterion for each marker (#7).
3. Partial AUC (#12).
4. Comparison of AUCs from independent groups (#14).
5. BCa bootstrap interval for the AUC (#9).
6. Smoothed (binormal) ROC curve (#13). It shares its model with the Bayesian binormal work.
7. Confidence band on the ROC curve (#17).
8. Optimism-corrected sensitivity and specificity for data-driven cut-offs (#8).
9. Precision-recall curve (#18).
10. Venkatraman test for comparing ROC curves (#15).

## Later

Larger features, each needing its own spec:
- Power and sample size for an AUC study (#16).
- Calibration and decision curve analysis (#22).
- Covariate-adjusted ROC (#20).
- Time-dependent ROC (#21).
- Clustered and multi-reader multi-case designs (#19).

After the first release with the Bayesian analysis: listing in the JASP Module Library (#24).
