# Validation: reference values for the ROC Curve analysis

These values are worked out without the module's code. The tests in `tests/testthat/test-rocCurve.R` use them.

## Files

| File | What it does |
|---|---|
| `delong.R` | DeLong, DeLong & Clarke-Pearson (1988) in base R: placement values, AUC variance, paired difference. Also the Hanley & McNeil (1982) Table II calculation. No pROC code. |
| `cutoffs.R` | Thresholds (midpoints plus -Inf and Inf), confusion counts, sensitivity and specificity with Clopper-Pearson CIs (`binom.test`), PPV and NPV by Bayes' rule, LR+, LR-, accuracy, Youden's J, and the four cut-off criteria with ties kept. Base R only. |
| `reference.R` | Writes the data sets, computes every value with the two files above, checks each against pROC, ROCR, pROC's own test files, Hanley & McNeil and SAS, and stops on any disagreement. Writes `reference-values.csv`. |
| `reference-values.csv` | Every value (id, value, source). |
| `exact-decimals.py` | Writes `tests/testthat/exactDecimals.csv`: 1,394 doubles, stored as hex, with the fields of their exact decimal value (Python `decimal.Decimal`) and of their shortest round-trip decimal (Python `repr`). The test "Exact and shortest decimals equal a reference table..." compares the module's threshold-digit functions with it on every platform. Run it with `python3 dev/validation/exact-decimals.py` from the repository root. |

Run it from the repository root, in an R that has pROC 1.19.0.1 and ROCR 1.0-11:

```sh
Rscript dev/validation/reference.R
```

The R of the JASP 0.99.0 Flatpak (R 4.5.2) has both: pROC in the `jaspMetaAnalysis` library and ROCR in the `jaspMachineLearning` library. For example:

```sh
flatpak run --filesystem=$PWD --command=Rscript org.jaspstats.JASP -e '.libPaths(c("/app/Modules/module_libs/jaspMetaAnalysis", "/app/Modules/module_libs/jaspMachineLearning", .libPaths())); source("dev/validation/reference.R")'
```

The run on 2026-12-03 made 1,225 checks (1,189 before sections 14 and 15 were added). All of them agreed, at a relative tolerance of 1e-12 unless stated.

## Data sets (in `tests/testthat/`)

| File | Rows | Source |
|---|---|---|
| `aSAH.csv` | 113 | pROC's `aSAH` (pROC 1.19.0.1, GPL >= 3). Original study: Turck et al. (2010), *Intensive Care Medicine* 36(1), 107-115 (pROC `man/aSAH.Rd`). Columns `outcome`, `gender`, `age`, `wfns` (as the integer 1 to 5), `s100b`, `ndka`. |
| `hanleyMcNeil1982.csv` | 109 | Hanley & McNeil (1982), *Radiology* 143, 29-36, Table I (p. 30): ratings 1 to 5 of 109 CT images. Normal: 33, 6, 6, 11, 2. Abnormal: 3, 2, 2, 11, 33. One row per image. |
| `delongOvarian.csv` | 43 | The DeLong et al. (1988) example as printed in the SAS/STAT 9.3 User's Guide, PROC LOGISTIC, Example 53.8 "Comparing Receiver Operating Characteristic Curves" (https://support.sas.com/documentation/cdl/en/statug/63962/HTML/default/statug_logistic_sect066.htm). `totscore` is stored as 10 minus the listed score, as the SAS DATA step does. `popind = 0` is the event. |

## Sources used for comparison

- pROC 1.19.0.1 source at tag `v1.19.0.1`, commit 983e818c433b8fdac7beb68179619b9300eba2e5 (github.com/xrobin/pROC):
  - `tests/testthat/test-auc.R` lines 7 and 10: AUC of wfns and ndka.
  - `tests/testthat/test-var.R` lines 6 to 8: DeLong variance of wfns, ndka, s100b.
  - `tests/testthat/test-ci.auc.R` line 6: DeLong CI of ndka.
  - `tests/testthat/test-roc.test.R` lines 28 to 49: paired DeLong `roc.test` z, p and CI for (wfns, s100b), (wfns, ndka), (ndka, s100b).
  - The pROC man pages (`roc.test.Rd`, `ci.auc.Rd`, `aSAH.Rd`) run examples on aSAH but print no numbers, so the test files above are the documented values.
- pROC run live in JASP's R (functions `roc`, `auc`, `var`, `cov`, `ci.auc`, `roc.test`, `coords`), always with explicit `levels` and `direction` (never `"auto"`).
- ROCR 1.0-11 (`prediction`, `performance`): every ROC point and the AUC.
- Hanley & McNeil (1982), Table II (p. 31): W = 2,642 / (58 x 51) = 0.893, Q1 = 0.8182, Q2 = 0.8313, SE = 0.032. Copy read: https://math.ucdavis.edu/~saito/data/roc/hanley-mcneil-auc.pdf.
- SAS/STAT 9.3, Example 53.8, Outputs 53.8.9 (AUC, SE, 95% Wald CI per marker) and 53.8.12 (paired contrasts).
- Robin et al. (2011), *BMC Bioinformatics* 12, 77, read as Europe PMC full text (PMC3068975).

## Values

"Hand" means computed by `delong.R` or `cutoffs.R`. Full precision is in `reference-values.csv`.

### AUC table, aSAH (positive = Poor, 41 positive, 72 negative)

| Marker, direction | AUC | DeLong SE | 95% CI | z | p | Agreement |
|---|---|---|---|---|---|---|
| s100b, higher | 0.731369 | 0.051659 | 0.630118 to 0.832619 | 4.4787 | 7.51e-06 | hand = pROC `auc`, `var`, `ci.auc`; var = pROC test-var.R |
| ndka, higher | 0.611958 | 0.056487 | 0.501245 to 0.722671 | 1.9820 | 0.0475 | hand = pROC; AUC = test-auc.R l. 10; CI = test-ci.auc.R l. 6 |
| wfns, higher | 0.823679 | 0.038339 | 0.748535 to 0.898823 | 8.4424 | 3.11e-17 | hand = pROC; AUC = test-auc.R l. 7 |
| s100b, lower | 0.268631 | 0.051659 | 0.167381 to 0.369882 | -4.4787 | 7.51e-06 | hand = pROC `direction = ">"`; AUC = 1 - higher |
| ndka, lower | 0.388042 | 0.056487 | 0.277329 to 0.498755 | -1.9820 | 0.0475 | same |
| wfns, lower | 0.176321 | 0.038339 | 0.101177 to 0.251465 | -8.4424 | 3.11e-17 | same |
| s100b, higher, 90% CI | | | 0.646397 to 0.816341 | | | hand = pROC `conf.level = 0.9` |

ROCR gives the same AUC and the same set of ROC points for all six rows.

### Paired comparisons (DeLong), aSAH, all 113 cases

| Pair (first - second) | Difference | 95% CI | z | p | Agreement |
|---|---|---|---|---|---|---|
| wfns - s100b | 0.092310 | 0.010406 to 0.174214 | 2.2090 | 0.02718 | hand = `roc.test` = test-roc.test.R l. 28-31 |
| wfns - ndka | 0.211721 | 0.063401 to 0.360041 | 2.7978 | 0.005146 | hand = `roc.test` = test-roc.test.R l. 37-40 |
| ndka - s100b | -0.119411 | -0.287692 to 0.048871 | -1.3908 | 0.1643 | hand = `roc.test` = test-roc.test.R l. 46-49 |

The tests use the order s100b, ndka, wfns, so the signs flip for (s100b, wfns) and (ndka, wfns). The covariances also equal pROC's `cov()`.

### Missing values (aSAH with ndka missing in rows 1 to 5, s100b in rows 6 to 8, outcome in row 9)

| Quantity | Value | Agreement |
|---|---|---|
| s100b: n positive, n negative, AUC, SE | 39, 70, 0.745788, 0.052428 | hand, per-marker complete cases |
| ndka: n positive, n negative, AUC, SE | 40, 67, 0.595896, 0.058283 | hand, per-marker complete cases |
| s100b - ndka, listwise: n, difference, CI, z, p | 104, 0.158293, -0.019086 to 0.335672, 1.7491, 0.08028 | hand = `roc.test` |

### Hanley & McNeil (1982), CT ratings (positive = abnormal)

| Quantity | Value | Agreement |
|---|---|---|
| AUC | 0.893171 (= 2,642 / 2,958) | hand = pROC = Table II W = 0.893 |
| Hanley-McNeil SE | 0.031990 | hand reproduces Table II: Q1 0.8182, Q2 0.8313, SE 0.032 |
| DeLong SE (what the module reports) | 0.030724 | hand = pROC |
| DeLong 95% CI, z | 0.832952 to 0.953390, 12.797 | hand |

The paper's SE uses its own estimator, so the module's SE is not expected to equal 0.032.

### DeLong et al. (1988) example via SAS (positive = popind 0, 12 positive, 31 negative, direction lower)

| Quantity | Hand (= pROC) | SAS (4 dp) |
|---|---|---|
| Albumin AUC, SE, CI | 0.736559, 0.092694, 0.554882 to 0.918237 | 0.7366, 0.0927, 0.5549 to 0.9182 |
| K-G score AUC, SE, CI | 0.725806, 0.102822, 0.524280 to 0.927333 | 0.7258, 0.1028, 0.5243 to 0.9273 |
| Total protein AUC, SE, CI | 0.647849, 0.100047, 0.451760 to 0.843939 | 0.6478, 0.1000, 0.4518 to 0.8439 |
| Albumin - K-G: difference, CI, chi-square | 0.010753, -0.176117 to 0.197623, 0.0127 | 0.0108, -0.1761 to 0.1976, 0.0127 |
| Total protein - K-G: difference, CI, chi-square | -0.077957, -0.282988 to 0.127074, 0.5554 | -0.0780, -0.2830 to 0.1271, 0.5554 |
| Albumin - total protein: difference, CI, z, p | 0.088710, -0.020639 to 0.198058, 1.5900, 0.1118 | not in SAS; hand = `roc.test` |

SAS reports the AUC each covariate's logistic model gives. All three match with "lower values indicate positive", so one direction serves the whole comparison.

### Cut-off table, aSAH (sample prevalence 41/113 unless stated)

Thresholds and the sensitivity and specificity at every threshold equal pROC's `coords(..., "all")` (pROC lists them in decreasing order for direction ">"; compared after sorting). The best thresholds for Youden and closest to (0, 1) equal pROC's `coords(..., "best")` for all three markers.

| Case | Threshold | Se (95% CI) | Sp (95% CI) | PPV | NPV | LR+ | LR- | Accuracy | J |
|---|---|---|---|---|---|---|---|---|---|
| s100b, Youden | 0.205 | 0.6341 (0.4694, 0.7788) | 0.8056 (0.6953, 0.8894) | 0.6500 | 0.7945 | 3.2613 | 0.4542 | 0.7434 | 0.4397 |
| ndka, Youden | 11.08 | 0.7073 (0.5446, 0.8387) | 0.5139 (0.3931, 0.6335) | 0.4531 | 0.7551 | 1.4551 | 0.5695 | 0.5841 | 0.2212 |
| wfns, Youden | 3.5 | 0.6341 (0.4694, 0.7788) | 0.8333 (0.7270, 0.9108) | 0.6842 | 0.8000 | 3.8049 | 0.4390 | 0.7611 | 0.4675 |
| wfns, closest to (0, 1) | 2.5 | 0.6585 (0.4941, 0.7992) | 0.7917 (0.6798, 0.8784) | 0.6429 | 0.8028 | 3.1610 | 0.4313 | 0.7434 | 0.4502 |
| s100b, fixed sensitivity 0.9 | 0.075 | 0.9024 (0.7687, 0.9728) | 0.2222 (0.1327, 0.3356) | 0.3978 | 0.8000 | 1.1603 | 0.4390 | 0.4690 | 0.1247 |
| s100b, fixed specificity 0.9 | 0.435 | 0.3902 (0.2420, 0.5550) | 0.9028 (0.8099, 0.9600) | 0.6957 | 0.7222 | 4.0139 | 0.6754 | 0.7168 | 0.2930 |
| wfns, threshold 4.5 | 4.5 | 0.4390 (0.2847, 0.6025) | 0.9444 (0.8638, 0.9847) | 0.8182 | 0.7473 | 7.9024 | 0.5940 | 0.7611 | 0.3835 |
| wfns, threshold 4 (equal to an observed value) | 4 | as wfns Youden | | | | | | | |
| wfns, lower, threshold 2 | 2 | 0.3415 (0.2008, 0.5059) | 0.2083 (0.1216, 0.3202) | 0.1972 | 0.3571 | 0.4313 | 3.1610 | 0.2566 | -0.4502 |
| s100b, Youden, prevalence 0.1 | 0.205 | as s100b Youden | | 0.2660 | 0.9520 | | | | |
| s100b, Youden, 90% CIs | 0.205 | (0.4939, 0.7592) | (0.7128, 0.8784) | | | | | | |
| s100b, lower, Youden | 0.035 | 0.0244 (0.0006, 0.1286) | 1 (0.9501, 1) | 1 | 0.6429 | undefined | 0.9756 | 0.6460 | 0.0244 |

Rule: "higher" counts a case as positive when marker >= threshold, "lower" when marker <= threshold. pROC `man/roc.Rd` lines 83 to 87 (same commit): "<": "observations are positive when they are greater than or equal (>=) to the threshold"; ">": "smaller than or equal (<=)". Threshold 4 and 3.5 give the same split for wfns (values 1 to 5), which shows that equality counts as positive.

Ties: x = 1, 2, 3, 4 with cases at 2 and 4 has Youden J = 0.5 at 1.5 and at 3.5. For wfns with direction "lower", every finite threshold has J < 0, so the best J = 0 is shared by -Inf and Inf.

Coordinates for wfns (higher): thresholds -Inf, 1.5, 2.5, 3.5, 4.5, Inf; sensitivity 1, 0.9512, 0.6585, 0.6341, 0.4390, 0; specificity 0, 0.5139, 0.7917, 0.8333, 0.9444, 1. PPV and NPV at the sample prevalence are in the CSV (PPV is undefined at Inf, NPV at -Inf).

### Cross-checks without a table row

| Check | Result |
|---|---|
| Logistic regression with one predictor (`glm`, binomial): AUC and DeLong SE of the fitted probabilities | equal to the marker's AUC and SE for s100b, ndka and wfns (all slopes positive) |
| Tied values: x = 1, 1, 2, 2, 3, 3, 3, 4 with cases at positions 2, 4, 7, 8 | AUC 0.5625, DeLong SE 0.228218, hand = pROC |
| s100b times 1e12 | pROC AUC and SE equal those of s100b |
| One positive case (x = 4 positive; 1, 2, 3, 5 negative) | AUC 0.75; DeLong variance undefined (`var()` of one value is NA); pROC `var()` and `ci.auc()` also give NA |
| Bootstrap CI, s100b, `set.seed(1)` then `ci.auc(boot.n = 2000, boot.stratified = TRUE)` | 0.6243 to 0.8269. Not pinned in the tests: the result depends on any random numbers drawn before the call. |

### Random data (sections 12 and 13 of `reference.R`)

Two seeds for each of n = 2, 3, 5, 20, 200, 2,000 and 20,000, with three kinds of marker: continuous, heavy ties (four values) and values rounded to one decimal. Both directions, and CI levels 0.5, 0.9 and 0.999 in turn. For each:

| Check | Against |
|---|---|
| AUC | pROC `auc` |
| DeLong SE and CI at the level | pROC `var` and `ci.auc` (pROC cuts the CI to [0, 1], `R/delong.R` lines 82 and 83) |
| Paired difference, z, p and CI with a second marker | `roc.test(method = "delong", paired = TRUE)`: the difference at 1e-12, z, p and the CI at 1e-9. A pair whose z is not a finite number, or whose CI has zero width, is skipped. |
| Sensitivity and specificity at every threshold | pROC `coords("all")` |
| AUC (n up to 2,000) | ROCR |
| Best thresholds for Youden and closest to (0, 1) | pROC `coords("best")`: every pROC threshold is among the exact ties, and any exact tie pROC leaves out is a near-tie within 1e-12 |

For large n the hand DeLong and curve counts use sorted values and `findInterval` instead of an n by n matrix. Both are first checked against `delong.R` and `cutoffs.R` on smaller data. Closest to (0, 1) is compared exactly only while each squared count stays below 2^52 (n positive times n negative below 2^26). The near-tie example in `dev/interface.md` is checked as well: the exact ties are 1.5, 3.5 and 7.5, and pROC returns 3.5 and 7.5.

The stratified bootstrap is checked with a hand version in base R: on each bootstrap sample the controls and then the cases are drawn with replacement, the AUC comes from ranks, and the interval from `quantile()` type 7. It equals `ci.auc(method = "bootstrap", boot.stratified = TRUE)` with the same seed, under both sample kinds ("Rejection", R's default, and "Rounding", which jaspBase uses), for n = 10, 200 and 2,000, both directions and levels 0.5 to 0.999.

One large data set has 50,000 cases and 50,000 controls, so n positive times n negative (2.5 x 10^9) is above 2^31 - 1, the largest integer R stores. Its marker is rounded to two decimals, and a second marker adds noise to it. The AUC, the DeLong SE, the paired test, the sensitivity and specificity at every threshold and the best Youden threshold equal pROC's. The hand bootstrap (100 samples, seeds 11 and 12, sample kind "Rounding") equals pROC's `ci.auc`. The test "Large data" in `tests/testthat/test-rocCurve.R` runs the analysis on the same data.

### Logit interval for the AUC (section 14)

The DeLong interval on the logit scale (Qin & Hotilovac, 2008): logit(AUC) plus or minus z SE / (AUC (1 - AUC)), transformed back. The hand version uses the SE of `delong.R` and writes the logit and its inverse with `log()` and `exp()`; the module uses `qlogis()` and `plogis()`. Each value is checked against the same formula with pROC's `var()` as the variance. Also checked: a numerical derivative of the logit equals 1 / (AUC (1 - AUC)), the delta-method factor (at 1e-8); the interval is symmetric on the logit scale (at 1e-10); and both limits lie strictly inside (0, 1) around the AUC. No program at hand computes this interval, so the reference is the formula, worked out without the module's code.

| Case | AUC | DeLong SE | Logit 95% CI | DeLong 95% CI |
|---|---|---|---|---|
| s100b, higher | 0.731369 | 0.051659 | 0.619217 to 0.820086 | 0.630118 to 0.832619 |
| ndka, higher | 0.611958 | 0.056487 | 0.497331 to 0.715404 | 0.501245 to 0.722671 |
| wfns, higher | 0.823679 | 0.038339 | 0.735764 to 0.886842 | 0.748535 to 0.898823 |
| s100b, lower | 0.268631 | 0.051659 | 0.179914 to 0.380783 | 0.167381 to 0.369882 |
| wfns, lower | 0.176321 | 0.038339 | 0.113158 to 0.264236 | 0.101177 to 0.251465 |
| s100b, higher, 90% CI | 0.731369 | 0.051659 | 0.638551 to 0.807535 | 0.646397 to 0.816341 |
| controls 1 to 10, cases 8 and 11 to 19 | 0.975 | 0.028382 | 0.799212 to 0.997390 | 0.919371 to 1 (cut from 1.030629) |

At an AUC of 1 (controls 1, 2, 3, cases 4, 5, 6) the SE is 0 and the logit is not defined, so there is no interval. The module leaves the cells empty, with a footnote.

### Holm's adjustment (section 15)

Holm (1979), written out: sort the k p values, multiply the i-th smallest by k - i + 1, carry the running maximum up and cap at 1. Checked against `stats::p.adjust(method = "holm")` on the aSAH pairs and on four made-up sets: one with a missing p (left out of the family, as `p.adjust` does), ties, values capped at 1, a p of 0, and a single p.

| Pair (aSAH, higher) | p | Holm p |
|---|---|---|
| s100b - ndka | 0.164295 | 0.164295 |
| s100b - wfns | 0.027176 | 0.054352 |
| ndka - wfns | 0.005146 | 0.015437 |

### Coordinates with a custom prevalence (section 11)

PPV and NPV at every wfns threshold by Bayes' rule with p = 0.2 (`aSAH.wfns.coord<k>.prev0.2.*` in the CSV). At the sample prevalence the same rule equals pROC's `coords` ppv and npv.

## What could not be sourced

- **Robin et al. (2011)** reports partial AUCs (specificity 90 to 100%: WFNS 3.1%, S100B 3.0%), a WFNS cut-off of 4.5 and bootstrap CIs, not full AUCs. The shipped `aSAH` data give 3.34% for WFNS (also pROC `test-auc.R` line 16: 0.0334417) and 3.28% for S100B (`reference.R`, section 10), so the paper's case study does not use exactly these 113 rows. The tests therefore use pROC's own test values for aSAH, not the paper's numbers. The cut-off 4.5 is tested for wfns, but the paper prints only its CIs.
- **DeLong et al. (1988)**: read on 2026-11-25 (Biometrics 44(3), 837-845, JSTOR 2531595; a private copy, not kept in this repo). The paper does not print the raw data. Its example (p. 841-844) has 49 patients (12 successes, 37 failures) and gives only summaries: AUCs of .69 (K-G, as 12 minus the score), .72 (albumin) and .65 (total protein) (p. 842); the covariance matrix in Table 2 (p. 843); the contrast K-G minus the mean of ALB and TP, .004 with SD .116 and 95% CI (-.223, .231); and a 2-df chi-square of 1.51, p = .47 (p. 844). These cannot be reproduced without the data. The SAS User's Guide reproduces the example with 43 patients and cites the paper. The values above are checked against SAS's own DeLong output, not against the 1988 paper. The paper is the source for the method (p. 840-841: structural components, S = S10/m + S01/n), which `delong.R` follows.
- **Hanley & McNeil (1982)**: the counts and W come from the paper's Table I and Table II. Its SE is a different estimator from DeLong, so only the AUC is a direct check of the module.

# Bayesian ROC Curve

These references are worked out without the module's code: no file in `R/` was read or used by `bayes-exact.R`, `bayes-bootstrap.R`, `bayes-beta.R`, `bayes-reference.R` or `bayes-test-values.R`. `bayes-model.R` is the exception: it runs the module's model code against those references (see "The model core against the references" below). The spec is the "Bayesian ROC Curve" section of `dev/interface.md`, "Validation (Bayesian)".

## Files (Bayesian)

| File | What it does |
|---|---|
| `bayes-exact.R` | The rank likelihood L(δ) of the latent normal model by quadrature, with and without ties, on the log scale: the recursion over the sorted labels and the tie groups (the tie kernel on the triangle a < z, log ΔF in its tail forms with `log1p`, the row maximum put back after the sum), a z grid per δ, the separation limit L(∞) and the closed-form Cauchy tail beyond δ*. Then BF10, BF+0, BF-0, the posterior CDF and quantiles of δ (two-sided and restricted to H+ or H-), all by `integrate`. Also a second route for ties (the lattice over the orders within each group) and a quick BF for building the data sets. |
| `bayes-bootstrap.R` | Bayesian bootstrap of the half-count AUC: the exact posterior mean and variance (derived in the file header), the four sums before the algebra, a brute-force m x n x m x n sum, and Monte Carlo draws from normalised `rgamma(shape = 1)`. |
| `bayes-beta.R` | Beta posteriors at a fixed threshold: sensitivity and specificity by `qbeta` and, as a second route, by integration and `uniroot`; PPV, NPV, LR+, LR- and J by an exact one-dimensional integral (two-dimensional with the sample prevalence) and `uniroot`; and plain `rbeta` draws for the check. |
| `bayes-reference.R` | Builds the data sets, computes every value with the three files above, runs the checks and stops on any failure. Writes `bayes-reference-values.csv`, `bayes-robustness-curves.csv` and `tests/testthat/bayes-*.csv` (the data sets and `bayes-reference.csv`). |
| `bayes-test-values.R` | Copies the values that `tests/testthat/test-rocCurveBayesian-reference.R` uses into `tests/testthat/bayes-reference.csv`, so the tests read nothing in `dev/`. `bayes-reference.R` runs it at the end. |
| `bayes-model.R` | Runs the module's model core (`R/rocCurveBayesian-sampler.R`) against the references: the model-core rows of "Validation (Bayesian)". Needs posterior and logspline. Writes `bayes-model-values.csv` and `bayes-model-bf-runs.csv`. |
| `bayes-bootstrap-module.R` | Runs the module's Bayesian bootstrap and paired comparison (`R/rocCurveBayesian-bootstrap.R`) against independent references, including ROCnReg 1.0-9: the Bayesian bootstrap rows of "Validation (Bayesian)". Writes `bayes-bootstrap-module-values.csv` and `tests/testthat/bayes-bootstrap-reference.csv`. See "The Bayesian bootstrap against the references" below. |
| `bayes-ttestbf.R` | A sanity check, not a gate: the exact log BF10 beside BayesFactor's `ttestBF`. |
| `bayes-phase2.R` | The second run of the model-core validation: the model rows that `bayes-model.R` left open (see "The remaining model rows" below). Runs the module's code; needs posterior. Caches its fits under `P2_OUT`, so a run can be stopped and resumed. |
| `bayes-phase2-values.csv` | Every value of the second validation run (part, id, value), the per-part `*-values.csv` of `P2_OUT` joined. |
| `bayes-phase2-coverage.csv` | The coverage study of the model's AUC interval, one row per setting, with the DeLong baseline on the same data sets. |
| `bayes-reference-values.csv` | Every value (id, value, source). |
| `bayes-robustness-curves.csv` | log BF10, log BF+0 and log BF-0 on the 400-point grid `seq(0.0005, 1.5, length.out = 400)` for six data sets. |

Run it from the repository root in base R (no package is needed):

```sh
Rscript --vanilla dev/validation/bayes-reference.R
```

`BAYES_REF_FAST=1` runs a tie-free subset; with `BAYES_REF_OUT=<folder>` it writes that subset there, so a rerun can be compared with the committed values. A full run takes about 33 minutes (R 4.6.2, one core) and passes 587 checks; the fast subset takes about 3 minutes and passes 385. On 28 November 2026 a fast rerun reproduced the committed data sets exactly, and its 1,717 values to within 3e-11 relative (the Beta quantiles, whose root search starts from a smaller set of draws) or exactly (all others).

## The exact reference for the model

L(δ) is the probability that the latent values follow the observed weak order. `bayes-exact.R` follows the recursion of `dev/interface.md`: tie-free steps G_k(z) = f(z) ∫ G_(k-1), and for a tie group the kernel ∂_z prod (F_i(z) - F_i(a)) on the triangle a < z. The kernel is evaluated term by term, never by expanding the powers. The z grid covers [-|δ|/2 - 8, |δ|/2 + 8]. The rule in z and in a is the trapezoid with the first Euler-Maclaurin end correction, so it is O(h^4) (checked: each halving of h divides the error by 16).

Grid spacing. The spacing 0.004 is used up to 120 tie groups. The tie-free step is accurate per step, but its error adds up over the steps. At h = 0.004 the error in log L(0) is 8e-8 at N = 20, 4e-4 at N = 100 and 0.105 at N = 300, and in log BF10 about 0.016 at N = 300. So the reference uses 0.002 up to 200 groups and 0.001 above (N = 300 tie-free). A tie step over a large group is far more accurate: its integrand in a vanishes to a high order at a = z, and the halving change is about 1e-13.

δ integration. log L(δ) is smooth and concave in δ: L is log-concave by Prékopa's theorem, since the order region is convex and the latent mean is linear in δ. It is evaluated at Chebyshev points on pieces of the δ range and interpolated by the barycentric formula. A piece is accepted when its last three Chebyshev coefficients are below 1e-9. The interpolant is also checked directly against new evaluations at the median, the 95% limits and the middle of each piece (gate 1e-8). BF10 = ∫ L c / L(0), BF+0 and BF-0 (each side integrated on its own, never as 1 minus the other) and the posterior CDF use `integrate` (rel.tol 1e-12) on subintervals: the piece ends, 0, the mode, ±r 2^j near 0 for the Cauchy peak at small r, and a grid of spacing at most 0.05. The quantiles solve the lower mass for levels below 1/2 and the upper mass otherwise, on the log scale, and under H+ and H- they use the mass between 0 and t directly.

Range of δ. On a side with separation (no case value strictly below a control value, or the mirror) the range ends at δ*, where m n Φ(-δ*/√2) = 1e-12. Beyond it L is L(∞) = (prod m_k! / m!)(prod n_k! / n!) and the Cauchy integral is closed form, also for quantiles in that tail. On a side without separation the range ends where log L is 40 below its largest value on that side of 0. That covers the posterior restricted to H+ or H- as well (a cut at 1e-15 of the overall maximum, the spec's first rule, does not; see "Spec problems"). The mass left out is bounded by L(end) times the Cauchy tail mass, relative to that side's mass (gate 1e-12).

Quadrature error. For every marker the whole calculation is repeated with the interval widened to ±10 and with the spacing halved. For tie-free data every Chebyshev point is evaluated again. For tied data the change is evaluated at 5 points over the range and interpolated, because one evaluation on the halved grid takes seconds. The reported `quadErr` is the sum of the absolute changes, plus the interpolation error and the tail bound. Gates: below 1e-3 in log BF and below 1e-4 in the posterior CDF at every reference quantile.

## Checks (Bayesian)

The script stops if any of these fails.

| Check | What it compares |
|---|---|
| Sum over orders | Without ties, the sum over all label sequences of L(δ), times m! n!, is 1 (m, n up to 3, δ = 0, 0.7, -2.5, 4). |
| Ties against tie-free | L of a tied pattern = prod m_k! n_k! times the sum of the tie-free L over the orders within the groups (six patterns, four δ). This checks the tie kernel against the tie-free step. |
| L(0) | L(0) = prod \|T_k\|! / N! for the tiny patterns and for every reference marker, within 1.5 times the change from halving h. |
| N = 2 | L(δ) = Φ(δ/√2); BF10 = 1 exactly (Φ(δ/√2) - 1/2 is odd); BF+0 = 4 ∫_0^∞ Φ(δ/√2) c(δ) dδ by `integrate`. |
| One case | m = 1: L as a single integral of φ(z - δ/2) Φ(z + δ/2)^(k-1) Φ̄(z + δ/2)^(n-k+1) by `integrate`. |
| Brute Monte Carlo | Five tiny patterns (tied and untied), 4 x 10^6 latent draws with the L'Ecuyer-CMRG generator: within 4 SE. |
| L(∞) | Under separation, log L at δ* equals the closed form. |
| Lattice | For tied markers, the tie kernel against the lattice route (a sum of tie-free steps over the orders within each group, with Richardson extrapolation), at 0, the median and the 97.5% limit: within 1e-6. |
| Identities | BF+0 / 2 + BF-0 / 2 = BF10 to 1e-10 with the two sides integrated apart; quantiles increasing and on their side. |
| Invariances | Negated marker: BF10 the same, BF+0 and BF-0 swapped, quantiles mirrored; swapping the positive level and the direction: the same reference (full calculation for tie-free markers, pointwise likelihood for tied ones). |
| Small r | BF10(r) - 1 falls tenfold from r = 5e-4 to 5e-5 (it is linear in r). |
| Prior on the AUC scale | The help page table of `dev/interface.md` recomputed with `pcauchy` and `qnorm`, to 3 decimals. |
| Bayesian bootstrap | Closed form = the four sums = the brute-force m x n x m x n sum (m ≠ n, ties), to 1e-12; hand cases Beta(k, m - k) and 1/48; 10^6 draws from normalised `rgamma` (L'Ecuyer-CMRG): mean within 4 SD / sqrt(B), SD within 4 SE with SE = SD sqrt((kurtosis - 1) / (4B)); the case weight at s100b >= 0.205 is Beta(TP, FN). |
| Beta | Sensitivity and specificity: `qbeta` against integration and `uniroot` (1e-8 relative). PPV, NPV, LR+, LR-, J: the exact CDF at the type 7 quantile of 10^6 independent `rbeta` draws is within 4 sqrt(α(1 - α)/B) of α. No exact 0 in 10^6 draws of Beta(0.1, 10.1). |

## Spec problems found (Bayesian)

Items 1 to 3 are now applied to the "Validation (Bayesian)" table of `dev/interface.md`, as the reference does them.

1. The grid spacing 0.004 is too coarse for tie-free data at N = 300 ("Marginal likelihood, BF, posterior of δ" row). There the error is 0.105 in log L(0) and about 0.016 in log BF10, and halving the spacing changes log BF10 by about that much. That is of the order of the module's Monte Carlo error, so it would loosen the gate. The error grows about as N^5 h^4. The reference uses 0.001 above 200 tie groups and reports the measured change.
2. The δ range "ends where L has fallen below 10^-15 of its largest value" (same row). That is not enough for the one-sided posteriors: with a very large BF, the posterior restricted to the other side lives near 0, where L is far below 10^-15 of its maximum (at BF10 = 10^20 about 10^-20). The reference ends each side 40 log units below the largest L on that side of 0.
3. "At N = 20, BF10 is at most C(20, 10) ≈ 1.8 x 10^5" ("BF estimators" row) is a true bound but far from what can be reached at r = 0.707: perfect separation, the largest value, gives BF10 = 14,300 (log BF10 = 9.567). With a 2:18 split the largest is 21 (log BF10 = 3.05), so a target of 10 cannot be hit exactly there; the grid uses 3.
4. The smallest reachable values (about 0.4, 0.2 and 0.13) agree with what was found (see the table); no problem.

## The model core against the references (`bayes-model.R`)

`bayes-model.R` checks the module's model core against the exact quadrature (`bayes-exact.R`, `bayes-reference-values.csv`, `bayes-robustness-curves.csv`), `stats::integrate`, posterior 1.7.0 and logspline. It prints PASS or FAIL for each gate and stops at the end if any gate failed. Run from the repository root in the JASP Flatpak's R, which has both packages:

```sh
flatpak run --filesystem=$PWD --command=Rscript org.jaspstats.JASP --vanilla -e '.libPaths(c("/app/Modules/module_libs/jaspMetaAnalysis", "/app/Modules/module_libs/jaspTTests", .libPaths())); source("dev/validation/bayes-model.R")'
```

`BAYES_MODEL_SEEDS` (default 200), `BAYES_MODEL_CORES` (default 8), `BAYES_MODEL_ROWS` (for example `1,2,5`) and `BAYES_MODEL_OUT` change the run. Run of 2 December 2026 (R 4.5.2, JASP 0.99.0 Flatpak): rows 1, 2, 4, 5 and 6 in 102 s with 4 workers, 273 gates; row 3 with 200 seeds per data set in 28 minutes with 10 workers, 149 gates. All 422 gates passed. Every number is in `bayes-model-values.csv`, and every row-3 fit in `bayes-model-bf-runs.csv`.

| Row | Result |
|---|---|
| 1. Faddeeva function and Voigt profile | Largest relative error of Re w at the script's points: 1.8e-11 (Weideman, \|ζ\| < 8, Im ζ from 1e-4; an independent check at 7,000 points found 2.8e-11 at Re ζ = 6.54, Im ζ = 1.03e-4, so about 3e-11), 5.6e-16 on the circle \|ζ\| = 8 down to Im ζ = 8e-5, 2.2e-16 for the continued fraction (12 terms) from 8 to 30, 6.7e-16 beyond (against the asymptotic series), \|Re ζ\| up to 1e8. Voigt profile against the scale mixture: 2.5e-12. Gate 1e-8. 5.35 x 10^6 evaluations take 1.0 to 1.4 s. |
| 2. One-sided pieces | Trapezoid LO_r against `integrate` over δ (σ_d 0.02, 0.26, 1.41; r 5e-4 to 2; \|d\| up to 6 σ_d): 3.6e-15 absolute (gate 1e-7). Half the step and a range wider by 20 below and 60 above, \|d\| up to 1e7 σ_d: 1.8e-15 relative to max(1, \|LO\|) (gate 1e-12). Interpolated against the trapezoid at the d_s of five fitted markers (including perfect separation and Hanley and McNeil), seven widths: 1.5e-7 absolute where \|LO\| < 1e4 (gate 1e-4), 9.8e-15 relative above (gate 1e-9). |
| 3. BF estimators | 24 data sets, 200 seeds each (run of 2026-12-02, 4,800 fits in 1,960 s on 8 workers), default samples: the reference markers at N = 20, 100 and 300 with exact BF10 from the smallest reachable value to 1e20, and six data sets built like the Q1 measurements (30:30 at δ = 0, 30:30 with BF10 about 350 and 1.3 x 10^7, 6:54, 1 case against 200 controls with 190 below, the binary marker 40:40). Up to 1e6, the mean of p̂(0 \| data) over the seeds lies within 4 SE of the exact value on every data set; the reported error % over the SD of log BF10 over seeds lies between 0.86 and 1.02 (gate 0.8 to 1.25), and between 0.8 and 1.25 for log BF+0 and log BF-0 too; the mean of P̂_y± lies within 4 SE of the exact side mass. The gate for the y-only side masses, on the six Q1 data sets (including the one above 1e6): the SD of log BF+0 and log BF-0 over seeds with the y-only masses is no larger than with the g-conditional ones within one SE of the difference (bootstrap over seeds); it was lower by 0.5 to 12.7 SE in all 12 comparisons. On the other 15 data sets (reported) it was lower in 29 of 30 comparisons; the exception is n300.bf10 under H-, 0.001164 against 0.001157, higher by 1.2 SE; P̂_y+ + P̂_y- = 1 to 1e-12 in every run. Bias of log BF10 against the exact value (y-only, g-conditional, logspline): at most 0.005 and 0.024 up to 1e6 for the first two; logspline is off by -0.8 at BF10 = 1,000 (N = 20) and by -4 at 1e6. The ratio of the y-only to the g-conditional MCSE of log BF10 was 0.03 to 0.99. Above 1e6 (reported only): bias of log BF10 +0.13 (n100, 1e10), +7.7 (n100, 1e20), +0.35 (n300, 1e20), with error % over SD 0.30 to 1.04 and k̂ above the threshold in 100% of the runs at 1e10 (n100) and 1e20; at n300 and 1e10, in 7%. Notes, with rule F1 (k̂ above 1 or an error above 20%): perfect separation at N = 20 (`n20.separated`, `n20split.separated`, `n20.tiedSeparated`, added for this): no run more than 4 MCSE from the exact value without a note, under any hypothesis (gate at most 1%). At `n20.separated` the note fires in every run; under H- the error is above 20% in no run, so k̂ above 1 (in 100% of runs) is what catches it, and 13% of runs there are more than 4 MCSE off. `n20split.separated` is ordinary (no note, RMS of error over MCSE 1.03 to 1.13). Ordinary data with BF10 from 10^2.5 to 10^4 (`n20.bf1000`, `n100.bf1000`, `q1.binary`, `q1.equal350`), under H1 and H+: the note in 4.0%, 0%, 3.5% and 0% of runs (8, 0, 7 and 0 of 200; the gate is a one-sided binomial test at the 0.001 level that the count is consistent with a true rate of at most 5%, P(X >= count | 5%) >= 0.001, which passes up to 21 of 200; P was 0.79, 1, 0.88 and 1; with the earlier cut min(1 - 1 / log10 S, 0.7) it was 97%, 0%, 90% and 0%). Under H- (reported): 28% and 12% at `n20.bf1000` and `q1.binary`, where k̂ of x-_s is above 1. Under H- there, 2% and 4% of runs are 4 to 7 MCSE off with no note; those runs have k̂ of x-_s from 0.62 to 0.89 and negative errors (the tail not seen), while the runs with k̂ above 0.9 are calibrated (RMS of error over MCSE 1.0 to 1.2), so no k̂ cut separates them. Above 1e6 every run has the very large note. Under a one-sided hypothesis the data contradict (exact BF+0 or BF-0 below 1; 23 data set and hypothesis pairs up to 1e6), no run without a note is more than 0.2 from the exact log Bayes factor (gate); the largest miss was 0.104 (`q1.binary`, H-), then 0.071 (`n20.bf1000`, H-). This gate was checked on the saved fits of the run of 2026-12-02 (`BAYES_MODEL_RUNS`), not on new fits. |
| 4. Sampler moves | Hinge moves on (H = 4) and off, 3 seeds each, on 1:200 (190 below), 6:54, 30:30 (BF10 about 350) and Hanley and McNeil: every log BF and every quantile without a note within 4 MCSE of the quadrature. ESS of δ_s, d_s and t_s (on, off): 5,351, 1,384, 1,404 against 5,408, 51, 52 at 1:200; 5,955, 3,987, 4,117 against 6,255, 1,122, 1,165 at 6:54; 5,918, 4,207, 4,235 against 6,768, 2,298, 2,310 at 30:30; 5,481, 5,009, 4,980 against 5,864, 4,127, 4,158 for Hanley and McNeil. Acceptance 0.91 to 0.95. Run time rose by 21% to 37% in the run of 2026-12-02 (mean of 3 seeds: 2.32 against 1.83 s at 1:200, 1.83 against 1.39 s at 6:54, 1.72 against 1.43 s at 30:30, 1.96 against 1.43 s for Hanley and McNeil) and by 26% to 46% in an earlier run, so by 21% to 46% in all. |
| 5. Robustness curve | The full 400-point grid of the six markers of `bayes-robustness-curves.csv`, two-sided and one-sided: every width within 4 MCSE of the exact curve (largest \|error\| / MCSE 1.29); no width flagged on these markers; ρ from 0.05 to 0.27. The robustness function's per-width MCSEs and k-hat at every width are computed only with `details = TRUE`, which this row uses; the plot path computes the curves and the flags only. BF+0(r) / 2 + BF-0(r) / 2 = BF10(r) and the value at r0 equal to the table's, to 1e-12; the limit r → 0 from the limit weights is 1 to 1e-12; the flags equal the rule recomputed with posterior's `ess_basic` and `pareto_khat` at 12 widths per marker. Hanley and McNeil under H- (mass about e^-33): every width finite, every width but r0 flagged, and the errors against the exact curve -0.04 to -0.13 (MCSE 0.002 to 0.006), so the flags are needed there; the table shows the very large Bayes factor note. Level and shape (rule F2), Hanley and McNeil over 16 seeds at the six reference widths: the level flag is set under every hypothesis in every seed; the table's level error was -0.38 to +1.98 in log BF10 and log BF+0 (the first validation review measured -0.90 to +2.38), and the shape log BF(r) - log BF(r0) was within -0.0022 to +0.0032 of the exact shape (4 MCSE at most 0.0042) at every width, none flagged; under H- every width but r0 is flagged in every seed. On the six grid markers no table Bayes factor carries a note, so the level is gated there, and the level flag equals the table's note in every case. Plot path (full grid, 4 runs in parallel on 4 cores): 10.4 to 11.9 s per marker with both one-sided flag sets and 8.6 to 9.4 s with one (8.8 s both ways for Hanley and McNeil; 9.2 to 12.4 s in the run of 2026-12-02 with 8 parallel workers); alone on 30:30 (median of 3), 9.8 s with both and 8.0 s with one, against 12.7 s and 10.9 s before the MCSEs and k-hat were moved behind `details`, and 11.5 s with `details = TRUE`. |
| 6. Rhat and tail ESS | Against posterior on the same series (four markers, three hypotheses): R-hat to 6.7e-16, bulk ESS to 1.1e-14 relative, the tail ESS to 3.6e-15 relative. |

Not run here (left for the second run, and run there: see "The remaining model rows" below): from the "Robustness curve" row, separate sampler runs at r = 0.0005, 0.01, 0.1, 0.3, 1 and √2, the negative control (the unweighted average of p_r(δ = 0 \| y_s), which must fail away from r0), data with class splits 1:1, 1:4 and 1:9, the Kish ESS, R_eff, ESS_w and k̂ also with the full-z weights (μ in place of d), and the flag check at every grid point (it ran at 12 widths per marker); simulation-based calibration, the paper's worked example, the scale move on and off and the earlier step 2 (the sampler has no switch for them), truncated normal draws against Robert (1995), run times at N = 1,000 to 100,000, and the "MCSE estimates", "Linearised MCSE", "Digits" and "Tail rule" checks of "Monte Carlo error and digits". The hinge-move one-step check and the truncated normal checks on moderate and far bounds are unit tests in `tests/testthat/test-rocCurveBayesian-model.R`.

Findings for the spec:

1. The k̂ rule of the imprecise-estimate note fires on data where the estimate is good. On the binary marker (BF10 about 2,460) k̂ of t_s was above 0.7 in 90% of runs, and at n20.bf1000 in 97%, while the bias of log BF10 was below 0.01 and the reported error % matched the SD over seeds (ratio 1.00 and 0.96). So the note would show on ordinary data with BF10 near 1,000.
2. The two-sided robustness curve is BF10(r0) times the mean weight, so it carries the table's error at every width. The spec flags a width only by the weights, so with a very large or imprecise table BF the curve has no flagged widths (Hanley and McNeil: log BF10 off by about 2 at every width with a weight ESS near S). The one-sided curve has the extra condition on x_s(r0) for this; the two-sided curve has none.
3. The limit r → 0 of the curve is 1 only once the Cauchy tail r / (π d^2) is small against φ(d; 0, σ_d^2). For Hanley and McNeil (d_s about 10 σ_d) log BF10 at r = 1e-12 was still 3.7. The gate is met from the limit weights, as the spec words it.

## The remaining model rows (`bayes-phase2.R`)

`bayes-phase2.R` runs the model rows of "Validation (Bayesian)" that `bayes-model.R` left open. It runs the module's code (`R/rocCurveBayesian-sampler.R`) and checks it against the exact quadrature (`bayes-exact.R` and `bayes-reference-values.csv`), posterior 1.7.0, `stats::ks.test` and `stats::chisq.test`, and a sampler written after Robert (1995); the worked example of van Doorn et al. (2020) is checked against the quadrature. Run it from the repository root in the JASP Flatpak's R:

```sh
flatpak run --filesystem=$HOME/Apps --command=Rscript org.jaspstats.JASP --vanilla -e '.libPaths(c("/app/Modules/module_libs/jaspMetaAnalysis", .libPaths())); source("dev/validation/bayes-phase2.R")'
```

`P2_PARTS` picks the parts (`exacts` first, then any of `rtnorm`, `paper`, `moves`, `rhat`, `robust`, `linear`, `mcse`, `ordinary`, `sbc`, `coverage`, `time`), `P2_CORES` the workers, `P2_OUT` the cache folder (default `dev/validation/phase2-cache`, not committed), `P2_REPS` a smaller count for a trial and `P2_COVER_REPS` the coverage study's counts. Every fit is cached in chunks, with a seed per fit, so a run resumes where it stopped and a smaller run is a prefix of a larger one. Sampler variants (the scale move off, the earlier step 2, μ stored for the full-z weights) are made from the module's source text by exact substitutions that must each match once, so they follow the module's code; the unchanged variant reproduces the module's draws exactly (checked). Runs of 3 December 2026, R 4.5.2 (JASP 0.99.0 Flatpak), on 6 to 12 workers while another session ran JASP on the same PC.

Results, row by row (gates as in `dev/interface.md`):

| Row | Result |
|---|---|
| Truncated normal draws | `.rocBayesRtnorm` against the exact truncated CDF (on the log scale, on the side of the mean where the interval lies), 20,000 draws per interval, KS test: 9 moderate intervals ((-1, 1), (0.5, 2), (-3, -1), (-∞, 0.3), (-0.2, ∞), (2, ∞), (-∞, -2.5), (-4, 4), (1.5, 1.6)), smallest p 0.079. 9 far intervals ((5, ∞), (10, ∞), (30, ∞), (38, 40), (-40, -38), (35, 35.001), (8, 8.5), (-∞, -20), (39.999, 40)) against the exact CDF and, two-sample, against Robert's (1995) exponential-rejection sampler (proposal a + Exp(α*), α* = (a + sqrt(a^2 + 4)) / 2, upper bound by rejection): smallest p 0.064 and 0.22; Robert's draws against the exact CDF, smallest p 0.17. 45 bound pairs from -40 to 40 and ±∞ mixed in one call (90,000 draws): no NaN or Inf, every draw inside its bounds. All 19 gates pass (KS p > 0.001). |
| The paper's worked example | van Doorn, Ly, Marsman and Wagenmakers (2020), section 3.4 "Data example" and Figure 4: workday alcohol intake (Dalc, 1 to 5) of the 130 students who failed the math course (Math.T3 < 10) against the 265 who passed, from `DataExampleStudentMath.csv` of the paper's OSF material (osf.io/gny35). Only the counts per level enter the rank likelihood, so the script holds them: failed 83, 31, 9, 5, 2 and passed 193, 44, 17, 4, 7. Exact quadrature (positive = failed): log BF10 = -0.90283 (BF01 = 2.467, quadrature error 8e-14), log BF+0 = -0.28790, log BF-0 = -2.79679, δ median 0.1837, 95% interval -0.0668 to 0.4350. Module, 20 seeds at the default samples: mean BF01 2.466 (log BF10 -0.90263, SD over seeds 0.0128, mean error 1.18%), δ median 0.1837, interval -0.0666 to 0.4350 (AUC 0.552, 0.481 to 0.621); every log BF, quantile and robustness width (r = 0.0005 to √2) within 4 MCSE of the quadrature in every seed (gated). |
| Sampler moves | The scale move on and off (by substitution, λ = 1), and the earlier step 2 (δ from N(M^z, V^z)), with the hinge moves on; also the scale move and the hinge moves both off. 3 seeds per data set at the default samples, on 1 case against 200 controls (190 below), 6:54, 30:30 (BF10 about 350) and Hanley and McNeil. Every log BF and quantile without a note within 4 MCSE of the quadrature in every combination (all gates pass). Mean ESS of δ_s, d_s and t_s, and ESS per second (default / scale off / scale and hinges off / earlier step 2): 1:200: d_s 1,507 / 1,333 / 24 / 1,344 (358 / 326 / 8 / 326 per s), δ_s 5,303 / 5,546 / 5,116 / 141; 6:54: d_s 3,979 / 3,642 / 179 / 3,633 (1,236 / 1,240 / 86 / 1,102 per s), δ_s 6,365 / 6,203 / 3,414 / 2,090; 30:30: d_s 4,081 / 3,204 / 112 / 4,081 (1,245 / 982 / 46 / 1,188 per s); Hanley and McNeil: d_s 5,531 / 2,417 / 689 / 5,519 (1,665 / 654 / 266 / 1,715 per s), δ_s 5,470 / 3,129 / 1,521 / 5,440. t_s follows d_s. The run time with and without the scale move differed by -11% to +10% (mean of 3 seeds, within the noise of the shared PC); the scale move raises the ESS per second of d_s and t_s by 27% at 30:30 and 2.5 times for Hanley and McNeil, and changes it by less than 10% at 1:200 and 6:54. The earlier step 2 lowers the ESS of δ_s from 5,303 to 141 at 1:200 and from 6,365 to 2,090 at 6:54, and changes nothing at equal classes, as the spec says. Hinge acceptance 0.91 to 0.95. Run times were measured with other jobs on the PC, so they compare variants within the run, not absolute speed. |
| Rhat and tail ESS | Nine data sets (n20.bf10, n100split.bf10, n20.separated, Hanley and McNeil, n20.tie5bf10, 1:200, the binary marker, the paper's example, n100.bf1e10), default samples, three hypotheses, levels 0.5, 0.9, 0.95 and 0.999 (108 cases), against posterior on the same series: R-hat to 6.7e-16, bulk ESS to 1.1e-14 relative, tail ESS and n_α to 2.2e-14, n_h exact, the side rule's relative MCSE and the Bayes factor's MCSE (against `posterior::mcse_mean` of the linearised series) to 1.3e-15, k̂ of t_s, x+_s and x-_s to 1.5e-13 (against `posterior::pareto_khat`). The convergence note, the tail-rule notes and the side-rule note equal their conditions recomputed with posterior in all 108 cases (they fired 12, 23 and 16 times). All gates pass. |
| Robustness curve | Nine markers, 3 seeds each, default samples: class splits 1:1 (n100.bf10, 50:50; n20.bf10, 10:10), 1:4 (n100r14.bf10 and n100r14.bf1000, 20:80), 1:9 (n100split.bf10 and n100split.bf1000, 10:90; n20split.bf3, 2:18), five tie groups (n100.tie5bf1000) and Hanley and McNeil. At r = 0.0005, 0.01, 0.1, 0.3, 1 and √2: the curve from the run at r0 against the quadrature, two-sided and one-sided (432 unflagged, un-noted cases: largest \|error\| / MCSE 2.33); a separate sampler run at each width (162 runs) against the quadrature (432 cases without a note: largest 3.17) and against the curve within 4 combined MCSE (largest 2.73). Hanley and McNeil carries the very large note under every hypothesis, so its level flag is set in every seed and the shape is gated instead: largest \|shape error\| 0.0011 at the unflagged widths; under H- every width but r0 is flagged (18 rows), as in the first run; its separate runs all carry the very large note and are reported only. Negative control, the unweighted average of p_r(δ = 0 \| y_s): more than 4 MCSE from the quadrature at 3 to 6 of the 6 widths on every marker and seed where the level is gated (24 of 24; for example n100.bf10, seed 1: errors +0.012, +0.090, +0.084, +0.044, -0.013, -0.025 in log BF10 against MCSEs of 0.0004 to 0.012). Flags at all 400 grid widths against the rule recomputed with `posterior::ess_basic` and `posterior::pareto_khat` on the same weights and one-sided terms: equal on every width of all 27 runs. ρ = Var(d_s) / Var(δ_s): 0.05 to 0.06 at N = 100 with BF10 about 10 (any split), 0.12 to 0.14 at BF10 about 1,000, 0.17 with ties, 0.24 to 0.26 at N = 20, 0.39 to 0.41 for Hanley and McNeil. With the full-z weights (μ in place of d, σ^2 = 4 / N), ρ is the same at equal classes and rises at unequal ones: 0.40 (1:4), 0.66 to 0.68 (1:9), 0.73 to 0.74 (2:18), as the floor ((m - n) / N)^2 predicts. The smallest corrected weight ESS over the grid fell from 3,842 to 1,140 (1:4, BF10 about 10), from 3,502 to 575 (1:9), and from 2,639 to 78 (1:9, BF10 about 1,000, where 8 to 15 widths would be flagged with μ and none with d; largest k̂ 1.46 against 0.33). This confirms the choice of d. All 1,767 gates of the paper, moves and robust parts pass. |
| Linearised MCSE of the quantiles | 200 seeds per data set at the default samples, H1 (the negated n20.bf10 under H+); each run also records the tail-rule notes of the 95% limits (cache tag `linear2`; the quantiles equal those of the first run). Gate as decided on 2026-12-03 (Q2 of "Validation gates" in `dev/interface.md`): on the posterior CDF scale, h_s = F(q̂_s) - α with F the exact CDF, against the reported MCSE times the exact density at q̂_s; a limit whose tail note fires in any run is gated on the note instead (at most 1% of runs more than 4 MCSE off without a note). RMS ratio on the CDF scale at 2.5%, 50% and 97.5%: N = 2 0.93, 0.98, (1.02, exempt); n20.bf10 0.99, 1.01, 1.03; n20.separated 0.81, 1.10, (5.9 x 10^9, exempt); n20.tie5bf10 1.04, 1.04, 1.08; Hanley and McNeil 1.08, 0.99, 1.00; negated n20.bf10 under H+ 1.01, 1.00, 1.00. Every non-exempt mean of h_s lies within 3 SE plus the quadrature error. The two exempt limits are the 97.5% limits of N = 2 (note in 143 of 200 runs) and n20.separated (200 of 200): no run is more than 4 MCSE off without a note. On the δ scale the N = 2 limit has a right-skewed spread over seeds (exact 17.99, median 17.88, up to 45); the 57 seeds without the note average 2.06 below the exact value (SE 0.41) and the 143 with it 3.05 above, a selection effect of the note that the decision accepts, since the AUC limit shown is 1.000 in every seed (MCSE below 3e-13). Under separation the module's 97.5% limits range from 24 to 13,420 (exact 116.4) and the linearised MCSE breaks down (up to 4.6 x 10^13) where the density estimate underflows. 34 gates, all pass. Reported, not gated: the H- quantiles of n20.separated and Hanley and McNeil (posterior mass on that side about e^-12.5 and e^-33) have an RMS ratio below 1 on the δ scale (0.64 and 0.32 in the first run), and the side-rule note fires there in every run. |
| MCSE estimates (aSAH) | 500 seeds per marker, `samples` = 500. SD over seeds over the mean reported MCSE, H1 (gated, 0.85 to 1.15): s100b log BF10 1.02, AUC median 1.05, lower 1.06, upper 1.05; ndka 1.09, 1.12, 1.10, 1.11. H+ and H- (gated the same way): s100b 1.02 to 1.06, ndka 1.09 to 1.12, all pass. Bias of the mean against the quadrature: log BF10 -0.0019 (SD over seeds 0.050) for s100b, -0.0002 (SD 0.010) for ndka; AUC limits within 2e-5. |
| Digits | The decimals follow d = max(0, min(3, floor(-log10(2 MCSE)))) in every cell (gated, H1 and all hypotheses). Gate as decided on 2026-12-03 (Q3 of "Validation gates" in `dev/interface.md`): shown values that differ from the exact value rounded to the same decimals, against the position-aware prediction from each run's own τ and d, P(round(X, d) ≠ round(t, d)) for X ~ N(t, τ^2), with the SE clustered on the run, |O - E| / SE <= 4. H1, 3,000 cells: 513 observed against 434.9 (SE 21.5; binomial 18.0), z = +3.62, pass; all hypotheses, 9,000 cells: 975 against 852.4 (SE 33.6; binomial 24.7), z = +3.65, pass. The spec's first prediction, 0.8 τ / u, is reported: 540.5 (SE 20.0) under H1 and 1,158 (SE 29.8) over all hypotheses, z = -6.1. It is the probability averaged over a uniform position of the exact value in its rounding cell (1,154 without the small-τ approximation), but two fixed data sets give only 18 cells with fixed positions: where the exact value lies mid-cell almost no run differs, near a cell edge about half do. The observed counts lie above the position-aware prediction because the SD over seeds is 5% to 12% above the mean reported MCSE (inside the 15% the MCSE gate allows); with the empirical mean and SD per cell the prediction is 959 (SE 26). The H+ cells are near copies of the H1 cells (identical for s100b, whose posterior mass above 0 is about 1), which the clustered SE takes into account. |
| Tail rule and notes on ordinary data | Binormal continuous data (cases N(μ, 1), controls N(0, 1), μ = sqrt(2) Φ^-1(A)), N = 20, 50, 100, 300 and 1,000, classes 1:1 and 1:4, A = 0.5, 0.6, 0.75 and 0.9, 50 data sets each (2,000 fits), default samples, every hypothesis at the 95% and 99.9% levels. The tail-rule note (a limit with ESS_T < 400 or n_α < 20) under H1 at 95%: 55 of 2,000 runs, 2.75% (95% interval 2.1% to 3.6%); 1.1% at N up to 300 and 9.25% at N = 1,000, where it comes from N = 1,000 with A = 0.5: 32% (1:1) and 42% (1:4) of runs. There the ESS of d_s is low (130 to 1,900 of 10,000 in 16 data sets, against about 10,000 for δ_s, and 7,363 at A = 0.75), so ESS_T falls below 400; with 5,000 per chain the note fell from 50% and 38% to 12.5% and 12.5% on 8 data sets each. Other cells at or above 5%: N = 20, A = 0.9, 8% (1:1) and 24% (1:4), data near separation. Under H+ 2.25%, under H- (the data point the other way in most settings) 21.4%, with the side-rule note in 31.8%. At 99.9%: 2.6% (H1). Other notes under H1: imprecise estimate 1.25%, R-hat 4.55% (14.5% at N = 1,000), very large Bayes factor 26.2% (0%, 4.8%, 38.6% and 61.4% at A = 0.5, 0.6, 0.75 and 0.9); any note 31.2%, any note other than the very large one 4.95%. Robustness plot (H1, 10 data sets per setting, 400 runs): some width flagged in 5.0%, level flag in 26.0%, every width finite in all. No blank cell in any run. Decision rule of the spec (Q7), applied provisionally: the share under H1 at 95% on this mix is below 5%, so the default stays at 2,500 per chain. The share depends on the mix: on N = 1,000 alone it is 9.25%, and at A = 0.5 with N = 1,000 it is 32% to 42%. |
| Run time | Default samples, binormal A = 0.75, classes 1:1, median of 3 runs at N = 100 and 1,000, one run above, while another session ran JASP on the PC (load about 19 on 16 threads), so these are upper bounds: N = 100: fit 1.7 s, table 0.4 s, robustness plot 7.0 s (H1) and 8.7 s (H+); N = 1,000: 4.4 s, 0.4 s, 5.4 s, 7.0 s; N = 10,000: 28.6 s, 0.3 s, 5.0 s, 6.9 s; N = 100,000: 278 s, 0.3 s, 5.1 s, 7.0 s. So without the plot 2.1 s, 4.8 s, 29 s and 279 s, and with the plot (H1) 9.1 s, 10.2 s, 34 s and 284 s. The fit grows about linearly in N from 1,000 on; the robustness plot depends on S, not N. No tail-rule note in these runs; ESS of d_s 5,220 to 8,843. Over the 2,000 ordinary-data fits (6 to 12 workers in parallel) the mean time per fit with six table rows was 6.9 s at N = 20 and 11.9 s at N = 1,000. |
| Simulation-based calibration of δ | Talts et al. (2018), Algorithm 2, as the row specifies: δ ~ Cauchy(0, r), latent data N(±δ/2, 1), (m, n) = (10, 10), (5, 30), (30, 30), continuous and cut into 5 categories at Φ^-1(0.2), ..., Φ^-1(0.8), r = 0.707 and 1; 1,000 replications per setting (12,000 fits), 250 samples per chain, thinned to 99 draws at positions floor(i S / 99), rank of the true δ among them. No replication had a constant marker (no redraw). Stopping rule as decided on 2026-12-03 (Q4 of "Validation gates" in `dev/interface.md`): a fit whose smallest quantile ESS over the indicators of the 19 quantiles 0.05, ..., 0.95 of δ (`posterior::ess_quantile`; Talts et al. 2018, section 5.1) is below 99 runs again with the samples per chain doubled, up to 64 times 250; a fit still below 99 at the cap is thinned and ranked as it is, never dropped (cache tag `sbcq`; the first run, tag `sbc`, used the bulk ESS). 2,152 fits were extended, all but 20 of them with perfectly separated data (2,133 replications, 10% to 23% per setting); 787 separated fits ran 16,000 per chain, and 359 (3.0% of all fits) reached that cap with a quantile ESS still below 99. Gates (p > 0.001), chi-square on 10 bins and the ECDF test of Säilynoja, Bürkner and Vehtari (2022) with the simultaneous band from 20,000 simulated rank sets, per setting and, as decided on 2026-12-03, pooled over the separated replications and over the others. Per setting all 24 pass; p-values (chi-square, ECDF), r = 0.707: continuous (10, 10) 0.15, 0.45; (5, 30) 0.92, 0.45; (30, 30) 0.49, 0.73; 5 categories (10, 10) 0.32, 0.23; (5, 30) 0.72, 0.54; (30, 30) 0.018, 0.0078. r = 1: continuous 0.091, 0.33; 0.41, 0.95; 0.63, 0.39; 5 categories 0.33, 0.68; 0.86, 0.90; 0.12, 0.13. The 9,867 replications without separation, pooled: p = 0.43 and 0.43 (bins 946 967 1007 1017 1014 1015 939 958 987 1017). The 2,133 separated replications, pooled: chi-square p = 0.00116, ECDF p = 0.0146, so both pass the p > 0.001 threshold, but only just; the bins are 258 220 227 183 187 191 190 236 207 234, the same ∪ shape as under the bulk-ESS rule (end bins over middle bins 1.20, against 1.21 then; chi-square p 0.00095 then). The ∪ is about equally strong at every ESS level (1.24, 1.18 and 1.18 in the low, middle and top thirds of the quantile ESS) and in the 787 fits at 16,000 per chain (1.14), and ranks 0 or 99 occur 62 times against 42.7 expected. On `n20.separated` the raw δ_s are unbiased: over 240 seeds at the default samples, the mean share of draws at or below the exact 2.5%, 5%, 50%, 95% and 97.5% quantiles matches each level (|z| <= 0.56). So each run's draws are right on average, and the ∪ comes from the tail mixing slowly in a way neither the bulk ESS nor the quantile ESS measures. It was decided on 2026-12-03 (after Talts et al. 2018, section 5.1) that a ∪ shape that persists under the quantile-ESS rule fails the SBC gate: it persists, so this row fails for perfectly separated data, whatever the p-values say; the script records it as a known failure, which only a sampler change followed by a new SBC run without the ∪ clears. The binomial test of the ranks 0 or 99 (62 against 42.7 expected, p = 0.0029) is printed as information only. The remedy for separated data (a warning, or more draws) is decided separately; nothing was changed here. The table's numbers do not use the raw δ_s (they use M_s, V_s and d_s, whose quantiles under separation pass the quadrature gates in the first run and in "Linearised MCSE"); the raw δ_s enter R-hat and the band of the binormal plot under H1. The ranks are in `P2_OUT/sbc-ranks.csv`, those of the bulk-ESS run in `P2_OUT/sbc-ranks-bulk.csv`. |
| Coverage of the model's AUC interval | Settings (a) to (c) of "Coverage (frequentist behaviour)": (a) binormal equal variance, A = 0.5, 0.6, 0.75, 0.9, 0.97; (b) cases N(μ, 4), A = Φ(μ / sqrt(5)) = 0.5, 0.75, 0.9; (c) the data of (a) cut into 5 categories at Φ^-1(0.2), ..., Φ^-1(0.8), against the latent AUC; (m, n) = (1, 20), (5, 5), (10, 10), (10, 40), (30, 30), (100, 100), (300, 300); `samples` = 500; levels 0.5, 0.9, 0.95. The spec's counts: 2,000 data sets per setting, 1,000 at m, n >= 100 (156,000 fits; 3 data sets drawn again for a constant marker). The SE of a 95% coverage is 0.005 at 2,000 and 0.007 at 1,000. Baseline on the same data sets: the DeLong interval, AUC ± z SE cut to [0, 1], against the half-count AUC (equal to A in (a) and (b); from the category probabilities in (c)); at m = 1 its variance does not exist and it counts as not covering. Every setting is in `bayes-phase2-coverage.csv` (both intervals' coverage, the model's one-sided misses and widths at each level, the DeLong misses at 95%, the median AUC bias, and the shares of BF10 above 3 and below 1/3). Pooled 95% coverage, model (DeLong): (a) m, n >= 30, 0.946 (0.928; 20,000 data sets), with A <= 0.6 0.959 (0.948) and A >= 0.75 0.938 (0.914); m, n < 30, 0.939 (0.619, or 0.826 without m = 1). (b) m, n >= 30, 0.931 (0.934), A >= 0.75 0.913 (0.927); m, n < 30, 0.911 (0.839 without m = 1). (c) m, n >= 30, 0.946 (0.941); m, n < 30, 0.953 (0.881 without m = 1). 50% coverage, (a), m, n >= 30: 0.501 (DeLong 0.500). At A >= 0.75 in (a) the model's coverage is 0.931 at (30, 30) (0.934, 0.932 and 0.926 at A = 0.75, 0.9 and 0.97), 0.945 at (100, 100) and 0.946 at (300, 300), with the misses mostly above the interval (at (30, 30): 0.013 to 0.026 below, 0.048 to 0.053 above). This is the shrinkage of the Cauchy prior on δ towards 0: the median AUC is 0.023, 0.010 and 0.003 below A at (30, 30), 0.006 to 0.001 at (100, 100) and 0.002 to 0.0002 at (300, 300), so the interval sits a little low when the data are few, and the effect fades as N grows; at (1, 20) and A = 0.9 the median is 0.21 too low and the coverage 0.878. The DeLong interval undercovers more there (0.834 at (30, 30) and A = 0.97, misses mostly below). In (b) the model assumes equal variances, which these data break, and its coverage at A >= 0.75 is 0.913. Under A = 0.5 in (a) BF10 is above 3 in 0.7% to 2.5% of data sets at N >= 10 (9.5% at (1, 20)), and below 1/3 in 55%, 82% and 91% at (30, 30), (100, 100) and (300, 300); in (b) at A = 0.5, where the classes differ but the AUC is 0.5, BF10 is above 3 in 33.4% at (1, 20) and 0.6% to 7.3% elsewhere. No gate applies: a credible interval under a Cauchy prior has no frequentist guarantee at a fixed δ, and the spec gates the model's interval by the quadrature and SBC. |

Gates: the parts ran 1,883 distinct gates (paper, moves and robust 1,767; rtnorm 19; rhat 5; linear 34; mcse 28; ordinary 1; sbc 29), with the linearised MCSE, digits and SBC gates as decided on 2026-12-03 ("Validation gates" in `dev/interface.md`). All pass except one known failure: SBC under perfect separation (decision of 2026-12-03: the ∪ persisted after the minimum-quantile-ESS rerun). The failure comes from that decision, not from a p-value, and the script records it whatever the p-values say, as "1 known failure (SBC under separation)". It is cleared only by a sampler change followed by a new SBC run that shows no ∪. Printed as information only: ranks 0 or 99 among the pooled separated replications, 62 against 42.7 expected (one-sided binomial p = 0.0029), end bins over middle bins 1.20; the pooled chi-square (p = 0.00116) and ECDF (p = 0.0146) gates pass their 0.001 threshold. Under the gates as first written, three failed: the 97.5% limit of `n20.separated` and of N = 2 on the δ scale, and digits over all hypotheses against 0.8 τ / u; none of them pointed to an error in `R/rocCurveBayesian-sampler.R`.

Findings for the spec (second validation run):

1. The default number of samples (Q7). On the mix above the tail-rule share is 2.75% under H1 at 95%, below the 5% of the rule, so the default stays at 2,500 per chain (decided on 2026-12-03, Q1 of "Validation gates" in `dev/interface.md`; the large-N behaviour below is written into the spec, and the slow mixing of d_s is a known sampler issue for later work). On N = 1,000 alone it is 9.25%, and 32% to 42% at AUC 0.5, where the ESS of d_s is low; 5,000 per chain brings that to about 12%. The rule's outcome depends on which ordinary data are averaged, and the spec does not fix the mix.
2. The d_s chain mixes slowly at large N near δ = 0 (ESS 130 to 1,900 of 10,000 at N = 1,000 and AUC 0.5, against about 7,400 at AUC 0.75 and about 10,000 for δ_s); R-hat's note shows in 14.5% of runs at N = 1,000.
3. SBC under perfect separation fails, by the decision of 2026-12-03 (Talts et al. 2018, section 5.1). The separated replications keep a ∪ shape under the quantile-ESS stopping rule (bins 258 ... 234, end bins over middle 1.20; chi-square p = 0.00116, ECDF p = 0.0146, just inside the coded threshold), as strong at high ESS as at low, while the raw δ_s shares on `n20.separated` are unbiased (|z| <= 0.56 over 240 seeds): the δ_s chain's tail mixes slowly in a way the ESS estimates miss. The table does not use δ_s, but R-hat and the band of the binormal plot under H1 do. The remedy (a warning, or more draws) is open.
4. "Linearised MCSE": in a Cauchy-like posterior tail (perfect separation, N = 2) the upper limit on the δ scale is far from the exact value in some seeds and its linearised MCSE breaks down (up to 4.6 x 10^13). Under the gate decided on 2026-12-03 (CDF scale, flagged limits gated on their note) every case passes; at N = 2 the 57 seeds without the note are biased low, a selection effect the decision accepts.
5. "Digits": the spec's 0.8 τ / u holds only on average over a uniform position of the exact value in its rounding cell, which fixed data sets do not give (1,158 predicted, 975 observed over all hypotheses). Under the gate decided on 2026-12-03 (position-aware prediction from each run's τ and d, SE clustered on the seed) it passes: 975 against 852, z = +3.65 (H1: 513 against 435, z = +3.62).
6. Under H- with little posterior mass on that side (n20.separated, Hanley and McNeil) the quantile MCSE understates the spread over seeds 1.6 to 3 times; the side-rule note fires in every such run.
7. Coverage of the model's 95% AUC interval at the spec's counts: 0.946 at m, n >= 30 in setting (a) (DeLong 0.928). At AUC >= 0.75 it is 0.931 at (30, 30) and 0.945 to 0.946 at (100, 100) and (300, 300), with the misses mostly above: the Cauchy prior shrinks δ towards 0 (median AUC 0.010 to 0.023 low at (30, 30) for A = 0.75 and 0.9), an effect that fades as N grows. Reported, not gated, as the spec says.

## The Bayesian bootstrap against the references (`bayes-bootstrap-module.R`)

`bayes-bootstrap-module.R` checks the module's Bayesian bootstrap and paired comparison (`R/rocCurveBayesian-bootstrap.R`, sourced on its own with the sampler file for two helpers) against references computed without the module's code: the closed form, the four sums and the brute-force sum of `bayes-bootstrap.R`, `delong.R`, pROC 1.19.0.1, ROCnReg 1.0-9 (`pooledROC.BB`, with its own weights and spatstat.univar's `ewcdf`), per-draw loops over the m x n kernel in the spec's RNG order, and exact Beta laws. These are the rows "The Bayesian bootstrap" of "Validation (Bayesian)" in `dev/interface.md`, and its rows of "Monte Carlo error and digits" that concern independent draws. It prints PASS or FAIL per gate and stops if any gate failed. It also writes `tests/testthat/bayes-bootstrap-reference.csv` (the reference values of `test-rocCurveBayesian-bootstrap.R`, from the closed form, the per-draw loops after the analysis's seed, `delong.R` and the MCSE rule written out) and `bayes-bootstrap-module-values.csv`.

It needs ROCnReg and pROC, which are not in the JASP Flatpak's R. Run it from the repository root in an R that has them:

```sh
Rscript --vanilla dev/validation/bayes-bootstrap-module.R
```

`ROCNREG_LIB` puts library folders in front of `.libPaths()`, separated by ":" (unset, the script uses `.libPaths()` only), `BB_MCSE_RUNS` (default 500) sets the runs of the MCSE check, `BB_OUT` the folder of the values file. On this PC ROCnReg 1.0-9 (CRAN tarball, sha256 16a6f74b1d59cd6023111ce76857430aeae006e09fac6294f1ade26322c23191) and pROC 1.19.0.1 were installed into a private library for R 4.6.2, named in `ROCNREG_LIB`. ROCnReg imports np and pbivnorm, which need gfortran to build, and gfortran is not installed; so the library holds two empty stand-in packages with those names (`rocnreg-stubs`), and `pooledROC.BB`, which calls neither, runs unchanged. Its other imports (nor1mix, moments, spatstat.univar and spatstat.utils) are the real packages.

Run of 3 December 2026 (R 4.6.2, one core): 169 gates, all passed, in 191 s.

| Row | Result |
|---|---|
| Posterior mean | The module's exact mean equals the sample AUC by `delong.R` (sorted placements for N = 20,000) and by pROC `auc` to 1e-12 relative, on 24 data sets (aSAH s100b, ndka, wfns, age; Hanley and McNeil; the DeLong example; random data with N from 2 to 20,000, continuous, four values and rounded), both directions: 48 gates. |
| Posterior SD | (1) Equal to the closed form re-implemented and to the four sums before the algebra, to 1e-12 relative, on every data set up to N = 2,000, both directions. (2) Equal to the brute-force m x n x m x n sum on 60 random tied data sets with m ≠ n and m, n <= 8, and on the three small sets of `bayes-reference.R`. (3) Hand cases: one control with k of m cases above it, Var = A (1 - A) / (m + 1), for (m, k) = (5, 2), (7, 7), (9, 4), (4, 0); m = 1, n = 2, K = (1/2, 1): 1/48. (4) 10^6 draws normalised from `rgamma` (L'Ecuyer-CMRG): aSAH s100b z = 0.52, aSAH wfns z = 1.40, Hanley and McNeil z = 1.59 for the SD (gate \|z\| < 4, SE from the kurtosis). |
| Ratio to DeLong | Median of 20 data sets per setting, module SD over pROC's DeLong SE (divisors m - 1 and n - 1): 0.82 to 0.89 at 5:5, 0.86 to 0.96 at 5:20, 0.92 to 0.98 at 10:40, 0.97 to 1.00 at 30:30, 0.99 to 1.00 at 100:100 and 1.00 at 1,000:1,000 (rounded), over A from 0.5 to 0.97, continuous and tied. So "close to the DeLong SE" holds from about 30 per class; at 5 per class the posterior SD is 11% to 18% smaller. Every value is in `bayes-bootstrap-module-values.csv`. |
| AUC draws and interval | (1) Every draw and the limits at levels 0.5, 0.9, 0.95 and 0.999 equal a per-draw loop (rexp(n), rexp(m), the m x n kernel) after the same seed, to 1e-12, on 7 data sets with ties, both directions (4,000 draws). (2) ROCnReg `pooledROC.BB` with the same B after the same `set.seed`, tie-free data (aSAH age and the DeLong scores made tie-free by a small jitter, random N = 5, 100, 1,000), "higher" and "lower" (the marker negated): its weights equal the module's to 1e-12, its draws to at most 1e-15, and its 95% limits and mean to 1e-12. (3) One case above k of 20 tie-free controls, 40,000 draws: the limits at 7 levels against `pbeta(·, k, 20 - k)` within 4 SE, k = 3, 10, 17. |
| Draw order | Every chunk size from 1 to 23 gives identical draws, equal to the per-draw order, for (m, n) = (5, 3), (1, 6), (6, 1) and (1, 1); the chunk size is max(1, floor(2.5e7 / (n + m))). |
| Ties against ROCnReg | On aSAH s100b, aSAH wfns and Hanley and McNeil, ROCnReg's draw minus the module's equals (1/2) sum p q [x = y] to 6e-16. |
| Weights | sum p = 1 and sum q = 1 in each of 5,000 draws (7 controls, 3 cases), to 1e-12. |
| Weighted proportion | The case weight above s100b 0.205 (a pROC threshold) is Beta(26, 15): 10^5 draws against `pbeta` at 5 levels within 4 SE. |
| Paired mean and SD | On 4 aSAH pairs, both directions: the mean equals `delong.R`'s difference, the SD the closed form with L over the m x n matrix, the cross term the double sum by blocks and by the Fenwick sweep, and the sign counts of L the matrix's, to 1e-12. Brute force on 40 small tied data sets (m ≠ n). The Fenwick counts equal the block counts on 4,000 x 3,000 tied values (1.2 x 10^7 pairs); the sweep takes 2.3 to 3.4 s for 50,000 cases and 50,000 controls. |
| Paired draws and P(D > 0) | The D draws, the limits at 4 levels and P(D > 0) equal a shared-weight per-draw loop, to 1e-12, for the three aSAH pairs. Exact cases: identical orders give D = 0 in every draw and P = 0; every L >= 0 with one > 0 gives P = 1 and every D_b > 0; the mirror gives P = 0. Against 10^6 `rgamma` draws: P = 0.9205 against 0.9204, 0.0100 against 0.0076 and 0.0018 against 0.0027, each within 4 SE, SE = sqrt(P (1 - P) (1/B + 1/10^6)). |
| MCSE estimates | 500 runs with different seeds, samples = 500 (B = 2,000), aSAH s100b and ndka and their pair: SD over the runs over the mean reported MCSE 0.892 and 0.998 (s100b limits), 0.976 and 0.991 (ndka), 0.959 and 1.014 (pair limits), 1.036 (P(D > 0)); gate 0.85 to 1.15. |
| Digits | Over the same runs and the 7 cells: 745 shown values differed from the value at 10^6 draws, against 705.4 predicted by 0.8 τ / u per cell (4 binomial SE: 91.0). |
| Tail rule | At `ciLevel` 0.999 and B = 1,000, both limits and their MCSEs are numbers and both flags are set; at 0.95 neither is. |

Not run here: the coverage study of the Bayesian bootstrap interval and the paired difference ("Coverage (frequentist behaviour)"), which belongs to `coverage.R`.

Run time of the module code alone (R 4.6.2, one core, 10,000 draws, continuous data with equal classes): one marker 0.07 s at N = 100, 0.8 s at 1,000, 7 to 9 s at 10,000 and 78 s at 100,000; the comparison of two markers 0.1, 1.2, 9 to 11 and 116 s. The peak memory (R's `gc`) was 385 MB at N = 10,000 and 471 MB at 100,000.

## The cut-off table against the references (`bayes-cutoff.R`)

`bayes-cutoff.R` checks the module's cut-off code (`R/rocCurveBayesian-cutoff.R`, and the Bayesian bootstrap weights of `.rocBayesBootstrapLoop` in `R/rocCurveBayesian-bootstrap.R`) against references written without it: a base R loop over every threshold per draw for the `"optimal"` draws, ROCnReg 1.0-9 (its own `compute.threshold.YI.pooledROC.BB`, with the per-draw results returned instead of their summary, run on the weights of `pooledROC.BB` after the same `set.seed`), the weighted CDFs of spatstat.univar's `ewcdf` (the functions ROCnReg uses), `bayes-beta.R` (exact CDFs of PPV, NPV, LR+, LR- and J by integration; `qbeta` against integration and `uniroot`) and `cutoffs.R` (the classical criteria with ties kept). It covers the rows of "Validation (Bayesian)", "Cut-off table", the simulation-based calibration of the Beta parts and, for the cut-off numbers, the MCSE check of "Monte Carlo error and digits". It also writes `tests/testthat/bayes-cutoff-reference.csv`, the exact quantiles the tests read.

Run from the repository root in the JASP Flatpak's R, with the module installed in a library of its own and ROCnReg in a private library:

```sh
flatpak run --filesystem=$HOME/Apps --command=Rscript org.jaspstats.JASP --vanilla -e '.libPaths(c("<module lib>", "<ROCnReg lib>", "<ROCnReg stub lib>", "/app/Modules/module_libs/jaspMetaAnalysis", .libPaths())); source("dev/validation/bayes-cutoff.R")'
```

Run of 3 December 2026 (R 4.5.2, JASP 0.99.0 Flatpak, ROCnReg 1.0-9 and spatstat.univar from a private library): 494 gates in 3 min 46 s, 492 passed, 2 failed (both in the MCSE check, see below). Every number is in `bayes-cutoff-values.csv`.

| Row | Result |
|---|---|
| `"optimal"` draws (1): loop over every threshold | aSAH s100b and ndka, Hanley and McNeil (heavy ties), one case against 15 controls, an inverted marker; both directions; all four criteria; 400 draws each: the threshold identical in every draw, se_b, 1 - sp_b and J_b within 1e-12 (largest error 0), the tie count equal. 40 gates. |
| `"optimal"` draws (2): ROCnReg | Tie-free data (30 against 40, and 5 against 7), both directions (`"lower"` by negating the marker for ROCnReg), 2,000 draws: ROCnReg's weights equal the spec's draw order to 1e-15; `YI.s` = J_b, `TPF.s` = se_b, `FPF.s` = 1 - sp_b to 3.3e-16, and `thresholds.s` (an observed value v) maps to the module's midpoint above v in every draw with J_b > 0. At 5 against 7 under `"lower"` (the marker points the other way) 1,058 draws have J_b = 0; there ROCnReg takes the top value (nobody positive) and averages ties, the module takes -∞ (the spec's outer-pair rule), so those draws are compared on J only. A single case is not tried: ROCnReg then keeps its case weights as a vector and its Youden function stops. 8 gates. |
| `"optimal"` draws (3): fixed criteria and closest to (0, 1) | From `ewcdf` (positive above c), tie-free data and aSAH s100b, 500 draws: the threshold, se_b and sp_b equal in every draw. 6 gates. |
| `"optimal"` draws (4): equal weights | aSAH s100b and ndka, Hanley and McNeil, both directions, all four criteria: with every weight 1/m or 1/n the module's choice is one of the thresholds the classical criterion keeps (`cutoffs.R`), and `.rocSelectCutoff`'s lowest equals the reference's lowest. 24 gates. |
| `"optimal"` ties | Inverted marker (cases 1 to 10 below controls 11 to 30), 4,000 draws, Youden and closest: every draw takes -∞, J_b = 0, no other tie counted. A hand-made pair of draws with an exact interior tie: counted, lowest threshold used. 3 gates. |
| `"optimal"` at AUC = 0.5 (reported) | Both classes N(0, 1), 10,000 draws. m = n = 20: J* median 0.236 (95% interval 0.034 to 0.495), best threshold median 0.413 (-0.983 to 2.022). m = n = 100: J* 0.146 (0.062 to 0.260), threshold 0.077 (-0.798 to 1.506). No draw chose an outer threshold. J* sits well above its true value 0, as "What the `"optimal"` intervals can and cannot claim" expects. |
| Sensitivity, specificity (`"observed"`) | `qbeta` against integration and `uniroot`, levels 0.5, 0.9, 0.95, 0.999, four count sets (aSAH s100b at Youden, wfns at 4.5, s100b `"lower"`, and 3/0/2/1) with Beta(1, 1) and Beta(0.5, 0.5): within 1e-8 relative. |
| PPV, NPV, LR+, LR-, J (`"observed"`) | The exact CDF at the module's median and limits (10,000 draws) within 4 sqrt(α(1 - α)/B) of α, prevalence 0.1, 0.3 and the sample prevalence (PPV and NPV, two-dimensional integral), levels 0.5, 0.9, 0.95 (and 0.999 on s100b with Beta(1, 1)). With the 24 se and sp gates: 276 gates. |
| Draws (`"observed"`) | Re-implementation of the `rbeta` order (side with the smaller shape; se, sp, then π) after the same seed: every statistic within 1e-12 relative (8 gates). |
| Small priors | a = b = 0.1 with zero counts (TP 0 FN 10, TP 10 FN 0, TP 0 FN 1, TP 1 FN 0 and the mirror for TN, FP), 10^6 draws: no error rate exactly 0. The side computed as 1 minus the drawn one is exactly 1 in 2.4% to 3.1% of draws, as "Why the Beta prior starts at 0.1" predicts. 4 gates. |
| Simulation-based calibration | 10,000 replications per setting, a = b = 1, 0.5, 0.1, m = n or N_s = 5, 30, 200, 999 posterior draws: the ranks of the true se, sp, PPV and NPV (fixed prevalence 0.3) and of PPV and NPV under the sample prevalence, chi-square on 20 bins: smallest p 0.0055, all above 0.001 (54 gates). Replications redrawn because m = 0 or n = 0 (sample prevalence): from 0 (a = b = 1, N_s = 200) to 47,871 (a = b = 0.1, N_s = 5); the redraw depends on m only, so the posterior given m is unchanged. |
| MCSE estimates | 500 runs with seeds 1 to 500, `samples` = 500 (B = 2,000), aSAH s100b and ndka at Youden: the SD over runs against the mean reported MCSE for every median and limit of a draw-based row (`"observed"`: PPV, NPV, LR+, LR-, J; `"optimal"`: se, sp, PPV, NPV, LR+, LR-, J). 69 of 71 within 0.85 to 1.15 (0.905 to 1.15). Failed: `"optimal"` s100b, the upper limit of the specificity (1.376) and of PPV (1.401). The upper limit of LR+ there is infinite in 221 of the 500 runs and is not gated. |

Finding (open): the two failures come from an atom. Under `"optimal"` on s100b, 2.48% of draws (10^5 draws, seed 1) choose a threshold above every control, where sp_b = 1 and PPV_b = 1 exactly. The 97.5% limit therefore sits at the edge of that atom: in some runs it is exactly 1, in others just below. The spec's quantile MCSE (Q(α + 1.96 h) - Q(α - 1.96 h)) / 3.92 is 0 or small when both quantiles fall in the atom, so it understates the run-to-run SD there by about 1.4 times. The Best-threshold row's probability-scale MCSE, sqrt(P(1 - P)/B), would not have this problem. The script keeps the gate and reports the failure.

### Repair round (2026-12-03): statistics decisions Q1 to Q3 and the review's validation points

The script now follows the decisions in `dev/interface.md`, "Decisions: Cut-off table statistics": the outer pair is the threshold where everyone is positive in both directions (Q2, in the loop reference and the equal-weights row), and limits at a point mass are judged on the probability scale (Q1). Added: the 99.9% level on every count set of rows 4 to 6; ROCnReg's `compute.threshold.FPF.pooledROC.BB` (its own code, per-draw values returned): TPF.s equals the module's se_b under fixed specificity on tie-free data, 4 gates, largest error 2.2e-16 (ROCnReg's TPF function takes the threshold with TPF at most the target, so it does not match fixed sensitivity and is not used); row 8 counts exact zeros of se and sp as well as of fnr and fpr (none); the MCSE check covers the best threshold. In the MCSE check a limit whose bracket α ± 1.96 h reaches a value that at least 0.1% of 2 x 10^5 reference draws take exactly, and every limit of the best threshold, must pass (A) the SD over runs of the share of draws at the edge within 0.85 to 1.15 of sqrt(P (1 - P) / B), and (B) in every run the reference CDF at the module's limit brackets α within 4 h. Reduced run (SBC 1,000 replications per setting, MCSE 200 runs): 565 gates, all passed. Probability-scale results: the three best-threshold limits of s100b and ndka, (A) 0.949 to 1.028, (B) 200 of 200 runs each; the upper limits of specificity, PPV and LR+ on s100b (point mass at sp = 1, P = 0.976), (A) 1.028, (B) 200 of 200. The two failures of the first run are now judged by these checks and pass. No note was added for such limits in this round; the note came with decision Q1 (see "Decisions: Cut-off table statistics" in `dev/interface.md`).


## Binormal model with unequal variances (`bayes-binormal-model.R`, `bayes-binormal-model-quad.R`, `bayes-binormal-model-coverage.R`)

The checks of "Assumption checks" in `dev/interface.md` ("Validation (Bayesian)"). Run from the repository root in the JASP Flatpak's R, with the module installed in a library of its own:

```sh
BNMODEL_ROWS=nesting,onestep,swap,invariance Rscript dev/validation/bayes-binormal-model.R <module lib> <cache folder> [workers]
BNMODEL_ROWS=quad Rscript dev/validation/bayes-binormal-model.R <module lib> <cache folder> <workers>
Rscript dev/validation/bayes-binormal-model-coverage.R <module lib> <cache folder> <old slope cache> 2000 <workers> gated
```

Every long row caches its pieces in the cache folder and resumes from them. `BNMODEL_QUAD_SETS` limits the quadrature row to some data sets (its files then end in `-partial`); `BNMODEL_QUAD_CHECK=0` stops at the coarse grid.

Files of the quadrature row: `bayes-binormal-model-quad.csv` (the exact quantiles and the grid behind each), `bayes-binormal-model-mcse.csv` (RMS and share within 4 MCSE per data set and quantile), `bayes-binormal-model-quad-precision.csv` (the reference's precision against the smallest MCSE), `bayes-binormal-model-quad-check.csv` (the CDF change between the two grids), and `tests/testthat/bayes-binormal-model-reference.csv` (the exact quantiles for the tests). The gated coverage is in `bayes-binormal-model-coverage-gated.csv`.

Run of 3 and 4 December 2026 (R 4.5.2, JASP 0.99.0 Flatpak, 16 cores for the quadrature). Status: every decisive row has run. The separated 10:10 set fails the quadrature gate, a known failure by decision 10 (below). The report-only rows run in the hardening phase.

### Decisive rows (dev gates)

| Row | Result |
|---|---|
| Nesting | σ fixed at 1: δ_s, d_s, M_s and V_s identical to `.rocBayesSampler` over full default runs (S = 10,000) on tie-free data, tied data and the Hanley and McNeil ratings. PASS. |
| σ step, one step | Three settings (m, n, μ, g) = (6, 9, 1, 1), (3, 12, 2.5, 4), (10, 10, 0.3, 0.5): the law of t unchanged, KS p = 0.86, 0.79, 0.99. PASS. |
| ASIS, one step | The same settings: the law of t and of each case's z unchanged (Bonferroni, smallest p 0.64), every order kept. PASS, but a weak test: the move rarely moves (see "Sampler moves"). |
| Class swap | Quantiles of b and of 1 / b after the swap within 4 combined MCSE (0.2785, 0.5372, 0.9613 against 0.2852, 0.5633, 1.003). Quadrature (u grid): log L(δ, ϑ) - log L(δ, 1 - ϑ) shrinks with K, below 6e-5 at K = 16,000 at the three gate points. At the far point (δ = -0.7, ϑ = 0.55, reported only) it halves with each doubling of K (-0.0194 at K = 2,000 to -0.0027 at 16,000): the first-order convergence of the u grid (build decision 11), a quadrature error rather than a model error. PASS. |
| Invariance | An increasing transformation (exp) and direction "lower" on the negated marker give identical draws. PASS. |
| Quadrature reference: grid and precision | The s grid (build decision 11). At δ = 0, σ = 1 it gives log L + log(20!) = -1.9e-7 (t10x10, K = 4,000). Reference: the finer of two grids, tie-free 64 x 64 and K = 4,000 then 96 x 96 and K = 8,000; tied 128 x 128 and K = 1,000 then 192 x 192 and K = 2,000. Precision bar (build decision 12): for each data set and quantile, the change between the two grids at most 0.1 x the smallest MCSE the module reported. Largest ratio per data set: t10x10 2.1e-4, t5x15 5.6e-5, t15x15 3.9e-5, t2x18 5.6e-4, sep10x10 1.4e-3, Hanley 5.8e-4, cat20x20 3.0e-7. PASS on all 7. The CDF change at the coarse quantiles: at most 1.6e-6 without ties except sep10x10 (5.9e-6), 9.4e-7 for Hanley and 7.6e-10 for cat20x20. |
| Quadrature reference: the module (the gate) | 20 seeds per data set at default samples, against the s-grid references. All 6 tie-free and tied sets other than sep10x10: 720 of 720 estimates within 4 reported MCSE, and every RMS of (estimate - exact) / MCSE inside 0.52 to 1.54 (36 of 36 cells, range 0.724 to 1.428). PASS. Separated 10:10: 6 of 120 estimates outside 4 MCSE, and two RMS outside the band (b's 2.5% quantile 1.943, δ's 97.5% quantile 3.504). FAIL, a known failure by decision 10. Pooled RMS over all 840 ratios: 1.201. |
| Coverage, gated (100:100 and 300:300) | 24 settings (AUC 0.6, 0.75, 0.9; b 0.5, 0.75, 1, 1.5), 2,000 replications each, samples = 500. 95% coverage from 0.9405 to 0.9585, all 24 inside 0.918 to 0.982; pooled 0.9498, inside 0.935 to 0.965. PASS. Beside it on the same data: 90% coverage 0.884 to 0.914 (mean 0.900); `ordinal::clm` Wald 95% 0.9395 to 0.9555 (mean 0.948); the old slope (ROC-GLM) 0.9215 to 0.9565 (mean 0.938). At samples = 500 nearly every run carries a tail note (S = 2,000 makes n_α < 20), so the note share in this run says nothing about default samples. |

RMS of (estimate - exact) / MCSE per cell, against the s-grid references (band 0.52 to 1.54; sep10x10 is the known failure):

| Data set | b 2.5% | b 50% | b 97.5% | δ 2.5% | δ 50% | δ 97.5% |
|---|---|---|---|---|---|---|
| t10x10 | 0.918 | 1.204 | 1.012 | 1.031 | 1.277 | 0.724 |
| t5x15 | 0.926 | 1.137 | 1.034 | 0.777 | 1.192 | 1.260 |
| t15x15 | 0.840 | 0.887 | 1.011 | 1.216 | 1.158 | 1.143 |
| t2x18 | 0.760 | 1.089 | 0.889 | 0.789 | 1.112 | 0.969 |
| Hanley and McNeil | 1.052 | 1.011 | 0.846 | 0.843 | 1.315 | 1.428 |
| 5 categories, 20:20 | 1.198 | 0.896 | 0.754 | 0.908 | 1.177 | 1.030 |
| sep10x10 | 1.943 | 0.918 | 0.800 | 1.450 | 1.468 | 3.504 |

Correction of the reference (build decisions 11 and 12). The first run used the u grid, equally spaced in u, as the reference: 64 x 64 nodes and K = 4,000, checked against 96 x 96 and K = 8,000 (tied: 80 x 80 and K = 6,000). That check missed its bar of 1e-4 in the CDF on t15x15 (7.8e-4), t2x18 (1.8e-4), sep10x10 (1.2e-4) and the Hanley and McNeil ratings (1.4e-3). Two causes were found. (1) In K: the u grid converges at only about first order where σ < 1 (log L changes fell by a factor of 2.05 per doubling of K on the Hanley ratings, about 2.3 on t15x15), because the class density ratios change sharply within a tiny range of u near 0 and 1. The s grid (u = Φ(s)) fixes this: fourth order without ties, changes below 1e-9 from K = 1,000 to 4,000 with ties. (2) In the outer nodes, for the Hanley ratings (N = 109): the posterior of δ sat on about 6 Gauss-Legendre nodes at 64 nodes. An independent expert measured δ's 97.5% quantile moving by 1.18 MCSE from 64 to 80 nodes, and an RMS for that cell of 1.72 against the 64-node u reference (outside the band) and 1.43 against the 80-node one. Tied sets now use 128, then 192 nodes. Against the s-grid references the u grid at 64 x 64 and K = 4,000 was off in the CDF by 1.4e-4 (t10x10), 1.2e-4 (t5x15), 1.5e-3 (t15x15), 3.4e-4 (t2x18), 2.4e-4 (sep10x10), 1.8e-3 (Hanley) and 4.9e-5 (cat20x20). This corrects the reference only: the gate (4 MCSE, the RMS band) is unchanged, and no verdict changed from pass to fail. The fixed bar of 1e-4 was replaced by the relative bar of decision 12 (two independent reviews agree).

Separated data (decision 10, a known failure): on the separated 10:10 set the sampler mixes slowly in the Cauchy tail of δ, and the reported MCSE does not see it. The exact 97.5% quantile of δ is 108.4 (s grid). The 20 runs gave 31 to 243, with reported MCSEs from 5 to 2,881. The runs that never reached the tail report a small MCSE (seed 17: 38.2 with MCSE 5.3). One run's 2.5% quantile of b was 0.254 against the exact 0.143, with MCSE 0.014. The slope table's separation note says so: "The credible interval rests on a slowly mixing tail and may be approximate." A sampler move for the tail is on the roadmap. Because σ = 1 nests the equal-variance sampler exactly, its δ tail under separation probably behaves the same.

### Reported rows that ran

| Row | Result |
|---|---|
| Quadrature timing | On the s grid: 0.11 s per likelihood evaluation at K = 4,000 for tie-free N = 20; 0.20 s for the Hanley and McNeil ratings (N = 109, 5 groups) and 0.15 s for 5 categories at 20:20, at K = 1,000. The 192 x 192 grids at K = 2,000 took about 50 minutes per tied data set on 16 cores. |
| Sampler moves (decision Q4) | ESS per second of t's tail indicators (mean of 3 seeds, H = 4), plain against ASIS: N = 200: 295 against 263; N = 2,000: 211 against 195; 10:40: 173 against 144; separated: 65 against 175; binary: 52 against 53; one case in 200: 342 against 428; 5 categories: 351 against 267. ASIS not adopted. The hinge moves are essential (N = 200 without them: 48). |
| Tail-rule share (open question A) | 450 runs on ordinary data (sizes 10:40 to 500:500, AUC 0.6, 0.75, 0.9, b 0.5, 1, 1.5, 5 reps each), default samples: 18 runs (4.0%, 95% interval 2.4% to 6.2%) had a limit flagged by the tail rule. Below 5%, so c = 1. The flags come mostly from AUC 0.9 (20% at b = 0.5), with n_α just under 20. |
| Sampler time | About 5 to 6 s per marker at N = 200 with default samples, 15 to 18 s at N = 2,000; about 3 s per fit at samples = 500. |

### Report-only rows (hardening: run before release, not a dev gate)

By the gating rule of 2026-12-03, these run in the hardening phase before the release, not before `dev`. Not run yet:

- Simulation-based calibration (6 settings x 1,000 replications).
- Against maximum likelihood at large n (`ordinal::clm`, the ML ratio).
- Run time at N = 100 to 100,000.
- Coverage at small n (10:10, 10:40, 30:30, 50:200) and with 5 categories.
- Stan, as an independent MCMC beside the quadrature.
