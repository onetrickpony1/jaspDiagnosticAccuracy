Bayesian ROC Curve
==========================

**Experimental.** This analysis is still being tested. Its options, numbers, notes and wording may change in a later version.

The Bayesian ROC curve tests whether one or more test variables (markers) separate the two classes of an outcome, and estimates the area under the curve (AUC). An example is patients with and without a disease. For each marker it gives a Bayes factor and the posterior median of the AUC with a credible interval. If you ask for them, it also gives more: an AUC without a distributional model, a cut-off table, a comparison of markers, plots and two assumption checks.

The analysis uses the latent normal rank-sum model of van Doorn, Ly, Marsman and Wagenmakers (2020). It is the model and the prior of JASP's Bayesian Mann-Whitney test. Only the order of the marker values enters the model. One posterior gives both the Bayes factor and the posterior of the AUC.

The AUC is the probability that the marker ranks a randomly chosen positive case above a randomly chosen negative case, in the direction you set. An AUC of 0.5 means the marker does no better than chance; 1 means it separates the classes perfectly.

### Assumptions
- The outcome gives the true class of each case, without error.
- The cases are independent of each other. The numbers of positive and negative cases are taken as fixed: the model says nothing about the prevalence.
- On some increasing transformation of the marker, both classes are normal (the binormal model). The transformation does not need to be known.
- On that scale the two classes have the same variance and differ only in location. In ROC terms the curve is the equal-variance binormal curve, TPR = Φ(δ + Φ⁻¹(FPR)). It is symmetric about the anti-diagonal, and its binormal slope is 1.

The ROC plot shows the model's curve beside the observed curve, so a misfit is visible. The assumption checks look at the last two assumptions directly (see "Assumption checks" below). The Bayesian bootstrap table gives an AUC that does not need them.

### Input
-------

#### Assignment Box
- Outcome: the true class of each case. The variable (nominal or ordinal) must have exactly two levels after rows with a missing outcome are removed. Levels with no cases are dropped first. An empty cell counts as missing.
- Positive level: the level of the outcome that counts as positive (the cases). The other level is negative (the controls). By default this is the second level.
- Test Variables: one or more markers (scale or ordinal). Each marker gets its own rows and plots; the ROC plot shows all markers together. An ordinal marker with text labels uses its level order (1, 2, ...), and a footnote says so. The model uses only the order of the values, so the spacing of the labels does not matter.

#### Direction
Which marker values point to the positive level. The direction is never chosen from the data.
- Higher values indicate positive. This is the default.
- Lower values indicate positive.

#### Alt. Hypothesis
The alternative hypothesis that the Bayes factor tests against the null hypothesis (see "What the null hypothesis means" below).
- AUC ≠ 0.5: the marker separates the classes in either direction. This is the default.
- AUC > 0.5: the marker points the way the direction states.
- AUC < 0.5: the marker points the opposite way.

Use a one-sided hypothesis only when the direction was fixed before you saw the data, for example for a preregistered marker. Choosing the side after looking at the data is not valid: the side the data favour always gets the larger Bayes factor. The default is two-sided for a reason. Many users never change the direction. A marker that points the other way then gets a small BF₊₀ under AUC > 0.5, which reads as evidence for no discrimination. Under the two-sided default the same marker gets a large BF₁₀ and an AUC below 0.5, which shows that the direction is set wrong.

#### Bayes Factor
- BF₁₀: the evidence for the alternative hypothesis against the null hypothesis. This is the default.
- BF₀₁: the evidence for the null hypothesis against the alternative, 1 / BF₁₀.
- Log(BF₁₀): the natural logarithm of BF₁₀ (of BF₊₀ or BF₋₀ under a one-sided hypothesis). It always shows a finite number, also when BF₁₀ is too large to store.

#### Credible interval
- The level of every central credible interval in the tables, and of the band in the ROC plot. The default is 95%.

#### Tables
- AUC without a distributional model (Bayesian bootstrap): a posterior of the AUC that assumes no binormal form (see "The Bayesian bootstrap" below). Off by default.
- Cut-off table: the posterior median and credible interval of the sensitivity, specificity, PPV, NPV, likelihood ratios and Youden's J at the cut-off of each marker. It does not use the latent model. Off by default. See "The cut-off table" below.
- Compare markers (Bayesian bootstrap): the posterior of the difference between the AUCs of each pair of markers, without a distributional model. Enabled with two or more test variables. Off by default. See "The comparison of markers" below.

#### Cut-off Criterion
How the threshold in the cut-off table is chosen. Enabled when the cut-off table is on. The criteria are those of the classical ROC Curve analysis.
- Youden index: the threshold with the highest sensitivity + specificity - 1. This is the default.
- Closest to (0, 1): the threshold closest to the top-left corner of the ROC plot, that is, the lowest (1 - sensitivity)² + (1 - specificity)².
- Fixed sensitivity: among the thresholds with at least this sensitivity, the one with the highest specificity; if several share it, the one among them with the highest sensitivity. The minimum sensitivity lies between 0 and 1, not at either end. The default is 0.9.
- Fixed specificity: among the thresholds with at least this specificity, the one with the highest sensitivity; if several share it, the one among them with the highest specificity. The minimum specificity lies between 0 and 1, not at either end. The default is 0.9.
- Threshold: classify every case with the value you enter, using the rule set by the direction. The value is on the scale of the markers, and the same value is used for every marker. The default is 0.

Except for Threshold, the criteria choose from pROC's thresholds: the midpoints between neighbouring observed values, plus -∞ and ∞. A case is classed as positive when its value is at or above the threshold (higher values positive), or at or below it (lower values positive).

#### Cut-off
Which question the cut-off table answers. Enabled when the cut-off table is on and the criterion is not Threshold.
- The cut-off chosen on these data: how accurate is the threshold you will use? This is the default. A threshold you type is always handled this way.
- The best cut-off in the population (Bayesian bootstrap): what is the best threshold in the population, and how good is it?

#### Prevalence for PPV and NPV
The prevalence used to compute the positive and negative predictive values from sensitivity and specificity. Enabled when the cut-off table is on.
- Sample prevalence: the share of positive cases among each marker's complete cases, with its posterior. This is the default. It is right for a cross-sectional (cohort) sample, not for a case-control sample (see "The cut-off table").
- Custom: a prevalence you enter, between 0 and 1, not at either end. The default is 0.1.

#### Prior for Proportions
The Beta(a, b) prior of the cut-off table. Enabled when the cut-off table is on, unless the cut-off is the best cut-off in the population.
- Beta prior: parameter a, Beta prior: parameter b: each from 0.1 to 10,000. The default a = b = 1 is the uniform prior. a = b = 0.5 is Jeffreys' prior.

#### Plots
- Prior and posterior: the prior and the posterior of the effect size δ for each marker, with the AUC on a top axis. Off by default.
  - Additional info: adds the Bayes factor, a probability wheel, and the posterior median of δ with its credible interval. On by default.
  - Credible interval: the level of that interval. The default is 95%.
- Bayes factor robustness check: the Bayes factor for Cauchy prior widths from 0 to 1.5 (to 2 when the prior width is above 1.5). Off by default.
  - Additional info: marks the Bayes factor at your prior width, at the wide (1) and the ultrawide (√2) width, and the largest Bayes factor. On by default.
- ROC curve: the observed ROC curve of each marker, with the model's curve and its credible band. Off by default.

#### Assumption Checks
- Binormal plot: each marker's operating points on normal quantile axes, with the curve of a latent normal model with unequal variances. Off by default.
  - Posterior predictive band: a pointwise band around that curve, at the level you set. Off by default; the default level is 95%.
- Binormal slope: a table with the posterior of the binormal slope b from the same model. Off by default.

#### Prior
- Cauchy prior scale: the scale r of the Cauchy prior on δ, above 0 and at most 2. The default is 0.707, as in JASP's Bayesian Mann-Whitney test.

#### Posterior Draws
- No. samples: the number of kept samples per chain, from 250 to 25,000. The default is 2,500. The model runs 4 chains, so the total number of posterior draws is 4 times this number (10,000 at the default). The Bayesian bootstrap tables and the cut-off table use the same total. The one exception is the binormal model of the assumption checks, which can run up to 4 times as many (see "Assumption checks").
- Monte Carlo error: adds a column MCSE with the Monte Carlo standard error to every table with numbers from random draws. Off by default.

#### Repeatability
- Set seed: makes the random draws repeatable. The seed is set again before the draws of each marker, and once before the comparison of markers. The default seed is 1.

### The model
-------
Each person has a latent value z. For a case z ~ N(δ/2, 1), for a control z ~ N(-δ/2, 1), all independent given δ. The observed marker is an unknown increasing function of z. So the likelihood is the probability that the latent values have the same order as the observed values (the rank likelihood). Under direction "lower" the marker is negated first.

The model's AUC is P(Z_case > Z_control) = Φ(δ / √2). It is 0.5 exactly when δ = 0. So the labels AUC ≠ 0.5, AUC > 0.5 and AUC < 0.5 are exact within the model.

The prior is δ ~ Cauchy(0, r), with r the Cauchy prior scale. It is written as δ | g ~ N(0, g) with g ~ Inverse-Gamma(1/2, r²/2), as in van Doorn et al. (2020). Under a one-sided hypothesis the prior is truncated to that side.

#### What the null hypothesis means
H₀ is δ = 0 in this model. Under the model's assumptions this means that the two classes have the same distribution of marker values. It is not a model-free hypothesis "AUC = 0.5". If the latent variances differ, the classes can differ while the AUC is 0.5. The Bayes factor is designed for the equal-variance case.

#### The prior on the AUC scale
The Cauchy prior on δ implies a prior on the AUC. Under the two-sided H₁ with width r, P(AUC > a) = 1/2 - arctan(√2 Φ⁻¹(a) / r) / π for a above 0.5, and the same mass lies below 1 - a.

| Width r | P(AUC > 0.6) | P(AUC > 0.7) | P(AUC > 0.8) | P(AUC > 0.9) | P(0.4 < AUC < 0.6) |
|---|---|---|---|---|---|
| 0.707 (default) | 0.351 | 0.242 | 0.171 | 0.118 | 0.299 |
| 1 (wide) | 0.390 | 0.297 | 0.222 | 0.160 | 0.219 |
| √2 (ultrawide) | 0.421 | 0.346 | 0.277 | 0.211 | 0.158 |

Under a one-sided hypothesis the probabilities on its side double: at the default width the prior gives an AUC above 0.8 a probability of 0.341 under AUC > 0.5. At the default width, half the prior mass lies on AUCs between 0.309 and 0.691.

The prior pulls δ, and so the AUC, towards 0.5. With few cases the pull is visible: in simulations the posterior median of the AUC lay a little closer to 0.5 than the true AUC (by 0.010 to 0.023 at 30 cases per class and a true AUC of 0.75 or 0.9). The pull fades as the classes grow (see "How the analysis behaves in simulations").

#### The posterior of the AUC
The table gives the posterior median of the AUC and the central credible interval. They are Φ(q / √2) of the median and of the quantiles q of δ, because quantiles carry over through this increasing function. The median is used, not the mean: under perfect separation the posterior of δ has no mean.

The posterior is conditional on the alternative hypothesis (H₁, or the one-sided H₊ or H₋), as in JASP's Bayesian t-tests. It is not averaged over H₀ and H₁. Under a one-sided hypothesis it is restricted to that side of δ = 0.

#### Ties
The model and the sample AUC treat ties in different ways.
- In the model, tied values are values whose order is not observed. Their latent values are unordered among themselves, but lie above every latent value of the next lower group of tied values, and below every value of the next higher group. The model's AUC Φ(δ / √2) has no tie term.
- The sample AUC (the "Sample AUC" column, the classical AUC and the mean of the Bayesian bootstrap) counts a tie between a positive and a negative case as one half.

So with heavy ties (for example a rating scale) and a real difference between the classes, the model's AUC lies further from 0.5 than the sample AUC. Neither is wrong: they estimate different quantities.

#### The sampler
The posterior is computed by data augmentation: a Gibbs sampler over the latent values, δ and g, as in van Doorn et al. (2020), with extra moves that change the latent values together and leave the posterior unchanged. The model runs 4 chains, one after the other. Each chain discards a warm-up of 1,000 sweeps (or a fifth of the samples per chain, if that is more) and keeps the number of samples you set.

Under perfect separation (no case value lies below a control value, or the mirror), the sampler adds an interweaving move for δ (after Yu and Meng, 2011). There the data give no bound for δ on one side, and the move lets δ reach far into the Cauchy tail. Whether the move runs is fixed from the data before sampling. On other data the sampler is unchanged.

#### The Bayes factor and its error
The Bayes factor is the Savage-Dickey density ratio: the prior density of δ at 0 divided by the posterior density at 0 (Wagenmakers, Lodewyckx, Kuriyal, & Grasman, 2010). The posterior density at 0 is the average, over the draws, of the exact density of δ at 0 given the draw's latent values. A one-sided Bayes factor is the two-sided one times the ratio of the posterior to the prior mass on that side (Morey & Wagenmakers, 2014).

The error % is 100 times the Monte Carlo standard error of the Bayes factor divided by the Bayes factor, as in JASP's Bayesian t-tests. For Log(BF₁₀) the same number is shown. When the data contradict a one-sided hypothesis (BF₊₀ or BF₋₀ well below 1), the error % of that Bayes factor can understate its Monte Carlo error by about 2 times. The Bayes factor then stays small, so its reading does not change.

Under a one-sided hypothesis the Bayes factor and the posterior density drawn in the prior and posterior plot use one estimate of the mass on the side of the hypothesis. The median and the credible interval, in the table and in the plot's text, use another. Both are consistent, and they differ only by Monte Carlo error. So under AUC > 0.5 or AUC < 0.5 the plotted median need not split the drawn area exactly in half.

#### Rhat
Rhat is the larger of the bulk and the tail R-hat of Vehtari, Gelman, Simpson, Carpenter and Bürkner (2021). It is computed on every series of draws behind a number in the row, not only on δ. Under strong evidence the Bayes factor and the limits rest on series that can mix worse than δ. The table shows the largest. A series that is constant has no Rhat and is skipped.

#### Why the results can differ from JASP's Bayesian Mann-Whitney test
The analysis uses the same model and prior as JASP's Bayesian Mann-Whitney test. On the same data and prior width the numbers can still differ, by more than Monte Carlo error, for these reasons:
1. A different estimator of the posterior density at δ = 0. This analysis averages exact conditional densities over the draws; that test fits a smooth density (logspline) to the draws of δ.
2. Warm-up. This analysis discards a warm-up of each chain; that test keeps every iteration from the start values.
3. A difference in the sampler: the steps that update the latent values and δ are not the same, and the chains differ (4 chains here, 5 there).

### Monte Carlo error, digits and warnings
-------
Numbers from random draws vary a little from run to run without a seed. No number is ever left out because of Monte Carlo error. It is shown, and a note warns when it rests on few effective draws. Only a number that does not exist (for example 0 / 0, or a marker without a curve) leaves an empty cell.

- Digits: the median AUC and its limits, the limits of the Bayesian bootstrap and of the comparison, P(Δ > 0 | data), the median and limits of b, and the cut-off statistics other than PPV, NPV and the best threshold are shown with d decimals, d = max(0, min(3, floor(-log10(2 × MCSE)))). So, while the MCSE is below 0.5, one MCSE is at most half a unit of the last decimal shown. PPV and NPV use significant digits, and the best threshold the digits of the thresholds. The last digit can still change between runs without a seed. The Monte Carlo error option shows the MCSE itself.
- The credible limits of the model: a limit needs enough effective draws beyond it (an effective sample size of at least 400, and at least 20 effective draws in the tail). When it has fewer, a note says the limit may be imprecise. Under a one-sided hypothesis the mass on the side of the hypothesis must also be precise; when it is not, a note names the median and both limits.
- Limits from independent draws (the Bayesian bootstrap, the comparison and the cut-off table): a limit with fewer than 20 draws beyond it gets a note, for example a 99.9% interval from fewer than 40,000 draws.
- The Bayes factor: when its error is above 20%, the JASP guideline (van Doorn et al., 2021), or a diagnostic of its draws (the Pareto k̂ of Vehtari, Simpson, Gelman, Yao, & Gabry, 2024) is above 1, a note says the estimate is imprecise.
- Very large Bayes factors: when BF₁₀ is above 10⁶, the estimate rests on a very small posterior density at δ = 0, and its error % is no longer reliable. A note then says to read it only as very strong evidence for H₁. Under a one-sided hypothesis whose own Bayes factor is not above 10⁶, the note says the estimate is unreliable. A BF₁₀ too large to store shows as ∞; Log(BF₁₀) still shows a number.
- With the default samples the limit note is rare on continuous data of up to 1,000 cases. It is more common at N = 1,000 when the AUC is near 0.5, where the chains mix more slowly (see "How the analysis behaves in simulations"). More samples made it rarer there.

### The Bayesian bootstrap
-------
The table "AUC without a Distributional Model (Bayesian Bootstrap)" gives a posterior of the AUC that does not assume the binormal form. Each draw gives the cases and the controls random weights, from two independent flat Dirichlet distributions (Rubin, 1981). The AUC of a draw is the weighted sample AUC (Gu, Ghosal, & Roy, 2008), with ties counted one half. The classes have separate weights, so the class sizes are fixed, as in a stratified bootstrap.

How to read it:
- It has no prior to state or check. It is the limit of the posterior under a Dirichlet process prior as that prior's weight goes to 0, a limit that is not the posterior of any proper prior. So it is an approximation to a nonparametric posterior that the data drive. It is not the posterior of a noninformative prior.
- Its posterior mean is exactly the sample AUC. Its SD is computed exactly, not from draws. With about 30 or more cases in each class the SD is close to the DeLong standard error of the classical analysis. With 5 per class it is 11% to 18% smaller.
- It puts mass only on the observed values, so it cannot express values not yet seen. It is overconfident when a class is small or the classes barely overlap. When the classes do not overlap at all, every draw gives the same AUC, and a note says so.

Why it can differ from the model's AUC in the main table:
1. It assumes no binormal form. The model's AUC is that of the best-fitting equal-variance binormal curve.
2. It counts ties one half. The model orders tied values latently (see "Ties").
3. It has no prior pull towards 0.5.
4. It is not conditional on H₁ and has no point null.

### The comparison of markers
-------
The table "Paired Comparison of AUCs (Bayesian Bootstrap)" gives, for each pair of markers, the posterior of the difference between their AUCs without a distributional model (ties counted one half), from the Bayesian bootstrap. Each draw gives every person one weight, shared by all markers. These shared weights carry the correlation between the markers. This construction is the module's own; no published paired Bayesian bootstrap comparison of AUCs was found.

It compares the sample AUCs, not the model's AUCs. It is nonparametric and descriptive. It is not a test and has no Bayes factor. It uses only the rows where the outcome and every marker are present.

### The cut-off table
-------
The cut-off table does not use the latent model. That model uses only the order of the values, so it says nothing about where a threshold lies on the marker's scale.

The table answers one of two different questions. Neither is a better answer to the other's question.

#### The cut-off chosen on these data (the default)
How accurate is the threshold you will use? The criterion chooses the threshold on these data, with the code of the classical analysis, or you type it. At that threshold the counts give the posteriors under a Beta(a, b) prior:
- Sensitivity ~ Beta(TP + a, FN + b) and specificity ~ Beta(TN + a, FP + b). Their median and limits are exact.
- The sample prevalence ~ Beta(n Positive + a, n Negative + b). A custom prevalence is a fixed number.
- PPV, NPV, LR+, LR− and Youden's J follow from these, by the classical formulas, in each of 4 × samples random draws.

When several thresholds are exactly equally good, each gets its own block of rows.

A posterior conditions on the data, so the choice of the threshold on the same data does not enter it (Dawid, 1994). That does not remove the optimism of a chosen threshold. The threshold that looked best tends to be one whose accuracy was high by chance (Leeflang, Moons, Reitsma, & Zwinderman, 2008). So when the criterion chose the threshold, a note says that its accuracy in new data is likely to be lower.

Why the Beta prior starts at 0.1: with a count of 0 and a much smaller prior parameter, many random draws of a proportion round to exactly 0 or 1 in the computer's arithmetic, and ratios such as LR+ would then divide by 0. From 0.1 on, this does not happen in practice.

#### The best cut-off in the population (Bayesian bootstrap)
What is the best threshold in the population, and how good is it? In each Bayesian bootstrap draw the criterion chooses the threshold again, on the weighted ROC points. So the threshold has a posterior of its own. No Beta prior is used. The sample prevalence is drawn from Beta(n Positive, n Negative).

The table then has a "Best threshold" row and no threshold column, and a note gives the threshold the criterion chooses on these data, for reference. The median and limits of the best threshold are actual thresholds of the marker. Its MCSE cell is on the probability scale: the Monte Carlo error of the share of draws at or below the value shown. A limit at an outer threshold shows as -∞ or ∞, with a note on the share of such draws.

What its intervals can and cannot claim:
- The best Youden's J is biased upwards. The maximum of a noisy curve is biased upwards, and in every draw the best J is at least the J of the threshold chosen on the data.
- The best threshold is the argmax of a curve. For a related argmax estimate, the maximum score estimator, the ordinary bootstrap is inconsistent (Abrevaya & Huang, 2005). The same is expected, though not proved, for the Bayesian bootstrap. The interval also fails when the best J is near 0, or when several thresholds are nearly equally good.
- So these intervals have no coverage guarantee. With two identical classes (true best J = 0), the posterior median of the best J was 0.236 at 20 cases per class and 0.146 at 100 per class.

#### Common to both
- Every statistic reports the posterior median, not the mean. The mean of LR+ can be infinite.
- The sample prevalence treats the sample's mix of cases and controls as information about the population. That holds for a cross-sectional (cohort) sample, not for a case-control sample, where the design sets the share of cases. For case-control data, enter the prevalence of the population as a custom prevalence.
- An infinite limit (LR+ or LR−) shows as ∞, with a note. A statistic that is 0 / 0 in some draws is summarised over the other draws, with a note giving the share left out.
- A limit at a value that many draws share exactly can change between runs more than its MCSE says. A note then says so.
- Accuracy is left out: it mixes sensitivity and specificity by the sample's class mix.

### Assumption checks
-------
The two checks look at assumptions 3 and 4 of the model: the binormal form, and equal latent variances (a binormal slope of 1). As in JASP's other Bayesian analyses, they are a plot and an interval, with no test and no Bayes factor.

#### The binormal model with unequal variances
Both checks use a second model. It is the model of the main table, with one change: the cases' latent SD σ may differ from the controls' (fixed at 1). It is the binormal model of Dorfman and Alf (1969) with the ranks as data, the form of Gu and Ghosal (2009). It has the same rank likelihood and the same Cauchy prior on δ, the mean difference in units of the root mean square of the two SDs. So its AUC is still Φ(δ / √2). The variance share σ² / (1 + σ²) has a uniform Beta(1, 1) prior, the default of JASP's Robust T-Tests for the same quantity. The prior 95% interval of b is 0.160 to 6.245, and P(0.5 < b < 2) = 0.6. This model does not replace the model of the main table.

The binormal slope is b = 1 / σ, the ratio of the latent SDs (controls over cases). The binormal ROC curve is Φ⁻¹(TPR) = a + b Φ⁻¹(FPR), a straight line on normal quantile axes. The main table assumes b = 1.

This model mixes more slowly. When its convergence note or a limit note would show after the default run, its chains continue from where they stopped, up to 4 times the samples per chain in all, and every number uses all the draws. A note then gives the samples used and says whether most values are tied. There is no such extension for a marker with two distinct values, for perfect separation, or for one case or one control, where more draws cannot help.

#### Binormal plot
- Points: the marker's operating points at pROC's thresholds, at (Φ⁻¹(1 - specificity), Φ⁻¹(sensitivity)). On continuous data they form a staircase. A point with a rate of 0 or 1 lies at infinity and is left out. The slope table still uses those cases: its model uses the ranks of all values.
- Curve: the posterior median of a + b x at each point of the axis, from the model with unequal variances.
- Band (Posterior predictive band): where the operating points of a new data set of the same class sizes would fall if the binormal model held, with its parameters drawn from their posterior (Gelman, Meng, & Stern, 1996). The band is pointwise, so with many points a few outside it are expected even when the model holds. It uses the data twice, to fit and to check, so it is conservative: points well outside it are a real sign, points inside it are weaker evidence that all is well.
- A marker with no operating point that has both rates strictly between 0 and 1 (perfect separation, or one case or one control) gets a plot error instead.

#### Binormal slope table
- Median b and the credible interval at the level of "Credible interval", from the draws of b. b does not depend on the alternative hypothesis.
- Rhat: the larger of the Rhat of log σ and of δ.
- Under perfect separation, with two distinct values or with small classes, the data say little about b, and its interval mostly follows the prior. The first two cases get a note.

#### What to conclude
- Points close to a straight line: the binormal form fits. It often does: binormal curves fit closely the ROC curves of many pairs of non-normal distributions (Hanley, 1988). A curved pattern means that no increasing transformation makes both classes normal; b then summarises the tilt only.
- An interval of b that covers 1: no sign against equal variances. With small classes the interval is wide and follows the prior, so the check has little power.
- b clearly different from 1 (the interval excludes 1, and the points follow the model's curve rather than a line of slope 1 across the middle of the plot, not only in the noisy tails): the equal-variance assumption fails. Then:
  - Read the main table's AUC as the AUC of the best-fitting symmetric curve, not of the data's curve. For the AUC itself, prefer the Bayesian bootstrap table.
  - The Bayes factor tests δ = 0 within the equal-variance model. When the variances differ, the classes can differ while the AUC is 0.5, so the Bayes factor answers a narrower question than "does the marker discriminate".
  - b < 1 means the cases vary more than the controls on the latent scale. The true curve then falls below the chance line near the top right; for b > 1, near the bottom left (the "hook" of an improper binormal curve, Metz & Pan, 1999).
  - The cut-off table and the comparison of markers use no latent model, so they are not affected.
- With large classes, the interval can exclude 1 for a slope that changes the AUC very little. The plot shows whether the difference matters.

### Missing Values
-------
- The AUC table, the Bayesian bootstrap table, the cut-off table, the assumption checks and the plots use, for each marker, the rows where the outcome and that marker are both present. So the numbers of cases can differ between markers. When rows are left out, a footnote gives their number for each marker.
- The comparison table uses only the rows where the outcome and every marker are present.
- Infinite values in a marker are treated as missing for that marker, with a footnote.

### Output
-------
With the default options the output is the AUC table only. The other tables and the plots appear when you tick them.

#### Bayes Factor and Posterior AUC
- Marker: the test variable.
- n Positive, n Negative: the numbers of positive and negative cases used for this marker. One case or one control is enough for the model.
- BF: the Bayes factor, titled by your choices (for example BF₁₀, BF₊₀ or Log(BF₁₀)).
- error %: the Monte Carlo error of the Bayes factor, in per cent (see "The Bayes factor and its error").
- Sample AUC: the observed AUC with ties counted one half, the AUC of the classical analysis. It is exact. It stands next to the model's AUC so the two can be compared. They differ when the equal-variance assumption fails, with heavy ties, or through the prior's pull.
- Median AUC, Lower, Upper: the posterior median of the model's AUC and the central credible interval.
- Rhat: see "Rhat".
- MCSE (with Monte Carlo error on): the largest MCSE of the median and the two limits.

A footnote gives the positive level and the direction, and another gives the sampler: "Latent normal model, data augmentation with 4 chains of {n} samples each." Under a one-sided hypothesis a footnote gives it. Other footnotes appear only when they apply:
- The chains may not have converged: Rhat above 1.01, or fewer than 400 effective draws to judge it.
- The Bayes factor estimate is imprecise, very large or unreliable (see "Monte Carlo error, digits and warnings").
- Perfect separation: no case value lies below a control value (or the mirror), so the data give no bound for δ on that side. That limit follows the prior's tail, and it and its MCSE may be approximate. The other limit and the median do not.
- A limit, or under a one-sided hypothesis the median and both limits, rest on few effective draws.
- With the prior and posterior plot on at a level other than the table's: a limit at the plot's level rests on few effective draws.
- With the robustness check on: the prior widths at which the curve rests on few effective draws; and when the table's Bayes factor is very large, unreliable or imprecise, that the curve's level carries that error but its shape does not.
- With the binormal plot on: the band rests on few posterior draws (for a band level near 100%); and, with the slope table off, the samples of an extended run of the binormal model.
- A marker without a curve (no case or no control, or a constant marker) gets empty cells; the other markers still run. Rows left out, infinite values and text labels each get a footnote.

#### AUC without a Distributional Model (Bayesian Bootstrap)
- Marker, n Positive, n Negative: as above.
- Mean: the posterior mean, which is exactly the sample AUC.
- SD: the exact posterior SD.
- Lower, Upper: the central credible interval, from the quantiles of the draws.
- MCSE (with Monte Carlo error on): the larger MCSE of the two limits.

A footnote says that there is no distributional model and that ties count one half. Other footnotes: the classes do not overlap; a limit rests on few draws; the classical marker notes.

#### Posterior Summary at the Cut-off
- Marker, Criterion, and under "The cut-off chosen on these data" the Threshold.
- Statistic: Best threshold (under "The best cut-off in the population" only), Sensitivity, Specificity, PPV, NPV, LR+, LR−, Youden's J.
- Median, Lower, Upper: the posterior median and the central credible interval. PPV and NPV use significant digits, so a very small value does not show as 0.000.
- MCSE (with Monte Carlo error on): the largest MCSE of the row. The exact sensitivity and specificity have none.

Footnotes: the threshold was chosen on these data (when a criterion chose it); the custom prevalence; the threshold the criterion chooses on these data (under the best cut-off in the population); and, when they apply, no threshold meets the criterion, equally good thresholds, thresholds rounded for display, an infinite upper limit, undefined draws, draws that chose an outer threshold, draws with equally good thresholds (the lowest was used), limits on few draws or at a value many draws share.

#### Paired Comparison of AUCs (Bayesian Bootstrap)
- Marker 1, Marker 2: the pair of markers.
- n: the number of rows used.
- Mean, SD: the exact posterior mean and SD of the difference, AUC of marker 1 minus AUC of marker 2.
- Lower, Upper: the central credible interval of the difference.
- P(Δ > 0 | data): the share of draws in which the difference is above 0.
- MCSE (with Monte Carlo error on): the largest MCSE of the two limits and P(Δ > 0 | data).

A footnote says what the difference is and that there is no Bayes factor. Other footnotes: rows left out; too few cases on the rows used; two markers that order every case and control the same way (the difference is 0 in every draw); no draw on the other side of 0 (the probability is then within about 3 / (4 × samples) of 0 or 1); limits on few draws.

#### Prior and Posterior
- The prior and the posterior of δ, under the hypothesis. Two dots mark their heights at δ = 0; their ratio is the table's Bayes factor. The x axis runs at least from -2 to 2.
- The top axis shows the AUC = Φ(δ / √2) at the same positions, at the AUC values 0.10, 0.25, 0.50, 0.75 and 0.90 that fall inside the range. The densities stay on the δ scale.
- With Additional info: the Bayes factor, a probability wheel, and the posterior median of δ with its credible interval. The median and the interval always show 3 decimals.

#### Bayes Factor Robustness Check
- The Bayes factor for prior widths from 0.0005 to 1.5 (400 widths), or to 2 (535 widths) when your width is above 1.5, as in JASP's Bayesian t-tests. JASP's Bayesian Mann-Whitney test offers no such plot. With its sampler, each width would need its own run. Here one run is enough: the draws of your width are reweighted to each other width, and the conditional densities are averaged exactly. Under a one-sided hypothesis the side mass is reweighted the same way.
- The curve passes through the table's Bayes factor at your width. As the width goes to 0 it goes to 1.
- At some widths, mostly small ones, the reweighting can rest on few effective draws. Those widths are still drawn; the AUC table lists them in a note.

These two plots carry text in the image when their Additional info is on, as in JASP's Bayesian t-tests. The other plots carry none.

#### ROC Curve
- The observed ROC curve of each marker (sensitivity against 1 - specificity, pROC's points joined by straight lines).
- The model's curve TPR = Φ(δ + Φ⁻¹(FPR)) at the posterior median of δ, dashed, and a shaded band between the curves at the two credible limits of δ, under the hypothesis. Each curve rises with δ at every FPR, so the band holds the whole curve with the posterior probability of the credible level.
- The chance diagonal, dotted grey. With more than one test variable, a legend names the markers.
- The band is for the model's curve, not for a new observed curve, so the observed curve can step outside it even when the model holds. A clear, systematic departure suggests that the equal-variance assumption fails; the binormal plot with its predictive band is the check for this.

A marker without a curve is left out of the plots; the AUC table gives the reason. When no marker has a curve, the plot shows an error message.

#### Assumption Checks
- Binormal Slope: Marker, Median b, Lower, Upper, Rhat and, with Monte Carlo error on, the MCSE. A footnote defines b. Other footnotes: separation, two distinct values, a limit of b on few effective draws, the convergence of the binormal model, and the samples of an extended run.
- Binormal Plots: one plot per marker. See "Binormal plot".

### Run times
-------
Measured in R with the default samples, on one PC. Per marker:
- The model and the AUC table (other jobs ran at the same time, so these are upper bounds for that PC): about 2 s at 100 cases, 5 s at 1,000, 29 s at 10,000 and 4.7 minutes at 100,000. The robustness plot adds about 5 to 9 s, whatever the number of cases.
- The Bayesian bootstrap: 0.07 s at 100 cases, 0.8 s at 1,000, 7 to 9 s at 10,000 and 78 s at 100,000. The comparison of two markers: 0.1, 1.2, 9 to 11 and 116 s.
- The binormal model of the assumption checks (also with other jobs running): 3.8 s at 100 cases, 9.6 s at 1,000, 58 s at 10,000 and 530 s at 100,000. An extended run takes up to 4 times as long.

Each result is kept while the file is open, so changing a level, the hypothesis or the Bayes factor type draws nothing again. Changing the credible interval level reruns the binormal model when the assumption checks are on.

### How the analysis behaves in simulations
-------
The numbers were checked against references computed without the module's code: an exact calculation of the rank likelihood by quadrature, simulation-based calibration, and other R packages. The details are in `dev/validation/README.md` in the module's repository. Some results that matter for reading the output:

- Coverage of the model's 95% AUC interval, when the model holds (binormal data with equal variances): 0.946 with 30 or more cases per class, 0.939 with fewer. At an AUC of 0.75 or more it was 0.931 at 30 per class, 0.945 at 100 and 0.946 at 300; the misses lay mostly above the interval, from the prior's pull towards 0.5. With one case against 20 controls and an AUC of 0.9 the median AUC was 0.21 too low and the coverage 0.878. On the same data the DeLong interval covered 0.928 with 30 or more per class.
- With unequal variances (the model's assumption broken) the coverage was 0.931 with 30 or more per class, and 0.913 at an AUC of 0.75 or more. With ratings in 5 categories it was 0.946 against the latent AUC with 30 or more per class, and 0.953 with fewer.
- Bayes factors when the AUC is 0.5 and the model holds: BF₁₀ was above 3 in 0.7% to 2.5% of data sets with 5 or more per class (9.5% with one case against 20 controls), and below 1/3 in 55%, 82% and 91% of data sets with 30, 100 and 300 per class. With unequal variances and an AUC of 0.5 (the classes differ), BF₁₀ was above 3 in 0.6% to 7.3% of data sets, and in 33.4% with one case against 20 controls.
- These coverages are reported, not guaranteed: a credible interval under a Cauchy prior has no frequentist guarantee at a fixed δ.
- The limit note on continuous binormal data of 20 to 1,000 cases, at the default samples, under the two-sided hypothesis at 95%: in 2.75% of runs (under AUC < 0.5, where the data mostly point the other way, in 21.4%). At 1,000 cases and an AUC of 0.5 it showed in 32% to 42% of runs. On 8 such data sets per class ratio, 5,000 samples per chain brought it from 50% and 38% to 12.5%.
- Coverage of the 95% interval of the binormal slope b, at 100 and 300 per class: 0.9405 to 0.9585 over 24 settings, 0.9498 pooled. At 10:10 to 50:200 cases per class it was 0.941 to 0.9925, and with 5 rating categories 0.929 to 0.998; above 95% mainly where the prior widens the interval.
- The Beta posteriors of the cut-off table passed simulation-based calibration. The Bayesian bootstrap has no proper prior to draw from, so that check cannot apply to it. The coverage of its intervals, and of the best cut-off in the population, has not been studied yet.

### Related analyses
-------
- ROC Curve (Classical, in this module): the same markers with DeLong intervals, a test of AUC = 0.5, cut-off and coordinates tables, and a paired DeLong test.
- If you have only a 2x2 table, or published estimates of sensitivity, specificity and prevalence, use Learn Bayes > Binary Classification. It works with one marker at one threshold you type, or with counts or estimates you enter. Except for point estimates, it puts Beta priors on the prevalence, the sensitivity and the specificity. It gives no AUC.

### References
-------
- Abrevaya, J., & Huang, J. (2005). On the bootstrap of the maximum score estimator. *Econometrica, 73*(4), 1175-1204.
- Dawid, A. P. (1994). Selection paradoxes of Bayesian inference. *IMS Lecture Notes Monograph Series, 24*, 211-220.
- Dorfman, D. D., & Alf, E. (1969). Maximum-likelihood estimation of parameters of signal-detection theory and determination of confidence intervals: Rating-method data. *Journal of Mathematical Psychology, 6*(3), 487-496. https://doi.org/10.1016/0022-2496(69)90019-4
- Gelman, A., Meng, X.-L., & Stern, H. (1996). Posterior predictive assessment of model fitness via realized discrepancies. *Statistica Sinica, 6*(4), 733-807.
- Gu, J., & Ghosal, S. (2009). Bayesian ROC curve estimation under binormality using a rank likelihood. *Journal of Statistical Planning and Inference, 139*(6), 2076-2083.
- Gu, J., Ghosal, S., & Roy, A. (2008). Bayesian bootstrap estimation of ROC curve. *Statistics in Medicine, 27*(26), 5407-5420. https://doi.org/10.1002/sim.3366
- Hanley, J. A. (1988). The robustness of the "binormal" assumptions used in fitting ROC curves. *Medical Decision Making, 8*(3), 197-203.
- Leeflang, M. M. G., Moons, K. G. M., Reitsma, J. B., & Zwinderman, A. H. (2008). Bias in sensitivity and specificity caused by data-driven selection of optimal cutoff values: Mechanisms, magnitude, and solutions. *Clinical Chemistry, 54*(4), 729-737. https://doi.org/10.1373/clinchem.2007.096032
- Metz, C. E., & Pan, X. (1999). "Proper" binormal ROC curves: Theory and maximum-likelihood estimation. *Journal of Mathematical Psychology, 43*(1), 1-33.
- Morey, R. D., & Wagenmakers, E.-J. (2014). Simple relation between Bayesian order-restricted and point-null hypothesis tests. *Statistics & Probability Letters, 92*, 121-124.
- Rubin, D. B. (1981). The Bayesian bootstrap. *The Annals of Statistics, 9*(1), 130-134.
- van Doorn, J., Ly, A., Marsman, M., & Wagenmakers, E.-J. (2020). Bayesian rank-based hypothesis testing for the rank sum test, the signed rank test, and Spearman's ρ. *Journal of Applied Statistics, 47*(16), 2984-3006. https://doi.org/10.1080/02664763.2019.1709053
- van Doorn, J., van den Bergh, D., Böhm, U., Dablander, F., Derks, K., Draws, T., Etz, A., Evans, N. J., Gronau, Q. F., Haaf, J. M., Hinne, M., Kucharský, Š., Ly, A., Marsman, M., Matzke, D., Gupta, A. R. K. N., Sarafoglou, A., Stefan, A., Voelkel, J. G., & Wagenmakers, E.-J. (2021). The JASP guidelines for conducting and reporting a Bayesian analysis. *Psychonomic Bulletin & Review, 28*(3), 813-826. https://doi.org/10.3758/s13423-020-01798-5
- Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., & Bürkner, P.-C. (2021). Rank-normalization, folding, and localization: An improved R-hat for assessing convergence of MCMC. *Bayesian Analysis, 16*(2), 667-718. https://doi.org/10.1214/20-BA1221
- Vehtari, A., Simpson, D., Gelman, A., Yao, Y., & Gabry, J. (2024). Pareto smoothed importance sampling. *Journal of Machine Learning Research, 25*(72), 1-58.
- Wagenmakers, E.-J., Lodewyckx, T., Kuriyal, H., & Grasman, R. (2010). Bayesian hypothesis testing for psychologists: A tutorial on the Savage-Dickey method. *Cognitive Psychology, 60*(3), 158-189.
- Yu, Y., & Meng, X.-L. (2011). To center or not to center: That is not the question. An ancillarity-sufficiency interweaving strategy (ASIS) for boosting MCMC efficiency. *Journal of Computational and Graphical Statistics, 20*(3), 531-570.

### R Packages
---
- ggplot2
- jaspGraphs
- pROC
- stats
