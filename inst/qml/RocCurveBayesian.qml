//
// Copyright (C) 2026 onetrickpony1
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
import QtQuick
import QtQuick.Layouts
import JASP
import JASP.Controls

Form
{
	info: qsTr("The Bayesian ROC curve tests whether a marker separates the two classes of an outcome, and estimates its area under the curve (AUC). It uses the latent normal rank-sum model of van Doorn, Ly, Marsman and Wagenmakers (2020), the model and prior of JASP's Bayesian Mann-Whitney test. Only the order of the marker values enters the model. One posterior gives both the Bayes factor and the posterior of the AUC.")

	VariablesForm
	{
		infoLabel:				qsTr("Input")

		AvailableVariablesList
		{
			name:				"allVariablesList"
		}

		AssignedVariablesList
		{
			name:				"outcome"
			title:				qsTr("Outcome")
			singleVariable:		true
			allowedColumns:		["nominal", "ordinal"]
			info:				qsTr("The true class of each case. The variable must have exactly two levels after rows with a missing outcome are removed. Levels with no cases are dropped first.")
		}

		DropDown
		{
			name:				"positiveLevel"
			label:				qsTr("Positive level")
			source:				[{ name: "outcome", use: "levels" }]
			onCountChanged:		currentIndex = 1
			info:				qsTr("The level of the outcome that counts as positive (the cases). The other level is negative (the controls). By default this is the second level.")
		}

		AssignedVariablesList
		{
			id:					tests
			name:				"tests"
			title:				qsTr("Test Variables")
			allowedColumns:		["scale", "ordinal"]
			info:				qsTr("One or more markers (scale or ordinal). Each marker gets its own rows and plots; the ROC plot shows all markers together. Each marker uses the rows where the outcome and that marker are both present. An ordinal marker with text labels uses its level order (1, 2, ...), and a footnote says so. Infinite values in a marker are treated as missing for that marker, with a footnote.")
		}
	}

	Group
	{
		RadioButtonGroup
		{
			name:				"direction"
			title:				qsTr("Direction")
			info:				qsTr("Which marker values point to the positive level. The direction is never chosen from the data.")

			RadioButton
			{
				value:			"higher"
				label:			qsTr("Higher values indicate positive")
				checked:		true
				info:			qsTr("Higher marker values point to the positive level. This is the default.")
			}

			RadioButton
			{
				value:			"lower"
				label:			qsTr("Lower values indicate positive")
				info:			qsTr("Lower marker values point to the positive level.")
			}
		}

		RadioButtonGroup
		{
			id:					hypothesis
			name:				"alternative"
			title:				qsTr("Alt. Hypothesis")
			info:				qsTr("The alternative hypothesis that the Bayes factor tests against the null hypothesis of no difference between the classes (AUC = 0.5 in the model).")

			RadioButton
			{
				value:			"twoSided"
				label:			qsTr("AUC ≠ 0.5")
				checked:		true
				info:			qsTr("The marker separates the classes in either direction. This is the default.")
			}

			RadioButton
			{
				value:			"greater"
				label:			qsTr("AUC > 0.5")
				info:			qsTr("The marker points the way the direction states. Use a one-sided hypothesis only when the direction was fixed before you saw the data.")
			}

			RadioButton
			{
				value:			"less"
				label:			qsTr("AUC < 0.5")
				info:			qsTr("The marker points the opposite way to the direction. Use a one-sided hypothesis only when the direction was fixed before you saw the data.")
			}
		}

		BayesFactorType
		{
			correlated:			hypothesis.value
		}

		CIField
		{
			name:				"ciLevel"
			label:				qsTr("Credible interval")
			info:				qsTr("The level of every central credible interval in the tables, and of the band in the ROC plot. The default is 95%.")
		}
	}

	// The Bayesian bootstrap table and the paired comparison.
	Group
	{
		title:					qsTr("Tables")

		CheckBox
		{
			name:				"bayesianBootstrapTable"
			label:				qsTr("AUC without a distributional model (Bayesian bootstrap)")
			info:				qsTr("A posterior of the AUC that assumes no binormal form: the Bayesian bootstrap reweights the observed cases and controls, with ties counted one half. Its mean is the sample AUC. It can differ from the model's AUC in the main table; the help page explains why.")
		}

		CheckBox
		{
			id:					cutoffTable
			name:				"cutoffTable"
			label:				qsTr("Cut-off table")
			info:				qsTr("A table with the posterior median and credible interval of the sensitivity, specificity, PPV, NPV, likelihood ratios and Youden's J at the cut-off of each marker. It does not use the latent model. Off by default.")
		}

		CheckBox
		{
			name:				"comparisonTable"
			label:				qsTr("Compare markers (Bayesian bootstrap)")
			enabled:			tests.count > 1
			info:				qsTr("The posterior of the difference between the AUCs of each pair of markers without a distributional model (ties counted one half), from the Bayesian bootstrap with the same weights for every marker. It is descriptive: there is no Bayes factor. Enabled with two or more test variables. Only rows where the outcome and every marker are present are used.")
		}
	}

	// Cut-off table (dev/interface.md, "Cut-off table (opt-in)"): its criterion, the estimand, the prevalence
	// and the Beta prior for the proportions. The table's checkbox, cutoffTable, is in the group "Tables".
	Group
	{
		RadioButtonGroup
		{
			id:					cutoffCriterion
			name:				"cutoffCriterion"
			enabled:			cutoffTable.checked
			title:				qsTr("Cut-off Criterion")
			info:				qsTr("How the threshold in the cut-off table is chosen. Enabled when the cut-off table is on.")

			RadioButton
			{
				value:			"youden"
				label:			qsTr("Youden index")
				checked:		true
				info:			qsTr("The threshold with the highest sensitivity + specificity - 1. This is the default.")
			}

			RadioButton
			{
				value:			"closestTopLeft"
				label:			qsTr("Closest to (0, 1)")
				info:			qsTr("The threshold closest to the top-left corner of the ROC plot: the lowest (1 - sensitivity)² + (1 - specificity)².")
			}

			RadioButton
			{
				value:			"fixedSensitivity"
				label:			qsTr("Fixed sensitivity")
				childrenOnSameRow:	true
				info:			qsTr("Among the thresholds with at least this sensitivity, the one with the highest specificity; if several share it, the one among them with the highest sensitivity.")

				DoubleField
				{
					name:			"fixedSensitivityValue"
					infoLabel:		qsTr("Minimum sensitivity")
					defaultValue:	0.9
					min:			0
					max:			1
					inclusive:		JASP.None
					info:			qsTr("The minimum sensitivity, between 0 and 1. The default is 0.9.")
				}
			}

			RadioButton
			{
				value:			"fixedSpecificity"
				label:			qsTr("Fixed specificity")
				childrenOnSameRow:	true
				info:			qsTr("Among the thresholds with at least this specificity, the one with the highest sensitivity; if several share it, the one among them with the highest specificity.")

				DoubleField
				{
					name:			"fixedSpecificityValue"
					infoLabel:		qsTr("Minimum specificity")
					defaultValue:	0.9
					min:			0
					max:			1
					inclusive:		JASP.None
					info:			qsTr("The minimum specificity, between 0 and 1. The default is 0.9.")
				}
			}

			RadioButton
			{
				value:			"threshold"
				label:			qsTr("Threshold")
				childrenOnSameRow:	true
				info:			qsTr("Classify every case with this threshold, using the rule set by the direction. The table gives the posterior of the accuracy at this threshold under the Beta prior. The Cut-off choice does not apply.")

				DoubleField
				{
					name:			"thresholdValue"
					infoLabel:		qsTr("Threshold value")
					defaultValue:	0
					negativeValues:	true
					decimals:		6
					fieldWidth:		80
					info:			qsTr("The threshold, on the scale of the markers. The same value is used for every marker, even when the markers have different scales.")
				}
			}
		}

		RadioButtonGroup
		{
			id:					cutoffPosterior
			name:				"cutoffPosterior"
			title:				qsTr("Cut-off")
			enabled:			cutoffTable.checked && cutoffCriterion.value !== "threshold"
			info:				qsTr("Which question the table answers. Enabled when the cut-off table is on and the criterion is not a threshold you type.")

			RadioButton
			{
				value:			"observed"
				label:			qsTr("The cut-off chosen on these data")
				checked:		true
				info:			qsTr("How accurate is the threshold you will use? The criterion chooses the threshold on these data, and the table gives the posterior of its accuracy under a Beta prior. This is the default.")
			}

			RadioButton
			{
				value:			"optimal"
				label:			qsTr("The best cut-off in the population (Bayesian bootstrap)")
				info:			qsTr("What is the best threshold in the population, and how good is it? The criterion chooses the threshold again in each Bayesian bootstrap draw, so the threshold has a posterior of its own. No Beta prior is used.")
			}
		}

		RadioButtonGroup
		{
			name:				"prevalence"
			title:				qsTr("Prevalence for PPV and NPV")
			enabled:			cutoffTable.checked
			info:				qsTr("The prevalence used to compute the positive and negative predictive values from sensitivity and specificity. Enabled when the cut-off table is on.")

			RadioButton
			{
				value:			"sample"
				label:			qsTr("Sample prevalence")
				checked:		true
				info:			qsTr("The share of positive cases among each marker's complete cases, with its posterior. Right for a cross-sectional (cohort) sample, not for a case-control sample. This is the default.")
			}

			RadioButton
			{
				value:			"custom"
				label:			qsTr("Custom")
				childrenOnSameRow:	true
				info:			qsTr("A prevalence you enter, for example from the population where the test will be used.")

				DoubleField
				{
					name:			"prevalenceValue"
					infoLabel:		qsTr("Custom prevalence")
					defaultValue:	0.1
					min:			0
					max:			1
					inclusive:		JASP.None
					info:			qsTr("The prevalence, between 0 and 1.")
				}
			}
		}
	}

	Group
	{
		title:					qsTr("Prior for Proportions")
		enabled:				cutoffTable.checked && (cutoffCriterion.value === "threshold" || cutoffPosterior.value === "observed")

		DoubleField
		{
			name:				"priorA"
			label:				qsTr("Beta prior: parameter a")
			defaultValue:		1
			min:				0.1
			max:				10000
			fieldWidth:			60
			info:				qsTr("The first parameter of the Beta prior, from 0.1 to 10,000, on the sensitivity, the specificity and the sample prevalence in the cut-off table; PPV, NPV, the likelihood ratios and Youden's J follow from these. a = b = 1 is the uniform prior (the default); a = b = 0.5 is Jeffreys' prior. Enabled when the cut-off table is on, unless the cut-off is the best cut-off in the population.")
		}

		DoubleField
		{
			name:				"priorB"
			label:				qsTr("Beta prior: parameter b")
			defaultValue:		1
			min:				0.1
			max:				10000
			fieldWidth:			60
			info:				qsTr("The second parameter of the Beta prior, from 0.1 to 10,000, on the sensitivity, the specificity and the sample prevalence in the cut-off table; PPV, NPV, the likelihood ratios and Youden's J follow from these. a = b = 1 is the uniform prior (the default); a = b = 0.5 is Jeffreys' prior. Enabled when the cut-off table is on, unless the cut-off is the best cut-off in the population.")
		}
	}
	// End of the cut-off table.

	Group
	{
		title:					qsTr("Plots")

		CheckBox
		{
			name:				"priorAndPosteriorPlot"
			label:				qsTr("Prior and posterior")
			info:				qsTr("The prior and the posterior of the effect size δ for each marker. The top axis shows the AUC at the same positions.")

			CheckBox
			{
				name:			"priorAndPosteriorPlotAdditionalInfo"
				label:			qsTr("Additional info")
				checked:		true
				info:			qsTr("Adds the Bayes factor, a probability wheel, and the posterior median of δ with its credible interval.")
			}

			CIField
			{
				name:			"priorAndPosteriorPlotCiLevel"
				label:			qsTr("Credible interval")
				info:			qsTr("The level of the credible interval of δ in the plot. The default is 95%.")
			}
		}

		CheckBox
		{
			name:				"bfRobustnessPlot"
			label:				qsTr("Bayes factor robustness check")
			info:				qsTr("The Bayes factor for Cauchy prior widths from 0 to 1.5 (to 2 when the prior width is above 1.5), computed from the draws of your prior width without running the sampler again.")

			CheckBox
			{
				name:			"bfRobustnessPlotAdditionalInfo"
				label:			qsTr("Additional info")
				checked:		true
				info:			qsTr("Marks the Bayes factor at your prior width, at the wide (1) and the ultrawide (√2) width, and the largest Bayes factor.")
			}
		}

		CheckBox
		{
			name:				"rocPlot"
			label:				qsTr("ROC curve")
			info:				qsTr("The observed ROC curve of each marker, with the model's curve at the posterior median (dashed) and a band at the credible interval.")
		}
	}


	// Assumption checks: R/rocCurveBayesian-binormalModel.R.
	Group
	{
		title:					qsTr("Assumption Checks")

		CheckBox
		{
			name:				"binormalPlot"
			label:				qsTr("Binormal plot")
			info:				qsTr("The operating points of each marker on normal quantile axes, with the curve of a latent normal model with unequal variances (the posterior median at each point). A binormal ROC curve is a straight line on these axes; with equal variances its slope is 1. Points with a rate of 0 or 1 cannot be drawn and are left out.")

			CheckBox
			{
				name:				"binormalPlotBand"
				label:				qsTr("Posterior predictive band")
				childrenOnSameRow:	true
				info:				qsTr("A pointwise band: where the operating points of a new data set of the same class sizes would fall if the binormal model held, with its parameters drawn from their posterior.")

				CIField
				{
					name:			"binormalPlotBandLevel"
					info:			qsTr("The level of the band. The default is 95%.")
				}
			}
		}

		CheckBox
		{
			name:				"binormalSlopeTable"
			label:				qsTr("Binormal slope")
			info:				qsTr("The binormal slope b, the ratio of the latent SDs (controls over cases), with its posterior median and credible interval from a latent normal model with unequal variances. The main table assumes b = 1.")
		}
	}

	Group
	{
		title:					qsTr("Prior")

		DoubleField
		{
			name:				"priorWidth"
			label:				qsTr("Cauchy prior scale")
			defaultValue:		0.707
			min:				0
			max:				2
			inclusive:			JASP.MaxOnly
			fieldWidth:			50
			info:				qsTr("The scale of the Cauchy prior on the effect size δ, above 0 and at most 2. The default is 0.707, as in JASP's Bayesian Mann-Whitney test.")
		}
	}

	Group
	{
		title:					qsTr("Posterior Draws")

		IntegerField
		{
			name:				"samples"
			label:				qsTr("No. samples")
			defaultValue:		2500
			min:				250
			max:				25000
			fieldWidth:			60
			info:				qsTr("The number of kept samples per chain, from 250 to 25,000. The model runs 4 chains, so the total number of posterior draws is 4 times this number (10,000 at the default of 2,500). The Bayesian bootstrap tables and the cut-off table use the same number of draws. The binormal model of the assumption checks can run up to 4 times as many per chain when it mixes slowly; a note then says so, in the binormal slope table, or in the AUC table when only the binormal plot is on.")
		}

		CheckBox
		{
			name:				"monteCarloError"
			label:				qsTr("Monte Carlo error")
			info:				qsTr("Adds a column with the Monte Carlo standard error (MCSE) to the AUC table, the Bayesian bootstrap tables, the cut-off table and the binormal slope table. In the AUC table it is the largest MCSE of the median AUC and its two credible limits.")
		}
	}

	SetSeed
	{
		info:					qsTr("Set a seed to make the posterior draws repeatable. The seed is set again before the draws of each marker, and once before the comparison of markers.")
	}
}
