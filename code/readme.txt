Scripts

difference_plot.R

Summarises and visualises projected suitability changes across Southeast Asian administrative units.


suitability_diff_visual.R

Calculates and visualises differences in predicted suitability between the Proposed Case-Augmented Model and the Mosquito-Only Model.

The suitability difference is defined as:

Proposed Case-Augmented Model - Mosquito-Only Model


two_bias_simulation_experiments.R

Conducts virtual-species experiments to evaluate potential bias associated with occurrence-data augmentation and pseudo-absence sampling.

Two experiments are included:

Occurrence-data augmentation experiment

compares a No-case model with the Proposed Case-Augmented Model.

Pseudo-absence sampling experiment

compares Random PA, 10-km Buffered PA, and Temperature-weighted PA.

Main functions:

generates a virtual suitability surface from seven environmental predictors;

simulates presence, case-like, and pseudo-absence samples;

fits Boosted Regression Tree models;

evaluates predictions using an independent test dataset;

calculates the True Skill Statistic, sensitivity, specificity, and optimal threshold;

repeats each experiment across multiple simulation runs;

exports detailed and summary results;

produces TSS boxplots, density plots, and the virtual-species workflow figure.

Higher TSS values indicate better agreement between predicted and true virtual-species distributions.

vif.R

Assesses multicollinearity among the environmental predictors used in the suitability models.

The seven predictors are:

Temperature Suitability

Precipitation of the Driest Month

Precipitation of the Wettest Month

Relative Humidity

Urban Fraction

Elevation

Population Density

