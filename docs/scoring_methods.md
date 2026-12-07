# Scoring methods

## Model 2 adjustment specification

The binary and continuous component beta models were estimated separately in the frozen UK Biobank training cohort using the same 21-covariate Model 2 adjustment set. The set comprises 13 demographic and lifestyle covariates (age, sex, ethnicity, educational attainment, Townsend deprivation index, employment status, smoking status, alcohol-drinking status, BMI category, physical-activity group, sedentary-behaviour group, household income, and total energy intake) and eight health-related covariates (central obesity, triglycerides, HDL cholesterol, type 2 diabetes, hypertension, dyslipidaemia, cardiovascular disease, and cancer status). The exact analysis variable names are listed in `data/model2_covariates.csv`.

## RWDID: binary, beta-weighted score

For component *i*, the binary indicator \(B_i\) is 1 when intake falls within its frozen direction-specific target interval and 0 otherwise. The 15 binary indicators were entered simultaneously into a mutually adjusted Cox model with the Model 2 covariates. The primary score is:

\[
\mathrm{RWDID}=\frac{\sum_{i=1}^{15} B_i\beta_i^{(B)}}{\sum_{i=1}^{15}\beta_i^{(B)}}
\]

The frozen binary coefficient sum is **−1.6217920821267078**. The 15 binary coefficients are retained in `data/beta_coefficients_training.csv`.

## RWDID-C: continuous, independently beta-weighted score

Each component intake is clamped to its training-derived P1–P99 support interval and mapped to a proportional component score \(C_i\) between 0 and 1 using the frozen function:

- `high`: linear adequacy ramp from training P1 to `value1`, then 1.
- `low`: 1 up to `value1`, then a linear decline to training P99.
- `middle`: 1 within [`value1`, `value2`], with linear ramps to training P1 and P99.
- `point`: triangular score centred on `value1`.

The 15 continuous component scores were entered simultaneously into a separate mutually adjusted Cox model using the same 21-covariate Model 2 adjustment set. This model estimates a distinct set of continuous-component coefficients:

\[
\mathrm{RWDID-C}=\frac{\sum_{i=1}^{15} C_i\beta_i^{(C)}}{\sum_{i=1}^{15}\beta_i^{(C)}}
\]

The continuous coefficient sum is **−1.92824219565714** (training N = **76,578**; incident depression events = **2,122**). All 15 continuous coefficients are negative in the supplied training results. Dividing each coefficient by their negative algebraic sum gives non-negative normalized weights that sum to one. Both RWDID and RWDID-C have a theoretical range of **0–1**.

The continuous coefficients are not reused from the binary RWDID model. The unweighted sum of the 15 continuous component scores (range 0–15) is a separate sensitivity score and is not the beta-weighted RWDID-C.

## Missing values

No component is imputed. The website requires every food group to be explicitly completed or the user to confirm no intake. Blank answers are not silently converted to zero.

## Frozen parameter and audit files

- `data/rwdid_parameters.json` — both coefficient sets, Model 2 metadata, and scoring parameters used by the browser.
- `data/model2_covariates.csv` — the 21 covariates in the Model 2 adjustment set.
- `data/beta_coefficients_training.csv` — binary RWDID Model 2 coefficients.
- `data/beta_coefficients_training_continuous.csv` — continuous RWDID-C Model 2 coefficients.
- `data/beta_weight_audit_continuous.csv` — continuous coefficient signs and normalized weights.
- `data/diet_score_scaling_parameters_continuous.csv` — continuous score denominator and training scaling parameters.
- `data/Table_Sx_continuous_scoring_parameters_15.csv` — frozen continuous component scoring rules.
- `data/continuous_beta_analysis_QC.csv` — non-participant-level quality-control checks.

The browser calculator applies these frozen parameters. It does not refit Cox models, estimate new beta coefficients, select new intervals, recalculate P1/P99 limits, or impute missing component intakes.
