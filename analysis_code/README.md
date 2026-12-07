# Analysis code

The R scripts document the training and held-out validation procedures for the two RWDID specifications.

- `RWDID_complete_analysis.R` contains the consolidated upstream preparation, food-group analysis, interval derivation, binary scoring, and binary-score validation workflow. Its equal-weight sum of the 15 continuous proportional component scores (0–15) is a separate sensitivity score.
- `RWDID_C_continuous_beta_weighted_training_Model2.R` estimates the 15 continuous-component Cox coefficients in the frozen UK Biobank training cohort.
- `RWDID_C_continuous_beta_weighted_validation_Model2.R` applies the frozen continuous coefficients and training-derived scaling parameters in the held-out test cohort.

The binary and continuous component beta models use the same 21-covariate Model 2 adjustment set. The continuous coefficients are estimated separately from the binary coefficients. The published coefficient and audit files are supplied under `data/`.

Re-running the cohort-level scripts requires authorised UK Biobank access and the project-specific preprocessed data objects and upstream outputs. Individual-level UK Biobank records and participant-level scores are not included in this repository.
