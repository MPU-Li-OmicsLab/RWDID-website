# RWDID analysis code: source provenance

The public repository contains a consolidated source snapshot and the current continuous beta-weighted RWDID-C training and held-out validation scripts.

## Consolidated source

`analysis_code/RWDID_complete_analysis.R` contains 11 ordered source blocks covering dietary preparation, the frozen 70/30 cohort split, Model 2 food-group analyses, the final 15-component audit, RCS interval derivation, continuous proportional component-score construction, binary RWDID beta estimation, and binary-score held-out validation. The equal-weight sum of the 15 continuous component scores (0–15) in the continuous-score construction block is a separate sensitivity score, not RWDID-C.

## Continuous beta-weighted RWDID-C

- `analysis_code/RWDID_C_continuous_beta_weighted_training_Model2.R` is the Step_04_2_3 training script. It estimates the 15 continuous-component Cox coefficients in the frozen 70% UKB training cohort.
- `analysis_code/RWDID_C_continuous_beta_weighted_validation_Model2.R` is the Step_04_2_4 held-out validation script. It applies the frozen training-derived coefficients and scaling parameters to the held-out test cohort.

The 21 covariates specified in both scripts match the Model 2 adjustment set in the study Methods. The public script copies use the final Model 2 terminology. The 21-variable adjustment vector and the supplied coefficient estimates are unchanged by this terminology harmonisation.

## Published model outputs

The non-participant-level coefficient, normalized-weight audit, scaling and QC files are published under `data/`:

- `data/beta_coefficients_training.csv` — binary RWDID coefficients.
- `data/beta_coefficients_training_continuous.csv` — continuous RWDID-C coefficients.
- `data/beta_weight_audit_continuous.csv` — continuous coefficient and normalized-weight audit.
- `data/continuous_beta_model_sample_summary.csv` — training sample and coefficient summary.
- `data/continuous_beta_analysis_QC.csv` — quality-control results.
- `data/model2_covariates.csv` — exact 21-variable Model 2 adjustment set.

No participant-level score or EID data are published. Re-running the cohort-level scripts requires authorised UK Biobank access and project-specific preprocessed inputs.
