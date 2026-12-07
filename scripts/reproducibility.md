# Reproducibility

The website calculator uses frozen food-group definitions, intake intervals, continuous scoring functions, and Model 2-derived beta coefficients. The browser does not fit Cox or restricted cubic spline models.

## Model 2 beta-weighted parameters

Both the binary RWDID and continuous RWDID-C coefficient sets were estimated in the frozen UKB training cohort (N = 76,578; 2,122 incident depression events) using mutually adjusted Cox models with the same 21-covariate Model 2 adjustment set. The binary and continuous component coefficients were estimated separately and are published in separate files.

The held-out validation scripts apply the training-derived coefficients, score functions, and scaling parameters without re-estimating them in the test cohort.

## Public files

The repository provides the coefficient tables, continuous normalized-weight audit, Model 2 covariate list, score scaling parameters, continuous component scoring parameters, and aggregate quality-control checks. Individual-level UKB data, participant identifiers, and participant-level score files are not included.

Reproduction of the cohort-level analyses requires authorised UKB access and the project-specific preprocessed inputs listed in the analysis scripts.
