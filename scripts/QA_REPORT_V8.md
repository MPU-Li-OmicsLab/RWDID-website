# Quality-control report

## Model 2 specification

- The 21-variable adjustment vector in the Step_04_2_3 continuous-beta training script matches the Model 2 specification in the study Methods.
- The same 21-covariate Model 2 adjustment set is used by the binary and continuous component beta models.
- Model labels in the public analysis scripts, coefficient tables, parameter metadata, Methods page, and README are harmonized as Model 2.
- This terminology harmonisation does not change model formulas, coefficient estimates, standard errors, P values, normalized weights, or participant-level scores.

## Frozen continuous beta output reconciliation

- Source: `Step_04_2_3.zip` and the separately uploaded `beta_coefficients_training(3).csv`.
- The uploaded CSV matches the ZIP member `beta_coefficients_training.csv`.
- Coefficient rows: 15/15, in the same component order as the website.
- Training beta-model sample: N = 76,578; events = 2,122.
- Algebraic continuous beta sum: −1.92824219565714.
- All 15 continuous beta coefficients are negative.
- Normalized continuous beta weights are non-negative and sum to 1.
- The continuous scoring parameters and P1–P99 support values match the website parameters for all 15 components.
- Reconstructing the supplied training score from the 15 continuous component scores and the new coefficient vector gives a maximum absolute difference of approximately 1.11 × 10⁻¹⁵.

## Formula checks

- Binary RWDID is `sum(B_i * beta_i_binary) / sum(beta_i_binary)`.
- RWDID-C is `sum(C_i * beta_i_continuous) / sum(beta_i_continuous)`.
- Both formulas use separate coefficient vectors estimated using Model 2.
- Both scores have a theoretical range of 0–1.
- The equal-weight 0–15 continuous total is a separate sensitivity score and is not used as RWDID-C.

## Automated tests

Run:

```bash
node --check assets/scoring.js
node --check assets/app.js
node --check assets/methods.js
node --check assets/palette.js
node scripts/validate_questionnaire_mapping.js
node scripts/test_scoring_engine.js
node scripts/test_continuous_beta_weighting.js
```

The synthetic all-target profile returns RWDID = 1.0000 and RWDID-C = 1.0000. The focused continuous-beta test verifies that lowering one component changes RWDID-C according to that component's own normalized continuous beta weight.

## Questionnaire regression checks

- 82 scored fields remain: 76 categorical Oxford WebQ items plus 6 continuous Showcase g/day fields.
- Field 20094 remains a linked selector, not an 83rd scored input.
- Field 101160 contributes to the derived white-bread item only for exactly one selected Field 20094 code: White (1).
- Mixed, Wholemeal, Seeded, Other, and multi-type combinations remain excluded from that derived item.

## Privacy

No participant-level training scores, EIDs or individual UK Biobank records are included in this website package. Published QC and coefficient files are aggregate/model-level outputs only.
