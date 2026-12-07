# RWDID Web Calculator

The Restricted Cubic Spline–Based Weighted Dietary Index against Depression Risk (RWDID) Web Calculator is an interactive, browser-based research tool for calculating the 15-component RWDID and its continuous companion score, RWDID-C. It applies the study-specific scoring parameters to dietary information entered through a questionnaire interface aligned with the Oxford WebQ and selected UK Biobank (UKB) Showcase fields.

**Website:** https://mpu-li-omicslab.github.io/RWDID-website/

## Purpose and scope

The calculator provides a structured way to apply the RWDID scoring specification to dietary questionnaire data. Its food-group definitions, component-specific intake intervals, proportional scoring functions, and component weights are derived from the UK Biobank development analyses and are applied as fixed parameters by the website.

The 15 components are citrus fruits, red/orange vegetables, other vegetables, potatoes, refined grains, eggs, low-fat dairy, red meats, processed meats, fish and seafood, coffee, fruit juices, sugar-sweetened beverages, water, and wine.

The current implementation reflects the dietary assessment framework and study population used in the development analyses. Application in populations with different food cultures, age distributions, or dietary assessment instruments requires evaluation of the relevant food mapping and scoring specification in those populations.

RWDID and RWDID-C are research indices. They are not diagnostic instruments, individual clinical risk predictions, or clinical dietary recommendations.

## Scores

The calculator returns two complementary scores, each with a theoretical range of 0–1.

- **RWDID:** A weighted score based on 15 binary component indicators. Each component is scored according to whether reported intake falls within its specified intake interval. The indicators are weighted using their training-derived mutually adjusted Cox coefficients.
- **RWDID-C:** A continuous companion score based on 15 proportional component scores, each ranging from 0 to 1. It uses a separate set of training-derived mutually adjusted Cox coefficients estimated for the continuous component scores; it does not reuse the binary RWDID coefficients.

Both coefficient sets were estimated in the frozen UKB training cohort using the 21-covariate Model 2 adjustment set. The 15 binary indicators and the 15 continuous component scores were entered into separate mutually adjusted Cox models. The resulting coefficients were normalized separately by their respective algebraic sums and applied as fixed parameters by the calculator.

Model 2 includes age, sex, ethnicity, educational attainment, Townsend deprivation index, employment status, smoking status, alcohol-drinking status, BMI category, physical-activity group, sedentary-behavior group, household income, total energy intake, central obesity, triglycerides, HDL cholesterol, type 2 diabetes, hypertension, dyslipidemia, cardiovascular disease, and cancer status. The machine-readable variable list is available in `data/model2_covariates.csv`.

The unweighted sum of the 15 continuous component scores has a separate theoretical range of 0–15 and is retained as a sensitivity score in the research analyses. It is distinct from the beta-weighted RWDID-C returned by this calculator.

## Dietary inputs

The questionnaire contains 82 active inputs:

- 76 categorical fields corresponding to Oxford WebQ dietary items.
- 6 continuous UKB Showcase total-weight fields.

The six continuous fields are UKB fields **26102, 26131, 26133, 26151, 26152, and 26153**. Enter these values in **grams per day (g/day)**, as indicated in the interface. They are continuous total-weight inputs rather than categorical Oxford WebQ response fields.

### Categorical items

For a categorical item:

1. Select the checkbox when the item was consumed.
2. Choose the corresponding amount category from the item-specific response options.
3. If the item was not consumed, leave its checkbox unselected. An unselected categorical item contributes zero to the intake calculation.

Response options follow the labels used for the relevant questionnaire item. The amount selector is displayed separately from the consumed/not-consumed checkbox.

### Bread-roll type and amount

The bread-roll amount item is linked to the UKB multiple-response field for bread-roll type:

- Select the applicable type or types: **White, Mixed, Wholemeal, Seeded, or Other**.
- The amount response is available after a type has been selected.
- The bread-roll amount contributes to the derived white-bread item only when **White** is the sole selected type.

The type selector is used to interpret the bread-roll response and is not an additional RWDID component.

### Mixed dishes and overlapping items

The questionnaire includes item-specific notes for mixed vegetables/salads and sushi. Follow these notes when entering intake to reduce double counting across related questionnaire items.

## How to use the calculator

1. Open the [RWDID Web Calculator](https://mpu-li-omicslab.github.io/RWDID-website/).
2. Complete the dietary questionnaire using the response options displayed for each item.
3. For categorical items, indicate whether the item was consumed and select the corresponding amount category when applicable.
4. Enter the six continuous total-weight fields in grams per day.
5. Review the on-screen notes for mixed vegetables/salads, sushi, and linked bread-roll responses.
6. Calculate the scores. The calculator applies the fixed scoring specification and returns RWDID and RWDID-C.
7. Review the component-level results or export the score summary as a CSV file.
8. Consult the Methods and Input Guide pages for the scoring framework and field-specific input definitions.

## Website contents

- **Calculator (`index.html`):** Dietary questionnaire, RWDID and RWDID-C calculation, component-level results, and CSV export.
- **Methods (`methods.html`):** Scoring formulas, Model 2 adjustment specification, component-specific parameters, and both coefficient sets.
- **Analysis code (`resources.html`):** Research analysis scripts, frozen scoring parameters, coefficient files, and quality-control materials.
- **Input Guide (`input-guide.html`):** Instructions for entering dietary information and notes on questionnaire fields.
- **Questionnaire response mapping (`docs/ukb_questionnaire_response_mapping.md`):** Response options and coding information for the 82 active input fields.

The web calculator applies the frozen scoring parameters; it does not re-estimate restricted cubic spline models, refit Cox regression models, or perform statistical imputation. The cohort-level analysis scripts require authorised UKB access and project-specific input data. Individual-level UKB data and participant-level scores are not included in this repository.

## Data handling and privacy

Dietary responses entered into the calculator are processed locally in the user's browser and are not uploaded to the website. The public repository contains aggregate model outputs and scoring parameters, not individual-level UKB records.

## Interpretation

The scores summarize how the entered dietary information aligns with the component-specific intake intervals and weights in the current RWDID scoring specification. They should be interpreted in the context of the study population, dietary instrument, and operational definitions used to develop that specification. The calculator does not provide individualized estimates of depression risk or advice on diagnosis, treatment, or dietary management.
