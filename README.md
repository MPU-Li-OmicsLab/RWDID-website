# RWDID Web Calculator

The Restricted Cubic Spline--Based Weighted Dietary Index against
Depression Risk (RWDID) Web Calculator is a browser-based research tool
for calculating the 15-component RWDID and its continuous companion
score, RWDID-C. The calculator applies fixed scoring parameters
developed from UK Biobank (UKB) dietary analyses to information entered
through a questionnaire interface aligned with the Oxford WebQ and
selected UKB Showcase fields.

**Web calculator:** https://mpu-li-omicslab.github.io/RWDID-website/

## Purpose and scope

The calculator provides a standardized interface for applying the
current RWDID scoring specification to dietary questionnaire data. The
food-group definitions, component-specific intake intervals, continuous
scoring functions, and component weights are derived from the UKB
development analyses and are applied as fixed parameters.

The 15 dietary components are:

1.  Citrus fruits
2.  Red/orange vegetables
3.  Other vegetables
4.  Potatoes
5.  Refined grains
6.  Eggs
7.  Low-fat dairy products
8.  Red meats
9.  Processed meats
10. Fish and other seafood
11. Coffee
12. Fruit juices
13. Sugar-sweetened beverages
14. Water
15. Wine

The current food classification and scoring parameters reflect the
dietary assessment framework and study population used in the
development analyses. Application in populations with different food
cultures, age distributions, or dietary assessment instruments requires
evaluation of the food mapping and scoring specification in the relevant
population.

RWDID and RWDID-C are research indices. They are not diagnostic
instruments, individual clinical risk predictions, or clinical dietary
recommendations.

## Scores

The calculator returns two complementary beta-weighted scores. Both have
a theoretical range of **0–1**.

### RWDID

RWDID is the primary score. It is calculated from 15 binary component
indicators. For each component, reported intake is classified according
to whether it falls within the component-specific target interval. The
resulting indicators are weighted using their training-derived, mutually
adjusted Cox regression coefficients:

The score is calculated as the sum of the 15 binary component indicators multiplied by their corresponding coefficients, divided by the algebraic sum of those 15 coefficients.



### RWDID-C

RWDID-C is a continuous companion score. Each dietary component is first
transformed into a proportional score between 0 and 1 using its
component-specific target interval and training-derived intake support.
The 15 continuous component scores are then weighted using a separate
set of training-derived, mutually adjusted Cox regression coefficients:

The score is calculated as the sum of the 15 continuous component scores multiplied by their corresponding continuous-model coefficients, divided by the algebraic sum of those 15 coefficients.



Both coefficient sets were estimated in the frozen UKB training cohort
using the 21-covariate Model 2 adjustment specification. The binary and
continuous component variables were fitted in separate mutually adjusted
Cox models. Each coefficient set is normalized using its own algebraic
sum before being applied by the calculator.

The unweighted sum of the 15 continuous component scores has a separate
theoretical range of 0–15 and is retained as a sensitivity score in the
research analyses. It is distinct from the beta-weighted RWDID-C
returned by this calculator.

## Dietary questionnaire

The calculator includes **82 active dietary inputs**:

-   **76 categorical Oxford WebQ fields**, using item-specific response
    options.
-   **6 continuous UKB Showcase total-weight fields**, entered in grams
    per day.

The six continuous fields are UKB fields **26102, 26131, 26133, 26151,
26152, and 26153**. Enter the reported values in **g/day**. These are
continuous total-weight inputs, not categorical Oxford WebQ response
fields. Enter 0 when there was no intake.

### Categorical dietary items

For each categorical item:

1.  Select **Consumed yesterday** when the item was consumed.
2.  Choose the amount category corresponding to the reported intake.
3.  If the item was not consumed, leave the checkbox unselected. An
    unselected item contributes zero to the intake calculation.

The amount options follow the response categories for the corresponding
questionnaire field. The consumed/not-consumed checkbox and the amount
selector are presented separately.

At the food-group level, select **No intake from this food group** only
when none of the listed items in that component were consumed.
Otherwise, complete the relevant item-level responses.

### Bread-roll type and amount

The bread-roll amount field is linked to UKB Field **20094**, which
records bread-roll type, and Field **101160**, which records the amount.

1.  Indicate whether a bread roll, bap, burger bun, hotdog roll, or
    bagel was consumed.
2.  Select all applicable bread-roll types: **White, Mixed, Wholemeal,
    Seeded, or Other**.
3.  Enter the amount when the amount selector is available.

The amount contributes to the derived white-bread item only when **White
is the sole selected type**. Other selections, including White selected
together with another type, do not contribute to that derived item. The
type selector is used to interpret the questionnaire response and is not
an additional dietary component.

### Mixed dishes and overlapping items

Item-specific notes are provided for mixed vegetables/salads and sushi.
Follow these notes when entering responses to reduce double counting
across related questionnaire items.

### Recall period

The Oxford WebQ records foods consumed on the previous day. The browser
calculator accepts one representative-day response for each item. It
does not reproduce the repeated-recall averaging used in cohort-level
analyses and does not impute missing dietary responses.

## How to use the calculator

1.  Open the [RWDID Web
    Calculator](https://mpu-li-omicslab.github.io/RWDID-website/).
2.  Complete the 15 dietary-component sections using the response
    options displayed for each item.
3.  For categorical items, indicate whether each item was consumed and
    select its amount category when applicable.
4.  Enter the six continuous total-weight fields in grams per day.
5.  Use the group-level no-intake option only when none of the items in
    that component were consumed.
6.  Review the on-screen guidance for mixed vegetables/salads, sushi,
    and the linked bread-roll fields.
7.  Select **Calculate scores** after all 15 components have been
    completed.
8.  Review RWDID, RWDID-C, and the component-level scoring results. Use
    the CSV export control to save the calculated score summary when
    needed.

## Website resources

-   **Calculator (`index.html`):** Dietary questionnaire, score
    calculation, component-level results, and CSV export.
-   **Methods (`methods.html`):** Scoring formulas, component-specific
    scoring parameters, and the binary and continuous coefficient sets.
-   **Analysis code (`resources.html`):** Research analysis scripts,
    coefficient files, frozen scoring parameters, and supporting
    quality-control materials.
-   **Input Guide (`input-guide.html`):** Field-specific response
    instructions and notes on dietary questionnaire inputs.
-   **Questionnaire response mapping
    (`docs/ukb_questionnaire_response_mapping.md`):** Response options
    and coding information for the active dietary input fields.

The calculator applies the frozen scoring parameters. It does not
re-estimate restricted cubic spline models, refit Cox regression models,
or perform statistical imputation. The cohort-level analysis scripts
document the research procedures used to develop and evaluate the
scoring framework. Re-running those analyses requires authorised UKB
access and the corresponding project-specific data and upstream analysis
outputs. Individual-level UKB records and participant-level scores are
not included in this repository.

## Data handling and privacy

Dietary responses entered into the calculator are processed locally in
the user's browser and are not uploaded to the website. The public
repository contains the calculator source code, scoring parameters,
aggregate model outputs, and supporting documentation; it does not
contain individual-level UKB records.

## Interpretation

The scores summarize the extent to which entered dietary information
aligns with the component-specific intake intervals and weights in the
current RWDID scoring specification. They should be interpreted in the
context of the study population, dietary assessment instrument, and
operational definitions used to develop the index. The calculator does
not estimate an individual's probability of depression and is not
intended for diagnosis, treatment decisions, or prescriptive dietary
guidance.
