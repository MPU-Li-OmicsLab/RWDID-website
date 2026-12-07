# FINAL MODEL-NAME HARMONISATION
# The 21-variable adjustment vector in this script matches the Model 2
# specification in the study Methods. The original fitted model,
# coefficients, standard errors, P values and normalized weights are
# unchanged; only the model label is harmonised to Model 2.
#
# =============================================================================
# Step_04_2_4_CONTINUOUS_BETA_WEIGHTED_HELD_OUT_TEST_VALIDATION_V1_2_RCS_TABLE1.R
#
# HELD-OUT 30% TEST-SET VALIDATION OF THE FROZEN CONTINUOUS RWDID (FINAL STEP_04_1_2 INPUTS)
#
# Locked design:
#   - Frozen Step_03_1_0 70/30 split (seed 20261103).
#   - Continuous 0-1 component scoring rules from Step_04_1_2
#     CONTINUOUS_PROPORTIONAL_SCORING_COLIZZI_ADAPTED.
#   - Fifteen mutually adjusted continuous-component Cox beta coefficients
#     from Step_04_2_3 continuous training FIX_TERM_V1_3_GROUPFIX_V4_COMMON_PIYG.
#   - Training-derived RWDID distribution, tertile cutpoints, and per-20%
#     increment from Step_04_2_3; all are applied unchanged to test data.
#   - Four Model 2 Cox association specifications, matching the training
#     script and the binary held-out test validation framework.
#
# This script DOES NOT:
#   - rebuild the cohort or create/modify the 70/30 split;
#   - estimate or update any beta coefficient in the test cohort;
#   - re-estimate any continuous component scoring parameter;
#   - recalculate test-set tertile cutpoints, mean, SD, or score range scaling;
#   - impute missing component scores;
#   - clip test RWDID values to the training score range.
#
# Continuous component scores remain in [0,1]. The normalized beta-weighted
# RWDID is constrained to [0,1] only when the normalized beta weights are all
# non-negative (i.e., a convex weighted average). Mixed-sign weights are
# retained exactly as estimated and are explicitly audited; in that case the
# composite score is not assumed to be bounded by [0,1].
#
# Run from the UK Biobank project root.
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(broom)
  library(forestplot)
  library(cols4all)
  library(grid)
})

# -----------------------------------------------------------------------------
# 0. Frozen paths, output paths, and expected split metadata
# -----------------------------------------------------------------------------

PROJECT_ROOT <- "."

SPLIT_DIR <- file.path(
  PROJECT_ROOT, "results", "Step_03", "ukb_70_30_split"
)
MAIN_SPLIT_DIR <- file.path(SPLIT_DIR, "main")
SPLIT_MANIFEST_FILE <- file.path(
  SPLIT_DIR, "ukb_70_30_split_manifest.csv"
)
TEST_RDS <- file.path(
  MAIN_SPLIT_DIR, "ukb_depression_test_cohort.rds"
)

# Finalized Step_04_1_2 output directory and exact filenames.
CONTINUOUS_SCORE_DIR <- file.path(
  PROJECT_ROOT, "results", "Step_04", "Step_04_1_2"
)
CONTINUOUS_TEST_SCORE_FILE <- file.path(
  CONTINUOUS_SCORE_DIR, "RWDID_continuous_component_scores_test.csv"
)
CONTINUOUS_PARAMETERS_FILE <- file.path(
  CONTINUOUS_SCORE_DIR, "Table_Sx_continuous_scoring_parameters_15.csv"
)
CONTINUOUS_SPEC_FILE <- file.path(
  CONTINUOUS_SCORE_DIR, "RWDID_continuous_scoring_frozen_spec.rds"
)

TRAINING_OUTPUT_DIR <- "./results/Step_04/Step_04_2_3"
BETA_FILE <- file.path(
  TRAINING_OUTPUT_DIR, "beta_coefficients_training.csv"
)
SCALING_FILE <- file.path(
  TRAINING_OUTPUT_DIR, "diet_score_scaling_parameters.csv"
)
TRAIN_CONTINUOUS_PARAMETERS_FILE <- file.path(
  TRAINING_OUTPUT_DIR, "continuous_scoring_parameters_used.csv"
)
TRAIN_ASSOC_FILE <- file.path(
  TRAINING_OUTPUT_DIR, "diet_score_association_results.csv"
)

OUT_DIR <- "./results/Step_04/Step_04_2_4"
PLOT_DIR <- file.path(OUT_DIR, "plots")
AUDIT_DIR <- file.path(OUT_DIR, "audit")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(AUDIT_DIR, recursive = TRUE, showWarnings = FALSE)

EXPECTED_SPLIT_SEED <- 20261103L
EXPECTED_TRAIN_PROP <- 0.70
EXPECTED_TRAIN_N <- 76578L
EXPECTED_TEST_N <- 32819L
EXPECTED_TOTAL_N <- EXPECTED_TRAIN_N + EXPECTED_TEST_N
EXPECTED_CONTINUOUS_SPEC_VERSION <- "Step_04_1_2_CONTINUOUS_PROPORTIONAL_SCORING_COLIZZI_ADAPTED"
NUMERICAL_TOL <- 1e-7
SCORING_FUNCTION_TOL <- 1e-8
PARAMETER_TOL <- 1e-10

# Original 21-covariate Model 2 adjustment set from the final continuous
# training script. Do not change this set in the held-out test validation.
MODEL2_COVARIATES <- c(
  "age_food",
  "sex",
  "ethnicity",
  "education_attainment",
  "twnsend",
  "career",
  "smoking_status",
  "drink_status",
  "bmi_group",
  "physical_activity_proup",
  "sedentary_group",
  "household_income",
  "energy_intake",
  "central_obesity",
  "triglycerides",
  "hdl_cholesterol",
  "t2diabetes_status_final",
  "hypertension_status_final",
  "dyslipidemia_status_final",
  "cvd_status_final",
  "all_cancer_status_final"
)

# Exact frozen 15-component order from Step_04_2_3 continuous V4.
FOOD_MAP <- tibble::tibble(
  beta_order = seq_len(15L),
  group = c(
    "Citrus fruits",
    "Red/orange vegetables",
    "Other vegetables",
    "Potatoes",
    "Refined grains",
    "Eggs",
    "Low fat dairy",
    "Red meats",
    "Processed meats",
    "Fish and seafood",
    "Coffee",
    "Fruit juices",
    "Sweetened beverages",
    "Water",
    "Wine"
  ),
  food = c(
    "citrus_fruits",
    "red_orange_veg",
    "other_veg",
    "potatoes",
    "refined_grains",
    "eggs",
    "low_fat_dairy",
    "red_meats",
    "processed_meats",
    "fish_seafood",
    "coffee",
    "fruit_juices",
    "sweetened_bev",
    "water",
    "wine"
  ),
  display_name = c(
    "Citrus fruits",
    "Red and orange vegetables",
    "Other vegetables",
    "Potatoes",
    "Refined grains",
    "Eggs",
    "Low-fat dairy",
    "Red meats",
    "Processed meats",
    "Fish and seafood",
    "Coffee",
    "Fruit juices",
    "Sweetened beverages",
    "Water",
    "Wine"
  ),
  score_col = paste0(
    "score_",
    c(
      "citrus_fruits", "red_orange_veg", "other_veg", "potatoes",
      "refined_grains", "eggs", "low_fat_dairy", "red_meats",
      "processed_meats", "fish_seafood", "coffee", "fruit_juices",
      "sweetened_bev", "water", "wine"
    )
  ),
  model_var = paste0(
    c(
      "citrus_fruits", "red_orange_veg", "other_veg", "potatoes",
      "refined_grains", "eggs", "low_fat_dairy", "red_meats",
      "processed_meats", "fish_seafood", "coffee", "fruit_juices",
      "sweetened_bev", "water", "wine"
    ),
    "_cont"
  )
)

FOOD_VARS <- FOOD_MAP$model_var
COVARS <- MODEL2_COVARIATES

if (nrow(FOOD_MAP) != 15L ||
    anyDuplicated(FOOD_MAP$food) > 0L ||
    anyDuplicated(FOOD_MAP$model_var) > 0L ||
    anyDuplicated(FOOD_MAP$score_col) > 0L ||
    any(grepl("_cat$", FOOD_MAP$model_var))) {
  stop("STOP: The frozen continuous 15-component map is invalid.", call. = FALSE)
}
if (any(c("green_leafy_veg", "high_fat_dairy") %in% FOOD_MAP$food) ||
    !all(c("fruit_juices", "water") %in% FOOD_MAP$food)) {
  stop("STOP: The continuous 15-component map differs from the frozen V4 definition.",
       call. = FALSE)
}

# -----------------------------------------------------------------------------
# 1. Utility functions
# -----------------------------------------------------------------------------

stop_now <- function(...) {
  stop(paste0(...), call. = FALSE)
}

write_csv_utf8 <- function(x, file) {
  utils::write.csv(
    x,
    file = file,
    row.names = FALSE,
    na = "",
    fileEncoding = "UTF-8"
  )
}

fmt_p <- function(p) {
  if (length(p) != 1L || is.na(p) || !is.finite(p)) return("NA")
  if (p < 0.001) return("< 0.001")
  formatC(p, format = "f", digits = 3)
}

fmt_hr_ci <- function(hr, lo, hi) {
  if (any(!is.finite(c(hr, lo, hi)))) return(NA_character_)
  paste0(
    formatC(hr, format = "f", digits = 2),
    " (",
    formatC(lo, format = "f", digits = 2),
    ", ",
    formatC(hi, format = "f", digits = 2),
    ")"
  )
}

get_frozen_parameter <- function(parameter_table, parameter_name) {
  hit <- parameter_table[
    as.character(parameter_table$parameter) == parameter_name,
    ,
    drop = FALSE
  ]
  if (nrow(hit) != 1L) {
    stop_now(
      "Expected exactly one frozen scaling parameter '",
      parameter_name, "', found ", nrow(hit), "."
    )
  }
  value <- suppressWarnings(as.numeric(as.character(hit$value[1])))
  if (length(value) != 1L || !is.finite(value)) {
    stop_now("Frozen parameter is non-finite: ", parameter_name, ".")
  }
  value
}

same_numeric_with_na <- function(x, y, tolerance = NUMERICAL_TOL) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  y <- suppressWarnings(as.numeric(as.character(y)))
  if (length(x) != length(y)) return(FALSE)
  same_missing <- is.na(x) == is.na(y)
  if (!all(same_missing)) return(FALSE)
  keep <- !is.na(x)
  if (!any(keep)) return(TRUE)
  all(is.finite(x[keep])) && all(is.finite(y[keep])) &&
    all(abs(x[keep] - y[keep]) <= tolerance)
}

# Exact independent reconstruction of the finalized Step_04_1_2 scoring
# function. The authoritative boundaries are value1/value2 and
# range_direction; test scores themselves are imported from the frozen
# Step_04_1_2 test-score CSV and compared with this reconstruction.
score_proportional <- function(intake, params) {
  x <- suppressWarnings(as.numeric(as.character(intake)))
  score <- rep(NA_real_, length(x))
  observed <- !is.na(x)

  if (any(!is.finite(x[observed]))) {
    stop_now("Non-finite non-missing intake encountered for ", params$food[1], ".")
  }
  if (any(x[observed] < -SCORING_FUNCTION_TOL)) {
    stop_now("Negative intake encountered for ", params$food[1], ".")
  }
  if (!any(observed)) return(score)

  L <- as.numeric(params$support_p1[1])
  U <- as.numeric(params$support_p99[1])
  a <- as.numeric(params$value1[1])
  b <- as.numeric(params$value2[1])
  direction <- as.character(params$range_direction[1])

  if (!is.finite(L) || !is.finite(U) || U <= L ||
      !is.finite(a) ||
      !(direction %in% c("high", "low", "middle", "point"))) {
    stop_now("Invalid frozen proportional-scoring specification for ", params$food[1], ".")
  }

  z <- pmin(U, pmax(L, x[observed]))
  s <- rep(NA_real_, length(z))

  if (direction == "high") {
    if (a <= L + SCORING_FUNCTION_TOL) {
      s <- rep(1, length(z))
    } else {
      s <- (z - L) / (a - L)
    }
  } else if (direction == "low") {
    if (U <= a + SCORING_FUNCTION_TOL) {
      s <- rep(1, length(z))
    } else {
      s <- (U - z) / (U - a)
    }
  } else if (direction == "middle") {
    if (!is.finite(b) || b < a - SCORING_FUNCTION_TOL) {
      stop_now("Invalid middle interval for ", params$food[1], ".")
    }
    if (b < L - SCORING_FUNCTION_TOL || a > U + SCORING_FUNCTION_TOL) {
      stop_now("Middle interval is outside training support for ", params$food[1], ".")
    }
    s <- rep(0, length(z))
    inside <- z >= a - SCORING_FUNCTION_TOL & z <= b + SCORING_FUNCTION_TOL
    s[inside] <- 1
    below <- z < a - SCORING_FUNCTION_TOL
    if (any(below) && a > L + SCORING_FUNCTION_TOL) {
      s[below] <- (z[below] - L) / (a - L)
    }
    above <- z > b + SCORING_FUNCTION_TOL
    if (any(above) && U > b + SCORING_FUNCTION_TOL) {
      s[above] <- (U - z[above]) / (U - b)
    }
  } else if (direction == "point") {
    if (a < L - SCORING_FUNCTION_TOL || a > U + SCORING_FUNCTION_TOL) {
      stop_now("Point target is outside training support for ", params$food[1], ".")
    }
    s <- rep(0, length(z))
    below <- z < a - SCORING_FUNCTION_TOL
    if (any(below) && a > L + SCORING_FUNCTION_TOL) {
      s[below] <- (z[below] - L) / (a - L)
    }
    above <- z > a + SCORING_FUNCTION_TOL
    if (any(above) && U > a + SCORING_FUNCTION_TOL) {
      s[above] <- (U - z[above]) / (U - a)
    }
    at_point <- abs(z - a) <= SCORING_FUNCTION_TOL
    s[at_point] <- 1
  }

  score[observed] <- pmin(1, pmax(0, s))
  score
}

make_survival_formula <- function(exposure, covars = COVARS) {
  stats::as.formula(
    paste0(
      "survival::Surv(depression_time, depression_status) ~ ",
      paste(c(exposure, covars), collapse = " + ")
    )
  )
}

MODEL_WARNINGS <- list()

fit_cox_model <- function(formula, data, model_name) {
  warning_messages <- character(0)

  fit <- withCallingHandlers(
    tryCatch(
      survival::coxph(
        formula,
        data = data,
        ties = "efron",
        x = TRUE,
        y = TRUE,
        model = TRUE,
        na.action = na.fail
      ),
      error = function(e) {
        stop_now(
          "Test-set Cox model failed (", model_name, "): ",
          conditionMessage(e)
        )
      }
    ),
    warning = function(w) {
      warning_messages <<- c(warning_messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  MODEL_WARNINGS[[model_name]] <<- warning_messages

  if (is.null(fit$coefficients) ||
      any(!is.finite(fit$coefficients)) ||
      anyNA(fit$coefficients)) {
    stop_now(
      "Test-set Cox model contains non-finite or non-estimable coefficients: ",
      model_name, ". Inspect covariate variation and event distribution."
    )
  }
  if (!is.finite(as.numeric(tail(fit$loglik, 1)))) {
    stop_now("Test-set Cox model has a non-finite log-likelihood: ", model_name, ".")
  }
  fit
}

extract_tidy_term <- function(fit, term) {
  if (!is.character(term) || length(term) != 1L ||
      is.na(term) || !nzchar(trimws(term))) {
    stop_now("extract_tidy_term requires one non-empty coefficient name.")
  }

  td <- broom::tidy(
    fit,
    exponentiate = TRUE,
    conf.int = TRUE,
    conf.level = 0.95
  )
  if (!"term" %in% names(td)) {
    stop_now("The Cox tidy result has no 'term' column.")
  }

  # Exact match; .env$term avoids the dplyr data-mask scoping error.
  out <- td %>% dplyr::filter(.data$term == .env$term)
  if (nrow(out) != 1L) {
    stop_now(
      "Expected exactly one coefficient for test-set term '", term,
      "', found ", nrow(out), ". Available terms: ",
      paste(as.character(td$term), collapse = ", ")
    )
  }
  out
}

make_result_row <- function(variable, term, fit, count_data,
                            reference = FALSE) {
  n_total <- nrow(count_data)
  n_events <- sum(count_data$depression_status == 1, na.rm = TRUE)
  events_total <- paste0(
    formatC(n_events, format = "d", big.mark = ","),
    "/",
    formatC(n_total, format = "d", big.mark = ",")
  )

  if (reference) {
    return(tibble::tibble(
      variable = variable,
      Events_Total = events_total,
      hr_ci = "Ref.",
      p_value = "Ref.",
      hazard_ratio = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value_numeric = NA_real_,
      term = NA_character_
    ))
  }

  z <- extract_tidy_term(fit, term)
  tibble::tibble(
    variable = variable,
    Events_Total = events_total,
    hr_ci = fmt_hr_ci(z$estimate[1], z$conf.low[1], z$conf.high[1]),
    p_value = fmt_p(z$p.value[1]),
    hazard_ratio = as.numeric(z$estimate[1]),
    ci_low = as.numeric(z$conf.low[1]),
    ci_high = as.numeric(z$conf.high[1]),
    p_value_numeric = as.numeric(z$p.value[1]),
    term = term
  )
}

safe_cox_zph <- function(fit, model_name) {
  z <- tryCatch(
    survival::cox.zph(fit, transform = "km"),
    error = function(e) e
  )
  if (inherits(z, "error")) {
    return(tibble::tibble(
      model = model_name,
      term = "NOT_ESTIMABLE",
      chisq = NA_real_,
      df = NA_real_,
      p_value = NA_real_,
      diagnostic_message = conditionMessage(z)
    ))
  }

  tab <- as.data.frame(z$table)
  tibble::tibble(
    model = model_name,
    term = rownames(tab),
    chisq = as.numeric(tab[, 1]),
    df = as.numeric(tab[, 2]),
    p_value = as.numeric(tab[, 3]),
    diagnostic_message = ""
  )
}

# -----------------------------------------------------------------------------
# 2. Validate the authoritative frozen 70/30 split and held-out test RDS
# -----------------------------------------------------------------------------

message("\n[1/8] Validating the frozen Step_03_1_0 test cohort ...")

required_inputs <- c(
  SPLIT_MANIFEST_FILE,
  TEST_RDS,
  CONTINUOUS_TEST_SCORE_FILE,
  BETA_FILE,
  SCALING_FILE,
  CONTINUOUS_PARAMETERS_FILE,
  CONTINUOUS_SPEC_FILE,
  TRAIN_CONTINUOUS_PARAMETERS_FILE,
  TRAIN_ASSOC_FILE
)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0L) {
  stop_now(
    "Required frozen input file(s) are missing:\n",
    paste(missing_inputs, collapse = "\n"),
    "\nRun Step_03_1_0, Step_04_1_2, and finalized Step_04_2_3 continuous V4 first."
  )
}

split_manifest <- read.csv(
  SPLIT_MANIFEST_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  colClasses = c(
    participant_id = "character",
    split = "character",
    id_column = "character",
    split_seed = "integer",
    training_fraction = "numeric"
  )
)

required_manifest_cols <- c(
  "participant_id", "split", "id_column", "split_seed", "training_fraction"
)
if (!all(required_manifest_cols %in% names(split_manifest))) {
  stop_now("Unexpected Step_03_1_0 split-manifest structure.")
}

split_manifest$participant_id <- trimws(as.character(split_manifest$participant_id))
split_manifest$split <- as.character(split_manifest$split)

if (anyNA(split_manifest$participant_id) ||
    any(split_manifest$participant_id == "") ||
    anyDuplicated(split_manifest$participant_id) > 0L) {
  stop_now("Invalid or duplicated participant IDs in the frozen split manifest.")
}
if (!all(split_manifest$split %in% c("training", "test"))) {
  stop_now("Invalid split labels in the frozen manifest.")
}
if (length(unique(split_manifest$id_column)) != 1L ||
    anyNA(split_manifest$id_column) ||
    !nzchar(unique(split_manifest$id_column)[1])) {
  stop_now("The split manifest must contain exactly one non-missing ID column.")
}
if (length(unique(split_manifest$split_seed)) != 1L ||
    anyNA(split_manifest$split_seed) ||
    unique(split_manifest$split_seed) != EXPECTED_SPLIT_SEED) {
  stop_now("Split seed does not match the frozen Step_03_1_0 seed.")
}
if (length(unique(split_manifest$training_fraction)) != 1L ||
    anyNA(split_manifest$training_fraction) ||
    abs(unique(split_manifest$training_fraction) - EXPECTED_TRAIN_PROP) > 1e-12) {
  stop_now("Training fraction does not match the frozen 70% split.")
}

ID_COL <- unique(split_manifest$id_column)
training_ids <- sort(
  split_manifest$participant_id[split_manifest$split == "training"],
  method = "radix"
)
test_ids <- sort(
  split_manifest$participant_id[split_manifest$split == "test"],
  method = "radix"
)

if (length(training_ids) != EXPECTED_TRAIN_N ||
    length(test_ids) != EXPECTED_TEST_N ||
    nrow(split_manifest) != EXPECTED_TOTAL_N) {
  stop_now(
    "Frozen split counts differ from the expected cohort: training=",
    length(training_ids), "; test=", length(test_ids),
    "; total=", nrow(split_manifest), "."
  )
}

test_data <- readRDS(TEST_RDS)
if (!is.data.frame(test_data)) {
  stop_now("The frozen test RDS is not a data.frame.")
}
if (!ID_COL %in% names(test_data)) {
  stop_now("Manifest ID column is absent from the test RDS: ", ID_COL)
}

test_data[[ID_COL]] <- trimws(as.character(test_data[[ID_COL]]))
test_ids_observed <- sort(test_data[[ID_COL]], method = "radix")

if (anyNA(test_ids_observed) ||
    any(test_ids_observed == "") ||
    anyDuplicated(test_ids_observed) > 0L) {
  stop_now("Invalid or duplicated participant IDs in the frozen test RDS.")
}
if (!identical(test_ids_observed, test_ids)) {
  stop_now("Test RDS IDs do not exactly match the authoritative Step_03_1_0 test IDs.")
}
if (length(intersect(test_ids_observed, training_ids)) != 0L) {
  stop_now("Training participants were found in the held-out test RDS.")
}
if (nrow(test_data) != EXPECTED_TEST_N) {
  stop_now("Test RDS row count does not match the frozen split manifest.")
}
if ("analysis_split" %in% names(test_data) &&
    any(as.character(test_data$analysis_split) != "test")) {
  stop_now("Non-test rows were found in the frozen test RDS.")
}

required_analysis_cols <- c(
  ID_COL, "depression_time", "depression_status", FOOD_MAP$food, COVARS
)
missing_analysis_cols <- setdiff(required_analysis_cols, names(test_data))
if (length(missing_analysis_cols) > 0L) {
  stop_now(
    "Test RDS is missing required variables: ",
    paste(missing_analysis_cols, collapse = ", ")
  )
}

test_data$depression_time <- suppressWarnings(
  as.numeric(as.character(test_data$depression_time))
)
test_data$depression_status <- suppressWarnings(
  as.numeric(as.character(test_data$depression_status))
)

if (anyNA(test_data$depression_time) ||
    any(!is.finite(test_data$depression_time)) ||
    any(test_data$depression_time <= 0)) {
  stop_now("Invalid depression_time values are present in the frozen test RDS.")
}
if (anyNA(test_data$depression_status) ||
    !all(test_data$depression_status %in% c(0, 1))) {
  stop_now("depression_status in the test RDS must be complete and coded 0/1.")
}

# -----------------------------------------------------------------------------
# 3. Import and validate the frozen continuous scoring parameters and beta
# -----------------------------------------------------------------------------

message("\n[2/8] Importing frozen continuous scoring parameters, beta coefficients, and scaling values ...")

required_parameter_cols <- c(
  "food", "range_direction", "value1", "value2", "score_type",
  "target_low", "target_high", "support_p1", "support_p99"
)

continuous_parameters <- read.csv(
  CONTINUOUS_PARAMETERS_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)
training_continuous_parameters <- read.csv(
  TRAIN_CONTINUOUS_PARAMETERS_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)

for (nm in c("continuous scoring parameter CSV", "training-exported continuous parameter CSV")) {
  tab <- if (nm == "continuous scoring parameter CSV") {
    continuous_parameters
  } else {
    training_continuous_parameters
  }
  missing_cols <- setdiff(required_parameter_cols, names(tab))
  if (length(missing_cols) > 0L) {
    stop_now(
      nm, " is missing columns: ", paste(missing_cols, collapse = ", ")
    )
  }
  if (nrow(tab) != 15L ||
      anyNA(as.character(tab$food)) ||
      anyDuplicated(as.character(tab$food)) > 0L ||
      !setequal(as.character(tab$food), FOOD_MAP$food)) {
    stop_now(nm, " does not contain exactly the frozen 15 components.")
  }
}

# Match by the stable food key and enforce the canonical frozen order.
continuous_parameters <- continuous_parameters[
  match(FOOD_MAP$food, as.character(continuous_parameters$food)),
  , drop = FALSE
]
training_continuous_parameters <- training_continuous_parameters[
  match(FOOD_MAP$food, as.character(training_continuous_parameters$food)),
  , drop = FALSE
]
if (!identical(as.character(continuous_parameters$food), FOOD_MAP$food) ||
    !identical(as.character(training_continuous_parameters$food), FOOD_MAP$food)) {
  stop_now("Could not reconcile frozen continuous scoring parameters to FOOD_MAP order.")
}

normalize_parameter_table <- function(tab, label) {
  tab$range_direction <- as.character(tab$range_direction)
  tab$score_type <- as.character(tab$score_type)
  for (nm in c(
    "value1", "value2", "target_low", "target_high", "support_p1", "support_p99"
  )) {
    tab[[nm]] <- suppressWarnings(as.numeric(as.character(tab[[nm]])))
  }

  if (anyNA(tab$range_direction) ||
      any(!tab$range_direction %in% c("high", "low", "middle", "point")) ||
      anyNA(tab$score_type) ||
      any(!tab$score_type %in% c("adequacy", "moderation", "optimum", "point")) ||
      any(!is.finite(tab$value1)) ||
      any(!is.finite(tab$support_p1)) ||
      any(!is.finite(tab$support_p99)) ||
      any(tab$support_p99 <= tab$support_p1)) {
    stop_now("Invalid or incomplete scoring parameters in ", label, ".")
  }

  middle_rows <- tab$range_direction == "middle"
  if (any(!is.finite(tab$value2[middle_rows])) ||
      any(tab$value2[middle_rows] < tab$value1[middle_rows])) {
    stop_now("Invalid middle-interval boundaries in ", label, ".")
  }

  expected_score_type <- unname(c(
    high = "adequacy", low = "moderation", middle = "optimum", point = "point"
  )[tab$range_direction])
  if (!identical(tab$score_type, expected_score_type)) {
    stop_now("score_type does not match range_direction in ", label, ".")
  }

  expected_target_low <- ifelse(
    tab$range_direction %in% c("high", "middle", "point"),
    tab$value1, NA_real_
  )
  expected_target_high <- ifelse(
    tab$range_direction == "middle",
    tab$value2,
    ifelse(tab$range_direction %in% c("low", "point"), tab$value1, NA_real_)
  )
  if (!same_numeric_with_na(tab$target_low, expected_target_low, NUMERICAL_TOL) ||
      !same_numeric_with_na(tab$target_high, expected_target_high, NUMERICAL_TOL)) {
    stop_now("Derived target_low/target_high do not match the frozen boundaries in ", label, ".")
  }

  if ("no_hr_tolerance" %in% names(tab) &&
      (anyNA(as.logical(tab$no_hr_tolerance)) ||
       !all(as.logical(tab$no_hr_tolerance)))) {
    stop_now("Unexpected HR tolerance flag in ", label, ".")
  }
  if ("uses_v12_5pct_plateau" %in% names(tab) &&
      (anyNA(as.logical(tab$uses_v12_5pct_plateau)) ||
       any(as.logical(tab$uses_v12_5pct_plateau)))) {
    stop_now("Unexpected V1.2 5% plateau flag in ", label, ".")
  }
  tab
}

continuous_parameters <- normalize_parameter_table(
  continuous_parameters, "Step_04_1_2 parameter CSV"
)
training_continuous_parameters <- normalize_parameter_table(
  training_continuous_parameters, "Step_04_2_3 training parameter copy"
)

continuous_spec <- readRDS(CONTINUOUS_SPEC_FILE)
if (!is.list(continuous_spec) ||
    !identical(as.character(continuous_spec$version), EXPECTED_CONTINUOUS_SPEC_VERSION) ||
    !identical(as.character(continuous_spec$components), FOOD_MAP$food) ||
    !identical(as.character(continuous_spec$component_order), FOOD_MAP$food) ||
    !isTRUE(continuous_spec$no_additional_hr_tolerance) ||
    !isTRUE(continuous_spec$no_beta_weighting) ||
    !identical(continuous_spec$test_outcomes_used_to_define_score, FALSE) ||
    !identical(
      as.character(continuous_spec$proportional_support),
      "training cohort observed food intake P1-P99, type=7, by component"
    ) ||
    !is.list(continuous_spec$parameters) ||
    length(continuous_spec$equal_component_weights) != 15L ||
    anyNA(as.numeric(continuous_spec$equal_component_weights)) ||
    any(abs(as.numeric(continuous_spec$equal_component_weights) - 1) > NUMERICAL_TOL) ||
    !identical(as.numeric(continuous_spec$total_range), c(0, 15))) {
  stop_now(
    "The saved continuous scoring specification does not match the finalized ",
    "Step_04_1_2 design."
  )
}

spec_parameters <- as.data.frame(continuous_spec$parameters)
if (!all(required_parameter_cols %in% names(spec_parameters)) ||
    nrow(spec_parameters) != 15L ||
    !identical(as.character(spec_parameters$food), FOOD_MAP$food)) {
  stop_now("The frozen RDS specification does not contain the exact ordered 15 parameter rows.")
}
spec_parameters <- normalize_parameter_table(
  spec_parameters, "Step_04_1_2 frozen RDS parameters"
)

# Numeric boundaries must match in the source CSV, frozen RDS, and the
# training script's exported parameter copy. The food key is authoritative.
numeric_parameter_cols <- c(
  "value1", "value2", "target_low", "target_high", "support_p1", "support_p99"
)
for (nm in numeric_parameter_cols) {
  if (!same_numeric_with_na(
    continuous_parameters[[nm]], spec_parameters[[nm]], PARAMETER_TOL
  )) {
    stop_now("Step_04_1_2 parameter CSV and frozen RDS disagree for: ", nm)
  }
  if (!same_numeric_with_na(
    continuous_parameters[[nm]], training_continuous_parameters[[nm]], PARAMETER_TOL
  )) {
    stop_now(
      "Step_04_2_3 training-exported parameters differ from Step_04_1_2 for: ",
      nm
    )
  }
}
for (nm in c("range_direction", "score_type")) {
  if (!identical(
    as.character(continuous_parameters[[nm]]),
    as.character(spec_parameters[[nm]])
  ) || !identical(
    as.character(continuous_parameters[[nm]]),
    as.character(training_continuous_parameters[[nm]])
  )) {
    stop_now("Frozen continuous scoring ", nm, " differs across CSV/RDS/training outputs.")
  }
}

refined_row <- continuous_parameters[
  continuous_parameters$food == "refined_grains", , drop = FALSE
]
if (nrow(refined_row) != 1L ||
    as.character(refined_row$range_direction[1]) != "high" ||
    as.character(refined_row$score_type[1]) != "adequacy" ||
    abs(as.numeric(refined_row$value1[1]) - 3) > NUMERICAL_TOL ||
    abs(as.numeric(refined_row$target_low[1]) - 3) > NUMERICAL_TOL) {
  stop_now(
    "Refined grains must retain the frozen exploratory adequacy anchor at 3 servings/day."
  )
}
sweetened_row <- continuous_parameters[
  continuous_parameters$food == "sweetened_bev", , drop = FALSE
]
if (nrow(sweetened_row) != 1L ||
    as.character(sweetened_row$range_direction[1]) != "middle" ||
    abs(as.numeric(sweetened_row$value1[1]) - 0) > NUMERICAL_TOL ||
    abs(as.numeric(sweetened_row$value2[1]) - 2.08) > NUMERICAL_TOL) {
  stop_now("Sweetened beverages must retain the frozen middle interval [0, 2.08].")
}

continuous_spec_training_derived <-
  identical(as.character(continuous_spec$components), FOOD_MAP$food) &&
  identical(as.character(continuous_spec$component_order), FOOD_MAP$food) &&
  isTRUE(continuous_spec$no_additional_hr_tolerance) &&
  isTRUE(continuous_spec$no_beta_weighting) &&
  identical(continuous_spec$test_outcomes_used_to_define_score, FALSE) &&
  identical(
    as.character(continuous_spec$proportional_support),
    "training cohort observed food intake P1-P99, type=7, by component"
  ) &&
  length(continuous_spec$equal_component_weights) == 15L &&
  !anyNA(as.numeric(continuous_spec$equal_component_weights)) &&
  all(abs(as.numeric(continuous_spec$equal_component_weights) - 1) <= NUMERICAL_TOL) &&
  identical(as.numeric(continuous_spec$total_range), c(0, 15))

# Import the test-set scores already generated by Step_04_1_2. They are the
# authoritative test scores; the function below independently reconstructs
# them only to verify exact consistency with the frozen training parameters.
SCORE_ID_COL <- "participant_id"
INTAKE_COLS <- paste0("intake_", FOOD_MAP$food)
required_test_score_cols <- c(
  SCORE_ID_COL, "split", INTAKE_COLS, FOOD_MAP$score_col,
  "n_components_observed",
  "RWDID_continuous_total_15",
  "RWDID_continuous_mean_15"
)
test_continuous_score_data <- read.csv(
  CONTINUOUS_TEST_SCORE_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)
missing_test_score_cols <- setdiff(
  required_test_score_cols, names(test_continuous_score_data)
)
if (length(missing_test_score_cols) > 0L) {
  stop_now(
    "Step_04_1_2 test-score file is missing columns: ",
    paste(missing_test_score_cols, collapse = ", ")
  )
}
test_continuous_score_data[[SCORE_ID_COL]] <- trimws(
  as.character(test_continuous_score_data[[SCORE_ID_COL]])
)
test_continuous_score_ids <- sort(
  test_continuous_score_data[[SCORE_ID_COL]], method = "radix"
)
test_score_ids_match_manifest <-
  nrow(test_continuous_score_data) == EXPECTED_TEST_N &&
  !anyNA(test_continuous_score_ids) &&
  all(test_continuous_score_ids != "") &&
  anyDuplicated(test_continuous_score_ids) == 0L &&
  identical(test_continuous_score_ids, test_ids)
if (!test_score_ids_match_manifest) {
  stop_now(
    "Step_04_1_2 test-score CSV IDs do not exactly match the frozen test manifest."
  )
}
test_score_file_all_rows_test <-
  !anyNA(test_continuous_score_data$split) &&
  all(as.character(test_continuous_score_data$split) == "test")
if (!test_score_file_all_rows_test) {
  stop_now("Step_04_1_2 test-score CSV contains non-test rows.")
}
test_score_match <- match(
  test_data[[ID_COL]], test_continuous_score_data[[SCORE_ID_COL]]
)
if (anyNA(test_score_match)) {
  stop_now("Could not align Step_04_1_2 test scores to the frozen test RDS.")
}
test_continuous_score_aligned <- test_continuous_score_data[
  test_score_match, , drop = FALSE
]

beta_results <- read.csv(
  BETA_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)

required_beta_cols <- c(
  "beta_order", "group", "food", "display_name", "term", "estimate"
)
missing_beta_cols <- setdiff(required_beta_cols, names(beta_results))
if (length(missing_beta_cols) > 0L) {
  stop_now(
    "Frozen continuous beta file is missing columns: ",
    paste(missing_beta_cols, collapse = ", ")
  )
}
beta_results <- beta_results %>% dplyr::arrange(.data$beta_order)

beta_results$estimate <- suppressWarnings(
  as.numeric(as.character(beta_results$estimate))
)
if (nrow(beta_results) != 15L ||
    anyDuplicated(as.character(beta_results$term)) > 0L ||
    !identical(as.integer(beta_results$beta_order), seq_len(15L)) ||
    !identical(as.character(beta_results$food), FOOD_MAP$food) ||
    !identical(as.character(beta_results$term), FOOD_MAP$model_var) ||
    any(!is.finite(beta_results$estimate)) ||
    anyNA(beta_results$estimate)) {
  stop_now(
    "Frozen beta file does not exactly match the ordered 15 continuous ",
    "components or contains non-finite/duplicated estimates."
  )
}

if (!identical(as.character(beta_results$group), FOOD_MAP$group) ||
    !identical(as.character(beta_results$display_name), FOOD_MAP$display_name)) {
  stop_now("Frozen beta labels do not match the canonical continuous FOOD_MAP.")
}
if ("exposure_scale" %in% names(beta_results) &&
    any(as.character(beta_results$exposure_scale) !=
          "per 1.0-unit increase in continuous component score (0-1)")) {
  stop_now("The frozen beta file does not identify the expected continuous 0-1 exposure scale.")
}

beta_vector <- as.numeric(beta_results$estimate)
names(beta_vector) <- as.character(beta_results$term)
beta_sum_from_file <- sum(beta_vector)
beta_abs_sum_from_file <- sum(abs(beta_vector))
beta_sum_tolerance <- max(1e-10, 1e-8 * beta_abs_sum_from_file)

if (!is.finite(beta_sum_from_file) ||
    abs(beta_sum_from_file) <= beta_sum_tolerance) {
  stop_now(
    "The imported continuous beta sum is numerically zero/unstable; ",
    "the frozen weighted_sum/sum(beta) formula cannot be applied safely."
  )
}

normalized_beta_weights <- beta_vector / beta_sum_from_file
normalized_weights_sum <- sum(normalized_beta_weights)
weighted_score_is_convex <- all(normalized_beta_weights >= -NUMERICAL_TOL) &&
  all(normalized_beta_weights <= 1 + NUMERICAL_TOL)
beta_sign_pattern <- if (all(beta_vector <= 0) && any(beta_vector < 0)) {
  "non_positive"
} else if (all(beta_vector >= 0) && any(beta_vector > 0)) {
  "non_negative"
} else if (all(beta_vector == 0)) {
  "all_zero"
} else {
  "mixed_sign"
}

scaling_parameters <- read.csv(
  SCALING_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)
if (!all(c("parameter", "value", "definition") %in% names(scaling_parameters))) {
  stop_now("Frozen continuous training scaling file has an unexpected structure.")
}
if (anyDuplicated(as.character(scaling_parameters$parameter)) > 0L) {
  stop_now("Duplicate parameter names found in the frozen continuous scaling file.")
}

frozen_sum_beta <- get_frozen_parameter(scaling_parameters, "sum_beta")
frozen_sum_abs_beta <- get_frozen_parameter(scaling_parameters, "sum_absolute_beta")
training_score_min <- get_frozen_parameter(scaling_parameters, "diet_score_min_training")
training_score_max <- get_frozen_parameter(scaling_parameters, "diet_score_max_training")
training_score_mean <- get_frozen_parameter(scaling_parameters, "diet_score_mean_training")
training_score_sd <- get_frozen_parameter(scaling_parameters, "diet_score_sd_training")
training_t1_upper <- get_frozen_parameter(scaling_parameters, "tertile_cutpoint_1_training")
training_t2_upper <- get_frozen_parameter(scaling_parameters, "tertile_cutpoint_2_training")
training_per20_increment <- get_frozen_parameter(scaling_parameters, "per20_increment_training")
training_quantile_type <- get_frozen_parameter(scaling_parameters, "quantile_type")
frozen_training_n <- get_frozen_parameter(scaling_parameters, "n_training_rds")
frozen_training_complete15_n <- get_frozen_parameter(scaling_parameters, "n_training_complete15")
frozen_training_association_n <- get_frozen_parameter(scaling_parameters, "n_training_association_model")

if (abs(beta_sum_from_file - frozen_sum_beta) >
    PARAMETER_TOL * max(1, abs(frozen_sum_beta))) {
  stop_now("Sum of imported continuous beta coefficients differs from frozen sum_beta.")
}
if (abs(beta_abs_sum_from_file - frozen_sum_abs_beta) >
    PARAMETER_TOL * max(1, abs(frozen_sum_abs_beta))) {
  stop_now("Sum of absolute imported continuous beta coefficients differs from frozen scaling parameter.")
}
if (abs(normalized_weights_sum - 1) > 1e-8) {
  stop_now("Normalized frozen beta weights do not sum to one.")
}
if (training_quantile_type != 7) {
  stop_now("The frozen training tertile quantile type is not the V4 type-7 definition.")
}
if (frozen_training_n != EXPECTED_TRAIN_N ||
    frozen_training_complete15_n < 1 ||
    frozen_training_complete15_n > frozen_training_n ||
    frozen_training_association_n < 1 ||
    frozen_training_association_n > frozen_training_complete15_n) {
  stop_now("Frozen training sample-size parameters are invalid or differ from the final split.")
}
if (!all(is.finite(c(
  training_score_min, training_score_max, training_score_mean,
  training_score_sd, training_t1_upper, training_t2_upper,
  training_per20_increment
))) ||
    training_score_max <= training_score_min ||
    training_score_sd <= 0 ||
    training_t1_upper >= training_t2_upper ||
    training_t1_upper < training_score_min - NUMERICAL_TOL ||
    training_t2_upper > training_score_max + NUMERICAL_TOL ||
    training_score_mean < training_score_min - NUMERICAL_TOL ||
    training_score_mean > training_score_max + NUMERICAL_TOL ||
    training_per20_increment <= 0) {
  stop_now("One or more frozen continuous training scaling parameters are invalid.")
}
expected_per20 <- 0.20 * (training_score_max - training_score_min)
if (abs(training_per20_increment - expected_per20) >
    PARAMETER_TOL * max(1, abs(expected_per20))) {
  stop_now("Frozen per20 increment is inconsistent with 20% of the training score range.")
}

# Validate the six finalized training association rows used for the descriptive
# train-versus-test comparison and reconcile their N with the frozen manifest.
training_association_results <- read.csv(
  TRAIN_ASSOC_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)
required_training_result_cols <- c(
  "variable", "Events_Total", "hr_ci", "p_value",
  "hazard_ratio", "ci_low", "ci_high", "p_value_numeric",
  "model_n", "model_events"
)
if (!all(required_training_result_cols %in% names(training_association_results))) {
  stop_now("Step_04_2_3 training association-results file has an unexpected structure.")
}
expected_result_rows <- c(
  "RWDID (per score increase)", "T1", "T2", "T3",
  "P for trend", "Per 20% increment"
)
if (!identical(as.character(training_association_results$variable), expected_result_rows)) {
  stop_now("Step_04_2_3 training association rows do not match the finalized continuous V4 order.")
}
training_model_n_values <- suppressWarnings(
  as.integer(as.character(training_association_results$model_n))
)
training_model_event_values <- suppressWarnings(
  as.integer(as.character(training_association_results$model_events))
)
if (anyNA(training_model_n_values) ||
    length(unique(training_model_n_values)) != 1L ||
    unique(training_model_n_values) != as.integer(frozen_training_association_n)) {
  stop_now("Training association N does not match n_training_association_model in the frozen scaling file.")
}
if (anyNA(training_model_event_values) ||
    length(unique(training_model_event_values)) != 1L) {
  stop_now("Training association event counts are inconsistent across the six result rows.")
}

frozen_beta_import_audit <- beta_results %>%
  transmute(
    beta_order = as.integer(.data$beta_order),
    group = as.character(.data$group),
    food = as.character(.data$food),
    term = as.character(.data$term),
    beta = as.numeric(.data$estimate),
    hazard_ratio = exp(.data$estimate),
    normalized_beta_weight = as.numeric(.data$estimate) / frozen_sum_beta,
    beta_direction = dplyr::case_when(
      .data$estimate > 0 ~ "positive",
      .data$estimate < 0 ~ "negative",
      TRUE ~ "zero"
    ),
    applied_without_reestimation = TRUE,
    exposure_scale = if ("exposure_scale" %in% names(beta_results)) {
      as.character(beta_results$exposure_scale)
    } else {
      "per 1.0-unit increase in continuous component score (0-1)"
    }
  )
write_csv_utf8(
  frozen_beta_import_audit,
  file.path(AUDIT_DIR, "frozen_beta_import_audit.csv")
)

frozen_continuous_parameter_audit <- continuous_parameters %>%
  transmute(
    component_order = seq_len(nrow(continuous_parameters)),
    group = FOOD_MAP$group,
    food = as.character(.data$food),
    range_direction = as.character(.data$range_direction),
    value1 = as.numeric(.data$value1),
    value2 = as.numeric(.data$value2),
    score_type = as.character(.data$score_type),
    target_low = as.numeric(.data$target_low),
    target_high = as.numeric(.data$target_high),
    support_p1 = as.numeric(.data$support_p1),
    support_p99 = as.numeric(.data$support_p99),
    applied_without_reestimation = TRUE
  )
write_csv_utf8(
  frozen_continuous_parameter_audit,
  file.path(AUDIT_DIR, "frozen_continuous_scoring_parameter_audit.csv")
)

frozen_input_files <- c(
  split_manifest = SPLIT_MANIFEST_FILE,
  test_cohort_rds = TEST_RDS,
  continuous_test_score_csv = CONTINUOUS_TEST_SCORE_FILE,
  continuous_scoring_parameter_csv = CONTINUOUS_PARAMETERS_FILE,
  continuous_scoring_spec_rds = CONTINUOUS_SPEC_FILE,
  training_exported_continuous_parameters = TRAIN_CONTINUOUS_PARAMETERS_FILE,
  training_beta_coefficients = BETA_FILE,
  training_scaling_parameters = SCALING_FILE,
  training_association_results = TRAIN_ASSOC_FILE
)
frozen_input_provenance <- tibble::tibble(
  input_name = names(frozen_input_files),
  path = unname(frozen_input_files),
  md5 = unname(tools::md5sum(unname(frozen_input_files))),
  size_bytes = as.numeric(file.info(unname(frozen_input_files))$size)
)
write_csv_utf8(
  frozen_input_provenance,
  file.path(AUDIT_DIR, "frozen_input_provenance.csv")
)

# -----------------------------------------------------------------------------
# 4. Apply frozen continuous component scoring and beta weights to TEST
# -----------------------------------------------------------------------------

message("\n[3/8] Applying frozen continuous component scoring parameters and beta weights to the test cohort ...")

test_score_reconciliation_rows <- vector("list", nrow(FOOD_MAP))

for (i in seq_len(nrow(FOOD_MAP))) {
  food_var <- FOOD_MAP$food[i]
  model_var <- FOOD_MAP$model_var[i]
  score_col <- FOOD_MAP$score_col[i]
  intake_col <- paste0("intake_", food_var)
  prm <- continuous_parameters[i, , drop = FALSE]

  raw_intake <- test_data[[food_var]]
  numeric_intake <- suppressWarnings(as.numeric(as.character(raw_intake)))
  if (any(!is.na(raw_intake) & is.na(numeric_intake))) {
    stop_now("Non-numeric non-missing test intake values found for: ", food_var)
  }
  if (any(!is.na(numeric_intake) & !is.finite(numeric_intake))) {
    stop_now("Non-finite non-missing test intake values found for: ", food_var)
  }

  imported_intake_raw <- test_continuous_score_aligned[[intake_col]]
  imported_intake <- suppressWarnings(
    as.numeric(as.character(imported_intake_raw))
  )
  if (any(!is.na(imported_intake_raw) & is.na(imported_intake))) {
    stop_now("Non-numeric intake values in Step_04_1_2 test score file: ", intake_col)
  }
  if (!same_numeric_with_na(imported_intake, numeric_intake, NUMERICAL_TOL)) {
    stop_now(
      "Step_04_1_2 test intake does not match the frozen test RDS for: ",
      food_var
    )
  }

  imported_score_raw <- test_continuous_score_aligned[[score_col]]
  imported_score <- suppressWarnings(
    as.numeric(as.character(imported_score_raw))
  )
  if (any(!is.na(imported_score_raw) & is.na(imported_score))) {
    stop_now("Non-numeric component scores in Step_04_1_2 test score file: ", score_col)
  }
  if (any(!is.na(imported_score) & !is.finite(imported_score))) {
    stop_now("Non-finite component scores in Step_04_1_2 test score file: ", score_col)
  }
  if (any(imported_score < -NUMERICAL_TOL |
          imported_score > 1 + NUMERICAL_TOL, na.rm = TRUE)) {
    stop_now("Step_04_1_2 test component scores escaped [0,1]: ", score_col)
  }

  # Independent reconstruction uses the exact range_direction/value1/value2
  # implementation in Step_04_1_2; it must equal the imported frozen test score.
  recomputed_score <- score_proportional(
    intake = numeric_intake,
    params = prm
  )
  if (!same_numeric_with_na(imported_score, recomputed_score, NUMERICAL_TOL)) {
    mismatch_n <- sum(
      (is.na(imported_score) != is.na(recomputed_score)) |
        (!is.na(imported_score) & !is.na(recomputed_score) &
           abs(imported_score - recomputed_score) > NUMERICAL_TOL)
    )
    stop_now(
      "Imported Step_04_1_2 test scores do not match the frozen scoring function for ",
      food_var, "; mismatches=", mismatch_n, "."
    )
  }

  test_data[[model_var]] <- imported_score
  observed <- is.finite(imported_score)
  test_score_reconciliation_rows[[i]] <- tibble::tibble(
    component_order = i,
    group = FOOD_MAP$group[i],
    food = food_var,
    model_var = model_var,
    range_direction = as.character(prm$range_direction[1]),
    value1 = as.numeric(prm$value1[1]),
    value2 = as.numeric(prm$value2[1]),
    score_type = as.character(prm$score_type[1]),
    target_low = as.numeric(prm$target_low[1]),
    target_high = as.numeric(prm$target_high[1]),
    support_p1 = as.numeric(prm$support_p1[1]),
    support_p99 = as.numeric(prm$support_p99[1]),
    n_test = length(imported_score),
    n_scored = sum(observed),
    n_missing = sum(!observed),
    intake_exactly_reconciled = TRUE,
    score_exactly_reconciled = TRUE
  )
}

test_score_reconciliation <- dplyr::bind_rows(test_score_reconciliation_rows)
test_score_reconciliation_pass <-
  nrow(test_score_reconciliation) == 15L &&
  all(test_score_reconciliation$intake_exactly_reconciled) &&
  all(test_score_reconciliation$score_exactly_reconciled)
write_csv_utf8(
  test_score_reconciliation,
  file.path(AUDIT_DIR, "continuous_test_score_input_reconciliation.csv")
)

# All continuous component scores must be numeric [0,1] or NA.
for (v in FOOD_VARS) {
  x <- as.numeric(test_data[[v]])
  if (any(!is.na(x) & !is.finite(x))) {
    stop_now("Non-finite continuous test component scores found in: ", v)
  }
  if (any(x < -NUMERICAL_TOL | x > 1 + NUMERICAL_TOL, na.rm = TRUE)) {
    stop_now("Continuous test component scores escaped [0,1] for: ", v)
  }
  test_data[[v]] <- x
}

score_matrix <- as.matrix(test_data[, FOOD_VARS, drop = FALSE])
storage.mode(score_matrix) <- "numeric"

# Reconcile the imported test-score total/mean and component count against the
# 15 imported component columns before calculating the beta-weighted score.
test_imported_n_components <- as.integer(rowSums(is.finite(score_matrix)))
test_reconstructed_total <- rowSums(score_matrix)
test_reconstructed_total[test_imported_n_components != 15L] <- NA_real_
test_reconstructed_mean <- test_reconstructed_total / 15

test_component_count_reconciliation_pass <- identical(
  test_imported_n_components,
  as.integer(test_continuous_score_aligned$n_components_observed)
)
test_total_reconciliation_pass <-
  same_numeric_with_na(
    test_reconstructed_total,
    test_continuous_score_aligned$RWDID_continuous_total_15,
    NUMERICAL_TOL
  ) &&
  same_numeric_with_na(
    test_reconstructed_mean,
    test_continuous_score_aligned$RWDID_continuous_mean_15,
    NUMERICAL_TOL
  )
if (!test_component_count_reconciliation_pass || !test_total_reconciliation_pass) {
  stop_now(
    "Step_04_1_2 test component count, 0-15 total, or 0-1 mean failed reconciliation."
  )
}

test_data$n_components_scored <- as.integer(
  rowSums(is.finite(score_matrix))
)
complete_15 <- test_data$n_components_scored == 15L

if (sum(complete_15) == 0L) {
  stop_now("No test participant has all 15 frozen continuous component scores observed.")
}

test_data$RWDID_total_score_complete15 <- NA_real_
test_data$weighted_sum <- NA_real_
test_data$diet_score <- NA_real_

if (any(complete_15)) {
  complete_matrix <- score_matrix[complete_15, , drop = FALSE]
  test_data$RWDID_total_score_complete15[complete_15] <-
    as.numeric(rowSums(complete_matrix, na.rm = FALSE))
  test_data$weighted_sum[complete_15] <- as.numeric(
    complete_matrix %*% beta_vector
  )
  test_data$diet_score[complete_15] <-
    test_data$weighted_sum[complete_15] / frozen_sum_beta
}

if (any(!is.finite(test_data$RWDID_total_score_complete15[complete_15])) ||
    any(test_data$RWDID_total_score_complete15[complete_15] < -NUMERICAL_TOL |
        test_data$RWDID_total_score_complete15[complete_15] > 15 + NUMERICAL_TOL)) {
  stop_now("The complete 15-component continuous unweighted total is invalid or outside 0-15.")
}
if (any(!is.finite(test_data$diet_score[complete_15]))) {
  stop_now("Non-finite continuous beta-weighted test RWDID values were generated.")
}
if (weighted_score_is_convex &&
    any(test_data$diet_score[complete_15] < -NUMERICAL_TOL |
        test_data$diet_score[complete_15] > 1 + NUMERICAL_TOL)) {
  stop_now(
    "The normalized frozen beta weights are convex, but the test RWDID ",
    "escaped [0,1]. Inspect component-score order and beta application."
  )
}

# Apply the two frozen TRAINING tertile cutpoints unchanged.
test_data$diet_score_tertile <- NA_character_
test_data$diet_score_tertile[complete_15] <- as.character(cut(
  test_data$diet_score[complete_15],
  breaks = c(-Inf, training_t1_upper, training_t2_upper, Inf),
  include.lowest = TRUE,
  right = TRUE,
  labels = c("T1", "T2", "T3")
))
test_data$diet_score_tertile <- factor(
  test_data$diet_score_tertile,
  levels = c("T1", "T2", "T3")
)
test_data$diet_score_tertile_num <- as.numeric(test_data$diet_score_tertile)

# Apply the frozen training mean and 20%-of-training-range increment.
# Do not estimate a test-set mean, SD, range, or quantile and do not clip.
test_data$diet_score_20 <- NA_real_
test_data$diet_score_20[complete_15] <-
  (test_data$diet_score[complete_15] - training_score_mean) /
  training_per20_increment

if (any(!is.finite(test_data$diet_score_20[complete_15]))) {
  stop_now("Non-finite per-20%-of-training-range test score values were generated.")
}

test_data$analysis_split <- "test"

# Component-level test scoring audit.
component_score_audit <- purrr::map_dfr(seq_len(nrow(FOOD_MAP)), function(i) {
  food_var <- FOOD_MAP$food[i]
  score_var <- FOOD_MAP$model_var[i]
  intake <- suppressWarnings(as.numeric(as.character(test_data[[food_var]])))
  z <- as.numeric(test_data[[score_var]])
  observed <- is.finite(z)
  z_obs <- z[observed]
  n_obs <- sum(observed)
  n_zero <- sum(abs(z_obs) <= NUMERICAL_TOL)
  n_between <- sum(z_obs > NUMERICAL_TOL & z_obs < 1 - NUMERICAL_TOL)
  n_one <- sum(abs(z_obs - 1) <= NUMERICAL_TOL)

  tibble::tibble(
    component_order = i,
    group = FOOD_MAP$group[i],
    food = food_var,
    display_name = FOOD_MAP$display_name[i],
    model_var = score_var,
    score_type = as.character(continuous_parameters$score_type[i]),
    target_low = as.numeric(continuous_parameters$target_low[i]),
    target_high = as.numeric(continuous_parameters$target_high[i]),
    support_p1 = as.numeric(continuous_parameters$support_p1[i]),
    support_p99 = as.numeric(continuous_parameters$support_p99[i]),
    n_test = length(z),
    n_intake_missing = sum(is.na(intake)),
    n_negative_intake = sum(intake < 0, na.rm = TRUE),
    n_score_missing = sum(!observed),
    n_scored = n_obs,
    n_score_0 = n_zero,
    n_score_between_0_1 = n_between,
    n_score_1 = n_one,
    pct_score_0_among_scored = ifelse(n_obs > 0, 100 * n_zero / n_obs, NA_real_),
    pct_score_between_0_1_among_scored = ifelse(n_obs > 0, 100 * n_between / n_obs, NA_real_),
    pct_score_1_among_scored = ifelse(n_obs > 0, 100 * n_one / n_obs, NA_real_),
    mean_score = ifelse(n_obs > 0, mean(z_obs), NA_real_),
    sd_score = ifelse(n_obs > 1, stats::sd(z_obs), NA_real_),
    median_score = ifelse(n_obs > 0, stats::median(z_obs), NA_real_),
    minimum_score = ifelse(n_obs > 0, min(z_obs), NA_real_),
    maximum_score = ifelse(n_obs > 0, max(z_obs), NA_real_),
    n_unique_scores = length(unique(z_obs))
  )
})
write_csv_utf8(
  component_score_audit,
  file.path(OUT_DIR, "test_continuous_component_score_distribution.csv")
)

# Participant-level scores are retained for reproducibility.
participant_score_output <- test_data %>%
  dplyr::select(
    dplyr::all_of(ID_COL),
    dplyr::all_of(FOOD_MAP$food),
    dplyr::all_of(FOOD_VARS),
    n_components_scored,
    RWDID_total_score_complete15,
    weighted_sum,
    diet_score,
    diet_score_tertile,
    diet_score_tertile_num,
    diet_score_20,
    analysis_split
  )
write_csv_utf8(
  participant_score_output,
  file.path(OUT_DIR, "RWDID_continuous_participant_scores_test.csv")
)

# -----------------------------------------------------------------------------
# 5. Define the common test association cohort and fit the four Model 2 Cox models
# -----------------------------------------------------------------------------

message("\n[4/8] Defining the test association cohort and fitting Model 2 Cox models ...")

association_vars <- c(
  "depression_time",
  "depression_status",
  "diet_score",
  "diet_score_tertile",
  "diet_score_tertile_num",
  "diet_score_20",
  COVARS
)
association_complete <- complete.cases(
  test_data[, association_vars, drop = FALSE]
)
association_data <- droplevels(test_data[association_complete, , drop = FALSE])

if (nrow(association_data) == 0L ||
    sum(association_data$depression_status == 1, na.rm = TRUE) == 0L) {
  stop_now("No eligible complete-case test participants/events for association models.")
}
if (!all(c("T1", "T2", "T3") %in%
         as.character(unique(association_data$diet_score_tertile)))) {
  stop_now(
    "The held-out test association cohort does not contain all three ",
    "training-defined RWDID tertiles. Do not recalculate test cutpoints; ",
    "inspect the test score distribution."
  )
}

tertile_counts <- association_data %>%
  dplyr::group_by(diet_score_tertile, .drop = FALSE) %>%
  dplyr::summarise(
    total = dplyr::n(),
    events = sum(depression_status == 1, na.rm = TRUE),
    mean_diet_score = mean(diet_score, na.rm = TRUE),
    median_diet_score = median(diet_score, na.rm = TRUE),
    min_diet_score = min(diet_score, na.rm = TRUE),
    max_diet_score = max(diet_score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    total_fmt = formatC(total, format = "d", big.mark = ","),
    events_fmt = formatC(events, format = "d", big.mark = ","),
    Events_Total = paste0(events_fmt, "/", total_fmt)
  )

if (nrow(tertile_counts) != 3L ||
    any(tertile_counts$total == 0L) ||
    any(tertile_counts$events == 0L)) {
  print(tertile_counts)
  stop_now(
    "At least one training-defined test tertile is empty or has no events. ",
    "The held-out tertile Cox contrast is not reliably estimable."
  )
}

covariate_variation <- purrr::map_dfr(COVARS, function(v) {
  x <- association_data[[v]]
  n_unique <- dplyr::n_distinct(x[!is.na(x)])
  tibble::tibble(
    covariate = v,
    class = paste(class(x), collapse = "/"),
    n_unique_test = n_unique,
    has_variation = n_unique >= 2L
  )
})
write_csv_utf8(
  covariate_variation,
  file.path(AUDIT_DIR, "test_covariate_variation_audit.csv")
)
if (any(!covariate_variation$has_variation)) {
  stop_now(
    "At least one Model 2 covariate has no variation in the held-out test ",
    "association cohort: ",
    paste(covariate_variation$covariate[!covariate_variation$has_variation],
          collapse = ", "),
    ". Do not silently remove covariates; inspect the test cohort."
  )
}

fit_continuous <- fit_cox_model(
  make_survival_formula("diet_score", COVARS),
  association_data,
  "test_continuous_RWDID"
)
fit_tertile <- fit_cox_model(
  make_survival_formula("diet_score_tertile", COVARS),
  association_data,
  "test_RWDID_tertiles"
)
fit_trend <- fit_cox_model(
  make_survival_formula("diet_score_tertile_num", COVARS),
  association_data,
  "test_RWDID_tertile_trend"
)
fit_per20 <- fit_cox_model(
  make_survival_formula("diet_score_20", COVARS),
  association_data,
  "test_RWDID_per_20_percent_training_range"
)

continuous_row <- make_result_row(
  variable = "RWDID (per score increase)",
  term = "diet_score",
  fit = fit_continuous,
  count_data = association_data
)
t1_data <- association_data %>% dplyr::filter(diet_score_tertile == "T1")
t2_data <- association_data %>% dplyr::filter(diet_score_tertile == "T2")
t3_data <- association_data %>% dplyr::filter(diet_score_tertile == "T3")

t1_row <- make_result_row(
  variable = "T1", term = NA_character_, fit = fit_tertile,
  count_data = t1_data, reference = TRUE
)
t2_row <- make_result_row(
  variable = "T2", term = "diet_score_tertileT2", fit = fit_tertile,
  count_data = t2_data
)
t3_row <- make_result_row(
  variable = "T3", term = "diet_score_tertileT3", fit = fit_tertile,
  count_data = t3_data
)

trend_tidy <- extract_tidy_term(fit_trend, "diet_score_tertile_num")
trend_row <- tibble::tibble(
  variable = "P for trend",
  Events_Total = "",
  hr_ci = "",
  p_value = fmt_p(trend_tidy$p.value[1]),
  hazard_ratio = NA_real_,
  ci_low = NA_real_,
  ci_high = NA_real_,
  p_value_numeric = as.numeric(trend_tidy$p.value[1]),
  term = "diet_score_tertile_num"
)
per20_row <- make_result_row(
  variable = "Per 20% increment",
  term = "diet_score_20",
  fit = fit_per20,
  count_data = association_data
)

test_association_results <- dplyr::bind_rows(
  continuous_row, t1_row, t2_row, t3_row, trend_row, per20_row
) %>%
  dplyr::mutate(
    model_n = nrow(association_data),
    model_events = sum(association_data$depression_status == 1, na.rm = TRUE),
    analysis_cohort = "Frozen 30% held-out test"
  )

write_csv_utf8(
  test_association_results,
  file.path(OUT_DIR, "test_association_results.csv")
)

# Descriptive comparison only; this is not a formal interaction test or a
# pooled training/test estimate.
training_test_comparison <- training_association_results %>%
  dplyr::transmute(
    variable = as.character(.data$variable),
    training_Events_Total = as.character(.data$Events_Total),
    training_hr_ci = as.character(.data$hr_ci),
    training_p_value = as.character(.data$p_value),
    training_HR = as.numeric(.data$hazard_ratio),
    training_CI_low = as.numeric(.data$ci_low),
    training_CI_high = as.numeric(.data$ci_high),
    training_p_value_numeric = as.numeric(.data$p_value_numeric),
    training_N = as.integer(.data$model_n),
    training_events = as.integer(.data$model_events)
  ) %>%
  dplyr::inner_join(
    test_association_results %>%
      dplyr::transmute(
        variable = as.character(.data$variable),
        test_Events_Total = as.character(.data$Events_Total),
        test_hr_ci = as.character(.data$hr_ci),
        test_p_value = as.character(.data$p_value),
        test_HR = as.numeric(.data$hazard_ratio),
        test_CI_low = as.numeric(.data$ci_low),
        test_CI_high = as.numeric(.data$ci_high),
        test_p_value_numeric = as.numeric(.data$p_value_numeric),
        test_N = as.integer(.data$model_n),
        test_events = as.integer(.data$model_events)
      ),
    by = "variable"
  ) %>%
  dplyr::mutate(
    test_minus_training_logHR = ifelse(
      is.finite(test_HR) & is.finite(training_HR),
      log(test_HR) - log(training_HR),
      NA_real_
    ),
    comparison_type = "Descriptive only; no formal interaction test"
  )

if (nrow(training_test_comparison) != length(expected_result_rows) ||
    !identical(training_test_comparison$variable, expected_result_rows)) {
  stop_now("Could not align all six training and held-out test association rows.")
}
write_csv_utf8(
  training_test_comparison,
  file.path(OUT_DIR, "training_vs_test_association_comparison.csv")
)

write_csv_utf8(
  tertile_counts %>% dplyr::select(
    diet_score_tertile, total, events,
    mean_diet_score, median_diet_score,
    min_diet_score, max_diet_score, Events_Total
  ),
  file.path(OUT_DIR, "test_tertile_distribution.csv")
)

# -----------------------------------------------------------------------------
# 6. Test-set forest plot and continuous RWDID distribution plot
# -----------------------------------------------------------------------------

message("\n[5/8] Creating test-set forest plot and continuous RWDID distribution plot ...")

forest_final_result <- test_association_results
mycolors <- cols4all::c4a("friendly13", 7)

fn <- local({
  i <- 0
  function(..., clr.line, clr.marker) {
    i <<- i + 1
    if (i %% 5 == 1) {
      forestplot::fpDrawCircleCI(
        ..., lwd = 1.5, clr.line = mycolors[1], clr.marker = mycolors[1]
      )
    } else if (i %% 5 == 2) {
      forestplot::fpDrawCircleCI(
        ..., lwd = 1.5, clr.line = mycolors[2], clr.marker = mycolors[2]
      )
    } else if (i %% 5 == 3) {
      forestplot::fpDrawCircleCI(
        ..., lwd = 1.5, clr.line = mycolors[3], clr.marker = mycolors[3]
      )
    } else if (i %% 5 == 4) {
      forestplot::fpDrawCircleCI(
        ..., lwd = 1.5, clr.line = mycolors[4], clr.marker = mycolors[4]
      )
    } else {
      forestplot::fpDrawCircleCI(
        ..., lwd = 1.5, clr.line = mycolors[5], clr.marker = mycolors[5]
      )
    }
  }
})

tabletext_HR <- cbind(
  c("Groups", as.character(forest_final_result$variable)),
  c("Events/Total", as.character(forest_final_result$Events_Total)),
  c("HR (95% CI)", as.character(forest_final_result$hr_ci)),
  c("P value", as.character(forest_final_result$p_value))
)

test_forestplot <- forestplot::forestplot(
  labeltext = tabletext_HR,
  graph.pos = 4,
  fn.ci_norm = fn,
  boxsize = 0.2,
  mean = c(NA_real_, forest_final_result$hazard_ratio),
  lower = c(NA_real_, forest_final_result$ci_low),
  upper = c(NA_real_, forest_final_result$ci_high),
  xlog = TRUE,
  col = forestplot::fpColors(zero = "black"),
  zero = 1,
  graphwidth = grid::unit(0.10, "npc"),
  lty.zero = 3,
  lwd.zero = 1.5,
  xlab = "HR (95% CI)",
  lwd.xaxis = 1.5,
  xticks = c(0.12, 0.25, 0.5, 1, 2),
  txt_gp = forestplot::fpTxtGp(
    label = grid::gpar(cex = 1.1),
    ticks = grid::gpar(cex = 0.8),
    xlab = grid::gpar(cex = 0.9)
  )
)

grDevices::pdf(
  file = file.path(OUT_DIR, "RWDID_continuous_test_forestplot.pdf"),
  width = 15,
  height = 3
)
print(test_forestplot)
grDevices::dev.off()

test_score_values <- test_data$diet_score[is.finite(test_data$diet_score)]
if (length(test_score_values) != sum(complete_15) ||
    length(test_score_values) == 0L ||
    any(!is.finite(test_score_values))) {
  stop_now("The held-out continuous test RWDID distribution has invalid values.")
}

# Use the green side of PiYG for the histogram and dark green for frozen
# training tertile cutpoints. This is a distribution figure, not a beta heatmap.
piyg_full <- RColorBrewer::brewer.pal(11, "PiYG")
piyg_green_half <- rev(piyg_full[6:11])
rwdid_histogram_fill <- piyg_green_half[3]
rwdid_cutpoint_color <- piyg_green_half[1]

test_n_for_plot <- length(test_score_values)
cutpoint_1_label <- formatC(training_t1_upper, digits = 3, format = "f")
cutpoint_2_label <- formatC(training_t2_upper, digits = 3, format = "f")

x_breaks <- if (weighted_score_is_convex) {
  seq(0, 1, by = 0.2)
} else {
  scales::breaks_pretty(n = 6)
}
x_labels <- if (weighted_score_is_convex) {
  scales::label_number(accuracy = 0.1)
} else {
  scales::label_number(accuracy = NULL)
}
x_limits <- if (weighted_score_is_convex) c(0, 1) else NULL

p_test_distribution <- ggplot2::ggplot(
  tibble::tibble(diet_score = test_score_values),
  ggplot2::aes(x = diet_score)
) +
  ggplot2::geom_histogram(
    bins = 40,
    fill = rwdid_histogram_fill,
    color = "white",
    linewidth = 0.35
  ) +
  ggplot2::geom_vline(
    xintercept = c(training_t1_upper, training_t2_upper),
    color = rwdid_cutpoint_color,
    linetype = "longdash",
    linewidth = 1.0
  ) +
  ggplot2::scale_x_continuous(
    breaks = x_breaks,
    labels = x_labels,
    expand = ggplot2::expansion(mult = c(0, 0))
  ) +
  ggplot2::scale_y_continuous(
    labels = scales::label_comma(),
    expand = ggplot2::expansion(mult = c(0, 0.08))
  ) +
  ggplot2::coord_cartesian(
    xlim = x_limits,
    expand = FALSE,
    clip = "off"
  ) +
  ggplot2::labs(
    x = "Continuous beta-weighted RWDID",
    y = "Participants",
    title = "Continuous RWDID distribution in the held-out test set",
    subtitle = paste0(
      "Dashed lines indicate frozen training tertile cutpoints: ",
      cutpoint_1_label, " and ", cutpoint_2_label
    ),
    caption = paste0(
      "N = ", formatC(test_n_for_plot, format = "d", big.mark = ","),
      " participants with all 15 component scores. Training-derived ",
      "cutpoints were applied unchanged. ",
      if (weighted_score_is_convex) {
        "Normalized beta weights are non-negative; score is a convex weighted average."
      } else {
        "Normalized beta weights include negative values; the composite is not constrained to [0,1]."
      }
    )
  ) +
  ggplot2::theme_classic(base_size = 14, base_family = "sans") +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold", size = 16.5, colour = "#111111", hjust = 0,
      margin = ggplot2::margin(b = 5)
    ),
    plot.subtitle = ggplot2::element_text(
      face = "bold", size = 11.5, colour = "#333333", hjust = 0,
      margin = ggplot2::margin(b = 12)
    ),
    plot.caption = ggplot2::element_text(
      size = 9.5, colour = "#444444", hjust = 0,
      margin = ggplot2::margin(t = 10)
    ),
    axis.title.x = ggplot2::element_text(
      face = "bold", size = 13.5, colour = "#111111",
      margin = ggplot2::margin(t = 9)
    ),
    axis.title.y = ggplot2::element_text(
      face = "bold", size = 13.5, colour = "#111111",
      margin = ggplot2::margin(r = 9)
    ),
    axis.text = ggplot2::element_text(
      face = "bold", size = 11, colour = "#222222"
    ),
    axis.line = ggplot2::element_line(colour = "#222222", linewidth = 0.75),
    axis.ticks = ggplot2::element_line(colour = "#222222", linewidth = 0.65),
    axis.ticks.length = grid::unit(2.2, "mm"),
    panel.grid = ggplot2::element_blank(),
    plot.background = ggplot2::element_rect(fill = "white", colour = NA),
    panel.background = ggplot2::element_rect(fill = "white", colour = NA),
    plot.margin = ggplot2::margin(t = 12, r = 16, b = 12, l = 12)
  )

RWDID_FIGURE_WIDTH_IN <- 7.5
RWDID_FIGURE_HEIGHT_IN <- 5.6

grDevices::pdf(
  file = file.path(OUT_DIR, "RWDID_continuous_test_distribution.pdf"),
  width = RWDID_FIGURE_WIDTH_IN,
  height = RWDID_FIGURE_HEIGHT_IN,
  family = "Helvetica",
  pointsize = 12,
  useDingbats = FALSE,
  bg = "white"
)
print(p_test_distribution)
grDevices::dev.off()

grDevices::svg(
  filename = file.path(OUT_DIR, "RWDID_continuous_test_distribution.svg"),
  width = RWDID_FIGURE_WIDTH_IN,
  height = RWDID_FIGURE_HEIGHT_IN,
  pointsize = 12,
  bg = "white"
)
print(p_test_distribution)
grDevices::dev.off()

grDevices::tiff(
  filename = file.path(OUT_DIR, "RWDID_continuous_test_distribution_600dpi.tiff"),
  width = RWDID_FIGURE_WIDTH_IN,
  height = RWDID_FIGURE_HEIGHT_IN,
  units = "in",
  res = 600,
  compression = "lzw",
  bg = "white"
)
print(p_test_distribution)
grDevices::dev.off()

grDevices::png(
  filename = file.path(OUT_DIR, "RWDID_continuous_test_distribution_preview.png"),
  width = RWDID_FIGURE_WIDTH_IN,
  height = RWDID_FIGURE_HEIGHT_IN,
  units = "in",
  res = 300,
  bg = "white"
)
print(p_test_distribution)
grDevices::dev.off()

# -----------------------------------------------------------------------------
# 7. Test-set summaries, diagnostics, and reproducibility outputs
# -----------------------------------------------------------------------------

message("\n[6/8] Exporting test-set summaries, Cox diagnostics, and model objects ...")

n_test_events_all <- sum(test_data$depression_status == 1, na.rm = TRUE)
n_test_events_association <- sum(
  association_data$depression_status == 1, na.rm = TRUE
)

outside_training_range <- test_score_values < training_score_min |
  test_score_values > training_score_max

test_score_distribution <- tibble::tibble(
  cohort = "Frozen 30% held-out test",
  n_test_rds = nrow(test_data),
  n_test_events_all = n_test_events_all,
  n_complete_15_components = sum(complete_15),
  n_incomplete_15_components = sum(!complete_15),
  n_association_model = nrow(association_data),
  events_association_model = n_test_events_association,
  mean = mean(test_score_values),
  sd = stats::sd(test_score_values),
  median = stats::median(test_score_values),
  p25 = as.numeric(stats::quantile(test_score_values, 0.25, names = FALSE, type = 7)),
  p75 = as.numeric(stats::quantile(test_score_values, 0.75, names = FALSE, type = 7)),
  minimum = min(test_score_values),
  maximum = max(test_score_values),
  training_mean_reference = training_score_mean,
  training_sd_reference = training_score_sd,
  training_min_reference = training_score_min,
  training_max_reference = training_score_max,
  training_t1_upper_frozen = training_t1_upper,
  training_t2_upper_frozen = training_t2_upper,
  training_per20_increment_frozen = training_per20_increment,
  n_below_training_min = sum(test_score_values < training_score_min),
  n_above_training_max = sum(test_score_values > training_score_max),
  pct_outside_training_range = 100 * mean(outside_training_range),
  sum_beta_frozen = frozen_sum_beta,
  beta_sign_pattern = beta_sign_pattern,
  normalized_beta_weights_sum = normalized_weights_sum,
  normalized_weights_nonnegative = all(normalized_beta_weights >= -NUMERICAL_TOL),
  weighted_score_is_convex = weighted_score_is_convex
)
write_csv_utf8(
  test_score_distribution,
  file.path(OUT_DIR, "test_score_distribution.csv")
)

cox_ph_diagnostics <- dplyr::bind_rows(
  safe_cox_zph(fit_continuous, "test_continuous_RWDID"),
  safe_cox_zph(fit_tertile, "test_RWDID_tertiles"),
  safe_cox_zph(fit_trend, "test_RWDID_tertile_trend"),
  safe_cox_zph(fit_per20, "test_RWDID_per_20_percent_training_range")
)
write_csv_utf8(
  cox_ph_diagnostics,
  file.path(OUT_DIR, "test_cox_ph_diagnostics.csv")
)

model_warning_summary <- tibble::tibble(
  model = names(MODEL_WARNINGS),
  n_warnings = vapply(MODEL_WARNINGS, length, integer(1)),
  warning_messages = vapply(
    MODEL_WARNINGS,
    function(x) paste(unique(x), collapse = " | "),
    character(1)
  )
)
write_csv_utf8(
  model_warning_summary,
  file.path(AUDIT_DIR, "test_cox_model_warnings.csv")
)

# Save the common association sample and the complete test scoring dataset.
test_analysis_data_export <- association_data %>%
  dplyr::select(
    dplyr::all_of(ID_COL),
    depression_time,
    depression_status,
    dplyr::all_of(FOOD_MAP$food),
    dplyr::all_of(FOOD_VARS),
    dplyr::all_of(COVARS),
    n_components_scored,
    RWDID_total_score_complete15,
    weighted_sum,
    diet_score,
    diet_score_tertile,
    diet_score_tertile_num,
    diet_score_20
  )

saveRDS(
  test_data,
  file.path(OUT_DIR, "test_score_all_participants.rds")
)
saveRDS(
  test_analysis_data_export,
  file.path(OUT_DIR, "test_analysis_data.rds")
)
saveRDS(
  list(
    continuous_model = fit_continuous,
    tertile_model = fit_tertile,
    trend_model = fit_trend,
    per20_model = fit_per20,
    beta_vector_frozen = beta_vector,
    beta_sum_frozen = frozen_sum_beta,
    normalized_beta_weights_frozen = normalized_beta_weights,
    beta_sign_pattern = beta_sign_pattern,
    weighted_score_is_convex = weighted_score_is_convex,
    continuous_scoring_parameters_frozen = continuous_parameters,
    continuous_scoring_spec_version = EXPECTED_CONTINUOUS_SPEC_VERSION,
    training_mean_frozen = training_score_mean,
    training_sd_frozen = training_score_sd,
    training_min_frozen = training_score_min,
    training_max_frozen = training_score_max,
    tertile_cutpoints_frozen = c(
      T1_upper = training_t1_upper,
      T2_upper = training_t2_upper
    ),
    per20_increment_frozen = training_per20_increment,
    food_map = FOOD_MAP,
    covariates = COVARS,
    id_column = ID_COL
  ),
  file.path(OUT_DIR, "test_cox_models_and_frozen_parameters.rds")
)

# -----------------------------------------------------------------------------
# 8. Final QC gate, README, and run summary
# -----------------------------------------------------------------------------

message("\n[7/8] Running final continuous test-set QC gate ...")

readme_lines <- c(
  "STEP_04_2_4 CONTINUOUS BETA-WEIGHTED RWDID HELD-OUT TEST-SET VALIDATION",
  "",
  "Design:",
  "- Uses the exact frozen 30% Step_03_1_0 held-out test cohort.",
  "- Split seed = 20261103; training fraction = 0.70.",
  "- No resampling, cohort rebuilding, or participant reassignment.",
  "- No beta coefficients are re-estimated in the test cohort.",
  "- No continuous component scoring parameters are re-estimated.",
  "- No test-set tertile cutpoints, score mean/SD, or per20 increment are recalculated.",
  "",
  "Frozen inputs:",
  paste0("- Split manifest: ", SPLIT_MANIFEST_FILE),
  paste0("- Held-out test RDS: ", TEST_RDS),
  paste0("- Step_04_1_2 test component-score CSV: ", CONTINUOUS_TEST_SCORE_FILE),
  paste0("- Step_04_1_2 continuous scoring parameters: ", CONTINUOUS_PARAMETERS_FILE),
  paste0("- Step_04_1_2 frozen scoring specification: ", CONTINUOUS_SPEC_FILE),
  paste0("- Step_04_2_3 continuous training beta file: ", BETA_FILE),
  paste0("- Step_04_2_3 training scaling file: ", SCALING_FILE),
  paste0("- Step_04_2_3 exported continuous parameters: ", TRAIN_CONTINUOUS_PARAMETERS_FILE),
  "",
  "Scoring:",
  "- The exact final 15 continuous components and order from Step_04_2_3 V4 are used.",
  "- The 15 test component scores are imported from the finalized Step_04_1_2 test-score CSV.",
  "- Each imported intake and score is independently reconciled to the frozen test RDS and the exact range_direction/value1/value2 scoring function.",
  "- Frozen Step_04_1_2 parameters (range direction, interval boundaries, and training P1/P99 support limits) are never re-estimated in test.",
  "- Component scores remain continuous on [0,1]; missing intakes remain NA, no missing component is imputed, and invalid negative/non-finite intakes fail QC.",
  "- The original formula is retained:",
  "  weighted_sum = sum(continuous_component_score * frozen_beta_i)",
  "  RWDID = weighted_sum / sum(frozen_beta_i).",
  "- RWDID is calculated only when all 15 component scores are observed.",
  "- Test RWDID is not clipped to the training score range.",
  "- A [0,1] bound is checked only if all normalized beta weights are non-negative.",
  "- T1/T2/T3 use the two frozen training cutpoints without test-set recalculation.",
  "- Per20 uses the frozen training mean and 20% of the training score range.",
  "",
  "Association analyses:",
  "- Continuous RWDID (per one score-unit increase).",
  "- T2 and T3 versus T1 using training-defined tertiles.",
  "- P for trend using training-defined tertile codes 1/2/3.",
  "- Per 20% increment of the training score range.",
  "- All four models use the same 21 Model 2 covariates and common test sample.",
  "- Cox ties = Efron; 95% confidence intervals.",
  "- Schoenfeld residual proportional-hazards diagnostics are exported.",
  "- Training-versus-test comparisons are descriptive only, not formal interaction tests.",
  "",
  "Figures:",
  "- Forest plot retains the binary test validation layout and typography.",
  "- Test RWDID distribution shows the frozen training tertile cutpoints.",
  "- Distribution figure is exported as vector PDF/SVG, 600-dpi LZW TIFF, and 300-dpi PNG preview.",
  "",
  "Important interpretation:",
  "- These are held-out test-set association estimates, not beta-development estimates.",
  "- Test tertiles may have unequal sample sizes because training cutpoints are fixed.",
  "- The test set must not be used to revise beta coefficients, score parameters, or training cutpoints.",
  "- If normalized beta weights have mixed signs, the composite score is not a convex weighted average and is not assumed to lie in [0,1].",
  "",
  "Core outputs:",
  "- test_association_results.csv",
  "- training_vs_test_association_comparison.csv",
  "- RWDID_continuous_test_forestplot.pdf",
  "- RWDID_continuous_test_distribution.pdf / .svg / _600dpi.tiff / _preview.png",
  "- test_score_distribution.csv",
  "- test_tertile_distribution.csv",
  "- test_continuous_component_score_distribution.csv",
  "- test_cox_ph_diagnostics.csv",
  "- test_analysis_QC.csv",
  "- RWDID_continuous_participant_scores_test.csv",
  "- test_score_all_participants.rds",
  "- test_analysis_data.rds",
  "- test_cox_models_and_frozen_parameters.rds",
  "- audit/frozen_beta_import_audit.csv",
  "- audit/frozen_continuous_scoring_parameter_audit.csv",
  "- audit/continuous_test_score_input_reconciliation.csv",
  "- audit/frozen_input_provenance.csv",
  "- audit/test_covariate_variation_audit.csv",
  "- audit/test_cox_model_warnings.csv"
)
writeLines(readme_lines, con = file.path(OUT_DIR, "README.txt"), useBytes = TRUE)

expected_output_files <- c(
  "audit/frozen_beta_import_audit.csv",
  "audit/frozen_continuous_scoring_parameter_audit.csv",
  "audit/continuous_test_score_input_reconciliation.csv",
  "audit/frozen_input_provenance.csv",
  "audit/test_covariate_variation_audit.csv",
  "audit/test_cox_model_warnings.csv",
  "test_continuous_component_score_distribution.csv",
  "RWDID_continuous_participant_scores_test.csv",
  "test_association_results.csv",
  "training_vs_test_association_comparison.csv",
  "test_tertile_distribution.csv",
  "RWDID_continuous_test_forestplot.pdf",
  "RWDID_continuous_test_distribution.pdf",
  "RWDID_continuous_test_distribution.svg",
  "RWDID_continuous_test_distribution_600dpi.tiff",
  "RWDID_continuous_test_distribution_preview.png",
  "test_score_distribution.csv",
  "test_cox_ph_diagnostics.csv",
  "test_score_all_participants.rds",
  "test_analysis_data.rds",
  "test_cox_models_and_frozen_parameters.rds",
  "README.txt"
)

numeric_parameter_cols <- c(
  "value1", "value2", "target_low", "target_high", "support_p1", "support_p99"
)
parameter_csv_rds_training_match <- all(vapply(
  numeric_parameter_cols,
  function(nm) {
    same_numeric_with_na(
      continuous_parameters[[nm]], spec_parameters[[nm]], PARAMETER_TOL
    ) &&
      same_numeric_with_na(
        continuous_parameters[[nm]],
        training_continuous_parameters[[nm]],
        PARAMETER_TOL
      )
  },
  logical(1)
)) && all(vapply(
  c("range_direction", "score_type"),
  function(nm) {
    identical(
      as.character(continuous_parameters[[nm]]),
      as.character(spec_parameters[[nm]])
    ) &&
      identical(
        as.character(continuous_parameters[[nm]]),
        as.character(training_continuous_parameters[[nm]])
      )
  },
  logical(1)
))

qc_checks <- c(
  "manifest_seed_matches_20261103",
  "manifest_training_fraction_matches_70_percent",
  "manifest_training_n_matches_76578",
  "manifest_test_n_matches_32819",
  "test_RDS_exactly_matches_manifest_test_IDs",
  "test_participants_excluded_from_training_IDs",
  "test_RDS_contains_only_test_rows",
  "test_outcome_time_and_status_are_valid",
  "frozen_continuous_parameters_contain_exactly_15_ordered_components",
  "continuous_parameter_CSV_RDS_and_training_copy_agree",
  "final_Step_04_1_2_specification_version_and_frozen_design_match",
  "Step_04_1_2_test_score_file_exactly_matches_manifest_test_IDs",
  "Step_04_1_2_test_score_file_contains_test_rows_only",
  "all_imported_test_intakes_match_frozen_test_RDS",
  "all_15_imported_test_scores_match_frozen_scoring_functions",
  "test_imported_component_count_matches_15_scores",
  "test_imported_total_and_mean_reconcile",
  "frozen_beta_file_contains_exactly_15_ordered_continuous_components",
  "all_15_frozen_beta_values_are_finite",
  "sum_of_frozen_beta_matches_frozen_scaling_parameter",
  "normalized_frozen_beta_weights_sum_to_one",
  "frozen_training_scaling_parameters_are_valid",
  "frozen_per20_increment_matches_20_percent_training_range",
  "all_15_test_component_scores_are_0_1_or_NA",
  "test_RWDID_only_calculated_for_complete_15_components",
  "convex_RWDID_is_within_0_1_bounds_when_applicable",
  "test_tertiles_use_frozen_training_cutpoints",
  "all_three_training_defined_test_tertiles_are_present",
  "all_three_test_tertiles_have_events",
  "all_21_Model2_covariates_have_test_sample_variation",
  "continuous_tertile_trend_and_per20_models_fitted",
  "all_four_models_use_the_same_test_association_cohort",
  "test_forestplot_exists",
  "test_RWDID_distribution_pdf_exists",
  "test_RWDID_distribution_svg_exists",
  "test_RWDID_distribution_600dpi_tiff_exists",
  "test_RWDID_distribution_preview_png_exists",
  "test_association_results_file_exists",
  "test_training_comparison_file_exists",
  "test_PH_diagnostics_file_exists",
  "test_analysis_RDS_exists",
  "test_model_RDS_exists",
  "all_core_validation_outputs_exist"
)

qc_status <- c(
  unique(split_manifest$split_seed) == EXPECTED_SPLIT_SEED,
  abs(unique(split_manifest$training_fraction) - EXPECTED_TRAIN_PROP) <= 1e-12,
  length(training_ids) == EXPECTED_TRAIN_N,
  length(test_ids) == EXPECTED_TEST_N,
  identical(test_ids_observed, test_ids),
  length(intersect(test_ids_observed, training_ids)) == 0L,
  all(as.character(test_data$analysis_split) == "test"),
  all(is.finite(test_data$depression_time)) &&
    all(test_data$depression_time > 0) &&
    all(test_data$depression_status %in% c(0, 1)),
  nrow(continuous_parameters) == 15L &&
    identical(as.character(continuous_parameters$food), FOOD_MAP$food),
  parameter_csv_rds_training_match,
  identical(as.character(continuous_spec$version), EXPECTED_CONTINUOUS_SPEC_VERSION) &&
    continuous_spec_training_derived,
  test_score_ids_match_manifest,
  test_score_file_all_rows_test,
  all(test_score_reconciliation$intake_exactly_reconciled),
  test_score_reconciliation_pass,
  test_component_count_reconciliation_pass,
  test_total_reconciliation_pass,
  nrow(beta_results) == 15L &&
    identical(as.character(beta_results$term), FOOD_MAP$model_var) &&
    identical(as.character(beta_results$food), FOOD_MAP$food),
  all(is.finite(beta_vector)) && !anyNA(beta_vector),
  abs(beta_sum_from_file - frozen_sum_beta) <=
    PARAMETER_TOL * max(1, abs(frozen_sum_beta)),
  abs(normalized_weights_sum - 1) <= 1e-8,
  all(is.finite(c(
    training_score_min, training_score_max, training_score_mean,
    training_score_sd, training_t1_upper, training_t2_upper,
    training_per20_increment
  ))) &&
    training_score_max > training_score_min &&
    training_score_sd > 0 &&
    training_t1_upper < training_t2_upper,
  abs(training_per20_increment - expected_per20) <=
    PARAMETER_TOL * max(1, abs(expected_per20)),
  all(vapply(
    FOOD_VARS,
    function(v) all(is.na(test_data[[v]]) |
                      (is.finite(test_data[[v]]) &
                         test_data[[v]] >= -NUMERICAL_TOL &
                         test_data[[v]] <= 1 + NUMERICAL_TOL)),
    logical(1)
  )),
  all(is.na(test_data$diet_score[!complete_15])) &&
    all(is.finite(test_data$diet_score[complete_15])),
  !weighted_score_is_convex || all(
    test_data$diet_score[complete_15] >= -NUMERICAL_TOL &
      test_data$diet_score[complete_15] <= 1 + NUMERICAL_TOL
  ),
  all(is.na(test_data$diet_score_tertile[!complete_15])) &&
    all(is.na(test_data$diet_score_tertile_num[!complete_15])) &&
    all(is.na(test_data$diet_score_20[!complete_15])) &&
    identical(levels(test_data$diet_score_tertile), c("T1", "T2", "T3")),
  all(c("T1", "T2", "T3") %in%
        as.character(unique(association_data$diet_score_tertile))),
  all(tertile_counts$events > 0L),
  all(covariate_variation$has_variation),
  length(list(fit_continuous, fit_tertile, fit_trend, fit_per20)) == 4L &&
    nrow(test_association_results) == 6L,
  all(vapply(
    list(fit_continuous, fit_tertile, fit_trend, fit_per20),
    function(x) {
      identical(as.integer(x$n), as.integer(nrow(association_data))) &&
        identical(as.integer(x$nevent), as.integer(n_test_events_association))
    },
    logical(1)
  )),
  file.exists(file.path(OUT_DIR, "RWDID_continuous_test_forestplot.pdf")),
  file.exists(file.path(OUT_DIR, "RWDID_continuous_test_distribution.pdf")),
  file.exists(file.path(OUT_DIR, "RWDID_continuous_test_distribution.svg")),
  file.exists(file.path(OUT_DIR, "RWDID_continuous_test_distribution_600dpi.tiff")),
  file.exists(file.path(OUT_DIR, "RWDID_continuous_test_distribution_preview.png")),
  file.exists(file.path(OUT_DIR, "test_association_results.csv")),
  file.exists(file.path(OUT_DIR, "training_vs_test_association_comparison.csv")),
  file.exists(file.path(OUT_DIR, "test_cox_ph_diagnostics.csv")),
  file.exists(file.path(OUT_DIR, "test_analysis_data.rds")),
  file.exists(file.path(OUT_DIR, "test_cox_models_and_frozen_parameters.rds")),
  all(file.exists(file.path(OUT_DIR, expected_output_files)))
)

qc_detail <- c(
  paste0("seed=", unique(split_manifest$split_seed)),
  paste0("training_fraction=", unique(split_manifest$training_fraction)),
  paste0("training_n=", length(training_ids)),
  paste0("test_n=", length(test_ids)),
  paste0("test_RDS_n=", nrow(test_data),
         "; exact manifest ID match=", identical(test_ids_observed, test_ids)),
  paste0("training/test ID overlap=", length(intersect(test_ids_observed, training_ids))),
  "All rows in the working test dataset are labeled test",
  paste0("test_events_all=", n_test_events_all,
         "; valid time/status rows=", nrow(test_data)),
  paste0("continuous parameter rows=", nrow(continuous_parameters),
         "; ordered components=", paste(continuous_parameters$food, collapse = ",")),
  "CSV, frozen RDS specification, and Step_04_2_3 training parameter copy agree",
  paste0(
    "continuous specification version=", continuous_spec$version,
    "; no_beta_weighting=", continuous_spec$no_beta_weighting,
    "; test_outcomes_used_to_define_score=",
    continuous_spec$test_outcomes_used_to_define_score
  ),
  paste0(
    "Step_04_1_2 test-score rows=", nrow(test_continuous_score_data),
    "; exact manifest ID match=", test_score_ids_match_manifest
  ),
  paste0("all Step_04_1_2 test-score rows labelled test=", test_score_file_all_rows_test),
  "All 15 intake columns exactly match the frozen test RDS",
  paste0(
    "15/15 component scoring functions reconciled; pass=",
    test_score_reconciliation_pass
  ),
  paste0(
    "n_components_observed reconciled=",
    test_component_count_reconciliation_pass
  ),
  paste0(
    "0-15 total and 0-1 mean reconciled=",
    test_total_reconciliation_pass
  ),
  paste0("frozen continuous beta coefficients=", nrow(beta_results),
         "; term suffix=_cont"),
  paste0("beta range=", format(min(beta_vector), digits = 8), "/",
         format(max(beta_vector), digits = 8)),
  paste0("sum_beta=", format(frozen_sum_beta, digits = 12)),
  paste0("normalized beta weights sum=", format(normalized_weights_sum, digits = 12)),
  paste0("training score min/max=", format(training_score_min, digits = 8), "/",
         format(training_score_max, digits = 8),
         "; mean/SD=", format(training_score_mean, digits = 8), "/",
         format(training_score_sd, digits = 8)),
  paste0("frozen per20 increment=", format(training_per20_increment, digits = 12)),
  paste0("test continuous component scores: complete15=", sum(complete_15),
         "; incomplete15=", sum(!complete_15)),
  "Only complete 15-component test scores receive beta-weighted RWDID",
  if (weighted_score_is_convex) {
    "Normalized beta weights are non-negative; test RWDID is checked against [0,1]."
  } else {
    "Mixed-sign normalized beta weights; no theoretical [0,1] bound is imposed on composite RWDID."
  },
  "Training tertile cutpoints and training per20 scaling applied unchanged",
  paste0("test tertile N=", paste(tertile_counts$total, collapse = "/")),
  paste0("test tertile events=", paste(tertile_counts$events, collapse = "/")),
  paste0("non-constant Model 2 covariates=", sum(covariate_variation$has_variation), "/", length(COVARS)),
  "Four prespecified continuous RWDID association specifications were fitted",
  paste0("common test association N=", nrow(association_data),
         "; events=", n_test_events_association,
         "; all four models share the same N and event count"),
  "RWDID_continuous_test_forestplot.pdf",
  "RWDID_continuous_test_distribution.pdf",
  "RWDID_continuous_test_distribution.svg",
  "RWDID_continuous_test_distribution_600dpi.tiff",
  "RWDID_continuous_test_distribution_preview.png",
  "test_association_results.csv",
  "training_vs_test_association_comparison.csv (descriptive only)",
  "test_cox_ph_diagnostics.csv",
  "test_analysis_data.rds",
  "test_cox_models_and_frozen_parameters.rds",
  paste0(
    "existing core outputs=",
    sum(file.exists(file.path(OUT_DIR, expected_output_files))), "/",
    length(expected_output_files)
  )
)

if (length(qc_checks) != length(qc_status) ||
    length(qc_checks) != length(qc_detail)) {
  stop_now("Internal QC table construction error: check/status/detail lengths differ.")
}

final_qc <- tibble::tibble(
  check = qc_checks,
  status = as.logical(qc_status),
  detail = qc_detail
)
write_csv_utf8(final_qc, file.path(OUT_DIR, "test_analysis_QC.csv"))



if (any(!final_qc$status)) {
  print(final_qc %>% dplyr::filter(!status))
  stop_now(
    "STOP: One or more final Step_04_2_4 continuous test-set QC checks failed. ",
    "Inspect test_analysis_QC.csv; do not interpret the run as finalized."
  )
}

message("\n[8/8] Final summary ...")
cat("\n============================================================\n")
cat("STEP_04_2_4 CONTINUOUS HELD-OUT TEST-SET VALIDATION COMPLETED\n")
cat("Frozen test cohort N: ", nrow(test_data), "\n", sep = "")
cat("Test events (all): ", n_test_events_all, "\n", sep = "")
cat("Complete 15-component continuous scores: ", sum(complete_15), "\n", sep = "")
cat("Test association N: ", nrow(association_data), "\n", sep = "")
cat("Test association events: ", n_test_events_association, "\n", sep = "")
cat("Frozen continuous beta sum: ", format(frozen_sum_beta, digits = 12), "\n", sep = "")
cat("Beta sign pattern: ", beta_sign_pattern, "\n", sep = "")
cat("Normalized beta weights sum: ", format(normalized_weights_sum, digits = 12), "\n", sep = "")
cat("Convex weighted score: ", weighted_score_is_convex, "\n", sep = "")
cat(
  "Frozen training tertile cutpoints: ",
  format(training_t1_upper, digits = 8), " / ",
  format(training_t2_upper, digits = 8), "\n",
  sep = ""
)
cat("Test tertile N: ", paste(tertile_counts$total, collapse = " / "), "\n", sep = "")
cat("Test tertile events: ", paste(tertile_counts$events, collapse = " / "), "\n", sep = "")
cat("Training-versus-test comparison: CREATED (descriptive only)\n")
cat("RWDID distribution figure: PDF / SVG / 600-dpi TIFF / 300-dpi PNG\n")
cat("QC: ", file.path(OUT_DIR, "test_analysis_QC.csv"), "\n", sep = "")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("============================================================\n")

# =============================================================================
# ADD-ON: CONTINUOUS BETA-WEIGHTED RWDID HELD-OUT TEST RCS VALIDATION
#
# This block is appended after all existing Step_04_2_4 outputs. It imports
# the three RCS knots and training-median reference exported by Step_04_2_3.
# The held-out test cohort estimates only the validation association curve;
# knots and the HR=1 reference are not re-estimated in the test cohort.
# Publication-ready test and pooled Table 1 outputs are generated below.
# =============================================================================

message("\n[ADDED RCS] Fitting the continuous beta-weighted RWDID held-out test RCS model ...")

if (!requireNamespace("rms", quietly = TRUE)) {
  stop_now("Package 'rms' is required for the additional continuous RWDID test RCS analysis.")
}

RCS_KNOTS_FILE <- file.path(
  TRAINING_OUTPUT_DIR,
  "RWDID_RCS_knots_training.csv"
)
if (!file.exists(RCS_KNOTS_FILE)) {
  stop_now(
    "Frozen training RCS knots are missing: ", RCS_KNOTS_FILE,
    ". Run the updated Step_04_2_3 continuous training script first."
  )
}

frozen_rcs_knots_table <- utils::read.csv(
  RCS_KNOTS_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
required_knot_cols <- c(
  "knot_order", "knot_value", "reference_value_training"
)
if (!all(required_knot_cols %in% names(frozen_rcs_knots_table)) ||
    nrow(frozen_rcs_knots_table) != 3L ||
    anyDuplicated(frozen_rcs_knots_table$knot_order) > 0L) {
  stop_now("The frozen continuous training RCS knot file has an unexpected structure.")
}
frozen_rcs_knots_table <- frozen_rcs_knots_table %>%
  dplyr::arrange(knot_order)
if (!identical(as.integer(frozen_rcs_knots_table$knot_order), 1:3)) {
  stop_now("The frozen continuous training RCS knot order must be exactly 1, 2, 3.")
}

frozen_rcs_knots <- as.numeric(frozen_rcs_knots_table$knot_value)
frozen_rcs_reference <- unique(
  as.numeric(frozen_rcs_knots_table$reference_value_training)
)
if (length(frozen_rcs_reference) != 1L ||
    !is.finite(frozen_rcs_reference) ||
    length(frozen_rcs_knots) != 3L ||
    any(!is.finite(frozen_rcs_knots)) ||
    is.unsorted(frozen_rcs_knots, strictly = TRUE)) {
  stop_now("The frozen continuous training RCS knots/reference are invalid.")
}

fit_continuous_rwdid_rcs_addon <- function(data, knots, reference_value,
                                           cohort_label, file_prefix) {
  required_rcs_cols <- c(
    "depression_time", "depression_status", "diet_score", COVARS
  )
  missing_rcs_cols <- setdiff(required_rcs_cols, names(data))
  if (!is.data.frame(data) || length(missing_rcs_cols) > 0L) {
    stop_now(
      "Test RCS input data are missing required variables: ",
      paste(missing_rcs_cols, collapse = ", ")
    )
  }
  if (nrow(data) < 100L ||
      sum(data$depression_status == 1, na.rm = TRUE) < 20L) {
    stop_now("Insufficient observations/events for the additional continuous RWDID test RCS model.")
  }
  if (!is.numeric(data$diet_score) ||
      any(!is.finite(data$diet_score)) ||
      length(unique(data$diet_score)) < 4L) {
    stop_now("The held-out test continuous RWDID values are not suitable for RCS validation.")
  }
  if (length(reference_value) != 1L ||
      !is.finite(reference_value) ||
      length(knots) != 3L ||
      any(!is.finite(knots)) ||
      is.unsorted(knots, strictly = TRUE)) {
    stop_now("Invalid frozen training RCS knots/reference supplied to the test model.")
  }

  # Build datadist only from variables actually used in this RCS model.
  # The training median is retained as the common HR=1 reference in both cohorts.
  rcs_datadist_vars <- unique(c("diet_score", COVARS))
  ddist_data <- data[, rcs_datadist_vars, drop = FALSE]
  ddist <- rms::datadist(ddist_data)

  if (!"diet_score" %in% colnames(ddist$limits)) {
    stop_now("rms::datadist did not retain the held-out test RWDID variable.")
  }
  ddist$limits["Adjust to", "diet_score"] <- reference_value

  # rms::Design() resolves options(datadist = "<object name>") from an
  # environment on the search path. Register a temporary object in .GlobalEnv
  # and restore the prior option/object on exit.
  datadist_object_name <- ".continuous_rwdid_rcs_datadist_addon"
  had_previous_datadist_object <- exists(
    datadist_object_name, envir = .GlobalEnv, inherits = FALSE
  )
  if (had_previous_datadist_object) {
    previous_datadist_object <- get(
      datadist_object_name, envir = .GlobalEnv, inherits = FALSE
    )
  }

  assign(datadist_object_name, ddist, envir = .GlobalEnv)
  previous_datadist_option <- options(datadist = datadist_object_name)

  on.exit({
    options(previous_datadist_option)
    if (had_previous_datadist_object) {
      assign(
        datadist_object_name, previous_datadist_object,
        envir = .GlobalEnv
      )
    } else if (exists(
      datadist_object_name, envir = .GlobalEnv, inherits = FALSE
    )) {
      rm(list = datadist_object_name, envir = .GlobalEnv)
    }
  }, add = TRUE)

  knots_text <- paste(
    format(knots, digits = 17, scientific = FALSE, trim = TRUE),
    collapse = ", "
  )
  rcs_formula <- stats::as.formula(
    paste0(
      "survival::Surv(depression_time, depression_status == 1) ~ ",
      "rms::rcs(diet_score, c(", knots_text, ")) + ",
      paste(COVARS, collapse = " + ")
    )
  )

  fit <- rms::cph(
    rcs_formula,
    data = data,
    x = TRUE,
    y = TRUE
  )

  anova_tab <- as.data.frame(stats::anova(fit))
  anova_rows <- trimws(rownames(anova_tab))
  p_col <- names(anova_tab)[tolower(names(anova_tab)) == "p"]
  if (length(p_col) != 1L) {
    p_col <- grep("p", names(anova_tab), ignore.case = TRUE, value = TRUE)[1]
  }
  if (length(p_col) != 1L || is.na(p_col) || !nzchar(p_col)) {
    stop_now("Could not identify the P-value column in the continuous test RWDID rms ANOVA table.")
  }

  overall_idx <- which(anova_rows == "diet_score")
  if (!length(overall_idx)) {
    overall_idx <- which(
      grepl("diet_score", anova_rows, fixed = TRUE) &
        !grepl("Nonlinear", anova_rows, ignore.case = TRUE)
    )
  }
  nonlinear_idx <- which(grepl("Nonlinear", anova_rows, ignore.case = TRUE))
  if (!length(overall_idx)) {
    stop_now("Could not identify the overall continuous test RWDID term in the rms ANOVA table.")
  }

  p_overall <- as.numeric(anova_tab[overall_idx[1], p_col])
  p_nonlinear <- if (length(nonlinear_idx)) {
    as.numeric(anova_tab[nonlinear_idx[1], p_col])
  } else {
    NA_real_
  }

  pred <- as.data.frame(
    rms::Predict(
      fit,
      diet_score,
      fun = exp,
      type = "predictions",
      ref.zero = TRUE
    )
  )
  required_prediction_cols <- c("diet_score", "yhat", "lower", "upper")
  if (!all(required_prediction_cols %in% names(pred)) ||
      nrow(pred) < 10L ||
      any(!is.finite(pred$yhat)) ||
      any(!is.finite(pred$lower)) ||
      any(!is.finite(pred$upper))) {
    stop_now("The continuous test RWDID RCS prediction table is incomplete or non-finite.")
  }

  pred$cohort <- cohort_label
  write_csv_utf8(
    pred,
    paste0(file_prefix, "_curve_data.csv")
  )

  x_range <- range(pred$diet_score, na.rm = TRUE)
  y_upper <- max(pred$upper, na.rm = TRUE)
  y_lower <- min(pred$lower, na.rm = TRUE)
  x_annotate <- x_range[1] + 0.025 * diff(x_range)
  y_annotate <- y_upper * 1.13
  p_label <- paste0(
    "P for overall ", fmt_p(p_overall),
    "\nP for non-linear ", fmt_p(p_nonlinear)
  )

  friendly_colours <- cols4all::c4a("friendly13")
  rcs_plot <- ggplot2::ggplot(
    pred,
    ggplot2::aes(x = diet_score, y = yhat)
  ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = lower, ymax = upper),
      alpha = 0.10,
      fill = friendly_colours[1]
    ) +
    ggplot2::geom_line(
      linewidth = 1,
      alpha = 0.70,
      colour = friendly_colours[1]
    ) +
    ggplot2::geom_hline(
      yintercept = 1,
      linetype = 2,
      linewidth = 0.5,
      colour = friendly_colours[2],
      alpha = 0.50
    ) +
    ggplot2::annotate(
      "text",
      x = x_annotate,
      y = y_annotate,
      label = p_label,
      hjust = 0,
      vjust = 1,
      size = 8,
      fontface = "bold"
    ) +
    ggplot2::scale_x_continuous(name = "Continuous beta-weighted RWDID") +
    ggplot2::scale_y_continuous(
      name = "Hazard ratio (95% CI)",
      expand = ggplot2::expansion(mult = c(0.03, 0.18))
    ) +
    ggplot2::coord_cartesian(
      ylim = c(max(0, y_lower * 0.90), y_annotate * 1.03)
    ) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      axis.text = ggplot2::element_text(
        colour = "black", size = 25, face = "bold"
      ),
      axis.title = ggplot2::element_text(
        colour = "black", size = 25, face = "bold"
      ),
      plot.title = ggplot2::element_text(
        hjust = 0.5, face = "bold", size = 25
      ),
      axis.title.x = ggplot2::element_text(
        colour = "black", size = 25, face = "bold"
      ),
      axis.title.y = ggplot2::element_text(
        colour = "black", size = 25, face = "bold"
      )
    ) +
    ggplot2::ggtitle(cohort_label)

  ggplot2::ggsave(
    filename = paste0(file_prefix, ".pdf"),
    plot = rcs_plot,
    width = 10,
    height = 6,
    device = "pdf"
  )
  ggplot2::ggsave(
    filename = paste0(file_prefix, "_600dpi.png"),
    plot = rcs_plot,
    width = 10,
    height = 6,
    dpi = 600,
    bg = "white"
  )

  model_summary <- tibble::tibble(
    cohort = cohort_label,
    n = nrow(data),
    events = sum(data$depression_status == 1, na.rm = TRUE),
    reference_value_training_median = reference_value,
    knot_1_training = knots[1],
    knot_2_training = knots[2],
    knot_3_training = knots[3],
    p_overall = p_overall,
    p_nonlinear = p_nonlinear
  )
  write_csv_utf8(
    model_summary,
    paste0(file_prefix, "_model_summary.csv")
  )

  list(
    fit = fit,
    prediction = pred,
    plot = rcs_plot,
    knots = knots,
    reference_value = reference_value,
    summary = model_summary
  )
}

rcs_test_addon <- fit_continuous_rwdid_rcs_addon(
  data = association_data,
  knots = frozen_rcs_knots,
  reference_value = frozen_rcs_reference,
  cohort_label = "UK Biobank - Held-out test cohort",
  file_prefix = file.path(PLOT_DIR, "RWDID_RCS_test")
)
saveRDS(
  rcs_test_addon$fit,
  file.path(OUT_DIR, "RWDID_RCS_test_model.rds")
)

rcs_test_qc <- tibble::tibble(
  check = c(
    "test_RCS_fit_is_rms_cph",
    "test_RCS_uses_exact_training_knots",
    "test_RCS_uses_exact_training_reference",
    "test_RCS_has_finite_three_knots",
    "test_RCS_curve_data_exists",
    "test_RCS_pdf_exists",
    "test_RCS_600dpi_png_exists",
    "test_RCS_model_summary_exists",
    "test_RCS_model_rds_exists"
  ),
  status = c(
    inherits(rcs_test_addon$fit, "cph"),
    isTRUE(all.equal(
      as.numeric(rcs_test_addon$knots),
      as.numeric(frozen_rcs_knots),
      tolerance = NUMERICAL_TOL
    )),
    isTRUE(all.equal(
      as.numeric(rcs_test_addon$reference_value),
      as.numeric(frozen_rcs_reference),
      tolerance = NUMERICAL_TOL
    )),
    length(frozen_rcs_knots) == 3L &&
      all(is.finite(frozen_rcs_knots)) &&
      !is.unsorted(frozen_rcs_knots, strictly = TRUE),
    file.exists(file.path(PLOT_DIR, "RWDID_RCS_test_curve_data.csv")),
    file.exists(file.path(PLOT_DIR, "RWDID_RCS_test.pdf")),
    file.exists(file.path(PLOT_DIR, "RWDID_RCS_test_600dpi.png")),
    file.exists(file.path(PLOT_DIR, "RWDID_RCS_test_model_summary.csv")),
    file.exists(file.path(OUT_DIR, "RWDID_RCS_test_model.rds"))
  ),
  detail = c(
    "Held-out test RCS model fitted with rms::cph",
    paste0("test model knots=", paste(format(rcs_test_addon$knots, digits = 12), collapse = " / ")),
    paste0("common training reference=", format(frozen_rcs_reference, digits = 12)),
    "Exactly three finite, strictly increasing training-derived knots were used",
    "Test RCS prediction data exported",
    "Test RCS PDF exported",
    "Test RCS PNG exported at 600 dpi",
    "Test RCS model summary exported",
    "Test RCS model object saved"
  )
)
write_csv_utf8(
  rcs_test_qc,
  file.path(OUT_DIR, "RWDID_RCS_test_QC.csv")
)
if (any(!rcs_test_qc$status)) {
  print(rcs_test_qc %>% dplyr::filter(!status))
  stop_now("The additional continuous RWDID held-out test RCS QC did not pass.")
}

cat("\n============================================================\n")
cat("CONTINUOUS BETA-WEIGHTED RWDID HELD-OUT TEST RCS ADD-ON COMPLETED\n")
cat("Test RCS N: ", nrow(association_data), "\n", sep = "")
cat("Test RCS events: ",
    sum(association_data$depression_status == 1, na.rm = TRUE), "\n", sep = "")
cat("Frozen training reference: ",
    format(frozen_rcs_reference, digits = 12), "\n", sep = "")
cat("Frozen training knots: ",
    paste(format(frozen_rcs_knots, digits = 12), collapse = " / "),
    "\n", sep = "")
cat("Test RCS PDF: ",
    file.path(PLOT_DIR, "RWDID_RCS_test.pdf"), "\n", sep = "")
cat("Test RCS 600-dpi PNG: ",
    file.path(PLOT_DIR, "RWDID_RCS_test_600dpi.png"), "\n", sep = "")
cat("Test RCS QC: ",
    file.path(OUT_DIR, "RWDID_RCS_test_QC.csv"), "\n", sep = "")
cat("============================================================\n")

# =============================================================================
# ADD-ON: PUBLICATION-READY TABLE 1 BY CONTINUOUS RWDID TERTILES
#
# Outputs:
#   1) Held-out test-cohort Table 1.
#   2) Pooled full 70/30-cohort Table 1.
#
# Both tables use the training-derived tertile cutpoints without recalculation.
# The pooled table combines the saved Step_04_2_3 training association sample
# and this held-out test association sample, after checking participant IDs.
# =============================================================================

message("\n[ADDED TABLE 1] Creating continuous RWDID test and pooled Table 1 ...")

if (!requireNamespace("gtsummary", quietly = TRUE) ||
    !requireNamespace("flextable", quietly = TRUE)) {
  stop_now(
    "Packages 'gtsummary' and 'flextable' are required for the continuous ",
    "RWDID publication-ready Table 1."
  )
}

TRAIN_ANALYSIS_RDS <- file.path(
  TRAINING_OUTPUT_DIR, "diet_score_analysis_data.rds"
)
if (!file.exists(TRAIN_ANALYSIS_RDS)) {
  stop_now(
    "The saved continuous training analysis dataset is required for the ",
    "pooled Table 1: ", TRAIN_ANALYSIS_RDS,
    ". Run the updated Step_04_2_3 training script first."
  )
}

training_table_source <- readRDS(TRAIN_ANALYSIS_RDS)
if (!is.data.frame(training_table_source)) {
  stop_now("The saved continuous training analysis RDS is not a data.frame.")
}

# Reconcile both training and test tertile labels against the two frozen
# training cutpoints imported from Step_04_2_3. This is a validation only:
# neither cohort's tertiles are recalculated from its own distribution.
observed_table1_train_tertile <- as.character(
  training_table_source$diet_score_tertile
)
training_table1_labels_valid <- !anyNA(observed_table1_train_tertile) &&
  all(observed_table1_train_tertile %in% c("T1", "T2", "T3")) &&
  all(c("T1", "T2", "T3") %in% unique(observed_table1_train_tertile))

# Reconcile the saved training tertiles to the imported cutpoints away from
# the exact cutpoint ties. This avoids false failures from CSV decimal
# serialization at observations exactly equal to a quantile boundary.
training_table1_scores <- as.numeric(training_table_source$diet_score)
training_cutpoint_tolerance <- max(
  1e-10,
  1e-10 * max(1, abs(training_t1_upper), abs(training_t2_upper))
)
training_nonboundary <- is.finite(training_table1_scores) &
  abs(training_table1_scores - training_t1_upper) > training_cutpoint_tolerance &
  abs(training_table1_scores - training_t2_upper) > training_cutpoint_tolerance
expected_table1_train_tertile_nonboundary <- as.character(cut(
  training_table1_scores[training_nonboundary],
  breaks = c(-Inf, training_t1_upper, training_t2_upper, Inf),
  include.lowest = TRUE,
  right = TRUE,
  labels = c("T1", "T2", "T3")
))
training_table1_tertile_consistent <- training_table1_labels_valid &&
  identical(
    expected_table1_train_tertile_nonboundary,
    observed_table1_train_tertile[training_nonboundary]
  )

expected_table1_test_tertile <- as.character(cut(
  association_data$diet_score,
  breaks = c(-Inf, training_t1_upper, training_t2_upper, Inf),
  include.lowest = TRUE,
  right = TRUE,
  labels = c("T1", "T2", "T3")
))
observed_table1_test_tertile <- as.character(
  association_data$diet_score_tertile
)
test_table1_tertile_consistent <- identical(
  expected_table1_test_tertile,
  observed_table1_test_tertile
)

if (!training_table1_tertile_consistent) {
  stop_now(
    "Saved training RDS tertile labels are invalid or inconsistent with ",
    "the frozen training cutpoints away from exact cutpoint ties."
  )
}
if (!test_table1_tertile_consistent) {
  stop_now(
    "Held-out test Table 1 tertile labels do not match the frozen training ",
    "cutpoints. The test cohort must not calculate its own tertiles."
  )
}

make_continuous_rwdid_publication_table1 <- function(data, output_prefix, cohort_note) {
  table1_vars <- c(
    "age_food", "follow_up_years", "sex", "ethnicity",
    "education_attainment", "career", "twnsend", "smoking_status",
    "drink_status", "bmi_group", "household_income",
    "physical_activity_proup", "sedentary_group", "energy_intake",
    "central_obesity", "triglycerides", "hdl_cholesterol",
    "hypertension_status_final", "t2diabetes_status_final",
    "dyslipidemia_status_final", "cvd_status_final",
    "all_cancer_status_final"
  )
  continuous_vars <- c(
    "age_food", "follow_up_years", "education_attainment",
    "twnsend", "energy_intake"
  )
  binary_vars <- c(
    "central_obesity", "triglycerides", "hdl_cholesterol",
    "hypertension_status_final", "t2diabetes_status_final",
    "dyslipidemia_status_final", "cvd_status_final",
    "all_cancer_status_final"
  )

  required <- c(
    ID_COL, "depression_time", "diet_score", "diet_score_tertile",
    table1_vars[table1_vars != "follow_up_years"]
  )
  missing <- setdiff(required, names(data))
  if (length(missing)) {
    stop_now(
      "Table 1 source data are missing variables: ",
      paste(missing, collapse = ", ")
    )
  }

  table_data <- as.data.frame(data)
  if (anyNA(table_data[[ID_COL]]) ||
      any(!nzchar(trimws(as.character(table_data[[ID_COL]]))))) {
    stop_now("Table 1 source data contain missing participant IDs.")
  }
  if (anyDuplicated(as.character(table_data[[ID_COL]])) > 0L) {
    stop_now("Duplicate participant IDs were found in a Table 1 source cohort.")
  }
  table_data$follow_up_years <- as.numeric(table_data$depression_time) / 365.25
  if (any(!is.finite(table_data$follow_up_years)) ||
      any(table_data$follow_up_years <= 0)) {
    stop_now("Derived follow-up years contain invalid values.")
  }

  table_data$diet_score_tertile <- factor(
    as.character(table_data$diet_score_tertile),
    levels = c("T1", "T2", "T3")
  )
  if (anyNA(table_data$diet_score_tertile)) {
    stop_now("Table 1 contains missing or invalid training-defined RWDID tertiles.")
  }

  order_factor <- function(x, preferred_levels) {
    z <- trimws(as.character(x))
    observed <- unique(z[!is.na(z) & nzchar(z)])
    factor(
      z,
      levels = c(
        preferred_levels[preferred_levels %in% observed],
        setdiff(observed, preferred_levels)
      )
    )
  }

  table_data$sex <- order_factor(
    table_data$sex, c("Male", "Female")
  )
  table_data$ethnicity <- order_factor(
    table_data$ethnicity, c("Non-white", "White")
  )
  table_data$career <- order_factor(
    table_data$career, c("Employed", "Retired/other")
  )
  table_data$smoking_status <- order_factor(
    table_data$smoking_status, c("Current", "Never", "Previous")
  )
  table_data$drink_status <- order_factor(
    table_data$drink_status, c("Current", "Never", "Previous")
  )

  bmi_values <- trimws(as.character(table_data$bmi_group))
  bmi_values[bmi_values == "Obese (>=30)"] <- "Obese (≥30)"
  table_data$bmi_group <- order_factor(
    bmi_values,
    c(
      "Underweight (<18.5)",
      "Normal weight (18.5 to <25)",
      "Overweight (25 to <30)",
      "Obese (≥30)"
    )
  )
  table_data$household_income <- order_factor(
    table_data$household_income, c("Low", "Middle", "High")
  )
  table_data$physical_activity_proup <- order_factor(
    table_data$physical_activity_proup,
    c("High physical activity", "Low physical activity")
  )
  table_data$sedentary_group <- order_factor(
    table_data$sedentary_group, c("Not sedentary", "Sedentary")
  )

  normalize_binary <- function(x) {
    z <- trimws(as.character(x))
    z_lower <- tolower(z)
    map <- c(
      "0" = "No", "0.0" = "No", "1" = "Yes", "1.0" = "Yes",
      "no" = "No", "yes" = "Yes",
      "false" = "No", "true" = "Yes"
    )
    observed <- unique(z_lower[!is.na(z_lower) & nzchar(z_lower)])
    if (all(observed %in% names(map))) {
      factor(unname(map[z_lower]), levels = c("No", "Yes"))
    } else {
      factor(z, levels = unique(z[!is.na(z)]))
    }
  }
  for (v in binary_vars) {
    table_data[[v]] <- normalize_binary(table_data[[v]])
  }

  for (v in continuous_vars) {
    original <- table_data[[v]]
    converted <- suppressWarnings(as.numeric(as.character(original)))
    if (any(!is.na(original) & is.na(converted))) {
      stop_now("A Table 1 continuous variable is not numeric: ", v)
    }
    table_data[[v]] <- converted
  }

  dichotomous_vars <- binary_vars[vapply(
    binary_vars,
    function(v) {
      observed <- unique(as.character(table_data[[v]][!is.na(table_data[[v]])]))
      length(observed) > 0L && all(observed %in% c("No", "Yes"))
    },
    logical(1)
  )]

  type_spec <- c(
    list(
      c(
        age_food, follow_up_years, education_attainment,
        twnsend, energy_intake
      ) ~ "continuous"
    ),
    lapply(
      dichotomous_vars,
      function(v) stats::as.formula(paste0(v, " ~ 'dichotomous'"))
    )
  )
  value_spec <- lapply(
    dichotomous_vars,
    function(v) stats::as.formula(paste0(v, " ~ 'Yes'"))
  )

  table1_labels <- list(
    age_food ~ "Age, year, median (IQR)",
    follow_up_years ~ "Follow-up, years, median (IQR)",
    sex ~ "Sex, no. (%)",
    ethnicity ~ "Ethnicity, no. (%)",
    education_attainment ~ "Education attainment, mean (SD)",
    career ~ "Employment status, no. (%)",
    twnsend ~ "Townsend deprivation index, mean (SD)",
    smoking_status ~ "Smoking status, no. (%)",
    drink_status ~ "Drinking status, no. (%)",
    bmi_group ~ "BMI category (kg/m2), no. (%)",
    household_income ~ "Family income, no. (%)",
    physical_activity_proup ~ "Physical activity, no. (%)",
    sedentary_group ~ "Sedentary behavior, no. (%)",
    energy_intake ~ "Energy intake, KJ/day, mean (SD)",
    central_obesity ~ "Central obesity, no. (%)",
    triglycerides ~ "High triglycerides, no. (%)",
    hdl_cholesterol ~ "Low HDL, no. (%)",
    hypertension_status_final ~ "Hypertension, no. (%)",
    t2diabetes_status_final ~ "Diabetes, no. (%)",
    dyslipidemia_status_final ~ "Dyslipidemia, no. (%)",
    cvd_status_final ~ "CVD, no. (%)",
    all_cancer_status_final ~ "Cancer, no. (%)"
  )

  tbl <- gtsummary::tbl_summary(
    data = table_data,
    by = all_of("diet_score_tertile"),
    include = all_of(table1_vars),
    label = table1_labels,
    type = type_spec,
    value = value_spec,
    statistic = list(
      age_food ~ "{median} ({p25}, {p75})",
      follow_up_years ~ "{median} ({p25}, {p75})",
      education_attainment ~ "{mean} ({sd})",
      twnsend ~ "{mean} ({sd})",
      energy_intake ~ "{mean} ({sd})",
      gtsummary::all_categorical() ~ "{n} ({p}%)",
      gtsummary::all_dichotomous() ~ "{n} ({p}%)"
    ),
    digits = list(
      age_food ~ 0,
      follow_up_years ~ 2,
      education_attainment ~ 2,
      twnsend ~ 2,
      energy_intake ~ 0,
      gtsummary::all_categorical() ~ c(0, 1),
      gtsummary::all_dichotomous() ~ c(0, 1)
    ),
    missing = "no"
  ) %>%
    gtsummary::add_overall(last = FALSE)

  group_n <- table_data %>%
    dplyr::count(diet_score_tertile, .drop = FALSE)
  if (nrow(group_n) != 3L || any(group_n$n <= 0L)) {
    stop_now("The continuous RWDID publication Table 1 requires non-empty T1, T2, and T3 groups.")
  }

  tb <- as.data.frame(tbl$table_body)
  if (!all(c("variable", "row_type", "label") %in% names(tb))) {
    stop_now("Unexpected gtsummary table_body structure.")
  }
  stat_cols <- grep("^stat_[0-9]+$", names(tb), value = TRUE)
  if (!identical(stat_cols, c("stat_0", "stat_1", "stat_2", "stat_3"))) {
    stop_now(
      "Expected Total plus three RWDID tertile columns in Table 1; found: ",
      paste(stat_cols, collapse = ", ")
    )
  }

  tb$variable <- as.character(tb$variable)
  tb$row_type <- as.character(tb$row_type)
  tb$label <- as.character(tb$label)
  for (v in stat_cols) tb[[v]] <- as.character(tb[[v]])

  insert_section_row <- function(x, before_variable, section_label) {
    idx <- which(x$variable == before_variable)[1]
    if (is.na(idx)) {
      stop_now("Could not insert Table 1 section header before ", before_variable)
    }
    new_row <- x[NA_integer_, , drop = FALSE]
    new_row$variable <- paste0(".section_", make.names(section_label))
    new_row$row_type <- "label"
    new_row$label <- section_label
    for (v in stat_cols) new_row[[v]] <- ""
    dplyr::bind_rows(
      x[seq_len(idx - 1L), , drop = FALSE],
      new_row,
      x[seq.int(idx, nrow(x)), , drop = FALSE]
    )
  }

  tb <- insert_section_row(
    tb, "central_obesity", "Metabolic syndrome"
  )
  tb <- insert_section_row(
    tb, "dyslipidemia_status_final", "Other diseases"
  )

  table_export <- tb %>%
    dplyr::select(
      Characteristic = label,
      dplyr::all_of(stat_cols)
    )

  fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
  total_label <- paste0("Total (n = ", fmt_n(nrow(table_data)), ")")
  t1_label <- paste0("T1 (n = ", fmt_n(group_n$n[group_n$diet_score_tertile == "T1"]), ")")
  t2_label <- paste0("T2 (n = ", fmt_n(group_n$n[group_n$diet_score_tertile == "T2"]), ")")
  t3_label <- paste0("T3 (n = ", fmt_n(group_n$n[group_n$diet_score_tertile == "T3"]), ")")

  ft <- flextable::flextable(table_export)
  ft <- flextable::set_header_labels(
    ft,
    Characteristic = "Characteristic",
    stat_0 = total_label,
    stat_1 = t1_label,
    stat_2 = t2_label,
    stat_3 = t3_label
  )
  ft <- flextable::add_header_row(
    ft,
    values = c("Characteristic", total_label, "RWDID"),
    colwidths = c(1, 1, 3),
    top = TRUE
  )
  ft <- flextable::merge_v(
    ft,
    j = c("Characteristic", "stat_0"),
    part = "header"
  )
  section_rows <- which(
    table_export$Characteristic %in% c("Metabolic syndrome", "Other diseases")
  )
  ft <- flextable::theme_booktabs(ft)
  ft <- flextable::font(ft, fontname = "Times New Roman", part = "all")
  ft <- flextable::fontsize(ft, size = 8.5, part = "all")
  ft <- flextable::bold(ft, part = "header", bold = TRUE)
  if (length(section_rows)) {
    ft <- flextable::bold(
      ft, i = section_rows, j = "Characteristic",
      bold = TRUE, part = "body"
    )
    ft <- flextable::bg(
      ft, i = section_rows, bg = "#F2F2F2", part = "body"
    )
  }
  ft <- flextable::align(ft, j = "Characteristic", align = "left", part = "all")
  ft <- flextable::align(ft, j = stat_cols, align = "center", part = "all")
  ft <- flextable::valign(ft, valign = "center", part = "all")
  ft <- flextable::padding(ft, padding = 2, part = "all")
  ft <- flextable::width(ft, j = "Characteristic", width = 2.25)
  ft <- flextable::width(ft, j = stat_cols, width = 1.05)
  ft <- flextable::set_table_properties(ft, layout = "fixed", width = 1)
  ft <- flextable::add_footer_lines(
    ft,
    values = paste0(
      "Continuous variables are presented as median (IQR) or mean (SD), ",
      "as labelled; categorical variables are presented as n (%). ",
      "Percentages are column percentages. ", cohort_note
    )
  )

  csv_out <- table_export
  names(csv_out) <- c(
    "Characteristic", total_label, t1_label, t2_label, t3_label
  )
  utils::write.csv(
    csv_out,
    file = paste0(output_prefix, ".csv"),
    row.names = FALSE,
    na = "",
    fileEncoding = "UTF-8"
  )
  flextable::save_as_docx(
    "Table 1" = ft,
    path = paste0(output_prefix, ".docx")
  )
  saveRDS(
    tbl,
    file = paste0(output_prefix, "_gtsummary.rds")
  )

  list(
    table = tbl,
    flextable = ft,
    n = nrow(table_data),
    tertile_n = group_n,
    output_docx = paste0(output_prefix, ".docx"),
    output_csv = paste0(output_prefix, ".csv")
  )
}

# Test-only publication table.
table1_test_addon <- make_continuous_rwdid_publication_table1(
  data = association_data,
  output_prefix = file.path(
    OUT_DIR, "Table_1_baseline_by_RWDID_tertiles_test"
  ),
  cohort_note = paste0(
    "Held-out test cohort; T1/T2/T3 cutpoints were imported unchanged from ",
    "the training cohort. Test-set quantiles were not re-estimated."
  )
)
write_csv_utf8(
  table1_test_addon$tertile_n,
  file.path(OUT_DIR, "Table_1_RWDID_tertile_counts_test.csv")
)

# Construct the pooled 70/30 association cohort for the full-cohort table.
pooled_required <- c(
  ID_COL, "depression_time", "depression_status",
  "diet_score", "diet_score_tertile", COVARS
)
missing_pooled <- setdiff(pooled_required, names(training_table_source))
if (length(missing_pooled)) {
  stop_now(
    "The saved training analysis RDS is missing fields for the pooled Table 1: ",
    paste(missing_pooled, collapse = ", ")
  )
}
missing_test_table <- setdiff(pooled_required, names(association_data))
if (length(missing_test_table)) {
  stop_now(
    "The held-out test association data are missing fields for the pooled Table 1: ",
    paste(missing_test_table, collapse = ", ")
  )
}

training_ids_table1 <- trimws(as.character(training_table_source[[ID_COL]]))
test_ids_table1 <- trimws(as.character(association_data[[ID_COL]]))
if (anyNA(training_ids_table1) || any(!nzchar(training_ids_table1)) ||
    anyNA(test_ids_table1) || any(!nzchar(test_ids_table1))) {
  stop_now("Missing participant IDs were found in training/test Table 1 data.")
}
if (anyDuplicated(training_ids_table1) > 0L ||
    anyDuplicated(test_ids_table1) > 0L) {
  stop_now("Duplicate participant IDs were found within training or test Table 1 data.")
}
overlap_ids_table1 <- intersect(training_ids_table1, test_ids_table1)
if (length(overlap_ids_table1) > 0L) {
  stop_now(
    "Training and test Table 1 datasets overlap in ",
    length(overlap_ids_table1), " participant ID(s)."
  )
}

pooled_table_data <- dplyr::bind_rows(
  training_table_source,
  association_data
)
if (nrow(pooled_table_data) !=
    nrow(training_table_source) + nrow(association_data)) {
  stop_now("Pooled Table 1 row count does not equal training plus test rows.")
}
if (nrow(pooled_table_data) > EXPECTED_TOTAL_N) {
  stop_now("Pooled continuous RWDID Table 1 exceeds the frozen total cohort size.")
}
if (anyDuplicated(trimws(as.character(pooled_table_data[[ID_COL]]))) > 0L) {
  stop_now("Duplicate participant IDs were found in the pooled continuous Table 1.")
}

table1_full_addon <- make_continuous_rwdid_publication_table1(
  data = pooled_table_data,
  output_prefix = file.path(
    OUT_DIR, "Table_1_baseline_by_RWDID_tertiles_full_cohort"
  ),
  cohort_note = paste0(
    "Full 70/30 cohort; tertile cutpoints were derived in the training ",
    "cohort and applied unchanged to the held-out test cohort."
  )
)
write_csv_utf8(
  table1_full_addon$tertile_n,
  file.path(OUT_DIR, "Table_1_RWDID_tertile_counts_full_cohort.csv")
)

table1_test_qc <- tibble::tibble(
  check = c(
    "training_RDS_tertiles_are_valid_and_match_frozen_cutpoints_away_from_ties",
    "test_tertiles_match_frozen_training_cutpoints",
    "training_and_test_participant_IDs_are_disjoint",
    "test_Table1_has_three_nonempty_tertiles",
    "full_cohort_Table1_has_three_nonempty_tertiles",
    "test_Table1_word_exported",
    "test_Table1_csv_exported",
    "full_cohort_Table1_word_exported",
    "full_cohort_Table1_csv_exported",
    "test_tertile_counts_exported",
    "full_cohort_tertile_counts_exported"
  ),
  status = c(
    training_table1_tertile_consistent,
    test_table1_tertile_consistent,
    length(overlap_ids_table1) == 0L,
    nrow(table1_test_addon$tertile_n) == 3L &&
      all(table1_test_addon$tertile_n$n > 0L),
    nrow(table1_full_addon$tertile_n) == 3L &&
      all(table1_full_addon$tertile_n$n > 0L),
    file.exists(table1_test_addon$output_docx),
    file.exists(table1_test_addon$output_csv),
    file.exists(table1_full_addon$output_docx),
    file.exists(table1_full_addon$output_csv),
    file.exists(file.path(OUT_DIR, "Table_1_RWDID_tertile_counts_test.csv")),
    file.exists(file.path(OUT_DIR, "Table_1_RWDID_tertile_counts_full_cohort.csv"))
  ),
  detail = c(
    paste0(
      "Training RDS T1/T2/T3 labels valid; non-boundary observations ",
      "reconciled to frozen cutpoints (tolerance=",
      format(training_cutpoint_tolerance, scientific = TRUE), ")"
    ),
    paste0(
      "T1 upper=", format(training_t1_upper, digits = 12),
      "; T2 upper=", format(training_t2_upper, digits = 12),
      "; no test-set quantile recalculation"
    ),
    paste0("Overlapping participant IDs=", length(overlap_ids_table1)),
    paste0(
      "Test N=", nrow(association_data),
      "; T1/T2/T3 N=",
      paste(table1_test_addon$tertile_n$n, collapse = "/")
    ),
    paste0(
      "Pooled N=", nrow(pooled_table_data),
      "; T1/T2/T3 N=",
      paste(table1_full_addon$tertile_n$n, collapse = "/")
    ),
    table1_test_addon$output_docx,
    table1_test_addon$output_csv,
    table1_full_addon$output_docx,
    table1_full_addon$output_csv,
    file.path(OUT_DIR, "Table_1_RWDID_tertile_counts_test.csv"),
    file.path(OUT_DIR, "Table_1_RWDID_tertile_counts_full_cohort.csv")
  )
)
write_csv_utf8(
  table1_test_qc,
  file.path(OUT_DIR, "continuous_RWDID_Table1_test_QC.csv")
)
if (any(!table1_test_qc$status)) {
  print(table1_test_qc %>% dplyr::filter(!status))
  stop_now("The continuous RWDID test/full-cohort Table 1 QC did not pass.")
}

cat("\n============================================================\n")
cat("CONTINUOUS BETA-WEIGHTED RWDID TEST AND FULL-COHORT TABLE 1 COMPLETED\n")
cat("Test Table 1 N: ", table1_test_addon$n, "\n", sep = "")
cat(
  "Test T1/T2/T3 N: ",
  paste(table1_test_addon$tertile_n$n, collapse = " / "),
  "\n", sep = ""
)
cat("Pooled Table 1 N: ", table1_full_addon$n, "\n", sep = "")
cat(
  "Pooled T1/T2/T3 N: ",
  paste(table1_full_addon$tertile_n$n, collapse = " / "),
  "\n", sep = ""
)
cat("Test Table 1 Word: ", table1_test_addon$output_docx, "\n", sep = "")
cat("Test Table 1 CSV: ", table1_test_addon$output_csv, "\n", sep = "")
cat("Full-cohort Table 1 Word: ", table1_full_addon$output_docx, "\n", sep = "")
cat("Full-cohort Table 1 CSV: ", table1_full_addon$output_csv, "\n", sep = "")
cat(
  "Table 1 QC: ",
  file.path(OUT_DIR, "continuous_RWDID_Table1_test_QC.csv"),
  "\n", sep = ""
)
cat("============================================================\n")

cat(
  "\n\nPublication-ready Table 1 by continuous RWDID tertiles:\n",
  "- Table_1_baseline_by_RWDID_tertiles_test.docx / .csv\n",
  "- Table_1_baseline_by_RWDID_tertiles_full_cohort.docx / .csv\n",
  "- Table_1_RWDID_tertile_counts_test.csv\n",
  "- Table_1_RWDID_tertile_counts_full_cohort.csv\n",
  "- continuous_RWDID_Table1_test_QC.csv\n",
  "Tertile cutpoints: imported unchanged from the training cohort; no test-set re-estimation.\n",
  file = file.path(OUT_DIR, "README.txt"),
  append = TRUE
)
