# FINAL MODEL-NAME HARMONISATION
# The 21-variable adjustment vector in this script matches the Model 2
# specification in the study Methods. The original fitted model,
# coefficients, standard errors, P values and normalized weights are
# unchanged; only the model label is harmonised to Model 2.
#
# FIX_TERM_V1_5_STEP0412_FINAL_INPUTS_GREEN_PIYG_RCS_TABLE1 (2026-11-11): finalized continuous 0-1 RWDID beta-weighted training analysis.
# =============================================================================
# Step_04_2_3_beta_weighted_diet_score_training_CONTINUOUS_FINAL_V1_5_STEP0412_GREEN_PIYG_RCS_TABLE1.R
#
# TRAINING-SET FINAL SCRIPT
#
# Purpose
#   Rebuild the beta-weighted diet_score analysis using:
#   (1) the exact frozen 70% Step_03_1_0 training cohort;
#   (2) the 15 frozen continuous 0-1 component scores from Step_04_1_2
#       CONTINUOUS_PROPORTIONAL_SCORING_COLIZZI_ADAPTED;
#   (3) mutually adjusted Model 2 Cox regression to estimate the 15 beta
#       coefficients in the training cohort only;
#   (4) the original weighted_sum / sum(beta) diet_score formula;
#   (5) continuous, tertile, P-for-trend, and per-20%-of-training-range Cox
#       association analyses, preserving the original forestplot layout.
#
# Important
#   - This script does NOT rebuild the cohort and does NOT create a new split.
#   - This script does NOT use the held-out 30% test/validation cohort.
#   - It does NOT re-estimate any continuous scoring parameter. It imports the
#     frozen Step_04_1_2 training scores and independently reconstructs them
#     from the saved frozen specification for input QC only.
#   - All 15 component exposures entering the beta model are continuous [0,1].
#   - Missing component scores remain NA. A beta-weighted diet_score is
#     calculated only when all 15 component scores are observed.
#   - The original denominator sum(beta) is retained and audited. If it is
#     numerically zero, the script stops. Mixed-sign beta weights are reported
#     explicitly because the normalized score is then not a convex average.
#   - Training-derived beta coefficients, tertile cutpoints, and per-20%
#     scaling parameters are exported for the subsequent validation script.
#
# Run from the UK Biobank project root.
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(broom)
  library(forestplot)
  library(cols4all)
  library(grid)
})

options(stringsAsFactors = FALSE, scipen = 999)

# -----------------------------------------------------------------------------
# 0. Frozen inputs, output paths, and expected split metadata
# -----------------------------------------------------------------------------

SPLIT_DIR <- "./results/Step_03/ukb_70_30_split"
MAIN_SPLIT_DIR <- file.path(SPLIT_DIR, "main")

SPLIT_MANIFEST_FILE <- file.path(
  SPLIT_DIR, "ukb_70_30_split_manifest.csv"
)
TRAIN_RDS <- file.path(
  MAIN_SPLIT_DIR, "ukb_depression_training_cohort.rds"
)

# Finalized Step_04_1_2 output directory and exact filenames.
# Do not use the superseded versioned folder/file names.
CONTINUOUS_SCORE_DIR <- "./results/Step_04/Step_04_1_2"
CONTINUOUS_SCORE_FILE <- file.path(
  CONTINUOUS_SCORE_DIR,
  "RWDID_continuous_component_scores_training.csv"
)
CONTINUOUS_PARAMETERS_FILE <- file.path(
  CONTINUOUS_SCORE_DIR,
  "Table_Sx_continuous_scoring_parameters_15.csv"
)
CONTINUOUS_SPEC_FILE <- file.path(
  CONTINUOUS_SCORE_DIR,
  "RWDID_continuous_scoring_frozen_spec.rds"
)

# Binary score file is used only to audit whether the binary and continuous
# beta models contain exactly the same complete-case participants.
BINARY_SCORE_FILE <- "./results/Step_04/Step_04_1_1_4/RWDID_binary_component_scores_training.csv"

# Keep binary and continuous beta-weighted outputs separate. This prevents the
# new continuous analysis from overwriting the existing binary analysis.
OUT_DIR <- "./results/Step_04/Step_04_2_3"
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
NUMERICAL_TOL <- 1e-7
SCORING_FUNCTION_TOL <- 1e-8
EXPECTED_CONTINUOUS_SPEC_VERSION <- "Step_04_1_2_CONTINUOUS_PROPORTIONAL_SCORING_COLIZZI_ADAPTED"

# Original 21-covariate Model 2 adjustment set retained unchanged from the
# uploaded beta-weighted analysis script.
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

# The exact frozen 15-component order used by Step_04_1_2.
# The legacy Green leafy vegetables and High-fat dairy components are removed;
# Fruit juices and Water are included.
FOOD_MAP <- tibble(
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
  # Use explicit *_cont terms so the mutually adjusted beta model is clearly
  # fitted to continuous component scores, not categorical/binary indicators.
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
SCORE_COLS <- FOOD_MAP$score_col
COVARS <- MODEL2_COVARIATES

if (nrow(FOOD_MAP) != 15L ||
    anyDuplicated(FOOD_MAP$food) > 0L ||
    anyDuplicated(FOOD_MAP$model_var) > 0L ||
    anyDuplicated(FOOD_MAP$score_col) > 0L) {
  stop("STOP: Internal final 15-component map is invalid.")
}
if (any(c("green_leafy_veg", "high_fat_dairy") %in% FOOD_MAP$food)) {
  stop("STOP: Excluded legacy components entered the final component map.")
}
if (!all(c("fruit_juices", "water") %in% FOOD_MAP$food)) {
  stop("STOP: Fruit juices and Water must be included in the final 15.")
}

# -----------------------------------------------------------------------------
# 1. Utility functions
# -----------------------------------------------------------------------------

stop_now <- function(...) {
  stop(paste0(...), call. = FALSE)
}

fmt_p <- function(p) {
  if (length(p) != 1L || is.na(p) || !is.finite(p)) return("NA")
  if (p < 0.001) return("< 0.001")
  formatC(p, format = "f", digits = 3)
}

fmt_num <- function(x, digits = 3) {
  if (length(x) != 1L || is.na(x) || !is.finite(x)) return("NA")
  formatC(x, format = "f", digits = digits)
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

write_csv_utf8 <- function(x, file) {
  utils::write.csv(
    x, file = file, row.names = FALSE, na = "",
    fileEncoding = "UTF-8"
  )
}

# Exact independent reconstruction of the scoring function in the finalized
# Step_04_1_2 script. The authoritative boundaries are value1/value2 and
# range_direction; target_low/target_high are descriptive derived columns.
# This function is used only for input QC and never refits a scoring parameter.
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

same_numeric_with_na <- function(x, y, tolerance = NUMERICAL_TOL) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (length(x) != length(y)) return(FALSE)
  same_missing <- is.na(x) == is.na(y)
  if (!all(same_missing)) return(FALSE)
  keep <- !is.na(x)
  if (!any(keep)) return(TRUE)
  all(is.finite(x[keep])) && all(is.finite(y[keep])) &&
    all(abs(x[keep] - y[keep]) <= tolerance)
}

make_survival_formula <- function(exposure, covars = COVARS) {
  stats::as.formula(
    paste0(
      "survival::Surv(depression_time, depression_status) ~ ",
      paste(c(exposure, covars), collapse = " + ")
    )
  )
}

fit_cox_model <- function(formula, data, model_name) {
  fit <- tryCatch(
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
        "Cox model failed (", model_name, "): ", conditionMessage(e)
      )
    }
  )

  if (is.null(fit$coefficients) ||
      any(!is.finite(fit$coefficients)) ||
      anyNA(fit$coefficients)) {
    stop_now(
      "Cox model contains non-finite or non-estimable coefficients: ",
      model_name, "."
    )
  }
  if (!is.finite(as.numeric(tail(fit$loglik, 1)))) {
    stop_now("Cox model log-likelihood is non-finite: ", model_name, ".")
  }

  fit
}

extract_tidy_term <- function(fit, term) {
  # FIX_TERM_V1_2: `td` has a column also named `term`.
  # In dplyr::filter(), `.data$term == term` would compare that column with
  # itself and select all coefficients (27 rows in the reported Cox model).
  # `.env$term` explicitly refers to this function's requested coefficient.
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

  # IMPORTANT: exact term match, not prefix / substring matching.
  out <- td %>% dplyr::filter(.data$term == .env$term)
  if (nrow(out) != 1L) {
    stop_now(
      "Expected exactly one coefficient for term '", term,
      "', but found ", nrow(out), ". Available coefficients: ",
      paste(as.character(td$term), collapse = ", ")
    )
  }
  out
}

make_result_row <- function(variable, term, fit, data,
                            count_data = data, reference = FALSE) {
  n_total <- nrow(count_data)
  n_events <- sum(count_data$depression_status == 1, na.rm = TRUE)
  events_total <- paste0(
    formatC(n_events, format = "d", big.mark = ","),
    "/",
    formatC(n_total, format = "d", big.mark = ",")
  )

  if (reference) {
    return(tibble(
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
  tibble(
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
    error = function(e) NULL
  )
  if (is.null(z)) {
    return(tibble(
      model = model_name,
      term = "NOT_ESTIMABLE",
      chisq = NA_real_,
      df = NA_real_,
      p_value = NA_real_
    ))
  }

  tab <- as.data.frame(z$table)
  tibble(
    model = model_name,
    term = rownames(tab),
    chisq = as.numeric(tab[, 1]),
    df = as.numeric(tab[, 2]),
    p_value = as.numeric(tab[, 3])
  )
}

# -----------------------------------------------------------------------------
# 2. Validate the exact frozen Step_03_1_0 70/30 split
# -----------------------------------------------------------------------------

required_inputs <- c(
  SPLIT_MANIFEST_FILE,
  TRAIN_RDS,
  CONTINUOUS_SCORE_FILE,
  CONTINUOUS_PARAMETERS_FILE,
  CONTINUOUS_SPEC_FILE
)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0L) {
  stop_now(
    "Required frozen input file(s) are missing:\n",
    paste(missing_inputs, collapse = "\n"),
    "\nRun the frozen Step_03_1_0 cohort and Step_04_1_2 continuous scoring script first. ",
    "This script will not rebuild or resplit the cohort."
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
  "participant_id", "split", "id_column",
  "split_seed", "training_fraction"
)
if (!all(required_manifest_cols %in% names(split_manifest))) {
  stop_now("Unexpected Step_03_1_0 split-manifest structure.")
}
if (anyNA(split_manifest$participant_id) ||
    any(trimws(split_manifest$participant_id) == "") ||
    anyDuplicated(split_manifest$participant_id) > 0L) {
  stop_now("Invalid or duplicated participant IDs in the split manifest.")
}
if (!all(split_manifest$split %in% c("training", "test"))) {
  stop_now("Invalid split labels in the frozen manifest.")
}
if (length(unique(split_manifest$id_column)) != 1L ||
    anyNA(split_manifest$id_column)) {
  stop_now("The manifest must contain exactly one non-missing ID column.")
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
  trimws(as.character(
    split_manifest$participant_id[split_manifest$split == "training"]
  )),
  method = "radix"
)
test_ids <- sort(
  trimws(as.character(
    split_manifest$participant_id[split_manifest$split == "test"]
  )),
  method = "radix"
)

if (length(training_ids) != EXPECTED_TRAIN_N ||
    length(test_ids) != EXPECTED_TEST_N ||
    nrow(split_manifest) != EXPECTED_TOTAL_N) {
  stop_now(
    "Frozen split counts do not match the expected cohort: training=",
    length(training_ids), " (expected ", EXPECTED_TRAIN_N,
    "); test=", length(test_ids), " (expected ", EXPECTED_TEST_N,
    "); total=", nrow(split_manifest), " (expected ", EXPECTED_TOTAL_N, ")."
  )
}

training_data <- readRDS(TRAIN_RDS)
if (!is.data.frame(training_data)) {
  stop_now("The frozen training RDS is not a data.frame.")
}
if (!ID_COL %in% names(training_data)) {
  stop_now("Manifest ID column is absent from the training RDS: ", ID_COL)
}

training_data[[ID_COL]] <- trimws(as.character(training_data[[ID_COL]]))
training_ids_observed <- sort(training_data[[ID_COL]], method = "radix")

if (anyNA(training_ids_observed) ||
    any(training_ids_observed == "") ||
    anyDuplicated(training_ids_observed) > 0L) {
  stop_now("Invalid or duplicated participant IDs in the training RDS.")
}
if (!identical(training_ids_observed, training_ids)) {
  stop_now(
    "Training RDS IDs do not exactly match the Step_03_1_0 manifest."
  )
}
if (length(intersect(training_ids_observed, test_ids)) != 0L) {
  stop_now("Test participants are present in the training RDS.")
}
if (nrow(training_data) != EXPECTED_TRAIN_N) {
  stop_now("Training RDS row count does not match the frozen manifest.")
}
if ("analysis_split" %in% names(training_data) &&
    any(as.character(training_data$analysis_split) != "training")) {
  stop_now("Non-training rows were found in the frozen training RDS.")
}

required_analysis_cols <- c(
  ID_COL, "depression_time", "depression_status",
  FOOD_MAP$food, COVARS
)
missing_analysis_cols <- setdiff(required_analysis_cols, names(training_data))
if (length(missing_analysis_cols) > 0L) {
  stop_now(
    "Training RDS is missing required analysis variables: ",
    paste(missing_analysis_cols, collapse = ", ")
  )
}

if (anyNA(training_data$depression_time) ||
    any(!is.finite(training_data$depression_time)) ||
    any(training_data$depression_time <= 0)) {
  stop_now("Invalid depression_time values are present in the training RDS.")
}
if (anyNA(training_data$depression_status) ||
    !all(training_data$depression_status %in% c(0, 1))) {
  stop_now("depression_status must be complete and coded 0/1.")
}

# -----------------------------------------------------------------------------
# 3. Read and validate the frozen Step_04_1_2 continuous 0-1 component scores
# -----------------------------------------------------------------------------

continuous_parameters <- read.csv(
  CONTINUOUS_PARAMETERS_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)
required_parameter_cols <- c(
  "food", "range_direction", "value1", "value2", "score_type",
  "target_low", "target_high", "support_p1", "support_p99"
)
missing_parameter_cols <- setdiff(
  required_parameter_cols, names(continuous_parameters)
)
if (length(missing_parameter_cols) > 0L) {
  stop_now(
    "Continuous scoring parameter file is missing columns: ",
    paste(missing_parameter_cols, collapse = ", ")
  )
}
if (nrow(continuous_parameters) != 15L ||
    anyDuplicated(as.character(continuous_parameters$food)) > 0L ||
    !setequal(as.character(continuous_parameters$food), FOOD_MAP$food)) {
  stop_now(
    "Continuous scoring parameter file does not contain exactly the frozen 15 components."
  )
}
continuous_parameters <- continuous_parameters[
  match(FOOD_MAP$food, as.character(continuous_parameters$food)),
  ,
  drop = FALSE
]
if (!identical(as.character(continuous_parameters$food), FOOD_MAP$food)) {
  stop_now("Could not reconcile the frozen continuous component order.")
}

continuous_parameters$range_direction <- as.character(continuous_parameters$range_direction)
continuous_parameters$score_type <- as.character(continuous_parameters$score_type)
for (nm in c(
  "value1", "value2", "target_low", "target_high", "support_p1", "support_p99"
)) {
  continuous_parameters[[nm]] <- suppressWarnings(
    as.numeric(as.character(continuous_parameters[[nm]]))
  )
}

if (anyNA(continuous_parameters$range_direction) ||
    any(!continuous_parameters$range_direction %in% c("high", "low", "middle", "point")) ||
    anyNA(continuous_parameters$score_type) ||
    any(!continuous_parameters$score_type %in%
          c("adequacy", "moderation", "optimum", "point")) ||
    any(!is.finite(continuous_parameters$value1)) ||
    any(!is.finite(continuous_parameters$support_p1)) ||
    any(!is.finite(continuous_parameters$support_p99)) ||
    any(continuous_parameters$support_p99 <= continuous_parameters$support_p1)) {
  stop_now("Invalid or incomplete frozen continuous scoring parameters.")
}
middle_rows <- continuous_parameters$range_direction == "middle"
if (any(!is.finite(continuous_parameters$value2[middle_rows])) ||
    any(continuous_parameters$value2[middle_rows] <
          continuous_parameters$value1[middle_rows])) {
  stop_now("Invalid frozen middle-interval boundaries.")
}

expected_score_type <- unname(c(
  high = "adequacy", low = "moderation", middle = "optimum", point = "point"
)[continuous_parameters$range_direction])
if (!identical(continuous_parameters$score_type, expected_score_type)) {
  stop_now("Frozen score_type does not match the authoritative range_direction.")
}
expected_target_low <- ifelse(
  continuous_parameters$range_direction %in% c("high", "middle", "point"),
  continuous_parameters$value1, NA_real_
)
expected_target_high <- ifelse(
  continuous_parameters$range_direction == "middle",
  continuous_parameters$value2,
  ifelse(
    continuous_parameters$range_direction %in% c("low", "point"),
    continuous_parameters$value1, NA_real_
  )
)
if (!same_numeric_with_na(
  continuous_parameters$target_low, expected_target_low, NUMERICAL_TOL
) || !same_numeric_with_na(
  continuous_parameters$target_high, expected_target_high, NUMERICAL_TOL
)) {
  stop_now("Derived target_low/target_high columns do not match value1/value2/range_direction.")
}

if ("no_hr_tolerance" %in% names(continuous_parameters) &&
    (anyNA(as.logical(continuous_parameters$no_hr_tolerance)) ||
     !all(as.logical(continuous_parameters$no_hr_tolerance)))) {
  stop_now("The frozen continuous specification unexpectedly uses HR tolerance.")
}
if ("uses_v12_5pct_plateau" %in% names(continuous_parameters) &&
    (anyNA(as.logical(continuous_parameters$uses_v12_5pct_plateau)) ||
     any(as.logical(continuous_parameters$uses_v12_5pct_plateau)))) {
  stop_now("The frozen continuous specification unexpectedly uses a V1.2 5% plateau.")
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
    "The saved continuous scoring specification does not match the finalized Step_04_1_2 design."
  )
}
spec_parameters <- as.data.frame(continuous_spec$parameters)
if (!all(required_parameter_cols %in% names(spec_parameters)) ||
    nrow(spec_parameters) != 15L ||
    !identical(as.character(spec_parameters$food), FOOD_MAP$food)) {
  stop_now("The frozen RDS specification does not contain the exact 15 ordered parameter rows.")
}
for (nm in c(
  "value1", "value2", "target_low", "target_high", "support_p1", "support_p99"
)) {
  if (!same_numeric_with_na(
    continuous_parameters[[nm]], spec_parameters[[nm]], NUMERICAL_TOL
  )) {
    stop_now("Parameter CSV and frozen RDS specification disagree for: ", nm)
  }
}
for (nm in c("range_direction", "score_type")) {
  if (!identical(
    as.character(continuous_parameters[[nm]]),
    as.character(spec_parameters[[nm]])
  )) {
    stop_now("Parameter CSV and frozen RDS specification disagree for: ", nm)
  }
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

continuous_score_data <- read.csv(
  CONTINUOUS_SCORE_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)
SCORE_ID_COL <- "participant_id"
INTAKE_COLS <- paste0("intake_", FOOD_MAP$food)
required_continuous_score_cols <- c(
  SCORE_ID_COL, "split", INTAKE_COLS, SCORE_COLS,
  "n_components_observed",
  "RWDID_continuous_total_15",
  "RWDID_continuous_mean_15"
)
missing_score_cols <- setdiff(
  required_continuous_score_cols, names(continuous_score_data)
)
if (length(missing_score_cols) > 0L) {
  stop_now(
    "Step_04_1_2 continuous score file is missing columns: ",
    paste(missing_score_cols, collapse = ", ")
  )
}

continuous_score_data[[SCORE_ID_COL]] <- trimws(
  as.character(continuous_score_data[[SCORE_ID_COL]])
)
continuous_score_ids <- sort(
  continuous_score_data[[SCORE_ID_COL]], method = "radix"
)
if (nrow(continuous_score_data) != EXPECTED_TRAIN_N ||
    anyNA(continuous_score_ids) ||
    any(continuous_score_ids == "") ||
    anyDuplicated(continuous_score_ids) > 0L ||
    !identical(continuous_score_ids, training_ids)) {
  stop_now(
    "The Step_04_1_2 continuous score file does not exactly match ",
    "the frozen Step_03_1_0 training participant IDs."
  )
}
if (anyNA(continuous_score_data$split) ||
    any(as.character(continuous_score_data$split) != "training")) {
  stop_now("The continuous score file contains non-training rows.")
}

# Align to the exact row order in the frozen training RDS.
score_match <- match(training_data[[ID_COL]], continuous_score_data[[SCORE_ID_COL]])
if (anyNA(score_match)) {
  stop_now("Failed to align continuous scores to the frozen training participants.")
}
continuous_score_aligned <- continuous_score_data[score_match, , drop = FALSE]

# Reconstruct each component score from the exact frozen Step_04_1_2 parameters.
# This is a strict input audit, not a parameter refit or score re-optimization.
score_reconciliation <- vector("list", nrow(FOOD_MAP))
for (i in seq_len(nrow(FOOD_MAP))) {
  food_var <- FOOD_MAP$food[i]
  score_col <- FOOD_MAP$score_col[i]
  intake_col <- paste0("intake_", food_var)
  prm <- continuous_parameters[i, , drop = FALSE]

  raw_imported_score <- continuous_score_aligned[[score_col]]
  imported_score <- suppressWarnings(
    as.numeric(as.character(raw_imported_score))
  )
  if (any(!is.na(raw_imported_score) & is.na(imported_score))) {
    stop_now("Non-numeric values found in continuous score column: ", score_col)
  }
  if (any(!is.na(imported_score) & !is.finite(imported_score))) {
    stop_now("Non-finite continuous scores found in: ", score_col)
  }
  if (any(imported_score < -NUMERICAL_TOL |
          imported_score > 1 + NUMERICAL_TOL, na.rm = TRUE)) {
    stop_now("Continuous component scores escaped [0,1] for: ", food_var)
  }

  imported_intake <- suppressWarnings(
    as.numeric(as.character(continuous_score_aligned[[intake_col]]))
  )
  source_intake <- as.numeric(training_data[[food_var]])
  if (!same_numeric_with_na(imported_intake, source_intake, NUMERICAL_TOL)) {
    stop_now(
      "The intake_ column in the continuous score file does not match ",
      "the frozen training RDS for: ", food_var
    )
  }

  recomputed_score <- score_proportional(
    intake = source_intake,
    params = prm
  )
  if (!same_numeric_with_na(imported_score, recomputed_score, NUMERICAL_TOL)) {
    mismatch <- sum(
      (is.na(imported_score) != is.na(recomputed_score)) |
        (!is.na(imported_score) & !is.na(recomputed_score) &
           abs(imported_score - recomputed_score) > NUMERICAL_TOL)
    )
    stop_now(
      "Imported continuous scores do not match the frozen Step_04_1_2 scoring ",
      "function for ", food_var, ". Mismatches=", mismatch, "."
    )
  }

  continuous_score_aligned[[score_col]] <- imported_score
  observed <- is.finite(imported_score)
  n_obs <- sum(observed)
  score_reconciliation[[i]] <- tibble(
    component_order = i,
    group = FOOD_MAP$group[i],
    food = food_var,
    score_column = score_col,
    range_direction = as.character(prm$range_direction[1]),
    value1 = as.numeric(prm$value1[1]),
    value2 = as.numeric(prm$value2[1]),
    score_type = as.character(prm$score_type[1]),
    target_low = as.numeric(prm$target_low[1]),
    target_high = as.numeric(prm$target_high[1]),
    support_p1 = as.numeric(prm$support_p1[1]),
    support_p99 = as.numeric(prm$support_p99[1]),
    n_training = length(imported_score),
    n_missing = sum(!observed),
    n_zero = sum(abs(imported_score[observed]) <= NUMERICAL_TOL),
    n_between = sum(imported_score[observed] > NUMERICAL_TOL &
                      imported_score[observed] < 1 - NUMERICAL_TOL),
    n_one = sum(abs(imported_score[observed] - 1) <= NUMERICAL_TOL),
    minimum = if (n_obs) min(imported_score[observed]) else NA_real_,
    maximum = if (n_obs) max(imported_score[observed]) else NA_real_,
    mean = if (n_obs) mean(imported_score[observed]) else NA_real_,
    sd = if (n_obs > 1L) stats::sd(imported_score[observed]) else NA_real_,
    intake_exactly_reconciled = TRUE,
    score_exactly_reconciled = TRUE
  )
}
score_reconciliation <- bind_rows(score_reconciliation)

# Reconstruct and compare the imported equal-weight 0-15 total and mean.
imported_score_matrix <- as.matrix(
  continuous_score_aligned[, SCORE_COLS, drop = FALSE]
)
storage.mode(imported_score_matrix) <- "numeric"
imported_n_components <- rowSums(is.finite(imported_score_matrix))
reconstructed_total <- rowSums(imported_score_matrix)
reconstructed_total[imported_n_components != 15L] <- NA_real_
reconstructed_mean <- reconstructed_total / 15

if (!same_numeric_with_na(
  reconstructed_total,
  continuous_score_aligned$RWDID_continuous_total_15,
  NUMERICAL_TOL
)) {
  stop_now("The imported continuous total does not equal the sum of its 15 components.")
}
if (!same_numeric_with_na(
  reconstructed_mean,
  continuous_score_aligned$RWDID_continuous_mean_15,
  NUMERICAL_TOL
)) {
  stop_now("The imported continuous mean score does not equal total/15.")
}
if (!identical(
  as.integer(imported_n_components),
  as.integer(continuous_score_aligned$n_components_observed)
)) {
  stop_now("n_components_observed does not match the 15 imported continuous scores.")
}

write_csv_utf8(
  score_reconciliation,
  file.path(AUDIT_DIR, "continuous_score_input_reconciliation.csv")
)
# The Step_04_1_2 parameter CSV may already contain `group` and
# `display_name`. These are descriptive labels, not component identifiers.
# The stable `food` key is authoritative. In particular, the source label
# "Red/orange vegetables" and this script's preferred display label
# "Red and orange vegetables" refer to the same frozen component
# (`red_orange_veg`). Therefore, label differences are audited and harmonized
# to FOOD_MAP; they must not stop model fitting or alter any numeric parameter.
parameter_metadata <- FOOD_MAP %>%
  dplyr::select(food, group, display_name)

metadata_audit_rows <- list()
for (metadata_col in c("group", "display_name")) {
  if (metadata_col %in% names(continuous_parameters)) {
    expected_metadata <- parameter_metadata[[metadata_col]][
      match(continuous_parameters$food, parameter_metadata$food)
    ]
    observed_metadata <- as.character(continuous_parameters[[metadata_col]])
    observed_metadata_trim <- trimws(observed_metadata)
    expected_metadata_trim <- trimws(as.character(expected_metadata))

    metadata_mismatch <- is.na(observed_metadata_trim) |
      is.na(expected_metadata_trim) |
      observed_metadata_trim != expected_metadata_trim

    metadata_audit_rows[[metadata_col]] <- tibble::tibble(
      food = as.character(continuous_parameters$food),
      metadata_field = metadata_col,
      source_value = observed_metadata,
      canonical_value = as.character(expected_metadata),
      status = dplyr::if_else(
        metadata_mismatch,
        "LABEL_HARMONIZED_TO_FOOD_MAP",
        "MATCH"
      )
    )
  }
}

metadata_label_audit <- if (length(metadata_audit_rows) > 0L) {
  dplyr::bind_rows(metadata_audit_rows) %>%
    dplyr::mutate(
      component_order = match(food, FOOD_MAP$food),
      .before = 1
    ) %>%
    dplyr::arrange(component_order, metadata_field)
} else {
  tibble::tibble(
    component_order = integer(),
    food = character(),
    metadata_field = character(),
    source_value = character(),
    canonical_value = character(),
    status = character()
  )
}

# Always export canonical labels from FOOD_MAP, while preserving the original
# source labels in a separate audit file. No scoring parameter is changed.
continuous_parameters_export <- continuous_parameters %>%
  dplyr::select(-dplyr::any_of(c("group", "display_name"))) %>%
  dplyr::left_join(parameter_metadata, by = "food") %>%
  dplyr::select(group, display_name, dplyr::everything())

if (anyNA(continuous_parameters_export$group) ||
    anyNA(continuous_parameters_export$display_name) ||
    nrow(continuous_parameters_export) != 15L ||
    anyDuplicated(continuous_parameters_export$food) > 0L) {
  stop_now(
    "Could not attach unique, complete group/display_name metadata to all ",
    "15 continuous scoring parameters using the frozen food keys."
  )
}

write_csv_utf8(
  metadata_label_audit,
  file.path(AUDIT_DIR, "continuous_parameter_label_harmonization_audit.csv")
)
write_csv_utf8(
  continuous_parameters_export,
  file.path(OUT_DIR, "continuous_scoring_parameters_used.csv")
)

# -----------------------------------------------------------------------------
# 4. Assemble the training analysis dataset using continuous 0-1 scores
# -----------------------------------------------------------------------------

analysis_data <- training_data

for (i in seq_len(nrow(FOOD_MAP))) {
  analysis_data[[FOOD_MAP$model_var[i]]] <-
    as.numeric(continuous_score_aligned[[FOOD_MAP$score_col[i]]])
}

analysis_data$analysis_split <- "training"

# Retain the unweighted 0-15 continuous sum as a descriptive cross-check only.
score_matrix <- as.matrix(
  analysis_data[, FOOD_VARS, drop = FALSE]
)
storage.mode(score_matrix) <- "numeric"

analysis_data$n_components_scored <- as.integer(
  rowSums(is.finite(score_matrix))
)
complete_15 <- analysis_data$n_components_scored == 15L

analysis_data$RWDID_total_score_complete15 <- NA_real_
if (any(complete_15)) {
  analysis_data$RWDID_total_score_complete15[complete_15] <-
    as.numeric(rowSums(
      score_matrix[complete_15, , drop = FALSE],
      na.rm = FALSE
    ))
}

if (any(
  analysis_data$RWDID_total_score_complete15[complete_15] < -NUMERICAL_TOL |
    analysis_data$RWDID_total_score_complete15[complete_15] > 15 + NUMERICAL_TOL,
  na.rm = TRUE
)) {
  stop_now("The complete 15-component continuous total is outside 0-15.")
}

# -----------------------------------------------------------------------------
# 5. Estimate the 15 mutually adjusted Cox beta coefficients in TRAINING only
# -----------------------------------------------------------------------------

message("\n[1/7] Estimating mutually adjusted Cox beta coefficients in training ...")

beta_model_vars <- c(
  "depression_time", "depression_status", FOOD_VARS, COVARS
)

beta_complete <- complete.cases(
  analysis_data[, beta_model_vars, drop = FALSE]
)
beta_model_data <- analysis_data[beta_complete, , drop = FALSE]

# Cross-scheme complete-case sample audit: binary versus continuous scores.
# This does not alter either analysis sample; it determines whether any Beta
# differences could additionally reflect different missingness patterns.
if (!file.exists(BINARY_SCORE_FILE)) {
  stop_now("Binary training score file is required for the cross-scheme sample audit: ",
           BINARY_SCORE_FILE)
}

binary_score_data_for_audit <- read.csv(
  BINARY_SCORE_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)

missing_binary_audit_cols <- setdiff(
  c(ID_COL, SCORE_COLS),
  names(binary_score_data_for_audit)
)
if (length(missing_binary_audit_cols) > 0L) {
  stop_now(
    "Binary score file is missing columns needed for the cross-scheme sample audit: ",
    paste(missing_binary_audit_cols, collapse = ", ")
  )
}

binary_score_data_for_audit[[ID_COL]] <- trimws(
  as.character(binary_score_data_for_audit[[ID_COL]])
)
binary_score_ids_all <- sort(
  binary_score_data_for_audit[[ID_COL]],
  method = "radix"
)

if (nrow(binary_score_data_for_audit) != EXPECTED_TRAIN_N ||
    anyNA(binary_score_ids_all) ||
    any(binary_score_ids_all == "") ||
    anyDuplicated(binary_score_ids_all) > 0L ||
    !identical(binary_score_ids_all, training_ids)) {
  stop_now(
    "Binary score file participant IDs do not exactly match the frozen training manifest."
  )
}

binary_score_match_for_audit <- match(
  training_data[[ID_COL]],
  binary_score_data_for_audit[[ID_COL]]
)
if (anyNA(binary_score_match_for_audit)) {
  stop_now("Could not align binary component scores to the frozen training RDS.")
}

binary_score_aligned_for_audit <- binary_score_data_for_audit[
  binary_score_match_for_audit, , drop = FALSE
]
binary_score_numeric_for_audit <- as.data.frame(
  lapply(
    binary_score_aligned_for_audit[, SCORE_COLS, drop = FALSE],
    function(x) suppressWarnings(as.numeric(as.character(x)))
  ),
  check.names = FALSE
)
names(binary_score_numeric_for_audit) <- SCORE_COLS

for (score_col in SCORE_COLS) {
  raw_value <- binary_score_aligned_for_audit[[score_col]]
  numeric_value <- binary_score_numeric_for_audit[[score_col]]

  if (any(!is.na(raw_value) & is.na(numeric_value))) {
    stop_now("Non-numeric values found in binary score column: ", score_col)
  }
  if (any(!is.na(numeric_value) & !(numeric_value %in% c(0, 1)))) {
    stop_now("Binary score must be coded 0/1/NA in column: ", score_col)
  }
}

binary_cc_data_for_audit <- cbind(
  training_data[, c(
    "depression_time", "depression_status", COVARS
  ), drop = FALSE],
  binary_score_numeric_for_audit
)
binary_beta_complete_for_audit <- complete.cases(
  binary_cc_data_for_audit
)
binary_beta_ids_for_audit <- sort(
  training_data[[ID_COL]][binary_beta_complete_for_audit],
  method = "radix"
)
continuous_beta_ids_for_audit <- sort(
  beta_model_data[[ID_COL]],
  method = "radix"
)

cross_scheme_beta_ids_identical <- identical(
  binary_beta_ids_for_audit,
  continuous_beta_ids_for_audit
)

cross_scheme_sample_audit <- tibble::tibble(
  frozen_training_n = nrow(training_data),
  binary_beta_model_n = length(binary_beta_ids_for_audit),
  continuous_beta_model_n = length(continuous_beta_ids_for_audit),
  overlapping_beta_model_ids = length(intersect(
    binary_beta_ids_for_audit, continuous_beta_ids_for_audit
  )),
  binary_only_ids = length(setdiff(
    binary_beta_ids_for_audit, continuous_beta_ids_for_audit
  )),
  continuous_only_ids = length(setdiff(
    continuous_beta_ids_for_audit, binary_beta_ids_for_audit
  )),
  exact_same_beta_model_ids = cross_scheme_beta_ids_identical,
  interpretation = ifelse(
    cross_scheme_beta_ids_identical,
    "Same participants; Beta differences reflect binary versus continuous exposure coding, not sample composition.",
    "Complete-case participants differ; inspect component-score missingness before interpreting Beta differences."
  )
)

write_csv_utf8(
  cross_scheme_sample_audit,
  file.path(AUDIT_DIR, "beta_model_sample_cross_scheme_reconciliation.csv")
)

cross_scheme_id_differences <- dplyr::bind_rows(
  tibble::tibble(
    participant_id = setdiff(binary_beta_ids_for_audit, continuous_beta_ids_for_audit),
    sample_status = "BINARY_ONLY"
  ),
  tibble::tibble(
    participant_id = setdiff(continuous_beta_ids_for_audit, binary_beta_ids_for_audit),
    sample_status = "CONTINUOUS_ONLY"
  )
)
write_csv_utf8(
  cross_scheme_id_differences,
  file.path(AUDIT_DIR, "beta_model_sample_cross_scheme_ID_differences.csv")
)

if (cross_scheme_beta_ids_identical) {
  message(
    "Cross-scheme Beta sample audit PASS: identical participant IDs; N=",
    length(continuous_beta_ids_for_audit)
  )
} else {
  warning(
    "Cross-scheme Beta sample audit REVIEW: binary-only IDs=",
    length(setdiff(binary_beta_ids_for_audit, continuous_beta_ids_for_audit)),
    "; continuous-only IDs=",
    length(setdiff(continuous_beta_ids_for_audit, binary_beta_ids_for_audit)),
    ". The continuous model sample has not been changed."
  )
}

if (nrow(beta_model_data) == 0L ||
    sum(beta_model_data$depression_status == 1, na.rm = TRUE) == 0L) {
  stop_now("No eligible complete-case training participants/events for beta model.")
}

# Each continuous component must have at least two distinct observed values
# and non-zero variance in the common beta-estimation sample.
component_variation <- tibble(
  term = FOOD_VARS,
  n_zero = vapply(
    FOOD_VARS,
    function(v) sum(abs(beta_model_data[[v]]) <= NUMERICAL_TOL, na.rm = TRUE),
    numeric(1)
  ),
  n_between = vapply(
    FOOD_VARS,
    function(v) sum(beta_model_data[[v]] > NUMERICAL_TOL &
                      beta_model_data[[v]] < 1 - NUMERICAL_TOL, na.rm = TRUE),
    numeric(1)
  ),
  n_one = vapply(
    FOOD_VARS,
    function(v) sum(abs(beta_model_data[[v]] - 1) <= NUMERICAL_TOL, na.rm = TRUE),
    numeric(1)
  ),
  n_unique = vapply(
    FOOD_VARS,
    function(v) length(unique(beta_model_data[[v]][is.finite(beta_model_data[[v]])])),
    integer(1)
  ),
  minimum = vapply(FOOD_VARS, function(v) min(beta_model_data[[v]], na.rm = TRUE), numeric(1)),
  maximum = vapply(FOOD_VARS, function(v) max(beta_model_data[[v]], na.rm = TRUE), numeric(1)),
  mean = vapply(FOOD_VARS, function(v) mean(beta_model_data[[v]], na.rm = TRUE), numeric(1)),
  sd = vapply(FOOD_VARS, function(v) stats::sd(beta_model_data[[v]], na.rm = TRUE), numeric(1))
) %>%
  left_join(
    FOOD_MAP %>% select(model_var, group, food),
    by = c("term" = "model_var")
  ) %>%
  select(group, food, term, n_zero, n_between, n_one, n_unique,
         minimum, maximum, mean, sd)

if (any(component_variation$n_unique < 2L) ||
    any(!is.finite(component_variation$sd)) ||
    any(component_variation$sd <= 0)) {
  print(component_variation)
  stop_now(
    "At least one continuous component has no usable variation in the ",
    "beta-estimation sample. Beta coefficients cannot be estimated for all 15 components."
  )
}

beta_formula <- make_survival_formula(FOOD_VARS, COVARS)

fit_beta <- fit_cox_model(
  beta_formula,
  beta_model_data,
  "mutually_adjusted_15_component_beta_model"
)

beta_tidy_all <- broom::tidy(
  fit_beta,
  exponentiate = FALSE,
  conf.int = TRUE,
  conf.level = 0.95
)

beta_results <- beta_tidy_all %>%
  filter(.data$term %in% FOOD_VARS) %>%
  transmute(
    term = as.character(.data$term),
    estimate = as.numeric(.data$estimate),
    std.error = as.numeric(.data$std.error),
    statistic = as.numeric(.data$statistic),
    p.value = as.numeric(.data$p.value),
    conf.low = as.numeric(.data$conf.low),
    conf.high = as.numeric(.data$conf.high),
    hazard_ratio = exp(.data$estimate),
    hr_ci_low = exp(.data$conf.low),
    hr_ci_high = exp(.data$conf.high),
    exposure_scale = "per 1.0-unit increase in continuous component score (0-1)"
  ) %>%
  mutate(
    p_fdr_BH = p.adjust(p.value, method = "BH"),
    p_bonf = p.adjust(p.value, method = "bonferroni"),
    beta_order = match(term, FOOD_VARS)
  ) %>%
  left_join(
    FOOD_MAP %>% select(model_var, group, food, display_name),
    by = c("term" = "model_var")
  ) %>%
  arrange(beta_order) %>%
  select(
    beta_order, group, food, display_name, term,
    estimate, std.error, statistic, p.value,
    p_fdr_BH, p_bonf,
    hazard_ratio, hr_ci_low, hr_ci_high,
    conf.low, conf.high, exposure_scale
  )

if (nrow(beta_results) != 15L ||
    anyDuplicated(beta_results$term) > 0L ||
    !setequal(beta_results$term, FOOD_VARS) ||
    any(!is.finite(beta_results$estimate)) ||
    anyNA(beta_results$estimate)) {
  stop_now(
    "The mutually adjusted Cox model did not return 15 finite beta estimates."
  )
}

beta_vector <- beta_results$estimate[
  match(FOOD_VARS, beta_results$term)
]
names(beta_vector) <- FOOD_VARS

beta_sum <- sum(beta_vector)
beta_abs_sum <- sum(abs(beta_vector))
beta_sum_tolerance <- max(1e-10, 1e-8 * beta_abs_sum)

if (!is.finite(beta_sum) || abs(beta_sum) <= beta_sum_tolerance) {
  stop_now(
    "The sum of the 15 beta coefficients is numerically zero or unstable. ",
    "The original diet_score = weighted_sum / sum(beta) formula cannot be ",
    "applied safely. Inspect beta_weight_audit.csv."
  )
}

beta_weight_audit <- beta_results %>%
  transmute(
    beta_order,
    group,
    food,
    term,
    beta = estimate,
    beta_direction = case_when(
      estimate > 0 ~ "positive",
      estimate < 0 ~ "negative",
      TRUE ~ "zero"
    ),
    normalized_beta_weight = estimate / beta_sum,
    normalized_weight_direction = case_when(
      estimate / beta_sum > 0 ~ "positive",
      estimate / beta_sum < 0 ~ "negative",
      TRUE ~ "zero"
    ),
    hazard_ratio,
    p_value = p.value,
    p_fdr_BH,
    p_bonf
  )

beta_weight_audit <- bind_rows(
  beta_weight_audit,
  tibble(
    beta_order = 16L,
    group = "SUM OF 15 BETA COEFFICIENTS",
    food = NA_character_,
    term = "sum_beta",
    beta = beta_sum,
    beta_direction = ifelse(beta_sum > 0, "positive_sum", "negative_sum"),
    normalized_beta_weight = 1,
    normalized_weight_direction = "sum_to_one",
    hazard_ratio = NA_real_,
    p_value = NA_real_,
    p_fdr_BH = NA_real_,
    p_bonf = NA_real_
  )
)

write_csv_utf8(
  beta_results,
  file.path(OUT_DIR, "beta_coefficients_training.csv")
)
write_csv_utf8(
  beta_weight_audit,
  file.path(OUT_DIR, "beta_weight_audit.csv")
)
write_csv_utf8(
  component_variation,
  file.path(AUDIT_DIR, "beta_component_variation.csv")
)
save(
  beta_results,
  file = file.path(OUT_DIR, "beta_results_depression_food_group.RData")
)

normalized_beta_weights <- beta_vector / beta_sum
beta_sign_pattern <- if (all(beta_vector <= 0) && any(beta_vector < 0)) {
  "non_positive"
} else if (all(beta_vector >= 0) && any(beta_vector > 0)) {
  "non_negative"
} else if (all(beta_vector == 0)) {
  "all_zero"
} else {
  "mixed_sign"
}
normalized_weights_nonnegative <- all(normalized_beta_weights >= -NUMERICAL_TOL)
normalized_weights_sum <- sum(normalized_beta_weights)

# Canonical QC/reporting name used by the downstream QC table and run summary.
# Keep this explicit alias so the value checked below is exactly the sum
# calculated from the 15 normalized beta weights above.
normalized_beta_weights_sum <- normalized_weights_sum

weighted_score_is_convex <- normalized_weights_nonnegative &&
  all(normalized_beta_weights <= 1 + NUMERICAL_TOL)

if (!normalized_weights_nonnegative) {
  warning(
    "The 15 continuous-component beta coefficients have mixed signs. ",
    "The requested weighted_sum/sum(beta) formula is retained, but the ",
    "normalized coefficients include negative weights and diet_score is ",
    "not a convex weighted average. Review beta_weight_audit.csv before ",
    "interpreting the composite score."
  )
}

beta_model_sample_summary <- tibble(
  analysis = "Mutually adjusted 15-component continuous-score Cox beta estimation",
  cohort = "Frozen Step_03_1_0 70% training cohort",
  n_training_rds = nrow(analysis_data),
  n_complete_case_beta_model = nrow(beta_model_data),
  events_beta_model = sum(beta_model_data$depression_status == 1, na.rm = TRUE),
  censored_beta_model = sum(beta_model_data$depression_status == 0, na.rm = TRUE),
  number_of_beta_coefficients = nrow(beta_results),
  sum_beta = beta_sum,
  sum_absolute_beta = beta_abs_sum,
  denominator_tolerance = beta_sum_tolerance,
  denominator_sign = ifelse(beta_sum > 0, "positive", "negative"),
  beta_sign_pattern = beta_sign_pattern,
  n_positive_beta = sum(beta_vector > 0),
  n_negative_beta = sum(beta_vector < 0),
  n_zero_beta = sum(beta_vector == 0),
  normalized_beta_weights_sum = normalized_weights_sum,
  normalized_weights_nonnegative = normalized_weights_nonnegative,
  weighted_score_is_convex_weighted_average = weighted_score_is_convex,
  weighted_score_interpretation = ifelse(
    weighted_score_is_convex,
    "Normalized beta weights are non-negative and sum to one.",
    "Mixed-sign normalized beta weights: formula retained, but score is not a convex weighted average."
  )
)
write_csv_utf8(
  beta_model_sample_summary,
  file.path(OUT_DIR, "beta_model_sample_summary.csv")
)

# -----------------------------------------------------------------------------
# 6. Calculate the original beta-weighted diet_score
# -----------------------------------------------------------------------------

message("\n[2/7] Constructing beta-weighted diet_score ...")

# This is the original user-specified formula:
# weighted_sum = sum(component_continuous_score * beta_i)
# diet_score   = weighted_sum / sum(beta_i)
#
# In contrast to the legacy na.rm=TRUE implementation, incomplete 15-component
# rows remain NA. This follows the frozen Step_04_1_2 rule: missing component
# scores are not imputed and a complete 15-component score is required.
weighted_sum <- rep(NA_real_, nrow(analysis_data))
diet_score <- rep(NA_real_, nrow(analysis_data))

if (any(complete_15)) {
  complete_matrix <- score_matrix[complete_15, , drop = FALSE]
  weighted_sum[complete_15] <- as.numeric(
    complete_matrix %*% beta_vector
  )
  diet_score[complete_15] <- weighted_sum[complete_15] / beta_sum
}

analysis_data$weighted_sum <- weighted_sum
analysis_data$diet_score <- diet_score

if (any(!is.finite(analysis_data$diet_score[complete_15]))) {
  stop_now("Non-finite beta-weighted diet_score values were generated.")
}
if (sum(complete_15) == 0L) {
  stop_now("No participant has complete data for all 15 continuous components.")
}
if (weighted_score_is_convex &&
    any(analysis_data$diet_score[complete_15] < -NUMERICAL_TOL |
        analysis_data$diet_score[complete_15] > 1 + NUMERICAL_TOL)) {
  stop_now(
    "The normalized beta weights are non-negative but the weighted score ",
    "escaped [0,1]; inspect the score matrix and beta normalization."
  )
}

# Training-derived distribution and tertile thresholds. The tertile cutpoints
# are frozen here and will be applied unchanged to the held-out test cohort.
score_values <- analysis_data$diet_score[
  is.finite(analysis_data$diet_score)
]
score_min <- min(score_values)
score_max <- max(score_values)
score_mean <- mean(score_values)
score_sd <- stats::sd(score_values)

if (!is.finite(score_min) || !is.finite(score_max) ||
    !is.finite(score_mean) || !is.finite(score_sd) ||
    score_max <= score_min || score_sd <= 0) {
  stop_now("The training beta-weighted diet_score has no usable variation.")
}

tertile_quantiles <- as.numeric(stats::quantile(
  score_values,
  probs = c(1 / 3, 2 / 3),
  na.rm = TRUE,
  names = FALSE,
  type = 7
))
tertile_q1 <- tertile_quantiles[1]
tertile_q2 <- tertile_quantiles[2]

if (!all(is.finite(c(tertile_q1, tertile_q2))) ||
    tertile_q1 >= tertile_q2) {
  stop_now(
    "Training beta-weighted diet_score does not support three distinct ",
    "tertiles without splitting tied values. Inspect its distribution."
  )
}

analysis_data$diet_score_tertile <- NA_character_
analysis_data$diet_score_tertile[complete_15] <- as.character(cut(
  analysis_data$diet_score[complete_15],
  breaks = c(-Inf, tertile_q1, tertile_q2, Inf),
  include.lowest = TRUE,
  right = TRUE,
  labels = c("T1", "T2", "T3")
))
analysis_data$diet_score_tertile <- factor(
  analysis_data$diet_score_tertile,
  levels = c("T1", "T2", "T3")
)
analysis_data$diet_score_tertile_num <- as.numeric(
  analysis_data$diet_score_tertile
)

# Preserve the original definition: 20% of the observed training score range.
range_20 <- 0.20 * (score_max - score_min)
if (!is.finite(range_20) || range_20 <= 0) {
  stop_now("The training 20%-of-range increment is invalid.")
}
analysis_data$diet_score_20 <- NA_real_
analysis_data$diet_score_20[complete_15] <-
  (analysis_data$diet_score[complete_15] - score_mean) / range_20

# Retain the original quartile variable for the supplementary baseline table;
# quartiles are descriptive only and are not part of the requested Cox models.
quartile_quantiles <- as.numeric(stats::quantile(
  score_values,
  probs = c(0.25, 0.50, 0.75),
  na.rm = TRUE,
  names = FALSE,
  type = 7
))
quartile_available <- all(is.finite(quartile_quantiles)) &&
  length(unique(quartile_quantiles)) == 3L

if (quartile_available) {
  analysis_data$diet_score_quartile <- NA_character_
  analysis_data$diet_score_quartile[complete_15] <- as.character(cut(
    analysis_data$diet_score[complete_15],
    breaks = c(-Inf, quartile_quantiles, Inf),
    include.lowest = TRUE,
    right = TRUE,
    labels = c("Q1", "Q2", "Q3", "Q4")
  ))
  analysis_data$diet_score_quartile <- factor(
    analysis_data$diet_score_quartile,
    levels = c("Q1", "Q2", "Q3", "Q4")
  )
} else {
  analysis_data$diet_score_quartile <- NA
  warning(
    "Quartile cutpoints contain ties; quartile baseline table will be skipped. ",
    "The requested tertile association analysis is unaffected."
  )
}

# Freeze all parameters needed for Step_04_2_2. No parameter is estimated in
# the held-out test cohort.
scaling_parameters <- tibble(
  parameter = c(
    "sum_beta",
    "sum_absolute_beta",
    "diet_score_min_training",
    "diet_score_max_training",
    "diet_score_mean_training",
    "diet_score_sd_training",
    "tertile_cutpoint_1_training",
    "tertile_cutpoint_2_training",
    "per20_increment_training",
    "quantile_type",
    "n_training_rds",
    "n_training_complete15",
    "n_training_association_model"
  ),
  value = c(
    beta_sum,
    beta_abs_sum,
    score_min,
    score_max,
    score_mean,
    score_sd,
    tertile_q1,
    tertile_q2,
    range_20,
    7,
    nrow(analysis_data),
    sum(complete_15),
    NA_real_
  ),
  definition = c(
    "Algebraic sum of the 15 mutually adjusted Cox beta coefficients",
    "Sum of absolute values of the 15 beta coefficients",
    "Minimum beta-weighted score among complete 15-component training participants",
    "Maximum beta-weighted score among complete 15-component training participants",
    "Mean beta-weighted score among complete 15-component training participants",
    "SD beta-weighted score among complete 15-component training participants",
    "Type-7 empirical 33.333rd percentile; upper boundary of T1",
    "Type-7 empirical 66.667th percentile; upper boundary of T2",
    "0.20 multiplied by the observed training score range",
    "R quantile type used for tertile thresholds",
    "Number of participants in the frozen Step_03_1_0 training RDS",
    "Number with all 15 frozen continuous 0-1 component scores observed",
    "Filled after the common complete-case association cohort is defined"
  )
)

# Participant-level training score output. Component scores are imported from
# Step_04_1_2 and have passed an independent frozen-function reconciliation.
participant_score_output <- analysis_data %>%
  select(
    all_of(ID_COL),
    all_of(FOOD_VARS),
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
  file.path(OUT_DIR, "beta_weighted_diet_score_training.csv")
)

# The exact frozen Step_04_1_2 parameter table was copied to
# continuous_scoring_parameters_used.csv during Section 3 input validation.

# -----------------------------------------------------------------------------
# 7. Define one common complete-case association cohort and fit Cox models
# -----------------------------------------------------------------------------

message("\n[3/7] Fitting continuous, tertile, trend, and per-20% Cox models ...")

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
  analysis_data[, association_vars, drop = FALSE]
)
association_data <- analysis_data[association_complete, , drop = FALSE]

if (nrow(association_data) == 0L ||
    sum(association_data$depression_status == 1, na.rm = TRUE) == 0L) {
  stop_now("No eligible complete-case training participants/events for association models.")
}
if (!identical(
  sort(association_data[[ID_COL]], method = "radix"),
  sort(beta_model_data[[ID_COL]], method = "radix")
)) {
  stop_now(
    "The beta-estimation cohort and diet-score association cohort differ. ",
    "The score construction/complete-case handling requires inspection."
  )
}
if (!all(c("T1", "T2", "T3") %in%
         as.character(unique(association_data$diet_score_tertile)))) {
  stop_now("All three training tertiles must be represented in the association cohort.")
}

tertile_counts <- association_data %>%
  group_by(diet_score_tertile) %>%
  summarise(
    total = n(),
    events = sum(depression_status == 1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    total_fmt = formatC(total, format = "d", big.mark = ","),
    events_fmt = formatC(events, format = "d", big.mark = ","),
    Events_Total = paste0(events_fmt, "/", total_fmt)
  )

if (nrow(tertile_counts) != 3L || any(tertile_counts$total == 0L)) {
  stop_now("Tertile distribution does not contain exactly three non-empty groups.")
}

fit_continuous <- fit_cox_model(
  make_survival_formula("diet_score", COVARS),
  association_data,
  "continuous_diet_score"
)

fit_tertile <- fit_cox_model(
  make_survival_formula("diet_score_tertile", COVARS),
  association_data,
  "diet_score_tertiles"
)

fit_trend <- fit_cox_model(
  make_survival_formula("diet_score_tertile_num", COVARS),
  association_data,
  "diet_score_tertile_trend"
)

fit_per20 <- fit_cox_model(
  make_survival_formula("diet_score_20", COVARS),
  association_data,
  "diet_score_per_20_percent_training_range"
)

# Continuous score: per one-unit increase.
continuous_row <- make_result_row(
  variable = "RWDID (per score increase)",
  term = "diet_score",
  fit = fit_continuous,
  data = association_data
)

# Tertile Cox model: T1 is the reference group, exactly as in the original code.
t1_row <- make_result_row(
  variable = "T1",
  term = NA_character_,
  fit = fit_tertile,
  data = association_data %>% filter(diet_score_tertile == "T1"),
  count_data = association_data %>% filter(diet_score_tertile == "T1"),
  reference = TRUE
)
t2_row <- make_result_row(
  variable = "T2",
  term = "diet_score_tertileT2",
  fit = fit_tertile,
  data = association_data %>% filter(diet_score_tertile == "T2"),
  count_data = association_data %>% filter(diet_score_tertile == "T2")
)
t3_row <- make_result_row(
  variable = "T3",
  term = "diet_score_tertileT3",
  fit = fit_tertile,
  data = association_data %>% filter(diet_score_tertile == "T3"),
  count_data = association_data %>% filter(diet_score_tertile == "T3")
)

# P for trend: T1/T2/T3 are coded 1/2/3, preserving the original approach.
trend_tidy <- extract_tidy_term(fit_trend, "diet_score_tertile_num")
trend_row <- tibble(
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

# Per 20% increment: 20% of the observed training score range.
per20_row <- make_result_row(
  variable = "Per 20% increment",
  term = "diet_score_20",
  fit = fit_per20,
  data = association_data
)

diet_score_all <- bind_rows(
  continuous_row,
  t1_row,
  t2_row,
  t3_row,
  trend_row,
  per20_row
) %>%
  mutate(
    model_n = nrow(association_data),
    model_events = sum(association_data$depression_status == 1, na.rm = TRUE),
    analysis_cohort = "Frozen 70% training"
  )

# Update the frozen scaling file with the final association sample size.
scaling_parameters$value[
  scaling_parameters$parameter == "n_training_association_model"
] <- nrow(association_data)

write_csv_utf8(
  scaling_parameters,
  file.path(OUT_DIR, "diet_score_scaling_parameters.csv")
)
write_csv_utf8(
  diet_score_all,
  file.path(OUT_DIR, "diet_score_association_results.csv")
)

# -----------------------------------------------------------------------------
# 8. Forest plot: retain the original forestplot layout and aesthetics
# -----------------------------------------------------------------------------

message("\n[4/7] Creating the original-style forest plot ...")

forest_final_result <- diet_score_all

mycolors <- cols4all::c4a("friendly13", 7)

# The original five-colour cycle and circle confidence-interval markers are
# retained. The P-for-trend row and T1 reference row have no CI marker.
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

model1_forestplot <- forestplot::forestplot(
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
  file = file.path(OUT_DIR, "diet_score_forestplot.pdf"),
  width = 15,
  height = 3
)
print(model1_forestplot)
grDevices::dev.off()

# -----------------------------------------------------------------------------
# 9. Beta coefficient heatmap: reversed PiYG green half with common numeric limits
# -----------------------------------------------------------------------------

message("\n[5/7] Creating the Beta coefficient heatmap with the reversed PiYG green palette ...")

beta_results_plot <- beta_results %>%
  mutate(
    variable = factor(
      display_name,
      levels = rev(FOOD_MAP$display_name)
    ),
    dummy = "estimate",
    estimate_label = formatC(estimate, format = "f", digits = 3)
  )

if (!all(is.finite(beta_results_plot$estimate))) {
  stop_now("Non-finite continuous Beta estimates cannot be plotted.")
}

# Read the already-estimated binary Betas only to retain common numeric
# limits across the binary and continuous heatmaps. The palette itself is the
# requested monotonic green half of PiYG: lower estimates are darker and
# higher estimates are lighter. No Beta coefficient is changed by plotting.
BINARY_BETA_FILE <- "./results/Step_04/Step_04_2_1/beta_coefficients_training.csv"
SHARED_BETA_SCALE_FILE <- "./results/Step_04/beta_heatmap_shared_scale.csv"

if (!file.exists(BINARY_BETA_FILE)) {
  stop_now(
    "Binary Beta coefficient file is required to establish the common heatmap scale: ",
    BINARY_BETA_FILE
  )
}

binary_beta_for_scale <- read.csv(
  BINARY_BETA_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_binary_beta_cols <- c("food", "estimate")
missing_binary_beta_cols <- setdiff(
  required_binary_beta_cols,
  names(binary_beta_for_scale)
)
if (length(missing_binary_beta_cols) > 0L) {
  stop_now(
    "Binary Beta coefficient file is missing columns: ",
    paste(missing_binary_beta_cols, collapse = ", ")
  )
}

if (nrow(binary_beta_for_scale) != 15L ||
    anyDuplicated(as.character(binary_beta_for_scale$food)) > 0L ||
    !setequal(as.character(binary_beta_for_scale$food), FOOD_MAP$food)) {
  stop_now(
    "Binary Beta coefficient file does not contain exactly the same frozen 15 components."
  )
}

binary_beta_for_scale <- binary_beta_for_scale[
  match(FOOD_MAP$food, as.character(binary_beta_for_scale$food)),
  ,
  drop = FALSE
]
binary_beta_for_scale$estimate <- suppressWarnings(
  as.numeric(as.character(binary_beta_for_scale$estimate))
)

if (any(!is.finite(binary_beta_for_scale$estimate))) {
  stop_now("Binary Beta estimates contain non-finite values.")
}

binary_beta_abs_max <- max(abs(binary_beta_for_scale$estimate))
continuous_beta_abs_max <- max(abs(beta_results_plot$estimate))
BETA_COLOR_LIMIT <- max(binary_beta_abs_max, continuous_beta_abs_max)

if (!is.finite(BETA_COLOR_LIMIT) || BETA_COLOR_LIMIT <= 0) {
  stop_now("The pooled binary/continuous Beta colour limit is invalid.")
}

beta_limits <- c(-BETA_COLOR_LIMIT, BETA_COLOR_LIMIT)
BETA_COLOR_BREAKS <- seq(
  -BETA_COLOR_LIMIT,
  BETA_COLOR_LIMIT,
  length.out = 5L
)

shared_beta_heatmap_scale <- tibble::tibble(
  palette = "rev(RColorBrewer::brewer.pal(11, \"PiYG\")[6:11])",
  palette_direction = "lower estimate = darker green; higher estimate = lighter green",
  scale_method = "symmetric pooled maximum absolute Beta limits across binary and continuous models; monotonic green-only palette",
  binary_beta_max_abs = binary_beta_abs_max,
  continuous_beta_max_abs = continuous_beta_abs_max,
  beta_color_lower = beta_limits[1],
  beta_color_midpoint = 0,
  beta_color_upper = beta_limits[2],
  n_legend_breaks = length(BETA_COLOR_BREAKS),
  figure_width_inches = 4.2,
  figure_height_inches = 4.2
)

dir.create(
  dirname(SHARED_BETA_SCALE_FILE),
  recursive = TRUE,
  showWarnings = FALSE
)
write_csv_utf8(
  shared_beta_heatmap_scale,
  SHARED_BETA_SCALE_FILE
)
write_csv_utf8(
  shared_beta_heatmap_scale,
  file.path(OUT_DIR, "beta_heatmap_shared_scale_used.csv")
)

# Requested green-only PiYG palette: smaller estimates are darker green,
# while numerically larger estimates become progressively lighter.
p_heatmap <- ggplot(
  beta_results_plot,
  aes(x = dummy, y = variable, fill = estimate)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = estimate_label),
    size = 3.5,
    fontface = "bold",
    color = "black"
  ) +
  scale_fill_gradientn(
    colours = rev(RColorBrewer::brewer.pal(11, "PiYG")[6:11]),
    limits = beta_limits,
    breaks = pretty(beta_limits, n = 4),
    oob = scales::squish,
    na.value = "grey90",
    name = "Estimate"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Mutually adjusted beta coefficients",
    subtitle = "Green: inverse association; magenta: positive association"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    axis.text.y = element_text(
      face = "bold",
      colour = "black"
    ),
    
    axis.title.x = element_text(
      face = "bold",
      colour = "black"
    ),
    
    axis.title.y = element_text(
      face = "bold",
      colour = "black"
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 14,
      colour = "black",
      hjust = 0.5
    ),
    
    plot.subtitle = element_text(
      size = 9,
      colour = "black",
      hjust = 0.5
    ),
    
    panel.grid = element_blank()
  )

# Export PDF
# Figure dimensions intentionally match the binary beta heatmap.
grDevices::pdf(
  file.path(OUT_DIR, "beta_results.pdf"),
  width = 4.2,
  height = 4.2
)

print(p_heatmap)
grDevices::dev.off()

# 另外颜色
p_heatmap <- ggplot(
  beta_results_plot,
  aes(x = dummy, y = variable, fill = estimate)
) +
  geom_tile(color = "white") +
  geom_text(
    aes(label = estimate_label),
    size = 3.5,
    fontface = "bold",
    color = "black"
  ) +
  scale_fill_gradientn(
    # PiYG purple-magenta palette
    colours = RColorBrewer::brewer.pal(11, "PiYG")[1:5],
    limits = beta_limits,
    breaks = pretty(beta_limits, n = 4),
    oob = scales::squish,
    na.value = "grey90",
    name = "Estimate"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Mutually adjusted beta coefficients",
    subtitle = "Darker purple: more negative coefficient"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    axis.text.y = element_text(
      face = "bold",
      colour = "black"
    ),
    
    axis.title.x = element_text(
      face = "bold",
      colour = "black"
    ),
    
    axis.title.y = element_text(
      face = "bold",
      colour = "black"
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 14,
      colour = "black",
      hjust = 0.5
    ),
    
    plot.subtitle = element_text(
      size = 9,
      colour = "black",
      hjust = 0.5
    ),
    
    panel.grid = element_blank()
  )

# Export PDF
grDevices::pdf(
  file.path(OUT_DIR, "beta_results_purple.pdf"),
  width = 4.2,
  height = 4.2
)

print(p_heatmap)
grDevices::dev.off()


if (!file.exists(SHARED_BETA_SCALE_FILE) ||
    !file.exists(file.path(OUT_DIR, "beta_heatmap_shared_scale_used.csv"))) {
  stop_now("Shared Beta heatmap scale file was not written successfully.")
}

# -----------------------------------------------------------------------------
# 10. Score distributions and cohort summaries
# -----------------------------------------------------------------------------

message("\n[6/7] Exporting score distributions, model diagnostics, and tables ...")

diet_score_distribution <- tibble(
  cohort = "Frozen 70% training",
  n_training_rds = nrow(analysis_data),
  n_complete_15_components = sum(complete_15),
  n_incomplete_15_components = sum(!complete_15),
  n_association_model = nrow(association_data),
  events_association_model = sum(
    association_data$depression_status == 1, na.rm = TRUE
  ),
  mean = mean(score_values),
  sd = stats::sd(score_values),
  median = stats::median(score_values),
  p25 = as.numeric(stats::quantile(score_values, 0.25, names = FALSE)),
  p75 = as.numeric(stats::quantile(score_values, 0.75, names = FALSE)),
  minimum = min(score_values),
  maximum = max(score_values),
  sum_beta = beta_sum,
  range_20 = range_20
)

write_csv_utf8(
  diet_score_distribution,
  file.path(OUT_DIR, "diet_score_distribution.csv")
)

diet_score_tertile_distribution <- analysis_data %>%
  filter(!is.na(diet_score_tertile)) %>%
  group_by(diet_score_tertile) %>%
  summarise(
    total = n(),
    events = sum(depression_status == 1, na.rm = TRUE),
    mean_diet_score = mean(diet_score),
    median_diet_score = median(diet_score),
    min_diet_score = min(diet_score),
    max_diet_score = max(diet_score),
    .groups = "drop"
  ) %>%
  mutate(
    Events_Total = paste0(
      formatC(events, format = "d", big.mark = ","),
      "/",
      formatC(total, format = "d", big.mark = ",")
    )
  )

write_csv_utf8(
  diet_score_tertile_distribution,
  file.path(OUT_DIR, "diet_score_tertile_distribution.csv")
)

component_score_distribution <- bind_rows(lapply(seq_len(nrow(FOOD_MAP)), function(i) {
  v <- FOOD_MAP$model_var[i]
  x <- analysis_data[[v]]
  observed <- is.finite(x)
  n_obs <- sum(observed)
  x_obs <- x[observed]
  n0 <- sum(abs(x_obs) <= NUMERICAL_TOL)
  n_between <- sum(x_obs > NUMERICAL_TOL & x_obs < 1 - NUMERICAL_TOL)
  n1 <- sum(abs(x_obs - 1) <= NUMERICAL_TOL)

  tibble(
    group = FOOD_MAP$group[i],
    food = FOOD_MAP$food[i],
    display_name = FOOD_MAP$display_name[i],
    n_training = length(x),
    n_missing = sum(!observed),
    n_scored = n_obs,
    n_score_0 = n0,
    n_score_between_0_1 = n_between,
    n_score_1 = n1,
    pct_score_0_among_scored = ifelse(n_obs > 0, 100 * n0 / n_obs, NA_real_),
    pct_score_between_0_1_among_scored =
      ifelse(n_obs > 0, 100 * n_between / n_obs, NA_real_),
    pct_score_1_among_scored = ifelse(n_obs > 0, 100 * n1 / n_obs, NA_real_),
    mean_score = ifelse(n_obs > 0, mean(x_obs), NA_real_),
    sd_score = ifelse(n_obs > 1, stats::sd(x_obs), NA_real_),
    median_score = ifelse(n_obs > 0, stats::median(x_obs), NA_real_),
    q25_score = ifelse(n_obs > 0, unname(stats::quantile(x_obs, .25)), NA_real_),
    q75_score = ifelse(n_obs > 0, unname(stats::quantile(x_obs, .75)), NA_real_),
    minimum_score = ifelse(n_obs > 0, min(x_obs), NA_real_),
    maximum_score = ifelse(n_obs > 0, max(x_obs), NA_real_),
    n_unique_scores = length(unique(x_obs))
  )
}))

write_csv_utf8(
  component_score_distribution,
  file.path(OUT_DIR, "continuous_component_score_distribution.csv")
)

# Cox proportional-hazards diagnostics for the beta model and four association
# models. These diagnostics do not change the model specifications.
ph_diagnostics <- bind_rows(
  safe_cox_zph(fit_beta, "mutually_adjusted_beta_model"),
  safe_cox_zph(fit_continuous, "continuous_diet_score"),
  safe_cox_zph(fit_tertile, "diet_score_tertiles"),
  safe_cox_zph(fit_trend, "diet_score_tertile_trend"),
  safe_cox_zph(fit_per20, "diet_score_per_20_percent_range")
)

write_csv_utf8(
  ph_diagnostics,
  file.path(OUT_DIR, "cox_ph_diagnostics.csv")
)

# Baseline characteristics tables from the original script are retained for
# the training cohort. They are descriptive only and do not alter the Cox
# models. If optional table packages or source variables are unavailable, the
# primary score/association outputs remain valid and the omission is recorded.
table1_status <- "NOT_RUN"
table1_reason <- ""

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

if (requireNamespace("gtsummary", quietly = TRUE) &&
    requireNamespace("flextable", quietly = TRUE) &&
    all(table1_vars %in% names(association_data))) {

  table_data <- association_data %>%
    mutate(
      depression_status_label = factor(
        ifelse(depression_status == 1, "Depression", "No depression"),
        levels = c("No depression", "Depression")
      )
    )

  if (all(as.character(table_data$sex) %in% c("Male", "Female"))) {
    table_data$sex <- factor(
      as.character(table_data$sex),
      levels = c("Male", "Female")
    )
  }
  if (all(as.character(table_data$bmi_group) %in% c(
    "Underweight (<18.5)",
    "Normal weight (18.5 to <25)",
    "Overweight (25 to <30)",
    "Obese (>=30)"
  ))) {
    table_data$bmi_group <- factor(
      as.character(table_data$bmi_group),
      levels = c(
        "Underweight (<18.5)",
        "Normal weight (18.5 to <25)",
        "Overweight (25 to <30)",
        "Obese (>=30)"
      )
    )
  }
  if (all(as.character(table_data$household_income) %in%
          c("Low", "Middle", "High"))) {
    table_data$household_income <- factor(
      as.character(table_data$household_income),
      levels = c("Low", "Middle", "High")
    )
  }

  table1_labels <- list(
    age_food ~ "Age, year, median (IQR)",
    follow_up_years ~ "Follow-up, years, median (IQR)",
    sex ~ "Sex, no. (%)",
    ethnicity ~ "Ethnicity, no. (%)",
    education_attainment ~ "Education attainment",
    career ~ "Employment status, no. (%)",
    twnsend ~ "Townsend deprivation index",
    energy_intake ~ "Energy intake, KJ/day",
    smoking_status ~ "Smoking status, no. (%)",
    drink_status ~ "Drinking status, no. (%)",
    bmi_group ~ "BMI category (kg/m2), no. (%)",
    household_income ~ "Family income, no. (%)",
    physical_activity_proup ~ "Physical activity, no. (%)",
    sedentary_group ~ "Sedentary behavior, no. (%)",
    central_obesity ~ "Central obesity, no. (%)",
    triglycerides ~ "High triglycerides, no. (%)",
    hdl_cholesterol ~ "Low HDL, no. (%)",
    hypertension_status_final ~ "Hypertension, no. (%)",
    t2diabetes_status_final ~ "Diabetes, no. (%)",
    dyslipidemia_status_final ~ "Dyslipidemia, no. (%)",
    cvd_status_final ~ "CVD, no. (%)",
    all_cancer_status_final ~ "Cancer, no. (%)"
  )

  make_table1 <- function(data, by_var) {
    # Retain the original Table 1 continuous2 specification.
    type_spec <- list(
      c(age_food, follow_up_years, education_attainment, twnsend, energy_intake) ~
        "continuous2"
    )

    tbl <- gtsummary::tbl_summary(
      data = data,
      by = by_var,
      include = all_of(table1_vars),
      label = table1_labels,
      type = type_spec,
      digits = all_continuous() ~ 2,
      statistic = list(
        all_continuous() ~ c("{mean} ({sd})", "{median} ({p25}, {p75})")
      ),
      missing = "no"
    ) %>%
      gtsummary::add_overall() %>%
      gtsummary::add_n(
        statistic = "{N_nonmiss}",
        col_label = "**N**",
        footnote = TRUE
      )
    tbl
  }

  tryCatch({
    tbl_depression <- make_table1(table_data, "depression_status_label")
    ft_depression <- gtsummary::as_flex_table(tbl_depression)
    flextable::save_as_docx(
      "Table 1" = ft_depression,
      path = file.path(OUT_DIR, "Table_1_baseline_by_depression.docx")
    )

    tbl_tertile <- make_table1(table_data, "diet_score_tertile")
    ft_tertile <- gtsummary::as_flex_table(tbl_tertile)
    flextable::save_as_docx(
      "Table 1" = ft_tertile,
      path = file.path(OUT_DIR, "Table_1_baseline_by_tertile.docx")
    )

    if (quartile_available) {
      tbl_quartile <- make_table1(table_data, "diet_score_quartile")
      ft_quartile <- gtsummary::as_flex_table(tbl_quartile)
      flextable::save_as_docx(
        "Table 1" = ft_quartile,
        path = file.path(OUT_DIR, "Table_1_baseline_by_quartile.docx")
      )
    }

    table1_status <- "COMPLETED"
  }, error = function(e) {
    table1_status <<- "FAILED_OPTIONAL_TABLES"
    table1_reason <<- conditionMessage(e)
    warning(
      "Baseline Table 1 export failed; core Cox and forestplot outputs ",
      "have already been generated. Reason: ", table1_reason
    )
  })

} else {
  table1_status <- "SKIPPED_OPTIONAL_TABLES"
  table1_reason <- paste0(
    "Missing gtsummary/flextable package or baseline variables: ",
    paste(setdiff(table1_vars, names(association_data)), collapse = ", ")
  )
}

# Save compact analysis data and model objects for exact reproducibility.
analysis_data_export <- association_data %>%
  select(
    all_of(ID_COL),
    depression_time,
    depression_status,
    all_of(FOOD_VARS),
    all_of(COVARS),
    n_components_scored,
    RWDID_total_score_complete15,
    weighted_sum,
    diet_score,
    diet_score_tertile,
    diet_score_tertile_num,
    diet_score_20
  )

saveRDS(
  analysis_data_export,
  file.path(OUT_DIR, "diet_score_analysis_data.rds")
)

saveRDS(
  list(
    beta_model = fit_beta,
    continuous_model = fit_continuous,
    tertile_model = fit_tertile,
    trend_model = fit_trend,
    per20_model = fit_per20,
    beta_results = beta_results,
    beta_vector = beta_vector,
    beta_sum = beta_sum,
    tertile_cutpoints = c(T1_upper = tertile_q1, T2_upper = tertile_q2),
    per20_increment = range_20,
    score_mean = score_mean,
    score_min = score_min,
    score_max = score_max,
    id_column = ID_COL,
    food_map = FOOD_MAP,
    covariates = COVARS
  ),
  file.path(OUT_DIR, "diet_score_models.rds")
)

# -----------------------------------------------------------------------------
# 11. Final QC gate and run summary
# -----------------------------------------------------------------------------

message("\n[7/7] Running final QC gate ...")

continuous_score_values <- as.matrix(
  continuous_score_aligned[, SCORE_COLS, drop = FALSE]
)
storage.mode(continuous_score_values) <- "numeric"
continuous_score_values_finite <- continuous_score_values[is.finite(continuous_score_values)]

final_qc <- tibble(
  check = c(
    "frozen_manifest_seed_matches_20261103",
    "frozen_manifest_training_fraction_matches_70_percent",
    "frozen_manifest_training_n_matches_76578",
    "frozen_manifest_test_n_matches_32819",
    "training_RDS_exactly_matches_manifest_training_IDs",
    "test_participants_excluded_from_training_RDS",
    "continuous_parameter_file_contains_exact_15_components",
    "continuous_frozen_spec_version_matches_final_Step_04_1_2",
    "continuous_spec_is_training_derived",
    "continuous_score_file_exactly_matches_training_IDs",
    "continuous_score_file_contains_training_rows_only",
    "all_15_imported_scores_match_frozen_continuous_functions",
    "all_component_scores_are_within_0_1_or_NA",
    "continuous_total_equals_sum_of_15_components",
    "continuous_mean_equals_total_divided_by_15",
    "refined_grains_uses_exploratory_3_servings_anchor",
    "all_15_continuous_components_have_variation",
    "all_15_beta_coefficients_estimated",
    "all_15_beta_coefficients_are_finite",
    "normalized_beta_weights_sum_to_one",
    "beta_weight_sign_structure_is_explicitly_audited",
    "original_sum_beta_denominator_is_numerically_stable",
    "beta_weighted_score_only_calculated_for_complete_15_components",
    "convex_weighted_score_respects_0_1_range_when_applicable",
    "beta_model_and_association_model_use_same_training_participants",
    "training_tertiles_have_three_nonempty_groups",
    "per20_training_increment_is_positive_and_finite",
    "continuous_tertile_trend_and_per20_models_fitted",
    "forestplot_file_exists",
    "beta_heatmap_file_exists",
    "beta_coefficients_file_exists",
    "participant_beta_weighted_score_file_exists",
    "scaling_parameters_file_exists",
    "continuous_score_distribution_file_exists",
    "continuous_scoring_parameters_used_file_exists",
    "continuous_score_input_reconciliation_audit_exists",
    "beta_weight_audit_file_exists",
    "beta_model_sample_summary_file_exists",
    "cross_scheme_beta_sample_audit_file_exists",
    "cross_scheme_beta_sample_ID_difference_file_exists",
    "shared_beta_heatmap_scale_file_exists",
    "analysis_data_RDS_exists",
    "model_RDS_exists"
  ),
  status = c(
    unique(split_manifest$split_seed) == EXPECTED_SPLIT_SEED,
    abs(unique(split_manifest$training_fraction) - EXPECTED_TRAIN_PROP) <= 1e-12,
    length(training_ids) == EXPECTED_TRAIN_N,
    length(test_ids) == EXPECTED_TEST_N,
    identical(training_ids_observed, training_ids),
    length(intersect(training_ids_observed, test_ids)) == 0L,
    nrow(continuous_parameters) == 15L &&
      identical(as.character(continuous_parameters$food), FOOD_MAP$food),
    identical(as.character(continuous_spec$version), EXPECTED_CONTINUOUS_SPEC_VERSION),
    continuous_spec_training_derived,
    identical(continuous_score_ids, training_ids),
    all(as.character(continuous_score_data$split) == "training"),
    all(score_reconciliation$score_exactly_reconciled) &&
      all(score_reconciliation$intake_exactly_reconciled),
    all(continuous_score_values_finite >= -NUMERICAL_TOL &
          continuous_score_values_finite <= 1 + NUMERICAL_TOL),
    same_numeric_with_na(
      reconstructed_total,
      continuous_score_aligned$RWDID_continuous_total_15,
      NUMERICAL_TOL
    ),
    same_numeric_with_na(
      reconstructed_mean,
      continuous_score_aligned$RWDID_continuous_mean_15,
      NUMERICAL_TOL
    ),
    as.character(refined_row$score_type[1]) == "adequacy" &&
      abs(as.numeric(refined_row$target_low[1]) - 3) <= NUMERICAL_TOL,
    nrow(component_variation) == 15L &&
      all(component_variation$n_unique >= 2L) &&
      all(is.finite(component_variation$sd) & component_variation$sd > 0),
    nrow(beta_results) == 15L,
    all(is.finite(beta_results$estimate)),
    is.finite(normalized_beta_weights_sum) &&
      abs(normalized_beta_weights_sum - 1) <= NUMERICAL_TOL,
    nrow(beta_weight_audit) == 16L &&
      all(is.finite(beta_weight_audit$normalized_beta_weight[beta_weight_audit$beta_order <= 15L])),
    is.finite(beta_sum) && abs(beta_sum) > beta_sum_tolerance,
    all(is.na(analysis_data$diet_score[!complete_15])) &&
      all(is.finite(analysis_data$diet_score[complete_15])),
    !weighted_score_is_convex ||
      all(analysis_data$diet_score[complete_15] >= -NUMERICAL_TOL &
            analysis_data$diet_score[complete_15] <= 1 + NUMERICAL_TOL),
    identical(
      sort(association_data[[ID_COL]], method = "radix"),
      sort(beta_model_data[[ID_COL]], method = "radix")
    ),
    nrow(tertile_counts) == 3L && all(tertile_counts$total > 0L),
    is.finite(range_20) && range_20 > 0,
    all(c(
      "diet_score", "diet_score_tertile", "diet_score_tertile_num",
      "diet_score_20"
    ) %in% names(association_data)),
    file.exists(file.path(OUT_DIR, "diet_score_forestplot.pdf")),
    file.exists(file.path(OUT_DIR, "beta_results.pdf")),
    file.exists(file.path(OUT_DIR, "beta_coefficients_training.csv")),
    file.exists(file.path(OUT_DIR, "beta_weighted_diet_score_training.csv")),
    file.exists(file.path(OUT_DIR, "diet_score_scaling_parameters.csv")),
    file.exists(file.path(OUT_DIR, "continuous_component_score_distribution.csv")),
    file.exists(file.path(OUT_DIR, "continuous_scoring_parameters_used.csv")),
    file.exists(file.path(AUDIT_DIR, "continuous_score_input_reconciliation.csv")),
    file.exists(file.path(OUT_DIR, "beta_weight_audit.csv")),
    file.exists(file.path(OUT_DIR, "beta_model_sample_summary.csv")),
    file.exists(file.path(AUDIT_DIR, "beta_model_sample_cross_scheme_reconciliation.csv")),
    file.exists(file.path(AUDIT_DIR, "beta_model_sample_cross_scheme_ID_differences.csv")),
    file.exists(file.path(OUT_DIR, "beta_heatmap_shared_scale_used.csv")) &&
      file.exists(SHARED_BETA_SCALE_FILE),
    file.exists(file.path(OUT_DIR, "diet_score_analysis_data.rds")),
    file.exists(file.path(OUT_DIR, "diet_score_models.rds"))
  ),
  detail = c(
    paste0("seed=", unique(split_manifest$split_seed)),
    paste0("training_fraction=", unique(split_manifest$training_fraction)),
    paste0("training_n=", length(training_ids)),
    paste0("test_n=", length(test_ids)),
    paste0("training_RDS_n=", nrow(training_data)),
    paste0("training/test ID overlap=", length(intersect(training_ids_observed, test_ids))),
    paste0("continuous parameter rows=", nrow(continuous_parameters)),
    paste0("continuous spec version=", continuous_spec$version),
    paste0("no_beta_weighting=", continuous_spec$no_beta_weighting,
           "; test_outcomes_used_to_define_score=",
           continuous_spec$test_outcomes_used_to_define_score),
    paste0("continuous score rows=", nrow(continuous_score_data)),
    "Every row in the imported score file is labelled training",
    paste0(
      "components reconciled=", sum(score_reconciliation$score_exactly_reconciled),
      "/15; mismatches=0"
    ),
    paste0(
      "observed score range=",
      if (length(continuous_score_values_finite)) {
        paste0(
          format(min(continuous_score_values_finite), digits = 8), " to ",
          format(max(continuous_score_values_finite), digits = 8)
        )
      } else "no observed values"
    ),
    "Imported 0-15 total exactly reconstructs from the 15 component scores",
    "Imported 0-1 mean exactly reconstructs as total/15",
    "Refined grains exploratory adequacy score anchored at 3 servings/day",
    paste0(
      "components with variation=", sum(component_variation$n_unique >= 2L),
      "/15"
    ),
    paste0("estimated beta coefficients=", nrow(beta_results)),
    paste0("minimum/maximum beta=", min(beta_vector), "/", max(beta_vector)),
    paste0("normalized beta-weight sum=", format(normalized_beta_weights_sum, digits = 12)),
    paste0(
      "beta sign pattern=", beta_sign_pattern,
      "; convex weighted average=", weighted_score_is_convex
    ),
    paste0("sum_beta=", format(beta_sum, digits = 12)),
    paste0(
      "complete15=", sum(complete_15),
      "; incomplete15=", sum(!complete_15)
    ),
    if (weighted_score_is_convex) "Convex weighted score lies within [0,1]" else
      "Not applicable: mixed-sign normalized weights can yield scores outside [0,1]",
    paste0(
      "beta model n=", nrow(beta_model_data),
      "; association n=", nrow(association_data)
    ),
    paste0("T1/T2/T3 n=", paste(tertile_counts$total, collapse = "/")),
    paste0("range_20=", format(range_20, digits = 12)),
    "All four requested association model specifications are present",
    "diet_score_forestplot.pdf",
    "beta_results.pdf (reversed PiYG green half; lower estimates darker, higher estimates lighter)",
    "beta_coefficients_training.csv",
    "beta_weighted_diet_score_training.csv",
    "diet_score_scaling_parameters.csv",
    "continuous_component_score_distribution.csv",
    "continuous_scoring_parameters_used.csv",
    "audit/continuous_score_input_reconciliation.csv",
    "beta_weight_audit.csv",
    "beta_model_sample_summary.csv",
    paste0(
      "binary/continuous Beta IDs identical=", cross_scheme_beta_ids_identical,
      "; binary N=", length(binary_beta_ids_for_audit),
      "; continuous N=", length(continuous_beta_ids_for_audit)
    ),
    paste0(
      "cross-scheme participant ID differences=", nrow(cross_scheme_id_differences)
    ),
    paste0(
      "shared Beta heatmap limits=",
      paste(format(beta_limits, digits = 8), collapse = " to ")
    ),
    "diet_score_analysis_data.rds",
    "diet_score_models.rds"
  )
)

write_csv_utf8(final_qc, file.path(OUT_DIR, "analysis_QC.csv"))

if (any(!final_qc$status)) {
  print(final_qc %>% filter(!status))
  stop_now("STOP: One or more final training-set QC checks failed.")
}

# README for the corresponding held-out validation analysis.
readme_lines <- c(
  "STEP_04_2_3 TRAINING BETA-WEIGHTED CONTINUOUS RWDID ANALYSIS",
  "",
  "Cohort and frozen inputs:",
  paste0("- Split manifest: ", SPLIT_MANIFEST_FILE),
  paste0("- Frozen training RDS: ", TRAIN_RDS),
  paste0("- Step_04_1_2 continuous score file: ", CONTINUOUS_SCORE_FILE),
  paste0("- Frozen continuous parameters: ", CONTINUOUS_PARAMETERS_FILE),
  paste0("- Frozen continuous specification: ", CONTINUOUS_SPEC_FILE),
  paste0("- Split seed: ", EXPECTED_SPLIT_SEED),
  paste0("- Training participants: ", nrow(training_data)),
  paste0("- Held-out test participants: ", length(test_ids)),
  "",
  "Scoring and beta estimation:",
  "- The exact 15 continuous component scores (each 0-1) are imported from",
  "  Step_04_1_2_CONTINUOUS_PROPORTIONAL_SCORING_COLIZZI_ADAPTED (finalized).",
  "- Green leafy vegetables and high-fat dairy are excluded.",
  "- Fruit juices and water are included.",
  "- The 15 imported scores are independently reconstructed from the frozen",
  "  Step_04_1_2 parameter table and raw training intakes for input QC only.",
  "- No scoring threshold, component direction, or score parameter is refitted.",
  "- The 15 beta coefficients are estimated by one mutually adjusted Model 2",
  "  Cox model in the frozen 70% training cohort only.",
  "- Each beta is the adjusted log-HR per 1.0-unit increase in its continuous",
  "  component score (the component score range is 0-1).",
  "- FDR-BH and Bonferroni-adjusted P values are reported for the 15 betas.",
  "- The original formula is retained exactly:",
  "  weighted_sum = sum(continuous_component_score * beta)",
  "  diet_score = weighted_sum / sum(beta).",
  "- The normalized beta weights are exported in beta_weight_audit.csv.",
  "- If beta coefficients have mixed signs, normalized weights include negative",
  "  values; the formula is retained but the resulting score is not a convex",
  "  weighted average. This condition is explicitly reported for interpretation.",
  "- Missing component scores remain NA; no missing component is imputed.",
  "",
  "Association analyses:",
  "- Continuous beta-weighted RWDID (per score increase).",
  "- Tertiles T1/T2/T3; T1 is the reference.",
  "- P for trend uses tertile codes 1/2/3.",
  "- Per 20% increment is 20% of the observed training score range.",
  "- All association models use the original 21 Model 2 covariates.",
  "- The forestplot layout, markers, axis ticks, and dimensions retain the",
  "  original uploaded script's style.",
  "- The beta heatmap uses the reversed green half of the PiYG palette.",
  "  Lower estimates are darker green and higher estimates are lighter green.",
  "  Numeric limits remain pooled across binary and continuous Beta models.",
  "- Binary/continuous Beta complete-case participant IDs are cross-audited.",
  "",
  "Frozen parameters for the subsequent validation analysis:",
  "- beta_coefficients_training.csv",
  "- beta_weight_audit.csv (includes normalized beta weights)",
  "- diet_score_scaling_parameters.csv",
  "- continuous_scoring_parameters_used.csv",
  "Apply these parameters unchanged to the held-out test cohort.",
  "Do not re-estimate beta coefficients, tertile cutpoints, or the per-20%",
  "increment in the validation script.",
  "",
  paste0("Beta sign pattern: ", beta_sign_pattern),
  paste0("Normalized weights non-negative: ", normalized_weights_nonnegative),
  paste0("Weighted score is a convex weighted average: ", weighted_score_is_convex),
  paste0("Baseline Table 1 status: ", table1_status),
  if (nzchar(table1_reason)) paste0("Baseline Table 1 note: ", table1_reason) else "",
  "",
  "Core outputs:",
  "- beta_coefficients_training.csv",
  "- beta_weight_audit.csv",
  "- beta_weighted_diet_score_training.csv",
  "- diet_score_association_results.csv",
  "- diet_score_forestplot.pdf",
  "- beta_results.pdf",
  "- beta_heatmap_shared_scale_used.csv",
  "- audit/beta_model_sample_cross_scheme_reconciliation.csv",
  "- diet_score_scaling_parameters.csv",
  "- diet_score_distribution.csv",
  "- diet_score_tertile_distribution.csv",
  "- continuous_component_score_distribution.csv",
  "- continuous_scoring_parameters_used.csv",
  "- cox_ph_diagnostics.csv",
  "- diet_score_analysis_data.rds",
  "- diet_score_models.rds",
  "- analysis_QC.csv"
)
writeLines(
  readme_lines[nzchar(readme_lines)],
  con = file.path(OUT_DIR, "README.txt"),
  useBytes = TRUE
)

cat("\n============================================================\n")
cat("STEP_04_2_1 TRAINING BETA-WEIGHTED CONTINUOUS RWDID ANALYSIS COMPLETED\n")
cat("Cohort: exact frozen Step_03_1_0 70% training RDS\n")
cat("Training N: ", nrow(training_data), "\n", sep = "")
cat("Beta-model N: ", nrow(beta_model_data), "\n", sep = "")
cat(
  "Beta-model events: ",
  sum(beta_model_data$depression_status == 1, na.rm = TRUE),
  "\n",
  sep = ""
)
cat("Final components: 15 continuous scores (each 0-1), Step_04_1_2 frozen\n")
cat("Beta coefficients: 15, mutually adjusted Model 2 Cox, training only\n")
cat("Beta sign pattern: ", beta_sign_pattern, "\n", sep = "")
cat("Normalized beta weights sum: ", format(normalized_beta_weights_sum, digits = 12), "\n", sep = "")
cat("Convex weighted average: ", weighted_score_is_convex, "\n", sep = "")
cat("Sum beta denominator: ", format(beta_sum, digits = 12), "\n", sep = "")
cat("Complete 15-component scores: ", sum(complete_15), "\n", sep = "")
cat("Association-model N: ", nrow(association_data), "\n", sep = "")
cat("Association-model events: ",
    sum(association_data$depression_status == 1, na.rm = TRUE), "\n", sep = "")
cat("Analyses: continuous / tertiles / P for trend / per 20% increment\n")
cat("Validation parameters frozen: beta / tertile cutpoints / per20 scale\n")
cat("Forest plot: ", file.path(OUT_DIR, "diet_score_forestplot.pdf"), "\n", sep = "")
cat("Beta heatmap: ", file.path(OUT_DIR, "beta_results.pdf"), "\n", sep = "")
cat("Shared Beta heatmap scale: ", SHARED_BETA_SCALE_FILE, "\n", sep = "")
cat(
  "Binary/continuous Beta sample IDs identical: ",
  cross_scheme_beta_ids_identical, "\n", sep = ""
)
cat("QC: ", file.path(OUT_DIR, "analysis_QC.csv"), "\n", sep = "")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("============================================================\n")

# =============================================================================
# ADD-ON: CONTINUOUS BETA-WEIGHTED RWDID RESTRICTED CUBIC SPLINE (RCS)
#
# This block is appended after all existing Step_04_2_3 outputs and does not
# modify/re-estimate the continuous component scores, beta coefficients,
# weighted RWDID, prespecified Cox models, scaling parameters, or prior QC.
# Three RCS knots and the reference value are estimated in the training
# association cohort and exported unchanged for the held-out test validation.
# A publication-ready Table 1 is generated in the final add-on block below.
# =============================================================================

message("\n[ADDED RCS] Fitting the continuous beta-weighted RWDID training RCS model ...")

if (!requireNamespace("rms", quietly = TRUE)) {
  stop_now("Package 'rms' is required for the additional continuous RWDID RCS analysis.")
}

fit_continuous_rwdid_rcs_addon <- function(data, knots = NULL,
                                           reference_value,
                                           cohort_label, file_prefix) {
  required_rcs_cols <- c(
    "depression_time", "depression_status", "diet_score", COVARS
  )
  missing_rcs_cols <- setdiff(required_rcs_cols, names(data))
  if (!is.data.frame(data) || length(missing_rcs_cols) > 0L) {
    stop_now(
      "RCS input data are missing required variables: ",
      paste(missing_rcs_cols, collapse = ", ")
    )
  }
  if (nrow(data) < 100L ||
      sum(data$depression_status == 1, na.rm = TRUE) < 20L) {
    stop_now("Insufficient observations/events for the additional continuous RWDID RCS model.")
  }
  if (!is.numeric(data$diet_score) ||
      any(!is.finite(data$diet_score)) ||
      length(unique(data$diet_score)) < 4L) {
    stop_now("The continuous RWDID values are not suitable for a 3-knot RCS model.")
  }
  if (length(reference_value) != 1L ||
      !is.finite(reference_value)) {
    stop_now("The frozen continuous RWDID RCS reference value is not finite.")
  }

  # Build datadist only from variables actually used in this RCS model.
  # This avoids warnings from unrelated constant audit/metadata columns.
  rcs_datadist_vars <- unique(c("diet_score", COVARS))
  ddist_data <- data[, rcs_datadist_vars, drop = FALSE]
  ddist <- rms::datadist(ddist_data)

  if (!"diet_score" %in% colnames(ddist$limits)) {
    stop_now("rms::datadist did not retain the continuous RWDID variable.")
  }
  ddist$limits["Adjust to", "diet_score"] <- reference_value

  # rms::Design() resolves options(datadist = "<object name>") from an
  # environment on the search path. A function-local object is not sufficient.
  # Register a temporary object in .GlobalEnv and restore the prior option/object
  # on exit, including when model fitting raises an error.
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

  if (is.null(knots)) {
    rcs_term <- "rms::rcs(diet_score, 3)"
  } else {
    knots <- as.numeric(knots)
    if (length(knots) != 3L ||
        any(!is.finite(knots)) ||
        is.unsorted(knots, strictly = TRUE)) {
      stop_now("The frozen continuous RWDID RCS knots must be three finite, strictly increasing values.")
    }
    knots_text <- paste(
      format(knots, digits = 17, scientific = FALSE, trim = TRUE),
      collapse = ", "
    )
    rcs_term <- paste0("rms::rcs(diet_score, c(", knots_text, "))")
  }

  rcs_formula <- stats::as.formula(
    paste0(
      "survival::Surv(depression_time, depression_status == 1) ~ ",
      rcs_term,
      " + ",
      paste(COVARS, collapse = " + ")
    )
  )

  fit <- rms::cph(
    rcs_formula,
    data = data,
    x = TRUE,
    y = TRUE
  )

  if (is.null(knots)) {
    if (is.null(fit$Design$parms$diet_score)) {
      stop_now("Could not recover the three RCS knots from the continuous RWDID training model.")
    }
    knots <- as.numeric(fit$Design$parms$diet_score)
  }
  if (length(knots) != 3L ||
      any(!is.finite(knots)) ||
      is.unsorted(knots, strictly = TRUE)) {
    stop_now("The fitted continuous RWDID RCS model did not yield three valid knots.")
  }

  anova_tab <- as.data.frame(stats::anova(fit))
  anova_rows <- trimws(rownames(anova_tab))
  p_col <- names(anova_tab)[tolower(names(anova_tab)) == "p"]
  if (length(p_col) != 1L) {
    p_col <- grep("p", names(anova_tab), ignore.case = TRUE, value = TRUE)[1]
  }
  if (length(p_col) != 1L || is.na(p_col) || !nzchar(p_col)) {
    stop_now("Could not identify the P-value column in the continuous RWDID rms ANOVA table.")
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
    stop_now("Could not identify the overall continuous RWDID term in the rms ANOVA table.")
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
    stop_now("The continuous RWDID RCS prediction table is incomplete or non-finite.")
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
    knot_1 = knots[1],
    knot_2 = knots[2],
    knot_3 = knots[3],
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

RWDID_RCS_REFERENCE_TRAINING <- stats::median(
  association_data$diet_score,
  na.rm = TRUE
)

rcs_training_addon <- fit_continuous_rwdid_rcs_addon(
  data = association_data,
  knots = NULL,
  reference_value = RWDID_RCS_REFERENCE_TRAINING,
  cohort_label = "UK Biobank - Training cohort",
  file_prefix = file.path(PLOT_DIR, "RWDID_RCS_training")
)

RWDID_RCS_KNOTS_TRAINING <- rcs_training_addon$knots
RCS_KNOTS_FILE <- file.path(OUT_DIR, "RWDID_RCS_knots_training.csv")
write_csv_utf8(
  tibble::tibble(
    knot_order = seq_along(RWDID_RCS_KNOTS_TRAINING),
    knot_value = RWDID_RCS_KNOTS_TRAINING,
    reference_value_training = RWDID_RCS_REFERENCE_TRAINING
  ),
  RCS_KNOTS_FILE
)
saveRDS(
  rcs_training_addon$fit,
  file.path(OUT_DIR, "RWDID_RCS_training_model.rds")
)

rcs_training_qc <- tibble::tibble(
  check = c(
    "training_RCS_fit_is_rms_cph",
    "training_RCS_has_three_valid_knots",
    "training_reference_is_finite",
    "training_RCS_curve_data_exists",
    "training_RCS_pdf_exists",
    "training_RCS_600dpi_png_exists",
    "training_RCS_model_summary_exists",
    "training_RCS_model_rds_exists",
    "training_RCS_knots_file_exists"
  ),
  status = c(
    inherits(rcs_training_addon$fit, "cph"),
    length(RWDID_RCS_KNOTS_TRAINING) == 3L &&
      all(is.finite(RWDID_RCS_KNOTS_TRAINING)) &&
      !is.unsorted(RWDID_RCS_KNOTS_TRAINING, strictly = TRUE),
    is.finite(RWDID_RCS_REFERENCE_TRAINING),
    file.exists(file.path(PLOT_DIR, "RWDID_RCS_training_curve_data.csv")),
    file.exists(file.path(PLOT_DIR, "RWDID_RCS_training.pdf")),
    file.exists(file.path(PLOT_DIR, "RWDID_RCS_training_600dpi.png")),
    file.exists(file.path(PLOT_DIR, "RWDID_RCS_training_model_summary.csv")),
    file.exists(file.path(OUT_DIR, "RWDID_RCS_training_model.rds")),
    file.exists(RCS_KNOTS_FILE)
  ),
  detail = c(
    "Training RCS model fitted with rms::cph",
    paste0("knots=", paste(format(RWDID_RCS_KNOTS_TRAINING, digits = 10), collapse = " / ")),
    paste0("training median reference=", format(RWDID_RCS_REFERENCE_TRAINING, digits = 12)),
    "RCS prediction data exported",
    "Training RCS PDF exported",
    "Training RCS PNG exported at 600 dpi",
    "Training RCS model summary exported",
    "Training RCS model object saved",
    "Frozen knots/reference exported for held-out test validation"
  )
)
write_csv_utf8(
  rcs_training_qc,
  file.path(OUT_DIR, "RWDID_RCS_training_QC.csv")
)
if (any(!rcs_training_qc$status)) {
  print(rcs_training_qc %>% dplyr::filter(!status))
  stop_now("The additional continuous RWDID training RCS QC did not pass.")
}

cat("\n============================================================\n")
cat("CONTINUOUS BETA-WEIGHTED RWDID TRAINING RCS ADD-ON COMPLETED\n")
cat("Training RCS N: ", nrow(association_data), "\n", sep = "")
cat("Training RCS events: ",
    sum(association_data$depression_status == 1, na.rm = TRUE), "\n", sep = "")
cat("Training reference: ",
    format(RWDID_RCS_REFERENCE_TRAINING, digits = 12), "\n", sep = "")
cat("Training knots: ",
    paste(format(RWDID_RCS_KNOTS_TRAINING, digits = 12), collapse = " / "),
    "\n", sep = "")
cat("Training RCS PDF: ",
    file.path(PLOT_DIR, "RWDID_RCS_training.pdf"), "\n", sep = "")
cat("Training RCS 600-dpi PNG: ",
    file.path(PLOT_DIR, "RWDID_RCS_training_600dpi.png"), "\n", sep = "")
cat("Frozen RCS knots: ", RCS_KNOTS_FILE, "\n", sep = "")
cat("Training RCS QC: ",
    file.path(OUT_DIR, "RWDID_RCS_training_QC.csv"), "\n", sep = "")
cat("============================================================\n")

# =============================================================================
# ADD-ON: PUBLICATION-READY TABLE 1 BY CONTINUOUS RWDID TERTILES
#
# This block is intentionally placed after the RCS add-on so that Table 1 is
# among the final outputs of the training script. It uses the same layout,
# variable definitions, summary statistics, and Word/CSV export style as the
# binary Step_04_2_1 / Step_04_2_2 publication Table 1.
#
# Tertile boundaries are the frozen training-derived type-7 cutpoints already
# used in the continuous Cox analyses. No new cutpoints are estimated here.
# =============================================================================

message("\n[ADDED TABLE 1] Creating the continuous RWDID training Table 1 ...")

if (!requireNamespace("gtsummary", quietly = TRUE) ||
    !requireNamespace("flextable", quietly = TRUE)) {
  stop_now(
    "Packages 'gtsummary' and 'flextable' are required for the continuous ",
    "RWDID publication-ready Table 1."
  )
}

# Explicitly reconcile the tertile labels used in the analysis sample with the
# exact training-derived cutpoints that are exported to Step_04_2_4.
expected_training_table1_tertile <- as.character(cut(
  association_data$diet_score,
  breaks = c(-Inf, tertile_q1, tertile_q2, Inf),
  include.lowest = TRUE,
  right = TRUE,
  labels = c("T1", "T2", "T3")
))
observed_training_table1_tertile <- as.character(
  association_data$diet_score_tertile
)
training_table1_tertile_consistent <- identical(
  expected_training_table1_tertile,
  observed_training_table1_tertile
)
if (!training_table1_tertile_consistent) {
  stop_now(
    "Training Table 1 tertile labels do not match the frozen training ",
    "tertile cutpoints used by the continuous Cox models."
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

table1_training_addon <- make_continuous_rwdid_publication_table1(
  data = association_data,
  output_prefix = file.path(
    OUT_DIR, "Table_1_baseline_by_RWDID_tertiles_training"
  ),
  cohort_note = paste0(
    "Training cohort; T1/T2/T3 cutpoints were derived in this training ",
    "cohort using quantile type 7 and are frozen for held-out test validation."
  )
)

write_csv_utf8(
  table1_training_addon$tertile_n,
  file.path(OUT_DIR, "Table_1_RWDID_tertile_counts_training.csv")
)

table1_training_qc <- tibble::tibble(
  check = c(
    "training_Table1_uses_association_analysis_sample",
    "training_Table1_tertiles_match_frozen_training_cutpoints",
    "training_Table1_has_three_nonempty_tertiles",
    "training_Table1_word_exported",
    "training_Table1_csv_exported",
    "training_Table1_gtsummary_rds_exported",
    "training_Table1_tertile_counts_exported"
  ),
  status = c(
    nrow(association_data) == table1_training_addon$n,
    training_table1_tertile_consistent,
    nrow(table1_training_addon$tertile_n) == 3L &&
      all(table1_training_addon$tertile_n$n > 0L),
    file.exists(table1_training_addon$output_docx),
    file.exists(table1_training_addon$output_csv),
    file.exists(paste0(
      file.path(OUT_DIR, "Table_1_baseline_by_RWDID_tertiles_training"),
      "_gtsummary.rds"
    )),
    file.exists(file.path(
      OUT_DIR, "Table_1_RWDID_tertile_counts_training.csv"
    ))
  ),
  detail = c(
    paste0("N=", nrow(association_data),
           "; events=", sum(association_data$depression_status == 1, na.rm = TRUE)),
    paste0(
      "T1 upper=", format(tertile_q1, digits = 12),
      "; T2 upper=", format(tertile_q2, digits = 12),
      "; quantile type=7"
    ),
    paste0(
      "T1/T2/T3 N=",
      paste(table1_training_addon$tertile_n$n, collapse = "/")
    ),
    table1_training_addon$output_docx,
    table1_training_addon$output_csv,
    paste0(
      file.path(OUT_DIR, "Table_1_baseline_by_RWDID_tertiles_training"),
      "_gtsummary.rds"
    ),
    file.path(OUT_DIR, "Table_1_RWDID_tertile_counts_training.csv")
  )
)
write_csv_utf8(
  table1_training_qc,
  file.path(OUT_DIR, "continuous_RWDID_Table1_training_QC.csv")
)
if (any(!table1_training_qc$status)) {
  print(table1_training_qc %>% dplyr::filter(!status))
  stop_now("The continuous RWDID training Table 1 QC did not pass.")
}

cat("\n============================================================\n")
cat("CONTINUOUS BETA-WEIGHTED RWDID TRAINING TABLE 1 COMPLETED\n")
cat("Training Table 1 N: ", table1_training_addon$n, "\n", sep = "")
cat(
  "Training tertile N (T1/T2/T3): ",
  paste(table1_training_addon$tertile_n$n, collapse = " / "),
  "\n", sep = ""
)
cat("Training Table 1 Word: ", table1_training_addon$output_docx, "\n", sep = "")
cat("Training Table 1 CSV: ", table1_training_addon$output_csv, "\n", sep = "")
cat(
  "Training Table 1 QC: ",
  file.path(OUT_DIR, "continuous_RWDID_Table1_training_QC.csv"),
  "\n", sep = ""
)
cat("============================================================\n")

cat(
  "\n\nPublication-ready Table 1 by continuous RWDID tertiles:\n",
  "- Table_1_baseline_by_RWDID_tertiles_training.docx\n",
  "- Table_1_baseline_by_RWDID_tertiles_training.csv\n",
  "- Table_1_RWDID_tertile_counts_training.csv\n",
  "- continuous_RWDID_Table1_training_QC.csv\n",
  "Tertile cutpoints: training-derived quantile type 7; frozen for test validation.\n",
  file = file.path(OUT_DIR, "README.txt"),
  append = TRUE
)
