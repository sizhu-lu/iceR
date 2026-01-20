# =============================================================================
# Example Usage of iceR Package: ICE Estimators for Causal Inference
# =============================================================================
#
# This script demonstrates how to use the four ATE estimators provided by the
# iceR package for analyzing data with intercurrent events (ICE).
#
# Estimators included:
#   1. Outcome Model Estimator - uses outcome regression
#   2. Inverse Probability Weighting (IPW) Estimator - uses propensity scores
#   3. Augmented (AIPW) Estimator - conditionally doubly robust, combines 1 and 2
#   4. Efficient Influence Function (EIF) Estimator - achieves efficiency bound
#
# =============================================================================

# -----------------------------------------------------------------------------
# Load required packages
# -----------------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(survival)
library(reshape2)

# Load the iceR package (or source the files during development)
# library(iceR)

# During development, source the package files directly:
source("R/utils.R")
source("R/estimators.R")

# -----------------------------------------------------------------------------
# Configuration Parameters
# -----------------------------------------------------------------------------

# End of study period (e.g., 52 weeks)
END_TIME <- 52

# Outcome variable name
OUTCOME_VAR <- "Y"

# Treatment variable name (binary: 1 = treatment, 0 = control)
TREATMENT_VAR <- "TREATMENT"

# GLM family for outcome model ("binomial" for binary, "gaussian" for continuous)
OUTCOME_FAMILY <- "binomial"

# Covariates to be treated as factors (categorical variables)
COVS_FACTOR <- c("X1")

# Covariates without transformation (continuous variables)
COVS <- c("X2", "X3", "X4")

# -----------------------------------------------------------------------------
# Load and Preprocess Data
# -----------------------------------------------------------------------------

# Read the example dataset
# The data should contain:
#   - Treatment indicator (TREATMENT): 0 or 1
#   - Outcome variable (Y): the primary endpoint
#   - Covariates: X1 (categorical), X2, X3, X4 (continuous)
#   - Time to adverse event (T_ADVERSE_EVENT): time in weeks, Inf if no event
#   - Time to loss of follow-up (T_LOSS_OF_FOLLOW_UP): time in weeks, Inf if no loss

df <- read.csv("examples/example_data.csv")

# Display basic data summary
cat("=== Data Summary ===\n")
cat(sprintf("Number of observations: %d\n", nrow(df)))
cat(sprintf("Number treated: %d\n", sum(df[[TREATMENT_VAR]] == 1)))
cat(sprintf("Number control: %d\n", sum(df[[TREATMENT_VAR]] == 0)))
cat("\n")

# Preprocess the data to create required variables:
#   - minTC: minimum of adverse event time and loss-of-follow-up time
#   - Ttilde: min(minTC, END_TIME) - the observed/truncated time
#   - Delta_surv: indicator for adverse event occurrence
#   - Delta_cen: indicator for censoring (loss of follow-up)

df <- preprocess_df(
  df = df,
  end_period = END_TIME,
  t_adverse_event_var = "T_ADVERSE_EVENT",
  t_loss_of_follow_up_var = "T_LOSS_OF_FOLLOW_UP"
)

cat("=== Preprocessed Variables Created ===\n")
cat("  - minTC: minimum of event times\n")
cat("  - Ttilde: truncated observation time\n")
cat("  - Delta_surv: adverse event indicator\n")
cat("  - Delta_cen: censoring indicator\n")
cat("\n")

# -----------------------------------------------------------------------------
# Run All Four Estimators
# -----------------------------------------------------------------------------

cat("=== Running ATE Estimators ===\n\n")

# 1. Outcome Model Estimator
# Uses fitted outcome regression models and survival probabilities
cat("1. Outcome Model Estimator...\n")
ate_outcome <- outcome_model_estimator(
  df = df,
  Y = OUTCOME_VAR,
  outcome_model_fam = OUTCOME_FAMILY,
  covs_factor = COVS_FACTOR,
  covs = COVS,
  treatment_var = TREATMENT_VAR,
  end_time = END_TIME
)
cat(sprintf("   ATE (Outcome Model): %.4f\n\n", ate_outcome))

# 2. Inverse Probability Weighting (IPW) Estimator
# Uses propensity scores and censoring survival functions
cat("2. Inverse Probability Weighting Estimator...\n")
ate_weighting <- weighting_model_estimator(
  df = df,
  Y = OUTCOME_VAR,
  outcome_model_fam = OUTCOME_FAMILY,
  covs_factor = COVS_FACTOR,
  covs = COVS,
  treatment_var = TREATMENT_VAR,
  end_time = END_TIME
)
cat(sprintf("   ATE (IPW): %.4f\n\n", ate_weighting))

# 3. Augmented (AIPW) Estimator
# Doubly robust: combines outcome regression with IPW
cat("3. Augmented (AIPW) Estimator...\n")
ate_augmented <- augmented_estimator(
  df = df,
  Y = OUTCOME_VAR,
  outcome_model_fam = OUTCOME_FAMILY,
  covs_factor = COVS_FACTOR,
  covs = COVS,
  treatment_var = TREATMENT_VAR,
  end_time = END_TIME
)
cat(sprintf("   ATE (AIPW): %.4f\n\n", ate_augmented))

# 4. Efficient Influence Function (EIF) Estimator
# Achieves the semiparametric efficiency bound
cat("4. Efficient Influence Function (EIF) Estimator...\n")
ate_eif <- eif_estimator(
  df = df,
  Y = OUTCOME_VAR,
  outcome_model_fam = OUTCOME_FAMILY,
  covs_factor = COVS_FACTOR,
  covs = COVS,
  treatment_var = TREATMENT_VAR,
  end_time = END_TIME
)
cat(sprintf("   ATE (EIF): %.4f\n\n", ate_eif))

# -----------------------------------------------------------------------------
# Summary of Results
# -----------------------------------------------------------------------------

cat("=== Summary of ATE Estimates ===\n")
cat("=====================================\n")
cat(sprintf("Outcome Model:    %8.4f\n", ate_outcome))
cat(sprintf("IPW:              %8.4f\n", ate_weighting))
cat(sprintf("AIPW (Augmented): %8.4f\n", ate_augmented))
cat(sprintf("EIF:              %8.4f\n", ate_eif))
cat("=====================================\n\n")

# Create a results data frame
results <- data.frame(
  Estimator = c("Outcome Model", "IPW", "AIPW", "EIF"),
  ATE = c(ate_outcome, ate_weighting, ate_augmented, ate_eif)
)

print(results)

# -----------------------------------------------------------------------------
# Optional: Save Results to CSV
# -----------------------------------------------------------------------------

# write.csv(results, "ate_estimates.csv", row.names = FALSE)
# cat("\nResults saved to ate_estimates.csv\n")

# -----------------------------------------------------------------------------
# Notes on Estimator Selection
# -----------------------------------------------------------------------------
#
# - Outcome Model: Simple but relies on correct outcome model specification
# - IPW: Uses only weighting, can be unstable with extreme propensity scores
# - AIPW: Conditionally doubly robust - consistent if EITHER outcome OR propensity model is correct
# - EIF: Most efficient under correct specification, recommended for final analysis
#
# For robust inference, the AIPW or EIF estimators are generally recommended.
# Bootstrap can be used for variance estimation (not shown in this example).
#
# =============================================================================
