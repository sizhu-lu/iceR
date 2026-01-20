#' @title Causal Inference Estimators for ICE Analysis
#' @description Four estimators for Average Treatment Effect (ATE) estimation in the
#'   presence of intercurrent events: outcome model, inverse probability weighting,
#'   augmented (AIPW), and efficient influence function (EIF) estimators.
#'
#' @import dplyr
#' @import tidyr
#' @import survival
#' @importFrom reshape2 melt
#' @importFrom stats glm predict as.formula
"_PACKAGE"

#' Outcome Model Estimator for ATE
#'
#' Estimates the Average Treatment Effect (ATE) using an outcome regression approach.
#' This estimator fits survival models for the treatment and control groups, as well as
#' outcome models for the subgroups that did not experience intercurrent events.
#'
#' @param df A data frame that has been preprocessed using \code{preprocess_df()}.
#'   Must contain columns: treatment variable, outcome variable, Ttilde, Delta_surv, minTC,
#'   and all specified covariates.
#' @param Y Character string specifying the name of the outcome variable.
#' @param outcome_model_fam Character string or family object specifying the GLM family
#'   for the outcome model (e.g., "binomial" for binary outcomes, "gaussian" for continuous).
#' @param covs_factor Character vector of covariate names to be treated as factors
#'   in all models.
#' @param covs Character vector of covariate names to be included without transformation
#'   in all models.
#' @param treatment_var Character string specifying the name of the binary treatment
#'   variable (coded as 1 = treatment, 0 = control).
#' @param end_time Numeric value specifying the end of the study period (e.g., 52 weeks).
#'
#' @return A numeric value representing the estimated ATE (mu1 - mu0).
#'
#' @details
#' The outcome model estimator computes:
#' \deqn{ATE = E[\mu_1(X) \cdot S_1(k|X)] - E[\mu_0(X) \cdot S_0(k|X)]}
#' where \eqn{\mu_a(X)} is the conditional mean outcome given covariates X in treatment
#' group a, and \eqn{S_a(k|X)} is the survival probability at time k.
#'
#' @examples
#' \dontrun{
#' ate <- outcome_model_estimator(
#'   df = processed_data,
#'   Y = "Y",
#'   outcome_model_fam = "binomial",
#'   covs_factor = c("REGION"),
#'   covs = c("AGE", "BMI"),
#'   treatment_var = "TREATMENT",
#'   end_time = 52
#' )
#' }
#'
#' @seealso \code{\link{weighting_model_estimator}}, \code{\link{augmented_estimator}},
#'   \code{\link{eif_estimator}}, \code{\link{preprocess_df}}
#'
#' @export
outcome_model_estimator <- function(df,
                                    Y,
                                    outcome_model_fam,
                                    covs_factor,
                                    covs,
                                    treatment_var,
                                    end_time) {
  # Survival function estimation S1(k|X) for treatment group

  surv_model_treat <- fit_survival_model(df[df[[treatment_var]] == 1, ], "Delta_surv", covs_factor, covs)
  s_treat <- predict_survival_model(surv_model_treat, df, end_time)

  # Survival function estimation S0(k|X) for control group
  surv_model_ctrl <- fit_survival_model(df[df[[treatment_var]] == 0, ], "Delta_surv", covs_factor, covs)
  s_ctrl <- predict_survival_model(surv_model_ctrl, df, end_time)

  # Subgroup outcome estimator mu1 for treatment group
  mu_treat_model <- fit_outcome_model(
    df[(df[[treatment_var]] == 1 & df$minTC > end_time), ],
    Y, covs_factor, covs, outcome_model_fam
  )
  mu_treat <- predict_outcome_model(mu_treat_model, df)

  # Subgroup outcome estimator mu0 for control group
  mu_ctrl_model <- fit_outcome_model(
    df[(df[[treatment_var]] == 0 & df$minTC > end_time), ],
    Y, covs_factor, covs, outcome_model_fam
  )
  mu_ctrl <- predict_outcome_model(mu_ctrl_model, df)

  # Compute ATE using outcome regression
  mu1 <- mean(mu_treat * s_treat)
  mu0 <- mean(mu_ctrl * s_ctrl)

  ate <- mu1 - mu0
  return(ate)
}


#' Inverse Probability Weighting Estimator for ATE
#'
#' Estimates the Average Treatment Effect (ATE) using inverse probability weighting.
#' This estimator uses propensity scores and censoring survival functions to weight
#' observed outcomes.
#'
#' @param df A data frame that has been preprocessed using \code{preprocess_df()}.
#'   Must contain columns: treatment variable, outcome variable, Ttilde, Delta_cen, minTC,
#'   and all specified covariates.
#' @param Y Character string specifying the name of the outcome variable.
#' @param outcome_model_fam Character string specifying the GLM family (not used in
#'   weighting estimator but kept for consistent interface).
#' @param covs_factor Character vector of covariate names to be treated as factors.
#' @param covs Character vector of covariate names without transformation.
#' @param treatment_var Character string specifying the name of the binary treatment variable.
#' @param end_time Numeric value specifying the end of the study period.
#'
#' @return A numeric value representing the estimated ATE.
#'
#' @details
#' The IPW estimator computes:
#' \deqn{ATE = E\left[\frac{A \cdot Y \cdot I(T > k)}{e(X) \cdot G_1(k|X)}\right] -
#'   E\left[\frac{(1-A) \cdot Y \cdot I(T > k)}{(1-e(X)) \cdot G_0(k|X)}\right]}
#' where \eqn{e(X)} is the propensity score and \eqn{G_a(k|X)} is the censoring
#' survival function.
#'
#' @examples
#' \dontrun{
#' ate <- weighting_model_estimator(
#'   df = processed_data,
#'   Y = "Y",
#'   outcome_model_fam = "binomial",
#'   covs_factor = c("REGION"),
#'   covs = c("AGE", "BMI"),
#'   treatment_var = "TREATMENT",
#'   end_time = 52
#' )
#' }
#'
#' @seealso \code{\link{outcome_model_estimator}}, \code{\link{augmented_estimator}},
#'   \code{\link{eif_estimator}}
#'
#' @export
weighting_model_estimator <- function(df,
                                      Y,
                                      outcome_model_fam,
                                      covs_factor,
                                      covs,
                                      treatment_var,
                                      end_time) {
  # Propensity score estimation
  pscore <- fit_pred_propensity_score(df, treatment_var, covs_factor, covs)

  # Censoring function estimation G1(k|X) for treatment group
  cox_cen_model_treat <- fit_survival_model(df[df[[treatment_var]] == 1, ], "Delta_cen", covs_factor, covs)
  g_52_treat <- predict_survival_model(cox_cen_model_treat, df, end_time)

  # Censoring function estimation G0(k|X) for control group
  cox_cen_model_ctrl <- fit_survival_model(df[df[[treatment_var]] == 0, ], "Delta_cen", covs_factor, covs)
  g_52_ctrl <- predict_survival_model(cox_cen_model_ctrl, df, end_time)

  # Outcome indicator (Y if no ICE, 0 otherwise)
  delta_cen <- ifelse(df$minTC > end_time, df[[Y]], 0)

  # Compute IPW estimators
  mu1 <- mean(df[[treatment_var]] * delta_cen / (pscore * g_52_treat))
  mu0 <- mean((1 - df[[treatment_var]]) * delta_cen / ((1 - pscore) * g_52_ctrl))

  ate <- mu1 - mu0
  return(ate)
}


#' Augmented Inverse Probability Weighting (AIPW) Estimator for ATE
#'
#' Estimates the Average Treatment Effect (ATE) using an augmented inverse probability
#' weighting approach. This conditionally doubly robust estimator combines outcome regression and
#' inverse probability weighting for improved efficiency and robustness.
#'
#' @param df A data frame that has been preprocessed using \code{preprocess_df()}.
#'   Must contain all required columns for both outcome and weighting estimators.
#' @param Y Character string specifying the name of the outcome variable.
#' @param outcome_model_fam Character string or family object specifying the GLM family.
#' @param covs_factor Character vector of covariate names to be treated as factors.
#' @param covs Character vector of covariate names without transformation.
#' @param treatment_var Character string specifying the name of the binary treatment variable.
#' @param end_time Numeric value specifying the end of the study period.
#'
#' @return A numeric value representing the estimated ATE.
#'
#' @details
#' The AIPW estimator augments the IPW estimator with an outcome regression term:
#' \deqn{ATE_{AIPW} = ATE_{IPW} - E\left[\frac{A - e(X)}{e(X)} \mu_1(X) S_1(k|X)\right]
#'   + E\left[\frac{A - e(X)}{1-e(X)} \mu_0(X) S_0(k|X)\right]}
#'
#' This estimator is doubly robust: it is consistent if either the propensity score
#' model or the outcome model is correctly specified.
#'
#' @examples
#' \dontrun{
#' ate <- augmented_estimator(
#'   df = processed_data,
#'   Y = "Y",
#'   outcome_model_fam = "binomial",
#'   covs_factor = c("REGION"),
#'   covs = c("AGE", "BMI"),
#'   treatment_var = "TREATMENT",
#'   end_time = 52
#' )
#' }
#'
#' @seealso \code{\link{outcome_model_estimator}}, \code{\link{weighting_model_estimator}},
#'   \code{\link{eif_estimator}}
#'
#' @export
augmented_estimator <- function(df,
                                Y,
                                outcome_model_fam,
                                covs_factor,
                                covs,
                                treatment_var,
                                end_time) {
  # Propensity score estimation
  pscore <- fit_pred_propensity_score(df, treatment_var, covs_factor, covs)

  # Censoring function estimation G1(k|X) for treatment group
  cox_cen_model_treat <- fit_survival_model(df[df[[treatment_var]] == 1, ], "Delta_cen", covs_factor, covs)
  g_52_treat <- predict_survival_model(cox_cen_model_treat, df, end_time)

  # Censoring function estimation G0(k|X) for control group
  cox_cen_model_ctrl <- fit_survival_model(df[df[[treatment_var]] == 0, ], "Delta_cen", covs_factor, covs)
  g_52_ctrl <- predict_survival_model(cox_cen_model_ctrl, df, end_time)

  # Survival function estimation S1(k|X) for treatment group
  surv_model_treat <- fit_survival_model(df[df[[treatment_var]] == 1, ], "Delta_surv", covs_factor, covs)
  s_treat <- predict_survival_model(surv_model_treat, df, end_time)

  # Survival function estimation S0(k|X) for control group
  surv_model_ctrl <- fit_survival_model(df[df[[treatment_var]] == 0, ], "Delta_surv", covs_factor, covs)
  s_ctrl <- predict_survival_model(surv_model_ctrl, df, end_time)

  # Subgroup outcome estimator mu1 for treatment group
  mu_treat_model <- fit_outcome_model(
    df[(df[[treatment_var]] == 1 & df$minTC > end_time), ],
    Y, covs_factor, covs, outcome_model_fam
  )
  mu_treat <- predict_outcome_model(mu_treat_model, df)

  # Subgroup outcome estimator mu0 for control group
  mu_ctrl_model <- fit_outcome_model(
    df[(df[[treatment_var]] == 0 & df$minTC > end_time), ],
    Y, covs_factor, covs, outcome_model_fam
  )
  mu_ctrl <- predict_outcome_model(mu_ctrl_model, df)

  # Outcome indicator
  delta_cen <- ifelse(df$minTC > end_time, df[[Y]], 0)

  # Compute IPW estimators
  mu1_weighting <- mean(df[[treatment_var]] * delta_cen / (pscore * g_52_treat))
  mu0_weighting <- mean((1 - df[[treatment_var]]) * delta_cen / ((1 - pscore) * g_52_ctrl))

  # Compute augmented estimators
  mu1 <- mu1_weighting - mean((df[[treatment_var]] - pscore) / pscore * mu_treat * s_treat)
  mu0 <- mu0_weighting + mean((df[[treatment_var]] - pscore) / (1 - pscore) * mu_ctrl * s_ctrl)

  ate <- mu1 - mu0
  return(ate)
}


#' Efficient Influence Function (EIF) Estimator for ATE
#'
#' Estimates the Average Treatment Effect (ATE) using the efficient influence function
#' approach. This estimator achieves the semiparametric efficiency bound and provides
#' optimal asymptotic variance among regular estimators.
#'
#' @param df A data frame that has been preprocessed using \code{preprocess_df()}.
#'   Must contain all required columns including: treatment variable, outcome variable,
#'   Ttilde, Delta_surv, Delta_cen, minTC, and all specified covariates.
#' @param Y Character string specifying the name of the outcome variable.
#' @param outcome_model_fam Character string or family object specifying the GLM family.
#' @param covs_factor Character vector of covariate names to be treated as factors.
#' @param covs Character vector of covariate names without transformation.
#' @param treatment_var Character string specifying the name of the binary treatment variable.
#' @param end_time Numeric value specifying the end of the study period.
#'
#' @return A numeric value representing the estimated ATE.
#'
#' @details
#' The EIF estimator is based on the efficient influence function for the ATE
#' in the presence of intercurrent events. It accounts for both survival and
#' censoring by incorporating cumulative hazard functions and provides the
#' most efficient estimation under correct model specification.
#'
#' The estimator constructs individual-level influence function contributions
#' that account for:
#' \itemize{
#'   \item Propensity score weighting
#'   \item Survival function at end time
#'   \item Censoring function at end time
#'   \item Cumulative hazard contributions over time
#' }
#'
#' @examples
#' \dontrun{
#' ate <- eif_estimator(
#'   df = processed_data,
#'   Y = "Y",
#'   outcome_model_fam = "binomial",
#'   covs_factor = c("REGION"),
#'   covs = c("AGE", "BMI"),
#'   treatment_var = "TREATMENT",
#'   end_time = 52
#' )
#' }
#'
#' @seealso \code{\link{outcome_model_estimator}}, \code{\link{weighting_model_estimator}},
#'   \code{\link{augmented_estimator}}
#'
#' @export
eif_estimator <- function(df,
                          Y,
                          outcome_model_fam,
                          covs_factor,
                          covs,
                          treatment_var,
                          end_time) {
  n <- nrow(df)

  # Propensity score estimation
  pscore <- fit_pred_propensity_score(df, treatment_var, covs_factor, covs)

  # Survival function estimation S1(k|X) for treatment group
  surv_model_treat <- fit_survival_model(df[df[[treatment_var]] == 1, ], "Delta_surv", covs_factor, covs)
  s_treat <- predict_survival_model(surv_model_treat, df, end_time)

  # Survival function estimation S0(k|X) for control group
  surv_model_ctrl <- fit_survival_model(df[df[[treatment_var]] == 0, ], "Delta_surv", covs_factor, covs)
  s_ctrl <- predict_survival_model(surv_model_ctrl, df, end_time)

  # Subgroup outcome estimator mu1^sub(X)
  mu_treat_model <- fit_outcome_model(
    df[(df[[treatment_var]] == 1 & df$minTC > end_time), ],
    Y, covs_factor, covs, outcome_model_fam
  )
  mu_treat <- predict_outcome_model(mu_treat_model, df)

  # Subgroup outcome estimator mu0^sub(X)
  mu_ctrl_model <- fit_outcome_model(
    df[(df[[treatment_var]] == 0 & df$minTC > end_time), ],
    Y, covs_factor, covs, outcome_model_fam
  )
  mu_ctrl <- predict_outcome_model(mu_ctrl_model, df)

  # Outcome indicator
  delta_cen <- ifelse(df$minTC > end_time, df[[Y]], 0)

  # Generate long-format survival predictions for S1 and S0
  df_surv_treat_long <- generate_df_surv_long(surv_model_treat, df, n, "s1_t")
  df_surv_ctrl_long <- generate_df_surv_long(surv_model_ctrl, df, n, "s0_t")

  # Fit and generate long-format censoring predictions for G1 and G0
  cox_cen_model_treat <- fit_survival_model(df[df[[treatment_var]] == 1, ], "Delta_cen", covs_factor, covs)
  df_cen_treat_long <- generate_df_surv_long(cox_cen_model_treat, df, n, "g1_t")

  cox_cen_model_ctrl <- fit_survival_model(df[df[[treatment_var]] == 0, ], "Delta_cen", covs_factor, covs)
  df_cen_ctrl_long <- generate_df_surv_long(cox_cen_model_ctrl, df, n, "g0_t")

  # Combine all long-format predictions
  df_long <- merge(
    merge(df_surv_treat_long, df_cen_treat_long, by = c("id", "t")),
    merge(df_surv_ctrl_long, df_cen_ctrl_long, by = c("id", "t")),
    by = c("id", "t"),
    all = TRUE
  )

  # Process long-format data: fill NAs and compute hazard functions
  df_long <- df_long %>%
    dplyr::group_by(id) %>%
    dplyr::arrange(id, t) %>%
    dplyr::mutate(t_order = dplyr::row_number()) %>%
    dplyr::mutate(dplyr::across(
      c(s1_t, g1_t, s0_t, g0_t),
      ~ ifelse(t_order == 1 & is.na(.), 1, .)
    )) %>%
    tidyr::fill(s1_t, g1_t, s0_t, g0_t) %>%
    dplyr::arrange(id, t) %>%
    dplyr::group_by(id) %>%
    dplyr::mutate(
      g1_t_1 = dplyr::lag(g1_t, default = 1),
      g0_t_1 = dplyr::lag(g0_t, default = 1),
      lambda1_t = 1 - (g1_t / g1_t_1),
      lambda0_t = 1 - (g0_t / g0_t_1)
    ) %>%
    dplyr::ungroup()

  # Construct the augmented dataframe for EIF computation
  time_points <- sort(unique(df_long$t))
  df$id <- 1:n

  df_augmented <- df %>%
    dplyr::select(id, Ttilde) %>%
    tidyr::expand_grid(t = time_points) %>%
    dplyr::filter(Ttilde >= t) %>%
    dplyr::inner_join(df_long, by = c("id", "t")) %>%
    dplyr::group_by(id) %>%
    dplyr::arrange(t, .by_group = TRUE) %>%
    dplyr::mutate(
      cumulative_sum1 = cumsum(-lambda1_t / (s1_t * g1_t)),
      cumulative_sum0 = cumsum(-lambda0_t / (s0_t * g0_t))
    ) %>%
    dplyr::filter(t == Ttilde) %>%
    dplyr::ungroup()

  # Compute EIF components for treatment group
  mu1 <- mu_treat * s_treat
  int_ratio1 <- df_augmented$cumulative_sum1 + (df$Delta_cen == 1) / (df_augmented$s1_t * df_augmented$g1_t)
  mu1_eif <- (df[[treatment_var]] / pscore) * ((delta_cen / df_augmented$g1_t) + mu1 * int_ratio1) -
    mu1 * (df[[treatment_var]] - pscore) / pscore

  # Compute EIF components for control group
  mu0 <- mu_ctrl * s_ctrl
  int_ratio0 <- df_augmented$cumulative_sum0 + (df$Delta_cen == 1) / (df_augmented$s0_t * df_augmented$g0_t)
  mu0_eif <- (1 - df[[treatment_var]]) / (1 - pscore) * ((delta_cen / df_augmented$g0_t) + mu0 * int_ratio0) -
    mu0 * ((1 - df[[treatment_var]]) - (1 - pscore)) / (1 - pscore)

  # Compute final ATE estimate
  ate_eif <- mean(mu1_eif) - mean(mu0_eif)
  return(ate_eif)
}
