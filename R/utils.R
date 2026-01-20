#' @title Utility Functions for ICE Analysis
#' @description Helper functions for propensity score estimation, survival modeling,
#'   outcome prediction, and data preprocessing for intercurrent events analysis.
#'
#' @import dplyr
#' @import tidyr
#' @import survival
#' @importFrom reshape2 melt
#' @importFrom stats glm predict as.formula
"_PACKAGE"

#' Fit and predict propensity scores
#'
#' Fits a logistic regression model for treatment assignment and returns
#' predicted propensity scores for all observations.
#'
#' @param df A data frame containing the treatment variable and covariates.
#' @param treatment_var Character string specifying the name of the binary treatment variable.
#' @param covs_factor Character vector of covariate names to be treated as factors in the model.
#' @param covs Character vector of covariate names to be included without transformation.
#'
#' @return A numeric vector of predicted propensity scores (probability of treatment = 1).
#'
#' @examples
#' \dontrun{
#' pscore <- fit_pred_propensity_score(
#'   df = mydata,
#'   treatment_var = "TREATMENT",
#'   covs_factor = c("REGION"),
#'   covs = c("AGE", "BMI")
#' )
#' }
#'
#' @export
fit_pred_propensity_score <- function(df, treatment_var, covs_factor, covs) {
  formula_str <- paste(treatment_var, " ~", paste(c(
    paste0("factor(", covs_factor, ")"), covs
  ), collapse = " + "))
  pscore_model <- stats::glm(stats::as.formula(formula_str),
                             data = df,
                             family = "binomial")
  pscore <- stats::predict(pscore_model, df, type = "response")
  return(pscore)
}


#' Fit a Cox proportional hazards survival model
#'
#' Fits a Cox proportional hazards model for survival or censoring time
#' using the specified covariates.
#'
#' @param df A data frame containing survival data with Ttilde (time) and event indicator.
#' @param delta_surv_var Character string specifying the name of the event indicator variable
#'   (1 = event occurred, 0 = censored).
#' @param covs_factor Character vector of covariate names to be treated as factors.
#' @param covs Character vector of covariate names without transformation.
#'
#' @return A coxph model object from the survival package.
#'
#' @examples
#' \dontrun{
#' surv_model <- fit_survival_model(
#'   df = mydata,
#'   delta_surv_var = "Delta_surv",
#'   covs_factor = c("REGION"),
#'   covs = c("AGE", "BMI")
#' )
#' }
#'
#' @export
fit_survival_model <- function(df, delta_surv_var, covs_factor, covs) {
  formula_str <- paste("survival::Surv(Ttilde",
                       ",",
                       delta_surv_var,
                       ") ~",
                       paste(c(
                         paste0("factor(", covs_factor, ")"), covs
                       ), collapse = " + "))
  survival_model <- survival::coxph(stats::as.formula(formula_str), data = df)
  return(survival_model)
}


#' Predict survival probabilities at a specific time point
#'
#' Uses a fitted Cox model to predict survival probabilities at a specified end time
#' for all observations in the data frame.
#'
#' @param survival_model A fitted coxph model object.
#' @param df A data frame containing the covariates used in the model.
#' @param end_time Numeric value specifying the time point at which to predict survival.
#'
#' @return A numeric vector of predicted survival probabilities at the specified time.
#'
#' @examples
#' \dontrun{
#' surv_prob <- predict_survival_model(surv_model, mydata, end_time = 52)
#' }
#'
#' @export
predict_survival_model <- function(survival_model, df, end_time) {
  surv_pred <- survival::survfit(survival_model, newdata = df, stype = 2)
  surv_prob <- surv_pred$surv[which(surv_pred$time == end_time), ]
  return(surv_prob)
}


#' Fit a generalized linear outcome model
#'
#' Fits a GLM for the outcome variable using specified covariates and family.
#'
#' @param df A data frame containing the outcome and covariates.
#' @param Y Character string specifying the name of the outcome variable.
#' @param covs_factor Character vector of covariate names to be treated as factors.
#' @param covs Character vector of covariate names without transformation.
#' @param outcome_model_fam Character string or family object specifying the GLM family
#'   (e.g., "binomial", "gaussian").
#'
#' @return A fitted glm model object.
#'
#' @examples
#' \dontrun{
#' outcome_model <- fit_outcome_model(
#'   df = mydata,
#'   Y = "RESPONSE",
#'   covs_factor = c("REGION"),
#'   covs = c("AGE", "BMI"),
#'   outcome_model_fam = "binomial"
#' )
#' }
#'
#' @export
fit_outcome_model <- function(df, Y, covs_factor, covs, outcome_model_fam) {
  formula_str <- paste(Y, " ~", paste(c(
    paste0("factor(", covs_factor, ")"), covs
  ), collapse = " + "))
  outcome_model <- stats::glm(stats::as.formula(formula_str),
                              data = df,
                              family = outcome_model_fam)
  return(outcome_model)
}


#' Predict outcomes from a fitted outcome model
#'
#' Uses a fitted GLM to predict outcomes for all observations in the data frame.
#'
#' @param outcome_model A fitted glm model object.
#' @param df A data frame containing the covariates used in the model.
#'
#' @return A numeric vector of predicted outcomes (on the response scale).
#'
#' @examples
#' \dontrun{
#' predictions <- predict_outcome_model(outcome_model, mydata)
#' }
#'
#' @export
predict_outcome_model <- function(outcome_model, df) {
  pred <- stats::predict(outcome_model, df, type = "response")
  return(pred)
}


#' Generate long-format survival predictions data frame
#'
#' Transforms survival model predictions into a long-format data frame with
#' survival probabilities at each time point for each individual. This is
#' used internally by the EIF estimator.
#'
#' @param survival_model A fitted coxph model object.
#' @param df A data frame containing the covariates used in the model.
#' @param n Integer specifying the number of observations.
#' @param col Character string specifying the name for the survival probability column.
#'
#' @return A data frame in long format with columns: id, survival probability (named by col), and t (time).
#'
#' @examples
#' \dontrun{
#' df_long <- generate_df_surv_long(surv_model, mydata, n = 100, col = "s1_t")
#' }
#'
#' @export
generate_df_surv_long <- function(survival_model, df, n, col) {
  fitted_surv_model <- survival::survfit(survival_model, newdata = df, stype = 2)
  predicted_surv <- t(fitted_surv_model$surv[1:length(fitted_surv_model$time), ])
  df_surv_wide <- data.frame(predicted_surv)
  df_surv_wide$id <- 1:n
  df_surv_long <- reshape2::melt(df_surv_wide, id.vars = "id") %>%
    dplyr::arrange(id, variable)
  df_surv_long$t <- rep(fitted_surv_model$time, n)
  df_surv_long <- df_surv_long %>%
    dplyr::select(-variable)
  colnames(df_surv_long) <- c("id", col, "t")
  return(df_surv_long)
}


#' Preprocess data frame for ICE analysis
#'
#' Creates necessary variables for intercurrent events analysis including
#' minimum of adverse event and loss-of-follow-up times, truncated time,
#' and event indicators for survival and censoring.
#'
#' @param df A data frame containing the raw data.
#' @param end_period Numeric value specifying the end of the study period (e.g., 52 for weeks).
#' @param t_adverse_event_var Character string specifying the name of the adverse event time variable.
#' @param t_loss_of_follow_up_var Character string specifying the name of the loss-of-follow-up time variable.
#'
#' @return A data frame with additional columns:
#' \itemize{
#'   \item minTC: Minimum of adverse event and loss-of-follow-up times
#'   \item Ttilde: Minimum of minTC and end_period (truncated time)
#'   \item Delta_surv: Indicator for adverse event (1 if adverse event occurred first)
#'   \item Delta_cen: Indicator for censoring (1 if loss-of-follow-up occurred first)
#' }
#'
#' @examples
#' \dontrun{
#' df_processed <- preprocess_df(
#'   df = mydata,
#'   end_period = 52,
#'   t_adverse_event_var = "T_ADVERSE_EVENT",
#'   t_loss_of_follow_up_var = "T_LOSS_OF_FOLLOW_UP"
#' )
#' }
#'
#' @export
preprocess_df <- function(df, end_period, t_adverse_event_var, t_loss_of_follow_up_var) {
  df %>%
    dplyr::mutate(
      minTC = pmin(.data[[t_adverse_event_var]], .data[[t_loss_of_follow_up_var]], na.rm = TRUE),
      Ttilde = pmin(minTC, end_period, na.rm = TRUE),
      Delta_surv = dplyr::if_else(
        .data[[t_adverse_event_var]] <= pmin(.data[[t_loss_of_follow_up_var]], end_period, na.rm = TRUE),
        1, 0
      ),
      Delta_cen = dplyr::if_else(
        .data[[t_loss_of_follow_up_var]] <= pmin(.data[[t_adverse_event_var]], end_period, na.rm = TRUE),
        1, 0
      )
    )
}
