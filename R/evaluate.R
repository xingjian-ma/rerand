.evaluation_input <- function(object) {
  if (inherits(object, "rerand_estimate")) {
    return(list(type = "estimate", estimate = object, test = NULL))
  }
  if (inherits(object, "rerand_test") &&
      inherits(object$estimate_object, "rerand_estimate")) {
    return(list(type = "test", estimate = object$estimate_object, test = object))
  }
  stop("object must be a rerand_estimate or rerand_test object.", call. = FALSE)
}

.evaluation_potential_outcomes <- function(newdata, potential_outcomes, n) {
  if (!is.data.frame(newdata) || ncol(newdata) != 2L) {
    stop("newdata must be a data frame with exactly two potential-outcome columns.",
         call. = FALSE)
  }
  if (!is.character(potential_outcomes) || length(potential_outcomes) != 2L ||
      is.null(names(potential_outcomes)) ||
      !setequal(names(potential_outcomes), c("control", "treated")) ||
      anyNA(potential_outcomes) || any(!nzchar(potential_outcomes)) ||
      anyDuplicated(potential_outcomes) ||
      any(!potential_outcomes %in% names(newdata))) {
    stop("potential_outcomes must map control and treated to distinct newdata columns.",
         call. = FALSE)
  }
  if (nrow(newdata) != n) {
    stop("newdata must have one row for each design unit.", call. = FALSE)
  }
  potential <- newdata[unname(potential_outcomes)]
  names(potential) <- names(potential_outcomes)
  if (any(!vapply(potential, is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(potential)))) {
    stop("newdata potential outcomes must be finite numeric columns.",
         call. = FALSE)
  }
  list(
    control = as.numeric(potential[["control"]]),
    treated = as.numeric(potential[["treated"]]),
    names = potential_outcomes
  )
}

.evaluation_analysis_covariates <- function(estimate) {
  if (estimate$estimator == "dim") return(NULL)
  model_data <- estimate$fit$model
  covariate_names <- grep("^X[0-9]+$", names(model_data), value = TRUE)
  if (length(covariate_names) == 0L) {
    stop("The estimate does not retain its analysis covariates.", call. = FALSE)
  }
  X <- as.matrix(model_data[covariate_names])
  storage.mode(X) <- "double"
  X
}

.evaluation_population_slope <- function(outcome, X) {
  covariance <- .covariance(X)
  outcome_covariate_covariance <- matrix(stats::cov(outcome, X), nrow = 1L)
  as.numeric(outcome_covariate_covariance %*% covariance$inverse)
}

.evaluation_residual_outcomes <- function(estimate, potential, r1, r0) {
  if (estimate$estimator == "dim") {
    return(list(control = potential$control, treated = potential$treated))
  }
  X <- .evaluation_analysis_covariates(estimate)
  beta_control <- .evaluation_population_slope(potential$control, X)
  beta_treated <- .evaluation_population_slope(potential$treated, X)
  beta <- if (estimate$estimator == "ancova") {
    r1 * beta_treated + r0 * beta_control
  } else {
    NULL
  }
  control_beta <- if (is.null(beta)) beta_control else beta
  treated_beta <- if (is.null(beta)) beta_treated else beta
  list(
    control = potential$control - as.numeric(X %*% control_beta),
    treated = potential$treated - as.numeric(X %*% treated_beta)
  )
}

.evaluation_theoretical <- function(estimate, potential) {
  assignment <- estimate$assignment
  n <- estimate$n
  r1 <- assignment$n_treat / n
  r0 <- assignment$n_control / n
  residuals <- .evaluation_residual_outcomes(estimate, potential, r1, r0)
  treatment_effect <- residuals$treated - residuals$control
  unadjusted_variance <- (
    stats::var(residuals$treated) / r1 +
      stats::var(residuals$control) / r0 -
      stats::var(treatment_effect)
  ) / n
  unadjusted_variance <- .clamp_variance(unadjusted_variance)
  estimand <- mean(potential$treated - potential$control)

  if (estimate$design_method == "cre") {
    reference <- list(
      distribution = "normal",
      scale = sqrt(unadjusted_variance),
      R2_hat = NULL,
      criterion = NULL
    )
    return(list(
      estimand = as.numeric(estimand),
      variance = unadjusted_variance,
      unadjusted_variance = unadjusted_variance,
      R2 = NULL,
      reference = reference
    ))
  }

  design_X <- .design_covariates(assignment, estimate$data)
  covariance <- .covariance(design_X)
  control_covariate_covariance <- matrix(
    stats::cov(residuals$control, design_X), nrow = 1L
  )
  treated_covariate_covariance <- matrix(
    stats::cov(residuals$treated, design_X), nrow = 1L
  )
  treatment_effect_covariate_covariance <-
    treated_covariate_covariance - control_covariate_covariance
  control_projection <- as.numeric(
    control_covariate_covariance %*% covariance$inverse %*%
      t(control_covariate_covariance)
  )
  treated_projection <- as.numeric(
    treated_covariate_covariance %*% covariance$inverse %*%
      t(treated_covariate_covariance)
  )
  treatment_effect_projection <- as.numeric(
    treatment_effect_covariate_covariance %*% covariance$inverse %*%
      t(treatment_effect_covariate_covariance)
  )
  explained_variance <- (
    treated_projection / r1 + control_projection / r0 -
      treatment_effect_projection
  ) / n
  R2 <- if (unadjusted_variance == 0) {
    if (abs(explained_variance) < 1e-10) 0 else {
      stop("The theoretical ReM R2 is undefined.", call. = FALSE)
    }
  } else {
    explained_variance / unadjusted_variance
  }
  if (!is.finite(R2) || R2 < -1e-8 || R2 > 1 + 1e-8) {
    stop("The theoretical ReM R2 is outside its valid range.", call. = FALSE)
  }
  R2 <- min(1, max(0, R2))
  criterion <- assignment$design$criterion
  variance <- unadjusted_variance * .correction_factor(R2, criterion)
  reference <- list(
    distribution = "rem",
    scale = sqrt(unadjusted_variance),
    R2_hat = R2,
    criterion = criterion
  )
  list(
    estimand = as.numeric(estimand),
    variance = as.numeric(variance),
    unadjusted_variance = unadjusted_variance,
    R2 = as.numeric(R2),
    reference = reference
  )
}

.evaluation_interval <- function(estimate, theoretical, integration_tol) {
  critical_value <- .reference_quantile(
    theoretical$reference, probability = (1 + estimate$level) / 2,
    integration_tol = integration_tol
  )
  list(
    critical_value = as.numeric(critical_value),
    interval = matrix(
      estimate$estimate + c(-1, 1) * critical_value * theoretical$reference$scale,
      nrow = 1L,
      dimnames = list("treatment", c("lower", "upper"))
    )
  )
}

.evaluate_estimate <- function(estimate, theoretical, integration_tol) {
  theoretical_interval <- .evaluation_interval(
    estimate, theoretical, integration_tol
  )
  data.frame(
    point_estimate = c(estimate$estimate, theoretical$estimand),
    variance = c(estimate$standard_error^2, theoretical$variance),
    R2 = c(
      if (is.null(estimate$R2_hat)) NA_real_ else estimate$R2_hat,
      if (is.null(theoretical$R2)) NA_real_ else theoretical$R2
    ),
    lower = c(estimate$interval[1L, 1L], theoretical_interval$interval[1L, 1L]),
    upper = c(estimate$interval[1L, 2L], theoretical_interval$interval[1L, 2L]),
    row.names = c("estimated", "theoretical"),
    check.names = FALSE
  )
}

.evaluate_test <- function(test, estimate, theoretical, integration_tol) {
  theoretical_test <- .test_summary_from_reference(
    estimate = estimate$estimate,
    null = test$null,
    alternative = test$alternative,
    alpha = test$alpha,
    reference = theoretical$reference,
    integration_tol = integration_tol
  )
  data.frame(
    point_estimate = c(estimate$estimate, theoretical$estimand),
    reference_scale = c(test$standard_error, theoretical$reference$scale),
    R2 = c(
      if (is.null(test$R2_hat)) NA_real_ else test$R2_hat,
      if (is.null(theoretical$R2)) NA_real_ else theoretical$R2
    ),
    statistic = c(test$statistic, theoretical_test$statistic),
    critical_value = c(test$critical_value, theoretical_test$critical_value),
    p_value = c(test$p_value, theoretical_test$p_value),
    reject = c(test$reject, theoretical_test$reject),
    row.names = c("estimated", "theoretical"),
    check.names = FALSE
  )
}

#' Evaluate an estimate or test against finite-population quantities
#'
#' Compares a `rerand_estimate` or `rerand_test` object with the corresponding
#' finite-population asymptotic quantities calculated from both potential
#' outcomes. This function is intended for simulation studies, where both
#' potential outcomes are available. It is generally not applicable to an
#' observed experiment because one potential outcome is unobserved for each
#' unit.
#'
#' @details
#' For Lin under rerandomization, the estimated row reports the stored
#' analysis. Its `R2` is `NA` for normal HC2 inference. The theoretical row
#' uses both potential outcomes, adjusted by their separate population
#' regression slopes. Its `R2` measures the proportion of the adjusted
#' estimator's variance under complete randomization explained by imbalance
#' in the design covariates. The theoretical interval or test uses this
#' mixture parameter and the design threshold.
#'
#' @param object A `rerand_estimate` or `rerand_test` object.
#' @param newdata A data frame containing the potential-outcome columns, with
#'   one row per design unit.
#' @param potential_outcomes A named character vector that maps `control` and
#'   `treated` to their respective columns in `newdata`.
#' @param integration_tol Relative tolerance for ReM distribution calculations.
#' @return An object of class `rerand_evaluation`. Its `results` component has
#'   `estimated` and `theoretical` rows.
#' @references
#' Li, X., Ding, P. and Rubin, D. B. (2018). Asymptotic theory of
#' rerandomization in treatment-control experiments. *Proceedings of the
#' National Academy of Sciences*, 115(37), 9157-9162.
#' doi:10.1073/pnas.1808191115.
#'
#' Li, X. and Ding, P. (2020). Rerandomization and regression adjustment.
#' *Journal of the Royal Statistical Society: Series B*, 82(1), 241-268.
#' doi:10.1111/rssb.12353.
#' @examples
#' set.seed(1)
#' n <- 40
#' covariates <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
#' potential_outcomes <- data.frame(
#'   Y0 = covariates$x1 + rnorm(n),
#'   Y1 = 1 + covariates$x1 + rnorm(n)
#' )
#' design <- rerand_design(covariates, n_treat = 20, accept_prob = 0.5)
#' assignment <- rerand_assign(design, seed = 2, engine = "R")
#' outcome <- ifelse(assignment$Z == 1, potential_outcomes$Y1,
#'                   potential_outcomes$Y0)
#' estimate <- rerand_estimate(assignment, outcome, formula = Y ~ Z)
#' rerand_evaluate(
#'   estimate, potential_outcomes,
#'   potential_outcomes = c(control = "Y0", treated = "Y1")
#' )
#' @export
rerand_evaluate <- function(object, newdata, potential_outcomes,
                            integration_tol = 1e-8) {
  .validate_integration_tol(integration_tol)
  input <- .evaluation_input(object)
  potential <- .evaluation_potential_outcomes(
    newdata, potential_outcomes, input$estimate$n
  )
  theoretical <- .evaluation_theoretical(input$estimate, potential)
  results <- if (input$type == "estimate") {
    .evaluate_estimate(input$estimate, theoretical, integration_tol)
  } else {
    .evaluate_test(input$test, input$estimate, theoretical, integration_tol)
  }
  evaluation <- list(
    type = input$type,
    results = results,
    estimator = input$estimate$estimator,
    design_method = input$estimate$design_method,
    estimand = theoretical$estimand,
    theoretical_variance = theoretical$variance,
    theoretical_unadjusted_variance = theoretical$unadjusted_variance,
    theoretical_R2 = theoretical$R2,
    potential_outcome_names = potential$names,
    n = input$estimate$n,
    source = object
  )
  class(evaluation) <- c("rerand_evaluation", "list")
  evaluation
}

#' @exportS3Method print rerand_evaluation
print.rerand_evaluation <- function(x, ...) {
  cat("Rerandomization theoretical evaluation\n")
  cat("  input type: ", x$type, "\n", sep = "")
  cat("  estimator:  ", x$estimator, "\n", sep = "")
  cat("  design:     ", x$design_method, "\n", sep = "")
  cat("  estimand:   ", format(x$estimand), "\n", sep = "")
  print(x$results)
  invisible(x)
}

#' @exportS3Method summary rerand_evaluation
summary.rerand_evaluation <- function(object, ...) {
  result <- object[c(
    "type", "results", "estimator", "design_method", "estimand", "theoretical_variance",
    "theoretical_unadjusted_variance", "theoretical_R2",
    "potential_outcome_names", "n"
  )]
  class(result) <- c("summary.rerand_evaluation", "list")
  result
}

#' @exportS3Method print summary.rerand_evaluation
print.summary.rerand_evaluation <- function(x, ...) {
  print.rerand_evaluation(x, ...)
  invisible(x)
}
