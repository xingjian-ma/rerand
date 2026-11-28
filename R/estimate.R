#' Estimate an average treatment effect from a realized assignment
#'
#' @description
#' Formula mode derives the estimator from the right-hand side: `Y ~ Z` is
#' difference-in-means, `Y ~ Z + x` is additive ANCOVA, and
#' `Y ~ Z * (x1 + x2)` is Lin's fully interacted estimator. Selector mode uses
#' string column names and an explicit `estimator`. ANCOVA and Lin estimates
#' use HC2 Eicker-Huber-White standard errors.
#'
#' @details
#' Lin confidence intervals use the HC2 standard error as the reference
#' scale. Under complete randomization they use normal quantiles. Under
#' Mahalanobis rerandomization they use mixture quantiles based on the
#' fraction of the HC2 variance explained by design covariate imbalance
#' after Lin adjustment. This fraction is stored in `R2_hat`. When it is
#' zero, the mixture gives normal quantiles.
#'
#' @param assignment A `rerand_assignment` object created by [rerand_assign()].
#' @param outcome Optional observed outcome. In formula mode, a numeric vector
#'   is added to the assignment data under the formula response name. In selector
#'   mode, a character scalar selects an existing outcome column and a numeric
#'   vector is used directly. When `NULL`, formula mode obtains its response
#'   from the assignment data.
#' @param formula Optional canonical two-sided formula.
#' @param treatment Treatment column name for selector mode.
#' @param covariates Optional adjustment covariate column names for selector
#'   mode.
#' @param estimator Selector-mode estimator: `"dim"`, `"ancova"`, or `"lin"`.
#' @param treated Treated level for a nonnumeric treatment column.
#' @param se_type DIM standard error: `"neyman"` or `"ding"`. Additive ANCOVA
#'   and Lin estimators use the HC2 Eicker-Huber-White standard error
#'   (`"hc2"`) computed with [sandwich::vcovHC()].
#' @param level Confidence level for the design-aware interval, strictly between
#'   0 and 1.
#' @param integration_tol Relative tolerance for intervals that use the ReM
#'   mixture distribution.
#' @return An object of class `rerand_estimate`. Its `sampling_variance`
#'   estimates the sampling variance on the point-estimate scale.
#'   For Lin under ReM, it applies the estimated variance reduction from
#'   balancing the design covariates to the HC2 variance. The explained
#'   fraction is bounded by zero and one. The confidence interval and
#'   [rerand_test()] use the HC2 `standard_error` as their reference scale.
#' @references
#' Li, X. and Ding, P. (2020). Rerandomization and regression adjustment.
#' *Journal of the Royal Statistical Society: Series B*, 82(1), 241-268.
#' doi:10.1111/rssb.12353.
#'
#' MacKinnon, J. G. and White, H. (1985). Some heteroskedasticity-consistent
#' covariance matrix estimators with improved finite sample properties.
#' *Journal of Econometrics*, 29(3), 305-325.
#' doi:10.1016/0304-4076(85)90158-7.
#' @examples
#' set.seed(1)
#' covariates <- data.frame(x1 = rnorm(40), x2 = rnorm(40))
#' design <- rerand_design(covariates, n_treat = 20, accept_prob = 1)
#' assignment <- rerand_assign(design, seed = 2, engine = "R")
#' outcome <- 1 + assignment$Z + covariates$x1 + rnorm(40)
#'
#' dim_fit <- rerand_estimate(assignment, outcome, formula = Y ~ Z)
#' lin_fit <- rerand_estimate(
#'   assignment, outcome, formula = Y ~ Z * (x1 + x2), se_type = "hc2"
#' )
#' c(dim = dim_fit$standard_error, lin_hc2 = lin_fit$standard_error)
#' @export
rerand_estimate <- function(assignment, outcome = NULL, formula = NULL,
                            treatment = NULL, covariates = NULL,
                            estimator = NULL, treated = NULL, se_type = NULL,
                            level = 0.95, integration_tol = 1e-8) {
  .validate_estimate_assignment(assignment)
  .validate_confidence_level(level)
  .validate_integration_tol(integration_tol)
  data <- assignment$design$data
  if ("Z" %in% names(data)) {
    stop("The design data must not contain a column named 'Z'.", call. = FALSE)
  }
  data$Z <- assignment$Z
  outcome_expression <- substitute(outcome)
  selector_supplied <- !is.null(treatment) || !is.null(covariates) ||
    !is.null(estimator) || is.character(outcome)
  if (!is.null(formula)) {
    if (selector_supplied) {
      warning("formula takes priority; selector arguments and estimator were ignored.",
              call. = FALSE)
    }
    data <- .add_formula_outcome(data, outcome, formula)
    parsed <- .parse_formula(formula, data, treated = treated)
  } else {
    prepared_outcome <- .prepare_selector_outcome(
      data, outcome, outcome_expression
    )
    data <- prepared_outcome$data
    parsed <- .parse_selectors(
      data = data, outcome = prepared_outcome$column,
      treatment = if (is.null(treatment)) "Z" else treatment,
      covariates = covariates, estimator = estimator, treated = treated
    )
    parsed$outcome_name <- prepared_outcome$name
  }
  assignment_z <- .assignment_vector(assignment, data)
  if (!isTRUE(all.equal(as.numeric(parsed$Z), as.numeric(assignment_z)))) {
    stop("The treatment column in data does not match the assignment.",
         call. = FALSE)
  }
  design <- assignment$design
  criterion <- design$criterion
  design_X <- .design_covariates(assignment, data)
  analysis_X <- .prepare_estimation_covariates(
    data, parsed$covariate_formula
  )
  if (parsed$estimator == "dim") {
    if (parsed$has_covariates && is.null(formula)) {
      warning("covariates are ignored for estimator = 'dim'; design covariates are used.",
              call. = FALSE)
    }
    sample_stats <- .calc_sample_stats(
      Y_obs = parsed$Y_obs, Z = assignment_z, X = design_X,
      criterion = criterion
    )
    estimate <- .estimate_dim(sample_stats)
  } else if (parsed$estimator == "ancova") {
    estimate <- .estimate_ancova(parsed$Y_obs, assignment_z, analysis_X)
    sample_stats <- NULL
  } else {
    estimate <- .estimate_lin(parsed$Y_obs, assignment_z, analysis_X)
    sample_stats <- NULL
  }
  result <- .estimate_result(
    estimate = estimate, estimator = parsed$estimator,
    sample_stats = sample_stats, criterion = criterion, se_type = se_type,
    formula = if (is.null(formula)) NULL else formula,
    outcome_name = parsed$outcome_name, treatment_name = parsed$treatment_name,
    assignment = assignment, data = data,
    analysis_covariates = if (is.null(analysis_X)) character() else colnames(analysis_X)
  )
  reference <- .estimate_reference(result)
  result$sampling_variance <- .estimate_sampling_variance(result, reference$R2_hat)
  critical_value <- .reference_quantile(
    reference, probability = (1 + level) / 2,
    integration_tol = integration_tol
  )
  result$level <- as.numeric(level)
  result$reference_distribution <- reference$distribution
  result$critical_value <- as.numeric(critical_value)
  result$R2_hat <- reference$R2_hat
  result$interval <- matrix(
    result$estimate + c(-1, 1) * critical_value * reference$scale,
    nrow = 1L,
    dimnames = list("treatment", c("lower", "upper"))
  )
  result
}

.covariance <- function(X, tol = 1e-10) {
  X <- .validate_matrix(X)
  X_centered <- scale(X, center = TRUE, scale = FALSE)
  rank <- qr(X_centered, tol = tol)$rank
  if (rank < 1L) {
    stop("X must contain at least one non-constant covariate direction.",
         call. = FALSE)
  }
  covariance <- stats::cov(X)
  inverse <- MASS::ginv(covariance, tol = tol)
  list(X = X, centered = X_centered, covariance = covariance,
       inverse = inverse, rank = rank)
}

.covariate_explained_variance <- function(treated_covariance, control_covariance,
                                          r1, r0, inverse = NULL) {
  weighted_covariance <- r0 * as.numeric(treated_covariance) +
    r1 * as.numeric(control_covariance)
  projected_covariance <- if (is.null(inverse)) {
    weighted_covariance
  } else {
    inverse %*% weighted_covariance
  }
  sum(weighted_covariance * projected_covariance) / (r1 * r0)
}

.correction_factor <- function(R2, criterion) {
  factor <- 1 - (1 - criterion$v_K_a) * R2
  if (!is.finite(factor) || factor < -1e-10) {
    stop("The rerandomization correction factor is invalid.", call. = FALSE)
  }
  max(0, factor)
}

.clamp_variance <- function(x, tolerance = 1e-10) {
  if (!is.finite(x) || x < -tolerance) {
    stop("A variance calculation produced an invalid value.", call. = FALSE)
  }
  max(0, as.numeric(x))
}

.estimate_result <- function(estimate, estimator, sample_stats, criterion,
                                    se_type, formula, outcome_name,
                                    treatment_name, assignment, data,
                                    analysis_covariates) {
  if (is.null(se_type)) {
    se_type <- if (estimator == "dim") "neyman" else "hc2"
  }
  valid_se <- if (estimator == "dim") c("neyman", "ding") else "hc2"
  if (length(se_type) != 1L || !is.character(se_type) ||
      !se_type %in% valid_se) {
    stop(sprintf("se_type must be one of %s.", paste(valid_se, collapse = ", ")),
         call. = FALSE)
  }
  if (estimator == "dim" && se_type == "ding" &&
      is.null(estimate$se_ding)) {
    stop("se_type = 'ding' requires covariates.", call. = FALSE)
  }
  standard_error <- if (estimator == "dim") {
    if (se_type == "neyman") estimate$se_neyman else estimate$se_ding
  } else {
    estimate$se_ehw
  }
  unadjusted_standard_error <- if (estimator == "dim") {
    variance <- if (se_type == "neyman") {
      sample_stats$V_tt_hat_1
    } else {
      sample_stats$V_tt_hat_2
    }
    sqrt(variance) / sqrt(sample_stats$n)
  } else {
    estimate$se_ehw
  }
  result <- list(
    estimate = as.numeric(estimate$tau_hat),
    estimator = estimator,
    standard_error = as.numeric(standard_error),
    unadjusted_standard_error = as.numeric(unadjusted_standard_error),
    se_type = se_type,
    se_neyman = if (estimator == "dim") estimate$se_neyman else NULL,
    se_ding = if (estimator == "dim") estimate$se_ding else NULL,
    se_hc2 = if (estimator != "dim") estimate$se_ehw else NULL,
    fit = if (estimator != "dim") estimate$fit else NULL,
    sample_stats = sample_stats,
    criterion_type = criterion$type,
    accept_prob = criterion$accept_prob,
    threshold = criterion$threshold,
    design_method = assignment$design_method,
    formula = formula,
    outcome_name = outcome_name,
    treatment_name = treatment_name,
    analysis_covariates = analysis_covariates,
    assignment = assignment,
    data = data,
    n = nrow(data)
  )
  class(result) <- c("rerand_estimate", "list")
  result
}

#' @export
print.rerand_estimate <- function(x, ...) {
  cat("Rerandomization estimate\n")
  cat("  estimator:     ", x$estimator, "\n", sep = "")
  cat("  estimate:      ", format(x$estimate), "\n", sep = "")
  cat("  ", toupper(x$se_type), " SE: ", format(x$standard_error), "\n",
      sep = "")
  cat("  interval:      [", format(x$interval[1L, 1L]), ", ",
      format(x$interval[1L, 2L]), "]\n", sep = "")
  cat("  design method: ", x$design_method, "\n", sep = "")
  invisible(x)
}

#' @export
summary.rerand_estimate <- function(object, ...) {
  result <- object[c(
    "estimate", "standard_error", "se_type", "estimator",
    "design_method", "criterion_type", "accept_prob", "threshold"
  )]
  result$level <- object$level
  result$interval <- object$interval
  class(result) <- c("summary.rerand_estimate", "list")
  result
}

#' @export
print.summary.rerand_estimate <- function(x, ...) {
  print.rerand_estimate(x, ...)
  invisible(x)
}

#' @export
coef.rerand_estimate <- function(object, ...) {
  stats::setNames(object$estimate, "treatment")
}

#' @export
vcov.rerand_estimate <- function(object, ...) {
  matrix(object$standard_error^2, nrow = 1L, ncol = 1L,
         dimnames = list("treatment", "treatment"))
}

#' @export
confint.rerand_estimate <- function(object, parm, level = NULL, ...) {
  if (!missing(parm) && !identical(parm, "treatment")) {
    stop("Only the treatment coefficient is available.", call. = FALSE)
  }
  if (!is.null(level)) {
    .validate_confidence_level(level)
    if (!isTRUE(all.equal(as.numeric(level), object$level))) {
      stop("level is fixed when the estimate object is created.", call. = FALSE)
    }
  }
  object$interval
}

# Internal data and formula preparation helpers.

.validate_estimate_assignment <- function(assignment) {
  if (!inherits(assignment, "rerand_assignment")) {
    stop("assignment must be a rerand_assignment object.", call. = FALSE)
  }
  if (!inherits(assignment$design, "rerand_design")) {
    stop("assignment does not contain a valid rerand_design object.", call. = FALSE)
  }
  invisible(assignment)
}

.formula_response_name <- function(formula) {
  if (!inherits(formula, "formula") || length(formula) != 3L ||
      !is.name(formula[[2L]])) {
    stop("formula must be a two-sided formula with a column-name response.",
         call. = FALSE)
  }
  as.character(formula[[2L]])
}

.validate_supplied_outcome <- function(outcome, n) {
  if (!is.atomic(outcome) || !is.null(dim(outcome))) {
    stop("outcome must be a finite numeric vector.", call. = FALSE)
  }
  .validate_finite_numeric(outcome, "outcome", length = n)
  as.numeric(outcome)
}

.add_formula_outcome <- function(data, outcome, formula) {
  if (is.null(outcome) || is.character(outcome)) {
    return(data)
  }
  response_name <- .formula_response_name(formula)
  if (response_name %in% names(data)) {
    stop(sprintf(
      "The assignment data already contain '%s'; omit outcome rather than supplying it again.",
      response_name
    ), call. = FALSE)
  }
  data[[response_name]] <- .validate_supplied_outcome(outcome, nrow(data))
  data
}

.outcome_expression_name <- function(expression) {
  if (is.name(expression)) as.character(expression) else "outcome"
}

.prepare_selector_outcome <- function(data, outcome, outcome_expression) {
  if (is.character(outcome)) {
    return(list(data = data, column = outcome, name = outcome))
  }
  if (is.null(outcome)) {
    return(list(data = data, column = NULL, name = NULL))
  }
  column <- ".rerand_outcome"
  if (column %in% names(data)) {
    stop("assignment data may not contain the reserved '.rerand_outcome' column.",
         call. = FALSE)
  }
  data[[column]] <- .validate_supplied_outcome(outcome, nrow(data))
  list(
    data = data,
    column = column,
    name = .outcome_expression_name(outcome_expression)
  )
}

.flatten_addition <- function(expression) {
  if (is.call(expression) && identical(expression[[1L]], as.name("+"))) {
    c(
      .flatten_addition(expression[[2L]]),
      .flatten_addition(expression[[3L]])
    )
  } else {
    list(expression)
  }
}

.unwrap_parentheses <- function(expression) {
  while (is.call(expression) && identical(expression[[1L]], as.name("("))) {
    expression <- expression[[2L]]
  }
  expression
}

.make_covariate_formula <- function(terms, environment) {
  if (length(terms) == 0L) {
    return(NULL)
  }
  rhs <- Reduce(function(left, right) call("+", left, right), terms)
  stats::as.formula(call("~", rhs), env = environment)
}

.assignment_vector <- function(assignment, data) {
  if (!inherits(assignment, "rerand_assignment")) {
    stop("assignment must be a rerand_assignment object.", call. = FALSE)
  }
  if (!is.data.frame(data)) {
    stop("data must be a data frame.", call. = FALSE)
  }
  design <- assignment$design
  if (!inherits(design, "rerand_design")) {
    stop("assignment does not contain a valid rerand_design object.", call. = FALSE)
  }
  if (!is.null(design$id_name)) {
    id_name <- design$id_name
    if (!id_name %in% names(data)) {
      stop(sprintf("data must contain the design ID column '%s'.", id_name),
           call. = FALSE)
    }
    ids <- data[[id_name]]
    if (anyNA(ids) || anyDuplicated(ids)) {
      stop("The design ID column in data must be unique and non-missing.",
           call. = FALSE)
    }
    index <- match(ids, design$unit_id)
    if (anyNA(index) || length(index) != length(design$unit_id) ||
        anyDuplicated(index)) {
      stop("data IDs must match the design IDs exactly.", call. = FALSE)
    }
    return(assignment$Z[index])
  }
  if (nrow(data) != length(assignment$Z)) {
    stop("data must have the same number of rows as assignment.", call. = FALSE)
  }
  assignment$Z
}

.design_covariates <- function(assignment, data, whitened = FALSE) {
  design <- assignment$design
  X <- if (whitened) design$whitened else design$X
  if (!is.null(design$id_name)) {
    ids <- data[[design$id_name]]
    index <- match(ids, design$unit_id)
    return(X[index, , drop = FALSE])
  }
  X
}

.prepare_estimation_covariates <- function(data, covariate_formula) {
  if (is.null(covariate_formula)) {
    return(NULL)
  }
  .prepare_model_matrix(
    data_frame = data,
    formula = covariate_formula,
    formula_missing = FALSE
  )$matrix
}

.parse_treatment <- function(treatment, data, treated = NULL) {
  if (is.numeric(treatment)) {
    return(.validate_assignment(treatment, nrow(data), min_group_size = 2L))
  }
  if (!(is.factor(treatment) || is.character(treatment)) || anyNA(treatment)) {
    stop("The treatment column must be binary numeric, factor, or character.",
         call. = FALSE)
  }
  levels <- unique(as.character(treatment))
  if (length(levels) != 2L) {
    stop("The treatment column must have exactly two observed levels.", call. = FALSE)
  }
  if (is.null(treated) || length(treated) != 1L || is.na(treated) ||
      !as.character(treated) %in% levels) {
    stop("treated must identify one observed treatment level for nonnumeric treatment.",
         call. = FALSE)
  }
  .validate_assignment(
    as.numeric(as.character(treatment) == as.character(treated)),
    nrow(data), min_group_size = 2L
  )
}

.parse_formula <- function(formula, data, treated = NULL) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    stop("formula must be a two-sided formula.", call. = FALSE)
  }
  if (!is.data.frame(data)) {
    stop("data must be a data frame.", call. = FALSE)
  }
  response <- formula[[2L]]
  if (!is.name(response) || !as.character(response) %in% names(data)) {
    stop("The formula response must be one column in data.", call. = FALSE)
  }
  rhs <- .unwrap_parentheses(formula[[3L]])
  estimator <- NULL
  treatment_name <- NULL
  covariate_terms <- list()
  if (is.name(rhs)) {
    treatment_name <- as.character(rhs)
    estimator <- "dim"
  } else if (is.call(rhs) && identical(rhs[[1L]], as.name("+"))) {
    terms <- .flatten_addition(rhs)
    if (length(terms) < 1L || !is.name(terms[[1L]])) {
      stop("The first right-hand-side term must be an untransformed treatment column.",
           call. = FALSE)
    }
    treatment_name <- as.character(terms[[1L]])
    covariate_terms <- terms[-1L]
    estimator <- "ancova"
  } else if (is.call(rhs) && identical(rhs[[1L]], as.name("*"))) {
    left <- .unwrap_parentheses(rhs[[2L]])
    if (!is.name(left) || !is.call(rhs[[3L]]) ||
        !identical(rhs[[3L]][[1L]], as.name("("))) {
      stop("Lin formulas must have the form Y ~ Z * (x1 + x2).", call. = FALSE)
    }
    right <- .unwrap_parentheses(rhs[[3L]])
    treatment_name <- as.character(left)
    covariate_terms <- .flatten_addition(right)
    if (length(covariate_terms) == 0L) {
      stop("Lin formulas must include at least one covariate.", call. = FALSE)
    }
    estimator <- "lin"
  } else {
    stop("formula must be Y ~ Z, Y ~ Z + x, or Y ~ Z * (x1 + x2).",
         call. = FALSE)
  }
  if (!treatment_name %in% names(data)) {
    stop("The treatment column is not found in data.", call. = FALSE)
  }
  if (length(covariate_terms) > 0L && any(vapply(covariate_terms, function(term) {
    treatment_name %in% all.vars(term)
  }, logical(1)))) {
    stop("Treatment terms may not appear among the adjustment covariates.",
         call. = FALSE)
  }
  parsed_treatment <- .parse_treatment(data[[treatment_name]], data, treated)
  Y_obs <- data[[as.character(response)]]
  .validate_finite_numeric(Y_obs, "The outcome column")
  list(
    Y_obs = as.numeric(Y_obs),
    Z = parsed_treatment$Z,
    outcome_name = as.character(response),
    treatment_name = treatment_name,
    covariate_formula = .make_covariate_formula(
      covariate_terms, environment(formula)
    ),
    has_covariates = length(covariate_terms) > 0L,
    estimator = estimator
  )
}

.parse_selectors <- function(data, outcome, treatment, covariates,
                                    estimator, treated = NULL) {
  if (!is.data.frame(data)) {
    stop("data must be a data frame.", call. = FALSE)
  }
  if (length(estimator) != 1L || !is.character(estimator) ||
      is.na(estimator) || !estimator %in% c("dim", "ancova", "lin")) {
    stop("estimator must be one of 'dim', 'ancova', or 'lin'.", call. = FALSE)
  }
  outcome <- .validate_column_selector(outcome, "outcome", data)
  treatment <- .validate_column_selector(treatment, "treatment", data)
  covariates <- .validate_covariate_selectors(covariates, data)
  if (outcome == treatment || treatment %in% covariates || outcome %in% covariates) {
    stop("outcome, treatment, and covariates must be distinct columns.",
         call. = FALSE)
  }
  if (estimator %in% c("ancova", "lin") && length(covariates) == 0L) {
    stop(sprintf("estimator = '%s' requires at least one covariate.", estimator),
         call. = FALSE)
  }
  parsed_treatment <- .parse_treatment(data[[treatment]], data, treated)
  Y_obs <- data[[outcome]]
  .validate_finite_numeric(Y_obs, "The outcome column")
  covariate_formula <- if (length(covariates) == 0L) {
    NULL
  } else {
    stats::reformulate(covariates)
  }
  list(
    Y_obs = as.numeric(Y_obs),
    Z = parsed_treatment$Z,
    outcome_name = outcome,
    treatment_name = treatment,
    covariate_formula = covariate_formula,
    has_covariates = length(covariates) > 0L,
    estimator = estimator
  )
}

# Internal estimator helpers.

.calc_sample_stats <- function(Y_obs, Z, X, criterion) {
  assignment <- .validate_assignment(Z, length(Y_obs), min_group_size = 2L)
  Y1 <- Y_obs[assignment$Z == 1]
  Y0 <- Y_obs[assignment$Z == 0]
  n <- length(Y_obs)
  n1 <- assignment$n_treat
  n0 <- assignment$n_control
  r1 <- n1 / n
  r0 <- n0 / n
  tau_dim <- mean(Y1) - mean(Y0)
  V_tt_hat_1 <- stats::var(Y1) / r1 + stats::var(Y0) / r0

  base <- list(
    n = n,
    n1 = n1,
    n0 = n0,
    r1 = r1,
    r0 = r0,
    tau_dim = as.numeric(tau_dim),
    V_tt_hat_1 = .clamp_variance(V_tt_hat_1),
    V_tt_hat_2 = NULL,
    R2_hat = NULL,
    v_K_a = NULL,
    correction_factor = 1,
    K = criterion$K,
    criterion_type = criterion$type,
    accept_prob = criterion$accept_prob,
    acceptance_mass = criterion$acceptance_mass,
    threshold = criterion$threshold
  )

  if (is.null(X)) {
    return(base)
  }

  covariance <- .covariance(X)
  X1 <- X[assignment$Z == 1, , drop = FALSE]
  X0 <- X[assignment$Z == 0, , drop = FALSE]
  S_inv <- covariance$inverse

  S_Y1X <- matrix(stats::cov(Y1, X1), nrow = 1L)
  S_Y0X <- matrix(stats::cov(Y0, X0), nrow = 1L)
  S_tauX <- as.numeric((S_Y1X - S_Y0X) %*% S_inv %*% t(S_Y1X - S_Y0X))
  V_tt_hat_2 <- .clamp_variance(base$V_tt_hat_1 - S_tauX)

  explained_variance <- .covariate_explained_variance(S_Y1X, S_Y0X, r1, r0, S_inv)
  r2_x <- if (V_tt_hat_2 == 0) {
    if (abs(explained_variance) < 1e-10) 0 else {
      stop("R2_hat is undefined.", call. = FALSE)
    }
  } else {
    explained_variance / V_tt_hat_2
  }
  if (!is.finite(r2_x) || r2_x < -1e-8 || r2_x > 1 + 1e-8) {
    stop("The sample R2 estimate is outside its valid range.", call. = FALSE)
  }
  r2_x <- min(1, max(0, r2_x))
  correction_factor <- .correction_factor(r2_x, criterion)

  base$V_tt_hat_2 <- V_tt_hat_2
  base$R2_hat <- as.numeric(r2_x)
  base$v_K_a <- criterion$v_K_a
  base$correction_factor <- as.numeric(correction_factor)
  base
}

.estimate_dim <- function(sample_stats) {
  se_neyman <- sqrt(sample_stats$V_tt_hat_1 * sample_stats$correction_factor) /
    sqrt(sample_stats$n)
  se_ding <- if (is.null(sample_stats$V_tt_hat_2)) {
    NULL
  } else {
    sqrt(sample_stats$V_tt_hat_2 * sample_stats$correction_factor) /
      sqrt(sample_stats$n)
  }
  list(
    tau_hat = sample_stats$tau_dim,
    se_neyman = as.numeric(se_neyman),
    se_ding = if (is.null(se_ding)) NULL else as.numeric(se_ding)
  )
}

.estimate_ancova <- function(Y_obs, Z, X) {
  if (is.null(X)) {
    stop("X is required for method 'ancova'.", call. = FALSE)
  }
  X_names <- paste0("X", seq_len(ncol(X)))
  model_data <- data.frame(Y = as.numeric(Y_obs), Z = as.numeric(Z), X)
  names(model_data) <- c("Y", "Z", X_names)
  formula <- stats::as.formula(paste(
    "Y ~ Z +", paste(X_names, collapse = " + ")
  ))
  fit <- stats::lm(formula, data = model_data)
  coefficient <- stats::coef(fit)["Z"]
  if (is.na(coefficient)) {
    stop("The ANCOVA model could not identify the treatment coefficient.",
         call. = FALSE)
  }
  covariance <- sandwich::vcovHC(fit, type = "HC2")
  se_ehw <- sqrt(covariance["Z", "Z"])
  list(tau_hat = coefficient, se_ehw = as.numeric(se_ehw), fit = fit)
}

.estimate_lin <- function(Y_obs, Z, X) {
  if (is.null(X)) {
    stop("X is required for method 'lin'.", call. = FALSE)
  }
  X_centered <- scale(X, center = TRUE, scale = FALSE)
  X_names <- paste0("X", seq_len(ncol(X_centered)))
  model_data <- data.frame(Y = as.numeric(Y_obs), Z = as.numeric(Z), X_centered)
  names(model_data) <- c("Y", "Z", X_names)
  formula <- stats::as.formula(paste(
    "Y ~ Z +",
    paste(X_names, collapse = " + "),
    "+",
    paste(paste0("Z:", X_names), collapse = " + ")
  ))
  fit <- stats::lm(formula, data = model_data)
  coefficient <- stats::coef(fit)["Z"]
  if (is.na(coefficient)) {
    stop("The Lin model could not identify the treatment coefficient.", call. = FALSE)
  }
  covariance <- sandwich::vcovHC(fit, type = "HC2")
  se_ehw <- sqrt(covariance["Z", "Z"])
  list(tau_hat = coefficient, se_ehw = as.numeric(se_ehw), fit = fit)
}

.estimate_lin_r2 <- function(estimate) {
  hc2_variance <- estimate$standard_error^2
  if (hc2_variance == 0) {
    return(0)
  }

  assignment <- estimate$assignment
  treated <- .assignment_vector(assignment, estimate$data) == 1
  r1 <- mean(treated)
  r0 <- mean(!treated)
  # Use the retained design coordinates, whose covariance is the identity.
  X <- .design_covariates(assignment, estimate$data, whitened = TRUE)
  residuals <- stats::residuals(estimate$fit)
  treated_covariance <- stats::cov(X[treated, , drop = FALSE], residuals[treated])
  control_covariance <- stats::cov(X[!treated, , drop = FALSE], residuals[!treated])
  explained_variance <- .covariate_explained_variance(
    treated_covariance, control_covariance, r1, r0
  ) / estimate$n
  # Bound the explained fraction when the sample covariance is noisy.
  r2_w_x <- min(1, explained_variance / hc2_variance)
  # Residual covariances with regressors can be nonzero due to roundoff.
  if (r2_w_x <= .Machine$double.eps) 0 else r2_w_x
}

.estimate_sampling_variance <- function(estimate, r2_w_x = NULL) {
  variance <- estimate$standard_error^2
  if (estimate$estimator != "lin" || estimate$design_method != "rem") {
    return(variance)
  }
  r2_w_x <- .or_else(r2_w_x, .estimate_lin_r2(estimate))
  assignment <- estimate$assignment
  variance * .correction_factor(r2_w_x, assignment$design$criterion)
}

# Internal reference-distribution helpers.

.estimate_reference <- function(estimate) {
  design_method <- estimate$design_method
  if (!design_method %in% c("cre", "rem")) {
    stop("estimate has an unsupported design method.", call. = FALSE)
  }
  is_lin <- estimate$estimator == "lin"
  # Keep tests consistent with the stored interval on older normal Lin fits.
  if (design_method == "cre" ||
      (is_lin && identical(estimate$reference_distribution, "normal"))) {
    return(list(
      distribution = "normal",
      scale = estimate$standard_error,
      R2_hat = NULL,
      criterion = NULL
    ))
  }
  if (is_lin) {
    return(list(
      distribution = "rem",
      scale = estimate$standard_error,
      R2_hat = .or_else(estimate$R2_hat, .estimate_lin_r2(estimate)),
      criterion = estimate$assignment$design$criterion
    ))
  }
  r2_stats <- if (estimate$estimator != "dim") {
    assignment <- estimate$assignment
    .calc_sample_stats(
      Y_obs = estimate$data[[estimate$outcome_name]],
      Z = .assignment_vector(assignment, estimate$data),
      X = .design_covariates(assignment, estimate$data),
      criterion = assignment$design$criterion
    )
  } else {
    estimate$sample_stats
  }
  if (is.null(r2_stats) || is.null(r2_stats$R2_hat) ||
      !is.finite(r2_stats$R2_hat)) {
    stop("A ReM interval requires a finite sample R2 estimate.", call. = FALSE)
  }
  list(
    distribution = "rem",
    scale = estimate$unadjusted_standard_error,
    R2_hat = r2_stats$R2_hat,
    criterion = estimate$assignment$design$criterion
  )
}

.reference_quantile <- function(reference, probability, integration_tol) {
  if (reference$distribution == "normal") {
    return(stats::qnorm(probability))
  }
  .quantile_integration(
    R2 = reference$R2_hat,
    K = reference$criterion$K,
    criterion = reference$criterion,
    alpha = probability,
    integration_tol = integration_tol
  )
}

.truncated_d1_density <- function(x, K, threshold, acceptance_mass) {
  inside <- abs(x) <= sqrt(threshold)
  result <- numeric(length(x))
  if (!any(inside)) return(result)
  remaining_mass <- if (K == 1L) {
    rep(1, sum(inside))
  } else {
    stats::pchisq(threshold - x[inside]^2, df = K - 1L)
  }
  result[inside] <- stats::dnorm(x[inside]) * remaining_mass / acceptance_mass
  result
}

.integrate_d1 <- function(function_to_integrate, K, criterion,
                          integration_tol, upper = sqrt(criterion$threshold)) {
  stats::integrate(
    function(x) {
      function_to_integrate(x) * .truncated_d1_density(
        x, K = K, threshold = criterion$threshold,
        acceptance_mass = criterion$acceptance_mass
      )
    },
    lower = -sqrt(criterion$threshold), upper = upper, rel.tol = integration_tol,
    subdivisions = 2000L
  )$value
}

.quantile_integration <- function(R2, K, criterion, alpha, integration_tol) {
  if (criterion$acceptance_mass == 1 || R2 == 0) return(stats::qnorm(alpha))
  upper <- if (R2 == 1) {
    sqrt(criterion$threshold)
  } else {
    max(8, sqrt(R2 * criterion$threshold) + 8 * sqrt(1 - R2))
  }
  stats::uniroot(
    function(value) .rem_cdf(value, R2, K, criterion, integration_tol) - alpha,
    interval = c(-upper, upper), tol = integration_tol
  )$root
}

.quantile_simulation <- function(R2, K, criterion, alpha, n_sim, engine) {
  if (engine == "cpp") {
    return(as.numeric(get_quantile_cpp(
      R2 = R2, K = K, a = criterion$threshold, alpha = alpha, n_sim = n_sim
    )))
  }
  values <- numeric(n_sim)
  accepted <- 0L
  while (accepted < n_sim) {
    batch_size <- max(1000L, n_sim - accepted)
    d1 <- stats::rnorm(batch_size)
    remaining <- if (K > 1L) stats::rchisq(batch_size, K - 1L) else 0
    keep <- d1^2 + remaining <= criterion$threshold
    if (any(keep)) {
      values_to_add <- sqrt(R2) * d1[keep] +
        sqrt(1 - R2) * stats::rnorm(sum(keep))
      take <- min(length(values_to_add), n_sim - accepted)
      values[(accepted + 1L):(accepted + take)] <-
        abs(values_to_add[seq_len(take)])
      accepted <- accepted + take
    }
  }
  as.numeric(stats::quantile(values, probs = 2 * alpha - 1,
                             names = FALSE, type = 7))
}

.quantile <- function(R2, K, accept_prob = NULL, threshold = NULL,
                      alpha = 0.975,
                      method = c("integration", "simulation"),
                      integration_tol = 1e-8, n_sim = 100000L,
                      seed = NULL, engine = c("cpp", "R")) {
  inputs <- .validate_simulation_inputs(R2, K, alpha, n_sim)
  .validate_integration_tol(integration_tol)
  method <- match.arg(method)
  engine <- .validate_engine(match.arg(engine))
  criterion <- .resolve_criterion(
    accept_prob = accept_prob, threshold = threshold, K = inputs$K,
    require_criterion = TRUE
  )
  if (method == "integration") {
    return(.quantile_integration(
      inputs$R2, inputs$K, criterion, inputs$alpha, integration_tol
    ))
  }
  .with_seed(
    .validate_seed(seed),
    .quantile_simulation(
      inputs$R2, inputs$K, criterion, inputs$alpha, inputs$n_sim, engine
    )
  )
}
