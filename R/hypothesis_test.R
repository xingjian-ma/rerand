# Internal reference-distribution CDF and hypothesis-test API.

.reference_cdf <- function(value, reference, integration_tol) {
  if (reference$distribution == "normal") {
    return(stats::pnorm(value))
  }
  .rem_cdf(
    value = value,
    R2 = reference$R2_hat,
    K = reference$criterion$K,
    criterion = reference$criterion,
    integration_tol = integration_tol
  )
}

.rem_cdf <- function(value, R2, K, criterion, integration_tol) {
  if (criterion$acceptance_mass == 1 || R2 == 0) {
    return(stats::pnorm(value))
  }
  if (R2 == 1) {
    limit <- sqrt(criterion$threshold)
    if (value <= -limit) return(0)
    if (value >= limit) return(1)
    return(.integrate_d1(
      function(x) as.numeric(x <= value), K, criterion, integration_tol
    ))
  }
  standard_deviation <- sqrt(1 - R2)
  .integrate_d1(
    function(x) stats::pnorm((value - sqrt(R2) * x) / standard_deviation),
    K, criterion, integration_tol
  )
}

.test_summary_from_reference <- function(estimate, null, alternative, alpha,
                                         reference, integration_tol) {
  statistic <- (estimate - null) / reference$scale
  cdf <- min(1, max(0, .reference_cdf(statistic, reference, integration_tol)))
  if (alternative == "greater") {
    critical_value <- .reference_quantile(reference, 1 - alpha, integration_tol)
    p_value <- max(0, 1 - cdf)
    reject <- statistic > critical_value
  } else if (alternative == "less") {
    critical_value <- .reference_quantile(reference, alpha, integration_tol)
    p_value <- cdf
    reject <- statistic < critical_value
  } else {
    critical_value <- .reference_quantile(
      reference, 1 - alpha / 2, integration_tol
    )
    p_value <- min(1, 2 * min(cdf, 1 - cdf))
    reject <- abs(statistic) > critical_value
  }
  list(
    statistic = as.numeric(statistic),
    reference_distribution = reference$distribution,
    critical_value = as.numeric(critical_value),
    p_value = as.numeric(p_value),
    reject = isTRUE(reject)
  )
}

#' Test a treatment effect under the assignment design
#'
#' @details
#' Lin tests use a standard normal reference distribution with the HC2
#' standard error under both complete randomization and rerandomization.
#' See [rerand_estimate()] for details.
#'
#' @param estimate A `rerand_estimate` object.
#' @param null Null value of the average treatment effect.
#' @param alternative Alternative hypothesis: `"greater"`, `"less"`, or
#'   `"two.sided"`.
#' @param alpha Significance level, strictly between 0 and 1.
#' @param integration_tol Relative tolerance for tests that use the ReM
#'   mixture distribution.
#' @return An object of class `rerand_test`.
#' @references
#' Li, X., Ding, P. and Rubin, D. B. (2018). Asymptotic theory of
#' rerandomization in treatment-control experiments. *Proceedings of the
#' National Academy of Sciences*, 115(37), 9157-9162.
#' doi:10.1073/pnas.1808191115.
#' @examples
#' set.seed(1)
#' covariates <- data.frame(x1 = rnorm(40), x2 = rnorm(40))
#' design <- rerand_design(covariates, n_treat = 20, accept_prob = 0.5)
#' assignment <- rerand_assign(design, seed = 2, engine = "R")
#' outcome <- assignment$Z + covariates$x1 + rnorm(40)
#' estimate <- rerand_estimate(assignment, outcome, formula = Y ~ Z)
#' rerand_test(estimate, null = 0, alternative = "two.sided")
#' @export
rerand_test <- function(estimate, null = 0,
                        alternative = c("greater", "less", "two.sided"),
                        alpha = 0.05, integration_tol = 1e-8) {
  .validate_test_inputs(estimate, null, alternative, alpha, integration_tol)
  alternative <- match.arg(alternative)
  reference <- .estimate_reference(estimate)
  test_summary <- .test_summary_from_reference(
    estimate$estimate, null, alternative, alpha, reference, integration_tol
  )
  result <- c(list(
    null = as.numeric(null),
    alternative = alternative,
    alpha = as.numeric(alpha),
    estimate = estimate$estimate,
    standard_error = reference$scale,
    R2_hat = reference$R2_hat,
    estimate_object = estimate
  ), test_summary)
  class(result) <- c("rerand_test", "list")
  result
}

#' @export
print.rerand_test <- function(x, ...) {
  cat("Rerandomization hypothesis test\n")
  cat("  alternative:   ", x$alternative, "\n", sep = "")
  cat("  statistic:     ", format(x$statistic), "\n", sep = "")
  cat("  p-value:       ", format(x$p_value), "\n", sep = "")
  cat("  reject:        ", x$reject, "\n", sep = "")
  invisible(x)
}

#' @export
summary.rerand_test <- function(object, ...) {
  result <- object[c(
    "null", "alternative", "alpha", "statistic", "reference_distribution",
    "critical_value", "p_value", "reject"
  )]
  class(result) <- c("summary.rerand_test", "list")
  result
}

#' @export
print.summary.rerand_test <- function(x, ...) {
  print.rerand_test(x, ...)
  invisible(x)
}
