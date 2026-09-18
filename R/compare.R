# Internal estimate collection and comparison helpers.

.estimate_provenance <- function(estimate) {
  assignment <- estimate$assignment
  design <- assignment$design
  list(
    n = estimate$n,
    Z = as.numeric(assignment$Z),
    unit_id = design$unit_id,
    design_method = estimate$design_method,
    criterion_type = estimate$criterion_type,
    accept_prob = estimate$accept_prob,
    threshold = estimate$threshold,
    n_treat = design$n_treat
  )
}

.combine_estimates <- function(...) {
  .validate_estimates(list(...))
}

#' Compare estimates from different estimators
#'
#' @param ... Named `rerand_estimate` objects produced from the same assignment
#'   design and confidence level.
#' @return An object of class `rerand_compare`.
#' @references
#' Li, X. and Ding, P. (2020). Rerandomization and regression adjustment.
#' *Journal of the Royal Statistical Society: Series B*, 82(1), 241-268.
#' doi:10.1111/rssb.12353.
#' @examples
#' set.seed(1)
#' covariates <- data.frame(x1 = rnorm(40), x2 = rnorm(40))
#' design <- rerand_design(covariates, n_treat = 20, accept_prob = 1)
#' assignment <- rerand_assign(design, seed = 2, engine = "R")
#' outcome <- assignment$Z + covariates$x1 + rnorm(40)
#' dim_fit <- rerand_estimate(assignment, outcome, formula = Y ~ Z)
#' lin_fit <- rerand_estimate(
#'   assignment, outcome, formula = Y ~ Z * (x1 + x2)
#' )
#' rerand_compare(dim = dim_fit, lin = lin_fit)
#' @export
rerand_compare <- function(...) {
  estimates <- .combine_estimates(...)
  reference <- .estimate_provenance(estimates[[1L]])
  levels <- vapply(estimates, function(x) x$level, numeric(1))
  if (any(abs(levels - levels[[1L]]) > 1e-12)) {
    stop("estimates must use the same confidence level.", call. = FALSE)
  }
  for (estimate in estimates[-1L]) {
    .validate_provenance_compatible(
      reference, .estimate_provenance(estimate)
    )
  }
  object_names <- names(estimates)
  table <- data.frame(
    method = object_names,
    estimator = vapply(estimates, `[[`, character(1), "estimator"),
    estimate = vapply(estimates, `[[`, numeric(1), "estimate"),
    standard_error = vapply(estimates, `[[`, numeric(1), "standard_error"),
    lower = vapply(estimates, function(x) x$interval[1L, 1L], numeric(1)),
    upper = vapply(estimates, function(x) x$interval[1L, 2L], numeric(1)),
    design_method = vapply(estimates, `[[`, character(1), "design_method"),
    reference_distribution = vapply(
      estimates, `[[`, character(1), "reference_distribution"
    ),
    level = levels,
    row.names = object_names,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  result <- list(
    results = table,
    estimates = estimates,
    level = levels[[1L]],
    design_method = reference$design_method,
    criterion_type = reference$criterion_type,
    accept_prob = reference$accept_prob,
    threshold = reference$threshold,
    n = reference$n
  )
  class(result) <- c("rerand_compare", "list")
  result
}

#' @export
print.rerand_compare <- function(x, ...) {
  cat("Rerandomization estimate comparison\n")
  print(x$results, row.names = FALSE)
  invisible(x)
}

#' @export
summary.rerand_compare <- function(object, ...) {
  result <- object[c(
    "results", "level", "design_method", "criterion_type", "accept_prob",
    "threshold", "n"
  )]
  class(result) <- c("summary.rerand_compare", "list")
  result
}

#' @export
print.summary.rerand_compare <- function(x, ...) {
  print.rerand_compare(x, ...)
  invisible(x)
}
