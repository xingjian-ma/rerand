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

#' Combine estimate objects for comparison
#'
#' @param ... Named `rerand_estimate` objects.
#' @param recursive Ignored; included for compatibility with the base generic.
#' @return A named estimate collection.
#' @export
c.rerand_estimate <- function(..., recursive = FALSE) {
  dots <- list(...)
  if (length(dots) == 1L && inherits(dots[[1L]], "rerand_estimate_collection")) {
    return(dots[[1L]])
  }
  .validate_estimate_objects(dots)
  object_names <- names(dots)
  if (is.null(object_names)) {
    object_names <- rep("", length(dots))
  }
  result <- list(estimates = dots)
  names(result$estimates) <- object_names
  class(result) <- c("rerand_estimate_collection", "list")
  result
}

#' Compare estimates from different estimators
#'
#' @param estimates A named collection created with [c.rerand_estimate()].
#' @return An object of class `rerand_compare`.
#' @export
rerand_compare <- function(estimates) {
  estimates <- .validate_estimate_collection(estimates)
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
