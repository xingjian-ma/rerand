rerand_evaluate <- function(result, newdata, potential_outcomes) {
  estimates <- if (inherits(result, "rerand_estimate")) {
    named <- list(result)
    names(named) <- result$estimator
    named
  } else if (inherits(result, "rerand_compare")) {
    result$estimates
  } else {
    stop("result must be a rerand_estimate or rerand_compare object.",
         call. = FALSE)
  }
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
  if (any(!vapply(newdata, is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(newdata)))) {
    stop("newdata potential outcomes must be finite numeric columns.",
         call. = FALSE)
  }
  if (length(estimates) < 1L || any(!vapply(
    estimates, inherits, logical(1), "rerand_estimate"
  ))) {
    stop("result does not contain valid rerand_estimate objects.", call. = FALSE)
  }
  if (any(nrow(newdata) != vapply(
    estimates, function(x) x$n, integer(1)
  ))) {
    stop("newdata must have one row for each design unit.", call. = FALSE)
  }

  control <- newdata[[potential_outcomes[["control"]]]]
  treated <- newdata[[potential_outcomes[["treated"]]]]
  true_effect <- mean(treated - control)
  object_names <- names(estimates)
  if (is.null(object_names) || any(!nzchar(object_names))) {
    object_names <- vapply(estimates, `[[`, character(1), "estimator")
  }
  table <- data.frame(
    method = object_names,
    estimator = vapply(estimates, `[[`, character(1), "estimator"),
    estimate = vapply(estimates, `[[`, numeric(1), "estimate"),
    signed_error = vapply(estimates, function(x) x$estimate - true_effect,
                          numeric(1)),
    absolute_error = vapply(
      estimates, function(x) abs(x$estimate - true_effect), numeric(1)
    ),
    squared_error = vapply(
      estimates, function(x) (x$estimate - true_effect)^2, numeric(1)
    ),
    lower = vapply(estimates, function(x) x$interval[1L, 1L], numeric(1)),
    upper = vapply(estimates, function(x) x$interval[1L, 2L], numeric(1)),
    covered = vapply(
      estimates,
      function(x) isTRUE(true_effect >= x$interval[1L, 1L] &&
                          true_effect <= x$interval[1L, 2L]),
      logical(1)
    ),
    row.names = object_names,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  evaluation <- list(
    results = table,
    true_effect = as.numeric(true_effect),
    potential_outcome_names = potential_outcomes,
    n = nrow(newdata),
    source = result
  )
  class(evaluation) <- c("rerand_evaluation", "list")
  evaluation
}

#' @exportS3Method print rerand_evaluation
print.rerand_evaluation <- function(x, ...) {
  cat("Rerandomization evaluation\n")
  cat("  true effect: ", format(x$true_effect), "\n", sep = "")
  print(x$results, row.names = FALSE)
  invisible(x)
}

#' @exportS3Method summary rerand_evaluation
summary.rerand_evaluation <- function(object, ...) {
  result <- object[c(
    "results", "true_effect", "potential_outcome_names", "n"
  )]
  class(result) <- c("summary.rerand_evaluation", "list")
  result
}

#' @exportS3Method print summary.rerand_evaluation
print.summary.rerand_evaluation <- function(x, ...) {
  print.rerand_evaluation(x, ...)
  invisible(x)
}
