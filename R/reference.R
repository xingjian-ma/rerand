# Internal reference-distribution helpers.

.estimate_reference <- function(estimate) {
  design_method <- estimate$design_method
  if (!design_method %in% c("cre", "rem")) {
    stop("estimate has an unsupported design method.", call. = FALSE)
  }
  if (design_method == "cre") {
    return(list(
      distribution = "normal",
      scale = estimate$standard_error,
      R2_hat = NULL,
      criterion = NULL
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
                          integration_tol) {
  limit <- sqrt(criterion$threshold)
  stats::integrate(
    function(x) {
      function_to_integrate(x) * .truncated_d1_density(
        x, K = K, threshold = criterion$threshold,
        acceptance_mass = criterion$acceptance_mass
      )
    },
    lower = -limit, upper = limit, rel.tol = integration_tol,
    subdivisions = 2000L
  )$value
}

.quantile_integration <- function(R2, K, criterion, alpha, integration_tol) {
  if (criterion$acceptance_mass == 1 || R2 == 0) return(stats::qnorm(alpha))
  if (R2 == 1) {
    limit <- sqrt(criterion$threshold)
    return(stats::uniroot(
      function(value) .integrate_d1(
        function(x) as.numeric(x <= value), K, criterion, integration_tol
      ) - alpha,
      interval = c(-limit, limit), tol = integration_tol
    )$root)
  }
  standard_deviation <- sqrt(1 - R2)
  cdf <- function(value) {
    .integrate_d1(
      function(x) stats::pnorm((value - sqrt(R2) * x) / standard_deviation),
      K, criterion, integration_tol
    )
  }
  upper <- max(8, sqrt(R2 * criterion$threshold) + 8 * standard_deviation)
  stats::uniroot(
    function(value) cdf(value) - alpha,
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
