make_evaluation_inputs <- function(accept_prob = 1) {
  set.seed(44)
  n <- 80L
  X <- scale(cbind(x1 = rnorm(n), x2 = rnorm(n)), center = TRUE, scale = FALSE)
  id <- paste0("u", seq_len(n))
  design_data <- data.frame(id = id, X)
  design <- rerand_design(
    design_data, n_treat = n / 2, id = "id", accept_prob = accept_prob
  )
  assignment <- rerand_assign(design, seed = 13)
  beta_control <- c(0.4, -0.2)
  beta_treated <- c(0.6, 0.1)
  epsilon_control <- rnorm(n)
  treatment_effect_residual <- rnorm(n, sd = 0.4)
  Y0 <- as.numeric(X %*% beta_control + epsilon_control)
  Y1 <- as.numeric(1 + X %*% beta_treated + epsilon_control +
                     treatment_effect_residual)
  data <- data.frame(
    id = id, Y = ifelse(assignment$Z == 1, Y1, Y0), Z = assignment$Z,
    x1 = X[, "x1"], x2 = X[, "x2"]
  )
  estimates <- list(
    dim = rerand_estimate(assignment, data$Y, formula = Y ~ Z),
    ancova = rerand_estimate(
      assignment, data$Y, formula = Y ~ Z + x1 + x2
    ),
    lin = rerand_estimate(
      assignment, data$Y, formula = Y ~ Z * (x1 + x2)
    )
  )
  list(
    data = data,
    potential = data.frame(Y0 = Y0, Y1 = Y1),
    assignment = assignment,
    estimates = estimates
  )
}

test_that("estimate evaluation reports CRE theoretical quantities", {
  inputs <- make_evaluation_inputs()
  estimate <- inputs$estimates$dim
  lin <- inputs$estimates$lin
  expect_equal(lin$sampling_variance, lin$standard_error^2)
  evaluation <- rerand:::rerand_evaluate(
    estimate, inputs$potential,
    potential_outcomes = c(control = "Y0", treated = "Y1")
  )
  expected_variance <- (
    stats::var(inputs$potential$Y1) / 0.5 +
      stats::var(inputs$potential$Y0) / 0.5 -
      stats::var(inputs$potential$Y1 - inputs$potential$Y0)
  ) / nrow(inputs$potential)

  expect_s3_class(evaluation, "rerand_evaluation")
  expect_identical(evaluation$type, "estimate")
  expect_equal(evaluation$estimand, mean(inputs$potential$Y1 - inputs$potential$Y0))
  expect_equal(evaluation$theoretical_variance, expected_variance)
  expect_identical(rownames(evaluation$results), c("estimated", "theoretical"))
  expect_equal(evaluation$results["estimated", "point_estimate"], estimate$estimate)
  expect_equal(
    evaluation$results["theoretical", "point_estimate"], evaluation$estimand
  )
  expect_equal(evaluation$results["estimated", "variance"], estimate$standard_error^2)
  expect_equal(evaluation$results["theoretical", "variance"], expected_variance)
  expect_false(any(c("reference_scale", "critical_value") %in%
                   names(evaluation$results)))
  expect_false(any(c(
    "signed_error", "absolute_error", "squared_error", "covered"
  ) %in% names(evaluation$results)))
  expect_output(print(evaluation), "theoretical evaluation")
})

test_that("test evaluation compares observed and theoretical test summaries", {
  inputs <- make_evaluation_inputs()
  estimate <- inputs$estimates$dim
  test <- rerand_test(estimate, alternative = "two.sided")
  evaluation <- rerand:::rerand_evaluate(
    test, inputs$potential,
    potential_outcomes = c(control = "Y0", treated = "Y1")
  )
  expected_variance <- (
    stats::var(inputs$potential$Y1) / 0.5 +
      stats::var(inputs$potential$Y0) / 0.5 -
      stats::var(inputs$potential$Y1 - inputs$potential$Y0)
  ) / nrow(inputs$potential)

  expect_identical(evaluation$type, "test")
  expect_identical(test$estimate_object, estimate)
  expect_identical(rownames(evaluation$results), c("estimated", "theoretical"))
  expect_equal(evaluation$results["estimated", "statistic"], test$statistic)
  expect_equal(
    evaluation$results["theoretical", "statistic"],
    estimate$estimate / sqrt(expected_variance)
  )
  expect_equal(
    evaluation$results["theoretical", "critical_value"], stats::qnorm(0.975)
  )
  expect_equal(
    evaluation$results["theoretical", "p_value"],
    2 * stats::pnorm(-abs(estimate$estimate / sqrt(expected_variance)))
  )
  expect_false(any(c(
    "signed_error", "absolute_error", "squared_error", "covered"
  ) %in% names(evaluation$results)))
})

test_that("ReM theoretical quantities match the input design and estimator", {
  inputs <- make_evaluation_inputs(accept_prob = 0.25)
  for (estimate in inputs$estimates) {
    evaluation <- rerand:::rerand_evaluate(
      estimate, inputs$potential,
      potential_outcomes = c(control = "Y0", treated = "Y1")
    )
    expect_identical(evaluation$design_method, "rem")
    expect_identical(
      evaluation$results["estimated", "point_estimate"], estimate$estimate
    )
    expect_true(is.finite(evaluation$theoretical_variance))
    expect_true(evaluation$theoretical_variance >= 0)
    expect_true(is.finite(evaluation$theoretical_R2))
    expect_true(evaluation$theoretical_R2 >= 0)
    expect_true(evaluation$theoretical_R2 <= 1)
  }

  # The Lin fit includes all design covariates in this example.
  lin <- inputs$estimates$lin
  expect_equal(lin$sampling_variance, lin$standard_error^2)

  test <- rerand_test(inputs$estimates$lin, alternative = "greater")
  evaluation <- rerand:::rerand_evaluate(
    test, inputs$potential,
    potential_outcomes = c(control = "Y0", treated = "Y1")
  )
  expect_true(is.finite(evaluation$results["theoretical", "p_value"]))
  expect_true(evaluation$results["theoretical", "p_value"] >= 0)
  expect_true(evaluation$results["theoretical", "p_value"] <= 1)
})

test_that("Lin uses residual-based ReM variance, quantiles and tails", {
  covariates <- expand.grid(x = c(-1, 1), w = c(-1, 1), noise = c(-1, 1))
  covariates <- covariates[rep(seq_len(nrow(covariates)), each = 10), ]
  n <- nrow(covariates)
  n_treat <- 30L
  r1 <- n_treat / n
  r0 <- 1 - r1
  accept_prob <- 0.1
  design <- rerand_design(
    covariates, n_treat = n_treat, formula = ~ x, accept_prob = accept_prob
  )
  y0 <- with(covariates, 2 * x + 3 * w + noise)
  potential <- data.frame(Y0 = y0, Y1 = y0 + 1)
  mapping <- c(control = "Y0", treated = "Y1")
  # Adjusting for w leaves 2*x + noise, with variance 5*var(x).
  expected_r2 <- 4 / 5
  adjusted_variance <- stats::var(2 * covariates$x + covariates$noise)
  expected_cre_variance <- (1 / r1 + 1 / r0) * adjusted_variance / n
  nu <- stats::pchisq(stats::qchisq(accept_prob, df = 1), df = 3) / accept_prob
  expected_rem_variance <- expected_cre_variance * (1 - (1 - nu) * expected_r2)

  for (engine in c("R", "cpp")) {
    assignment <- rerand_assign(design, seed = 41, engine = engine)
    observed <- y0 + assignment$Z
    fit <- rerand_estimate(assignment, observed, formula = Y ~ Z * (w))
    ancova <- rerand_estimate(assignment, observed, formula = Y ~ Z + w)
    selector <- rerand_estimate(
      assignment, observed, covariates = "w", estimator = "lin"
    )
    null <- fit$estimate - 0.8 * fit$standard_error
    test <- rerand_test(fit, null = null, alternative = "two.sided")
    fit_evaluation <- rerand_evaluate(fit, potential, mapping)
    test_evaluation <- rerand_evaluate(test, potential, mapping)

    adjusted_covariance <- function(rows) {
      x <- covariates$x[rows]
      w <- covariates$w[rows]
      y <- observed[rows]
      stats::cov(x, y) - stats::cov(x, w) * stats::cov(w, y) / stats::var(w)
    }
    c1 <- adjusted_covariance(assignment$Z == 1)
    c0 <- adjusted_covariance(assignment$Z == 0)
    explained <- (c1^2 / r1 + c0^2 / r0 - (c1 - c0)^2) /
      (n * stats::var(covariates$x))
    estimated_r2 <- explained / fit$standard_error^2
    expected_estimate <- fit$standard_error^2 - (1 - nu) * explained
    limit <- sqrt(stats::qchisq(accept_prob, df = 1))
    mixture_cdf <- function(value) {
      stats::integrate(
        function(x) {
          stats::pnorm((value - sqrt(estimated_r2) * x) / sqrt(1 - estimated_r2)) *
            stats::dnorm(x) / accept_prob
        },
        -limit, limit
      )$value
    }

    expect_identical(fit$reference_distribution, "rem")
    expect_equal(fit$R2_hat, estimated_r2)
    expect_equal(fit$sampling_variance, expected_estimate)
    expect_lt(fit$sampling_variance, fit$standard_error^2)
    expect_equal(selector$sampling_variance, fit$sampling_variance)
    expect_equal(fit_evaluation$results["estimated", "variance"], expected_estimate)
    legacy_fit <- fit
    legacy_fit$sampling_variance <- NULL
    expect_equal(
      rerand_evaluate(legacy_fit, potential, mapping)$results,
      fit_evaluation$results
    )
    expect_equal(confint(selector), confint(fit))
    expect_equal(
      as.numeric(confint(fit)),
      fit$estimate + c(-1, 1) * fit$critical_value * fit$standard_error
    )
    expect_equal(mixture_cdf(fit$critical_value), 0.975)
    expect_lt(fit$critical_value, stats::qnorm(0.975))
    expect_identical(test$reference_distribution, "rem")
    expect_equal(test$statistic, 0.8)
    expect_equal(test$p_value, 2 * mixture_cdf(-abs(test$statistic)))
    expect_equal(test$critical_value, fit$critical_value)
    expect_equal(fit_evaluation$results["estimated", "R2"], estimated_r2)
    expect_equal(fit_evaluation$theoretical_unadjusted_variance, expected_cre_variance)
    expect_equal(fit_evaluation$theoretical_variance, expected_rem_variance)
    expect_equal(fit_evaluation$results["theoretical", "R2"], expected_r2)
    expect_equal(test_evaluation$results["estimated", "R2"], estimated_r2)
    expect_equal(test_evaluation$results["theoretical", "R2"], expected_r2)
    legacy_fit$reference_distribution <- "normal"
    legacy_fit$R2_hat <- NULL
    legacy_test <- rerand_test(legacy_fit, null = null, alternative = "two.sided")
    expect_identical(legacy_test$reference_distribution, "normal")
    expect_equal(legacy_test$p_value, 2 * stats::pnorm(-0.8))

    ancova_residuals <- stats::residuals(stats::lm(
      observed ~ assignment$Z + covariates$w
    ))
    treated <- assignment$Z == 1
    adjusted_treated <- stats::cov(covariates$x[treated], ancova_residuals[treated])
    adjusted_control <- stats::cov(covariates$x[!treated], ancova_residuals[!treated])
    explained_ancova <- (r0 * adjusted_treated + r1 * adjusted_control)^2 /
      (n * r0 * r1 * stats::var(covariates$x))
    ancova_test <- rerand_test(ancova, null = null, alternative = "two.sided")
    expect_equal(ancova$R2_hat, explained_ancova / ancova$standard_error^2)
    expect_equal(
      ancova$sampling_variance, ancova$standard_error^2 - (1 - nu) * explained_ancova
    )
    expect_equal(ancova_test$R2_hat, ancova$R2_hat)
    expect_equal(ancova_test$critical_value, ancova$critical_value)
  }
})

test_that("evaluation validates input objects and potential outcomes", {
  inputs <- make_evaluation_inputs()
  comparison <- rerand_compare(
    dim = inputs$estimates$dim, lin = inputs$estimates$lin
  )
  potential <- inputs$potential

  expect_error(
    rerand:::rerand_evaluate(comparison, potential,
                             potential_outcomes = c(control = "Y0", treated = "Y1")),
    "rerand_estimate or rerand_test"
  )
  expect_error(
    rerand:::rerand_evaluate(inputs$assignment, potential,
                             potential_outcomes = c(control = "Y0", treated = "Y1")),
    "rerand_estimate or rerand_test"
  )
  invalid_test <- rerand_test(inputs$estimates$dim)
  invalid_test$estimate_object <- NULL
  expect_error(
    rerand:::rerand_evaluate(invalid_test, potential,
                             potential_outcomes = c(control = "Y0", treated = "Y1")),
    "rerand_estimate or rerand_test"
  )
  expect_error(
    rerand:::rerand_evaluate(inputs$estimates$dim, potential,
                             potential_outcomes = c(control = "Y0", treated = "Y0")),
    "distinct"
  )
  expect_error(
    rerand:::rerand_evaluate(inputs$estimates$dim, potential[, 1, drop = FALSE],
                             potential_outcomes = c(control = "Y0", treated = "Y1")),
    "exactly two"
  )
  expect_error(
    rerand:::rerand_evaluate(inputs$estimates$dim, potential[-1, ],
                             potential_outcomes = c(control = "Y0", treated = "Y1")),
    "one row"
  )
  expect_error(
    rerand:::rerand_evaluate(inputs$estimates$dim, potential,
                             potential_outcomes = c(control = "Y0", treated = "Y1"),
                             integration_tol = 0),
    "strictly between"
  )
})
