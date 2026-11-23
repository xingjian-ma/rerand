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

  test <- rerand_test(inputs$estimates$lin, alternative = "greater")
  evaluation <- rerand:::rerand_evaluate(
    test, inputs$potential,
    potential_outcomes = c(control = "Y0", treated = "Y1")
  )
  expect_true(is.finite(evaluation$results["theoretical", "p_value"]))
  expect_true(evaluation$results["theoretical", "p_value"] >= 0)
  expect_true(evaluation$results["theoretical", "p_value"] <= 1)
})

test_that("Lin normal HC2 inference and theoretical ReM evaluation differ", {
  covariates <- expand.grid(x = c(-1, 1), w = c(-1, 1), noise = c(-1, 1))
  covariates <- covariates[rep(seq_len(nrow(covariates)), each = 10), ]
  n <- nrow(covariates)
  accept_prob <- 0.1
  design <- rerand_design(
    covariates, n_treat = n / 2, formula = ~ x, accept_prob = accept_prob
  )
  y0 <- with(covariates, 2 * x + 3 * w + noise)
  potential <- data.frame(Y0 = y0, Y1 = y0 + 1)
  mapping <- c(control = "Y0", treated = "Y1")
  # Adjusting for w leaves 2*x + noise, with variance 5*var(x).
  expected_r2 <- 4 / 5
  expected_cre_variance <- 4 * stats::var(2 * covariates$x + covariates$noise) / n
  nu <- stats::pchisq(stats::qchisq(accept_prob, df = 1), df = 3) / accept_prob
  expected_rem_variance <- expected_cre_variance * (1 - (1 - nu) * expected_r2)

  for (engine in c("R", "cpp")) {
    assignment <- rerand_assign(design, seed = 41, engine = engine)
    observed <- y0 + assignment$Z
    fit <- rerand_estimate(assignment, observed, formula = Y ~ Z * (w))
    selector <- rerand_estimate(
      assignment, observed, covariates = "w", estimator = "lin"
    )
    test <- rerand_test(fit, null = 1, alternative = "two.sided")
    fit_evaluation <- rerand_evaluate(fit, potential, mapping)
    test_evaluation <- rerand_evaluate(test, potential, mapping)

    expect_equal(confint(selector), confint(fit))
    expect_identical(test$reference_distribution, "normal")
    expect_equal(test$statistic, (fit$estimate - 1) / fit$standard_error)
    expect_equal(test$p_value, 2 * stats::pnorm(-abs(test$statistic)))
    expect_equal(test$critical_value, stats::qnorm(0.975))
    expect_identical(fit_evaluation$results["estimated", "R2"], NA_real_)
    expect_equal(fit_evaluation$theoretical_unadjusted_variance, expected_cre_variance)
    expect_equal(fit_evaluation$theoretical_variance, expected_rem_variance)
    expect_equal(fit_evaluation$results["theoretical", "R2"], expected_r2)
    expect_identical(test_evaluation$results["estimated", "R2"], NA_real_)
    expect_equal(test_evaluation$results["theoretical", "R2"], expected_r2)
    expect_lt(test_evaluation$results["theoretical", "critical_value"], test$critical_value)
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
