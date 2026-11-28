make_interval_data <- function(accept_prob = 1) {
  set.seed(12)
  n <- 40L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  id <- paste0("u", seq_len(n))
  design <- rerand_design(
    data.frame(id = id, x1 = x1, x2 = x2), n_treat = n / 2,
    id = "id", accept_prob = accept_prob
  )
  assignment <- rerand_assign(design, seed = 21)
  Y0 <- 0.5 * x1 + rnorm(n)
  Y1 <- Y0 + 1 + 0.5 * x2
  data <- data.frame(
    id = id, Y = ifelse(assignment$Z == 1, Y1, Y0),
    Z = assignment$Z, x1 = x1, x2 = x2
  )
  list(data = data, assignment = assignment)
}

test_that("estimate includes design-aware confidence intervals", {
  cre <- make_interval_data()
  cre_estimates <- list(
    dim = rerand_estimate(cre$assignment, cre$data$Y, formula = Y ~ Z),
    ancova = rerand_estimate(
      cre$assignment, cre$data$Y, formula = Y ~ Z + x1 + x2
    ),
    lin = rerand_estimate(
      cre$assignment, cre$data$Y, formula = Y ~ Z * (x1 + x2)
    )
  )
  for (estimate in cre_estimates) {
    expect_s3_class(estimate, "rerand_estimate")
    expect_equal(estimate$reference_distribution, "normal")
    expect_equal(estimate$critical_value, stats::qnorm(0.975))
    expect_equal(confint(estimate), estimate$interval)
    expect_true(all(is.finite(estimate$interval)))
  }

  rem <- make_interval_data(accept_prob = 0.2)
  rem_estimates <- list(
    dim = rerand_estimate(rem$assignment, rem$data$Y, formula = Y ~ Z),
    ancova = rerand_estimate(
      rem$assignment, rem$data$Y, formula = Y ~ Z + x1 + x2
    ),
    lin = rerand_estimate(
      rem$assignment, rem$data$Y, formula = Y ~ Z * (x1 + x2)
    )
  )
  for (estimate in rem_estimates[c("dim", "ancova")]) {
    expect_equal(estimate$reference_distribution, "rem")
    expect_true(is.finite(estimate$R2_hat))
    expect_true(is.finite(estimate$critical_value))
    expect_true(all(is.finite(estimate$interval)))
  }

  lin <- rem_estimates$lin
  expect_identical(lin$design_method, "rem")
  expect_identical(lin$reference_distribution, "rem")
  expect_identical(lin$R2_hat, 0)
  expect_equal(
    as.numeric(confint(lin)),
    lin$estimate + c(-1, 1) * stats::qnorm(0.975) * lin$standard_error
  )
})

test_that("estimate fixes the confidence level", {
  inputs <- make_interval_data()
  estimate <- rerand_estimate(
    inputs$assignment, inputs$data$Y, formula = Y ~ Z, level = 0.9
  )
  expect_equal(estimate$level, 0.9)
  expect_error(confint(estimate, level = 0.95), "fixed")
  expect_error(rerand_estimate(
    inputs$assignment, inputs$data$Y, formula = Y ~ Z, level = 1
  ), "level")
})

test_that("the ReM reference handles a fully explained variance", {
  criterion <- rerand_design(
    data.frame(x = seq_len(40)), n_treat = 20, accept_prob = 0.2
  )$criterion
  reference <- list(distribution = "rem", R2_hat = 1, criterion = criterion)
  probability <- 0.975
  expected <- stats::qnorm(0.4 + probability * 0.2)
  critical_value <- rerand:::.reference_quantile(reference, probability, 1e-8)
  expect_equal(critical_value, expected)
  expect_equal(rerand:::.reference_cdf(expected, reference, 1e-8), probability)
})

test_that("simulation quantile preserves the random seed", {
  criterion <- rerand_design(
    data.frame(x1 = rnorm(20), x2 = rnorm(20)),
    n_treat = 10, accept_prob = 0.2
  )$criterion
  set.seed(22)
  before <- .Random.seed
  simulated <- rerand:::.quantile(
    R2 = 0.4, K = criterion$K, threshold = criterion$threshold,
    alpha = 0.975, method = "simulation", n_sim = 1000,
    seed = 9, engine = "R"
  )
  expect_identical(.Random.seed, before)
  expect_true(is.finite(simulated))
})
