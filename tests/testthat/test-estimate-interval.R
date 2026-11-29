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

test_that("DIM uses the selected baseline for its ReM variance and reference", {
  set.seed(72)
  n <- 100L
  data <- data.frame(x = stats::rnorm(n))
  for (accept_prob in c(1, 0.2)) {
    design <- rerand_design(data, n_treat = 40, accept_prob = accept_prob)
    assignment <- rerand_assign(design, seed = 10, engine = "R")
    z <- assignment$Z == 1
    y <- (1 + z) * data$x + stats::rnorm(n)
    r1 <- mean(z)
    r0 <- 1 - r1
    c1 <- stats::cov(y[z], data$x[z])
    c0 <- stats::cov(y[!z], data$x[!z])
    x_variance <- stats::var(data$x)
    neyman <- stats::var(y[z]) / r1 + stats::var(y[!z]) / r0
    ding <- neyman - (c1 - c0)^2 / x_variance
    explained <- (c1^2 / r1 + c0^2 / r0 - (c1 - c0)^2) / x_variance
    for (se_type in c("neyman", "ding")) {
      fit <- rerand_estimate(assignment, y, Y ~ Z, se_type = se_type)
      test <- rerand_test(fit, alternative = "two.sided")
      variance <- if (se_type == "neyman") neyman else ding
      r2 <- if (accept_prob < 1) explained / variance
      correction <- if (is.null(r2)) 1 else 1 - (1 - design$criterion$v_K_a) * r2
      expect_equal(fit$sample_stats$explained_variance,
                   if (accept_prob < 1) explained)
      expect_equal(fit$R2_hat, r2)
      expect_equal(test$R2_hat, r2)
      expect_equal(test$standard_error^2, variance / n)
      expect_equal(fit$sampling_variance, variance * correction / n)
      expect_equal(fit$standard_error^2, fit$sampling_variance)
      expect_equal(test$critical_value, fit$critical_value)
    }
  }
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
