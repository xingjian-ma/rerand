make_test_data <- function(accept_prob = 1) {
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

test_that("rerand_test returns complete CRE test summaries", {
  inputs <- make_test_data()
  estimate <- rerand_estimate(inputs$assignment, inputs$data$Y, formula = Y ~ Z)
  greater <- rerand_test(estimate)
  expect_s3_class(greater, "rerand_test")
  expect_equal(greater$alternative, "greater")
  expect_equal(greater$reference_distribution, "normal")
  expect_equal(greater$critical_value, stats::qnorm(0.95))
  expect_equal(greater$p_value,
               stats::pnorm(greater$statistic, lower.tail = FALSE))
  expect_true(is.logical(greater$reject))
  expect_output(print(greater), "Rerandomization hypothesis test")
})

test_that("rerand_test supports lower and two-sided alternatives", {
  inputs <- make_test_data()
  estimate <- rerand_estimate(inputs$assignment, inputs$data$Y, formula = Y ~ Z)
  less <- rerand_test(estimate, alternative = "less")
  two_sided <- rerand_test(estimate, alternative = "two.sided")
  expect_equal(less$critical_value, stats::qnorm(0.05))
  expect_equal(two_sided$critical_value, stats::qnorm(0.975))
  expect_equal(two_sided$p_value,
               min(1, 2 * min(less$p_value, rerand_test(estimate)$p_value)))
})

test_that("rerand_test uses ReM tails and validates inputs", {
  inputs <- make_test_data(0.2)
  estimate <- rerand_estimate(inputs$assignment, inputs$data$Y, formula = Y ~ Z)
  result <- rerand_test(estimate)
  expect_equal(result$reference_distribution, "rem")
  expect_true(is.finite(result$p_value))
  expect_true(is.finite(result$critical_value))
  expect_error(rerand_test(inputs$assignment), "rerand_estimate")
  expect_error(rerand_test(estimate, null = Inf), "null")
  expect_error(rerand_test(estimate, alpha = 1), "alpha")
  expect_error(rerand_test(estimate, alternative = "invalid"), "alternative")
  expect_error(rerand_test(estimate, integration_tol = 1), "integration_tol")
})
