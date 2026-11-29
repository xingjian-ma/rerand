make_estimate_data <- function(accept_prob = 1) {
  set.seed(12)
  n <- 40L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  id <- paste0("u", seq_len(n))
  design_data <- data.frame(id = id, x1 = x1, x2 = x2)
  design <- rerand_design(
    design_data, n_treat = n / 2, id = "id", accept_prob = accept_prob
  )
  assignment <- rerand_assign(design, seed = 21)
  Y0 <- 0.5 * x1 + rnorm(n)
  Y1 <- Y0 + 1 + 0.5 * x2
  data <- data.frame(
    id = id, Y = ifelse(assignment$Z == 1, Y1, Y0),
    Z = assignment$Z, x1 = x1, x2 = x2, x3 = x3,
    Y0 = Y0, Y1 = Y1
  )
  list(data = data, design = design, assignment = assignment)
}

test_that("estimate is assignment-first and supports stored or supplied outcomes", {
  inputs <- make_estimate_data()
  dim <- rerand_estimate(inputs$assignment, inputs$data$Y, formula = Y ~ Z)
  ancova <- rerand_estimate(
    inputs$assignment, inputs$data$Y, formula = Y ~ Z + x1 + x2
  )
  lin <- rerand_estimate(
    inputs$assignment, inputs$data$Y, formula = Y ~ Z * (x1 + x2)
  )

  expect_s3_class(dim, "rerand_estimate")
  expect_equal(dim$estimator, "dim")
  expect_true(is.finite(dim$estimate))
  expect_true(is.finite(dim$standard_error))
  expect_equal(dim$se_type, "neyman")
  expect_equal(ancova$estimator, "ancova")
  expect_s3_class(ancova$fit, "lm")
  expect_equal(ancova$se_type, "hc2")
  expect_equal(lin$estimator, "lin")
  expect_s3_class(lin$fit, "lm")
  expect_true(is.finite(lin$standard_error))
  expect_equal(unname(coef(lin)), lin$estimate)
  expect_equal(dim(vcov(lin)), c(1, 1))

  stored_design <- rerand_design(
    data.frame(
      id = inputs$data$id, x1 = inputs$data$x1, x2 = inputs$data$x2,
      Y = inputs$data$Y
    ),
    n_treat = nrow(inputs$data) / 2,
    formula = ~ x1 + x2,
    id = "id",
    accept_prob = 1
  )
  stored_assignment <- rerand_assign(stored_design, seed = 21)
  expect_identical(stored_assignment$Z, inputs$assignment$Z)
  stored_formula <- rerand_estimate(stored_assignment, formula = Y ~ Z)
  expect_equal(stored_formula$estimate, dim$estimate)

  selector <- rerand_estimate(
    stored_assignment, outcome = "Y", treatment = "Z",
    covariates = c("x1", "x2"), estimator = "lin"
  )
  expect_equal(selector$estimator, "lin")
  expect_equal(selector$outcome_name, "Y")
  expect_equal(selector$treatment_name, "Z")
  expect_equal(selector$analysis_covariates, c("x1", "x2"))
  expect_warning(
    dim_selector <- rerand_estimate(
      stored_assignment, outcome = "Y", treatment = "Z",
      covariates = "x1", estimator = "dim"
    ),
    "covariates are ignored"
  )
  expect_equal(dim_selector$estimator, "dim")

  expect_warning(
    formula_priority <- rerand_estimate(
      stored_assignment, formula = Y ~ Z,
      outcome = "Y", treatment = "Z", estimator = "lin", covariates = "x1"
    ),
    "formula takes priority"
  )
  expect_equal(formula_priority$estimator, "dim")

  expect_error(
    rerand_estimate(inputs$design, inputs$data$Y, formula = Y ~ Z),
    "rerand_assignment"
  )
  expect_error(
    rerand_estimate(inputs$assignment, formula = Y ~ Z),
    "formula response"
  )
  expect_error(
    rerand_estimate(stored_assignment, inputs$data$Y, formula = Y ~ Z),
    "already contain"
  )

  expect_error(
    rerand_estimate(inputs$assignment, inputs$data$Y, formula = Y ~ Z:x1),
    "formula must be"
  )
  expect_error(
    rerand_estimate(inputs$assignment, inputs$data$Y, formula = Y ~ Z * x1),
    "Lin formulas"
  )
  expect_error(
    rerand_estimate(inputs$assignment, inputs$data$Y, formula = Y ~ Z + Z:x1),
    "Treatment terms"
  )
  expect_error(
    rerand_estimate(stored_assignment, outcome = "Y",
                    treatment = "Z"),
    "estimator"
  )
  expect_error(
    rerand_estimate(stored_assignment, outcome = "Y",
                    treatment = "Z", estimator = "unknown"),
    "estimator"
  )
  expect_error(
    rerand_estimate(stored_assignment, outcome = "Y",
                    treatment = "Z", estimator = "ancova"),
    "requires"
  )

  factor_assignment <- stored_assignment
  factor_assignment$design$data$group <- ifelse(
    factor_assignment$Z == 1, "treated", "control"
  )
  expect_true(is.finite(rerand_estimate(
    factor_assignment, formula = Y ~ group, treated = "treated"
  )$estimate))
  expect_error(
    rerand_estimate(factor_assignment, formula = Y ~ group),
    "treated must"
  )

  vector_selector <- rerand_estimate(
    inputs$assignment, outcome = inputs$data$Y, estimator = "ancova",
    covariates = c("x1", "x2")
  )
  expect_equal(vector_selector$outcome_name, "outcome")
  expect_false("Y" %in% names(inputs$assignment$design$data))
})

test_that("estimation rejects an unsuccessful realized ReM assignment", {
  design <- rerand_design(data.frame(x = 1:8), n_treat = 3, threshold = 1e-6)
  outcome <- c(1, 3, 0, 2, 4, 7, 5, 0)
  for (engine in c("R", "cpp")) {
    expect_warning(
      assignment <- rerand_assign(
        design, max_tries = 3L, seed = 1L, engine = engine, on_failure = "warn"
      ),
      "Maximum tries"
    )
    expect_false(assignment$accepted)
    expect_gt(assignment$mahalanobis, design$criterion$threshold)
    for (formula in list(Y ~ Z, Y ~ Z + x, Y ~ Z * (x))) {
      expect_error(
        rerand_estimate(assignment, outcome, formula),
        "did not meet the balance criterion"
      )
    }
  }
})

test_that("estimation keeps outcome and treatment out of covariate adjustment", {
  inputs <- make_estimate_data()
  assignment <- inputs$assignment
  outcome <- inputs$data$Y
  expect_error(
    rerand_estimate(assignment, formula = Z ~ Z),
    "Outcome and treatment must be distinct columns"
  )
  for (formula in list(Y ~ Z + Y, Y ~ Z + I(Y^2), Y ~ Z * (x1 + I(Y)))) {
    expect_error(
      rerand_estimate(assignment, outcome, formula),
      "outcome may not appear among the adjustment covariates"
    )
  }
  fit <- rerand_estimate(assignment, outcome, Y ~ Z + I(x1^2))
  expect_true(is.finite(fit$standard_error))

  assignment$design$data$group <- assignment$Z
  expect_error(
    rerand_estimate(assignment, formula = Z ~ group),
    "Outcome and treatment must be distinct columns"
  )
  expect_error(
    rerand_estimate(assignment, outcome, Y ~ group + I(Z^2)),
    "Treatment terms may not appear"
  )
  expect_error(
    rerand_estimate(assignment, outcome, treatment = "group",
                    covariates = "Z", estimator = "ancova"),
    "Treatment terms may not appear"
  )
})

test_that("selectors use literal column names for covariate adjustment", {
  inputs <- make_estimate_data(accept_prob = 0.3)
  assignment <- inputs$assignment
  data <- assignment$design$data
  data$a <- inputs$data$x1
  data$b <- inputs$data$x2
  data[["a-b"]] <- inputs$data$x3
  data[["pre score"]] <- data$a^2
  data[["."]] <- data$a * data$b
  assignment$design$data <- data
  outcome <- inputs$data$Y
  formulas <- list(
    ancova = Y ~ Z + `a-b` + `pre score` + base::identity(.),
    lin = Y ~ Z * (`a-b` + `pre score` + base::identity(.))
  )
  for (estimator in names(formulas)) {
    formula_fit <- rerand_estimate(assignment, outcome, formulas[[estimator]])
    selector_fit <- rerand_estimate(
      assignment, outcome, covariates = c("a-b", "pre score", "."),
      estimator = estimator
    )
    expect_equal(selector_fit$analysis_covariates, formula_fit$analysis_covariates)
    expect_equal(selector_fit$estimate, formula_fit$estimate)
    expect_equal(selector_fit$standard_error, formula_fit$standard_error)
    expect_equal(selector_fit$R2_hat, formula_fit$R2_hat)
    expect_equal(confint(selector_fit), confint(formula_fit))
  }
})
