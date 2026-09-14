rerand
================

# rerand

The `rerand` package provides Mahalanobis rerandomization designs and
randomization-based treatment-effect estimators. The workflow keeps
design, assignment, estimation, hypothesis testing, and comparison as
separate objects, with design-aware confidence intervals stored on each
estimate.

## Installation

The development version can be installed from the repository with:

``` r
remotes::install_github("YOUR_USERNAME/rerand")
```

## Design and assignment

Prepare a data-frame design from pretreatment covariates, then generate
a realized assignment. A design uses either `accept_prob` or a direct
Mahalanobis `threshold`.

``` r
library(rerand)

set.seed(123)
covariates <- data.frame(
  id = paste0("unit-", seq_len(100)),
  age = rnorm(100, 45, 12),
  site = sample(c("A", "B", "C"), 100, replace = TRUE)
)

design <- rerand_design(
  covariates,
  n_treat = 50,
  formula = ~ age + site,
  id = "id",
  accept_prob = 0.1
)
assignment <- rerand_assign(design, seed = 123, engine = "cpp")
assigned_data <- as.data.frame(assignment)
```

`rerand_design()` returns a reusable `rerand_design` object. Every
estimate requires the corresponding `rerand_assignment`, including
complete randomization (`accept_prob = 1`).

## Estimation

`rerand_estimate()` takes the realized assignment as its first argument.
It uses the assignment’s design data and treatment indicator
automatically; supply the observed outcome only when it is not already a
design-data column. Formula mode derives the estimator:

``` r
Y0 <- 0.1 * covariates$age + rnorm(100)
Y1 <- Y0 + 1
observed_y <- ifelse(assignment$Z == 1, Y1, Y0)

dim_fit <- rerand_estimate(assignment, observed_y, formula = Y ~ Z)
ancova_fit <- rerand_estimate(
  assignment, observed_y, formula = Y ~ Z + age
)
lin_fit <- rerand_estimate(
  assignment, observed_y, formula = Y ~ Z * (age + site)
)
```

To retain an outcome already present in the input to `rerand_design()`,
use its `formula` argument to select only the pretreatment design
covariates; the full input data, including the outcome, remains
available from the assignment.

`Y ~ Z` is difference-in-means (DIM), `Y ~ Z + x` is additive ANCOVA,
and `Y ~ Z * (x1 + x2)` is Lin’s fully interacted estimator.
Alternatively, use string selectors with an explicit
`estimator = "dim"`, `"ancova"`, or `"lin"`. Formula mode takes priority
and warns once if selector arguments are supplied at the same time.

## Confidence intervals, tests, and comparison

Confidence intervals and hypothesis tests inherit the design method. CRE
uses a normal reference distribution; ReM uses the estimator’s
rerandomization mixture distribution.

``` r
confint(dim_fit)
rerand_test(dim_fit)
rerand_test(dim_fit, alternative = "two.sided")

comparison <- rerand_compare(c(dim = dim_fit, lin = lin_fit))
```

For an end-to-end workflow, see the package vignette
`vignette("rerand-pipeline", package = "rerand")`. It includes an
internal finite-population theoretical evaluation helper for simulation
and verification; that helper is not part of the public package API.
