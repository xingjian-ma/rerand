---
type: status
project: rerand
updated: 2026-09-15
---

# Project Status

`rerand_estimate()` supports four outcome-input modes:

1. `outcome = NULL`, formula mode: use the response column already stored in
   the assignment's design data.
2. `outcome = "Y"`, selector mode: select a stored outcome column by name.
3. `outcome = observed_y`, formula mode: add a supplied numeric outcome vector
   under the formula response name.
4. `outcome = observed_y`, selector mode: use a supplied numeric outcome vector
   directly with `estimator` and `covariates` selectors.

`rerand_evaluate()` is now a public simulation-study function. It compares a
`rerand_estimate` or `rerand_test` object against finite-population theoretical
quantities when both potential outcomes are available.

The end-to-end vignette uses the public evaluation interface and states that it
is not generally applicable to empirical analyses, where one potential outcome
per unit is unobserved.

Documentation generation, Rcpp attribute generation, tests, and vignette
execution completed successfully. Root-level package build/check remain blocked
by Codex `.git` metadata paths that exceed Windows path-length limits.
