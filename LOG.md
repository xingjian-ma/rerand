---
type: log
project: rerand
updated: 2026-09-15
---

# Project Log

## 2026-09-15

- Exported and documented `rerand_evaluate()` as a simulation-study function;
  it requires complete potential outcomes and is not generally applicable to
  empirical analyses.
- Updated the workflow vignette to call `rerand_evaluate()` publicly and state
  its simulation-only use.
- Regenerated package documentation and Rcpp attributes. Tests and vignette
  execution passed; the root-level build/check is blocked by Codex `.git`
  metadata paths exceeding Windows path-length limits.

## 2026-09-14

- Implemented the assignment-first `rerand_estimate()` interface, now the
function supports four outcome-input modes, due to the new `outcome` argument. The four modes are:
1. `outcome = NULL`, formula mode: use the response column already stored in
  the assignment's design data.
2. `outcome = "Y"`, selector mode: select a stored outcome column by name.
3. `outcome = observed_y`, formula mode: add a supplied numeric outcome vector
  under the formula response name.
4. `outcome = observed_y`, selector mode: use a supplied numeric outcome vector
  directly with `estimator` and `covariates` selectors.
- `rerand_evaluate()` now outputs a two-row data frame comparing theoretical
and estimated values.
- `vignette` now includes the full pipeline of rerandomization design.
