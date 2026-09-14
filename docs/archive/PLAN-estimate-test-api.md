---
type: plan
project: rerand
task: "estimate-test-api"
status: archived
created: "2026-09-11"
updated: "2026-09-14"
---

# Estimate, test, and evaluation API plan

## 1. Goal

### Desired outcome

Remove public `rerand_inference()`, move design-aware confidence intervals to
`rerand_estimate()`, add `rerand_test()`, and keep `rerand_evaluate()` internal
for a finite-population evaluation vignette.

### Verifiable result

- Estimates expose point estimate, standard error, and fixed-level interval.
- `rerand_test()` supports `greater` (default), `less`, and `two.sided`.
- No `rerand_inference` API, class, documentation, or export remains.
- Evaluation is unexported and demonstrated only in a vignette.

## 2. Context

### Background

The current workflow separates estimation from CRE/ReM inference. The new
workflow makes estimates self-contained and adds design-aware asymptotic tests.

### Current state

- `R/inference.R` owns intervals, ReM quantiles, and the inference class.
- `R/compare.R` and `R/evaluate.R` consume inference objects.
- README, NEWS, tests, NAMESPACE, and Rd files expose the old API.

### Key files and modules

| Area | Path | Relevance |
|---|---|---|
| Estimate migration | `R/estimate.R`, `R/inference.R` | Move interval construction and remove inference objects. |
| Test and comparison | `R/hypothesis_test.R`, `R/compare.R`, `R/validate.R` | Add tests and compare estimate collections. |
| Evaluation/docs | `R/evaluate.R`, `vignettes/rerand-pipeline.Rmd`, `README.Rmd` | Internalize evaluation and document the package pipeline. |

### Worktree and Branch

- **Worktree:** `D:\\xingj\\Documents\\Research\\rerand-estimate-test-api`
- **Branch:** `codex/estimate-test-api`
- **Base branch:** `main`

### Dependencies and assumptions

- Existing CRE normal and ReM mixture asymptotic distributions remain unchanged.
- ReM mixture symmetry supports both one-sided and two-sided p-values.
- `rerand_test()` is asymptotic, not a Fisher randomization test.
- Add `knitr`, `rmarkdown`, and `VignetteBuilder: knitr` for the vignette.

## 3. Constraints

### Must not change or break

- Design, assignment, estimator formulas, R/C++ behavior, and RNG behavior.
- CRE/ReM interval calculations apart from their public owner.
- `vcov.rerand_estimate()` returning the selected standard-error square.

### Technical constraints

- Add `level = 0.95` and `integration_tol = 1e-8` to `rerand_estimate()`.
- Add `confint.rerand_estimate()` with fixed-level behavior.
- Implement `rerand_test(estimate, null = 0, alternative = c("greater", "less", "two.sided"), alpha = 0.05, integration_tol = 1e-8)`.
- Return complete test summaries: null, alternative, alpha, statistic,
  reference distribution, critical value, p-value, and rejection decision.
- Make `rerand_compare()` consume named `rerand_estimate` objects through
  `c.rerand_estimate()`.
- Keep `rerand_evaluate()` callable only as `rerand:::rerand_evaluate()`.

### Scope exclusions

- No inference compatibility aliases, new estimators, C++ changes, or Fisher test.
- No public evaluation help page or export.

### Safety and handling constraints

- Preserve unrelated user changes.
- Generate NAMESPACE and Rd files; never edit generated files manually.

## 4. Definition of Done

The task is complete when all batches are accepted, reviewed, and the final
acceptance is recorded.

## 5. Approved amendment: theoretical evaluation

Approved by the user on 2026-09-13. This amendment replaces the Batch 3
evaluation-output definition.

- `rerand_evaluate()` remains internal, but accepts a `rerand_estimate` or a
  `rerand_test` object, rather than a comparison object.
- It computes the finite-population `estimand` and the design- and
  estimator-specific finite-population asymptotic variance from the mapped
  potential outcomes.
- For an estimate input, it compares the observed point estimate, estimated
  variance, and stored interval with their theoretical counterparts. For a test
  input, it compares the stored test summary with a theoretical test that uses
  the finite-population asymptotic variance and, under ReM, the theoretical mixture
  parameter.
- Estimate and test comparisons are displayed as `estimated` and `theoretical`
  rows. Their shared point-estimate column is named `point_estimate`.
- Remove signed, absolute, and squared errors and the single-run coverage
  indicator. `rerand_test()` retains its input estimate internally so a theoretical
  test can be evaluated from the test object alone.
- The finite-population variance is asymptotic, not an exact enumeration of
  accepted assignments.
- Rename and rewrite the vignette as a runnable end-to-end package pipeline using the manuscript's
  centered-covariate and potential-outcome data-generating structure. It shows
  design, assignment, DIM/ANCOVA/Lin estimates, intervals, tests, and both
  estimate- and test-level theoretical comparisons.
- Do not create a commit before the user reviews these changes.

## 6. Approved amendment: assignment-first estimation

Approved by the user on 2026-09-14. This amendment replaces the estimate-input
convention.

- `rerand_estimate()` takes a `rerand_assignment` as its required first
  argument and obtains design data and the realized treatment assignment from
  it internally.
- Its optional second argument, `outcome`, supports four user-facing cases:
  a stored outcome used by formula mode, a stored outcome selected by name,
  an observed numeric outcome supplied to formula mode, or an observed numeric
  outcome supplied to selector mode.
- A numeric `outcome` is attached only to the function's internal analysis data;
  `rerand_estimate()` must not mutate the assignment object.
- Formula mode derives the temporary outcome-column name from the formula's
  left-hand side. Selector mode retains the existing character-column selector
  behavior; a numeric outcome is used directly.
- Existing `treatment`, `covariates`, `estimator`, and `treated` selector-mode
  semantics remain available. The realized assignment remains authoritative and
  any supplied treatment column is validated against it.
- Update the pipeline vignette, documentation, and estimate-dependent tests to
  use the assignment-first interface. Do not create a commit before user review.

## Commit Flow

### First Commit

- Commit: `docs: add PLAN-estimate-test-api.md`
- Include only `PLAN-estimate-test-api.md`.

### Batch 1: Move intervals into estimates

- **Commit:** `feat: embed confidence intervals in estimates`
- **Scope:** Move interval logic, remove inference objects, and migrate compare.

#### Acceptance

- [x] CRE/ReM DIM, ANCOVA, and Lin estimates expose point estimate, standard
  error, and interval.
- [x] `confint()` returns the fixed interval and rejects another level.
- [x] Comparison accepts named estimate objects.
- [x] Targeted tests pass.

#### Batch Review

- **Result:** passed
- **Timestamp:** 2026-09-11T16:45:00-04:00
- **Checks:** `devtools::test('.', filter = 'estimate-interval|compare')`
  passed with 42 expectations; obsolete inference references are absent from
  Batch 1 sources and generated interface files; `git diff --check` passed.

### Batch 2: Add hypothesis testing

- **Commit:** `feat: add design-aware hypothesis tests`
- **Scope:** Add shared ReM CDF/tail helpers and `rerand_test()`.

#### Acceptance

- [x] CRE/ReM critical values and p-values are correct.
- [x] All three alternatives and invalid inputs are tested.
- [x] Targeted tests pass.

#### Batch Review

- **Result:** passed
- **Timestamp:** 2026-09-11T16:50:00-04:00
- **Checks:** `devtools::test('.', filter = 'hypothesis-test')` passed with
  18 expectations; generated `NAMESPACE`/`rerand_test.Rd` reviewed; `git diff
  --check` passed.

### Batch 3: Internalize evaluation and revise documentation

- **Commit:** `d42821e docs: document the assignment-first pipeline`
- **Scope:** Remove evaluation export/docs, add vignette, and update README/NEWS.

#### Acceptance

- [x] Evaluation is not exported or publicly documented.
- [x] Evaluation accepts estimates and tests and produces matched theoretical
  comparisons without error or coverage fields.
- [x] Theoretical variances and ReM reference quantities follow the matching
  finite-population asymptotic formulas.
- [x] The vignette demonstrates the complete runnable pipeline and each output.
- [x] Internal-evaluation tests pass.

#### Batch Review

- **Result:** passed
- **Timestamp:** 2026-09-14T16:49:14-04:00
- **Checks:** Full test suite passed with 203 expectations; `devtools::document('.')`,
  README regeneration, `R CMD build .` (including vignette construction), and
  `git diff --check` passed. Commit `d42821e` was reviewed and approved by the
  user.

### Final Commit

#### Total Acceptance

- [ ] All batches are complete, reviewed, and recorded.
- [ ] Documentation and Rcpp attribute generation succeed.
- [ ] `R CMD build .`, archive `R CMD check` (with vignette construction), and
  `git diff --check` pass.

#### Automatic Review

- **Result:** passed with one NOTE
- **Timestamp:** 2026-09-14T16:54:54-04:00
- **Checks:** `R CMD check .` completed with exit code 0 but reported
  source-tree warnings caused by generated build/check artifacts. The clean
  archive check, `R CMD check rerand_0.0.0.9000.tar.gz`, completed with exit
  code 0; all checks passed and the only NOTE reported the `.git` directory in
  the source archive.

#### User Review

- **Result:** approved
- **Timestamp:** 2026-09-14T16:49:14-04:00
- **Approved Commit SHA:** d42821e
