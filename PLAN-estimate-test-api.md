---
task: "estimate-test-api"
status: in_progress
created: "2026-09-11"
updated: "2026-09-11"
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
| Evaluation/docs | `R/evaluate.R`, `vignettes/finite-population-evaluation.Rmd`, `README.Rmd` | Internalize evaluation and document auxiliary use. |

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

- **Commit:** `docs: move evaluation guidance to vignette`
- **Scope:** Remove evaluation export/docs, add vignette, and update README/NEWS.

#### Acceptance

- [x] Evaluation is not exported or publicly documented.
- [x] Vignette explains and calls the internal helper.
- [x] README and NEWS reflect the new workflow.
- [x] Vignette and internal-evaluation tests pass.

#### Batch Review

- **Result:** passed
- **Timestamp:** 2026-09-11T17:10:00-04:00
- **Checks:** `devtools::test('.', filter = 'evaluate')` passed with 10
  expectations; `NAMESPACE` has only the retained internal S3 registrations,
  with no `rerand_evaluate` export or Rd page; README was regenerated from
  `README.Rmd`; the vignette built successfully; `git diff --check` passed.

### Final Commit

#### Total Acceptance

- [ ] All batches are complete, reviewed, and recorded.
- [ ] Documentation and Rcpp attribute generation succeed.
- [ ] `R CMD build .`, `R CMD check .`, and `git diff --check` pass.

#### Automatic Review

- **Result:** pending
- **Timestamp:** pending

#### User Review

- **Result:** pending
- **Timestamp:** pending
- **Approved Commit SHA:** pending
