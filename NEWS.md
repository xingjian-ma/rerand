# rerand 0.0.0.9000

## Usability and API overhaul

- `rerand_design()` now prepares a data-frame design and `rerand_assign()`
  generates a realized assignment with explicit design provenance.
- `rerand_estimate()` supports formula-derived DIM, ANCOVA, and Lin estimators
  or string selectors with an explicit estimator.
- `rerand_estimate()` now includes design-aware confidence intervals, and
  `rerand_test()` provides CRE/ReM asymptotic hypothesis tests.
- `rerand_compare()` compares named estimate objects. Finite-population
  evaluation is available as an internal vignette helper.
- Legacy matrix shortcuts, standalone quantile/population-statistics helpers,
  balance functions, and deprecated aliases are no longer public.
