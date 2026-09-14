---
type: status
project: rerand
updated: 2026-09-14
---

# Project Status

## Current progress

The end-to-end pipeline vignette has been substantially revised to make the
`estimate` workflow clearer. It now presents the main stages in sequence:

1. generate a finite population and potential outcomes;
2. construct a rerandomization design and assign treatment;
3. pass the assignment directly to the estimator;
4. supply the observed outcome only when it is not already available;
5. run DIM, ANCOVA, and Lin estimates, intervals, comparisons, and tests; and
6. evaluate the estimated results against the corresponding theoretical
   finite-population quantities.

The preferred interface is `rerand_estimate(assignment, outcome = NULL, ...)`.
Because an assignment object already contains the design data and treatment
indicator, the workflow does not manually reconstruct those columns. If the
assignment does not contain an observed outcome, the user supplies only its
numeric vector after revealing the potential outcome corresponding to the
assigned treatment.

## Next step

Review the vignette and the resulting estimate/test output before committing
the remaining changes.
