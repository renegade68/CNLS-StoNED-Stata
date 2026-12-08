# Changes

## 2026-12-08 — One-input multiplicative cost VRS

- Improved convergence certification for flat segments and changes in slope.
  The solver can check the bound before reaching the iteration limit.
- Verified the Finnish electricity fit and all 89 leave-one-firm-out fits at
  `tolerance(1e-10)` in Stata MP 16.1 and Stata SE 19.

## Development — In-sample StoNED frontier

- Added paired `fitvar()` and `frontierhat()` options to produce a best-practice
  level alongside the conditional score. New CNLS fits carry a checksum for
  the joint residual and fitted levels.

## Development — Single-input multiplicative cost CNLS

- Added cost CRS and experimental cost VRS fits for one input. Saved log
  residuals retain the cost orientation for standalone MM/BC scoring.

## 2026-12-08 — Experimental multiplicative CNLS

- Added `convnls, cet(mult)` for a single-input, monotone production frontier
  under VRS. The fit returns levels and log residuals for scalar StoNED.
  See example 8 in `help convnls`.
- Extended the experimental production VRS fit to two inputs for small sets
  of distinct input pairs. Example 9 in `help convnls` runs both stages.
- Added the closed-form single-input `cet(mult) rts(crs)` production fit
  and CRS provenance for the generated log residuals.
- Extended multiplicative production CRS to two strictly positive inputs,
  with a certified ratio fit and nonnegative input slopes. Example 10 shows
  how to evaluate the fitted frontier at a held-out input pair.

## 2026-12-08 — CNLS intervals and solver update

- Strict VRS fits support experimental pointwise context coefficient intervals
  with `context(z, ci(jk2011))` or `context(z, ci(kjs2015))`. See the help
  for assumptions and design-specific empirical coverage.
- Stata 19 or newer uses LAPACK triangular solves in the scalar ADMM step.
  Earlier supported versions use the original Mata triangular solves.

## 2026-12-08 — Scalar score default

- Scalar `stoned` now uses MM/BC by default. Scripts that use the prior
  public additive score should specify `implementation(pystoned) outcome(y)`.
  See the README for the fixed previous-version download.

## 2026-12-08 — DDF development branch

- Added signed directional-distance prediction after native and sparse CNLS
  fits, including optional VRS prediction with training-SD minimum-norm planes.
- Added holdout evaluation for eligible directional legacy fits and documented
  its use with target and noise-adjusted quantities.
- Added sparse-solver centering and precision retry options. See
  `help cnlsddf_sparse` for their solver and returns-to-scale restrictions.
- Extended `stonedddf, diagnose` with validity and QLE profile comparisons.
  The applied help links to a runnable example using the 89 electricity firms
  distributed with pyStoNED 0.7.3.

## 2026-10-25 — Author update

- Updated the scalar commands and included their required internal helpers.
  The previous repository contained `convnls` 0.5.2 and `stoned` 0.3.2.
- **Changed `stoned` default:** `implementation(pystoned) method(mm) cet(addi)`
  reproduces the fixed pyStoNED 0.7.3 reference and requires `outcome()`.
  Existing scripts that intend the earlier Stata estimator family must add
  `implementation(legacy)`. Legacy scores use BC conditional expectations;
  public-reference scores use a different mapping. Numerical results can differ
  from older releases even with the explicit legacy mode.
- Added explicit parameter/score/optimizer diagnostics, residual provenance
  checks and output protection. `invalid(raw)` is a reproduction diagnostic,
  not a certification of an estimate. Read `help stoned` before using it.
- Context effects remain point estimates. Unvalidated covariance diagnostics
  are separated from ordinary inference; `e(V)` and confidence intervals are
  not supplied for these effects.
- Included the experimental DDF commands, optional sparse engine and CRS
  geometry diagnostics. DDF reference reproduction, directional legacy outputs
  and scalar 2012 methodology have distinct scopes. No new inference or
  Simar-Wilson estimator is introduced.

Computational versions remain in source headers. Help-only packaging edits
have a separate dated marker. Use the Git commit to identify the complete set.
