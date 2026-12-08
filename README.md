# CNLS and StoNED for Stata

Software accompanying Choonjoo Lee, *convnls and stoned: Stochastic Non-smooth
Envelopment of Data in Stata* (accepted, Stata Journal), with subsequent author
updates. See [changes](CHANGELOG.md) before updating an older installation.

| Commands | Scope |
| --- | --- |
| [`convnls`](ado/convnls.sthlp), [`stoned`](ado/stoned.sthlp) | Scalar CNLS and noise/inefficiency decomposition; production and cost |
| [`cnlsddf`](ado/cnlsddf.sthlp), [`stonedddf`](ado/stonedddf.sthlp) | Experimental multiple-output directional models; production VRS |
| [`cnlsddf_sparse`](ado/cnlsddf_sparse.sthlp), [`cnlsddf_domain`](ado/cnlsddf_domain.sthlp) | Optional Python engine; CRS first-stage and geometry diagnostics |

## Install and use

Requires **Stata 16+**. Download or clone this repository, keep **all files in
`ado/` together**, and start a fresh Stata session after updating:

```stata
adopath ++ "/your/path/CNLS-StoNED-Stata/ado"
which convnls
which stoned
help stoned
```

For a production model with outcome `y` and inputs `x1 x2` already loaded:

```stata
convnls y, inputs(x1 x2) frontier(production) generate(ehat)
assert e(converged)==1
stoned ehat, generate(score)
display e(parameter_valid) " " e(score_valid) " " e(estimate_valid)
```

[`examples/quickstart.do`](examples/quickstart.do) provides a self-contained
synthetic example. Choose unused output names; scalar commands can replace
existing output variables.

For an experimental multiplicative production model with one or two inputs, positive
outcomes and variable returns to scale, use the following commands:

```stata
convnls y, inputs(x) cet(mult) fitted(levelhat) generate(logeps)
stoned logeps, generate(bc)
```

`levelhat` is in outcome units. The residual is `ln(y) - ln(levelhat)`.
Use `inputs(x1 x2)` for the two-input prototype. It is intended for small numbers of distinct input pairs.
The fit and default BC scoring run in Stata. Examples 8 and 9 in `help convnls` generate their own data and run both stages
for one and two inputs, respectively. To apply the pyStoNED second-stage scoring convention
to these log residuals, specify `implementation(pystoned) cet(mult)`.

With one or two strictly positive inputs, add `rts(crs)` to fit a constant-returns
production frontier. With two inputs, the fit pools observations by input ratio
and returns two nonnegative supporting slopes in the original units. Example 10 in `help convnls` uses those slopes to predict output for a held-out observation. Pass the resulting log residuals to
`stoned` as above.

For one-input multiplicative cost CRS, use
`convnls y, inputs(x) cet(mult) rts(crs) frontier(cost) generate(logeps)`
and then `stoned logeps, frontier(cost)`. The input and cost must be positive under CRS.
For variable returns to scale, run
`convnls y, inputs(x) cet(mult) rts(vrs) frontier(cost) generate(logeps)`,
then `stoned logeps, frontier(cost)`. The experimental VRS solver fits positive,
nondecreasing convex costs. After `convnls`, `display e(logfit_error_bound)`
shows the certified upper bound on absolute log fitted-cost error at the observed input levels.
If the solver cannot meet `tolerance()`, it returns error 430 and preserves
existing output variables.

For experimental two-input multiplicative cost CRS, use
`convnls cost, inputs(x1 x2) cet(mult) frontier(cost) rts(crs) fitted(f) generate(eps)`.
The cost and both inputs must be positive. The estimation sample may have up to
32 distinct input ratios (x2/x1), including repeated observations at each ratio.
Example 11 in the `convnls` help runs the fit and scores cost efficiency with
`stoned eps, frontier(cost) fitvar(f) frontierhat(best) generate(bc)`.

The Finnish electricity example fits total expenditure (`TOTEX`) to energy
supplied (`Energy`) for 89 firms under cost CRS. It reloads the saved log
residuals and fitted costs, and reports a best-practice cost per unit of energy
of 15.33750 and a mean BC efficiency score of 0.81376. From the
repository root, run the following command with the CSV from
`pystoned/data/` in the pyStoNED 0.7.3 distribution:

```stata
do examples/electricity_cost_crs.do "." "/path/to/electricityFirms.csv"
```

Scalar `stoned` defaults to method of moments with the Battese–Coelli
conditional score, E[exp(−u) | z]. To reproduce the prior public default,
specify `implementation(pystoned) outcome(y)`. Scripts passing `outcome()`
for ordinary additive scoring must select that implementation explicitly.
The prior public version is available as a [fixed ZIP download](https://github.com/renegade68/CNLS-StoNED-Stata/archive/338a855c00b0c9a37ab21fcc9e9052251684420a.zip).
Extract it into a separate folder and use the installation commands above
in a fresh Stata session with that folder's path.

On Stata 19 or newer, additive `convnls` uses LAPACK for repeated triangular solves.
Stata 16–18 uses the original Mata functions. After a fit,
`display e(triangular_solver)` identifies the active path.

Native MOM and legacy methods need no Python. Public-reference QLE (including
its `diagnose` row) and the sparse engine require separate optional environments;
see [dependencies](DEPENDENCIES.txt).

## Reproduce the editorial candidate bank comparison

In a fresh Stata session, change to `examples/bank-review` and run
`do table7_figure4.do "/absolute/path/to/new-output-folder"`.
The script applies the scalar cost MM/BC estimator to four archived first-stage
residual series for 135 bank-years. It exports Table 7 as CSV and Figure 4 as
PDF and EPS. The columns refer to native Stata at tolerances 1e-4 and 1e-6,
pyStoNED 0.7.3 CNLS with HiPO, and independent CVXPY with Clarabel.
This example reproduces the editorial candidate under review from fitted
residuals. See the [previous public source](https://github.com/renegade68/CNLS-StoNED-Stata/tree/338a855c00b0c9a37ab21fcc9e9052251684420a)
for the software distributed before the scalar default changed.

## Interpretation

Inspect first-stage convergence and second-stage validity/boundary diagnostics.
Reference scores are not necessarily between zero and one. Compatibility and
numerical validity flags do not establish statistical accuracy. For VRS context coefficients, the default output gives point estimates.
The opt-in `context(z, ci(jk2011))` reports experimental pointwise intervals from
a homoskedastic auxiliary regression adapted from Johnson and Kuosmanen (2011)
to the additive CNLS model. Use `context(z, ci(kjs2015))` for the auxiliary
OLS coefficient table and t intervals following Kuosmanen, Johnson and
Saastamoinen (2015, section 7.7.3), adapted to the same additive scale. See [convnls help](ado/convnls.sthlp) for assumptions.

DDF remains a research extension. Its default reference path uses raw distance
and coefficient-dependent ratios with unresolved interpretation/identification
limitations. Use explicit `implementation(legacy)` for directional quantities
and targets; see [DDF help](ado/stonedddf.sthlp). CRS StoNED decomposition is
not supported.

## Attribution and feedback

[AFL-3.0](LICENSE); see [software notice](LICENSE_CODE.txt). Cite the article and
method references in the help files. Journal acceptance does not validate later
extensions. Final citation/DOI will be added when available.

For [issues](https://github.com/renegade68/CNLS-StoNED-Stata/issues), include the
Git commit, Stata version, command, diagnostics and a small reproducible example.

Contact: Choonjoo Lee — bloom.rampike@gmail.com
