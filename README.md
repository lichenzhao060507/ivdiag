# ivdiag 1.0.0

Chenzhao Li (lichenzhao@zjut.edu.cn) and Weihao Chi, Zhejiang University of Technology  
MIT license (Copyright (c) 2026 Chenzhao Li) · Stata 16 or later · official Stata and Mata only

Estimate a single-endogenous-variable model directly or read a fitted 2SLS model.

## Installation

```stata
net install ivdiag, from("https://raw.githubusercontent.com/lichenzhao060507/ivdiag/main") replace
net get ivdiag, from("https://raw.githubusercontent.com/lichenzhao060507/ivdiag/main")
```

Replace `/main` with `/v1.0.0` in both URLs to pin the release. Once the package is available on SSC, use `ssc install ivdiag`.

For offline installation, open Stata in the cloned directory containing [stata.toc](stata.toc) and [ivdiag.pkg](ivdiag.pkg).

```stata
net install ivdiag, from("`c(pwd)'") replace
```

Run [the example](ivdiag_example.do) in a fresh session. See `help ivdiag` for syntax and stored results.

## Usage

```stata
ivdiag y x (d=z), vce(cluster school) zfs(eligible==0)
ivdiag y x (d=z z2) [aw=w], absorb(region)
ivregress 2sls y x (d=z), vce(robust)
ivdiag, level(99) graph
matrix list r(ar_set)
```

## Reading the results

Use the effective F as a strength diagnostic. Standalone fits apply HC1 or the one-way cluster correction by default. Postestimation follows the small-sample convention of the original fit. The package uses explicit numeric controls and a constant. It requires one endogenous variable and full rank. Single-instrument tF and ZFS have no multivariable analog in this command.

The two panels of [Lee et al., Table 3](https://eml.berkeley.edu/~jmccrary/LMMP_2_15_22.pdf#page=17) supply 100 rounded knots each. The code interpolates the critical value for absolute t. Between the asymptote and the first knot it interpolates its reciprocal, an approximation outside the printed grid. At 95% and 99%, respectively, the upper plateaus are 1.960 and 2.726. The [published article](https://doi.org/10.1257/aer.20211063) motivates the adjustment.

For AR inversion let m=r−βp be the reduced-form coefficient vector under the null and V(β) its covariance. With one instrument, the command solves the scalar quadratic m²−qV(β)≤0; with multiple instruments, it linearizes the matrix quadratic mm′−qV(β)≼0 (determinant degree up to 2L), evaluates candidate real roots against the chi-squared Wald statistic, and stores every resulting component in `r(ar_set)`.

The [ZFS design](https://doi.org/10.1111/ectj.12113) uses a zero-first-stage subgroup whose direct instrument effect transfers to the full sample. The primary LTZ interval incorporates the covariance between the overlapping subgroup and full sample, while `r(se_ltz_ind)` reports the independent-prior standard error for comparison. See `help ivdiag` for definitions and stored results.

## Numerical checks

From the repository root, run [the Stata tests](tests/cscript_ivdiag.do) in a fresh session with `do tests/cscript_ivdiag.do`. The tests clear memory, cover both variable abbreviation settings and install, run and uninstall a local copy. Then run [the base R checks](tests/verify_ivdiag.R) from the same root with `Rscript --vanilla tests/verify_ivdiag.R`. The maximum absolute error must be below 1e-12.

Base R recomputes weighted residuals, robust and cluster covariance, AR roots, selected tF interpolants and the joint LTZ variance from the Stata exports.
