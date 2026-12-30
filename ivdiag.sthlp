{smcl}
{* *! version 1.0.0 30dec2026}{...}
{vieweralsosee "ivregress" "help ivregress"}{...}
{title:ivdiag — Weak-instrument inference and exclusion diagnostics}

{p 8 12 2}
{cmd:ivdiag} {it:y} [{it:controls}] {cmd:(}{it:d} {cmd:=} {it:instruments}{cmd:)}
{ifin} {weight} [{cmd:,} {opt ab:sorb(varname)} {opt vce(vcetype)}
{opt le:vel(#)} {opt zfs(condition)} {opt gr:aph}]

{p 8 12 2}
{cmd:ivdiag} [{cmd:,} {opt le:vel(#)} {opt zfs(condition)} {opt gr:aph}]

{title:Description}

{pstd}
The first syntax estimates OLS and 2SLS with the same observations, an
intercept, one endogenous variable and one or more excluded instruments.
Use ordinary numeric variables. Analytic and probability weights are allowed.
The second syntax reads the active {help ivregress:ivregress 2sls} model,
including e(sample), weights, VCE and small-sample convention. Use a model
with an intercept and explicit controls. The command restores active estimates.

{title:Options}

{phang}{opt absorb(varname)} removes one set of group means using the analysis
weights. The residual degrees of freedom count all group intercepts.{p_end}
{phang}{opt vce()} accepts {cmd:robust} (default), {cmd:cluster} {it:group}
or {cmd:unadjusted}. Probability weights require robust or clustered errors.
Standalone robust estimates use N/(N-K), and cluster estimates use
G/(G-1)*(N-1)/(N-K). K counts the parameters of the relevant equation.{p_end}
{phang}{opt le:vel(#)} sets nominal confidence. The default is {cmd:c(level)}.
AR uses a chi-squared reference with L degrees of freedom. tF is available
at 95 and 99 percent for a single excluded instrument.{p_end}
{phang}{opt zfs(condition)} fits the reduced form and first stage separately
on the indicated part of the analysis sample. Treatment may be constant in
this subgroup, while the instrument must vary after partialling out controls and
group intercepts. Specify one excluded instrument. The LTZ adjustment applies
when the subgroup has a genuine zero first stage and shares the same direct
instrument effect as the full sample.{p_end}
{phang}{opt graph} plots finite OLS, 2SLS, tF and LTZ intervals.{p_end}

{title:Calculations}

{pstd}
Write Z for instruments residualized on controls and absorbed groups, Q for
Z'WZ, p for the first-stage coefficient vector and V for its covariance.
Effective F is p'Qp/trace(VQ), which reduces to the squared first-stage t
statistic when L=1.

{pstd}
The tF critical value for absolute t uses the 100 published pairs in each
panel of Lee et al. Table 3. Interpolation is linear in F between knots.
The upper tails are 1.960 from F=104.67 and 2.726 from F=252.342.
At or below 3.8415 (95%) or the 99th percentile of chi-squared(1) (99%),
the tF set is the real line. Between each asymptote and the first published
knot (4 or 6.670), reciprocal critical values interpolate linearly from zero.
This last short segment is an approximation. The adjusted SE equals the
2SLS SE times the critical value divided by the corresponding normal quantile.

{pstd}
AR tests the excluded instruments in the regression of y-beta*d on controls
and instruments. The command normalizes y and d by their separate maximum
absolute values and restores all endpoints to the original units.
The covariance uses residuals at each null. For L=1,
the test inverts a quadratic inequality, including linear and constant cases.
With multiple instruments a robust covariance generally yields a matrix
quadratic. The command finds real roots via a companion matrix and evaluates
the Wald statistic between roots, requiring full-rank cluster or observation
scores.

{pstd}
With {cmd:zfs()}, gamma0 is the subset reduced form. The corrected point
estimate is (reduced form - gamma0)/pi. The main interval uses stacked
influence functions, including covariance from overlapping observations
or clusters and uncertainty in pi; this sandwich applies even when the baseline
VCE is unadjusted. The independent-prior LTZ standard error is also returned
as sqrt(se_iv^2 + se_gamma0^2/pi^2). The exclusion adjustment leaves the AR and
tF sets unchanged.

{title:Examples}

{phang2}{cmd:. ivdiag y x (d=z), vce(cluster school) zfs(eligible==0)}{p_end}
{phang2}{cmd:. ivdiag y x (d=z1 z2) [aw=w], absorb(region)}{p_end}
{phang2}{cmd:. ivregress 2sls y x (d=z), vce(robust)}{p_end}
{phang2}{cmd:. ivdiag, level(99) graph}{p_end}

{title:Stored results}

{pstd}
{cmd:r(summary)} contains the scalar diagnostics. {cmd:r(stages)} contains
first-stage and reduced-form coefficients. {cmd:r(V_first)} is the first-stage
covariance. {cmd:r(N)}, {cmd:r(N_indep)}, {cmd:r(L)}, {cmd:r(df_first)},
{cmd:r(level)} and {cmd:r(vce)} describe the design.

{pstd}
{cmd:r(b_ols)}, {cmd:r(se_ols)}, {cmd:r(b_iv)}, {cmd:r(se_iv)},
{cmd:r(ci_iv_lb)} and {cmd:r(ci_iv_ub)} report estimates, standard errors
and the conventional normal 2SLS interval. First-stage and tF results are
{cmd:r(pi)}, {cmd:r(F_eff)}, {cmd:r(tf_c)}, {cmd:r(se_tf)},
{cmd:r(ci_tf_lb)}, {cmd:r(ci_tf_ub)}, {cmd:r(tf_unbounded)}.
Missing tF results with a missing flag indicate an unsupported level or L.

{pstd}
If the full-sample first-stage projection is numerically zero, the 2SLS
and LTZ estimates, their standard errors and interval bounds, and the tF
standard error and bounds are missing. The command still reports first-stage,
AR and requested subgroup diagnostics. With one instrument, perfectly balanced clusters can give zero variance for
every cluster score; in that case the reported set solves the undivided AR
inequality, and zero-denominator F or p-value entries are returned as missing.

{pstd}
{cmd:r(ar_p0)} tests beta=0. {cmd:r(ar_type)} and {cmd:r(ar_shape)} encode
1 bounded, 2 rays, 3 all, 4 empty, 5 left ray, 6 right ray, 7 other union.
{cmd:r(ar_set)} stores one row per interval. A missing lower or upper bound
denotes the corresponding infinity. For type 4 the sole row is a placeholder.
{cmd:r(ar_lb)} and {cmd:r(ar_ub)} give finite cut points for type 2 and
interval bounds for a single component.

{pstd}
{cmd:r(N_zfs)}, {cmd:r(pi_zfs)}, {cmd:r(se_pi_zfs)}, {cmd:r(gamma0)},
{cmd:r(se_gamma0)}, {cmd:r(p_gamma0)}, {cmd:r(b_ltz)}, {cmd:r(se_ltz)},
{cmd:r(se_ltz_ind)}, {cmd:r(ci_ltz_lb)} and {cmd:r(ci_ltz_ub)} describe ZFS.

{title:References}

{pstd}Lee, McCrary, Moreira and Porter (2022). Valid t-Ratio Inference for IV.
American Economic Review 112: 3260-3290, Table 3.{p_end}
{pstd}Montiel Olea and Pflueger (2013). A Robust Test for Weak Instruments.
Journal of Business & Economic Statistics 31: 358-369.{p_end}
{pstd}Lal, Lockhart, Xu and Zu (2024). How Much Should We Trust Instrumental
Variable Estimates in Political Science? Political Analysis.{p_end}
{pstd}van Kippersluis and Rietveld (2018). Beyond plausibly exogenous.
The Econometrics Journal 21: 316-331.{p_end}
{title:Authors}

{pstd}Chenzhao Li, Zhejiang University of Technology, lichenzhao@zjut.edu.cn{p_end}
{pstd}Weihao Chi, Zhejiang University of Technology{p_end}
{pstd}MIT license. Stata 16 or later.{p_end}
