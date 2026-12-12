# Standard Errors that Account for Estimated Weights (M-estimation)

**Experimental:** this function is new in ipw 1.4.0. Its interface and
output may change in future versions, and the methods are still being
evaluated. The bootstrap, re-estimating the weights in each bootstrap
sample, remains the established alternative, especially with very skewed
weights.

Variance-covariance matrix of the coefficients of a marginal structural
model fitted with [`lm()`](https://rdrr.io/r/stats/lm.html),
[`glm()`](https://rdrr.io/r/stats/glm.html) or
[`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) and
weights from
[`ipwpoint`](https://tranhung93.github.io/ipw/reference/ipwpoint.md) for
a binary point treatment, or with time-varying weights from
[`ipwtm`](https://tranhung93.github.io/ipw/reference/ipwtm.md), taking
the estimation of the weights into account. The marginal structural
model and the exposure models are treated as one set of stacked
estimating equations (M-estimation; Lunceford & Davidian 2004), and the
sandwich variance of all parameters is computed; the block for the
coefficients of the marginal structural model is returned.

## Usage

``` r
ipwvcov(object, msm)
```

## Arguments

- object:

  Result of
  [`ipwpoint`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  with `family = "binomial"` and `link = "logit"`; or result of
  [`ipwtm`](https://tranhung93.github.io/ipw/reference/ipwtm.md) with
  `family = "binomial"` and `link = "logit"`; or a list of
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)
  and/or
  [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  results whose weights multiply to the weights of `msm`.

- msm:

  Marginal structural model: an `lm`, `glm` or `coxph` fit with weights
  equal (or proportional) to `object$ipw.weights` (or their product for
  a list), on the same rows in the same order as the data given to
  [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  or [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md).

## Value

Variance-covariance matrix of the coefficients of `msm`, with the
coefficient names as row and column names. It can be passed, for
example, to `lmtest::coeftest(msm, vcov. = ...)`.

## Details

Robust (sandwich) standard errors of a weighted model, such as those
from [`svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html) or
[`sandwich::vcovHC()`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html),
treat the weights as known. Here the estimating equations of the
denominator (and numerator) model are stacked under those of the
marginal structural model. With \\\theta = (\beta, \alpha, \gamma)\\ the
coefficients of the marginal structural model, the denominator model and
the numerator model, and \\\psi_i(\theta)\\ the contribution of person
\\i\\ to the stacked estimating equations, the variance is \\A^{-1} B
A^{-T}\\ with \\A = -\sum_i \partial \psi_i / \partial \theta\\ and \\B
= \sum_i \psi_i \psi_i^T\\, evaluated at the estimates. The derivative
of each weight with respect to the exposure-model coefficients is worked
out for each estimand (ATE, ATT, ATC, ATO). The exposure models must use
the logit link: their information matrices use the expected (Fisher)
information, which equals the observed information only for canonical
links. For the marginal structural model any
[`glm()`](https://rdrr.io/r/stats/glm.html) family and link is accepted,
and its block of \\A\\ is the observed information, \\\sum_i w_i x_i
x_i^T \[\mu'(\eta_i)^2 / V(\mu_i) - (y_i - \mu_i) c'(\eta_i)\]\\ with
\\c(\eta) = \mu'(\eta) / V(\mu(\eta))\\, so the result is the exact
sandwich for any link, whether or not the marginal structural model is
correctly specified. For a canonical link (identity for `gaussian`,
logit for `binomial`, log for `poisson`) \\c\\ is constant and the
second term is zero; for the common non-canonical links \\c'\\ is
computed analytically, and for other links by a central difference in
\\\eta\\. No small-sample correction is applied. Proportional rescaling
of the weights does not change the result: `msm` may be fitted with
weights proportional to `object$ipw.weights` (for example normalized to
sum to \\n\\).

**Several point-treatment weights.** `object` can also be a list of
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
results whose `ipw.weights` multiply to the weights of `msm`, for
example treatment weights times censoring weights for a point treatment.
Each model is a separate parameter block, every row is one person, and a
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) model must use
right-censored data, as for a single
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
result.

**Cox models.** For a
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) marginal
structural model the weighted partial likelihood score is used as the
estimating equation (Binder 1992; Lin & Wei 1989), with the Breslow form
for tied event times. Person \\i\\'s contribution is \\w_i\\ times the
score residual, \\U_i = w_i \[\delta_i (X_i - \bar X(t_i)) - \sum_k
\delta_k w_k Y_i(t_k) e^{\beta' X_i} (X_i - \bar X(t_k)) / S_0(t_k)\]\\,
with \\S_0(t) = \sum_j w_j Y_j(t) e^{\beta' X_j}\\ and \\\bar X(t)\\ the
weighted mean of \\X\\ in the risk set; `residuals(msm, type = "score")`
returns the part in brackets (without the weight). The bread for
\\\beta\\ is the weighted information matrix (the inverse of
`msm$naive.var`). The weights enter both each person's own term and the
risk-set sums; differentiating the total score with respect to one
weight gives exactly that person's score residual, so the cross block is
\\-\sum_i U_i d_i^T\\ with \\d_i = \partial \log w_i / \partial
\alpha\\, as for [`glm()`](https://rdrr.io/r/stats/glm.html). It is
computed analytically; the package tests check it against central finite
differences of the stacked estimating equations. Without the exposure
models, the sandwich reduces to
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)'s robust
variance (`msm$var`), which treats the weights as known.

Supported: `object` from `ipwpoint(family = "binomial", link = "logit")`
with denominator (and, if present, numerator) models fitted by
[`glm()`](https://rdrr.io/r/stats/glm.html) (no smooth terms) and any
`estimand`; `msm` of class `"lm"` or `"glm"`, fitted on the same rows,
in the same order, as the weights, with `weights = object$ipw.weights`;
or `msm` from [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)
with right-censored data `Surv(time, status)`, one row per person in the
same order, and the same weights. For
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html), tied event
times need `ties = "breslow"`; without tied event times all tie methods
give the same result.

**Time-varying weights.** `object` can be an
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) result,
or a list of
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) (and
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md))
results whose `ipw.weights` multiply to the weights of `msm`, typically
treatment weights times censoring weights. Each model is a separate
parameter block. The unit of independence is the subject (the `id` of
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)): all
scores are summed within subject before the meat \\B = \sum\_{subjects}
\psi_p \psi_p^T\\ is formed. The weight of row \\r\\ is the product,
over the rows \\s \le r\\ of the same subject, of numerator over
denominator factors \\f_s\\, as defined by
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md):
\\P(A_s = a_s)\\ for `type = "first"` and `"all"`, \\1 - p_s\\ for
`type = "cens"` (the censoring row included), and 1 after the first
switch. With logistic models, \\\partial \log f_s / \partial \alpha\\ is
\\(a_s - p_s) Z_s\\ (`"first"`, `"all"`) or \\-p_s Z_s\\ (`"cens"`), so
\\d_r = \partial \log w_r / \partial \alpha\\ is minus the cumulative
sum of these over the rows used by the model, within subject in time
order (plus, for the numerator). The cross block is \\-\sum_r U_r
d_r^T\\ for [`lm()`](https://rdrr.io/r/stats/lm.html),
[`glm()`](https://rdrr.io/r/stats/glm.html) and Cox models; for a Cox
model on counting-process data `Surv(tstart, time, event)` the identity
above holds row by row, because each row enters the risk sets with its
own weight. Without the exposure models the sandwich reduces to the
cluster-robust variance that treats the weights as known (for a Cox
model, [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) with
`cluster(id)`).

Supported for time-varying weights:
`ipwtm(family = "binomial", link = "logit")` with any `type`, glm models
without smooth terms, no truncation, made with this version of ipw;
`msm` fitted with [`lm()`](https://rdrr.io/r/stats/lm.html),
[`glm()`](https://rdrr.io/r/stats/glm.html) or
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)
(counting-process data;
[`cluster()`](https://rdrr.io/pkg/survival/man/cluster.html) is allowed,
`ties = "breslow"` when event times are tied) on all rows of the long
data, in the same order, with weights equal to the product of the
weights in `object`.

**Skewed weights.** Cumulative weights can be very skewed, with a few
very large weights, when some people have a very low probability of
their observed exposure history (a near-violation of positivity). In
finite samples normal-theory intervals are then unreliable whatever
method gives the standard error, the bootstrap included. In simulations
where treatment depended strongly on the confounder and on past
treatment (Hill estimate of the top 5% of the final cumulative weights
about 2.3, a descriptive measure of how heavy the top is; see
[`ipwdiag`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)), the
mean variance from `ipwvcov()` was 0.84 to 0.93 times the true variance
of the estimates (the standard error 3 to 8% too small), and 95%
intervals covered 92 to 93% of the time, with no trend towards 95%
between 300 and 4800 people. The cluster bootstrap did no better
(variance ratio 0.86 to 1.00 on fewer data sets, coverage 90 to 95%).
With less skewed weights (Hill estimate about 3.9) the variance ratios
were 1.05 (`ipwvcov()`) and 1.04 (bootstrap), and both covered 95.8% and
96.5% of the time. Check the weight distribution
([`summary()`](https://rdrr.io/r/base/summary.html),
[`ipwdiag`](https://tranhung93.github.io/ipw/reference/ipwdiag.md),
[`ipwplot`](https://tranhung93.github.io/ipw/reference/ipwplot.md) and
the effective sample size `sum(w)^2 / sum(w^2)`) before trusting any
standard error.

Not supported, and an error: other exposure families or links, smooth
terms (GAMs), truncated weights (truncation at estimated percentiles is
not a smooth function of the model coefficients),
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) weights
from Cox (`family = "survival"`), multinomial, ordinal or gaussian
models, and [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)
models with [`strata()`](https://rdrr.io/pkg/survival/man/strata.html),
[`frailty()`](https://rdrr.io/pkg/survival/man/frailty.html) or `tt()`
terms, or Efron or exact ties with tied event times. With
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
weights the [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)
model must have right-censored data (one row per person) and no
[`cluster()`](https://rdrr.io/pkg/survival/man/cluster.html); with
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) weights
it must have counting-process data. Use the bootstrap there,
re-estimating the weights in each bootstrap sample (see
[`ipwpoint`](https://tranhung93.github.io/ipw/reference/ipwpoint.md) and
[`vignette("standard-errors", package = "ipw")`](https://tranhung93.github.io/ipw/articles/standard-errors.md);
for long data, the cluster bootstrap that resamples subjects).

This is the same kind of standard error as `vcov = "asympt"` in
[`WeightIt::glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html);
in the package tests the two agree for binary treatments with
canonical-link or saturated marginal structural models. With a
non-canonical link and a misspecified model they can differ: in a test
with a log-link Gaussian model `y ~ a + v` whose mean depends on
\\v^2\\, WeightIt 2.2.0 gave a standard error for `v` close to the one
from the expected information, about half the numerical-Jacobian value
that `ipwvcov()` matches. For Cox models, `ipwvcov()` agrees with a
numerical Jacobian of the stacked estimating equations to about
\\10^{-7}\\. From WeightIt 2.2.0 on,
`WeightIt::coxph_weightit(vcov = "asympt")` agrees with `ipwvcov()` for
all four estimands; earlier WeightIt versions gave slightly different
Cox standard errors (larger for ATT and ATC weights) because of a bug
fixed in WeightIt 2.2.0 (see its NEWS).

## References

Lunceford, J.K. & Davidian, M. (2004). Stratification and weighting via
the propensity score in estimation of causal treatment effects: a
comparative study. *Statistics in Medicine*, **23**, 2937-2960.
[doi:10.1002/sim.1903](https://doi.org/10.1002/sim.1903) .

Binder, D.A. (1992). Fitting Cox's proportional hazards models from
survey data. *Biometrika*, **79**, 139-147.
[doi:10.1093/biomet/79.1.139](https://doi.org/10.1093/biomet/79.1.139) .

Lin, D.Y. & Wei, L.J. (1989). The robust inference for the Cox
proportional hazards model. *Journal of the American Statistical
Association*, **84**, 1074-1078.
[doi:10.1080/01621459.1989.10478874](https://doi.org/10.1080/01621459.1989.10478874)
.

Stefanski, L.A. & Boos, D.D. (2002). The calculus of M-estimation. *The
American Statistician*, **56**, 29-38.
[doi:10.1198/000313002753631330](https://doi.org/10.1198/000313002753631330)
.

Greifer, N. WeightIt: Weighting for Covariate Balance in Observational
Studies. R package, <https://ngreifer.github.io/WeightIt/>. (Its
`glm_weightit(vcov = "asympt")` is used in the package tests as an
independent comparison.)

## See also

[`ipwpoint`](https://tranhung93.github.io/ipw/reference/ipwpoint.md),
[`ipwtm`](https://tranhung93.github.io/ipw/reference/ipwtm.md)

## Examples

``` r
# Moderate confounding, so the weights are well behaved (check them with
# ipwdiag() before trusting any standard error). True effect of a: 1.
set.seed(2026)
n <- 1000
simdat <- data.frame(l = rnorm(n))
simdat$a <- rbinom(n, 1, plogis(-0.2 + 0.6 * simdat$l))
simdat$y <- 1 + 1 * simdat$a + 0.8 * simdat$l + rnorm(n)

w <- ipwpoint(exposure = a, family = "binomial", link = "logit",
              numerator = ~ 1, denominator = ~ l, data = simdat)
msm <- lm(y ~ a, data = simdat, weights = w$ipw.weights)

# standard errors that account for the estimated weights
sqrt(diag(ipwvcov(w, msm)))
#> (Intercept)           a 
#>  0.04944754  0.06540414 

# overlap weights
w.ato <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                  denominator = ~ l, data = simdat, estimand = "ATO")
msm.ato <- lm(y ~ a, data = simdat, weights = w.ato$ipw.weights)
sqrt(diag(ipwvcov(w.ato, msm.ato)))
#> (Intercept)           a 
#>  0.04913073  0.06295543 

# Wald tests and confidence intervals
if (requireNamespace("lmtest", quietly = TRUE)) {
  print(lmtest::coeftest(msm, vcov. = ipwvcov(w, msm)))
  print(lmtest::coefci(msm, vcov. = ipwvcov(w, msm)))
}
#> 
#> t test of coefficients:
#> 
#>             Estimate Std. Error t value  Pr(>|t|)    
#> (Intercept) 1.049651   0.049448  21.228 < 2.2e-16 ***
#> a           0.934934   0.065404  14.295 < 2.2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#>                 2.5 %   97.5 %
#> (Intercept) 0.9526177 1.146684
#> a           0.8065889 1.063280

# Cox marginal structural model for a survival outcome
library(survival)
simdat$time <- rexp(n, 0.1 * exp(-0.5 * simdat$a + 0.5 * simdat$l))
simdat$status <- as.numeric(simdat$time < 10)
simdat$time <- pmin(simdat$time, 10)
msm.cox <- coxph(Surv(time, status) ~ a, data = simdat, weights = w$ipw.weights)
cbind(robust = sqrt(diag(msm.cox$var)),          # weights treated as known
      ipwvcov = sqrt(diag(ipwvcov(w, msm.cox))))  # weights estimated
#>       robust    ipwvcov
#> a 0.09201763 0.08487011

# Time-varying weights: treatment (type = "first") times censoring
# (type = "cens") weights from pooled logistic models, and a Cox MSM on
# the long data
data(haartdat)
w.haart <- ipwtm(exposure = haartind, family = "binomial", link = "logit",
                 numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                 id = patient, timevar = fuptime, type = "first", data = haartdat)
w.cens <- ipwtm(exposure = dropout, family = "binomial", link = "logit",
                numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                id = patient, timevar = fuptime, type = "cens", data = haartdat)
msm.haart <- coxph(Surv(tstart, fuptime, event) ~ haartind + cluster(patient),
                   data = haartdat, ties = "breslow",
                   weights = w.haart$ipw.weights * w.cens$ipw.weights)
cbind(robust.cluster = sqrt(diag(msm.haart$var)),
      ipwvcov = sqrt(diag(ipwvcov(list(w.haart, w.cens), msm.haart))))
#>          robust.cluster   ipwvcov
#> haartind      0.4633263 0.4585489
```
