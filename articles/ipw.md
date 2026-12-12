# Inverse probability weighting with ipw

``` r

library(ipw)
library(survival)
```

ipw estimates **inverse probability weights**: each person is weighted
by the inverse of the probability of the exposure they actually
received, given their confounders. In the weighted data, exposure no
longer depends on the measured confounders, and a simple model of
outcome on exposure, a **marginal structural model (MSM)**, estimates
the causal effect (Robins, Hernán & Brumback 2000; van der Wal & Geskus
2011).

An analysis has three steps:

1.  **Estimate the weights** with
    [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
    (exposure measured once) or
    [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)
    (exposure that changes over time), or from your own probabilities
    with
    [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md).
2.  **Check the weights** with
    [`summary()`](https://rdrr.io/r/base/summary.html),
    [`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md)
    and
    [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md).
3.  **Fit the MSM** with the weights, using whichever function suits the
    outcome ([`lm()`](https://rdrr.io/r/stats/lm.html),
    [`glm()`](https://rdrr.io/r/stats/glm.html),
    [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html),
    [`svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html), …), and
    get standard errors that account for the estimated weights.

| Function | Purpose |
|----|----|
| [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md) | Weights for an exposure measured once (point treatment) |
| [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) | Weights for an exposure that changes over time, and censoring weights |
| [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md) | Time-varying weights from probabilities you estimated yourself |
| [`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md) | Plot the distribution of the weights |
| [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md) | Diagnostic plots for the weights *(experimental)* |
| [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) | Standard errors for the MSM that account for the estimated weights *(experimental)* |
| [`tstartfun()`](https://tranhung93.github.io/ipw/reference/tstartfun.md) | Interval start times for counting-process (Cox) data |

This page walks through one example of each kind. The guides go further:

| Guide | Covers |
|----|----|
| [Point treatment](https://tranhung93.github.io/ipw/articles/point-treatment.md) | Binary, categorical, ordinal, continuous (normal, gamma, log-normal) and count exposures; stabilization and truncation; ATT, ATC and overlap weights; smooth terms; your own probabilities |
| [Exposures that change over time](https://tranhung93.github.io/ipw/articles/time-varying.md) | [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) with `type = "first"`, `"cens"` and `"all"`; Cox, pooled logistic, multinomial, ordinal and GEE models; recurrent exposure events; [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md) |
| [Checking the weights](https://tranhung93.github.io/ipw/articles/checking-weights.md) | [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md), calibration, covariate balance with cobalt, effective sample size |
| [Standard errors](https://tranhung93.github.io/ipw/articles/standard-errors.md) | [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md), robust standard errors and the bootstrap |

## 1. A point treatment

We simulate a confounder `l`, a binary exposure `a` that is more likely
at high `l`, and an outcome `y`. The true causal effect of `a` on `y` is
10.

``` r

set.seed(16)
n <- 1000
simdat <- data.frame(l = rnorm(n, 10, 5))
simdat$a <- rbinom(n, 1, plogis(simdat$l - 10))
simdat$y <- 10 * simdat$a + 0.5 * simdat$l + rnorm(n, -10, 5)
```

[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
fits the exposure model (here a logistic regression) and returns the
weights. With `numerator = ~ 1` the weights are **stabilized**: the
marginal probability of the exposure goes in the numerator, which keeps
the correction but makes the weights much less variable.

``` r

w <- ipwpoint(exposure = a, family = "binomial", link = "logit",
              numerator = ~ 1, denominator = ~ l, data = simdat)
summary(w$ipw.weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.4810  0.5127  0.5285  0.9095  0.6318 74.6994
ipwplot(weights = w$ipw.weights, logscale = FALSE, main = "Stabilized weights",
        xlim = c(0, 8))
```

![](ipw_files/figure-html/ipwpoint-1.png)

Stabilized weights should have a mean close to 1. The exposure models
are returned as well, so they can be checked like any regression:

``` r

coef(w$den.mod)
#> (Intercept)           l 
#>  -9.6980874   0.9727157
```

The weighted regression of `y` on `a` estimates the causal effect; the
unweighted regression is confounded by `l`:

``` r

c(unweighted = unname(coef(lm(y ~ a, data = simdat))["a"]),
  weighted   = unname(coef(lm(y ~ a, data = simdat, weights = w$ipw.weights))["a"]))
#> unweighted   weighted 
#>   13.87050   10.64661
```

For inference, the weighted model is usually fitted with robust standard
errors, for example with the survey package as in the JSS paper; see
[Standard
errors](https://tranhung93.github.io/ipw/articles/standard-errors.md)
for standard errors that also account for the estimation of the weights.

``` r

msm <- survey::svyglm(y ~ a, design = survey::svydesign(~ 1, weights = ~ w$ipw.weights,
                                                        data = simdat))
cbind(estimate = coef(msm), confint(msm))["a", ]
#>  estimate     2.5 %    97.5 % 
#> 10.646610  8.311695 12.981525
```

Other kinds of exposure (categorical, continuous, counts), unstabilized
and truncated weights, and other estimands are in the [Point
treatment](https://tranhung93.github.io/ipw/articles/point-treatment.md)
guide.

## 2. An exposure that changes over time

`haartdat` contains simulated follow-up of 1200 HIV-infected patients
from seroconversion, one row per 100 days. Patients can start HAART
(`haartind` becomes 1 and stays 1). CD4 count is a time-varying
confounder: low CD4 leads to starting HAART and to death, and HAART
raises CD4. Ordinary adjustment for CD4 would remove part of the effect
of HAART; weighting does not.

``` r

data(haartdat)
head(haartdat[, c("patient", "tstart", "fuptime", "haartind", "event", "cd4.sqrt", "dropout")])
#>   patient tstart fuptime haartind event cd4.sqrt dropout
#> 1       1   -100       0        0     0 23.83275       0
#> 2       1      0     100        0     0 25.59297       0
#> 3       1    100     200        0     0 23.47339       0
#> 4       1    200     300        0     0 24.16609       0
#> 5       1    300     400        0     0 23.23790       0
#> 6       1    400     500        0     0 24.85961       0
```

[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) with
`family = "survival"` fits Cox models for the time to starting HAART.
With `type = "first"`, each patient contributes until HAART is started,
because afterwards starting is no longer a choice. A second set of
weights corrects for **informative censoring**: dropout also depends on
CD4.

``` r

w.haart <- ipwtm(exposure = haartind, family = "survival",
                 numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                 id = patient, tstart = tstart, timevar = fuptime,
                 type = "first", data = haartdat)
w.cens <- ipwtm(exposure = dropout, family = "survival",
                numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                id = patient, tstart = tstart, timevar = fuptime,
                type = "cens", data = haartdat)
summary(w.haart$ipw.weights * w.cens$ipw.weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.2500  0.8944  0.9862  1.0346  1.0718  7.0921
ipwplot(weights = w.haart$ipw.weights, timevar = haartdat$fuptime, binwidth = 100,
        main = "Stabilized weights for starting HAART")
```

![](ipw_files/figure-html/ipwtm-1.png)

The MSM is a weighted Cox model for death with the product of the two
weights:

``` r

msm.haart <- coxph(Surv(tstart, fuptime, event) ~ haartind + cluster(patient),
                   data = haartdat, weights = w.haart$ipw.weights * w.cens$ipw.weights)
summary(msm.haart)$conf.int
#>          exp(coef) exp(-coef) lower .95 upper .95
#> haartind 0.3920629   2.550611 0.1614445 0.9521124
```

More types and families for
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md),
recurrent exposure events and
[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md)
are in [Exposures that change over
time](https://tranhung93.github.io/ipw/articles/time-varying.md).

## 3. Checking the weights

Stabilized weights should have a mean close to 1, and very large weights
point to **positivity** problems: some kinds of people (almost) never
receive one of the exposures. The `simdat` weights above are a
deliberately difficult case with poor overlap, which
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
*(experimental)* shows at a glance:

``` r

ipwdiag(w, msm = lm(y ~ a, data = simdat, weights = w$ipw.weights))
```

![](ipw_files/figure-html/ipwdiag-1.png)

[Checking the
weights](https://tranhung93.github.io/ipw/articles/checking-weights.md)
explains each plot and adds covariate balance with cobalt and the
effective sample size.

## What is new in ipw 1.4.0

Existing calls give the same results as before. New are count, gamma and
log-normal exposures, smooth terms with mgcv, ATT, ATC and overlap
weights (also for categorical exposures) ([Point
treatment](https://tranhung93.github.io/ipw/articles/point-treatment.md));
`type = "all"` for categorical and survival exposures in
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md), and
[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md)
([Exposures that change over
time](https://tranhung93.github.io/ipw/articles/time-varying.md));
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
([Checking the
weights](https://tranhung93.github.io/ipw/articles/checking-weights.md));
and [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
([Standard
errors](https://tranhung93.github.io/ipw/articles/standard-errors.md)).
The formulas, code and rationale behind each new feature are in the
[methods
article](https://tranhung93.github.io/ipw/articles/methods.html), and
the [simulation
study](https://tranhung93.github.io/ipw/articles/simulations.html)
checks whether they recover known effects. If you used ipw 1.3.2 or
earlier, see [Bugs fixed after ipw
1.3.2](https://tranhung93.github.io/ipw/articles/bug-fixes.html).

## ipw or WeightIt?

For point treatments, [WeightIt](https://ngreifer.github.io/WeightIt/)
offers many more weighting methods (machine learning, entropy and energy
balancing, CBPS, …), estimands, balance diagnostics through cobalt and
outcome models with M-estimation standard errors.
[ipw](https://tranhung93.github.io/ipw/) is designed for exposures that
change over time in long data with each person’s own visit times, Cox
models for the time to the first switch or to censoring, exposures that
switch back and forth or recur, count and skewed continuous exposures,
and analyses with few dependencies. The article [How ipw and WeightIt
work](https://tranhung93.github.io/ipw/articles/how-ipw-and-weightit-work.html)
explains how each package works, and [ipw, WeightIt and PSweight side by
side](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html)
compares them on the same data.

## References

- Robins JM, Hernán MA, Brumback B (2000). Marginal structural models
  and causal inference in epidemiology. *Epidemiology* 11, 550-560.
- van der Wal WM, Geskus RB (2011). ipw: An R package for inverse
  probability weighting. *Journal of Statistical Software* 43(13), 1-23.
  <doi:10.18637/jss.v043.i13>.
