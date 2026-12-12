# Standard errors

``` r

library(ipw)
library(survival)
```

ipw estimates the weights; the marginal structural model (MSM) is fitted
with whichever function suits the outcome. This guide covers the
standard errors of that model, which should account for the weights
being estimated.

| Approach | Accounts for estimated weights | Covers |
|----|----|----|
| Robust (sandwich) standard errors | No: treats the weights as known | Any MSM |
| [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) (experimental) | Yes, M-estimation | Binary exposures with logistic models: [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md) weights with an [`lm()`](https://rdrr.io/r/stats/lm.html), [`glm()`](https://rdrr.io/r/stats/glm.html) or [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) MSM; [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) weights (`family = "binomial"`) with an MSM on the long data |
| Bootstrap, re-estimating the weights | Yes | Any weights and MSM; slow |

With very skewed weights, where a few people carry much of the weight,
no standard error can be trusted in finite samples: check the weights
first (see [Checking the
weights](https://tranhung93.github.io/ipw/articles/checking-weights.md)).

## 1. `ipwvcov()`: M-estimation (experimental)

> **Experimental.**
> [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
> is new in ipw 1.4.0: its interface and output may change in future
> versions, and the methods are still being evaluated. The bootstrap
> with the weights re-estimated in each sample ([section 2](#bootstrap))
> remains the established way to obtain standard errors, especially with
> very skewed weights.

**What a variance-covariance matrix is.** The variance-covariance matrix
(vcov) `V` of a model describes the uncertainty of its coefficients. Its
diagonal holds the variances of the coefficients, and `sqrt(diag(V))`
gives their standard errors. The off-diagonal entries are covariances.
You need them for combinations of coefficients, such as `a + a:sex`, the
effect of `a` when `sex = 1` in a model with an interaction. Standard
errors, confidence intervals and p-values all come from this matrix.
`vcov(fit)` is R’s standard function for it, and tools such as
`lmtest::coeftest(fit, vcov. = V)`,
[`lmtest::coefci()`](https://rdrr.io/pkg/lmtest/man/coeftest.html) and
the marginaleffects package accept a vcov that you supply.
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
returns the vcov of the MSM coefficients, corrected for the estimation
of the weights.

**When you need it.** Use it when you want standard errors and
confidence intervals for an MSM that account for the weights being
estimated. There are two alternatives. Robust standard errors treat the
weights as known: for the ATE they are usually too large, and for the
ATT, ATC and ATO they can be off in either direction. The bootstrap with
the weights re-estimated in each sample is correct but slow.
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
does not cover Cox exposure models (`family = "survival"`), links other
than logit, truncated weights, smooth terms (mgcv), exposures that are
not binary (categorical, ordinal, continuous, counts), or Cox MSMs with
[`strata()`](https://rdrr.io/pkg/survival/man/strata.html). For these,
use the bootstrap ([section 2](#bootstrap)). With very skewed weights,
where a few people carry much of the weight, intervals from neither
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) nor
the bootstrap can be trusted in finite samples. Check the weights with
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
first (see [Skewed weights](#skewed) below).

The point-treatment data of [Get
started](https://tranhung93.github.io/ipw/articles/ipw.md) (`simdat`)
have weights that are too extreme for that (see [Checking the
weights](https://tranhung93.github.io/ipw/articles/checking-weights.html#ipwdiag)),
so the examples below use a data set with moderate confounding: a
confounder `l`, a binary exposure `a` that depends on it, an outcome `y`
with a true effect of 1, and a time to event further below.

``` r

set.seed(2026)
simdat.good <- data.frame(l = rnorm(1000))
simdat.good$a <- rbinom(1000, 1, plogis(-0.2 + 0.6 * simdat.good$l))
simdat.good$y <- 1 + 1 * simdat.good$a + 0.8 * simdat.good$l + rnorm(1000)
w.good <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                   numerator = ~ 1, denominator = ~ l, data = simdat.good)
diag.good <- ipwdiag(w.good, which = c("share", "tail"))
```

![](standard-errors_files/figure-html/simdat-good-1.png)

These weights pass the checks: the Hill estimate of the top of the
weights is 4.9 (a light top), Kish’s effective sample size is 89% of n,
the largest weight is 3.2, and none of the 1000 estimated probabilities
are below 0.05 or above 0.95. The confounding still matters: the
unweighted regression of `y` on `a` gives 1.40, the weighted one 0.93
(true effect 1).

[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
handles a binary point treatment with an MSM fitted with
[`lm()`](https://rdrr.io/r/stats/lm.html),
[`glm()`](https://rdrr.io/r/stats/glm.html) or
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html), and
time-varying weights (below). The MSM and the exposure model(s) are
solved together as one set of estimating equations (M-estimation,
Lunceford & Davidian 2004), and the sandwich variance of all parameters
is computed. It works for every estimand (ATE, ATT, ATC, ATO),
stabilized or not, and is the recommended option in this setting. Fit
the MSM on the same rows as
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md),
with `weights = w.good$ipw.weights`:

``` r

msm.good <- lm(y ~ a, data = simdat.good, weights = w.good$ipw.weights)
se.mest <- sqrt(diag(ipwvcov(w.good, msm.good)))
se.mest
#> (Intercept)           a 
#>  0.04944754  0.06540414
```

For this model,
`lmtest::coeftest(msm.good, vcov. = ipwvcov(w.good, msm.good))` gives
the Wald tests.

For a survival outcome, the MSM can be a weighted Cox model with one row
per person and `Surv(time, status)`. Below, a time to event is simulated
for `simdat.good` with a conditional hazard ratio of exp(-0.5) for `a`
given `l`; a higher `l` also shortens the time to event, so `l`
confounds the effect. The MSM estimates the marginal hazard ratio, which
for a Cox model is closer to 1 even without confounding (hazard ratios
are not collapsible), so the estimate is not expected to equal -0.5. The
robust standard error of
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) treats the
weights as known;
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
accounts for their estimation:

``` r

set.seed(5)
simdat.good$time <- rexp(1000, 0.1 * exp(-0.5 * simdat.good$a + 0.5 * simdat.good$l))
simdat.good$status <- as.numeric(simdat.good$time < 10)   # administrative censoring
simdat.good$time <- pmin(simdat.good$time, 10)
msm.cox <- coxph(Surv(time, status) ~ a, data = simdat.good, weights = w.good$ipw.weights)
c(log.hr.unweighted = unname(coef(coxph(Surv(time, status) ~ a, data = simdat.good))),
  log.hr = unname(coef(msm.cox)),
  robust.se = sqrt(msm.cox$var[1, 1]),
  ipwvcov.se = sqrt(ipwvcov(w.good, msm.cox)[1, 1]))
#> log.hr.unweighted            log.hr         robust.se        ipwvcov.se 
#>       -0.22263950       -0.46511063        0.09194463        0.08754488
```

The [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
standard error (0.088) is 5% smaller than the robust one (0.092). For
the ATE, theory predicts a smaller standard error: estimating the
weights from the data reduces the variance of the effect estimate, and
the robust standard error ignores that gain. The 95% confidence
intervals for the log hazard ratio (estimate ± 1.96 × SE) are (-0.65,
-0.28) with the robust standard error and (-0.64, -0.29) with
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md).
Both exclude 0, so the gain is precision, not a different conclusion. In
other data, a difference of this size could decide whether an interval
crosses 0. The MSM targets the marginal hazard ratio, not the
conditional exp(-0.5); the marginal log hazard ratio is closer to 0, but
with the moderate effect of `l` here the two differ little, and both
intervals happen to contain -0.5.

One data set cannot show which standard error is right. That needs a
simulation in which the true effect is known and the study is repeated
on many data sets. In the Cox simulation of the article [ipw, WeightIt
and PSweight side by
side](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html#a-cox-outcome-model)
(1000 data sets of 500 people), the variance from
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
matched the true variance of the estimates on average (ratio 1.00 for
both estimands studied) and its 95% intervals covered the truth in about
95% of the data sets. The robust variance was 1.12 to 1.20 times the
true variance (the standard error 6 to 10% too large). The [methods
article](https://tranhung93.github.io/ipw/articles/methods.html#how-the-simulations-judge-a-standard-error)
explains how a simulation judges a standard error.

With tied event times, fit the Cox model with `ties = "breslow"`.

[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
also accepts **time-varying weights** from
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) with
`family = "binomial"` and `link = "logit"` (pooled logistic models, any
`type`), alone or as a list whose weights multiply, such as treatment
times censoring weights. The MSM is fitted on all rows of the long data,
with [`lm()`](https://rdrr.io/r/stats/lm.html),
[`glm()`](https://rdrr.io/r/stats/glm.html) or a Cox model on
counting-process data; the scores are summed within each person. Below,
the HAART analysis of [Exposures that change over
time](https://tranhung93.github.io/ipw/articles/time-varying.html#haart)
with pooled logistic models instead of Cox models for starting HAART and
for dropout:

``` r

w.start.bin <- ipwtm(exposure = haartind, family = "binomial", link = "logit",
                     numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                     id = patient, timevar = fuptime, type = "first", data = haartdat)
w.drop.bin <- ipwtm(exposure = dropout, family = "binomial", link = "logit",
                    numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                    id = patient, timevar = fuptime, type = "cens", data = haartdat)
msm.bin <- coxph(Surv(tstart, fuptime, event) ~ haartind + cluster(patient),
                 data = haartdat, ties = "breslow",
                 weights = w.start.bin$ipw.weights * w.drop.bin$ipw.weights)
c(log.hr = unname(coef(msm.bin)),
  robust.cluster.se = sqrt(msm.bin$var[1, 1]),
  ipwvcov.se = sqrt(ipwvcov(list(w.start.bin, w.drop.bin), msm.bin)[1, 1]))
#>            log.hr robust.cluster.se        ipwvcov.se 
#>        -1.0277768         0.4633263         0.4585489
```

The robust standard error with `cluster(patient)` treats the weights as
known; here the two are close. For the cases
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
does not cover (listed at the start of this section), such as Cox
exposure models, use the bootstrap ([section 2](#bootstrap)).

### Skewed weights

When a few people carry much of the weight, the sampling distribution of
the estimate is skewed and its variance is hard to estimate from one
data set. In simulations with such weights, 95% intervals covered the
truth too rarely whether the standard error came from
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) or
from the bootstrap. Look at the weight share and the tail of the weights
with
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
before relying on any standard error; “Skewed weights” in
[`?ipwvcov`](https://tranhung93.github.io/ipw/reference/ipwvcov.md), in
the [methods
article](https://tranhung93.github.io/ipw/articles/methods.html) and in
the article [ipw, WeightIt and PSweight side by
side](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html#skewed-weights)
give the details.

## 2. Robust and bootstrap standard errors

Robust (sandwich) standard errors treat the weights as known. In
simulations of weighted Cox models, Austin (2016) found naive standard
errors too small and robust standard errors too large; the bootstrap
that **re-estimates the weights in each bootstrap sample** gave correct
standard errors and confidence intervals. Robust standard errors are not
always too large, though: they can be too small for a continuous
exposure and for time-varying weights (see below), and the bootstrap is
then preferred.

A bootstrap takes a few lines: draw a sample with replacement,
re-estimate the weights and the MSM on it, and repeat. Here for
`simdat.good`, so that it can be compared with the
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
standard error above:

``` r

msm.effect <- function(d) {
  wt <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                 numerator = ~ 1, denominator = ~ l, data = d)$ipw.weights
  coef(lm(y ~ a, data = d, weights = wt))["a"]
}
set.seed(1)
boot.est <- replicate(200, msm.effect(simdat.good[sample(1000, replace = TRUE), ]))
c(estimate = unname(msm.effect(simdat.good)), bootstrap.se = sd(boot.est),
  m.estimation.se = unname(se.mest["a"]))
#>        estimate    bootstrap.se m.estimation.se 
#>      0.93493428      0.06796690      0.06540414
quantile(boot.est, c(0.025, 0.975))   # percentile 95% confidence interval
#>     2.5%    97.5% 
#> 0.787695 1.049291
```

The bootstrap also covers time-varying weights. The HAART weights and
MSM of [Exposures that change over
time](https://tranhung93.github.io/ipw/articles/time-varying.html#haart):

``` r

data(haartdat)
w.haart <- ipwtm(exposure = haartind, family = "survival",
                 numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                 id = patient, tstart = tstart, timevar = fuptime,
                 type = "first", data = haartdat)
w.cens <- ipwtm(exposure = dropout, family = "survival",
                numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                id = patient, tstart = tstart, timevar = fuptime,
                type = "cens", data = haartdat)
msm.haart <- coxph(Surv(tstart, fuptime, event) ~ haartind + cluster(patient),
                   data = haartdat, weights = w.haart$ipw.weights * w.cens$ipw.weights)
```

For data with several rows per person, resample **people**, not rows:
keep all rows of a sampled person and give each sampled copy a new
identifier, so that someone drawn twice counts as two people. Here both
sets of weights for the HAART example of [Exposures that change over
time](https://tranhung93.github.io/ipw/articles/time-varying.html#haart),
which use Cox exposure models and so are not covered by
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md),
are re-estimated in each sample (use about 200 samples in practice; 20
keep this vignette quick):

``` r

haart.effect <- function(d) {
  w1 <- ipwtm(exposure = haartind, family = "survival", numerator = ~ sex + age,
              denominator = ~ sex + age + cd4.sqrt, id = patient,
              tstart = tstart, timevar = fuptime, type = "first", data = d)
  w2 <- ipwtm(exposure = dropout, family = "survival", numerator = ~ sex + age,
              denominator = ~ sex + age + cd4.sqrt, id = patient,
              tstart = tstart, timevar = fuptime, type = "cens", data = d)
  coef(coxph(Surv(tstart, fuptime, event) ~ haartind, data = d,
             weights = w1$ipw.weights * w2$ipw.weights))
}
rows.by.patient <- split(seq_len(nrow(haartdat)), haartdat$patient)
cluster.sample <- function() {
  pick <- sample(length(rows.by.patient), replace = TRUE)
  rows <- rows.by.patient[pick]
  d <- haartdat[unlist(rows), ]
  d$patient <- rep(seq_along(pick), lengths(rows))   # new id per sampled copy
  d
}
set.seed(2)
boot.haart <- replicate(20, haart.effect(cluster.sample()))
c(robust.se = unname(sqrt(diag(vcov(msm.haart)))), bootstrap.se = sd(boot.haart))
#>    robust.se bootstrap.se 
#>    0.4526924    0.3620001
```

**When does the bootstrap help?** The [simulation
study](https://tranhung93.github.io/ipw/articles/simulations.html) gives
a mixed answer:

- For a point treatment with **good overlap**, the bootstrap standard
  error was accurate, while the variance from robust standard errors was
  1.25 times the true variance (the standard error 12% too large).
- For a **weighted Cox model** with good overlap, naive, robust and
  bootstrap standard errors were all close to correct.
- When some **weights are extreme**, through poor overlap (the `simdat`
  example of [Get
  started](https://tranhung93.github.io/ipw/articles/ipw.md); see
  [Checking the
  weights](https://tranhung93.github.io/ipw/articles/checking-weights.html#ipwdiag))
  or through products of time-varying weights over several visits, all
  standard errors were too small, the bootstrap ones included, and 95%
  confidence intervals covered the truth in only 57 to 80% of samples.

So the bootstrap does not repair unstable weights. Check the weights
first ([Checking the
weights](https://tranhung93.github.io/ipw/articles/checking-weights.md)),
and if some are extreme, consider truncation (`trunc`), overlap weights
(`estimand = "ATO"`) or a better exposure model before relying on any
standard error.

## References

- Austin PC (2016). Variance estimation when using inverse probability
  of treatment weighting (IPTW) with survival analysis. *Statistics in
  Medicine* 35, 5642-5655. <doi:10.1002/sim.7084>.
- Lunceford JK, Davidian M (2004). Stratification and weighting via the
  propensity score in estimation of causal treatment effects: a
  comparative study. *Statistics in Medicine* 23, 2937-2960.
  <doi:10.1002/sim.1903>.
- van der Wal WM, Geskus RB (2011). ipw: An R package for inverse
  probability weighting. *Journal of Statistical Software* 43(13), 1-23.
  <doi:10.18637/jss.v043.i13>.
