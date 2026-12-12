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
3.  **Fit the MSM** with the weights, and get **standard errors**: with
    [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
    for binary exposures with logistic models (point treatment or
    time-varying), otherwise with a bootstrap that re-estimates the
    weights when they are well behaved (section 5).

| Function | Purpose |
|----|----|
| [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md) | Weights for an exposure measured once (point treatment) |
| [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) | Weights for an exposure that changes over time, and censoring weights |
| [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md) | Time-varying weights from probabilities you estimated yourself **(new)** |
| [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) | Standard errors for the MSM that account for the estimated weights (binary exposures, logistic models) **(new, experimental)** |
| [`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md) | Plot the distribution of the weights |
| [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md) | Diagnostic plots: overlap before and after weighting, weights by exposure group, weight share, tail (Hill estimate), truncation sensitivity **(new, experimental)** |
| [`tstartfun()`](https://tranhung93.github.io/ipw/reference/tstartfun.md) | Interval start times for counting-process (Cox) data |

> **New in ipw 1.4.0.** Sections marked **New** describe features added
> after ipw 1.3.2: count, gamma and log-normal exposures, smooth terms
> with mgcv, ATT, ATC and overlap weights (also for categorical
> exposures), standard errors that account for the estimated weights
> ([`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md),
> experimental), `type = "all"` for categorical and survival exposures
> in [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md),
> [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md),
> and diagnostic plots for the weights
> ([`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md),
> experimental). Existing calls give the same results as before. The
> formulas, code and rationale behind each new feature are in the
> [methods
> article](https://tranhung93.github.io/ipw/articles/methods.html).

**ipw or WeightIt?** For point treatments,
[WeightIt](https://ngreifer.github.io/WeightIt/) offers many more
weighting methods (machine learning, entropy and energy balancing, CBPS,
…), estimands, balance diagnostics through cobalt and outcome models
with M-estimation standard errors.
[ipw](https://tranhung93.github.io/ipw/) is designed for exposures that
change over time in long data with each person’s own visit times, Cox
models for the time to the first switch or to censoring, exposures that
switch back and forth or recur, count and skewed continuous exposures,
and analyses with few dependencies. See the README and the article [ipw,
WeightIt and PSweight side by
side](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html)
for a side-by-side comparison.

## 1. Point treatment: a binary exposure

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
section 5 for
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md),
which also accounts for the estimation of the weights, and the
bootstrap.

``` r

msm <- survey::svyglm(y ~ a, design = survey::svydesign(~ 1, weights = ~ w$ipw.weights,
                                                        data = simdat))
cbind(estimate = coef(msm), confint(msm))["a", ]
#>  estimate     2.5 %    97.5 % 
#> 10.646610  8.311695 12.981525
```

**Unstabilized weights** use `numerator = NULL` (the default), and
**truncation** caps extreme weights at chosen percentiles:

``` r

w.unstab <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                     denominator = ~ l, data = simdat)
w.trunc <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                    numerator = ~ 1, denominator = ~ l, data = simdat, trunc = 0.01)
rbind(unstabilized = summary(w.unstab$ipw.weights),
      stabilized   = summary(w$ipw.weights),
      truncated    = summary(w.trunc$weights.trunc))
#>                   Min.   1st Qu.    Median      Mean  3rd Qu.       Max.
#> unstabilized 1.0000000 1.0046903 1.0482683 1.8260844 1.242464 155.300216
#> stabilized   0.4810000 0.5127181 0.5284768 0.9094652 0.631794  74.699404
#> truncated    0.4810092 0.5127181 0.5284768 0.7772294 0.631794   6.274768
```

### New: ATT, ATC and overlap weights

The weights above target the **average treatment effect (ATE)**: the
effect if everyone versus no one were exposed. With `estimand = "ATT"`
the weights target the effect **in the exposed** (exposed get weight 1,
unexposed p/(1 - p)); with `estimand = "ATC"` the effect **in the
unexposed** (the controls: exposed (1 - p)/p, unexposed 1); with
`estimand = "ATO"`, **overlap weights**, the effect in the people whose
exposure was most uncertain (exposed 1 - p, unexposed p, all between 0
and 1). Here p is the fitted probability of exposure.

``` r

fit.estimand <- function(estimand) {
  wt <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                 denominator = ~ l, data = simdat, estimand = estimand)$ipw.weights
  c(effect = unname(coef(lm(y ~ a, data = simdat, weights = wt))["a"]),
    max.weight = max(wt))
}
sapply(c(ATE = "ATE", ATT = "ATT", ATC = "ATC", ATO = "ATO"), fit.estimand)
#>                  ATE        ATT      ATC        ATO
#> effect      10.64661   9.044102 11.95244 10.5137145
#> max.weight 155.30022 154.300216 19.88275  0.9935609
```

The effect was simulated as constant, so all four estimands are 10 in
truth, and the differences between the estimates are sampling noise. The
ATT weights show why: unexposed people with a high probability of
exposure get weights above 100, which makes that estimate unstable, and
the ATC weights do the same for exposed people with a low probability of
exposure. Overlap weights never exceed 1, which helps when some people
are almost always or almost never exposed. With an effect that differs
between people, the three estimands differ in truth as well.

## 2. Point treatment: other kinds of exposure

### Categorical and ordered exposures

For an exposure with more than two categories, `family = "multinomial"`
fits a multinomial logistic model and `family = "ordinal"` a
proportional-odds model (with `link = "logit"`, `"probit"`, `"cauchit"`
or `"cloglog"`).

``` r

set.seed(4)
cat.dat <- data.frame(l = rnorm(800))
eta <- 0.9 * cat.dat$l
cat.dat$dose <- cut(eta + rlogis(800), c(-Inf, -0.5, 0.8, Inf),
                    labels = c("low", "medium", "high"), ordered_result = TRUE)
w.ord <- ipwpoint(exposure = dose, family = "ordinal", link = "logit",
                  numerator = ~ 1, denominator = ~ l, data = cat.dat)
w.mult <- ipwpoint(exposure = dose, family = "multinomial",
                   numerator = ~ 1, denominator = ~ l, data = cat.dat)
rbind(ordinal = summary(w.ord$ipw.weights), multinomial = summary(w.mult$ipw.weights))
#>                  Min.   1st Qu.    Median      Mean  3rd Qu.     Max.
#> ordinal     0.3728385 0.7198835 0.8864612 0.9986363 1.095597 5.308914
#> multinomial 0.3563447 0.7223290 0.8959666 1.0031794 1.063840 7.484257
```

#### New: ATT and overlap weights for categorical exposures

For a categorical exposure, `estimand = "ATT"` targets the effect in the
people at one level, the **focal** level: each person gets P(focal) /
P(observed level), so people at the focal level keep weight 1 and the
others are reweighted to look like them. `estimand = "ATO"` gives
**generalized overlap weights** (Li & Li 2019): (1 / P(observed level))
/ sum over all levels k of 1 / P(k). Both need `numerator = NULL`. For
two levels they are the binomial ATT and ATO weights; for the effect in
the controls of a categorical exposure, use `"ATT"` with `focal` set to
the control level.

``` r

w.cat.att <- ipwpoint(exposure = dose, family = "multinomial", denominator = ~ l,
                  data = cat.dat, estimand = "ATT", focal = "high")
w.cat.ato <- ipwpoint(exposure = dose, family = "multinomial", denominator = ~ l,
                  data = cat.dat, estimand = "ATO")
rbind(ATT.high = tapply(w.cat.att$ipw.weights, cat.dat$dose, mean),
      ATO = tapply(w.cat.ato$ipw.weights, cat.dat$dose, mean))
#>                low    medium      high
#> ATT.high 0.8280057 1.1601986 1.0000000
#> ATO      0.2287016 0.3283241 0.2797272
```

### Continuous exposures

`healthdat` contains IQ, monthly income and a health score for 1000
simulated people; IQ confounds the effect of income on health. For a
continuous exposure the weights use densities instead of probabilities,
so a numerator model is required.

``` r

data(healthdat)
w.gauss <- ipwpoint(exposure = income, family = "gaussian",
                    numerator = ~ 1, denominator = ~ iq, data = healthdat)
summary(w.gauss$ipw.weights)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#>  0.01669  0.55729  0.72481  0.96870  0.93367 58.09496
coef(lm(health ~ income, data = healthdat, weights = w.gauss$ipw.weights))
#>  (Intercept)       income 
#> 47.167435110  0.008022911
```

#### New: skewed continuous exposures (gamma and log-normal)

Many exposures are positive with a long right tail, such as a dose or a
duration: most values are small and a few are very large. A normal model
is symmetric and fits that tail poorly, and the tail is where weights
become large. `family = "gamma"` (log link) and `family = "lognormal"`
(a normal model for the log of the exposure) are meant for such
exposures; both require positive values. Below, the dose is log-normal
given `l`, and the true effect of one unit of `dose` on `y` is 1.

``` r

set.seed(8)
n.sk <- 2000
sk <- data.frame(l = rnorm(n.sk))
sk$dose <- exp(0.5 + 0.5 * sk$l + rnorm(n.sk, 0, 0.6))
sk$y <- sk$dose + 2 * sk$l + rnorm(n.sk)
c(mean = mean(sk$dose), median = median(sk$dose))   # right-skewed
#>     mean   median 
#> 2.311130 1.655365

# weighted correlation of the dose (or log dose) with the confounder l
wcor <- function(x, w) cov.wt(cbind(x, sk$l), wt = w, cor = TRUE)$cor[1, 2]

fit.dose <- function(family) {
  w <- ipwpoint(exposure = dose, family = family, numerator = ~ 1,
                denominator = ~ l, data = sk, trunc = 0.01)
  wt <- w$weights.trunc
  c(cor.dose.l = wcor(sk$dose, wt), cor.logdose.l = wcor(log(sk$dose), wt),
    effect = unname(coef(lm(y ~ dose, data = sk, weights = wt))["dose"]),
    max.weight.untruncated = max(w$ipw.weights))
}
round(cbind(
  unweighted = c(wcor(sk$dose, rep(1, n.sk)), wcor(log(sk$dose), rep(1, n.sk)),
                 unname(coef(lm(y ~ dose, data = sk))["dose"]), 1),
  sapply(c(gaussian = "gaussian", gamma = "gamma", lognormal = "lognormal"), fit.dose)), 3)
#>                        unweighted gaussian   gamma lognormal
#> cor.dose.l                  0.564    0.333   0.256     0.171
#> cor.logdose.l               0.649    0.441   0.320     0.185
#> effect                      1.529    1.265   1.244     1.172
#> max.weight.untruncated      1.000 1825.069 491.946    37.537
```

Good weights make the exposure unrelated to the confounders, so the
table shows the weighted correlation of the dose (and of the log dose)
with `l`, next to the effect estimate and the largest weight. The
weights are truncated at the 1st and 99th percentiles (`trunc = 0.01`),
because a few extreme weights would otherwise dominate a single
estimate.

Without weights, the dose is strongly correlated with `l` (about 0.56)
and the estimate (about 1.53) is badly confounded. The log-normal model,
which matches how the dose was generated, removes most of that
correlation (about 0.17), gives the estimate closest to 1 (about 1.17)
and has by far the most moderate weights: its largest untruncated weight
is about 38, against about 1800 for the gaussian model. The gaussian
model puts almost no probability on the long right tail, so the few
people with a high dose get huge weights; the gamma model lies in
between. None of the models removes the correlation completely here,
partly because truncation trades a little bias for stability.

Choose the family by looking at the exposure: if it is right-skewed and
looks bell-shaped after taking logs, use `"lognormal"`; if its spread
grows with its mean, `"gamma"`. Do not use them for an exposure that is
roughly symmetric: income in `healthdat` (mean and median both about
2700) is modelled well by `"gaussian"`, and a log-normal model there
gives a few people with very low income enormous weights.

#### New: count exposures (Poisson and negative binomial)

For counts, such as a number of visits, `family = "poisson"` fits a
Poisson model and `family = "negbin"` a negative binomial model (via
[`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html)) that allows
more spread than the Poisson. Here the true effect of each extra visit
on `y` is 0.5.

``` r

set.seed(6)
cnt <- data.frame(l = rnorm(1000))
cnt$visits <- rnbinom(1000, size = 2, mu = exp(0.5 + 0.4 * cnt$l))
cnt$y <- 0.5 * cnt$visits + cnt$l + rnorm(1000)
c(mean = mean(cnt$visits), variance = var(cnt$visits))   # variance > mean
#>     mean variance 
#> 1.853000 4.483875
w.pois <- ipwpoint(exposure = visits, family = "poisson",
                   numerator = ~ 1, denominator = ~ l, data = cnt)
w.nb <- ipwpoint(exposure = visits, family = "negbin",
                 numerator = ~ 1, denominator = ~ l, data = cnt)
sapply(list(poisson = w.pois, negbin = w.nb), function(x)
  c(effect = unname(coef(lm(y ~ visits, data = cnt, weights = x$ipw.weights))["visits"]),
    max.weight = max(x$ipw.weights)))
#>               poisson    negbin
#> effect      0.3779291 0.5500115
#> max.weight 20.1565447 5.9796435
```

The variance is clearly larger than the mean, so the negative binomial
model is the better choice for these data.

### New: smooth terms with mgcv

A regression assumes a straight-line effect of each confounder on the
logit of the exposure probability. When the true relation is curved, the
weights leave residual confounding. Writing `s(l)` in a formula fits the
exposure model as a generalized additive model with mgcv, which
estimates the shape of the curve from the data. Smooth terms work in
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
for the binomial, gaussian and Poisson families and in
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) for the
binomial family. The true effect below is 2.

``` r

set.seed(10)
nl <- data.frame(l = runif(2000, -2, 2))
nl$a <- rbinom(2000, 1, plogis(2 * sin(1.5 * nl$l)))
nl$y <- 2 * nl$a + 3 * sin(1.5 * nl$l) + rnorm(2000)

w.lin <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                  numerator = ~ 1, denominator = ~ l, data = nl)
w.gam <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                  numerator = ~ 1, denominator = ~ s(l), data = nl)
c(unweighted   = unname(coef(lm(y ~ a, data = nl))["a"]),
  linear.model = unname(coef(lm(y ~ a, data = nl, weights = w.lin$ipw.weights))["a"]),
  smooth.model = unname(coef(lm(y ~ a, data = nl, weights = w.gam$ipw.weights))["a"]))
#>   unweighted linear.model smooth.model 
#>     4.437406     2.682710     2.084703
```

`plot(w.gam$den.mod)` shows the fitted curve. A covariate that is simply
named `s`, `te`, `ti` or `t2` is treated as an ordinary variable.

## 3. Exposure that changes over time

### HAART and mortality (`haartdat`)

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

[`tstartfun()`](https://tranhung93.github.io/ipw/reference/tstartfun.md)
builds the interval start times needed for such data from the end times:

``` r

toy <- data.frame(patient = c(1, 1, 1, 2, 2), time = c(14, 34, 41, 0, 11))
toy$tstart <- tstartfun(patient, time, toy)
toy
#>   patient time tstart
#> 1       1   14     -1
#> 2       1   34     14
#> 3       1   41     34
#> 4       2    0     -1
#> 5       2   11      0
```

Other families work in
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) as
well: `"binomial"` (pooled logistic regression), `"multinomial"`,
`"ordinal"` and `"gaussian"` (GEE, with `type = "all"`).

### New: categorical exposures that switch back and forth

With `type = "all"`, every interval contributes the probability of the
category observed in it, so an exposure can move between categories in
both directions. This now works for multinomial and ordinal exposures.
The models are pooled over time, so **past exposure belongs in the
formulas**; here the previous dose level `dose.lag`.

``` r

set.seed(3)
n.id <- 300
long <- data.frame(id = rep(seq_len(n.id), each = 4), time = rep(1:4, times = n.id))
long$l <- rnorm(nrow(long))
long$dose <- NA
long$dose.lag <- NA
for (t in 1:4) {
  rows <- long$time == t
  prev <- if (t == 1) rep(1, n.id) else long$dose[long$time == t - 1]
  eta <- -1 + 0.8 * long$l[rows] + 0.7 * (prev - 1)
  u <- runif(n.id)
  long$dose.lag[rows] <- prev
  long$dose[rows] <- ifelse(u < plogis(eta - 1.5), 3, ifelse(u < plogis(eta), 2, 1))
}
long$dose <- factor(long$dose, levels = 1:3, labels = c("low", "medium", "high"),
                    ordered = TRUE)

w.dose <- ipwtm(exposure = dose, family = "ordinal", link = "logit",
                numerator = ~ dose.lag, denominator = ~ dose.lag + l,
                id = id, timevar = time, type = "all", data = long)
summary(w.dose$ipw.weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.1015  0.6728  0.8916  1.0009  1.1278  6.3704
ipwplot(weights = w.dose$ipw.weights, timevar = long$time, binwidth = 1,
        main = "Cumulative stabilized weights by visit")
```

![](ipw_files/figure-html/type-all-ordinal-1.png)

### New: recurrent exposure events in survival models

`family = "survival"` previously allowed only `type = "first"`. With
`type = "all"` (Graffeo, Latouche, Geskus & Chevret 2018), the exposure
indicator marks an exposure event at the end of an interval, such as a
new prescription, that may happen **more than once** per person. An
Andersen-Gill Cox model is fitted on all rows, and each row contributes
the probability of the observed status over its own interval. The
intervals may be irregular and differ between people.

``` r

set.seed(21)
n.id <- 300
rec <- do.call(rbind, lapply(seq_len(n.id), function(i) {
  k <- sample(3:6, 1)
  cuts <- sort(runif(k))
  data.frame(id = i, tstart = c(0, cuts[-k]), fuptime = cuts)
}))
rec$x <- rep(rbinom(n.id, 1, 0.5), times = as.vector(table(rec$id)))  # fixed covariate
rec$xt <- rbinom(nrow(rec), 1, 0.4)                                    # time-varying
rec$expo <- rbinom(nrow(rec), 1, plogis(-1 + 0.5 * rec$x - rec$xt))   # exposure events

w.first <- ipwtm(exposure = expo, family = "survival", numerator = ~ x,
                 denominator = ~ x + xt, id = id, tstart = tstart, timevar = fuptime,
                 type = "first", data = rec)
w.all <- ipwtm(exposure = expo, family = "survival", numerator = ~ x,
               denominator = ~ x + xt, id = id, tstart = tstart, timevar = fuptime,
               type = "all", data = rec)
c(rows.used.first = sum(w.first$selvar), rows.used.all = sum(w.all$selvar))
#> rows.used.first   rows.used.all 
#>             832            1376
rbind(first = summary(w.first$ipw.weights), all = summary(w.all$ipw.weights))
#>            Min.   1st Qu.    Median      Mean  3rd Qu.     Max.
#> first 0.6670722 0.8388009 0.9308970 0.9804538 1.066893 1.571507
#> all   0.3741005 0.8114862 0.9444067 0.9815656 1.087444 2.394201
```

With `type = "first"`, the rows after a person’s first exposure event
are ignored; with `type = "all"` they all count. For a treatment that is
started and stopped, Graffeo et al. compute weights separately for
starting (on the rows off treatment) and for stopping (on the rows on
treatment).

## 4. New: weights from your own probabilities

If you estimated the exposure probabilities yourself, for example with a
machine-learning model or SuperLearner, the weights are easy to form.
For a point treatment no function is needed: the stabilized weight is
the numerator probability divided by the probability of the exposure
each person actually received. Below, a cubic logistic model stands in
for a flexible learner.

``` r

p.flex <- fitted(glm(a ~ poly(l, 3), family = binomial, data = simdat))
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
den.own <- ifelse(simdat$a == 1, p.flex, 1 - p.flex)
num.own <- ifelse(simdat$a == 1, mean(simdat$a), 1 - mean(simdat$a))
w.own <- num.own / den.own
summary(w.own)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.4810  0.5095  0.5301  0.8856  0.6332 58.5053
coef(lm(y ~ a, data = simdat, weights = w.own))["a"]
#>        a 
#> 10.92033
```

For time-varying data,
[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md)
does the part that is easy to get wrong: it multiplies the ratios within
each person in time order (the data need not be sorted), returns the
weights in the order of the input and can truncate them.

``` r

toy <- data.frame(id = c(1, 1, 2, 2), time = c(1, 2, 1, 2), p = c(0.5, 0.8, 0.4, 0.9))
ipwprobtm(den = toy$p, id = toy$id, timevar = toy$time)$ipw.weights
#> [1] 2.000000 2.500000 2.500000 2.777778
```

For weights of `type = "first"` or `"cens"`, set the probabilities to 1
for the rows after the first switch. The warning from
[`glm()`](https://rdrr.io/r/stats/glm.html) above is a reminder of the
main risk: flexible models can produce probabilities close to 0 or 1 and
therefore extreme weights. Check the weights and consider `trunc`.

## 5. Standard errors: M-estimation, robust and bootstrap

### New: `ipwvcov()` for a binary point treatment and for time-varying weights (experimental)

**Experimental.**
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) is
new in ipw 1.4.0: its interface and output may change in future
versions, and the methods are still being evaluated. The bootstrap with
the weights re-estimated in each sample (next subsection) remains the
established way to obtain standard errors, especially with very skewed
weights.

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
use the bootstrap (next subsection). With very skewed weights, where a
few people carry much of the weight, intervals from neither
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) nor
the bootstrap can be trusted in finite samples. Check the weights with
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
(section 6) first (see “Skewed weights” in the [methods
article](https://tranhung93.github.io/ipw/articles/methods.html)).

The `simdat` weights of section 1 are too extreme for that (see
[Checking the weights](#ipwdiag)), so the examples below use a new data
set with moderate confounding: a confounder `l`, a binary exposure `a`
that depends on it, an outcome `y` with a true effect of 1, and a time
to event further below.

``` r

set.seed(2026)
simdat.good <- data.frame(l = rnorm(1000))
simdat.good$a <- rbinom(1000, 1, plogis(-0.2 + 0.6 * simdat.good$l))
simdat.good$y <- 1 + 1 * simdat.good$a + 0.8 * simdat.good$l + rnorm(1000)
w.good <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                   numerator = ~ 1, denominator = ~ l, data = simdat.good)
diag.good <- ipwdiag(w.good, which = c("share", "tail"))
```

![](ipw_files/figure-html/simdat-good-1.png)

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
the HAART analysis of section 3 with pooled logistic models instead of
Cox models for starting HAART and for dropout:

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
does not cover (listed at the start of this subsection), such as the Cox
exposure models of section 3, use the bootstrap below.

### Robust and bootstrap standard errors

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

For data with several rows per person, resample **people**, not rows:
keep all rows of a sampled person and give each sampled copy a new
identifier, so that someone drawn twice counts as two people. Here both
sets of weights for the HAART example of section 3, which use Cox
exposure models and so are not covered by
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
  example of section 1; see section 6) or through products of
  time-varying weights over several visits, all standard errors were too
  small, the bootstrap ones included, and 95% confidence intervals
  covered the truth in only 57 to 80% of samples.

So the bootstrap does not repair unstable weights. Check the weights
first (section 6), and if some are extreme, consider truncation
(`trunc`), overlap weights (`estimand = "ATO"`) or a better exposure
model before relying on any standard error.

## 6. Checking the weights

- **Mean close to 1.** Stabilized weights should average about 1; a mean
  far from 1 suggests a misspecified exposure model.
- **Extreme weights.** Very large weights point to **positivity**
  problems: some kinds of people (almost) never receive one of the
  exposures. Look at
  [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
  and
  [`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md),
  reconsider the model, use overlap weights (`estimand = "ATO"`) or
  truncate (`trunc`), keeping in mind that truncation slightly changes
  what is estimated.
- **Assumptions.** The weighted analysis assumes no unmeasured
  confounding, positivity, consistency and correctly specified exposure
  (and censoring) models.

### New: checking the weights with `ipwdiag()` (experimental)

**Experimental.**
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md) is
new in ipw 1.4.0: its interface and output may change in future
versions, and the methods are still being evaluated. Covariate balance
with cobalt (below) and
[`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md)
remain the established tools for checking the weights.

Cole & Hernán (2008) and Austin & Stuart (2015) recommend looking
closely at the weights before trusting a weighted analysis.
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
draws up to six plots for a result of
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
or [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) (or
a list of them whose weights multiply, such as treatment and censoring
weights), prints a short summary and returns the numbers behind every
plot, so they can be redrawn with any graphics package. It checks the
balance of the propensity score, the one-number summary of the
confounders; checking that the weights balance each confounder is a
separate step, done with cobalt (see [Covariate
balance](#covariate-balance) below);
[`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md)
shows how time-varying weights change over follow-up.

For the point treatment of section 1 (`simdat`), a deliberately
difficult case with poor overlap, and its weighted MSM (section 5 shows
the well-behaved weights of `simdat.good` for comparison):

``` r

msm.lm <- lm(y ~ a, data = simdat, weights = w$ipw.weights)
diag.point <- ipwdiag(w, msm = msm.lm)
```

![](ipw_files/figure-html/ipwdiag-point-1.png)

``` r

diag.point
#> Weight diagnostics for 1000 people 
#> 
#> Overlap:    51.9% of 1000 people have an estimated probability < 0.05 or > 0.95
#> PS balance: SMD of the estimated probability 3.014 unweighted, 0.483 weighted
#> Weights:    mean 0.909, largest 74.7
#> Share:      top 1% hold 21.4%, top 5% hold 37.2% of the total weight
#> Kish ESS:   84.6 (8.5% of n)
#> Tail:       Hill estimate 1.22 from the largest 50 weights (descriptive;
#>             smaller means a heavier top of the weight distribution)
#> 
#> Weights by exposure group (sum: size of the weighted group; target: the sum expected for these weights):
#>  group   n  mean median   min  max sum target
#>      0 481 1.007   0.51 0.481 74.7 484    481
#>      1 519 0.819   0.54 0.519 10.8 425    519
#> 
#> Truncation sensitivity for 'a' (95% CI: robust, weights treated as known):
#>      q estimate    se lower upper
#>  0.000     10.6 1.190  8.31  13.0
#>  0.010     12.2 0.516 11.14  13.2
#>  0.025     12.3 0.472 11.41  13.3
#>  0.050     12.8 0.394 12.01  13.6
#>  0.100     13.3 0.351 12.64  14.0
```

What to look for in each plot:

- **Overlap (positivity).** The densities of the estimated probability
  of exposure, from the denominator model, in the unexposed and the
  exposed. Shaded ranges contain people from one group only: they have
  (almost) no counterparts with the other exposure, and their weights
  become extreme. Here 52% of the people have a probability below 0.05
  or above 0.95, which confirms the poor overlap that the large ATT
  weights showed in section 1. The plot needs a binomial exposure model;
  for other families it is skipped.
- **Overlap after weighting.** The same densities, weighted by the
  weights. Weighting should make the exposure independent of the
  confounders, and so of the propensity score that summarises them, so
  the two weighted densities should (almost) coincide. The standardized
  mean difference (SMD) of the propensity score between the exposed and
  the unexposed goes from 3.01 without weights to 0.48 with weights (the
  usual rule of thumb is an absolute SMD below 0.1). With covariates in
  the numerator model, stabilized weights leave those covariates
  unbalanced on purpose, and the weighted densities need not coincide.
  The plot needs weights from
  [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  with a binomial exposure model.
- **Weights by exposure group.** Histograms of the weights in the
  unexposed and the exposed. The largest weights belong to people whose
  exposure was unlikely given their covariates. The sum of the weights
  in a group is the size of that group in the weighted sample (the
  pseudo-population). For unstabilized ATE weights each group stands for
  the whole sample, so each sum should be close to n; for stabilized
  weights, as here, each sum should be close to the size of the group
  itself (for ATT weights, both sums should be close to the number
  exposed). Here the unexposed sum to 484 (target 481) and the exposed
  to 425 (target 519). A sum far from its target points to the same
  problems as a mean weight far from 1.
- **Weight share.** The people sorted from the largest weight to the
  smallest, against the cumulative share of the total weight. With equal
  weights the curve lies on the diagonal. Here the top 1% of the people
  carry 21% of the total weight and the top 5% carry 37%; Kish’s
  effective sample size is 85, 8% of the 1000 people. The summary also
  gives the **mean** weight, which should be close to 1 for stabilized
  weights; here it is 0.91. A mean well below 1 is typical of poor
  overlap: the rare people who would get very large weights are mostly
  missing from the sample (ATT, ATC and overlap weights have no such
  target).
- **Tail.** For the largest 5% of the weights, the log of rank / n (the
  proportion of weights at least this large) against the log of the
  weight. A straight line means a Pareto-type top, P(W \> x)
  proportional to $`x^{-\alpha}`$; the Hill estimate of $`\alpha`$ is
  drawn as a dashed line with slope $`-\alpha`$. The Hill estimate is
  descriptive: smaller means a heavier top. It is computed from a fixed
  fraction of the weights, so it is not a consistent tail-index estimate
  and says nothing about which moments exist (bounded weights can give
  about 2). Use it to compare sets of weights and alongside the weight
  share. Here the estimate is 1.22, together with a few people who carry
  much of the weight: the weights are very skewed, and in simulations
  with such weights intervals covered poorly whether the standard error
  came from
  [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
  or from the bootstrap (see “Skewed weights” in
  [`?ipwvcov`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
  and in the article [ipw, WeightIt and PSweight side by
  side](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html)).
- **Truncation sensitivity.** The MSM is refitted with the weights
  truncated at their q and 1 - q quantiles (as
  `ipwpoint(..., trunc = q)` would), and the estimate is shown with a
  95% robust confidence interval for each q. A stable estimate means
  that the extreme weights do not drive the result. Here the estimate
  moves from 10.6 without truncation to 12.2 at q = 0.01 and 13.3 at q =
  0.1, while the true effect is 10: the few people with extreme weights
  are needed to remove the confounding, and truncating their weights
  brings bias back. The intervals treat the (truncated) weights as
  known; for proper intervals with truncated weights, use the bootstrap
  (section 5) and truncate the weights in each bootstrap sample.

For [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) the
weight share and the tail use each person’s final cumulative weight. For
the HAART analysis of section 3 (Cox models for starting HAART and for
dropout, so there is no overlap plot), with the Cox MSM `msm.haart`:

``` r

diag.haart <- ipwdiag(list(w.haart, w.cens), which = c("share", "tail", "trunc"),
                      msm = msm.haart)
```

![](ipw_files/figure-html/ipwdiag-haart-1.png)

``` r

diag.haart
#> Weight diagnostics for 1200 people (final cumulative weight of each person) 
#> 
#> Weights:    mean 1.01, largest 5.26
#> Share:      top 1% hold 3.0%, top 5% hold 10.3% of the total weight
#> Kish ESS:   1076.4 (89.7% of n)
#> Tail:       Hill estimate 4.01 from the largest 60 weights (descriptive;
#>             smaller means a heavier top of the weight distribution)
#> 
#> Truncation sensitivity for 'haartind' (95% CI: robust, weights treated as known):
#>      q estimate    se lower   upper
#>  0.000   -0.936 0.453 -1.82 -0.0491
#>  0.010   -0.898 0.452 -1.78 -0.0123
#>  0.025   -0.870 0.452 -1.76  0.0154
#>  0.050   -0.794 0.447 -1.67  0.0816
#>  0.100   -0.723 0.439 -1.58  0.1367
```

These weights are well behaved: the mean is 1.01, the largest weight
5.3, the top 1% of the patients carry 3.0% of the total weight, and the
effective sample size is 90% of the 1200 patients. The Hill estimate of
the top of the weights is 4.0. The log hazard ratio of HAART moves from
-0.94 to -0.90 with 1% truncation and to -0.72 with 10% truncation,
changes of up to half its standard error of 0.45. For a list of weight
objects the product of the weights is truncated. The overlap plot needs
a binomial exposure model, for example `ipwtm(..., family = "binomial")`
(pooled logistic regression). Its probabilities are per interval, and
small when the intervals are short, so look at whether the two groups
overlap rather than at the proportion below 0.05.

**Calibration of the exposure model.** A complementary check, not part
of [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md),
compares the observed proportion exposed with the mean predicted
probability within deciles of the prediction; the points should lie near
the diagonal.

``` r

p <- fitted(w$den.mod)
decile <- cut(p, quantile(p, 0:10 / 10), include.lowest = TRUE)
plot(tapply(p, decile, mean), tapply(simdat$a, decile, mean),
     xlab = "Mean predicted probability", ylab = "Observed proportion exposed",
     xlim = c(0, 1), ylim = c(0, 1), pch = 19)
abline(0, 1, lty = 3)
```

![](ipw_files/figure-html/calibration-1.png)

### Covariate balance

Good weights make the confounders unrelated to the exposure, so after
weighting their distribution should be the same in the exposure groups.
Check this directly: it tests the exposure model where it matters, and
it complements the plots of [`ipwdiag()`](#ipwdiag) above. The cobalt
package (Greifer) computes balance statistics for any weights; ipw’s
weights are passed as a plain vector, with `method = "weighting"`. The
standardized mean difference (SMD) uses the pooled standard deviation of
the unweighted groups (`s.d.denom = "pooled"`); absolute SMDs below 0.1
are a common rule of thumb.

``` r

cobalt::bal.tab(a ~ l, data = simdat, weights = w$ipw.weights,
                method = "weighting", s.d.denom = "pooled", un = TRUE)
#> Balance Measures
#>      Type Diff.Un Diff.Adj
#> l Contin.  2.2457   0.5901
#> 
#> Effective sample sizes
#>            Control Treated
#> Unadjusted  481.    519.  
#> Adjusted     26.55  191.61
```

Several sets of weights can be compared at once; `love.plot()` draws the
SMDs before and after weighting. Here the stabilized ATE weights and the
overlap weights from section 1:

``` r

w.ato <- ipwpoint(exposure = a, family = "binomial", link = "logit",
                  denominator = ~ l, data = simdat, estimand = "ATO")
```

``` r

bal <- cobalt::bal.tab(a ~ l, data = simdat, method = "weighting",
                       weights = data.frame(ATE = w$ipw.weights, ATO = w.ato$ipw.weights),
                       s.d.denom = "pooled", un = TRUE)
cobalt::love.plot(bal, thresholds = c(m = 0.1), abs = TRUE)
```

![](ipw_files/figure-html/love-plot-1.png)

With a logistic denominator model, overlap weights balance the mean of
every covariate in the model exactly (SMD 0). The stabilized ATE weights
reduce the SMD of `l` from about 2.2 to about 0.6, which is still far
above 0.1: with the poor overlap in these data, a few unexposed people
with a high `l` carry most of the weight (see the effective sample sizes
below), and their weighted mean of `l` is unstable. This is the same
problem that made the ATT weights extreme in section 1.

For time-varying weights, check balance at each time point among the
people for whom the exposure decision is made there. With
`type = "first"`, these are the rows with `selvar == 1` (not yet on
HAART at the start of the interval), and the groups are those who start
HAART in that interval and those who do not; the weight of each row is
the cumulative weight up to and including that interval. The censoring
weights do not depend on whether HAART is started, so only the HAART
weights are used here.

``` r

at.risk <- w.haart$selvar == 1 & haartdat$fuptime %in% c(100, 500)
haart.sub <- haartdat[at.risk, ]
cobalt::bal.tab(haartind ~ cd4.sqrt + sex + age, data = haart.sub,
                weights = w.haart$ipw.weights[at.risk], method = "weighting",
                s.d.denom = "pooled", un = TRUE, cluster = "fuptime")
#> Balance by cluster
#> 
#> ─── Cluster: 100 ────────────────
#> 
#> Balance Measures
#>             Type Diff.Un Diff.Adj
#> cd4.sqrt Contin.  0.2515   0.9290
#> sex       Binary -0.1060  -0.0193
#> age      Contin. -0.0636  -0.0650
#> 
#> Effective sample sizes
#>                  0     1
#> Unadjusted 1116.   47.  
#> Adjusted   1114.52 31.46
#> 
#> ─── Cluster: 500 ────────────────
#> 
#> Balance Measures
#>             Type Diff.Un Diff.Adj
#> cd4.sqrt Contin. -0.8234  -0.3827
#> sex       Binary  0.0699   0.0632
#> age      Contin. -0.0785  -0.0825
#> 
#> Effective sample sizes
#>                 0     1
#> Unadjusted 821.   31.  
#> Adjusted   811.67 27.28
```

We show this example as it is, rather than picking a time point where
the weights look good, because a balance check is only useful if it can
fail. The result is mixed, and that is useful to know. At 500 days,
weighting halves the imbalance in CD4 count (SMD from about -0.8 to
-0.4) but does not remove it; at 100 days, where the few people starting
HAART happened to have a higher CD4 count, it over-corrects (SMD from
0.25 to above 0.9). The denominator model is one Cox model with a single
CD4 coefficient for the whole follow-up; pooled over all at-risk rows,
weighting reduces the SMD of CD4 from about -0.47 to 0.13. Balance at
single time points with only 30 to 50 people starting HAART is noisy,
but a pattern like this suggests checking whether the effect of CD4 on
starting HAART changes over follow-up, for example by adding an
interaction with a time-period indicator to the denominator model.

Sex and age are in the numerator as well as the denominator model, so
the stabilized weights deliberately leave them unbalanced: they must be
adjusted for in the MSM (e.g. `coxph(... ~ haartind + sex + age)`).
Unstabilized weights (`numerator = NULL`) would balance them too, at the
price of more variable weights.

### Effective sample size

Variable weights reduce the information in the data. Kish’s **effective
sample size**, (sum of weights)^2 / (sum of squared weights), is the
size of an unweighted sample with about the same precision. Compute it
overall and by exposure group; a large drop in one group means a few
people carry most of the weight there.

``` r

ess <- function(w) sum(w)^2 / sum(w^2)
rbind(n = c(all = nrow(simdat), table(simdat$a)),
      ATE = c(ess(w$ipw.weights), tapply(w$ipw.weights, simdat$a, ess)),
      ATO = c(ess(w.ato$ipw.weights), tapply(w.ato$ipw.weights, simdat$a, ess)))
#>            all         0        1
#> n   1000.00000 481.00000 519.0000
#> ATE   84.56724  26.55499 191.6117
#> ATO  306.02035 152.98533 153.0350
```

[`cobalt::bal.tab()`](https://ngreifer.github.io/cobalt/reference/bal.tab.html)
reports the same quantity by group under “Effective sample sizes”.

## References

- Austin PC, Stuart EA (2015). Moving towards best practice when using
  inverse probability of treatment weighting (IPTW) using the propensity
  score to estimate causal treatment effects in observational studies.
  *Statistics in Medicine* 34, 3661-3679. <doi:10.1002/sim.6607>.
- Austin PC (2016). Variance estimation when using inverse probability
  of treatment weighting (IPTW) with survival analysis. *Statistics in
  Medicine* 35, 5642-5655. <doi:10.1002/sim.7084>.
- Cole SR, Hernán MA (2008). Constructing inverse probability weights
  for marginal structural models. *American Journal of Epidemiology*
  168, 656-664.
- Graffeo N, Latouche A, Geskus RB, Chevret S (2018). Modeling
  time-varying exposure using inverse probability of treatment weights.
  *Biometrical Journal* 60, 323-332. <doi:10.1002/bimj.201600223>.
- Greifer N. cobalt: Covariate Balance Tables and Plots. R package,
  <https://ngreifer.github.io/cobalt/>.
- Li F, Li F (2019). Propensity score weighting for causal inference
  with multiple treatments. *Annals of Applied Statistics* 13,
  2389-2415.
- Li F, Morgan KL, Zaslavsky AM (2018). Balancing covariates via
  propensity score weighting. *Journal of the American Statistical
  Association* 113, 390-400.
- Lunceford JK, Davidian M (2004). Stratification and weighting via the
  propensity score in estimation of causal treatment effects: a
  comparative study. *Statistics in Medicine* 23, 2937-2960.
  <doi:10.1002/sim.1903>.
- Robins JM, Hernán MA, Brumback B (2000). Marginal structural models
  and causal inference in epidemiology. *Epidemiology* 11, 550-560.
- van der Wal WM, Geskus RB (2011). ipw: An R package for inverse
  probability weighting. *Journal of Statistical Software* 43(13), 1-23.
  <doi:10.18637/jss.v043.i13>.
- Wood SN (2017). *Generalized Additive Models: An Introduction with R*,
  2nd ed. CRC Press.
