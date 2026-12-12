# How ipw and WeightIt work

- **ipw** estimates inverse probability weights. You give it an exposure
  (or censoring) model; it fits that model and returns one weight per
  row of your data. It then stops: you fit the outcome model, the
  marginal structural model (MSM), yourself, with whichever function
  suits the outcome and the design:
  [`glm()`](https://rdrr.io/r/stats/glm.html),
  [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html), `geeglm()`,
  [`svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html), and so on.
  This is a deliberate choice. ipw does one step and leaves the outcome
  analysis to the tools built for it.
- **WeightIt** covers the whole weighting workflow. It estimates the
  weights with many methods, checks covariate balance through cobalt,
  and fits the outcome model with its own functions
  ([`glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html),
  [`coxph_weightit()`](https://ngreifer.github.io/WeightIt/reference/coxph_weightit.html),
  …), which also give standard errors. Its weights can just as well be
  passed to any other modelling function.
- **Longitudinal data** are where the two differ most.
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) works
  on long data, one row per person and interval, so each person can have
  their own visit times, and it fits one exposure model pooled over
  time.
  [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html)
  works on wide data, one row per person, and fits one model per time
  point, so the time points are the same for everyone.
- **Methods.** ipw fits parametric exposure models (GLMs, multinomial
  and ordinal models, Cox models, smooth terms with mgcv). WeightIt
  offers GLM-based propensity score models too (but no Cox models) and
  adds balancing and machine-learning methods.
- **Where they overlap** (a binary or categorical point treatment with a
  logistic model) they give the same weights.
- **Which to pick:** WeightIt for point treatments when you want
  balancing or machine-learning methods, balance checks and outcome
  models in one package, and for treatments measured at the same time
  points for everyone. ipw for long data with each person’s own visit
  times, Cox models for the time to a switch or to censoring, one
  exposure model pooled over many visits, and exposure events that
  recur. Section 5 gives an example of each case that ipw handles and
  WeightIt does not directly, and section 6 the reverse.

This article describes ipw 1.4.0 and WeightIt 2.2.0. It explains the
ideas only. The numerical comparison on the same data is in [ipw,
WeightIt and PSweight side by
side](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.md).

## 1. The two packages at a glance

|  | ipw | WeightIt |
|----|----|----|
| Purpose and scope | Inverse probability weights for marginal structural models, and weights that correct for informative censoring. It estimates the weights only. | Weighting for covariate balance in general (point and longitudinal treatments, censoring), plus outcome models and their standard errors. |
| Data layout | [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md): one row per person. [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md): long (counting-process) data, one row per person and interval (`id`, `tstart`, `timevar`), with each person’s own visit times. | One row per person. [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html) needs wide data: one column per variable and time point. |
| How weights are estimated | Fitted exposure models: [`glm()`](https://rdrr.io/r/stats/glm.html) (binomial with several links, Poisson, gamma, normal), negative binomial ([`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html)), multinomial ([`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html)), ordinal ([`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html)), Cox models ([`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)) and GEE ([`geepack::geeglm()`](https://rdrr.io/pkg/geepack/man/geeglm.html)) in [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md), smooth terms with [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html). [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md) turns probabilities you estimated yourself into time-varying weights. | `method`: propensity score models (`"glm"`: logistic, multinomial, ordinal and other GLMs; `"gbm"`, `"super"` (SuperLearner), `"bart"`), and methods that target balance (`"cbps"`, `"npcbps"`, `"ebal"` (entropy), `"ipt"`, `"optweight"`, `"energy"`, `"cfd"`); user-defined methods. |
| Treatment types | Binary, categorical, ordinal, count (Poisson, negative binomial), continuous (normal, gamma, log-normal). | Binary, multi-category (an ordered factor gets an ordinal model), continuous. With `method = "glm"`, a continuous treatment has a `family` argument: `"gaussian"`, `"gaussian_ls"` (the variance depends on the covariates), `"poisson"`, `"negbin"` or `"Gamma"` (new in 2.2.0). |
| Longitudinal treatments | [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md): one exposure model fitted on all rows, pooled over time (logistic, Cox, multinomial, ordinal or GEE). `type = "first"`: up to the first switch, after which the weight stays the same; `"cens"`: censoring; `"all"`: every row counts, for exposures that switch back and forth or recur. The weights are multiplied over each person’s rows. | [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html): one model per time point (a list of formulas), with the same time points for everyone; the weights are multiplied over the time points. Only the methods that estimate a propensity score (`"glm"`, `"gbm"`, `"super"`, `"bart"`, `"cbps"`, `"ipt"`) can be used here. |
| Censoring weights | `ipwtm(type = "cens")` with a pooled logistic or a Cox model on the long data. You multiply them by the treatment weights. | [`.cens()`](https://ngreifer.github.io/cobalt/reference/cens.html) on the left-hand side of a formula in [`weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html) or [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html), placed among the treatment models in time order. Censored people get weight 0. |
| Estimands | Binary: ATE, ATT, ATC, ATO through `estimand`; the exposed (1) are always the treated group. Categorical or ordinal: ATE, ATT for the level named in `focal`, and generalized overlap weights (ATO); ATC is not offered, but ATT with `focal` set to the control level gives it. Other families and [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md): ATE only. | Binary: ATE, ATT, ATC, and for some methods ATO, ATM and ATOS. Multi-category: ATE, ATT, ATC, and for some methods ATO and ATM; `focal` names the treated (ATT) or control (ATC) level and is required for multi-category treatments. Continuous treatments: `estimand` is ignored. [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html): ATE only. |
| Stabilization | `numerator`: a formula for the numerator model, `~ 1` or with (baseline) covariates; needed for continuous exposures; not allowed with ATT, ATC or ATO. | `stabilize = TRUE` or a formula (ATE and continuous treatments only). A continuous treatment’s weights already have the marginal density in the numerator. In [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html), `stabilize = TRUE` fits a model saturated in the earlier treatments, and `num.formula` adds covariates. |
| Outcome model | Fitted by you, with any function that accepts weights. | Any function that accepts weights, or WeightIt’s own [`glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html) (and [`lm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html)), [`coxph_weightit()`](https://ngreifer.github.io/WeightIt/reference/coxph_weightit.html), [`ordinal_weightit()`](https://ngreifer.github.io/WeightIt/reference/ordinal_weightit.html) and [`multinom_weightit()`](https://ngreifer.github.io/WeightIt/reference/multinom_weightit.html). Since 2.2.0 these also accept fixed weights through a `weights` argument instead of a `weightit` object. |
| Diagnostics | [`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md): the distribution of the weights, over follow-up time for [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md). [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md) (experimental): overlap, weighted propensity score balance, the distribution and share of the weights, effective sample size, tail of the weights, sensitivity of the estimate to truncation. Covariate balance with cobalt, giving it the weights as a vector. | [`summary()`](https://rdrr.io/r/base/summary.html) (weight ranges, largest weights, effective sample size) and `plot(summary())`; balance with cobalt (`bal.tab()`, `love.plot()`), which takes `weightit` objects directly. |
| Dependencies and interface | Imports MASS, nnet, survival and geepack (which itself brings in broom, dplyr, tidyr and others); mgcv only for smooth terms. R ≥ 3.2. The exposure is named separately from the right-hand sides of the `numerator` and `denominator` formulas; the result is a list with the weights and the fitted models. Base graphics. | Imports cobalt, ggplot2, cli, rlang, sandwich, generics and arg; several methods need a further package (gbm, SuperLearner, …). R ≥ 4.1. One formula, `treatment ~ covariates`, and a `method`; the result is a `weightit` object with [`summary()`](https://rdrr.io/r/base/summary.html), [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and other methods. |

## 2. How ipw works

An ipw analysis has five steps, of which ipw does the middle three:

1.  **Data.** One row per person for a point treatment
    ([`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)).
    For an exposure that changes over time
    ([`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)),
    long data: one row per person and interval between visits, with the
    person’s `id`, the start and end of the interval (`tstart`,
    `timevar`) and the values measured at that visit. The intervals do
    not need to line up between people.
2.  **Exposure models.** The *denominator* model predicts the exposure
    from the confounders. The optional *numerator* model predicts it
    from nothing (`~ 1`) or from baseline covariates only; it stabilizes
    the weights. In
    [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)
    each model is fitted once, on the rows of all people and all times
    together.
3.  **Probabilities.** For each row, the fitted probability (or density)
    of the exposure the person actually had.
4.  **Weights.** Numerator divided by denominator.
    [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)
    multiplies these ratios over each person’s rows in time order, so
    the weight of a row describes the whole exposure history up to then.
    Truncation at percentiles is optional (`trunc`).
5.  **Outcome model.** You fit the MSM, with the weights, using whatever
    function fits the outcome and the design.

A point treatment, with an MSM fitted by
[`glm()`](https://rdrr.io/r/stats/glm.html):

``` r

library(ipw)
set.seed(1)
d <- data.frame(l = rnorm(500))
d$a <- rbinom(500, 1, plogis(0.8 * d$l))
d$y <- 1 + 2 * d$a + d$l + rnorm(500)

w <- ipwpoint(exposure = a, family = "binomial", link = "logit",
              numerator = ~ 1, denominator = ~ l, data = d)
msm <- glm(y ~ a, data = d, weights = w$ipw.weights)   # your choice of model
coef(msm)
#> (Intercept)           a 
#>   0.9338173   2.1312833
```

An exposure that starts during follow-up, in long data with each
patient’s own visit times (`haartdat`), with a Cox model for the time to
starting HAART and a Cox MSM for death:

``` r

library(survival)
data(haartdat)
w_start <- ipwtm(exposure = haartind, family = "survival",
                 numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                 id = patient, tstart = tstart, timevar = fuptime,
                 type = "first", data = haartdat)
# sex and age are in the numerator, so the MSM adjusts for them
msm_cox <- coxph(Surv(tstart, fuptime, event) ~ haartind + sex + age + cluster(patient),
                 data = haartdat, weights = w_start$ipw.weights)
exp(coef(msm_cox))["haartind"]
#>  haartind 
#> 0.3631632
```

Censoring weights from `ipwtm(type = "cens")` are multiplied by these
weights in the same way. Because the MSM is an ordinary model fitted by
you, anything that model function offers is available: GEE, a survey
design, splines, interactions with baseline covariates, other software.

**Standard errors for your MSM.** Robust (sandwich) standard errors, as
from [`svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html) or
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) with
[`cluster()`](https://rdrr.io/pkg/survival/man/cluster.html), treat the
weights as known. For ATE weights from a correctly specified logistic
model this is usually conservative, but for ATT or ATC weights it can
give standard errors that are too small. The general option is the
bootstrap that re-estimates the weights in each bootstrap sample; for
long data, the cluster bootstrap, which resamples people with all their
rows (section 2 of
[`vignette("standard-errors", package = "ipw")`](https://tranhung93.github.io/ipw/articles/standard-errors.md)).
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
gives M-estimation standard errors that account for the estimated
weights in some settings (logistic exposure models); it is experimental.
For simulation results on all of these, see [ipw, WeightIt and PSweight
side by
side](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.md).

## 3. How WeightIt works

A WeightIt analysis follows the same logic as one step after another,
all within the package:

1.  **Formula and method.** `treatment ~ covariates`, a `method` and an
    `estimand`. For longitudinal treatments,
    [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html)
    takes a list of such formulas, one per time point, on wide data.
2.  **Weights.**
    [`weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html)
    returns a `weightit` object that holds the weights, the treatment
    and the covariates, and, for many methods, what is needed later to
    account for the estimation of the weights.
3.  **Balance check.**
    [`summary()`](https://rdrr.io/r/base/summary.html) describes the
    weights; cobalt’s `bal.tab()` and `love.plot()` check covariate
    balance directly from the object. If balance is poor, change the
    formula or the method and try again, without looking at the outcome.
4.  **Outcome model.**
    [`glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html),
    [`coxph_weightit()`](https://ngreifer.github.io/WeightIt/reference/coxph_weightit.html),
    [`ordinal_weightit()`](https://ngreifer.github.io/WeightIt/reference/ordinal_weightit.html)
    or
    [`multinom_weightit()`](https://ngreifer.github.io/WeightIt/reference/multinom_weightit.html),
    given the `weightit` object; or any other function, given
    `W$weights`.

The point treatment from above:

``` r

W <- WeightIt::weightit(a ~ l, data = d, method = "glm", estimand = "ATE")
cobalt::bal.tab(W, un = TRUE)$Balance[, c("Diff.Un", "Diff.Adj")]
#>              Diff.Un    Diff.Adj
#> prop.score 0.8917765 -0.01111421
#> l          0.8757370 -0.01143797
fit <- WeightIt::glm_weightit(y ~ a, data = d, weightit = W)
coef(fit)
#> (Intercept)           a 
#>   0.9338173   2.1312833
```

A longitudinal treatment at three time points that are the same for
everyone, with WeightIt’s own example data `msmdata` (wide: `A_1`,
`A_2`, `A_3` are the treatments, `X1_k` and `X2_k` the covariates
measured before treatment `k + 1`):

``` r

data("msmdata", package = "WeightIt")
Wm <- WeightIt::weightitMSM(
  list(A_1 ~ X1_0 + X2_0,
       A_2 ~ X1_1 + X2_1 + A_1 + X1_0 + X2_0,
       A_3 ~ X1_2 + X2_2 + A_2 + X1_1 + X2_1 + A_1 + X1_0 + X2_0),
  data = msmdata, method = "glm", stabilize = TRUE)
fit_m <- WeightIt::glm_weightit(Y_B ~ A_1 * A_2 * A_3, data = msmdata,
                                weightit = Wm, family = binomial)
round(coef(fit_m), 2)
#> (Intercept)         A_1         A_2         A_3     A_1:A_2     A_1:A_3 
#>        0.77       -0.34       -0.83       -0.75       -0.13        0.54 
#>     A_2:A_3 A_1:A_2:A_3 
#>        0.65       -0.24
```

[`vignette("longitudinal-treatments", package = "WeightIt")`](https://ngreifer.github.io/WeightIt/articles/longitudinal-treatments.html)
walks through such an analysis, with balance at each time point and
censoring weights.

## 4. Where they meet and where they differ

**Where they give the same weights.** For a binary point treatment with
a logistic model,
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
and `weightit(method = "glm")` fit the same model with
[`glm()`](https://rdrr.io/r/stats/glm.html) and apply the same formulas,
for the ATE (stabilized or not), ATT, ATC and ATO; the package tests
check that the weights agree. For a categorical treatment with a
multinomial model, and an ordered one with an ordinal model, they agree
up to the convergence tolerance of the model fit. For longitudinal data
on a common time grid, a pooled logistic model in
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) with
separate terms for each time point gives the same weights as
[`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html);
this is tested as well. The numbers are in sections
[1](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html#binary-point-treatment)
and
[2](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html#categorical-point-treatment)
of the comparison article.

**Where they really differ.**

- **Weights only, or the whole workflow.** ipw returns weights and
  leaves the MSM to you. WeightIt also checks balance and fits the
  outcome model; you can still use its weights elsewhere.
- **Long or wide data.**
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) takes
  the data in the long form in which follow-up data are usually stored
  and in which a Cox MSM with time-varying exposure is fitted.
  [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html)
  needs one row per person, so long data have to be reshaped first.
- **Individual visit times or a common grid.** In long data each person
  keeps their own visit times. For
  [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html)
  the data have to be put on time points shared by everyone first, which
  means choosing, for each person and time point, which measured value
  stands for it. With visits at scheduled times this is the design; with
  irregular visits it coarsens the data. Section 3 of the comparison
  article shows [what the grid means for such
  data](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html#what-the-grid-means-for-such-data).
- **Cox exposure models.** `ipwtm(family = "survival")` models the time
  to the first switch of treatment, to censoring, or to recurrent
  exposure events, with a Cox model on each row’s own interval. WeightIt
  has no Cox treatment model. How these weights are computed, and why
  each row needs its own interval rather than a grid, is explained in
  [Survival weights and the time
  grid](https://tranhung93.github.io/ipw/articles/survival-weights-time-grid.html#hazards-in-plain-words).
- **One pooled model or one model per time point.**
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) fits
  one model over all rows, so you decide how time enters it (for example
  a Cox baseline hazard or time terms) and it works for any number of
  visits.
  [`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html)
  fits a separate model at each time point, which is flexible at each
  time point but needs enough people at each one, and its formulas grow
  with the history.
- **The range of methods.** WeightIt has many more: balancing methods
  (entropy, energy, optweight, CBPS, …) and machine-learning propensity
  scores (GBM, BART, SuperLearner), and its outcome-model functions. ipw
  sticks to parametric exposure models and smooth terms; for anything
  else you can estimate the probabilities yourself and pass them to
  [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md).

## 5. What ipw can do and WeightIt cannot (directly)

ipw’s own ground is exposures that change over time, in long data. For
point treatments there is little left that ipw can do and WeightIt
cannot. Each case below has a small simulated example. “Cannot” mostly
means “not directly”: the WeightIt workaround is given for each.

### 5.1 Each person has their own visit times

*Example:* patients in a routine-care cohort are seen when they come to
clinic, so the number and timing of visits differ between people.
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) takes
the long data as they are. Here the probability of starting treatment in
an interval depends on its length, which a complementary log-log model
with an [`offset()`](https://rdrr.io/r/stats/offset.html) for the log of
the interval length handles (a constant hazard within each interval):

``` r

set.seed(11)
visits <- do.call(rbind, lapply(1:300, function(i) {
  t <- cumsum(rexp(40, rate = 4))            # about 4 visits a year
  data.frame(id = i, time = c(t[t < 5], 5))  # follow-up ends at 5 years
}))
visits$tstart <- ave(visits$time, visits$id, FUN = function(x) c(0, head(x, -1)))
visits$l <- rnorm(nrow(visits))              # confounder measured at each visit
haz <- 0.3 * exp(0.7 * visits$l)             # hazard of starting treatment
visits$a <- ave(runif(nrow(visits)) < 1 - exp(-haz * (visits$time - visits$tstart)),
                visits$id, FUN = function(x) as.numeric(cumsum(x) > 0))

length(unique(visits$time))                  # distinct visit times
#> [1] 6005
range(table(visits$id))                      # visits per person
#> [1] 11 36

w_visits <- ipwtm(exposure = a, family = "binomial", link = "cloglog",
                  numerator = ~ offset(log(time - tstart)),
                  denominator = ~ l + offset(log(time - tstart)),
                  id = id, tstart = tstart, timevar = time,
                  type = "first", data = visits)
summary(w_visits$ipw.weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.2067  0.7169  0.9298  0.9981  1.1209  3.8268
```

*WeightIt:*
[`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html)
needs one row per person and the same time points for everyone, so these
thousands of visit times would first have to be put on a common grid
(say every three months), choosing which measurement stands for each
grid point. See [what the grid means for such
data](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html#what-the-grid-means-for-such-data).

### 5.2 A Cox model for the time to starting treatment or to censoring

*Example:* in `haartdat`, the time to starting HAART and the time to
dropping out of the study are both modelled with Cox models. The
treatment weights `w_start` come from section 2; the censoring weights
are computed the same way and multiplied by them:

``` r

w_cens <- ipwtm(exposure = dropout, family = "survival",
                numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                id = patient, tstart = tstart, timevar = fuptime,
                type = "cens", data = haartdat)
w_both <- w_start$ipw.weights * w_cens$ipw.weights
msm_both <- coxph(Surv(tstart, fuptime, event) ~ haartind + sex + age + cluster(patient),
                  data = haartdat, weights = w_both)
exp(coef(msm_both))["haartind"]
#>  haartind 
#> 0.3827007
```

*WeightIt:* it has no Cox treatment or censoring model. Its censoring
weights
([`.cens()`](https://ngreifer.github.io/cobalt/reference/cens.html) in
[`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html))
come from a model at each time point. The nearest workaround is discrete
time: split follow-up into short intervals on a common grid and use
logistic models, which approximate the Cox model when the intervals are
short.

### 5.3 One exposure model pooled over many visits

*Example:* 200 people with 40 monthly visits, where few people start
treatment at any one visit. A model at each visit would rest on a
handful of starts; a pooled model fitted to all visits shares
information over time, here with a smooth term for time (fitted with
mgcv):

``` r

set.seed(3)
monthly <- data.frame(id = rep(1:200, each = 40), time = rep(1:40, 200))
monthly$l <- rnorm(nrow(monthly))
p_start <- plogis(-4.5 + 0.02 * monthly$time + 0.8 * monthly$l)
monthly$a <- ave(runif(nrow(monthly)) < p_start, monthly$id,
                 FUN = function(x) as.numeric(cumsum(x) > 0))

# number of people starting treatment at each visit
new_start <- with(monthly, ave(a, id, FUN = function(x) diff(c(0, x))))
table(tapply(new_start, monthly$time, sum))
#> 
#> 0 1 2 3 4 5 6 
#> 4 5 9 9 4 5 4

w_pooled <- ipwtm(exposure = a, family = "binomial", link = "logit",
                  numerator = ~ s(time), denominator = ~ s(time) + l,
                  id = id, timevar = time, type = "first", data = monthly)
summary(w_pooled$ipw.weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.1136  0.9365  0.9896  0.9984  1.0336  7.0145
```

*WeightIt:*
[`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html)
fits one model per time point (40 here), each resting on the few starts
at that visit (none to six in the table above), with formulas that grow
with the treatment history. Workaround: fit the pooled model yourself,
compute the weights by hand (or with
[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md),
section 5.6) and give them to WeightIt’s outcome models through their
`weights` argument.

### 5.4 Exposure events that recur

*Example:* the exposure is an event that can happen again and again (for
example a hospital admission or a course of treatment), recorded at each
person’s own visit times. With `family = "survival"` and `type = "all"`,
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) fits an
Andersen-Gill Cox model for the recurrent exposure events (Graffeo et
al. 2018). The long data from section 5.1 are used:

``` r

set.seed(4)
gap <- visits$time - visits$tstart
visits$ev <- rbinom(nrow(visits), 1, 1 - exp(-0.4 * exp(0.6 * visits$l) * gap))
table(tapply(visits$ev, visits$id, sum) >= 2)   # people with 2 or more events
#> 
#> FALSE  TRUE 
#>   102   198

w_recurrent <- ipwtm(exposure = ev, family = "survival",
                     numerator = ~ 1, denominator = ~ l,
                     id = id, tstart = tstart, timevar = time,
                     type = "all", data = visits)
summary(w_recurrent$ipw.weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> 0.03102 0.70940 0.93107 0.95916 1.06045 5.06925
```

*WeightIt:* a treatment that is switched on and off can be modelled on a
common grid, one time point at a time, but there is no model for
recurrent exposure events in continuous time.

### 5.5 A continuous exposure over time, with a GEE model

*Example:* a dose measured at six visits, with one GEE model for all
visits and an AR(1) working correlation within each person:

``` r

set.seed(5)
doses <- data.frame(id = rep(1:300, each = 6), time = rep(1:6, 300))
doses$l <- rnorm(nrow(doses))
doses$dose <- 10 + doses$l + rnorm(nrow(doses), sd = 2)
w_dose <- ipwtm(exposure = dose, family = "gaussian",
                numerator = ~ 1, denominator = ~ l,
                id = id, timevar = time, type = "all", corstr = "ar1",
                data = doses)
summary(w_dose$ipw.weights)
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#>  0.001868  0.431278  0.722077  0.979117  1.067994 26.150080
```

*WeightIt:* continuous treatments in
[`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html)
get a separate model at each time point, on wide data; there is no GEE
model across time points.

### 5.6 Probabilities estimated elsewhere, multiplied over time

*Example:* you estimated each visit’s probability of the observed
exposure with another model (machine learning, or here a spline model
fitted by hand) and need each person’s cumulative weight on the long
data. For `type = "first"`, the rows after the start get probability 1:

``` r

at_risk <- with(monthly, ave(a, id, FUN = function(x) c(0, head(cumsum(x), -1)) == 0))
fit_den <- glm(a ~ splines::ns(time, 4) * l, family = binomial,
               data = monthly, subset = at_risk == 1)
fit_num <- glm(a ~ splines::ns(time, 4), family = binomial,
               data = monthly, subset = at_risk == 1)
p_obs <- function(fit) {
  p <- predict(fit, newdata = monthly, type = "response")
  ifelse(at_risk == 1, ifelse(monthly$a == 1, p, 1 - p), 1)
}
w_own <- ipwprobtm(den = p_obs(fit_den), num = p_obs(fit_num),
                   id = monthly$id, timevar = monthly$time)
summary(w_own$ipw.weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.1062  0.9320  0.9903  0.9811  1.0300  3.7674
```

*WeightIt:* it takes propensity scores you estimated yourself for a
point treatment (`ps` argument, see
[`?method_ps`](https://ngreifer.github.io/WeightIt/reference/method_ps.html)),
but has no function for multiplying them over the rows of long data;
that takes a few lines of `ave(..., FUN = cumprod)` by hand.

**What is not on this list.** Binary, categorical, ordinal, count and
continuous point treatments with the usual estimands: WeightIt does all
of these, with many methods ipw does not have. Nor is a smaller set of
dependencies: ipw imports fewer packages directly, but geepack brings in
broom, dplyr, tidyr and others, so the full set of packages installed
with ipw is about as large as WeightIt’s.

## 6. What WeightIt can do and ipw cannot

For point treatments WeightIt reaches much further than ipw. Part of the
difference is ipw’s narrower scope by design: ipw estimates weights from
exposure models and leaves the rest to you. Each case below has a small
example with WeightIt; the last line of each says what an ipw user can
do instead. The examples share these data: a binary treatment `a`, a
continuous confounder `l`, a binary `x` and `age`.

``` r

library(WeightIt)
set.seed(6)
p <- data.frame(l = rnorm(500), x = rbinom(500, 1, 0.4),
                age = round(rnorm(500, 50, 10)))
p$a <- rbinom(500, 1, plogis(-0.2 + 0.8 * p$l + 0.4 * p$x + 0.02 * (p$age - 50)))
p$y <- 1 + 2 * p$a + p$l + 0.5 * p$x + rnorm(500)
```

### 6.1 Methods that target balance directly

*Example:* entropy balancing finds the weights closest to uniform that
make the weighted covariate means equal in the two groups, without a
treatment model:

``` r

W_ebal <- weightit(a ~ l + x + age, data = p, method = "ebal", estimand = "ATE")
# standardized mean differences after weighting: zero up to rounding
round(cobalt::col_w_smd(p[c("l", "x", "age")], p$a, weights = W_ebal$weights), 6)
#>     l     x   age 
#> 0e+00 9e-06 0e+00
```

Other such methods: `"cbps"`, `"npcbps"`, `"ipt"`, `"optweight"`,
`"energy"` and `"cfd"`. *ipw:* none; it estimates weights only from
fitted exposure models.

### 6.2 Machine-learning propensity scores

*Example:* generalized boosted models, with the number of trees chosen
to minimize the largest standardized mean difference (needs the gbm
package):

``` r

W_gbm <- weightit(a ~ l + x + age, data = p, method = "gbm",
                  estimand = "ATE", criterion = "smd.max")
summary(W_gbm)$effective.sample.size
#>             Control Treated
#> Unweighted 271.0000 229.000
#> Weighted   245.4459 204.829
```

`"super"` (SuperLearner) and `"bart"` work the same way. *ipw:* fit such
a model yourself and use the predicted probabilities: `num / den` for a
point treatment,
[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md)
for long data (section 5.6).

### 6.3 More flexible models for a continuous treatment

*Example:* a dose whose spread depends on the confounder. A Gaussian
location-scale model (`family = "gaussian_ls"`, new in 2.2.0) models the
variance as well as the mean; the ordinary normal model, as in ipw, has
a constant variance and leaves the dose correlated with `l` after
weighting:

``` r

set.seed(7)
cd <- data.frame(l = rnorm(500))
cd$dose <- 5 + cd$l + rnorm(500, sd = exp(0.5 * cd$l))
W_normal <- weightit(dose ~ l, data = cd, method = "glm")
W_ls <- weightit(dose ~ l, data = cd, method = "glm", family = "gaussian_ls")
# weighted correlation between l and the dose (0 is the aim)
c(normal = cobalt::col_w_corr(cd["l"], cd$dose, weights = W_normal$weights),
  location.scale = cobalt::col_w_corr(cd["l"], cd$dose, weights = W_ls$weights))
#>         normal.l location.scale.l 
#>       -0.7276004        0.1053679
```

Other residual densities (`density`, e.g. a t distribution) and kernel
density estimation are available too. *ipw:* normal (constant variance),
gamma and log-normal models in
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md).

### 6.4 Missing covariate values

*Example:* 60 people have no value of `l`; with `missing = "ind"`,
missing values are replaced and an indicator of missingness is added to
the model:

``` r

pm <- p
pm$l[sample(500, 60)] <- NA
W_missing <- weightit(a ~ l + x + age, data = pm, method = "glm", missing = "ind")
summary(W_missing$weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   1.069   1.464   1.789   1.991   2.256   6.782
```

The tree-based methods handle missing values inside the trees
(`missing = "mia"`). *ipw:* the variables in the models must be
complete; impute them first, or make the indicator yourself.

### 6.5 Sampling or survey weights

*Example:* each person carries a sampling weight `sw`; it enters the
estimation of the weights, the final weights and the outcome model:

``` r

p$sw <- runif(500, 0.5, 2)
W_sw <- weightit(a ~ l + x + age, data = p, method = "glm", s.weights = "sw")
coef(glm_weightit(y ~ a, data = p, weightit = W_sw))
#> (Intercept)           a 
#>    1.073564    2.114853
```

*ipw:*
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
and [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)
have no argument for sampling weights; combine them by hand, and fit the
MSM with a survey design
([`svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html)).

### 6.6 Weights within subgroups

*Example:* the weights estimated separately within each level of `x`
(`by`), so that balance holds within each subgroup:

``` r

W_by <- weightit(a ~ l + age, data = p, method = "ebal", by = ~ x)
sapply(c(x0 = 0, x1 = 1), function(g) round(cobalt::col_w_smd(p[p$x == g, c("l", "age")], p$a[p$x == g],
                                                weights = W_by$weights[p$x == g]), 6))
#>        x0 x1
#> l   1e-06  0
#> age 0e+00  0
```

*ipw:* add interactions with the subgroup variable to the exposure
model, or call
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
on each subgroup and join the weights.

### 6.7 More estimands

*Example:* matching weights (ATM) and the optimal subset (ATOS), which
drops people with extreme propensity scores:

``` r

sapply(c(ATM = "ATM", ATOS = "ATOS"), function(e) {
  W <- weightit(a ~ l + x + age, data = p, method = "glm", estimand = e)
  c(effect = unname(coef(glm_weightit(y ~ a, data = p, weightit = W))["a"]),
    people.kept = sum(W$weights > 0))
})
#>                    ATM       ATOS
#> effect        2.059991   2.113034
#> people.kept 500.000000 495.000000
```

*ipw:* ATE, ATT, ATC and ATO. For a categorical treatment WeightIt also
gives ATC directly; in ipw, use ATT with `focal` set to the control
level.

### 6.8 Outcome models with standard errors

*Example:* a three-level treatment and a binary outcome.
[`glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html)
fits the MSM and, with `vcov = "asympt"`, gives standard errors that
account for the estimation of the weights (M-estimation):

``` r

set.seed(8)
cat_d <- data.frame(l = rnorm(600))
cat_d$m <- factor(sapply(cat_d$l, function(z)
  sample(c("A", "B", "C"), 1, prob = exp(c(0, 0.6 * z, -0.6 * z)))))
cat_d$y <- rbinom(600, 1, plogis(-0.5 + 0.5 * (cat_d$m == "B") + 0.5 * cat_d$l))
W_cat <- weightit(m ~ l, data = cat_d, method = "glm", estimand = "ATE")
fit_cat <- glm_weightit(y ~ m, data = cat_d, weightit = W_cat,
                        family = binomial, vcov = "asympt")
round(summary(fit_cat)$coefficients, 3)
#>             Estimate Std. Error z value Pr(>|z|)
#> (Intercept)   -0.700      0.152  -4.607    0.000
#> mB             0.732      0.257   2.850    0.004
#> mC             0.319      0.219   1.459    0.144
```

[`coxph_weightit()`](https://ngreifer.github.io/WeightIt/reference/coxph_weightit.html),
[`ordinal_weightit()`](https://ngreifer.github.io/WeightIt/reference/ordinal_weightit.html)
and
[`multinom_weightit()`](https://ngreifer.github.io/WeightIt/reference/multinom_weightit.html)
do the same for other outcomes; the bootstrap, the fractional weighted
bootstrap, cluster-robust standard errors and bias-reduced (Firth) fits
are options. *ipw:* by design, ipw fits no outcome model. Fit it
yourself and use the bootstrap or the model’s robust standard error;
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
(experimental) covers binary exposures with logistic models only.

### 6.9 Balance on every covariate

*Example:* cobalt takes a `weightit` object directly and reports balance
on each covariate, before and after weighting:

``` r

W_glm <- weightit(a ~ l + x + age, data = p, method = "glm", estimand = "ATE")
cobalt::bal.tab(W_glm, un = TRUE, thresholds = c(m = 0.1))
#> Balance Measures
#>                Type Diff.Un Diff.Adj    M.Threshold
#> prop.score Distance  0.7207   0.0412 Balanced, <0.1
#> l           Contin.  0.6739   0.0538 Balanced, <0.1
#> x            Binary  0.0626   0.0136 Balanced, <0.1
#> age         Contin.  0.1632   0.0067 Balanced, <0.1
#> 
#> Balance tally for mean differences
#>                    count
#> Balanced, <0.1         4
#> Not Balanced, >0.1     0
#> 
#> Variable with the greatest mean difference
#>  Variable Diff.Adj    M.Threshold
#>         l   0.0538 Balanced, <0.1
#> 
#> Effective sample sizes
#>            Control Treated
#> Unadjusted  271.    229.  
#> Adjusted    246.49  195.36
```

*ipw:* give cobalt the weights as a vector, e.g. for the
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
example in section 2,
`cobalt::bal.tab(a ~ l, data = d, weights = w$ipw.weights, s.d.denom = "pooled")`.
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
(experimental) shows balance on the propensity score, not on each
covariate.

### 6.10 Machine learning at each time point

*Example:* the longitudinal data from section 3 with a boosted model at
each time point, and balance across the time points:

``` r

Wm_gbm <- weightitMSM(
  list(A_1 ~ X1_0 + X2_0,
       A_2 ~ X1_1 + X2_1 + A_1 + X1_0 + X2_0,
       A_3 ~ X1_2 + X2_2 + A_2 + X1_1 + X2_1 + A_1 + X1_0 + X2_0),
  data = msmdata, method = "gbm", criterion = "smd.max", n.trees = 500,
  stabilize = TRUE)
cobalt::bal.tab(Wm_gbm, stats = "m", un = TRUE)$Balance.Across.Times
#>        Times    Type Max.Diff.Un Max.Diff.Adj
#> X1_0 1, 2, 3 Contin.   0.6897435   0.11558953
#> X2_0 1, 2, 3  Binary   0.3252819   0.02916762
#> X1_1    2, 3 Contin.   0.8735693   0.21483277
#> X2_1    2, 3  Binary   0.2993862   0.05050625
#> A_1     2, 3  Binary   0.1267412   0.13499060
#> X1_2       3 Contin.   0.4749454   0.19330044
#> X2_2       3  Binary   0.5944920   0.05468193
#> A_2        3  Binary   0.1620274   0.18860187
```

Machine learning does not guarantee balance: here some covariates still
differ by more than 0.1 after weighting (and `A_1` and `A_2` slightly
more than before), so the balance check is part of the method. CBPS and
IPT can also be used in
[`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html).
*ipw:* [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)
fits parametric models only; estimate the probabilities with any model
and give them to
[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md)
(section 5.6).

### 6.11 Other tools

*Example:* calibrating the propensity scores (Platt scaling) before the
weights are computed:

``` r

W_cal <- calibrate(W_glm, method = "platt")
summary(W_cal$weights)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>   1.158   1.445   1.734   1.991   2.335   5.379
```

WeightIt also balances higher moments, interactions and quantiles of the
covariates (`moments`, `int`, `quantile`), offers subgroup balancing
propensity scores
([`sbps()`](https://ngreifer.github.io/WeightIt/reference/sbps.html))
and trims weights after estimation
([`trim()`](https://ngreifer.github.io/WeightIt/reference/trim.html)).
*ipw:* truncation at percentiles (`trunc`); the rest is not offered.

**What is not on this list.** Binary, categorical and ordinal treatments
with logistic models: there the two packages give the same weights
(section 4).

## 7. Which to use

- **WeightIt** for point treatments when you want machine-learning or
  balancing methods, a wide choice of estimands, balance diagnostics
  through cobalt and outcome models with their standard errors, all in
  one package; for many analyses it is the better choice. Also for
  longitudinal treatments measured at time points that are the same for
  everyone.
- **ipw** for exposures that change over time in long (counting-process)
  data where each person has their own visit times; for Cox models for
  the time to the first switch of treatment or to censoring
  (`ipwtm(family = "survival")`); for exposures that switch back and
  forth or recur (`type = "all"`); and for one exposure model pooled
  over many visits.
- For a binary or categorical point treatment with a logistic model the
  two give the same weights, so the choice there is about the rest of
  the workflow.

Section [4 of the comparison
article](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html#which-to-use)
and the
[README](https://tranhung93.github.io/ipw/index.html#ipw-or-weightit)
give the same advice; section 1 above has the comparison table.

## References

- Greifer N. WeightIt: Weighting for Covariate Balance in Observational
  Studies. R package, <https://ngreifer.github.io/WeightIt/>.
- Graffeo N, Latouche A, Geskus RB, Chevret S (2018). Modeling
  time-varying exposure using inverse probability of treatment weights.
  *Biometrical Journal* 60(2), 323–332.
- Van der Wal WM, Geskus RB (2011). ipw: An R Package for Inverse
  Probability Weighting. *Journal of Statistical Software* 43(13), 1–23.
  <https://doi.org/10.18637/jss.v043.i13>.
