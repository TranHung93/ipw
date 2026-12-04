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
  and fits the outcome model with its own functions (`glm_weightit()`,
  `coxph_weightit()`, …), which also give standard errors. Its weights
  can just as well be passed to any other modelling function.
- **Longitudinal data** are where the two differ most.
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) works
  on long data, one row per person and interval, so each person can have
  their own visit times, and it fits one exposure model pooled over
  time. `weightitMSM()` works on wide data, one row per person, and fits
  one model per time point, so the time points are the same for
  everyone.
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
  times, Cox models for the time to a switch or to censoring, exposures
  that switch back and forth or recur, or an analysis with few
  dependencies.

This article describes ipw 1.4.0 and WeightIt 2.2.0. It explains the
ideas only. The numerical comparison on the same data is in [ipw,
WeightIt and PSweight side by
side](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.md).

## 1. The two packages at a glance

|  | ipw | WeightIt |
|----|----|----|
| Purpose and scope | Inverse probability weights for marginal structural models, and weights that correct for informative censoring. It estimates the weights only. | Weighting for covariate balance in general (point and longitudinal treatments, censoring), plus outcome models and their standard errors. |
| Data layout | [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md): one row per person. [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md): long (counting-process) data, one row per person and interval (`id`, `tstart`, `timevar`), with each person’s own visit times. | One row per person. `weightitMSM()` needs wide data: one column per variable and time point. |
| How weights are estimated | Fitted exposure models: [`glm()`](https://rdrr.io/r/stats/glm.html) (binomial with several links, Poisson, gamma, normal), negative binomial ([`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html)), multinomial ([`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html)), ordinal ([`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html)), Cox models ([`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)) and GEE ([`geepack::geeglm()`](https://rdrr.io/pkg/geepack/man/geeglm.html)) in [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md), smooth terms with [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html). [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md) turns probabilities you estimated yourself into time-varying weights. | `method`: propensity score models (`"glm"`: logistic, multinomial, ordinal and other GLMs; `"gbm"`, `"super"` (SuperLearner), `"bart"`), and methods that target balance (`"cbps"`, `"npcbps"`, `"ebal"` (entropy), `"ipt"`, `"optweight"`, `"energy"`, `"cfd"`); user-defined methods. |
| Treatment types | Binary, categorical, ordinal, count (Poisson, negative binomial), continuous (normal, gamma, log-normal). | Binary, multi-category (an ordered factor gets an ordinal model), continuous. With `method = "glm"`, a continuous treatment has a `family` argument: `"gaussian"`, `"gaussian_ls"` (the variance depends on the covariates), `"poisson"`, `"negbin"` or `"Gamma"` (new in 2.2.0). |
| Longitudinal treatments | [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md): one exposure model fitted on all rows, pooled over time (logistic, Cox, multinomial, ordinal or GEE). `type = "first"`: up to the first switch, after which the weight stays the same; `"cens"`: censoring; `"all"`: every row counts, for exposures that switch back and forth or recur. The weights are multiplied over each person’s rows. | `weightitMSM()`: one model per time point (a list of formulas), with the same time points for everyone; the weights are multiplied over the time points. Only the methods that estimate a propensity score (`"glm"`, `"gbm"`, `"super"`, `"bart"`, `"cbps"`, `"ipt"`) can be used here. |
| Censoring weights | `ipwtm(type = "cens")` with a pooled logistic or a Cox model on the long data. You multiply them by the treatment weights. | `.cens()` on the left-hand side of a formula in `weightit()` or `weightitMSM()`, placed among the treatment models in time order. Censored people get weight 0. |
| Estimands | Binary: ATE, ATT, ATC, ATO through `estimand`; the exposed (1) are always the treated group. Categorical or ordinal: ATE, ATT for the level named in `focal`, and generalized overlap weights (ATO); ATC is not offered, but ATT with `focal` set to the control level gives it. Other families and [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md): ATE only. | Binary: ATE, ATT, ATC, and for some methods ATO, ATM and ATOS. Multi-category: ATE, ATT, ATC, and for some methods ATO and ATM; `focal` names the treated (ATT) or control (ATC) level and is required for multi-category treatments. Continuous treatments: `estimand` is ignored. `weightitMSM()`: ATE only. |
| Stabilization | `numerator`: a formula for the numerator model, `~ 1` or with (baseline) covariates; needed for continuous exposures; not allowed with ATT, ATC or ATO. | `stabilize = TRUE` or a formula (ATE and continuous treatments only). A continuous treatment’s weights already have the marginal density in the numerator. In `weightitMSM()`, `stabilize = TRUE` fits a model saturated in the earlier treatments, and `num.formula` adds covariates. |
| Outcome model | Fitted by you, with any function that accepts weights. | Any function that accepts weights, or WeightIt’s own `glm_weightit()` (and `lm_weightit()`), `coxph_weightit()`, `ordinal_weightit()` and `multinom_weightit()`. Since 2.2.0 these also accept fixed weights through a `weights` argument instead of a `weightit` object. |
| Diagnostics | [`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md): the distribution of the weights, over follow-up time for [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md). [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md) (experimental): overlap, weighted propensity score balance, the distribution and share of the weights, effective sample size, tail of the weights, sensitivity of the estimate to truncation. Covariate balance with cobalt, giving it the weights as a vector. | [`summary()`](https://rdrr.io/r/base/summary.html) (weight ranges, largest weights, effective sample size) and `plot(summary())`; balance with cobalt (`bal.tab()`, `love.plot()`), which takes `weightit` objects directly. |
| Dependencies and interface | Imports MASS, nnet, survival and geepack; mgcv only for smooth terms. R ≥ 3.2. The exposure is named separately from the right-hand sides of the `numerator` and `denominator` formulas; the result is a list with the weights and the fitted models. Base graphics. | Imports cobalt, ggplot2, cli, rlang, sandwich, generics and arg; several methods need a further package (gbm, SuperLearner, …). R ≥ 4.1. One formula, `treatment ~ covariates`, and a `method`; the result is a `weightit` object with [`summary()`](https://rdrr.io/r/base/summary.html), [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and other methods. |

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
rows (section 5 of
[`vignette("ipw")`](https://tranhung93.github.io/ipw/articles/ipw.md)).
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
    `estimand`. For longitudinal treatments, `weightitMSM()` takes a
    list of such formulas, one per time point, on wide data.
2.  **Weights.** `weightit()` returns a `weightit` object that holds the
    weights, the treatment and the covariates, and, for many methods,
    what is needed later to account for the estimation of the weights.
3.  **Balance check.**
    [`summary()`](https://rdrr.io/r/base/summary.html) describes the
    weights; cobalt’s `bal.tab()` and `love.plot()` check covariate
    balance directly from the object. If balance is poor, change the
    formula or the method and try again, without looking at the outcome.
4.  **Outcome model.** `glm_weightit()`, `coxph_weightit()`,
    `ordinal_weightit()` or `multinom_weightit()`, given the `weightit`
    object; or any other function, given `W$weights`.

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
`weightitMSM()`; this is tested as well. The numbers are in sections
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
  `weightitMSM()` needs one row per person, so long data have to be
  reshaped first.
- **Individual visit times or a common grid.** In long data each person
  keeps their own visit times. For `weightitMSM()` the data have to be
  put on time points shared by everyone first, which means choosing, for
  each person and time point, which measured value stands for it. With
  visits at scheduled times this is the design; with irregular visits it
  coarsens the data. Section 3 of the comparison article shows [what the
  grid means for such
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
  visits. `weightitMSM()` fits a separate model at each time point,
  which is flexible at each time point but needs enough people at each
  one, and its formulas grow with the history.
- **The range of methods.** WeightIt has many more: balancing methods
  (entropy, energy, optweight, CBPS, …) and machine-learning propensity
  scores (GBM, BART, SuperLearner), and its outcome-model functions. ipw
  sticks to parametric exposure models and smooth terms; for anything
  else you can estimate the probabilities yourself and pass them to
  [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md).

## 5. Which to use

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
  forth or recur (`type = "all"`); and for analyses with few
  dependencies.
- For a binary or categorical point treatment with a logistic model the
  two give the same weights, so the choice there is about the rest of
  the workflow.

Section [4 of the comparison
article](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html#which-to-use)
and the
[README](https://tranhung93.github.io/ipw/index.html#ipw-or-weightit)
give the same advice, the README with a comparison table.

## References

- Greifer N. WeightIt: Weighting for Covariate Balance in Observational
  Studies. R package, <https://ngreifer.github.io/WeightIt/>.
- Van der Wal WM, Geskus RB (2011). ipw: An R Package for Inverse
  Probability Weighting. *Journal of Statistical Software* 43(13), 1–23.
  <https://doi.org/10.18637/jss.v043.i13>.
