# Methods behind the new features: formulas, code and rationale

Each new way of estimating weights added since ipw 1.3.2 comes down to
the same step: estimate the probability, or density, of the exposure
each person actually received, then take a ratio. This article gives,
for each new feature, the formula, the code in the package and why that
approach was chosen. Section 6 covers recurrent exposure events (Graffeo
et al. 2018), section 7
[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md),
which turns probabilities you estimated yourself into time-varying
weights, section 8 the standard errors of
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
(experimental), and section 9 the diagnostic plots of
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
(experimental). How to use the features is shown in [Get
started](https://tranhung93.github.io/ipw/articles/ipw.md) and the
guides it links to; whether they recover known effects is checked in the
[simulation
study](https://tranhung93.github.io/ipw/articles/simulations.md).

## Notation and the shared formula

Every family only has to supply *f*, the probability or density of the
observed exposure; the weight formula itself is the same for all of
them.

- *A*: the exposure each person received; *L*: confounders in the
  denominator model; *V*: covariates in the numerator model (often
  none).
- *f*(*a* \| ·): the probability of *a* for a discrete exposure, the
  density of *a* for a continuous one.

Point treatment, stabilized and unstabilized:

``` math
SW_i = \frac{f(A_i \mid V_i)}{f(A_i \mid L_i)}, \qquad W_i = \frac{1}{f(A_i \mid L_i)}
```

Time-varying, for subject *i* at time *t*, with $`\bar{A}`$ and
$`\bar{L}`$ the history up to that interval:

``` math
SW_i(t) = \prod_{k \le t} \frac{f(A_{ik} \mid \bar{A}_{i,k-1}, V_i)}{f(A_{ik} \mid \bar{A}_{i,k-1}, \bar{L}_{ik})}
```

In
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md),
each family’s branch returns `dens` for the numerator and denominator
models, and one line forms the weight:

``` r

ipw_weights <- num$dens / den$dens   # num$dens = 1 when numerator = NULL
```

## 1. `estimand`: ATT, ATC and overlap weights for a binomial point treatment

The `estimand` argument changes which population the weights standardise
to, using the same fitted propensity score *e*(*L*) = P(*A* = 1 \| *L*)
from the denominator model.

**Formula.**

``` math
\text{ATE: } w = \frac{A}{e} + \frac{1-A}{1-e} \qquad \text{ATT: } w = A + (1-A)\frac{e}{1-e} \qquad \text{ATC: } w = A\frac{1-e}{e} + (1-A) \qquad \text{ATO: } w = A(1-e) + (1-A)\,e
```

**Code.**

``` r

ipw_weights <- switch(estimand,
  ATE = num$dens / den$dens,
  ATT = ifelse(exp_vec == 1, 1, den$p / (1 - den$p)),
  ATC = ifelse(exp_vec == 1, (1 - den$p) / den$p, 1),
  ATO = ifelse(exp_vec == 1, 1 - den$p, den$p)
)
```

`den$p` is the fitted P(*A* = 1 \| *L*) kept from the binomial
denominator model; `"ATT"`, `"ATC"` and `"ATO"` require
`numerator = NULL`.

**Why this approach.** Each estimand answers a different clinical
question; the formulas only change who gets how much weight.

- **ATE (default):** “What would happen if everyone were treated,
  compared with no one?” Each person is weighted to stand for the whole
  study population.
- **ATT:** “Did the treatment help the people who actually received it?”
  Treated people keep weight 1; untreated people are reweighted to look
  like the treated group. Useful when treatment is only realistic for
  some patients.
- **ATC:** “What would the treatment have done for the people who did
  not receive it?” The mirror image of the ATT: untreated people keep
  weight 1 and treated people are reweighted to look like the untreated
  group. Useful when the question is whether to extend a treatment to
  those not yet receiving it.
- **ATO (overlap):** “What is the effect in patients for whom doctors
  could have gone either way?” Every weight lies between 0 and 1, so no
  single person can dominate. This helps when some patients are almost
  always or almost never treated: there, ATE weights become huge and
  need truncation. With a logistic model, overlap weights also make the
  average of every covariate in the model exactly equal between the
  groups.
- **Why no numerator:** ATT, ATC and overlap weights are not a ratio of
  two probabilities, so stabilizing them has no meaning. ipw gives an
  error instead of silently ignoring a numerator.
- **Which to use:** choose by the clinical question first. If ATE
  weights are extreme, consider ATO, and state clearly which patients
  the result describes.

**Caveat.** The overlap population is defined by the propensity score
itself, so results describe that population, not a pre-specified one;
this should be stated when reporting ATO estimates.

### ATT and overlap weights for multinomial and ordinal exposures

For an exposure with levels $`k = 1, \dots, K`$, let $`P_i(k)`$ be the
fitted probability of level $`k`$ for person *i* (from
[`nnet::multinom`](https://rdrr.io/pkg/nnet/man/multinom.html) or
[`MASS::polr`](https://rdrr.io/pkg/MASS/man/polr.html)) and $`A_i`$ the
observed level.

**Formula.** With a focal level $`f`$ (argument `focal`), and for
generalized overlap weights (Li & Li 2019):

``` math
\text{ATT: } w_i = \frac{P_i(f)}{P_i(A_i)} \qquad
\text{ATO: } w_i = \frac{1 / P_i(A_i)}{\sum_{k=1}^{K} 1 / P_i(k)}
```

People at the focal level get ATT weight 1. With $`K = 2`$,
$`P_i(2) = e`$ and $`f = 2`$ these are the binomial formulas above: ATT
gives $`e/(1-e)`$ to the others, and ATO gives
$`(1/e) / (1/e + 1/(1-e)) = 1 - e`$ to level 2 and $`e`$ to level 1.

**Code.** The full matrix of fitted probabilities is built by the
internal helper `.prob_matrix()` (also used for the probability of the
observed level):

``` r

ipw_weights <- switch(estimand,
  ATT = ifelse(as.character(exp_vec) == focal, 1, den$pmat[, focal] / den$dens),
  ATO = (1 / den$dens) / rowSums(1 / den$pmat)
)
```

**Why this approach.** The ATT for a categorical exposure compares every
level with what would have happened to the people at the focal level, so
the weights reweight each other level to resemble the focal group. The
generalized overlap weights target the people with substantial
probability of every level; like binomial overlap weights they are
bounded, here by 1. `"ATC"` is not offered for categorical exposures:
with more than two levels there is no single control group, and the
effect in the controls is the ATT with `focal` set to the control level.

## 2. Skewed continuous exposures: `"gamma"` and `"lognormal"`

For a positive, right-skewed exposure (dose, duration, a biomarker), *f*
is a gamma or log-normal density instead of a normal one.

**Formula.** Gamma with log link, mean μ_(i) = exp(*L*_(i)ᵀβ) and shape
*k* = 1/φ, where φ is the dispersion estimated by the GLM:

``` math
f(a \mid L) = \frac{(k/\mu)^{k}}{\Gamma(k)}\, a^{k-1} e^{-k a / \mu}
```

Log-normal: a normal linear model for log *A* with mean μ_(i) =
*L*_(i)ᵀβ and standard deviation σ:

``` math
f(a \mid L) = \frac{1}{a \sigma \sqrt{2\pi}} \exp\!\left(-\frac{(\log a - \mu)^2}{2\sigma^2}\right)
```

The factor 1/*a* is the same in numerator and denominator, so the
stabilized log-normal weight equals the gaussian weight computed on log
*A*.

**Code.**

``` r

# gamma
mod   <- do.call(stats::glm, c(base, list(family = stats::Gamma(link = "log")), dots))
shape <- 1 / summary(mod)$dispersion
mu    <- as.numeric(stats::predict(mod, type = "response"))
dens  <- stats::dgamma(exp_vec, shape = shape, rate = shape / mu)

# lognormal: the model formula is log(exposure) ~ ...
mod  <- do.call(stats::glm, c(base, list(family = stats::gaussian()), dots))
dens <- stats::dlnorm(exp_vec, meanlog = as.numeric(stats::predict(mod)),
                      sdlog = stats::sd(stats::residuals(mod)))
```

The exposure must be positive, and a numerator model is required.

**Why this approach.**

- **The problem:** doses, durations and many lab values are always
  positive and have a long right tail: most values are small, a few are
  very large. The normal model is symmetric and allows negative values,
  so it fits the tails badly, and the tails are where the weights are
  largest.
- **Gamma:** suits exposures whose spread grows with their size, for
  example a duration that varies by about 20% whatever its typical
  length. Common for durations, doses and costs.
- **Log-normal:** suits exposures that look bell-shaped after taking the
  log, such as viral load and many biomarkers. In practice it is the
  gaussian model applied to log(exposure).
- **Which to use:** draw a histogram of log(exposure). If it looks
  bell-shaped, use log-normal; otherwise try gamma. You can also compare
  the AIC of the two denominator models.
- **Why the numerator is required:** for a continuous exposure, *f* is a
  density, not a probability. Its size depends on the units (mg or g),
  so 1/*f* has no fixed meaning and can be huge. Dividing by a numerator
  density, as already required for gaussian, cancels the units and keeps
  the weights around 1.

**Implementation notes.** The gamma shape uses the moment (Pearson)
estimate of φ from
[`summary.glm()`](https://rdrr.io/r/stats/summary.glm.html), not maximum
likelihood
([`MASS::gamma.shape()`](https://rdrr.io/pkg/MASS/man/gamma.shape.glm.html)
would be the alternative). The log-normal σ uses
[`sd()`](https://rdrr.io/r/stats/sd.html) of the residuals (divisor *n*
− 1, not *n* − *p*), to match the existing gaussian family.

**Caveat.** In the simulation study a small bias (4–6%) remained with
the correct family. Weights computed from the true densities had the
same bias, so it is a property of weighting with a skewed exposure in
finite samples, and it shrinks slowly as the sample grows.

## 3. Count exposures: `"poisson"` and `"negbin"`

For a count exposure (number of doses, visits), *f* is the probability
mass of the observed count, from a log-linear model for its mean.

**Formula.** Both models have a log link, μ_(i) = exp(*L*_(i)ᵀβ).
Poisson, then negative binomial with dispersion parameter θ (variance
μ + μ²/θ):

``` math
f(a \mid L) = \frac{e^{-\mu} \mu^{a}}{a!}
```

``` math
f(a \mid L) = \frac{\Gamma(a + \theta)}{\Gamma(\theta)\, a!} \left(\frac{\theta}{\theta + \mu}\right)^{\theta} \left(\frac{\mu}{\theta + \mu}\right)^{a}
```

**Code.**

``` r

# poisson
mod  <- .fit_glm_or_gam(c(base, list(family = stats::poisson()), dots))
dens <- stats::dpois(exp_vec, lambda = as.numeric(stats::predict(mod, type = "response")))

# negbin: theta estimated by glm.nb, separately for numerator and denominator
mod  <- do.call(MASS::glm.nb, c(base, dots))
dens <- stats::dnbinom(exp_vec, size = mod$theta,
                       mu = as.numeric(stats::predict(mod, type = "response")))
```

The exposure must be a non-negative integer.

**Why this approach.**

- **The problem:** a count (number of doses: 0, 1, 2, …) is neither
  yes/no nor a smooth measurement. A normal model allows impossible
  values such as −1.3 doses and gives poor probabilities for large
  counts, which is exactly where weights become large.
- **Poisson:** the standard model for counts. It assumes the spread of
  the counts equals their average.
- **Negative binomial:** real counts often vary more than that: many
  patients get no doses and a few get very many. A Poisson model then
  gives too small a chance to these unusual counts, and so too large a
  weight. The negative binomial adds one parameter for the extra spread.
- **Which to use:** start with Poisson; if the variance of the exposure
  is clearly larger than its mean, use the negative binomial. In the
  simulation study, the negative binomial also worked for Poisson counts
  (bias 3.0%), while Poisson weights for overdispersed counts were badly
  biased.
- **Why the numerator is optional:** for counts, *f* is a true
  probability between 0 and 1, as for a yes/no exposure, so unstabilized
  weights 1/*f* still make sense.

**Caveat.** Zero-inflated or truncated counts are not covered.

## 4. Smooth terms with mgcv

When a formula contains `s()`, `te()`, `ti()` or `t2()`, the exposure
model is fitted as a generalized additive model, so a confounder’s
effect can be nonlinear without hand-built splines.

**Formula.** With link *g* and smooth functions *f_(j)* represented by
penalized regression splines:

``` math
g\big(E[A \mid L]\big) = \beta_0 + \sum_j f_j(L_j) + L_{\text{lin}}^\top \gamma
```

Each *f_(j)* is fitted by minimising the penalized deviance below; λ_(j)
sets its smoothness and is estimated by mgcv (default
`method = "GCV.Cp"`; `method = "REML"` can be passed through `...`).

``` math
D(\beta) + \sum_j \lambda_j \int f_j''(x)^2 \, dx
```

The weights then follow the notation section, with *f* taken from the
GAM’s fitted values.

**Code.** One helper chooses [`glm()`](https://rdrr.io/r/stats/glm.html)
or [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), and gives the
formula an environment in which `s()` and the others are mgcv’s, so
users need not attach mgcv:

``` r

.fit_glm_or_gam <- function(args) {
  if (.uses_smooths(args$formula)) {
    .require_mgcv()
    args$formula <- .gam_formula(args$formula)
    args$na.action <- NULL
    do.call(mgcv::gam, args)
  } else {
    do.call(stats::glm, args)
  }
}
```

**Why this approach.**

- **The problem:** a regression assumes each confounder has a
  straight-line effect (on the logit scale for a yes/no exposure). That
  is often wrong: the chance of starting treatment may rise steeply at
  low CD4 counts and then level off. A straight line then gives the
  wrong probabilities, and some confounding remains in the weighted
  analysis.
- **The old fix:** add splines or polynomials by hand. That means
  choosing knots or degrees, and it is easy to make the curve too stiff
  or too wiggly.
- **What a GAM does:** writing `s(cd4)` lets the data decide the shape
  of the curve, while a penalty keeps it smooth so it does not follow
  random noise.
- **Why mgcv:** it is the standard, well-tested R package for GAMs and
  is shipped with R as a recommended package, so most users already have
  it.
- **Why only some families:** for binomial, gaussian and Poisson, a GAM
  is a direct replacement for the GLM already used. Multinomial,
  ordinal, gamma and negative binomial would need different fitting
  code, so they are left for later.
- **Tip:** use `s()` for continuous confounders where a curved effect is
  plausible, and look at `plot(result$den.mod)` to see the fitted
  curves.

**Implementation note.** For gaussian exposures, the GAM uses σ =
`sqrt(sig2)` (residual sum of squares over *n* minus the effective
degrees of freedom), while the GLM path keeps `sd(residuals)` from
earlier versions, so the two are not on exactly the same footing.

## 5. `ipwtm()`: type “all” for multinomial and ordinal exposures

Every interval now contributes the probability of the observed category,
so the weight follows exposures that move between categories in both
directions.

**Formula.** With categories 1, …, *J*, the multinomial model is a
baseline-category logit; the ordinal model a cumulative link model with
link *g* (logit, probit, cauchit or cloglog):

``` math
P(A_{ik} = j \mid L_{ik}) = \frac{\exp(L_{ik}^\top \beta_j)}{\sum_{m=1}^{J} \exp(L_{ik}^\top \beta_m)}, \quad \beta_1 = 0
```

``` math
P(A_{ik} \le j \mid L_{ik}) = g^{-1}(\zeta_j - L_{ik}^\top \beta)
```

The weight is the time-varying product in the notation section, with
*f*(*A_(ik)* \| ·) the fitted probability of the category observed in
interval *k*.

**Code.** With `type = "all"` every row is selected (`selvar = 1`), so
the existing categorical engine fits
[`nnet::multinom()`](https://rdrr.io/pkg/nnet/man/multinom.html) or
[`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) on all rows:

``` r

p_vec[active] <- .prob_of_observed(stats::predict(mod, type = "probs"),
                                   data[[exp_col]][active], mod$lev)
weights <- unsplit(lapply(split(p_ratio, data[[id_col]]), cumprod), data[[id_col]])
```

**Why this approach.**

- **The problem:** some exposures change more than once. A patient’s
  adherence can be high, then low, then high again. With
  `type = "first"`, ipw stops following a person after their first
  change, so the later changes are ignored.
- **What it does:** every visit counts. At each visit the model asks:
  given this person’s history, how likely was the category they actually
  had? These chances are multiplied over time to give the weight.
- **Why this way:** it is the method ipw already uses for yes/no
  exposures with `type = "all"`, extended to more than two categories.
  The multinomial and ordinal models were already in the package, so
  little new code was needed.
- **Which model to use:** multinomial when the categories have no order
  (drug A, B or C); ordinal when they do (low, medium, high). The
  ordinal model uses one effect per covariate instead of one per
  category, so it needs less data.

**Caveat.** The models are pooled over time, so the user must put past
exposure (for example the previous category) and time in the formulas;
the function does not add them.

## 6. `ipwtm()`: type “all” for recurrent exposure events (survival)

Exposure events can now happen more than once per person, for example
repeated prescriptions or hospital admissions. This follows Graffeo,
Latouche, Geskus and Chevret (2018).

**Formula.** An Andersen–Gill Cox model for the exposure events is
fitted on all rows, with baseline cumulative hazard Λ₀(*t*). Row *k* of
person *i* covers the interval (*s_(ik)*, *t_(ik)*\] and has covariates
*L_(ik)*:

``` math
P(A_{ik} = 0 \mid L_{ik}) = \exp\big\{-\big[\Lambda_0(t_{ik}) - \Lambda_0(s_{ik})\big]\, e^{\beta^\top L_{ik}}\big\}
```

``` math
P(A_{ik} = 1 \mid L_{ik}) = 1 - P(A_{ik} = 0 \mid L_{ik})
```

The weight is the time-varying product in the notation section, with
*f*(*A_(ik)* \| ·) the probability of the status observed in row *k*
(event or no event).

**Code.** The model is `coxph(Surv(tstart, timevar, exposure) ~ ...)` on
all rows; each row’s probability uses the baseline hazard over that
row’s own interval:

``` r

bh <- survival::basehaz(mod, centered = TRUE)
d_cum_haz <- cum_haz_at(data[[time_col]]) - cum_haz_at(data[[start_col]])
h <- d_cum_haz * stats::predict(mod, type = "risk", centered = TRUE)
ifelse(data[[exp_col]] == 1, 1 - exp(-h), exp(-h))
```

**Why this approach.**

- **The problem:** with `type = "first"`, ipw stops following a person
  after their first exposure event, so later prescriptions or admissions
  are ignored.
- **What it does:** every row counts. For each interval the model asks:
  given this person’s covariates, how likely was an event (or no event)
  in this interval? These chances are multiplied over time to give the
  weight.
- **Why the Andersen–Gill model:** it is the standard Cox model for
  recurrent events and is already in the survival package, so ipw adds
  only the step from hazard to probability.
- **Why each row’s own interval:** in start-stop data cut at events,
  rows have different lengths for different people. Using Λ₀(*t_(ik)*) −
  Λ₀(*s_(ik)*) gives each row the hazard over exactly the time it
  covers, instead of assuming a shared grid of visits.
- **Simulation check:** the Cox coefficients were unbiased, the
  estimated weights were within 7–9% of the true weights, and the effect
  of the number of events was recovered with 0.8% bias, against 21% for
  regression adjustment and 79% unweighted ([simulation
  study](https://tranhung93.github.io/ipw/articles/simulations.md),
  scenarios 6a–6c).

**Caveat.** For an interval that ends in an event, the method uses the
probability of an event at some time during the interval, which is an
approximation (Graffeo et al. 2018). The model assumes events are
independent given the covariates, so the number of earlier events should
be in the formula when it affects the hazard.

## 7. `ipwprobtm()`: time-varying weights from user-supplied probabilities

[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md)
separates the weight arithmetic from the modelling: the user brings *f*
from any model, and ipw multiplies the ratios over time within each
subject and truncates the weights. It is the last step of
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) without
the model fitting.

**Formula.** With `den` = *f*(*A_(ik)* \| ·) and `num` = *f*(*A_(ik)* \|
·) from the numerator model, per row (`num` = 1 when not given), the
weight is the cumulative product within each subject, ordered by time,
as in the notation section:

``` math
W_i(t) = \prod_{k \le t} \frac{num_{ik}}{den_{ik}}
```

**Code.**

``` r

ratio <- num / den
ord <- order(id, timevar)
cum <- unsplit(lapply(split(ratio[ord], id[ord]), cumprod), id[ord])
weights <- numeric(n)
weights[ord] <- cum        # back to the user's row order
```

It checks that `den` and `num` are positive and finite, that lengths
match, and that each id–time pair occurs once; `id` and `timevar` are
required.

**Why this approach.**

- **The problem:** ipw only fits regression models. Many analysts now
  estimate the chance of treatment with machine learning (random
  forests, boosting, SuperLearner), which can pick up complex patterns a
  regression misses. Until now they had to compute the weights by hand.
- **What it does:** you give, for each row, the probability of the
  treatment the person actually received. ipw does the rest: divides
  numerator by denominator, multiplies over time within each person, and
  truncates if asked.
- **Why this way:** building every learner into ipw would add many
  dependencies and break whenever those packages change. Accepting
  probabilities works with any method, now and in future, and keeps ipw
  small.
- **Why time-varying only:** for a point treatment the weight is simply
  `num / den`, one line of R, so a function adds nothing. For
  time-varying data the ratios must be multiplied within each person, in
  time order, and returned in the original row order; that is where
  mistakes happen.
- **Why it asks for `timevar`:** time-varying weights must be multiplied
  in time order. Asking for the time, instead of trusting the row order,
  avoids wrong weights when the data are not sorted.
- **When to use:** when you fitted the treatment model yourself, or want
  to compare several models on the same data.

**Caveats.** Flexible models can give probabilities near 0 or 1 and so
extreme weights; truncation (`trunc`) and cross-fitting help. The user
is responsible for setting probabilities to 1 after the first switch for
`type = "first"` or `"cens"`. Standard errors that ignore the estimation
of the probabilities are only approximate.

## 8. `ipwvcov()`: standard errors that account for the estimated weights

[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
(experimental) gives the variance of the coefficients of a marginal
structural model fitted with [`lm()`](https://rdrr.io/r/stats/lm.html),
[`glm()`](https://rdrr.io/r/stats/glm.html) or
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) and weights
from `ipwpoint(family = "binomial")`, with the estimation of the weights
taken into account (M-estimation: Lunceford & Davidian 2004; Stefanski &
Boos 2002).

**Formula.** Stack the parameters $`\theta = (\beta, \alpha, \gamma)`$
of the MSM, the denominator model and the (optional) numerator model.
For person *i*, with MSM design row $`X_i`$, mean $`\mu_i`$, variance
function $`V`$, and exposure-model design rows $`Z_i`$ (denominator,
fitted $`p_i`$) and $`Z^{num}_i`$ (numerator, fitted $`q_i`$):

``` math
\psi_i(\theta) = \begin{pmatrix}
U_i \\ S_i \\ R_i
\end{pmatrix} = \begin{pmatrix}
w_i X_i (y_i - \mu_i)\, \frac{d\mu_i/d\eta_i}{V(\mu_i)} \\
Z_i (a_i - p_i)\, \frac{dp_i/d\eta_i}{p_i(1-p_i)} \\
Z^{num}_i (a_i - q_i)\, \frac{dq_i/d\eta_i}{q_i(1-q_i)}
\end{pmatrix}
```

Because $`U_i`$ is proportional to $`w_i`$,
$`\partial U_i / \partial \alpha =
U_i d_i^T`$ with
$`d_i = \partial \log w_i / \partial \alpha = g(a_i, p_i)\,
(dp_i/d\eta_i)\, Z_i`$, where

| estimand | $`g(1, p)`$     | $`g(0, p)`$    |
|----------|-----------------|----------------|
| ATE      | $`-1/p`$        | $`1/(1-p)`$    |
| ATT      | $`0`$           | $`1/(p(1-p))`$ |
| ATC      | $`-1/(p(1-p))`$ | $`0`$          |
| ATO      | $`-1/(1-p)`$    | $`1/p`$        |

and, for stabilized ATE weights,
$`e_i = \partial \log w_i / \partial \gamma
= (a_i/q_i - (1-a_i)/(1-q_i))\, (dq_i/d\eta_i)\, Z^{num}_i`$. The bread
$`A = -\sum_i \partial \psi_i / \partial \theta`$ is block
upper-triangular:

``` math
A = \begin{pmatrix}
\sum_i w_i \frac{(d\mu_i/d\eta_i)^2}{V(\mu_i)} X_i X_i^T & -\sum_i U_i d_i^T & -\sum_i U_i e_i^T \\
0 & \sum_i \frac{(dp_i/d\eta_i)^2}{p_i(1-p_i)} Z_i Z_i^T & 0 \\
0 & 0 & \sum_i \frac{(dq_i/d\eta_i)^2}{q_i(1-q_i)} Z^{num}_i Z^{num\,T}_i
\end{pmatrix}
```

the meat is $`B = \sum_i \psi_i \psi_i^T`$, and the variance is
$`A^{-1} B A^{-T}`$;
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
returns its $`\beta`$ block.

**Code.** Each block is a cross-product computed in base R; for example,
for the denominator model and the $`\beta`$-$`\alpha`$ block:

``` r

g <- switch(estimand,
  ATE = ifelse(a == 1, -1 / p, 1 / (1 - p)),
  ATT = ifelse(a == 1, 0, 1 / (p * (1 - p))),
  ATC = ifelse(a == 1, -1 / (p * (1 - p)), 0),
  ATO = ifelse(a == 1, -1 / (1 - p), 1 / p))
D <- den$Z * (g * den$dp)          # rows d_i
A[beta, alpha] <- -crossprod(U, D)
V <- solve(A) %*% crossprod(Psi) %*% t(solve(A))
```

**Why this approach.** Robust standard errors of the weighted MSM treat
the weights as known. Estimating the weights usually *reduces* the
variance of an ATE estimate, so these standard errors are conservative
for the ATE, but for the ATT, ATC and ATO they can be too small. The
stacked estimating equations account for this exactly (asymptotically)
and need no resampling. The blocks of the exposure models use expected
(Fisher) information. For canonical links (logit) this equals the
observed information, so the sandwich is exact; for other links the two
are only asymptotically equivalent, and in the tests a probit or cloglog
exposure model gave standard errors up to 2% away from the exact
(numerical-Jacobian) sandwich.
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
therefore requires logistic exposure models. For the marginal structural
model any [`glm()`](https://rdrr.io/r/stats/glm.html) family and link is
accepted, and its block is the observed information,

``` math
A_{\beta\beta} = \sum_i w_i X_i X_i^T \Big[\frac{\mu'(\eta_i)^2}{V(\mu_i)} -
(y_i - \mu_i)\, c'(\eta_i)\Big], \qquad c(\eta) = \frac{\mu'(\eta)}{V(\mu(\eta))},
```

so the sandwich is exact for any link, also when the MSM is
misspecified, which is when a sandwich is needed. For a canonical link
$`c`$ is constant and the second term is zero. For the common
non-canonical links (log, probit and cloglog for `binomial`, log for
`gaussian` and `Gamma`, identity for `poisson`) $`c'`$ is written out;
for other links it is a central difference in $`\eta`$. (ipw 1.4.0
development versions before December 2026 used the expected information
here too. With a log-link Gaussian MSM `y ~ a + v` whose true mean
depends on $`v^2`$, that gave a mean standard error for `v` about half
the empirical standard deviation.) Dispersion parameters cancel. No
small-sample correction is applied. The package tests compare the result
with a numerical Jacobian of the stacked equations and with
`glm_weightit(vcov = "asympt")` from the WeightIt package.

**Cox marginal structural models.** For
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) with
right-censored data, one row per person, the estimating equation for
$`\beta`$ is the weighted partial likelihood score (Binder 1992; Lin &
Wei 1989), with the Breslow form for tied event times. With $`\delta_i`$
the event indicator, $`Y_j(t)`$ the at-risk indicator,
$`S_0(t) = \sum_j w_j Y_j(t)
e^{\beta^T X_j}`$, $`S_1(t) = \sum_j w_j Y_j(t) e^{\beta^T X_j} X_j`$
and $`\bar X(t) = S_1(t) / S_0(t)`$, person $`i`$’s contribution is

``` math
U_i = w_i \Big[ \delta_i \big(X_i - \bar X(t_i)\big) - \sum_k \frac{\delta_k w_k
Y_i(t_k)\, e^{\beta^T X_i} \big(X_i - \bar X(t_k)\big)}{S_0(t_k)} \Big]
= w_i\, r_i ,
```

where $`r_i`$, the score residual, is what
`residuals(msm, type = "score")` returns (without the weight). The bread
for $`\beta`$ is the weighted information
$`\sum_k \delta_k w_k \big[S_2(t_k)/S_0(t_k) - \bar X(t_k) \bar
X(t_k)^T\big]`$, the inverse of `msm$naive.var`.

The weights appear in each person’s own term *and* in the risk-set sums
$`S_0`$, $`S_1`$, so it is not obvious that the cross block keeps the
glm form. It does. The total score is
$`\sum_k \delta_k w_k (X_k - \bar X(t_k))`$, and its derivative with
respect to one weight $`w_j`$ is

``` math
\frac{\partial}{\partial w_j} \sum_i U_i = \delta_j \big(X_j - \bar X(t_j)\big) -
\sum_k \delta_k w_k \frac{Y_j(t_k)\, e^{\beta^T X_j} \big(X_j - \bar X(t_k)\big)}{S_0(t_k)} = r_j ,
```

because $`\partial \bar X(t_k) / \partial w_j = Y_j(t_k) e^{\beta^T X_j}
(X_j - \bar X(t_k)) / S_0(t_k)`$. Hence $`\partial \sum_i U_i / \partial
\alpha = \sum_j r_j\, \partial w_j / \partial \alpha^T = \sum_j U_j d_j^T`$,
the same expression as for [`glm()`](https://rdrr.io/r/stats/glm.html),
and [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
computes it analytically. The tests compare the whole variance with
central finite differences of the stacked equations, with risk sets
computed by brute force; they agree to about $`10^{-7}`$. Without the
exposure-model blocks the sandwich is
$`I^{-1} \sum_i U_i U_i^T I^{-1}`$, which is exactly
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)’s robust
variance (`msm$var`): the standard error that treats the weights as
known.

With tied event times, Efron’s approximation changes the score and the
information in a way that ipw does not reproduce, so
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
requires `ties = "breslow"` when event times are tied. Without tied
event times all tie methods give the same partial likelihood, and any
`ties` is accepted.

From WeightIt 2.2.0 on, `WeightIt::coxph_weightit(vcov = "asympt")`
agrees with
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) for
ATE, ATT, ATC and overlap weights. Earlier WeightIt versions gave
slightly different Cox standard errors (larger for ATT and ATC weights)
because of a bug, fixed in 2.2.0, in how the risk sets depend on the
weights (see WeightIt’s NEWS).

**Time-varying weights from
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md).** For
`family = "binomial"` with logistic models, each model (denominator,
numerator; treatment, censoring) is a parameter block, and the person,
not the row, is the unit of independence. For row $`r`$ of person $`p`$,
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) defines
the weight as a product over that person’s rows $`s \le r`$ in time
order,

``` math
w_r = \prod_{s \le r} \frac{f^{num}_s}{f^{den}_s}, \qquad
f_s = \begin{cases}
P(A_s = a_s) & \text{type "first" or "all", rows used by the model}\\
1 - p_s & \text{type "cens", rows used by the model (the censoring row included)}\\
1 & \text{rows after the first switch ("first", "cens")},
\end{cases}
```

where the rows used by the model are those with `selvar = 1` (all rows
for `type = "all"`). With logistic models,
$`\partial \log f_s / \partial \alpha =
(a_s - p_s) Z_s`$ for “first” and “all”, and $`-p_s Z_s`$ for “cens”, so

``` math
d_r = \frac{\partial \log w_r}{\partial \alpha} = -\sum_{s \le r,\ s \in p} \frac{\partial \log f^{den}_s}{\partial \alpha},
\qquad
e_r = \frac{\partial \log w_r}{\partial \gamma} = \sum_{s \le r,\ s \in p} \frac{\partial \log f^{num}_s}{\partial \gamma},
```

cumulative sums within person, which also carry the value forward after
the switch. The exposure-model score of person $`p`$ is
$`S_p = \sum_s (a_s - p_s)
Z_s`$ over the rows used by the model, and its information comes from
the fitted glm. For the MSM, $`U_r`$ is the row score (the glm score, or
for a Cox model on counting-process data `Surv(tstart, time, event)` the
weighted score residual with risk sets
$`\{j: t^{start}_j < t \le t_j\}`$), the cross blocks are
$`-\sum_r U_r d_r^T`$ and $`-\sum_r U_r e_r^T`$ (for the Cox model by
the same identity as above, now row by row), and the meat is
$`B = \sum_p \psi_p \psi_p^T`$ with $`\psi_p`$ the sum of all scores of
person $`p`$. A list of weight objects whose weights multiply, such as
treatment times censoring weights, adds one block per model.

The package tests compare the result with central finite differences of
the stacked equations, with the weights recomputed from the model
coefficients by independent code that follows the definition above
(agreement about $`10^{-7}`$, on shuffled rows), for a
[`glm()`](https://rdrr.io/r/stats/glm.html) MSM with “all” and “cens”
weights, a Cox MSM with “first” and “cens” weights and a subset of
`haartdat`. They also compare with
`WeightIt::glm_weightit(vcov = "asympt")` for a
[`weightitMSM()`](https://ngreifer.github.io/WeightIt/reference/weightitMSM.html)
object: with visits at the same times for everyone and time-specific
columns in the pooled model, the weights are the same, and an MSM fitted
on the long data with one parameter per non-last row (so that only the
last rows carry information) has the same coefficients and variance as
WeightIt’s person-level model (agreement $`10^{-6}`$).

**Skewed weights.** Cumulative weights are products of many factors.
When some people have a very low probability of their observed exposure
history (a near-violation of positivity), a few people get very large
weights. In finite samples the weighted estimate is then driven by those
few people, and its distribution is skewed, so a normal-theory interval
can cover poorly even when its standard error is right on average.

Simulations with individual visit times (see the comparison article)
described the top of the final cumulative weights with the Hill estimate
on the top 5% (a descriptive measure of how heavy the top is, not an
estimate of which moments exist). The more strongly treatment depended
on the confounder and on the previous treatment, the more skewed the
weights: the Hill estimate was about 3.9, 2.8 and 2.3 in three
scenarios. Coverage of 95% intervals from
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
fell as the weights became more skewed: 95.8%, 93.4 to 94.6% and 91.6 to
93.2%. On the variance scale, the mean estimated variance from
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) was
1.05 times the empirical variance of the estimates in the moderate
scenario, but 0.89 to 0.90 and 0.84 to 0.93 times it in the two more
skewed ones (relative error in the model-based standard error -8 to -3%,
MCSE 2 to 4 points). Neither the variance ratio nor the coverage
improved between 300 and 4800 people, while the largest weight kept
growing with *n*. The cluster bootstrap did no better: its variance
ratio was 0.81 to 1.00, but on 100 to 200 data sets this is too
imprecise (MCSE of the relative error 2 to 12 points) to tell it apart
from
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md).
The formula is exact for the stacked estimating equations; the problem
is the weights, and it affects any normal-theory interval. Check the
weight distribution ([`summary()`](https://rdrr.io/r/base/summary.html),
[`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md),
the effective sample size) before trusting any standard error. If a few
people carry much of the weight, consider truncation, a less extreme
weight model or a different estimand.

**Caveats.** Only binary exposures with logistic
[`glm()`](https://rdrr.io/r/stats/glm.html) exposure models; truncated
weights (truncation at estimated percentiles is not a smooth function of
$`\alpha`$), smooth terms, other families (including Cox exposure models
in `ipwtm(family = "survival")`), Cox MSMs with strata or frailties, and
Efron ties with tied event times are not covered, and the bootstrap
remains the advice there.

### How the simulations judge a standard error

The guide [Standard
errors](https://tranhung93.github.io/ipw/articles/standard-errors.md)
and the [comparison
article](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.md)
say that, in a simulation,
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
gave correct standard errors and the robust standard error did not. This
section explains how such a simulation works and how to read its
numbers, following Morris, White & Crowther (2019). The example is the
Cox simulation of the comparison article (section “A Cox outcome
model”).

**What a simulation does.** We set up a world in which the true effect
is known: how the confounder is generated, how treatment depends on it
and how the outcome depends on both. Then we repeat the same study on
many data sets, here 1000 data sets of 500 people. In each data set we
estimate the effect as in a real analysis and compute its robust and its
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
standard error.

**The true variability.** The estimate changes from one data set to the
next. The variance of the estimates across the data sets (the empirical
variance) is the true variance of the estimator, and its square root
(the empirical SE) is the true standard error. A real study cannot
measure them, because it has only one data set. A standard error from
one data set tries to estimate the empirical SE.

**Why variances, not standard errors, are compared.**
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md),
like other sandwich formulas, estimates a *variance*, and a good
variance estimator is unbiased: on average across data sets, the
estimated variance SE² equals the empirical variance. The standard error
is its square root, and the average of square roots is smaller than the
square root of the average (Jensen’s inequality). So even for a correct
variance estimator the mean SE comes out a little smaller than the
empirical SE, more so the more the SE varies between data sets. (Here
the mean
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) SE
for the ATE is 0.11% below the square root of the mean SE², a small but
avoidable distortion.) The simulations therefore compare the mean
estimated variance, mean(SE²), with the empirical variance,
var(estimate), and report their ratio (1 is ideal). For readability they
also give the model-based SE, sqrt(mean(SE²)), next to the empirical SE,
and the relative error in the model-based SE, 100 × (model SE /
empirical SE − 1), as in Table 6 of Morris et al.

In the Cox simulation the empirical variance of the log hazard ratio was
0.0164 for the ATE (empirical SE 0.128) and 0.0176 for overlap weights
(ATO; SE 0.133). For
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md) the
variance ratio was 0.998 and 0.996: the model-based SE was 0.128 and
0.132, a relative error of -0.1% (MCSE 2.2) and -0.2% (MCSE 2.2). For
the robust standard error the variance ratio was 1.200 and 1.115
(model-based SE 0.140 and 0.140, relative error +9.6% (MCSE 2.5) and
+5.6% (MCSE 2.4)): its variance is too large.

**How precise that is.** The empirical variance is itself estimated from
a finite number of data sets. With *R* data sets its relative Monte
Carlo standard error (MCSE) is about sqrt(2 / (*R* − 1)), which is 4.5%
for *R* = 1000; on the SE scale this halves, to about 2.2%. The MCSE of
the relative error in the model-based SE (in brackets above) adds the
variability of the estimated variances themselves (Morris et al., Table
6). A relative error of under 1% for
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md),
with an MCSE above 2%, is no detectable difference. For the robust
standard error, the relative error is about 3.9 MCSEs from 0 for the ATE
and 2.4 for the ATO: a real difference.

**Coverage, an independent check.** Because the true effect is known, we
can count how often the 95% interval (estimate ± 1.96 × SE) contains it.
This check does not use the empirical variance at all. Coverage is also
estimated from a finite number of data sets: for a coverage *p*, its
MCSE is sqrt(*p*(1 − *p*) / *R*), about 0.7 percentage points near 95%
for *R* = 1000 and 1.3 for *R* = 300 (the number of data sets with a
bootstrap). Intervals that are too wide cover the truth more often than
95%, and correct ones about 95% of the time. The robust intervals
covered it in 96.9% (ATE) and 96.1% (ATO) of the data sets, the
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
intervals in 95.6% and 95.6%.

**Why the truth is the marginal log hazard ratio.** The data are
simulated from a model given the confounder, with a conditional hazard
ratio of exp(-0.5) for treatment. The MSM, a Cox model with treatment
only, targets something else: the marginal hazard ratio, which compares
the whole target population treated with the whole population untreated.
For hazard ratios the two differ even without confounding (hazard ratios
are not collapsible), and the marginal one is closer to 1. So the truth
is computed directly. For every person in a very large simulated sample,
both potential survival times (treated and untreated) are generated, and
a Cox model of time on treatment is fitted to these data (for the ATO
weighted by e(1 − e), with e the propensity score). This gives a true
log hazard ratio of NA for the ATE and NA for the ATO, not -0.5.
Counting how often the intervals contain -0.5 would wrongly count
correct intervals as misses.

## 9. `ipwdiag()`: diagnostic plots for the weights

[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
(experimental) checks whether a set of weights can be trusted before the
marginal structural model is interpreted. It follows the checks
recommended for inverse probability weighting (Cole & Hernán 2008;
Austin & Stuart 2015): positivity, balance of the propensity score, the
size and spread of the weights, and how much the result depends on the
largest weights. Each check is one plot, chosen with `which`; the
numbers behind every plot are returned. How to read the plots is shown
in the guide [Checking the
weights](https://tranhung93.github.io/ipw/articles/checking-weights.html#ipwdiag);
this section gives the formulas.

Below, $`e_i = \hat P(A_i = 1 \mid L_i)`$ is the propensity score from
the denominator model, $`w_i`$ the weight, $`n`$ the number of people,
and $`n_a`$ the number with $`A = a`$. For
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) the
weight-based plots use each person’s final cumulative weight
$`W_i(\tau_i)`$, the weight of their last row in time order. For a list
of weight objects (for example treatment times censoring weights)
$`w_i`$ is the product of the weights.

**Overlap (`"overlap"`).** Kernel densities of $`e_i`$ in the unexposed
and the exposed (binomial exposure models only). Positivity requires
$`0 < e(L) < 1`$; in practice, problems show up as ranges of $`e`$ where
only one group has people. The common support is

``` math
\Big[\max\big(\min_{A_i=0} e_i,\ \min_{A_i=1} e_i\big),\
\min\big(\max_{A_i=0} e_i,\ \max_{A_i=1} e_i\big)\Big],
```

and the ranges outside it are shaded. The summary gives the proportion
of people with $`e_i < 0.05`$ or $`e_i > 0.95`$.

**Overlap after weighting (`"psbalance"`).** The propensity score is a
balancing score: if the weights are right, $`A`$ and $`e(L)`$ are
independent in the weighted sample, so the weighted densities of $`e_i`$
in the two groups coincide. The densities use weights
$`w_i / \sum_{A_j = a} w_j`$ within each group, with the bandwidth
chosen from the unweighted values (`bw.nrd0`). The standardized mean
difference of $`e`$ is

``` math
\text{SMD} = \frac{\bar e^{\,w}_1 - \bar e^{\,w}_0}{s}, \qquad
\bar e^{\,w}_a = \frac{\sum_{A_i = a} w_i e_i}{\sum_{A_i = a} w_i},
```

with the unweighted means for the “before” value. The denominator $`s`$
is always from the *unweighted* groups, so that before and after are on
the same scale; it follows cobalt’s `s.d.denom` for each estimand:

| estimand | $`s`$                                 |
|----------|---------------------------------------|
| ATE, ATO | $`\sqrt{(s_1^2 + s_0^2)/2}`$ (pooled) |
| ATT      | $`s_1`$ (exposed)                     |
| ATC      | $`s_0`$ (unexposed)                   |

where $`s_a^2`$ is the sample variance of $`e_i`$ among those with
$`A = a`$. This plot needs weights from
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
with a binomial exposure model.

**Weights by exposure group (`"weights"`).** Histograms of $`w_i`$ in
each exposure group (density scale, common breaks), and per group the
number of people, the mean, median, minimum, maximum and the sum of the
weights. The sum is the size of the group in the weighted sample (the
pseudo-population). If the exposure model is right, its expected value
is known, and it is printed as `target`. For unstabilized ATE weights,

``` math
E\Big[\sum_i \frac{1(A_i = a)}{P(A_i = a \mid L_i)}\Big]
= \sum_i E\Big[\frac{P(A_i = a \mid L_i)}{P(A_i = a \mid L_i)}\Big] = n,
```

so each group stands for the whole sample. The same argument gives the
other targets:

| weights | target, $`A = 0`$ | target, $`A = 1`$ |
|----|----|----|
| ATE, unstabilized: $`1 / P(A = a \mid L)`$ | $`n`$ | $`n`$ |
| ATE, stabilized: $`P(A = a \mid V) / P(A = a \mid L)`$ | $`n_0`$ | $`n_1`$ |
| ATT: $`1`$ and $`e / (1 - e)`$ | $`n_1`$ | $`n_1`$ |
| ATC: $`(1 - e) / e`$ and $`1`$ | $`n_0`$ | $`n_0`$ |
| ATO: $`1 - e`$ and $`e`$ | none | none |

For stabilized weights the expected sum in group $`a`$ is
$`n\,E[P(A = a \mid V)] = n P(A = a)`$, whatever $`V`$ is; the observed
$`n_a`$ is used as the target. The targets are given for a single
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
result with a binomial exposure model; otherwise only the sums are
shown.

**Weight share (`"share"`).** With the weights sorted from largest to
smallest, $`w_{(1)} \ge \dots \ge w_{(n)}`$, the curve is the cumulative
share $`\sum_{j \le k} w_{(j)} / \sum_j w_j`$ against $`k / n`$. The
summary gives the share of the largest $`\lceil 0.01 n \rceil`$ and
$`\lceil 0.05 n \rceil`$ weights, the mean weight, and Kish’s effective
sample size

``` math
n_{\text{eff}} = \frac{(\sum_i w_i)^2}{\sum_i w_i^2}.
```

**Tail (`"tail"`).** For the $`k = \lfloor 0.05 n \rfloor`$ largest
weights (`top`), $`\log(j / n)`$ against $`\log w_{(j)}`$. A Pareto-type
top, $`P(W > x) \propto x^{-\alpha}`$, gives a line with slope
$`-\alpha`$. The Hill (1975) estimate is

``` math
\hat\alpha = \Big\{\frac{1}{k} \sum_{j=1}^{k}
\log\frac{w_{(j)}}{w_{(k+1)}}\Big\}^{-1},
```

and the drawn line is
$`\log(k/n) - \hat\alpha\{\log x - \log w_{(k+1)}\}`$. It is a
descriptive measure of how heavy the top of the weight distribution is
(smaller is heavier). Because $`k`$ is a fixed fraction of $`n`$, it is
not a consistent estimate of a tail index, and it says nothing about
which moments of the weights exist: bounded weights, with all moments
finite, can give $`\hat\alpha \approx 2`$ at every $`n`$. (In 500 data
sets of $`n = 2000`$ with a uniform confounder on $`(-2, 2)`$, exposure
probability $`\text{expit}(1.5\,l)`$, logistic ATE weights and an
[`lm()`](https://rdrr.io/r/stats/lm.html) MSM, 55% had
$`\hat\alpha < 2`$ and all had $`\hat\alpha < 4`$, yet 95% intervals
from
[`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)
covered 95.2% of the time, with a variance ratio of 1.07.) No warning is
attached to it. At least 20 weights are needed in the tail.

**Truncation sensitivity (`"trunc"`).** For each level $`q`$ the weights
are truncated at their $`q`$ and $`1 - q`$ quantiles,
$`w_i^{(q)} = \min\{\max(w_i, Q_q), Q_{1-q}\}`$, exactly as the `trunc`
argument of
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
and [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)
does, and the MSM is refitted with
[`update()`](https://rdrr.io/r/stats/update.html). The interval uses a
sandwich variance that treats the truncated weights as known: HC0 with
the factor $`g/(g-1)`$ of
[`survey::svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html) for
[`lm()`](https://rdrr.io/r/stats/lm.html) and
[`glm()`](https://rdrr.io/r/stats/glm.html) ($`g`$ people; scores summed
within person for long data), and
[`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)’s robust
variance for Cox models.

**Code.** The new pieces are a few lines each; for example, the
propensity score balance and the targets:

``` r

# SMD of the propensity score, before and after weighting
s <- switch(estimand, ATT = sd(p[a == 1]), ATC = sd(p[a == 0]),
            sqrt((var(p[a == 0]) + var(p[a == 1])) / 2))
wmean <- function(g, ww) sum(ww[a == g] * p[a == g]) / sum(ww[a == g])
smd <- c(unweighted = (mean(p[a == 1]) - mean(p[a == 0])) / s,
         weighted   = (wmean(1, w) - wmean(0, w)) / s)

# expected sum of the weights in each group (unexposed, exposed)
target <- switch(estimand,
                 ATE = if (stabilized) c(n0, n1) else c(n, n),
                 ATT = c(n1, n1), ATC = c(n0, n0), ATO = c(NA, NA))

# Hill estimate from the top k weights (descriptive)
ws <- sort(w, decreasing = TRUE)
alpha <- 1 / mean(log(ws[1:k] / ws[k + 1]))
```

The plots use base graphics only, so
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
adds no dependencies.

**Why this approach.**

- **The problem:** weights can look fine in
  [`summary()`](https://rdrr.io/r/base/summary.html) and still be
  untrustworthy. A misspecified exposure model, near-violations of
  positivity or a handful of extreme weights can each bias the estimate
  or make its interval too narrow, and each needs a different check.
- **What it does:** one call runs the standard checks and prints a short
  summary with rules of thumb (SMD below 0.1, sums close to their
  targets, no few people holding much of the weight, a stable estimate
  under truncation).
- **Why these checks:** they follow the steps taught for IPW: check
  positivity (overlap), check that the weights balance the propensity
  score (overlap after weighting), look at the distribution and sum of
  the weights in each group, and check that the result does not hinge on
  a few people (share, tail, truncation).
- **Why the propensity score, not every covariate:** balance of each
  covariate depends on how covariates are coded (factor levels,
  interactions, transformations), and cobalt already does it well for
  any weights (see [Covariate
  balance](https://tranhung93.github.io/ipw/articles/checking-weights.html#covariate-balance)
  in the guide Checking the weights). The propensity score needs only
  the fitted denominator model, which every
  [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  result carries, so this check always works.
- **Why the sum of the weights:** it is a check that needs no outcome
  and no extra assumption. A sum far from its target means that the
  weighted sample does not represent the population it should, usually
  because of a misspecified exposure model or because people who would
  get very large weights are missing from the sample.
- **Why return the numbers:** the plots are for a first look; the
  returned data let users redraw them for publication, or use the
  summaries in their own reports and simulations.

**Caveats.** All checks are on measured confounders: good overlap and
balance say nothing about unmeasured confounding. Balance of the
propensity score is necessary, not sufficient: check each confounder
too. Stabilized weights with covariates $`V`$ in the numerator leave
$`V`$ unbalanced on purpose (they must be adjusted for in the MSM), so
then the weighted densities need not coincide. For
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) the
overlap plot shows probabilities per interval, which are small when
intervals are short, and balance should be checked at each time point
among those at risk, as in the guide [Checking the
weights](https://tranhung93.github.io/ipw/articles/checking-weights.html#covariate-balance).

## References

- Austin PC, Stuart EA (2015). Moving towards best practice when using
  inverse probability of treatment weighting (IPTW) using the propensity
  score to estimate causal treatment effects in observational studies.
  *Statistics in Medicine* 34, 3661–3679.
- Binder DA (1992). Fitting Cox’s proportional hazards models from
  survey data. *Biometrika* 79, 139–147.
- Cole SR, Hernán MA (2008). Constructing inverse probability weights
  for marginal structural models. *American Journal of Epidemiology*
  168, 656–664.
- Graffeo N, Latouche A, Geskus RB, Chevret S (2018). Modeling
  time-varying exposure using inverse probability of treatment weights.
  *Biometrical Journal* 60, 323–332.
- Greifer N. cobalt: Covariate balance tables and plots. R package.
  <https://ngreifer.github.io/cobalt/>
- Hill BM (1975). A simple general approach to inference about the tail
  of a distribution. *Annals of Statistics* 3, 1163–1174.
- Hirano K, Imbens GW (2004). The propensity score with continuous
  treatments. In Gelman A, Meng XL (eds), *Applied Bayesian Modeling and
  Causal Inference from Incomplete-Data Perspectives*. Wiley.
- Imai K, van Dyk DA (2004). Causal inference with general treatment
  regimes: generalizing the propensity score. *Journal of the American
  Statistical Association* 99, 854–866.
- Kish L (1965). *Survey Sampling*. Wiley.
- Li F, Li F (2019). Propensity score weighting for causal inference
  with multiple treatments. *Annals of Applied Statistics* 13,
  2389–2415.
- Li F, Morgan KL, Zaslavsky AM (2018). Balancing covariates via
  propensity score weighting. *Journal of the American Statistical
  Association* 113, 390–400.
- Lin DY, Wei LJ (1989). The robust inference for the Cox proportional
  hazards model. *Journal of the American Statistical Association* 84,
  1074–1078.
- Lunceford JK, Davidian M (2004). Stratification and weighting via the
  propensity score in estimation of causal treatment effects: a
  comparative study. *Statistics in Medicine* 23, 2937–2960.
- Morris TP, White IR, Crowther MJ (2019). Using simulation studies to
  evaluate statistical methods. *Statistics in Medicine* 38, 2074–2102.
- Robins JM, Hernán MA, Brumback B (2000). Marginal structural models
  and causal inference in epidemiology. *Epidemiology* 11, 550–560.
- Stefanski LA, Boos DD (2002). The calculus of M-estimation. *The
  American Statistician* 56, 29–38.
- van der Laan MJ, Polley EC, Hubbard AE (2007). Super learner.
  *Statistical Applications in Genetics and Molecular Biology* 6(1).
- van der Wal WM, Geskus RB (2011). ipw: An R package for inverse
  probability weighting. *Journal of Statistical Software* 43(13), 1–23.
- Venables WN, Ripley BD (2002). *Modern Applied Statistics with S*, 4th
  ed. Springer.
- Wood SN (2017). *Generalized Additive Models: An Introduction with R*,
  2nd ed. CRC Press.
