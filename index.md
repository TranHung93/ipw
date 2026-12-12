# ipw: Estimate Inverse Probability Weights

ipw estimates **inverse probability weights** for marginal structural
models. It estimates the probability that each person received the
treatment they actually received, given their characteristics; the
inverse of these probabilities are the weights used to estimate causal
effects from observational data. ipw handles point treatments and
exposures that change over time, and the same functions give weights
that correct for informative censoring. It estimates the weights only:
you fit the marginal structural model with whichever function suits the
outcome.

## Key features

- **Point treatments**
  ([`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)):
  binary, categorical, ordinal, continuous (normal, gamma, log-normal)
  and count (Poisson, negative binomial) exposures; ATE, ATT, ATC and
  overlap weights; smooth terms with mgcv.
- **Exposures that change over time**
  ([`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)):
  long (counting-process) data with each person’s own visit times; one
  exposure model pooled over time (Cox, pooled logistic, multinomial,
  ordinal, GEE); exposures that switch back and forth or recur;
  censoring weights.
- **Your own probabilities**
  ([`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md)):
  time-varying weights from probabilities estimated elsewhere, for
  example with machine learning.
- **Checking the weights**
  ([`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md),
  [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)):
  the distribution of the weights, overlap, weight share, tail and
  truncation sensitivity.
- **Few dependencies**: MASS, nnet, survival and geepack.

## Installation

``` r

install.packages("ipw")
```

Or the development version from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("TranHung93/ipw")
```

## Example: a point treatment

Simulated data with a confounder `l`, a binary exposure `a` and an
outcome `y`; the true causal effect of `a` on `y` is 10.

``` r

library(ipw)
library(survey)

# 1. Simulate data
set.seed(123)
n <- 1000
simdat <- data.frame(l = rnorm(n, 10, 5))
a.lin <- simdat$l - 10
pa <- exp(a.lin)/(1 + exp(a.lin))
simdat$a <- rbinom(n, 1, prob = pa)
simdat$y <- 10*simdat$a + 0.5*simdat$l + rnorm(n, -10, 5)

# 2. Estimate the weights
temp <- ipwpoint(
   exposure = a,
   family = "binomial",
   link = "logit",
   numerator = ~ 1,
   denominator = ~ l,
   data = simdat)

# 3. Fit the marginal structural model (MSM)
msm <- svyglm(y ~ a,
              design = svydesign(~1, weights = ~temp$ipw.weights, data = simdat))

summary(msm)
#> 
#> Call:
#> svyglm(formula = y ~ a, design = svydesign(~1, weights = ~temp$ipw.weights, 
#>     data = simdat))
#> 
#> Survey design:
#> svydesign(~1, weights = ~temp$ipw.weights, data = simdat)
#> 
#> Coefficients:
#>             Estimate Std. Error t value Pr(>|t|)    
#> (Intercept)  -6.2885     0.2757  -22.81   <2e-16 ***
#> a            10.6622     0.8083   13.19   <2e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> (Dispersion parameter for gaussian family taken to be 22.76977)
#> 
#> Number of Fisher Scoring iterations: 2
```

## Example: an exposure that changes over time

For the simulated HIV cohort in `haartdat`,
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)
estimates weights for starting HAART and multiplies them over each
patient’s follow-up.

``` r

library(ipw)
library(survival)

data(haartdat)

# Estimate time-varying weights for HAART initiation
temp_tm <- ipwtm(
  exposure = haartind,
  family = "survival",
  numerator = ~ sex + age,
  denominator = ~ sex + age + cd4.sqrt,
  id = patient,
  tstart = tstart,
  timevar = fuptime,
  type = "first",
  data = haartdat
)

# Visualize weight stability
ipwplot(weights = temp_tm$ipw.weights, timevar = haartdat$fuptime,
        binwidth = 100, main = "Stabilized Weights Over Time")
```

![](reference/figures/README-example_tm-1.png)

## Learn more

The documentation is at <https://tranhung93.github.io/ipw/>.

|  |  |
|----|----|
| [Get started](https://tranhung93.github.io/ipw/articles/ipw.html) | A first analysis, step by step (also [`vignette("ipw")`](https://tranhung93.github.io/ipw/articles/ipw.md)) |
| [Point treatment](https://tranhung93.github.io/ipw/articles/point-treatment.html) | Every kind of exposure and estimand for [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md) |
| [Exposures that change over time](https://tranhung93.github.io/ipw/articles/time-varying.html) | [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) and [`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md) |
| [Checking the weights](https://tranhung93.github.io/ipw/articles/checking-weights.html) | [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md), covariate balance, effective sample size |
| [Standard errors](https://tranhung93.github.io/ipw/articles/standard-errors.html) | [`ipwvcov()`](https://tranhung93.github.io/ipw/reference/ipwvcov.md), robust standard errors, the bootstrap |
| [Reference](https://tranhung93.github.io/ipw/reference/) | Every function and data set |
| [Articles](https://tranhung93.github.io/ipw/articles/) | Comparison with WeightIt, methods, simulations, notes for users of older versions |

## ipw or WeightIt?

[WeightIt](https://ngreifer.github.io/WeightIt/) (Greifer) is a
comprehensive R package for weighting, and for many analyses it is the
better choice. The two packages overlap for simple cases (a binary point
treatment with a logistic model gives the same weights in both) and are
complementary otherwise.

**Use WeightIt** for point treatments when you want machine-learning or
balancing methods (generalized boosted models, SuperLearner, BART, CBPS,
entropy balancing, energy balancing, and more), a wide choice of
estimands, balance diagnostics through cobalt, and outcome models whose
standard errors account for the estimation of the weights
(`glm_weightit()`, `coxph_weightit()`, also for ordinal and multinomial
outcomes). [PSweight](https://CRAN.R-project.org/package=PSweight) is
another option for point treatments, binary or with several levels,
especially for overlap weights with built-in standard errors and
augmented (doubly robust) estimators.

**Use ipw** for

- exposures that change over time in **long (counting-process) data**,
  where each person has their own visit times:
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) fits
  one model pooled over all rows;
- **Cox models** for the time to the first switch of treatment or to
  censoring (`ipwtm(family = "survival")`);
- exposures that **switch back and forth or recur** (`type = "all"`,
  including Cox models for recurrent exposure events);
- analyses with **few dependencies**.

[How ipw and WeightIt
work](https://tranhung93.github.io/ipw/articles/how-ipw-and-weightit-work.html)
explains how each package works, with a comparison table, and [ipw,
WeightIt and PSweight side by
side](https://tranhung93.github.io/ipw/articles/ipw-and-weightit.html)
compares them on the same data.

## Authors

- **Hung Thai Tran** - Research Assistant, Biostatistics Group at OUCRU.
- **Willem M. van der Wal** - Original Author.
- **Ronald B. Geskus** - Head of Biostatistics, OUCRU.

## Citation

To cite ipw, use `citation("ipw")`.

## References

- Van der Wal W.M. & Geskus R.B. (2011). ipw: An R Package for Inverse
  Probability Weighting. *Journal of Statistical Software*, **43**(13),
  1-23.
- Robins J.M., Hernán M.A. & Brumback B.A. (2000). Marginal structural
  models and causal inference in epidemiology. *Epidemiology*, **11**,
  550-560.
- Greifer N. WeightIt: Weighting for Covariate Balance in Observational
  Studies. R package, <https://ngreifer.github.io/WeightIt/>.
- Zhou T., Tong G., Li F., Thomas L. & Li F. PSweight: Propensity Score
  Weighting for Causal Inference with Observational Studies and
  Randomized Trials. R package,
  <https://CRAN.R-project.org/package=PSweight>.
