# Checking the weights

``` r

library(ipw)
library(survival)
```

Look closely at the weights before trusting a weighted analysis (Cole &
Hernán 2008; Austin & Stuart 2015). This guide shows the checks for the
two examples of [Get
started](https://tranhung93.github.io/ipw/articles/ipw.md): a point
treatment with poor overlap (`simdat`), a deliberately difficult case,
and the HAART analysis with well-behaved time-varying weights.

| Check | Tool | Section |
|----|----|----|
| Mean, range and extreme weights | [`summary()`](https://rdrr.io/r/base/summary.html), [`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md) | [1](#basics) |
| Overlap, weight share, tail, truncation sensitivity | [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md) (experimental) | [2](#ipwdiag) |
| Calibration of the exposure model | a few lines of base R | [3](#calibration) |
| Balance of each confounder | cobalt | [4](#covariate-balance) |
| Effective sample size | [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md), cobalt, or one line | [5](#ess) |

``` r

set.seed(16)
n <- 1000
simdat <- data.frame(l = rnorm(n, 10, 5))
simdat$a <- rbinom(n, 1, plogis(simdat$l - 10))
simdat$y <- 10 * simdat$a + 0.5 * simdat$l + rnorm(n, -10, 5)
w <- ipwpoint(exposure = a, family = "binomial", link = "logit",
              numerator = ~ 1, denominator = ~ l, data = simdat)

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

## 1. What to look for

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

## 2. `ipwdiag()` (experimental)

> **Experimental.**
> [`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
> is new in ipw 1.4.0: its interface and output may change in future
> versions, and the methods are still being evaluated. Covariate balance
> with cobalt ([section 4](#covariate-balance)) and
> [`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md)
> remain the established tools for checking the weights.

[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md)
draws up to six plots for a result of
[`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
or [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) (or
a list of them whose weights multiply, such as treatment and censoring
weights), prints a short summary and returns the numbers behind every
plot, so they can be redrawn with any graphics package. It checks the
balance of the propensity score, the one-number summary of the
confounders; checking that the weights balance each confounder is a
separate step, done with cobalt (see [section 4](#covariate-balance));
[`ipwplot()`](https://tranhung93.github.io/ipw/reference/ipwplot.md)
shows how time-varying weights change over follow-up.

For the point treatment (`simdat`), a deliberately difficult case with
poor overlap, and its weighted MSM (the guide [Standard
errors](https://tranhung93.github.io/ipw/articles/standard-errors.md)
shows well-behaved weights for comparison):

``` r

msm.lm <- lm(y ~ a, data = simdat, weights = w$ipw.weights)
diag.point <- ipwdiag(w, msm = msm.lm)
```

![](checking-weights_files/figure-html/ipwdiag-point-1.png)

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
  weights showed in the [Point
  treatment](https://tranhung93.github.io/ipw/articles/point-treatment.html#estimands)
  guide. The plot needs a binomial exposure model; for other families it
  is skipped.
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
  [`?ipwvcov`](https://tranhung93.github.io/ipw/reference/ipwvcov.md),
  in [Standard
  errors](https://tranhung93.github.io/ipw/articles/standard-errors.html#skewed)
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
  (see [Standard
  errors](https://tranhung93.github.io/ipw/articles/standard-errors.html#bootstrap))
  and truncate the weights in each bootstrap sample.

For [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) the
weight share and the tail use each person’s final cumulative weight. For
the HAART analysis (Cox models for starting HAART and for dropout, so
there is no overlap plot), with the Cox MSM `msm.haart`:

``` r

diag.haart <- ipwdiag(list(w.haart, w.cens), which = c("share", "tail", "trunc"),
                      msm = msm.haart)
```

![](checking-weights_files/figure-html/ipwdiag-haart-1.png)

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

## 3. Calibration of the exposure model

A complementary check, not part of
[`ipwdiag()`](https://tranhung93.github.io/ipw/reference/ipwdiag.md),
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

![](checking-weights_files/figure-html/calibration-1.png)

## 4. Covariate balance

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
overlap weights (see [Point
treatment](https://tranhung93.github.io/ipw/articles/point-treatment.html#estimands)):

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

![](checking-weights_files/figure-html/love-plot-1.png)

With a logistic denominator model, overlap weights balance the mean of
every covariate in the model exactly (SMD 0). The stabilized ATE weights
reduce the SMD of `l` from about 2.2 to about 0.6, which is still far
above 0.1: with the poor overlap in these data, a few unexposed people
with a high `l` carry most of the weight (see the effective sample sizes
below), and their weighted mean of `l` is unstable. This is the same
problem that made the ATT weights extreme in the [Point
treatment](https://tranhung93.github.io/ipw/articles/point-treatment.html#estimands)
guide.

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

## 5. Effective sample size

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
- Greifer N. cobalt: Covariate Balance Tables and Plots. R package,
  <https://ngreifer.github.io/cobalt/>.
- Li F, Morgan KL, Zaslavsky AM (2018). Balancing covariates via
  propensity score weighting. *Journal of the American Statistical
  Association* 113, 390-400.
