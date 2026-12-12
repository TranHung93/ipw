# Diagnostic Plots for Inverse Probability Weights

**Experimental:** this function is new in ipw 1.4.0. Its interface and
output may change in future versions, and the methods are still being
evaluated.

Plots that check whether inverse probability weights can be trusted:
overlap of the estimated exposure probabilities (positivity), before and
after weighting, the distribution of the weights in each exposure group
with the size of each weighted group, the share of the total weight held
by the people with the largest weights, the tail of the weight
distribution, and the sensitivity of a marginal structural model's
estimate to truncating the weights. The numbers behind every plot are
returned (invisibly), so the plots can be redrawn with any graphics
package.

## Usage

``` r
ipwdiag(
  object,
  which = c("overlap", "psbalance", "weights", "share", "tail", "trunc"),
  msm = NULL,
  trunc = c(0, 0.01, 0.025, 0.05, 0.1),
  coef = NULL,
  top = 0.05,
  ask = FALSE,
  ...
)
```

## Arguments

- object:

  Result of
  [`ipwpoint`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  or [`ipwtm`](https://tranhung93.github.io/ipw/reference/ipwtm.md), or
  a list of such results whose weights multiply (e.g. treatment times
  censoring weights from
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) on
  the same long data, as in
  [`ipwvcov`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)).
  For a list, `"overlap"` uses the first element (put the treatment
  weights first), and the other plots the product of the weights;
  `"psbalance"` and the groups of `"weights"` use the exposure of the
  first element.

- which:

  Plots to draw: any of `"overlap"`, `"psbalance"`, `"weights"`,
  `"share"`, `"tail"` and `"trunc"`. Plots that cannot be drawn (overlap
  and propensity score balance without a binomial exposure model,
  propensity score balance for
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md),
  truncation without `msm`, too few weights in the tail) are skipped
  with a message; asking for `"overlap"`, `"psbalance"` or `"trunc"`
  explicitly in these cases is an error.

- msm:

  Optional marginal structural model, fitted with
  [`lm()`](https://rdrr.io/r/stats/lm.html),
  [`glm()`](https://rdrr.io/r/stats/glm.html) or
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) on
  the same rows, in the same order, as the weights (one row per person
  for
  [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md),
  all rows of the long data for
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)).
  Needed for `"trunc"`. Its data must be available where `ipwdiag()` is
  called, or where the model was fitted, because the model is refitted.

- trunc:

  Truncation levels for `"trunc"`: numbers in \\\[0, 0.5)\\.

- coef:

  The coefficient of `msm` to show in `"trunc"`, by name or position.
  Default: the first coefficient other than the intercept for
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html), the first for
  [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html).

- top:

  Fraction of the largest weights used for `"tail"`, in \\(0, 0.5)\\.

- ask:

  Logical. If `TRUE`, each plot is drawn on its own page and R asks
  before showing the next one. If `FALSE` (default) and more than one
  plot is drawn, they share one page (side by side for two, a 2 x 2
  layout for three or four, 2 x 3 for five or six), unless a multi-panel
  layout was already set with `par(mfrow = )`. The graphical parameters
  are restored on exit.

- ...:

  Graphical parameters set with
  [`par`](https://rdrr.io/r/graphics/par.html) while the plots are
  drawn, e.g. `cex = 0.8`.

## Value

Invisibly, a list of class `"ipwdiag"` with one element per plot that
was drawn, holding its data, and an element `summary`.
[`print()`](https://rdrr.io/r/base/print.html) shows the summary.

- overlap:

  List: `data` (data frame with the estimated probability `p` and the
  `exposure`, one row per row of the denominator model), `density` (list
  of two data frames `x`, `y`, for exposure 0 and 1), `support` (the
  range where both groups have values), `exposure` (its name), `xlim`
  (the plotted range) and `extreme` (as in the summary).

- psbalance:

  List: `data` (data frame with `p`, `exposure` and `weight`), `density`
  (weighted densities, as for `overlap`), `exposure`, `xlim`, `smd`
  (named vector `unweighted`, `weighted`), `sd.denom` (`"pooled"`,
  `"treated"` or `"control"`) and `numerator.covariates` (`TRUE` if the
  numerator model has covariates).

- weights:

  List: `data` (data frame with `weight` and `group`: the exposure, or
  `"all"`), `breaks` (of the histograms) and `exposure` (its name, or
  `NULL` without groups).

- share:

  List: `data` (data frame with `fraction`, the fraction of people, and
  `share`, the cumulative share of the total weight, starting at 0, 0)
  and `weights` (the weights used, sorted from largest to smallest).

- tail:

  List: `data` (data frame with `log.weight` and `log.rank`, the log of
  rank / n, for the `k` largest weights), `alpha` (the Hill estimate),
  `k`, `threshold` (\\w\_{(k+1)}\\), and the `intercept` and `slope`
  (\\-\alpha\\) of the drawn line.

- trunc:

  Data frame with columns `q`, `estimate`, `se`, `lower` and `upper`;
  attribute `"coef"`.

- summary:

  List with `n` (number of people), `unit`, `overlap` (proportion with a
  probability below 0.05 or above 0.95, and the number of rows),
  `psbalance` (`smd` above), `weights` (data frame with one row per
  group and columns `group`, `n`, `mean`, `median`, `min`, `max`, `sum`
  and `target`), `share` (named vector `top1`, `top5`, `max`, `mean`,
  `ess`, `ess.fraction`), `tail` (`alpha`, `k`) and `trunc` (the table
  above), for the plots that were computed.

## Details

- `"overlap"`:

  Densities of the estimated probability of exposure level 1 from the
  denominator model, by exposure group (binomial exposure models only;
  for [`ipwtm`](https://tranhung93.github.io/ipw/reference/ipwtm.md) the
  rows the denominator model was fitted on). The shaded ranges hold
  values from one exposure group only: people there have (almost) no
  counterparts with the other exposure, a sign of (near) positivity
  violations. The summary gives the proportion of people (rows) with a
  probability below 0.05 or above 0.95. For
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) these
  are probabilities per interval, which are small when the intervals are
  short, so that proportion is not by itself a warning sign there; look
  at whether the two groups overlap. For other exposure families this
  plot is skipped with a message.

- `"psbalance"`:

  The same densities as `"overlap"`, but weighted by the weights
  ([`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  with a binomial exposure model only; otherwise skipped with a
  message). Weighting should make the exposure independent of the
  confounders, and so of the propensity score that summarises them: in
  the weighted sample the two densities should (almost) coincide. The
  summary gives the standardized mean difference (SMD) of the estimated
  probability between the exposed and the unexposed, without and with
  weights: the difference in (weighted) means divided by the standard
  deviation of the unweighted groups, as in cobalt (`s.d.denom`: pooled,
  \\\sqrt{(s_1^2 + s_0^2)/2}\\, for `"ATE"` and `"ATO"`; that of the
  exposed for `"ATT"`; that of the unexposed for `"ATC"`). Stabilized
  weights with covariates in the numerator model leave those covariates
  unbalanced on purpose (they must be adjusted for in the marginal
  structural model), so then the weighted densities need not coincide.
  This checks one summary of the confounders; check the balance of each
  confounder with cobalt (see "Covariate balance" in
  [`vignette("checking-weights", package = "ipw")`](https://tranhung93.github.io/ipw/articles/checking-weights.md)).

- `"weights"`:

  Histograms (density scale) of the weights in each exposure group
  ([`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  with a binomial exposure model), or of all weights otherwise (for
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) each
  person's final cumulative weight). Large weights belong to people
  whose exposure was unlikely given their covariates. The summary gives,
  per group, the number of people and the mean, median, smallest and
  largest weight, and the sum of the weights: the size of that group in
  the weighted sample (pseudo-population). For a single
  [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  result with a binomial exposure model the column `target` gives the
  sum expected for these weights if the exposure model is right: \\n\\
  in both groups for unstabilized ATE weights (each group stands for the
  whole sample), the size of the group itself for stabilized ATE
  weights, the number exposed for `"ATT"` and the number unexposed for
  `"ATC"` (no target for `"ATO"`). A sum far from its target suggests a
  misspecified exposure model or positivity problems.

- `"share"`:

  The weights sorted from largest to smallest, with the cumulative share
  of the total weight plotted against the fraction of people. With equal
  weights the curve lies on the diagonal; a curve that rises steeply at
  the left means that a few people carry much of the weight. For
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) each
  person's final cumulative weight (the weight of the last row in time
  order) is used. The summary gives the share of the total weight held
  by the top 1% and top 5% (the largest `ceiling(0.01 * n)` and
  `ceiling(0.05 * n)` weights), the largest weight, the mean weight and
  Kish's effective sample size `sum(w)^2 / sum(w^2)`, as a number and as
  a fraction of `n`. Stabilized (ATE) weights should have a mean close
  to 1; a mean far from 1 suggests a misspecified exposure model or
  positivity problems (ATT, ATC and overlap weights have no such
  target).

- `"tail"`:

  For the largest `top` fraction of the weights (the same weights as for
  `"share"`), the log of the rank divided by `n` (the empirical
  probability of a weight at least this large) against the log of the
  weight. A straight line means a Pareto-type top of the distribution,
  \\P(W \> x) \propto x^{-\alpha}\\ with slope \\-\alpha\\; a curve that
  bends down means a lighter top. The Hill estimate uses the \\k\\
  largest weights \\w\_{(1)} \ge \dots \ge w\_{(k)}\\: \\\hat\alpha = 1
  / \\k^{-1} \sum\_{i=1}^{k} \log(w\_{(i)} / w\_{(k+1)})\\\\, with \\k\\
  = `floor(top * n)`; its line is drawn. At least 20 weights are needed
  in the tail, otherwise the plot is skipped with a message.
  \\\hat\alpha\\ is a descriptive measure of how heavy the top of the
  weight distribution is (smaller is heavier): it is computed from a
  fixed fraction of the weights, so it is not a consistent estimate of a
  tail index and says nothing about which moments of the weights exist.
  Bounded weights, which have all moments, can give values around 2 at
  every sample size (for example, logistic weights with a uniform
  confounder and a largest weight of about 20), and weights from
  logistic models with normally distributed confounders have all moments
  too. Use it, with the share of the total weight and the effective
  sample size, to compare weights (for example before and after changing
  the exposure model) and to spot a few very large weights; in
  simulations, confidence intervals had poor coverage when the weights
  were very skewed (see "Skewed weights" in
  [`ipwvcov`](https://tranhung93.github.io/ipw/reference/ipwvcov.md)).

- `"trunc"`:

  Needs `msm`. For each level \\q\\ in `trunc` the weights are truncated
  at their \\q\\ and \\1 - q\\ quantiles, exactly as
  [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  and [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md)
  do with their `trunc` argument (\\q = 0\\ leaves them unchanged),
  `msm` is refitted with these weights with
  [`stats::update()`](https://rdrr.io/r/stats/update.html), and the
  estimate of coefficient `coef` is plotted with a 95% confidence
  interval against \\q\\. An estimate that hardly changes means that the
  extreme weights do not drive the result; a large change means that
  they do (truncation trades bias for variance, and changes slightly
  what is estimated). The intervals are robust (sandwich) intervals that
  treat the weights as known: for
  [`lm()`](https://rdrr.io/r/stats/lm.html) and
  [`glm()`](https://rdrr.io/r/stats/glm.html) the HC0 sandwich with the
  small-sample factor \\g/(g - 1)\\ that
  [`survey::svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html) uses
  (\\g\\ the number of people; for long data from
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) the
  scores are summed within person), and for
  [`coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) its robust
  variance (`robust = TRUE`, or clustered by person for long data: an
  existing [`cluster()`](https://rdrr.io/pkg/survival/man/cluster.html)
  term is kept, otherwise the
  [`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md) id is
  used). Truncation at estimated quantiles is not accounted for; for
  proper intervals with truncated weights use the bootstrap,
  re-estimating and truncating the weights in each sample (see
  [`vignette("standard-errors", package = "ipw")`](https://tranhung93.github.io/ipw/articles/standard-errors.md)).
  For ATT and ATC weights from one
  [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md)
  result with a binomial exposure, the focal group keeps its weights of
  1 and only the other people's weights are truncated, at quantiles of
  their own weights, as `ipwpoint(trunc = )` does. For a categorical
  `"ATT"` (with `focal`) all weights are truncated here, unlike in
  [`ipwpoint()`](https://tranhung93.github.io/ipw/reference/ipwpoint.md).
  With a list of weight objects the product of the weights is truncated,
  which differs from truncating each set of weights with its own `trunc`
  argument.

Covariate balance is checked with the cobalt package (see "Covariate
balance" in
[`vignette("checking-weights", package = "ipw")`](https://tranhung93.github.io/ipw/articles/checking-weights.md)),
and [`ipwplot`](https://tranhung93.github.io/ipw/reference/ipwplot.md)
shows the distribution of time-varying weights over follow-up. The
diagnostics use the untruncated weights (`ipw.weights`).

## References

Cole, S.R. & Hernán, M.A. (2008). Constructing inverse probability
weights for marginal structural models. *American Journal of
Epidemiology*, **168**(6), 656-664.
[doi:10.1093/aje/kwn164](https://doi.org/10.1093/aje/kwn164) .

Austin, P.C. & Stuart, E.A. (2015). Moving towards best practice when
using inverse probability of treatment weighting (IPTW) using the
propensity score to estimate causal treatment effects in observational
studies. *Statistics in Medicine*, **34**(28), 3661-3679.
[doi:10.1002/sim.6607](https://doi.org/10.1002/sim.6607) .

Hill, B.M. (1975). A simple general approach to inference about the tail
of a distribution. *Annals of Statistics*, **3**(5), 1163-1174.
[doi:10.1214/aos/1176343247](https://doi.org/10.1214/aos/1176343247) .

## See also

[`ipwplot`](https://tranhung93.github.io/ipw/reference/ipwplot.md),
[`ipwpoint`](https://tranhung93.github.io/ipw/reference/ipwpoint.md),
[`ipwtm`](https://tranhung93.github.io/ipw/reference/ipwtm.md),
[`ipwvcov`](https://tranhung93.github.io/ipw/reference/ipwvcov.md).

## Author

Hung Thai Tran <hungtt@oucru.org>

## Examples

``` r
# Point treatment: binary exposure a, confounder l, outcome y
set.seed(16)
n <- 1000
simdat <- data.frame(l = rnorm(n, 10, 5))
simdat$a <- rbinom(n, 1, plogis(simdat$l - 10))
simdat$y <- 10 * simdat$a + 0.5 * simdat$l + rnorm(n, -10, 5)
w <- ipwpoint(exposure = a, family = "binomial", link = "logit",
              numerator = ~ 1, denominator = ~ l, data = simdat)
msm <- lm(y ~ a, data = simdat, weights = w$ipw.weights)
d <- ipwdiag(w, msm = msm)

d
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
# the numbers behind the plots
d$summary$weights   # sum of the weights in each group, and its target
#>   group   n      mean    median   min      max      sum target
#> 1     0 481 1.0071736 0.5096077 0.481 74.69940 484.4505    481
#> 2     1 519 0.8189108 0.5403238 0.519 10.83815 425.0147    519
head(d$share$data)
#>   fraction      share
#> 1    0.000 0.00000000
#> 2    0.001 0.08213552
#> 3    0.002 0.13854894
#> 4    0.003 0.15046600
#> 5    0.004 0.16201501
#> 6    0.005 0.17209837
d$trunc
#>       q estimate        se     lower    upper
#> 1 0.000 10.64661 1.1898603  8.314527 12.97869
#> 2 0.010 12.15407 0.5156372 11.143443 13.16470
#> 3 0.025 12.33490 0.4715727 11.410636 13.25917
#> 4 0.050 12.78293 0.3936489 12.011390 13.55447
#> 5 0.100 13.32342 0.3509159 12.635641 14.01121

# Time-varying weights (haartdat): treatment times censoring weights
data(haartdat)
w.haart <- ipwtm(exposure = haartind, family = "binomial", link = "logit",
                 numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                 id = patient, timevar = fuptime, type = "first",
                 data = haartdat)
w.cens <- ipwtm(exposure = dropout, family = "binomial", link = "logit",
                numerator = ~ sex + age, denominator = ~ sex + age + cd4.sqrt,
                id = patient, timevar = fuptime, type = "cens",
                data = haartdat)
ipwdiag(list(w.haart, w.cens), which = c("overlap", "share", "tail"))
```
