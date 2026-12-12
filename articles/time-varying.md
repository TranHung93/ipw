# Exposures that change over time

``` r

library(ipw)
library(survival)
```

This guide covers
[`ipwtm()`](https://tranhung93.github.io/ipw/reference/ipwtm.md), for an
exposure that changes over time, and
[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md),
for time-varying weights from probabilities you estimated yourself. The
data are in **long (counting-process) format**: one row per person and
interval, with each person’s own visit times. One exposure model is
fitted on all rows, pooled over time, and each person’s weights are
multiplied over their rows.

| `type` | Which rows count | Typical use |
|----|----|----|
| `"first"` | Up to and including the first switch; afterwards the weight stays the same | Starting a treatment that is not stopped |
| `"cens"` | Up to censoring | Weights for informative censoring |
| `"all"` | Every row | Exposures that switch back and forth, or recur |

| `family` | Model | `type` |
|----|----|----|
| `"survival"` | Cox model ([`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html)) | `"first"`, `"cens"`, `"all"` (recurrent events) |
| `"binomial"` | Pooled logistic regression | `"first"`, `"cens"`, `"all"` |
| `"multinomial"`, `"ordinal"` | Pooled multinomial or proportional-odds model | `"all"` |
| `"gaussian"` | GEE ([`geepack::geeglm()`](https://rdrr.io/pkg/geepack/man/geeglm.html)) | `"all"` |

## 1. HAART and mortality (`haartdat`)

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

![](time-varying_files/figure-html/ipwtm-1.png)

The MSM is a weighted Cox model for death with the product of the two
weights:

``` r

msm.haart <- coxph(Surv(tstart, fuptime, event) ~ haartind + cluster(patient),
                   data = haartdat, weights = w.haart$ipw.weights * w.cens$ipw.weights)
summary(msm.haart)$conf.int
#>          exp(coef) exp(-coef) lower .95 upper .95
#> haartind 0.3920629   2.550611 0.1614445 0.9521124
```

### Preparing the data: `tstartfun()`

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

Since ipw 1.4.0 the survival weights no longer need the data to be split
onto a full time grid; the article [Survival weights and the time
grid](https://tranhung93.github.io/ipw/articles/survival-weights-time-grid.html)
is a caution for analyses done with older versions.

Sex and age are in the numerator as well as the denominator models, so
the stabilized weights deliberately leave them unbalanced: they must be
adjusted for in the MSM (e.g. `coxph(... ~ haartind + sex + age)`; see
[Checking the
weights](https://tranhung93.github.io/ipw/articles/checking-weights.html#covariate-balance)).

## 2. Categorical exposures that switch back and forth

With `type = "all"`, every interval contributes the probability of the
category observed in it, so an exposure can move between categories in
both directions. This works for binomial, multinomial and ordinal
exposures (multinomial and ordinal since ipw 1.4.0). The models are
pooled over time, so **past exposure belongs in the formulas**; here the
previous dose level `dose.lag`.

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

![](time-varying_files/figure-html/type-all-ordinal-1.png)

## 3. Recurrent exposure events in survival models

With `family = "survival"` and `type = "all"` (Graffeo, Latouche, Geskus
& Chevret 2018), the exposure indicator marks an exposure event at the
end of an interval, such as a new prescription, that may happen **more
than once** per person. An Andersen-Gill Cox model is fitted on all
rows, and each row contributes the probability of the observed status
over its own interval. The intervals may be irregular and differ between
people.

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

## 4. Weights from your own probabilities: `ipwprobtm()`

If you estimated the exposure probabilities yourself, for example with a
machine-learning model,
[`ipwprobtm()`](https://tranhung93.github.io/ipw/reference/ipwprobtm.md)
does the part that is easy to get wrong: it multiplies the ratios within
each person in time order (the data need not be sorted), returns the
weights in the order of the input and can truncate them. For a point
treatment no function is needed; see [Point
treatment](https://tranhung93.github.io/ipw/articles/point-treatment.html#own).

``` r

toy <- data.frame(id = c(1, 1, 2, 2), time = c(1, 2, 1, 2), p = c(0.5, 0.8, 0.4, 0.9))
ipwprobtm(den = toy$p, id = toy$id, timevar = toy$time)$ipw.weights
#> [1] 2.000000 2.500000 2.500000 2.777778
```

For weights of `type = "first"` or `"cens"`, set the probabilities to 1
for the rows after the first switch. Flexible models can produce
probabilities close to 0 or 1 and therefore extreme weights: check the
weights (see [Checking the
weights](https://tranhung93.github.io/ipw/articles/checking-weights.md))
and consider `trunc`.

## References

- Graffeo N, Latouche A, Geskus RB, Chevret S (2018). Modeling
  time-varying exposure using inverse probability of treatment weights.
  *Biometrical Journal* 60, 323-332. <doi:10.1002/bimj.201600223>.
- Robins JM, Hernán MA, Brumback B (2000). Marginal structural models
  and causal inference in epidemiology. *Epidemiology* 11, 550-560.
- van der Wal WM, Geskus RB (2011). ipw: An R package for inverse
  probability weighting. *Journal of Statistical Software* 43(13), 1-23.
  <doi:10.18637/jss.v043.i13>.
