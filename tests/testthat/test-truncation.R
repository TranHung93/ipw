# Truncation (trunc) of ATT and ATC weights: the focal group keeps its
# weights of 1; only the other rows are truncated, at their own quantiles.

clip <- function(w, q) {
  b <- stats::quantile(w, c(q, 1 - q), names = FALSE)
  pmin(pmax(w, b[1]), b[2])
}

test_that("ATT truncation keeps the treated at 1 (rare treatment)", {
  set.seed(3)
  d2 <- data.frame(l = rnorm(2000))
  d2$a <- rbinom(2000, 1, plogis(-4.8 + d2$l))
  w <- ipwpoint(a, "binomial", "logit", denominator = ~ l, data = d2,
                estimand = "ATT", trunc = 0.05)
  # used to be clipped to about 0.057, the 95th percentile of all weights
  expect_true(all(w$weights.trunc[d2$a == 1] == 1))
  ctrl <- d2$a == 0
  expect_equal(w$weights.trunc[ctrl], clip(w$ipw.weights[ctrl], 0.05))
})

test_that("ATC truncation keeps the untreated at 1; ATE and ATO truncate all weights", {
  set.seed(4)
  d <- data.frame(l = rnorm(1500))
  d$a <- rbinom(1500, 1, plogis(1.5 + d$l))
  w <- ipwpoint(a, "binomial", "logit", denominator = ~ l, data = d,
                estimand = "ATC", trunc = 0.02)
  expect_true(all(w$weights.trunc[d$a == 0] == 1))
  expect_equal(w$weights.trunc[d$a == 1], clip(w$ipw.weights[d$a == 1], 0.02))
  for (est in c("ATE", "ATO")) {
    we <- ipwpoint(a, "binomial", "logit", denominator = ~ l, data = d,
                   estimand = est, trunc = 0.02)
    expect_equal(we$weights.trunc, clip(we$ipw.weights, 0.02), label = est)
  }
})

test_that("categorical ATT truncation keeps the focal level at 1", {
  set.seed(5)
  d <- data.frame(l = rnorm(1200))
  d$m <- factor(sample(c("x", "y", "z"), 1200, replace = TRUE, prob = c(0.1, 0.45, 0.45)))
  w <- ipwpoint(m, "multinomial", denominator = ~ l, data = d, estimand = "ATT",
                focal = "x", trunc = 0.05)
  foc <- d$m == "x"
  expect_true(all(w$weights.trunc[foc] == 1))
  expect_equal(w$weights.trunc[!foc], clip(w$ipw.weights[!foc], 0.05))
})

test_that("ipwdiag() truncation of ATT weights matches ipwpoint(trunc = )", {
  pdf(NULL)
  on.exit(grDevices::dev.off())
  set.seed(6)
  d <- data.frame(l = rnorm(800))
  d$a <- rbinom(800, 1, plogis(-1 + d$l))
  d$y <- d$a + d$l + rnorm(800)
  w <- ipwpoint(a, "binomial", "logit", denominator = ~ l, data = d, estimand = "ATT")
  msm <- lm(y ~ a, data = d, weights = w$ipw.weights)
  dg <- ipwdiag(w, "trunc", msm = msm, trunc = c(0, 0.05))
  wt <- ipwpoint(a, "binomial", "logit", denominator = ~ l, data = d, estimand = "ATT",
                 trunc = 0.05)$weights.trunc
  expect_equal(dg$trunc$estimate[2], unname(coef(lm(y ~ a, data = d, weights = wt))["a"]))
})
