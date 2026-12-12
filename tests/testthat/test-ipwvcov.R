# ipwvcov(): M-estimation variance of the MSM coefficients, taking the
# estimation of the weights into account.

vc_data <- function(n = 800, seed = 5) {
  set.seed(seed)
  d <- data.frame(l = stats::rnorm(n), v = stats::rbinom(n, 1, 0.5))
  d$a <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.8 * d$l + 0.4 * d$v))
  d$y <- 2 * d$a + d$l + 0.5 * d$v + stats::rnorm(n)
  d$yb <- stats::rbinom(n, 1, stats::plogis(-0.5 + 0.7 * d$a + 0.5 * d$l))
  d
}

# Reference: the stacked estimating equations written out directly, with the
# derivative matrix A = -d sum(psi) / d theta obtained by central finite
# differences instead of formulas.
numerical_vcov <- function(d, outcome, estimand, link, msm_formula, msm_family,
                           den_formula, num_formula = NULL, msm, den, num = NULL) {
  X <- stats::model.matrix(msm_formula, d)
  Z <- stats::model.matrix(den_formula, d)
  Zn <- if (!is.null(num_formula)) stats::model.matrix(num_formula, d)
  y <- d[[outcome]]
  a <- d$a
  lk <- stats::binomial(link)
  kb <- ncol(X); ka <- ncol(Z); kg <- if (is.null(Zn)) 0 else ncol(Zn)

  psi <- function(theta) {
    beta <- theta[seq_len(kb)]
    alpha <- theta[kb + seq_len(ka)]
    p <- lk$linkinv(drop(Z %*% alpha))
    dp <- lk$mu.eta(drop(Z %*% alpha))
    w <- switch(estimand,
      ATE = ifelse(a == 1, 1 / p, 1 / (1 - p)),
      ATT = ifelse(a == 1, 1, p / (1 - p)),
      ATC = ifelse(a == 1, (1 - p) / p, 1),
      ATO = ifelse(a == 1, 1 - p, p))
    out_num <- NULL
    if (kg > 0) {
      gamma <- theta[kb + ka + seq_len(kg)]
      q <- stats::plogis(drop(Zn %*% gamma))
      w <- w * ifelse(a == 1, q, 1 - q)
      out_num <- Zn * (a - q)
    }
    eta <- drop(X %*% beta)
    mu <- if (msm_family == "gaussian") eta else stats::plogis(eta)
    cbind(X * (w * (y - mu)), Z * ((a - p) * dp / (p * (1 - p))), out_num)
  }

  theta_hat <- c(stats::coef(msm), stats::coef(den), if (kg > 0) stats::coef(num))
  # the estimates solve the estimating equations, so the reference reproduces
  # the package's weights and models
  expect_lt(max(abs(colSums(psi(theta_hat)))) / nrow(d), 1e-5)
  k <- length(theta_hat)
  A <- matrix(0, k, k)
  h <- 1e-6
  for (j in seq_len(k)) {
    tp <- tm <- theta_hat
    tp[j] <- tp[j] + h
    tm[j] <- tm[j] - h
    A[, j] <- -(colSums(psi(tp)) - colSums(psi(tm))) / (2 * h)
  }
  Psi <- psi(theta_hat)
  V <- solve(A) %*% crossprod(Psi) %*% t(solve(A))
  V[seq_len(kb), seq_len(kb)]
}

test_that("ipwvcov equals the sandwich of the stacked equations with a numerical Jacobian", {
  d <- vc_data()
  for (est in c("ATE", "ATT", "ATC", "ATO")) {
    w <- ipwpoint(a, "binomial", "logit", denominator = ~ l + v, data = d, estimand = est)
    msm <- stats::lm(y ~ a + l, data = d, weights = w$ipw.weights)
    ref <- numerical_vcov(d, "y", est, "logit", ~ a + l, "gaussian", ~ l + v,
                          msm = msm, den = w$den.mod)
    expect_equal(unname(ipwvcov(w, msm)), unname(ref), tolerance = 1e-5, label = est)

    msm_b <- suppressWarnings(stats::glm(yb ~ a, data = d, weights = w$ipw.weights,
                                         family = stats::binomial))
    ref_b <- numerical_vcov(d, "yb", est, "logit", ~ a, "binomial", ~ l + v,
                            msm = msm_b, den = w$den.mod)
    expect_equal(unname(ipwvcov(w, msm_b)), unname(ref_b), tolerance = 1e-5,
                 label = paste(est, "binomial MSM"))
  }
})

test_that("stabilized weights with a numerator model: numerical Jacobian agrees", {
  d <- vc_data()
  w <- ipwpoint(a, "binomial", "logit", numerator = ~ v, denominator = ~ l + v, data = d)
  msm <- stats::lm(y ~ a + v, data = d, weights = w$ipw.weights)
  ref <- numerical_vcov(d, "y", "ATE", "logit", ~ a + v, "gaussian", ~ l + v, ~ v,
                        msm = msm, den = w$den.mod, num = w$num.mod)
  V <- ipwvcov(w, msm)
  expect_equal(unname(V), unname(ref), tolerance = 1e-5)
  expect_identical(dimnames(V), list(c("(Intercept)", "a", "v"), c("(Intercept)", "a", "v")))
})

test_that("for a saturated MSM, stabilized and unstabilized ATE weights give the same SE", {
  d <- vc_data()
  ws <- ipwpoint(a, "binomial", "logit", numerator = ~ 1, denominator = ~ l + v, data = d)
  wu <- ipwpoint(a, "binomial", "logit", denominator = ~ l + v, data = d)
  vs <- ipwvcov(ws, stats::lm(y ~ a, data = d, weights = ws$ipw.weights))
  vu <- ipwvcov(wu, stats::lm(y ~ a, data = d, weights = wu$ipw.weights))
  expect_equal(vs, vu, tolerance = 1e-8)
})

test_that("non-logit exposure models are refused (expected information is not exact)", {
  d <- vc_data()
  for (lk in c("probit", "cloglog")) {
    w <- ipwpoint(a, "binomial", lk, denominator = ~ l + v, data = d)
    msm <- stats::lm(y ~ a, data = d, weights = w$ipw.weights)
    expect_error(ipwvcov(w, msm), "link = 'logit'", label = lk)
  }
  wn <- ipwpoint(a, "binomial", "probit", numerator = ~ v, denominator = ~ l + v, data = d)
  expect_error(ipwvcov(wn, stats::lm(y ~ a, data = d, weights = wn$ipw.weights)),
               "link = 'logit'")
})

test_that("ipwvcov agrees with WeightIt::glm_weightit(vcov = 'asympt')", {
  skip_if_not_installed("WeightIt")
  d <- vc_data()
  for (est in c("ATE", "ATT", "ATC", "ATO")) {
    w <- ipwpoint(a, "binomial", "logit", denominator = ~ l + v, data = d, estimand = est)
    W <- WeightIt::weightit(a ~ l + v, data = d, method = "glm", estimand = est)
    fit_g <- WeightIt::glm_weightit(y ~ a, data = d, weightit = W, vcov = "asympt")
    msm_g <- stats::lm(y ~ a, data = d, weights = w$ipw.weights)
    expect_equal(unname(ipwvcov(w, msm_g)), unname(stats::vcov(fit_g)), tolerance = 1e-6,
                 label = paste(est, "gaussian"))

    fit_b <- WeightIt::glm_weightit(yb ~ a, data = d, weightit = W, family = stats::binomial,
                                    vcov = "asympt")
    msm_b <- stats::glm(yb ~ a, data = d, weights = w$ipw.weights, family = stats::quasibinomial)
    expect_equal(unname(ipwvcov(w, msm_b)), unname(stats::vcov(fit_b)), tolerance = 1e-6,
                 label = paste(est, "binomial"))
  }
})

test_that("a log-link MSM (risk ratio) agrees with WeightIt::glm_weightit(vcov = 'asympt')", {
  # Non-canonical MSM link: both packages use the observed information (for
  # the saturated model yb ~ a it also equals the expected information).
  skip_if_not_installed("WeightIt")
  d <- vc_data()
  for (est in c("ATE", "ATT", "ATC", "ATO")) {
    w <- ipwpoint(a, "binomial", "logit", denominator = ~ l + v, data = d, estimand = est)
    W <- WeightIt::weightit(a ~ l + v, data = d, method = "glm", estimand = est)
    fit_wit <- WeightIt::glm_weightit(yb ~ a, data = d, weightit = W,
                                      family = stats::binomial(link = "log"), vcov = "asympt")
    msm <- stats::glm(yb ~ a, data = d, weights = w$ipw.weights,
                      family = stats::quasibinomial(link = "log"))
    expect_equal(unname(stats::coef(msm)), unname(stats::coef(fit_wit)), tolerance = 1e-6,
                 label = paste(est, "log-link coefficients"))
    expect_equal(unname(ipwvcov(w, msm)), unname(stats::vcov(fit_wit)), tolerance = 1e-6,
                 label = paste(est, "log-link vcov"))
  }
})

test_that("a coxph() MSM agrees with WeightIt::coxph_weightit(vcov = 'asympt')", {
  # WeightIt 2.2.0 fixed how the risk sets depend on the weights in its Cox
  # M-estimation; earlier versions differ slightly (mainly for ATT and ATC).
  skip_on_cran()
  skip_if_not_installed("WeightIt", minimum_version = "2.2.0")
  d <- vc_data(300, seed = 11)
  set.seed(12)
  t_ev <- stats::rexp(nrow(d), 0.2 * exp(-0.5 * d$a + 0.5 * d$l + 0.3 * d$v))
  d$status <- as.numeric(t_ev < 5)
  d$time <- pmin(t_ev, 5)
  # continuous times: no tied event times
  expect_false(anyDuplicated(d$time[d$status == 1]) > 0)
  for (est in c("ATE", "ATT", "ATC", "ATO")) {
    w <- ipwpoint(a, "binomial", "logit", denominator = ~ l + v, data = d, estimand = est)
    W <- WeightIt::weightit(a ~ l + v, data = d, method = "glm", estimand = est)
    msm <- survival::coxph(survival::Surv(time, status) ~ a, data = d,
                           weights = w$ipw.weights, ties = "breslow")
    fit_w <- WeightIt::coxph_weightit(survival::Surv(time, status) ~ a, data = d,
                                      weightit = W, vcov = "asympt")
    expect_equal(sqrt(ipwvcov(w, msm)[1, 1]), sqrt(stats::vcov(fit_w)[1, 1]),
                 tolerance = 1e-6, label = paste(est, "Cox SE"))
  }
})

test_that("ipwvcov gives clear errors for unsupported input", {
  d <- vc_data(300)
  d$m <- factor(sample(c("x", "y", "z"), 300, replace = TRUE))
  w <- ipwpoint(a, "binomial", "logit", denominator = ~ l, data = d)
  msm <- stats::lm(y ~ a, data = d, weights = w$ipw.weights)

  wm <- ipwpoint(m, "multinomial", denominator = ~ l, data = d)
  expect_error(ipwvcov(wm, stats::lm(y ~ m, data = d, weights = wm$ipw.weights)),
               "only available for ipwpoint\\(\\) with family = 'binomial'")

  wt <- ipwpoint(a, "binomial", "logit", denominator = ~ l, data = d, trunc = 0.05)
  expect_error(ipwvcov(wt, stats::lm(y ~ a, data = d, weights = wt$weights.trunc)),
               "Truncated weights are not supported")
  # the untruncated weights of the same object are fine
  expect_no_error(ipwvcov(wt, stats::lm(y ~ a, data = d, weights = wt$ipw.weights)))

  expect_error(ipwvcov(w, stats::lm(y ~ a, data = d[-1, ], weights = w$ipw.weights[-1])),
               "fitted on 299 rows but there are 300 weights")
  expect_error(ipwvcov(w, stats::lm(y ~ a, data = d, weights = rev(w$ipw.weights))),
               "must equal object\\$ipw.weights")
  expect_error(ipwvcov(w, stats::lm(y ~ a, data = d)), "must equal object\\$ipw.weights")
  expect_error(ipwvcov(w, "not a model"), "fitted with lm\\(\\) or glm\\(\\)")
  expect_error(ipwvcov(list(ipw.weights = 1), msm), "must be the result of ipwpoint")

  long <- data.frame(id = rep(1:50, each = 3), time = rep(1:3, 50), l = stats::rnorm(150))
  long$x <- stats::rbinom(150, 1, stats::plogis(long$l))
  wtm <- ipwtm(exposure = x, family = "binomial", link = "logit", denominator = ~ l,
               id = id, timevar = time, type = "all", data = long)
  # ipwtm() weights are supported (test-ipwvcov-tm.R), but the MSM must be
  # fitted on the rows of the long data
  expect_error(ipwvcov(wtm, msm), "fitted on 300 rows but the long data have 150 rows")

  skip_if_not_installed("mgcv")
  wg <- ipwpoint(a, "binomial", "logit", denominator = ~ s(l), data = d)
  expect_error(ipwvcov(wg, stats::lm(y ~ a, data = d, weights = wg$ipw.weights)),
               "smooth terms \\(GAM\\)")
})

# Independent reference for a glm() MSM with any family and link and ATE
# weights from logistic models (optional numerator): the stacked estimating
# equations written out from the formulas, summed, and differentiated with
# numDeriv::jacobian() (Richardson extrapolation); meat from the per-person
# contributions.
jacobian_vcov <- function(y, X, a, Z, Zn = NULL, fam, theta_hat) {
  kb <- ncol(X); ka <- ncol(Z); kg <- if (is.null(Zn)) 0 else ncol(Zn)
  psi_rows <- function(theta) {
    beta <- theta[seq_len(kb)]
    p <- stats::plogis(drop(Z %*% theta[kb + seq_len(ka)]))
    w <- 1 / ifelse(a == 1, p, 1 - p)
    s_num <- NULL
    if (kg > 0) {
      q <- stats::plogis(drop(Zn %*% theta[kb + ka + seq_len(kg)]))
      w <- w * ifelse(a == 1, q, 1 - q)
      s_num <- Zn * (a - q)
    }
    eta <- drop(X %*% beta)
    mu <- fam$linkinv(eta)
    cbind(X * (w * (y - mu) * fam$mu.eta(eta) / fam$variance(mu)), Z * (a - p), s_num)
  }
  A <- -numDeriv::jacobian(function(th) colSums(psi_rows(th)), theta_hat)
  Psi <- psi_rows(theta_hat)
  V <- solve(A) %*% crossprod(Psi) %*% t(solve(A))
  list(V = V[seq_len(kb), seq_len(kb)], score = colSums(Psi))
}

# Data of the review: Gaussian log-link MSM y ~ a + v whose true mean
# depends on v^2 (misspecified), and binary outcomes for probit and log MSMs.
noncanonical_data <- function() {
  set.seed(1); n <- 2000
  d <- data.frame(l = stats::rnorm(n)); d$v <- stats::runif(n, -2, 2)
  d$a <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.8 * d$l + 0.4 * d$v))
  d$y <- exp(0.5 + 0.3 * d$a + 0.4 * d$v^2 + 0.3 * d$l) * stats::rgamma(n, 4, 4)
  d$yb <- stats::rbinom(n, 1, pmin(0.9, exp(-1.6 + 0.3 * d$a + 0.15 * d$v^2 + 0.2 * d$l)))
  d
}

test_that("non-canonical glm MSMs equal the exact sandwich (numDeriv Jacobian)", {
  skip_if_not_installed("numDeriv")
  d <- noncanonical_data()
  w <- ipwpoint(a, "binomial", "logit", numerator = ~ 1, denominator = ~ l + v, data = d)
  Z <- stats::model.matrix(~ l + v, d)
  Zn <- matrix(1, nrow(d), 1)
  X <- stats::model.matrix(~ a + v, d)
  # tight convergence, so that the reference's estimating equations are solved
  ctl <- stats::glm.control(epsilon = 1e-14, maxit = 100)
  fits <- list(
    gaussian_log = stats::glm(y ~ a + v, family = stats::gaussian(link = "log"), data = d,
                              weights = w$ipw.weights, start = c(1, 0, 0), control = ctl),
    probit = suppressWarnings(stats::glm(yb ~ a + v, family = stats::binomial(link = "probit"),
                                         data = d, weights = w$ipw.weights, control = ctl)),
    binomial_log = suppressWarnings(stats::glm(yb ~ a + v, family = stats::binomial(link = "log"),
                                               data = d, weights = w$ipw.weights,
                                               start = c(-1.5, 0, 0), control = ctl)))
  for (nm in names(fits)) {
    msm <- fits[[nm]]
    expect_true(msm$converged, label = nm)
    theta <- c(stats::coef(msm), stats::coef(w$den.mod), stats::coef(w$num.mod))
    ref <- jacobian_vcov(msm$y, X, d$a, Z, Zn, msm$family, theta)
    expect_lt(max(abs(ref$score)) / nrow(d), 1e-6)
    expect_equal(unname(ipwvcov(w, msm)), unname(ref$V), tolerance = 1e-6, label = nm)
  }
})

test_that("for canonical links the MSM bread is unchanged (expected information)", {
  d <- vc_data()
  w <- ipwpoint(a, "binomial", "logit", denominator = ~ l + v, data = d)
  d$cnt <- stats::rpois(nrow(d), exp(0.2 + 0.3 * d$a + 0.2 * d$l))
  fits <- list(
    lm = stats::lm(y ~ a + l, data = d, weights = w$ipw.weights),
    identity = stats::glm(y ~ a + l, data = d, weights = w$ipw.weights),
    logit = suppressWarnings(stats::glm(yb ~ a + l, data = d, weights = w$ipw.weights,
                                        family = stats::binomial)),
    poisson = suppressWarnings(stats::glm(cnt ~ a + l, data = d, weights = w$ipw.weights,
                                          family = stats::poisson)))
  for (nm in names(fits)) {
    msm <- fits[[nm]]
    X <- stats::model.matrix(msm)
    if (inherits(msm, "glm")) {
      mu_eta <- msm$family$mu.eta(msm$linear.predictors)
      var_mu <- msm$family$variance(msm$fitted.values)
    } else {
      mu_eta <- var_mu <- rep(1, nrow(X))
    }
    expected <- crossprod(X * (w$ipw.weights * mu_eta^2 / var_mu), X)
    expect_identical(ipw:::.glm_msm_parts(msm, w$ipw.weights, X)$A, expected, label = nm)
  }
})

test_that("c'(eta) of the written-out links agrees with a numerical derivative", {
  skip_if_not_installed("numDeriv")
  eta_for <- list(log = c(-3, -1.2, -0.3), probit = c(-2, 0.1, 1.5),
                  cloglog = c(-2, 0.1, 1), identity = c(0.5, 2, 7))
  fams <- list(stats::binomial("log"), stats::quasibinomial("log"), stats::binomial("probit"),
               stats::binomial("cloglog"), stats::gaussian("log"), stats::Gamma("log"),
               stats::poisson("identity"))
  for (fam in fams) {
    eta <- eta_for[[fam$link]]
    cfun <- function(e) fam$mu.eta(e) / fam$variance(fam$linkinv(e))
    num <- vapply(eta, function(e) numDeriv::grad(cfun, e), numeric(1))
    expect_equal(ipw:::.dc_deta(fam, eta), num, tolerance = 1e-7,
                 label = paste(fam$family, fam$link))
  }
  # a family/link without a written-out derivative uses the central difference
  fam <- stats::Gamma("identity")
  expect_equal(ipw:::.dc_deta(fam, c(0.5, 2)), -2 / c(0.5, 2)^3, tolerance = 1e-8)
  expect_true(ipw:::.is_canonical_link(stats::quasipoisson()))
  expect_false(ipw:::.is_canonical_link(stats::quasi(link = "log", variance = "mu")))
})

test_that("simulation: 95% intervals from ipwvcov cover the ATE about 95% of the time", {
  skip_on_cran()
  set.seed(2024)
  covered <- replicate(400, {
    n <- 500
    l <- stats::rnorm(n)
    a <- stats::rbinom(n, 1, stats::plogis(0.3 + 0.8 * l))
    y <- 2 * a + l + stats::rnorm(n)
    d <- data.frame(l, a, y)
    w <- ipwpoint(a, "binomial", "logit", denominator = ~ l, data = d)
    msm <- stats::lm(y ~ a, data = d, weights = w$ipw.weights)
    se <- sqrt(ipwvcov(w, msm)["a", "a"])
    abs(stats::coef(msm)["a"] - 2) < stats::qnorm(0.975) * se
  })
  expect_gt(mean(covered), 0.92)
  expect_lt(mean(covered), 0.98)
})

test_that("weights proportional to ipw.weights give the same variance", {
  d <- vc_data()
  w <- ipwpoint(a, "binomial", "logit", numerator = ~ 1, denominator = ~ l + v, data = d)
  ref <- ipwvcov(w, stats::lm(y ~ a + l, data = d, weights = w$ipw.weights))
  ws <- w$ipw.weights * 2.5
  expect_equal(ipwvcov(w, stats::lm(y ~ a + l, data = d, weights = ws)), ref, tolerance = 1e-10)
  refb <- ipwvcov(w, suppressWarnings(stats::glm(yb ~ a, data = d, weights = w$ipw.weights,
                                                 family = stats::binomial(link = "log"))))
  expect_equal(ipwvcov(w, suppressWarnings(stats::glm(yb ~ a, data = d, family = stats::binomial(link = "log"),
                                                      weights = w$ipw.weights / mean(w$ipw.weights)))),
               refb, tolerance = 1e-8)
  # not proportional: still an error
  expect_error(ipwvcov(w, stats::lm(y ~ a, data = d, weights = w$ipw.weights + 1)),
               "must equal object\\$ipw.weights \\(or be proportional")
})

test_that("a list of ipwpoint() results (treatment x censoring) equals the numDeriv sandwich", {
  skip_if_not_installed("numDeriv")
  d <- vc_data(1000, seed = 14)
  set.seed(15)
  d$obs <- stats::rbinom(nrow(d), 1, stats::plogis(1.5 - 0.5 * d$l + 0.4 * d$a))
  wa <- ipwpoint(a, "binomial", "logit", numerator = ~ 1, denominator = ~ l + v, data = d)
  wc <- ipwpoint(obs, "binomial", "logit", numerator = ~ a, denominator = ~ a + l, data = d)
  # the comparison is of the variance formula: everyone keeps the outcome
  msm <- stats::lm(y ~ a, data = d, weights = wa$ipw.weights * wc$ipw.weights)
  V <- ipwvcov(list(wa, wc), msm)
  X <- stats::model.matrix(~ a, d)
  Za <- stats::model.matrix(~ l + v, d); Zc <- stats::model.matrix(~ a + l, d)
  one <- matrix(1, nrow(d), 1)
  kb <- 2
  psi <- function(th) {
    p <- stats::plogis(drop(Za %*% th[3:5])); q <- stats::plogis(th[6])
    pc <- stats::plogis(drop(Zc %*% th[7:9])); qc <- stats::plogis(th[10] + th[11] * d$a)
    w <- ifelse(d$a == 1, q / p, (1 - q) / (1 - p)) *
      ifelse(d$obs == 1, qc / pc, (1 - qc) / (1 - pc))
    cbind(X * (w * (d$y - drop(X %*% th[1:2]))), Za * (d$a - p), one * (d$a - q),
          Zc * (d$obs - pc), cbind(1, d$a) * (d$obs - qc))
  }
  th <- c(stats::coef(msm), stats::coef(wa$den.mod), stats::coef(wa$num.mod),
          stats::coef(wc$den.mod), stats::coef(wc$num.mod))
  A <- -numDeriv::jacobian(function(t) colSums(psi(t)), th)
  ref <- (solve(A) %*% crossprod(psi(th)) %*% t(solve(A)))[1:2, 1:2]
  expect_equal(unname(V), unname(ref), tolerance = 1e-6)
  # a list with one ipwpoint() result equals the result itself
  msm1 <- stats::lm(y ~ a, data = d, weights = wa$ipw.weights)
  expect_equal(ipwvcov(list(wa), msm1), ipwvcov(wa, msm1))
})
