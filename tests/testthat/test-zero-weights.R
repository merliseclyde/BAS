context("observations with zero weight")

# GitHub issue #111: observations with zero weight were counted in the
# residual degrees of freedom and in the sample size used by priors that
# depend on n.  They are now dropped for fitting, so results are the same as
# fitting only the observations with positive weights, as in lm() and glm().

sim_zero_weight_data <- function() {
  set.seed(1)
  n <- 40
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  d$w <- c(rep(0, 10), sample(1:3, 30, replace = TRUE))
  d$y <- 1 + d$x1 + rnorm(n)
  d$z <- rbinom(n, 1, plogis(d$x1))
  d$cnt <- rpois(n, exp(.3 + .4 * d$x1))
  d$g <- rgamma(n, 3, 3 / exp(.5 + .3 * d$x1))
  d
}

# compare two fits after matching their models
# (to the convergence of IRLS: the fits start from the fitted values of the
# previous model, which differ between the two, and with the default
# epsilon = 1e-8 the coefficients for the Gamma family (non-canonical link)
# are determined to about 1e-4)
expect_same_fit <- function(fit, ref) {
  key <- function(object) sapply(object$which, paste, collapse = ",")
  i <- match(key(ref), key(fit))
  expect_false(anyNA(i))
  expect_equal(length(fit$which), length(ref$which))
  expect_equal(fit$logmarg[i], ref$logmarg, tolerance = 1e-6)
  expect_equal(fit$postprobs[i], ref$postprobs, tolerance = 1e-5)
  expect_equal(fit$mle[i], ref$mle, tolerance = 1e-4)
  expect_equal(fit$mle.se[i], ref$mle.se, tolerance = 1e-4)
  expect_equal(fit$df[i], ref$df)
  expect_equal(fit$probne0, ref$probne0)
  expect_equal(fit$n, ref$n)
}

test_that("example from the issue: SEs and df agree with lm", {
  set.seed(1)
  n <- 30
  d <- data.frame(x = rnorm(n))
  d$y <- 1 + d$x + rnorm(n)
  d$w <- c(rep(0, 10), rep(1, 20))
  b <- bas.lm(y ~ x, data = d, weights = w, prior = "BIC",
              modelprior = uniform(), initial_model = c(1, 1), n.models = 1)
  l <- lm(y ~ x, data = d, weights = w)
  expect_equal(b$mle.se[[1]][2], unname(sqrt(diag(vcov(l)))[2]))
  expect_equal(b$df, l$df.residual)
  expect_equal(b$n, 20)
})

test_that("bas.lm with zero weights equals the fit without those observations", {
  d <- sim_zero_weight_data()
  d_pos <- d[d$w > 0, ]
  for (prior in c("BIC", "g-prior", "JZS", "hyper-g-n",
                  "EB-local")) {
    fit <- bas.lm(y ~ x1 + x2 + x3, data = d, weights = w, prior = prior)
    ref <- bas.lm(y ~ x1 + x2 + x3, data = d_pos, weights = w, prior = prior)
    expect_same_fit(fit, ref)
  }
  # all observations are kept in the object
  fit <- bas.lm(y ~ x1 + x2 + x3, data = d, weights = w, prior = "BIC",
                modelprior = uniform())
  expect_equal(nrow(fit$X), nrow(d))
  expect_equal(fit$Y, d$y)
  expect_equal(fit$weights, d$w)

  # fitted values and SEs for every observation agree with predict.lm
  pred <- predict(fit, estimator = "HPM", se.fit = TRUE)
  vars <- fit$namesx[pred$bestmodel[-1] + 1]
  lm_hpm <- lm(reformulate(vars, "y"), data = d, weights = w)
  pred_lm <- predict(lm_hpm, se.fit = TRUE)
  expect_length(pred$fit, nrow(d))
  expect_equal(as.vector(pred$fit), unname(pred_lm$fit))
  expect_equal(as.vector(pred$se.fit), unname(pred_lm$se.fit))
  # the median probability model is refit with the same weights
  expect_no_error(coef(fit, estimator = "MPM"))
})

test_that("bas.glm with zero weights equals the fit without those observations", {
  d <- sim_zero_weight_data()
  d_pos <- d[d$w > 0, ]
  for (betaprior in list(bic.prior(), g.prior(100), robust(), hyper.g.n(),
                         aic.prior(), EB.local(), Jeffreys())) {
    fit <- bas.glm(z ~ x1 + x2 + x3, data = d, weights = w,
                   family = binomial(), betaprior = betaprior,
                   method = "BAS")
    ref <- bas.glm(z ~ x1 + x2 + x3, data = d_pos, weights = w,
                   family = binomial(), betaprior = betaprior,
                   method = "BAS")
    expect_same_fit(fit, ref)
  }
  fit <- bas.glm(cnt ~ x1 + x2 + x3, data = d, weights = w,
                 family = poisson(), betaprior = bic.prior(), method = "BAS")
  ref <- bas.glm(cnt ~ x1 + x2 + x3, data = d_pos, weights = w,
                 family = poisson(), betaprior = bic.prior(), method = "BAS")
  expect_same_fit(fit, ref)
  fit <- bas.glm(g ~ x1 + x2 + x3, data = d, weights = w,
                 family = Gamma(link = "log"), betaprior = bic.prior(),
                 method = "BAS")
  ref <- bas.glm(g ~ x1 + x2 + x3, data = d_pos, weights = w,
                 family = Gamma(link = "log"), betaprior = bic.prior(),
                 method = "BAS")
  expect_same_fit(fit, ref)

  # all observations are kept in the object, and predictions agree with glm
  fit <- bas.glm(z ~ x1 + x2 + x3, data = d, weights = w,
                 family = binomial(), betaprior = bic.prior(),
                 method = "BAS", modelprior = uniform())
  expect_equal(nrow(fit$X), nrow(d))
  expect_equal(fit$weights, d$w)
  expect_equal(length(fit$offset), nrow(d))
  pred <- predict(fit, estimator = "HPM", type = "response", se.fit = TRUE)
  vars <- fit$namesx[pred$bestmodel[-1] + 1]
  glm_hpm <- glm(reformulate(vars, "z"), data = d, weights = w,
                 family = binomial())
  pred_glm <- predict(glm_hpm, type = "response", se.fit = TRUE)
  expect_length(pred$fit, nrow(d))
  expect_equal(as.vector(pred$fit), unname(pred_glm$fit), tolerance = 1e-6)
  expect_equal(as.vector(pred$se.fit), unname(pred_glm$se.fit),
               tolerance = 1e-4)
  expect_no_error(coef(fit, estimator = "MPM"))
})

test_that("binomial responses as a factor or a matrix with zero weights", {
  d <- sim_zero_weight_data()
  d$zf <- factor(d$z, labels = c("no", "yes"))
  fit <- bas.glm(zf ~ x1 + x2, data = d, weights = w, family = binomial(),
                 betaprior = bic.prior(), method = "BAS")
  ref <- bas.glm(z ~ x1 + x2, data = d, weights = w, family = binomial(),
                 betaprior = bic.prior(), method = "BAS")
  expect_same_fit(fit, ref)
  # coerced as in glm (which also sets y to 0 for zero weights)
  glm_fit <- glm(zf ~ x1 + x2, data = d, weights = w, family = binomial())
  expect_equal(unname(fit$Y), unname(glm_fit$y))

  # successes and failures; a zero weight drops the observation
  d$trials <- 5
  d$succ <- rbinom(nrow(d), d$trials, plogis(d$x1))
  fit <- bas.glm(cbind(succ, trials - succ) ~ x1 + x2, data = d,
                 weights = w, family = binomial(), betaprior = bic.prior(),
                 method = "BAS")
  ref <- bas.glm(cbind(succ, trials - succ) ~ x1 + x2,
                 data = d[d$w > 0, ], weights = w, family = binomial(),
                 betaprior = bic.prior(), method = "BAS")
  expect_same_fit(fit, ref)
  # the stored response is the proportion and the weights include the
  # number of trials, for all observations, as in glm
  glm_fit <- glm(cbind(succ, trials - succ) ~ x1 + x2, data = d,
                 weights = w, family = binomial())
  expect_equal(unname(fit$Y), unname(glm_fit$y))
  expect_equal(unname(fit$weights), unname(glm_fit$prior.weights))
})

test_that("negative, missing and all-zero weights", {
  d <- sim_zero_weight_data()
  d$neg <- d$w
  d$neg[1] <- -1
  d$zero <- 0
  expect_error(bas.lm(y ~ x1, data = d, weights = neg), "negative weights")
  expect_error(bas.lm(y ~ x1, data = d, weights = zero), "all weights are zero")
  expect_error(bas.glm(z ~ x1, data = d, weights = neg, family = binomial()),
               "negative weights")
  expect_error(bas.glm(z ~ x1, data = d, weights = zero, family = binomial()),
               "all weights are zero")
})
