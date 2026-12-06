context("bas.glm with the negative binomial family")
# IRLS with the Gamma and negative binomial families (non-canonical log
# link) converges linearly, and its convergence test on the deviance
# determines the coefficients to about 1e-7 with epsilon = 1e-12, so
# results that depend on the coefficients (Q, the MLEs) are checked to
# 1e-6.

# GitHub issue #15.  negbin() = negbin_EB() is the NB2 model of MASS
# (variance mu + mu^2/theta) with theta estimated for each model;
# negbin_FB() integrates over theta; MASS::negative.binomial(theta) fixes
# theta; variance = "NB1" is approximated by quasipoisson().

nb_data <- function(n = 120, theta = 2) {
  set.seed(15)
  X <- matrix(rnorm(n * 3), n)
  colnames(X) <- paste0("x", 1:3)
  mu <- exp(1.2 + 0.5 * X[, 1] - 0.3 * X[, 2])
  data.frame(y = rnbinom(n, size = theta, mu = mu), X)
}

nb_key <- function(object) sapply(object$which, paste, collapse = ",")

# integrated Laplace approximation for the g-prior with a fixed theta, from
# glm() with MASS::negative.binomial(theta): expected information
# w mu theta/(mu + theta) for the log link
nb_logmarg <- function(dat, vars, theta, g) {
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  f <- glm(if (length(vars)) reformulate(vars, "y") else y ~ 1,
           family = MASS::negative.binomial(theta), data = dat, control = ctl)
  m <- fitted(f)
  d <- m * theta / (m + theta)
  p <- length(vars)
  Q <- 0
  if (p) {
    Xm <- as.matrix(dat[vars])
    Xc <- sweep(Xm, 2, colSums(d * Xm) / sum(d))
    b <- coef(f)[-1]
    Q <- drop(t(b) %*% crossprod(Xc * sqrt(d)) %*% b)
  }
  ans <- sum(dnbinom(dat$y, size = theta, mu = m, log = TRUE)) +
    0.5 * log(2 * pi) - 0.5 * log(sum(d))
  if (p) ans <- ans - p / 2 * log1p(g) - Q / (2 * (1 + g))
  ans
}

test_that("negbin with a fixed theta", {
  skip_if_not_installed("MASS")
  dat <- nb_data()
  n <- nrow(dat)
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  fit <- bas.glm(y ~ ., data = dat, family = MASS::negative.binomial(2),
                 betaprior = g.prior(n), modelprior = uniform(),
                 method = "BAS", control = ctl)
  expected <- sapply(fit$which, function(w) {
    nb_logmarg(dat, fit$namesx[w[-1] + 1], 2, n)
  })
  expect_equal(fit$logmarg, expected, tolerance = 1e-6, scale = 1)
  expect_equal(fit$theta, rep(2, fit$n.models))
  expect_null(fit$dispersion)
  # the MLEs are those of glm with MASS::negative.binomial(2)
  full <- which(lengths(fit$which) == 4)
  gfit <- glm(y ~ ., data = dat, family = MASS::negative.binomial(2),
              control = ctl)
  expect_equal(fit$mle[[full]], unname(coef(gfit)), tolerance = 1e-6)
  # dispersion 1 (summary.glm estimates it for negative.binomial())
  expect_equal(fit$mle.se[[full]],
               unname(sqrt(diag(vcov(gfit, dispersion = 1)))),
               tolerance = 1e-6)
  expect_equal(fit$family$family, "negbin")
  expect_null(fit$family$bas.dispersion)
  expect_error(bas.glm(y ~ ., data = dat,
                       family = MASS::negative.binomial(2, link = "sqrt")))
})

test_that("negbin with theta estimated for each model", {
  skip_if_not_installed("MASS")
  dat <- nb_data()
  n <- nrow(dat)
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  fit <- bas.glm(y ~ ., data = dat, family = negbin(),
                 betaprior = g.prior(n), modelprior = uniform(),
                 method = "BAS", control = ctl)
  for (m in seq_along(fit$which)) {
    vars <- fit$namesx[fit$which[[m]][-1] + 1]
    opt <- optimize(function(lt) nb_logmarg(dat, vars, exp(lt), n),
                    c(-3, 8), maximum = TRUE, tol = 1e-9)
    expect_equal(fit$theta[m], exp(opt$maximum), tolerance = 1e-4)
    expect_equal(fit$logmarg[m], opt$objective, tolerance = 1e-6, scale = 1)
  }
  # for BIC theta is the MLE, as glm.nb
  fit <- bas.glm(y ~ ., data = dat, family = negbin(),
                 betaprior = bic.prior(), modelprior = uniform(),
                 method = "BAS", control = ctl)
  full <- which(lengths(fit$which) == 4)
  nbfit <- MASS::glm.nb(y ~ ., data = dat)
  expect_equal(fit$theta[full], nbfit$theta, tolerance = 1e-5)
  expect_equal(fit$mle[[full]], unname(coef(nbfit)), tolerance = 1e-5)
  # test-based Bayes factors: the null model is fit with theta estimated
  fit <- bas.glm(y ~ ., data = dat, family = negbin(),
                 betaprior = testBF.prior(n), modelprior = uniform(),
                 method = "BAS")
  null <- MASS::glm.nb(y ~ 1, data = dat)
  expect_equal(fit$betaprior$hyper.parameters$loglik_null,
               as.numeric(logLik(null)), tolerance = 1e-6)
  expect_true(all(is.finite(fit$logmarg)))
})

test_that("negbin with mixtures of g-priors, samplers and predictions", {
  skip_if_not_installed("MASS")
  dat <- nb_data(n = 60)
  for (prior in list(hyper.g(3), robust(), CCH(1, 2, 0), EB.local())) {
    for (method in c("BAS", "MCMC")) {
      set.seed(1)
      fit <- bas.glm(y ~ ., data = dat, family = negbin(), betaprior = prior,
                     method = method, MCMC.iterations = 500,
                     modelprior = uniform())
      expect_equal(length(fit$theta), fit$n.models)
      expect_true(all(fit$theta > 0 & is.finite(fit$logmarg)))
    }
  }
  fit <- bas.glm(y ~ ., data = dat, family = negbin(),
                 betaprior = hyper.g(3), method = "BAS",
                 modelprior = uniform())
  for (est in c("BMA", "HPM", "MPM", "BPM")) {
    pred <- predict(fit, type = "response", se.fit = TRUE, estimator = est)
    expect_true(all(is.infinite(pred$df)))
    expect_true(all(pred$se.pred > pred$se.fit))
  }
  # HPM: Var(y) = Var(mu) + mu + mu^2/theta
  pred <- predict(fit, type = "response", se.fit = TRUE, estimator = "HPM")
  hpm <- which.max(fit$postprobs)
  mu <- as.vector(pred$fit)
  expect_equal(pred$se.pred^2,
               pred$se.fit^2 + mu + mu^2 / fit$theta[hpm], tolerance = 1e-8)
  set.seed(2)
  ci <- confint(pred, parm = "pred")
  expect_true(all(ci[, 1] <= ci[, 3] & ci[, 3] <= ci[, 2]))
  ci <- confint(predict(fit, type = "response", se.fit = TRUE), parm = "pred")
  expect_true(all(ci[, 1] <= ci[, 2]))

  # models with zero prior probability are dropped, and theta with them
  fit <- bas.glm(y ~ ., data = dat, family = negbin(), betaprior = hyper.g(3),
                 method = "BAS", modelprior = tr.beta.binomial(1, 1, 2))
  expect_equal(length(fit$theta), fit$n.models)
  expect_true(all(lengths(fit$which) <= 3))

  # Jeffreys prior drops the null model, and theta with it
  fit <- bas.glm(y ~ ., data = dat, family = negbin(),
                 betaprior = Jeffreys(), method = "BAS",
                 modelprior = uniform())
  expect_equal(length(fit$theta), fit$n.models)
})

test_that("negbin family objects", {
  fam <- negbin()
  expect_s3_class(fam, "family")
  expect_true(is.na(fam$theta))
  expect_equal(fam$bas.dispersion, "EB")
  expect_equal(negbin_FB()$bas.dispersion, "FB")
  expect_equal(negbin_EB(variance = "mu + mu^2/theta")$family, "negbin")
  expect_equal(negbin_FB(variance = "phi * mu")$bas.dispersion, "FB")
  fam <- BAS:::.negbin.family(3)
  expect_equal(fam$variance(2), 2 + 4 / 3)
  expect_equal(fam$dev.resids(c(0, 2), c(1, 2), c(1, 1)),
               c(2 * 3 * log(4 / 3), 0))
  expect_equal(fam$aic(c(0, 2), 1, c(1, 2), c(1, 1), 0),
               -2 * sum(dnbinom(c(0, 2), size = 3, mu = c(1, 2), log = TRUE)))
  expect_true(fam$validmu(1) && fam$valideta(0))
  # glm with the family agrees with MASS
  skip_if_not_installed("MASS")
  dat <- nb_data()
  expect_equal(coef(glm(y ~ x1, data = dat, family = BAS:::.negbin.family(2))),
               coef(glm(y ~ x1, data = dat,
                        family = MASS::negative.binomial(2))))
  expect_error(glm(y ~ 1, family = BAS:::.negbin.family(2),
                   data = data.frame(y = -1)))
  # NB1 is approximated by quasipoisson
  expect_equal(negbin(variance = "NB1")$family, "quasipoisson")
  expect_equal(negbin(variance = "NB1")$bas.dispersion, "EB")
  # a negative binomial family with theta to estimate defaults to EB
  fit <- bas.glm(y ~ x1, data = dat, family = BAS:::.negbin.family(NA_real_),
                 betaprior = g.prior(nrow(dat)), method = "BAS",
                 modelprior = uniform())
  expect_equal(fit$family$bas.dispersion, "EB")
  expect_error(negbin(link = "sqrt"))
  expect_error(negbin(variance = "mu^2"))
})

test_that("negbin_FB integrates over theta", {
  skip_if_not_installed("MASS")
  dat <- nb_data()
  n <- nrow(dat)
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  fit <- bas.glm(y ~ ., data = dat, family = negbin_FB(),
                 betaprior = g.prior(n), modelprior = uniform(),
                 method = "BAS", control = ctl)
  # half-Cauchy(0, 1) prior on 1/theta, as a density of log(theta)
  lprior <- function(t) log(2 / pi) - t - log1p(exp(-2 * t))
  for (m in seq_along(fit$which)) {
    vars <- fit$namesx[fit$which[[m]][-1] + 1]
    f <- function(t) {
      vapply(t, function(tt) nb_logmarg(dat, vars, exp(tt), n) + lprior(tt),
             numeric(1))
    }
    opt <- optimize(f, c(-3, 8), maximum = TRUE, tol = 1e-9)
    expected <- log(integrate(function(t) exp(f(t) - opt$objective),
                              opt$maximum - 3, opt$maximum + 4,
                              rel.tol = 1e-8)$value) + opt$objective
    expect_equal(fit$logmarg[m], expected, tolerance = 1e-6, scale = 1)
    # theta is the posterior mode
    expect_equal(fit$theta[m], exp(opt$maximum), tolerance = 1e-4)
  }
  expect_equal(fit$shrinkage[lengths(fit$which) > 1],
               rep(n / (1 + n), sum(lengths(fit$which) > 1)))
  # with the mixtures of g-priors and other samplers
  set.seed(1)
  fit <- bas.glm(y ~ ., data = dat[1:60, ], family = negbin_FB(),
                 betaprior = hyper.g(3), method = "MCMC",
                 MCMC.iterations = 300, modelprior = uniform())
  expect_true(all(is.finite(fit$logmarg) & fit$theta > 0))
  nonnull <- lengths(fit$which) > 1
  expect_true(all(fit$shrinkage[nonnull] > 0 & fit$shrinkage[nonnull] < 1))
  pred <- predict(fit, type = "response", se.fit = TRUE)
  expect_true(all(is.infinite(pred$df)))
})

# glm_sampleworep.c (method = "BAS" with GROW = FALSE): updating the
# sampling probabilities, and fewer models than requested when constraints
# exclude some models
test_that("BAS sampling without replacement (GROW = FALSE)", {
  data(Pima.tr, package = "MASS")
  fit <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                 method = "BAS", GROW = FALSE, n.models = 2^6, update = 10,
                 betaprior = bic.prior(), modelprior = uniform())
  expect_equal(fit$n.models, 2^6)
  expect_equal(sum(fit$postprobs), 1)
  full <- bas.glm(type ~ ., data = Pima.tr, family = binomial(),
                  method = "BAS", betaprior = bic.prior(),
                  modelprior = uniform())
  i <- match(nb_key(fit), nb_key(full))
  expect_equal(fit$logmarg, full$logmarg[i], tolerance = 1e-8)

  # fewer models than allocated: the last variable is all but certain to be
  # included, so the probability of the models without it is exhausted
  # after 5 of the 8 models
  expect_output(
    few <- bas.glm(type ~ bmi + age + glu, data = Pima.tr,
                   family = binomial(), method = "BAS", GROW = FALSE,
                   n.models = 8, initprobs = c(1, 0.5, 0.5, 1 - 1e-12),
                   betaprior = bic.prior(), modelprior = uniform()),
    "constraints have reduced the number of models")
  expect_equal(few$n.models, 5)
  expect_equal(lengths(list(few$logmarg, few$which, few$postprobs,
                            few$deviance, few$mle, few$shrinkage, few$Q)),
               rep(5, 7))
  expect_equal(sum(few$postprobs), 1)

  # heredity: the interaction only with both main effects leaves 10 of the
  # 16 models, and exactly these are allocated (the models are counted)
  fit <- bas.glm(type ~ bmi * age + glu, data = Pima.tr,
                 family = binomial(), method = "BAS", GROW = FALSE,
                 force.heredity = TRUE, betaprior = bic.prior(),
                 modelprior = uniform())
  expect_equal(fit$n.models, 10)
  expect_equal(lengths(list(fit$logmarg, fit$which, fit$postprobs,
                            fit$deviance, fit$mle, fit$shrinkage, fit$Q)),
               rep(10, 7))
  expect_equal(sum(fit$postprobs), 1)
  grow <- bas.glm(type ~ bmi * age + glu, data = Pima.tr,
                  family = binomial(), method = "BAS",
                  force.heredity = TRUE, betaprior = bic.prior(),
                  modelprior = uniform())
  i <- match(nb_key(fit), nb_key(grow))
  expect_false(anyNA(i))
  expect_equal(fit$logmarg, grow$logmarg[i], tolerance = 1e-8)
  expect_equal(fit$postprobs, grow$postprobs[i], tolerance = 1e-8)
  expect_equal(fit$probne0, grow$probne0, tolerance = 1e-8)
  expect_equal(sum(grow$postprobs), 1)
})
