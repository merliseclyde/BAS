context("coefficients = FALSE: models stored without their coefficients")

# GitHub issue #20: with coefficients = FALSE, bas.lm() and bas.glm() do not
# store the MLEs and standard errors of each model, and coef(), predict(),
# fitted() and confint() compute them again for the models they use (by
# default the top models with posterior probability 0.999, at most 10000)

data(UScrime, package = "MASS")
UScrime[, -2] <- log(UScrime[, -2])
pima <- MASS::Pima.tr

same_summaries <- function(a, b, tol) {
  expect_null(b$mle)
  expect_null(b$mle.se)
  expect_false(is.null(a$mle))
  expect_equal(a$logmarg, b$logmarg, tolerance = tol)
  expect_equal(a$shrinkage, b$shrinkage, tolerance = tol)
  expect_equal(a$which, b$which)
  n <- a$n.models
  ca <- coef(a)
  cb <- coef(b, n.models = n)
  expect_equal(ca$postmean, cb$postmean, tolerance = tol)
  expect_equal(ca$postsd, cb$postsd, tolerance = tol)
  # confint() simulates from the mixture
  set.seed(2); ia <- confint(ca)
  set.seed(2); ib <- confint(cb)
  expect_equal(ia, ib, tolerance = tol)
  pa <- predict(a, se.fit = TRUE)
  pb <- predict(b, top = n, se.fit = TRUE)
  expect_equal(pa$fit, pb$fit, tolerance = tol)
  expect_equal(pa$se.bma.fit, pb$se.bma.fit, tolerance = tol)
  expect_equal(fitted(a, estimator = "HPM"), fitted(b, estimator = "HPM"),
               tolerance = tol)
  expect_equal(predict(a, estimator = "BPM")$fit,
               predict(b, estimator = "BPM", top = n)$fit, tolerance = tol)
  expect_equal(coef(a, estimator = "MPM")$postmean,
               coef(b, estimator = "MPM")$postmean, tolerance = tol)
}

test_that("bas.lm gives the same results without stored coefficients", {
  for (method in c("BAS", "MCMC", "MCMC+BAS", "deterministic")) {
    set.seed(1)
    a <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", alpha = 47,
                method = method, n.models = 500, MCMC.iterations = 2000)
    set.seed(1)
    b <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", alpha = 47,
                method = method, n.models = 500, MCMC.iterations = 2000,
                coefficients = FALSE)
    same_summaries(a, b, 1e-10)
  }
  # zero weights (the models are refit to the observations with positive
  # weights, centered at their weighted means)
  w <- rep(c(0, 1, 2), length.out = nrow(UScrime))
  set.seed(1)
  a <- bas.lm(y ~ ., data = UScrime, prior = "BIC", weights = w,
              n.models = 300)
  set.seed(1)
  b <- bas.lm(y ~ ., data = UScrime, prior = "BIC", weights = w,
              n.models = 300, coefficients = FALSE)
  same_summaries(a, b, 1e-10)
})

test_that("bas.glm gives the same results without stored coefficients", {
  for (method in c("BAS", "MCMC", "MCMC+BAS", "deterministic")) {
    set.seed(1)
    a <- bas.glm(type ~ ., data = pima, family = binomial(),
                 betaprior = CCH(1, 2, 0), method = method,
                 MCMC.iterations = 2000)
    set.seed(1)
    b <- bas.glm(type ~ ., data = pima, family = binomial(),
                 betaprior = CCH(1, 2, 0), method = method,
                 MCMC.iterations = 2000, coefficients = FALSE)
    # IRLS is fit from different starting values
    same_summaries(a, b, 1e-6)
  }
  # Poisson with an offset and zero weights, gaussian with a dispersion
  set.seed(3)
  d <- data.frame(y = rpois(60, 3), x1 = rnorm(60), x2 = rnorm(60),
                  x3 = rnorm(60), t = runif(60, 1, 2))
  w <- rep(c(0, 1, 1), length.out = 60)
  set.seed(4)
  a <- bas.glm(y ~ x1 + x2 + x3, data = d, family = poisson(),
               offset = log(d$t), weights = w, betaprior = bic.prior())
  set.seed(4)
  b <- bas.glm(y ~ x1 + x2 + x3, data = d, family = poisson(),
               offset = log(d$t), weights = w, betaprior = bic.prior(),
               coefficients = FALSE)
  same_summaries(a, b, 1e-6)
  set.seed(4)
  a <- bas.glm(x1 ~ x2 + x3, data = d, family = gaussian(),
               betaprior = g.prior(60))
  set.seed(4)
  b <- bas.glm(x1 ~ x2 + x3, data = d, family = gaussian(),
               betaprior = g.prior(60), coefficients = FALSE)
  same_summaries(a, b, 1e-6)
})

test_that("by default the top models with probability 0.999 are refit", {
  set.seed(5)
  b <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", alpha = 47,
              n.models = 2^15, coefficients = FALSE)
  pp <- sort(b$postprobs, decreasing = TRUE)
  k <- which(cumsum(pp) >= 0.999)[1]
  expect_equal(coef(b)$n.models, k)
  expect_equal(BAS:::.n.models.refit(b, max.models = 10), 10)
  set.seed(5)
  a <- bas.lm(y ~ ., data = UScrime, prior = "g-prior", alpha = 47,
              n.models = 2^15)
  # within the posterior probability left out
  expect_equal(coef(a)$postmean, coef(b)$postmean, tolerance = 0.01)
  expect_equal(fitted(a), fitted(b), tolerance = 0.01)
  # list2matrix.bas() computes the coefficients that it needs
  expect_equal(list2matrix.bas(a, "mle", 1:5),
               list2matrix.bas(b, "mle", 1:5))
  expect_equal(list2matrix.bas(a, "mle.se", 1:5),
               list2matrix.bas(b, "mle.se", 1:5))
})

test_that("coefficients must be TRUE or FALSE", {
  expect_error(bas.lm(y ~ ., data = UScrime, coefficients = NA),
               "coefficients")
  expect_error(bas.glm(type ~ ., data = pima, family = binomial(),
                       coefficients = "no"), "coefficients")
  # an object without the information to refit
  b <- bas.lm(y ~ ., data = UScrime, n.models = 10, coefficients = FALSE)
  b$fit.control <- NULL
  expect_error(coef(b), "were not stored")
})

test_that("the samplers store coefficients again after coefficients = FALSE", {
  b <- bas.glm(type ~ ., data = pima, family = binomial(), n.models = 10,
               coefficients = FALSE)
  expect_null(b$mle)
  a <- bas.lm(y ~ ., data = UScrime, n.models = 10)
  expect_false(is.null(a$mle))
  expect_false(is.null(a$mle[[10]]))
})
