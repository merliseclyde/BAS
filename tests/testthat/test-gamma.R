context("Gamma family in bas.glm")

# GitHub issue #113: for Gamma(link = "log") the information for the linear
# predictor was the Poisson information weights * mu, and the log-likelihood
# used 1/(mu * disp) as the scale of the Gamma distribution instead of
# mu * disp.  GitHub issue #106: the dispersion is now integrated out under
# the reference prior 1/phi, with the information I = weights and the Wald
# statistic Q at unit dispersion.  The log marginal likelihoods are checked
# against a direct computation from glm():
#   g.prior:      sum(-log(2 pi y^2 / w)/2) + log(sqrt(2 pi))
#                 + lgamma((n-1)/2) + (n-1) log(2)/2 - log(sum(I)) / 2
#                 - p log(1 + g) / 2 - (n-1) log(A) / 2 + c(A)
#                 with A = D + Q/(1 + g) (the saddlepoint form) and the
#                 exact-likelihood correction c(A) = log E(exp(R(phi))),
#                 R(phi) = sum h(w/phi) + log(2 pi phi / w)/2,
#                 h(nu) = nu log(nu) - nu - lgamma(nu), phi ~ IG((n-1)/2, A/2)
#   testBF.prior: (-p log(1 + g) + z g / (1 + g)) / 2,  z = 2 (loglik - loglik_null)
# with loglik from the aic function of Gamma() at the plug-in dispersion
# deviance / sum(weights), and Q the Wald statistic for the slopes with
# the predictors centered in the information metric.

gamma_manual <- function(object, m, data, wts, g) {
  vars <- object$namesx[object$which[[m]][-1] + 1]
  formula <- if (length(vars) > 0) reformulate(vars, "glu") else glu ~ 1
  fit <- glm(formula, data = data, family = Gamma(link = "log"),
             weights = wts,
             control = glm.control(epsilon = 1e-12, maxit = 100))
  mu <- fitted(fit)
  disp <- fit$deviance / sum(wts)
  loglik <- sum(wts * dgamma(data$glu, 1 / disp, scale = mu * disp,
                             log = TRUE))
  # the log-likelihood used by the aic function of Gamma()
  expect_equal(loglik,
               -(Gamma()$aic(data$glu, 1, mu, wts, fit$deviance) - 2) / 2)
  info <- wts
  n <- length(wts)
  X <- model.matrix(fit)
  p <- ncol(X) - 1
  Q <- 0
  if (p > 0) {
    xbar <- colSums(X[, -1, drop = FALSE] * info) / sum(info)
    Xc <- sweep(X[, -1, drop = FALSE], 2, xbar)
    Q <- sum((Xc %*% coef(fit)[-1])^2 * info)
  }
  A <- fit$deviance + Q / (1 + g)
  R <- function(phi) {
    nu <- wts / phi
    sum(nu * log(nu) - nu - lgamma(nu) + 0.5 * log(2 * pi / nu))
  }
  k <- (n - 1) / 2
  cA <- log(integrate(function(x) {
    dgamma(x, k) * exp(vapply(A / (2 * x), R, numeric(1)))
  }, 0, Inf, rel.tol = 1e-12)$value)
  c(gprior = sum(-0.5 * log(2 * pi * data$glu^2 / wts)) + log(sqrt(2 * pi)) +
      lgamma((n - 1) / 2) + (n - 1) / 2 * log(2) - 0.5 * log(sum(info)) -
      0.5 * p * log(1 + g) - (n - 1) / 2 * log(A) + cA,
    loglik = loglik)
}

test_that("Gamma marginal likelihoods agree with a direct computation", {
  data(Pima.tr, package = "MASS")
  set.seed(4)
  Pima.tr$w <- sample(1:3, nrow(Pima.tr), replace = TRUE)
  g <- 50
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  for (weighted in c(FALSE, TRUE)) {
    wts <- if (weighted) Pima.tr$w else rep(1, nrow(Pima.tr))
    Pima.tr$wts <- wts
    fit <- bas.glm(glu ~ bmi + age + ped, data = Pima.tr, weights = wts,
                   family = Gamma(link = "log"), betaprior = g.prior(g),
                   method = "BAS", control = ctl)
    manual <- vapply(seq_along(fit$which), function(m) {
      gamma_manual(fit, m, Pima.tr, wts, g)
    }, numeric(2))
    expect_equal(fit$logmarg, manual["gprior", ])

    fit_bf <- bas.glm(glu ~ bmi + age + ped, data = Pima.tr, weights = wts,
                      family = Gamma(link = "log"),
                      betaprior = testBF.prior(g), method = "BAS",
                      control = ctl)
    loglik <- vapply(seq_along(fit_bf$which), function(m) {
      gamma_manual(fit_bf, m, Pima.tr, wts, g)["loglik"]
    }, numeric(1))
    null <- which(vapply(fit_bf$which, length, integer(1)) == 1)
    p <- vapply(fit_bf$which, length, integer(1)) - 1
    z <- 2 * (loglik - loglik[null])
    expect_equal(fit_bf$logmarg, 0.5 * (-p * log(1 + g) + z * g / (1 + g)))

    # coefficients and standard errors agree with glm
    full <- which(vapply(fit$which, length, integer(1)) == 4)
    glm_full <- glm(glu ~ bmi + age + ped, data = Pima.tr, weights = wts,
                    family = Gamma(link = "log"), control = ctl)
    expect_equal(fit$mle[[full]], unname(coef(glm_full)), tolerance = 1e-6)
    expect_equal(fit$mle.se[[full]], unname(sqrt(diag(vcov(glm_full)))),
                 tolerance = 1e-6)
  }
})

test_that("Gamma marginal likelihoods do not depend on the scale of Y", {
  # rescaling Y by a constant c multiplies the Gamma density by 1/c for each
  # observation, so the log marginal likelihoods change by the same constant
  # and the posterior probabilities are unchanged
  data(Pima.tr, package = "MASS")
  Pima.tr$glu100 <- Pima.tr$glu / 100
  fit <- bas.glm(glu ~ bmi + age + ped, data = Pima.tr,
                 family = Gamma(link = "log"), betaprior = g.prior(50),
                 method = "BAS")
  fit_scaled <- bas.glm(glu100 ~ bmi + age + ped, data = Pima.tr,
                        family = Gamma(link = "log"), betaprior = g.prior(50),
                        method = "BAS")
  key <- function(object) sapply(object$which, paste, collapse = ",")
  i <- match(key(fit), key(fit_scaled))
  expect_equal(fit_scaled$postprobs[i], fit$postprobs, tolerance = 1e-6)
  expect_equal(fit_scaled$logmarg[i] - fit$logmarg,
               rep(nrow(Pima.tr) * log(100), length(fit$logmarg)),
               tolerance = 1e-6)
})
