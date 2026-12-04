context("bas.glm with an unknown dispersion")

# GitHub issue #106.  For the Gamma and gaussian families the dispersion phi
# is integrated out under the reference prior 1/phi (dispersion =
# "integrate") or estimated by marginal maximum likelihood (dispersion =
# "EB").  With phi integrated out the marginal likelihood is
#   p(Y | M, g) = K(Y) I_alpha^(-1/2) (1 + g)^(-p/2) (D + Q/(1 + g))^(-(n-1)/2)
# with the deviance D, Wald statistic Q and information I at unit dispersion,
# which for the gaussian family is exactly the marginal likelihood of
# bas.lm() (Liang et al. 2008).

model_key <- function(object) sapply(object$which, paste, collapse = ",")

test_that("gaussian bas.glm agrees with bas.lm", {
  data(Hald)
  set.seed(2)
  Hald$w <- sample(1:3, nrow(Hald), replace = TRUE)
  priors <- list(
    list("g-prior", g.prior(13), 13),
    list("hyper-g", hyper.g(3), 3),
    list("hyper-g-n", hyper.g.n(3, 13), 3),
    list("EB-local", EB.local(), NULL)
  )
  for (weighted in c(FALSE, TRUE)) {
    wts <- if (weighted) Hald$w else rep(1, nrow(Hald))
    Hald$wts <- wts
    for (pr in priors) {
      a <- bas.lm(Y ~ X1 + X2 + X3 + X4, data = Hald, weights = wts,
                  prior = pr[[1]], alpha = pr[[3]], modelprior = uniform())
      b <- bas.glm(Y ~ X1 + X2 + X3 + X4, data = Hald, weights = wts,
                   family = gaussian(), betaprior = pr[[2]],
                   modelprior = uniform(), method = "BAS")
      ka <- model_key(a)
      kb <- model_key(b)
      i <- match(ka, kb)
      expect_equal(b$logmarg[i] - b$logmarg[kb == "0"],
                   a$logmarg - a$logmarg[ka == "0"], tolerance = 1e-8)
      expect_equal(b$postprobs[i], a$postprobs, tolerance = 1e-8)
      expect_equal(b$shrinkage[i][ka != "0"], a$shrinkage[ka != "0"],
                   tolerance = 1e-8)
      # the dispersion is the scale SSY (1 - shrinkage R2)/(n - 1) used by
      # predict.bas for bas.lm
      ssy <- sum(wts * (Hald$Y - weighted.mean(Hald$Y, wts))^2)
      expect_equal(b$dispersion[i][ka != "0"],
                   (ssy * (1 - a$shrinkage * a$R2) / (nrow(Hald) - 1))[ka != "0"],
                   tolerance = 1e-8)
      # the MLEs of the slopes and their standard errors are those of lm
      expect_equal(lapply(b$mle[i], `[`, -1), lapply(a$mle, `[`, -1),
                   tolerance = 1e-8)
      expect_equal(lapply(b$mle.se[i], `[`, -1), lapply(a$mle.se, `[`, -1),
                   tolerance = 1e-8)
    }
  }
  # predictions and their standard errors
  a <- bas.lm(Y ~ ., data = Hald[, 1:5], prior = "hyper-g", alpha = 3,
              modelprior = uniform())
  b <- bas.glm(Y ~ ., data = Hald[, 1:5], family = gaussian(),
               betaprior = hyper.g(3), modelprior = uniform(), method = "BAS")
  for (est in c("BMA", "HPM", "MPM", "BPM")) {
    pa <- predict(a, estimator = est, se.fit = TRUE)
    pb <- predict(b, estimator = est, se.fit = TRUE)
    expect_equal(as.vector(pb$fit), as.vector(pa$fit), tolerance = 1e-8)
    expect_equal(as.vector(pb$se.fit), as.vector(pa$se.fit), tolerance = 1e-7)
  }
  set.seed(3)
  ci <- confint(predict(b, estimator = "HPM", se.fit = TRUE))
  expect_true(all(ci[, 1] < ci[, 3] & ci[, 3] < ci[, 2]))
})

# Gamma data for the remaining tests
gamma_data <- function(n = 40) {
  set.seed(106)
  X <- matrix(rnorm(n * 3), n)
  colnames(X) <- paste0("x", 1:3)
  mu <- exp(1 + 0.6 * X[, 1] - 0.3 * X[, 2])
  data.frame(y = rgamma(n, shape = 4, rate = 4 / mu), X)
}

# D, Q (unit dispersion, expected information = 1) and p for a model
gamma_parts <- function(object, m, dat) {
  vars <- object$namesx[object$which[[m]][-1] + 1]
  fit <- glm(if (length(vars)) reformulate(vars, "y") else y ~ 1,
             family = Gamma(link = "log"), data = dat,
             control = glm.control(epsilon = 1e-12, maxit = 100))
  Q <- 0
  if (length(vars)) {
    Xc <- scale(as.matrix(dat[vars]), scale = FALSE)
    b <- coef(fit)[-1]
    Q <- drop(t(b) %*% crossprod(Xc) %*% b)
  }
  list(D = deviance(fit), Q = Q, p = length(vars), mu = fitted(fit))
}

test_that("Gamma marginal likelihoods agree with numerical integration", {
  dat <- gamma_data()
  n <- nrow(dat)
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  lK <- sum(-0.5 * log(2 * pi * dat$y^2)) + 0.5 * log(2 * pi) +
    lgamma((n - 1) / 2) + (n - 1) / 2 * log(2) - 0.5 * log(n)
  # prior densities on u = 1/(1 + g) and the upper limit of their support
  priors <- list(
    hyper.g = list(hyper.g(3), function(u, p) 0.5 * u^(-0.5), function(p) 1),
    CCH = list(CCH(1, 2, 0.5), function(u, p) {
      u^(-0.5) * exp(-0.25 * u) /
        integrate(function(z) z^(-0.5) * exp(-0.25 * z), 0, 1)$value
    }, function(p) 1),
    beta.prime = list(beta.prime(n), function(u, p) {
      dbeta(u, 0.25, (n - p - 1.5) / 2)
    }, function(p) 1),
    robust = list(robust(n), function(u, p) {
      0.5 * u^(-0.5) / sqrt((p + 1) / (n + 1))
    }, function(p) (p + 1) / (n + 1)),
    TG = list(TG(2), function(u, p) rep(1, length(u)), function(p) 1),
    hyper.g.n = list(hyper.g.n(3, n), function(u, p) {
      g <- 1 / u - 1
      (3 - 2) / (2 * n) * (1 + g / n)^(-3 / 2) / u^2
    }, function(p) 1),
    intrinsic = list(intrinsic(n = n), function(u, p) {
      g <- 1 / u - 1
      w <- n / ((p + 1) * g)
      ifelse(w < 1, dbeta(pmin(w, 1), 0.5, 0.5) * n / ((p + 1) * g^2) / u^2, 0)
    }, function(p) (p + 1) / (n + p + 1))
  )
  for (nm in names(priors)) {
    fit <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                   betaprior = priors[[nm]][[1]], modelprior = uniform(),
                   method = "BAS", control = ctl)
    expected <- vapply(seq_along(fit$which), function(m) {
      pt <- gamma_parts(fit, m, dat)
      if (pt$p == 0) return(lK - (n - 1) / 2 * log(pt$D))
      f <- function(u) {
        exp(pt$p / 2 * log(u) - (n - 1) / 2 * (log(pt$D + pt$Q * u) - log(pt$D)) +
              log(priors[[nm]][[2]](u, pt$p)))
      }
      lK - (n - 1) / 2 * log(pt$D) +
        log(integrate(f, 0, priors[[nm]][[3]](pt$p), rel.tol = 1e-12,
                      subdivisions = 1000)$value)
    }, numeric(1))
    expect_equal(fit$logmarg, expected, tolerance = 1e-9, label = nm)
  }
})

test_that("Gamma shrinkage, dispersion and empirical Bayes estimates", {
  dat <- gamma_data()
  n <- nrow(dat)
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  fit <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                 betaprior = hyper.g(3), modelprior = uniform(),
                 method = "BAS", control = ctl)
  fit_eb <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                    betaprior = hyper.g(3), modelprior = uniform(),
                    method = "BAS", control = ctl, dispersion = "EB")
  expect_equal(fit$family$bas.dispersion, "integrate")
  expect_equal(fit_eb$family$bas.dispersion, "EB")
  i <- match(model_key(fit), model_key(fit_eb))
  for (m in seq_along(fit$which)) {
    pt <- gamma_parts(fit, m, dat)
    # E(u | Y, M) for the posterior of u proportional to
    # u^(p/2) (D + Q u)^(-(n-1)/2) u^(-1/2)
    if (pt$p > 0) {
      k <- function(u, j) u^((pt$p - 1) / 2 + j) * (1 + pt$Q / pt$D * u)^(-(n - 1) / 2)
      Eu <- integrate(k, 0, 1, j = 1, rel.tol = 1e-12)$value /
        integrate(k, 0, 1, j = 0, rel.tol = 1e-12)$value
      expect_equal(fit$shrinkage[m], 1 - Eu, tolerance = 1e-8)
    } else {
      Eu <- 1
    }
    expect_equal(fit$dispersion[m], (pt$D + pt$Q * Eu) / (n - 1),
                 tolerance = 1e-8)

    # EB: phi maximizes the known-dispersion marginal likelihood with the
    # Gamma log-likelihood at phi
    lm <- function(lphi) {
      phi <- exp(lphi)
      ll <- sum(dgamma(dat$y, 1 / phi, scale = pt$mu * phi, log = TRUE))
      I <- 0
      if (pt$p > 0) {
        I <- log(integrate(function(u) {
          0.5 * u^(-0.5) * u^(pt$p / 2) * exp(-pt$Q * u / (2 * phi))
        }, 0, 1, rel.tol = 1e-12)$value)
      }
      ll + 0.5 * log(2 * pi) - 0.5 * log(n / phi) + I
    }
    opt <- optimize(lm, c(-6, 2), maximum = TRUE, tol = 1e-10)
    expect_equal(fit_eb$dispersion[i[m]], exp(opt$maximum), tolerance = 1e-5)
    expect_equal(fit_eb$logmarg[i[m]], opt$objective, tolerance = 1e-8)
  }
  # g.prior and EB.local have closed forms
  fit_g <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                   betaprior = g.prior(n), modelprior = uniform(),
                   method = "BAS", control = ctl)
  fit_eb <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                    betaprior = EB.local(), modelprior = uniform(),
                    method = "BAS", control = ctl)
  i <- match(model_key(fit_g), model_key(fit_eb))
  for (m in seq_along(fit_g$which)) {
    pt <- gamma_parts(fit_g, m, dat)
    if (pt$p == 0) next
    expect_equal(fit_g$shrinkage[m], n / (1 + n))
    expect_equal(fit_g$dispersion[m], (pt$D + pt$Q / (1 + n)) / (n - 1),
                 tolerance = 1e-8)
    # local EB: g = max(F - 1, 0)
    F <- (pt$Q / pt$p) / (pt$D / (n - 1 - pt$p))
    ghat <- max(F - 1, 0)
    expect_equal(fit_eb$shrinkage[i[m]], ghat / (1 + ghat), tolerance = 1e-8)
    expect_equal(fit_eb$logmarg[i[m]] - fit_g$logmarg[m],
                 -pt$p / 2 * (log1p(ghat) - log1p(n)) -
                   (n - 1) / 2 * (log(pt$D + pt$Q / (1 + ghat)) -
                                    log(pt$D + pt$Q / (1 + n))),
                 tolerance = 1e-8)
  }
})

test_that("dispersion argument, other priors and samplers", {
  dat <- gamma_data()
  expect_error(bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                       dispersion = "plugin"))
  # the binomial and Poisson families have no dispersion
  data(Pima.tr, package = "MASS")
  fit <- bas.glm(type ~ bmi + age, data = Pima.tr, family = binomial(),
                 method = "BAS", modelprior = uniform())
  expect_null(fit$dispersion)
  expect_null(fit$family$bas.dispersion)

  # AIC/BIC and test-based Bayes factors keep the plug-in log-likelihood;
  # the dispersion is not estimated (predict uses the Pearson estimate)
  fit <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                 betaprior = bic.prior(), method = "BAS",
                 modelprior = uniform())
  expect_true(all(is.na(fit$dispersion)))
  full <- which(lengths(fit$which) == 4)
  glm_full <- glm(y ~ ., data = dat, family = Gamma(link = "log"))
  pred <- predict(fit, estimator = "HPM", se.fit = TRUE)
  expect_equal(pred$dispersion, summary(glm(
    reformulate(fit$namesx[fit$which[[which.max(fit$postprobs)]][-1] + 1], "y"),
    data = dat, family = Gamma(link = "log")))$dispersion, tolerance = 1e-6)

  # Jeffreys prior: the null model is dropped
  fit <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                 betaprior = Jeffreys(), method = "BAS",
                 modelprior = uniform())
  expect_equal(length(fit$dispersion), fit$n.models)
  expect_true(all(lengths(fit$which) > 1))

  # every sampler, both methods; models with zero prior probability dropped
  for (method in c("BAS", "MCMC", "MCMC+BAS", "deterministic")) {
    for (dispersion in c("integrate", "EB")) {
      set.seed(1)
      fit <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                     betaprior = robust(), method = method,
                     dispersion = dispersion, n.models = 8,
                     MCMC.iterations = 500,
                     modelprior = tr.beta.binomial(1, 1, 2))
      expect_equal(length(fit$dispersion), fit$n.models)
      expect_true(all(is.finite(fit$dispersion) & fit$dispersion > 0))
      expect_true(all(fit$shrinkage >= 0 & fit$shrinkage <= 1))
    }
  }
  # predictions with the EB dispersion use a normal posterior
  fit <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                 betaprior = hyper.g(3), method = "BAS", dispersion = "EB",
                 modelprior = uniform())
  pred <- predict(fit, se.fit = TRUE, estimator = "HPM")
  expect_true(all(is.infinite(pred$df)))
  set.seed(4)
  ci <- confint(pred)
  expect_true(all(ci[, 1] < ci[, 2]))

  # the beta-prime prior is improper for p >= n - 1.5
  small <- dat[1:4, ]
  fit <- bas.glm(y ~ ., data = small, family = Gamma(link = "log"),
                 betaprior = beta.prime(), method = "BAS",
                 modelprior = uniform())
  expect_true(all(fit$postprobs[lengths(fit$which) == 4] == 0))
})
