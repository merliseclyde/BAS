context("bas.glm with an unknown dispersion")
# IRLS with the Gamma and negative binomial families (non-canonical log
# link) converges linearly, and its convergence test on the deviance
# determines the coefficients to about 1e-7 with epsilon = 1e-12, so
# results that depend on the coefficients (Q, the MLEs) are checked to
# 1e-6.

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
  # predictions and their standard errors: with a fixed g (bas.lm() also
  # includes the posterior variance of g/(1 + g) with a prior on g, which
  # bas.glm() does not)
  a <- bas.lm(Y ~ ., data = Hald[, 1:5], prior = "g-prior", alpha = 13,
              modelprior = uniform())
  b <- bas.glm(Y ~ ., data = Hald[, 1:5], family = gaussian(),
               betaprior = g.prior(13), modelprior = uniform(), method = "BAS")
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

# D, Q (unit dispersion, expected information = 1), p and the fitted means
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

# For the Gamma family the dispersion is integrated out of the exact
# likelihood: brute-force integration over t = log(phi) of the
# known-dispersion marginal likelihood (Laplace approximation for the
# intercept, integral over u = 1/(1 + g) with prior density 'dens', or a
# fixed g), with the Gamma log-likelihood at phi.  Returns the log marginal
# likelihood and E(u | Y, M).
gamma_exact <- function(pt, y, dens = NULL, g = NULL, upper = 1) {
  n <- length(y)
  inner <- function(phi, j) {
    if (pt$p == 0) return(1)
    if (!is.null(g)) return((1 + g)^(-pt$p / 2) * exp(-pt$Q / (2 * phi * (1 + g))) / (1 + g)^j)
    integrate(function(u) dens(u) * u^(pt$p / 2 + j) * exp(-pt$Q * u / (2 * phi)),
              0, upper, rel.tol = 1e-12)$value
  }
  ll <- function(phi) {
    sum(dgamma(y, 1 / phi, scale = pt$mu * phi, log = TRUE)) +
      0.5 * log(2 * pi) - 0.5 * log(n / phi)
  }
  f <- function(t, j = 0) {
    vapply(t, function(tt) ll(exp(tt)) + log(inner(exp(tt), j)), numeric(1))
  }
  opt <- optimize(f, c(-6, 2), maximum = TRUE)
  I <- function(j) {
    integrate(function(t) exp(f(t, j) - opt$objective), opt$maximum - 5,
              opt$maximum + 5, rel.tol = 1e-11)$value
  }
  I0 <- I(0)
  c(logmarg = log(I0) + opt$objective, Eu = I(1) / I0)
}

test_that("Gamma marginal likelihoods agree with numerical integration", {
  dat <- gamma_data()
  n <- nrow(dat)
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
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
      gamma_exact(pt, dat$y, dens = function(u) priors[[nm]][[2]](u, pt$p),
                  upper = priors[[nm]][[3]](pt$p))
    }, numeric(2))
    # the log of the exact correction to the saddlepoint form is expanded
    # to second order in D + Q u, which is accurate to about 1e-5 here (the
    # saddlepoint form alone is off by 1 to 1.5); the expansion is the only
    # approximation, so the g-prior is checked to 1e-9 below
    expect_equal(fit$logmarg, expected["logmarg", ], tolerance = 2e-5,
                 scale = 1, label = nm)
    expect_equal(fit$shrinkage[lengths(fit$which) > 1],
                 1 - expected["Eu", lengths(fit$which) > 1],
                 tolerance = 1e-3, scale = 1, label = nm)
  }
})

test_that("Gamma shrinkage, dispersion and empirical Bayes estimates", {
  dat <- gamma_data()
  n <- nrow(dat)
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  fit <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                 betaprior = hyper.g(3), modelprior = uniform(),
                 method = "BAS", control = ctl)
  fit_eb <- bas.glm(y ~ ., data = dat, family = Gamma_EB(),
                    betaprior = hyper.g(3), modelprior = uniform(),
                    method = "BAS", control = ctl)
  expect_equal(fit$family$bas.dispersion, "FB")
  expect_equal(fit_eb$family$bas.dispersion, "EB")
  # Gamma_FB() is Gamma()
  fit_fb <- bas.glm(y ~ ., data = dat, family = Gamma_FB(),
                    betaprior = hyper.g(3), modelprior = uniform(),
                    method = "BAS", control = ctl)
  expect_equal(fit_fb$logmarg[match(model_key(fit), model_key(fit_fb))],
               fit$logmarg)
  i <- match(model_key(fit), model_key(fit_eb))
  for (m in seq_along(fit$which)) {
    pt <- gamma_parts(fit, m, dat)
    Eu <- if (pt$p > 0) 1 - fit$shrinkage[m] else 1
    expect_equal(fit$dispersion[m], (pt$D + pt$Q * Eu) / (n - 1),
                 tolerance = 1e-6)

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
    expect_equal(fit_eb$logmarg[i[m]], opt$objective, tolerance = 1e-6)
  }
  # the g-prior and local EB need no linearization: exact up to quadrature
  fit_g <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                   betaprior = g.prior(n), modelprior = uniform(),
                   method = "BAS", control = ctl)
  fit_eb <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                    betaprior = EB.local(), modelprior = uniform(),
                    method = "BAS", control = ctl)
  i <- match(model_key(fit_g), model_key(fit_eb))
  for (m in seq_along(fit_g$which)) {
    pt <- gamma_parts(fit_g, m, dat)
    expect_equal(fit_g$logmarg[m], gamma_exact(pt, dat$y, g = n)[["logmarg"]],
                 tolerance = 1e-6, scale = 1)
    if (pt$p == 0) next
    expect_equal(fit_g$shrinkage[m], n / (1 + n))
    expect_equal(fit_g$dispersion[m], (pt$D + pt$Q / (1 + n)) / (n - 1),
                 tolerance = 1e-6)
    # local EB: g = max(F - 1, 0)
    F <- (pt$Q / pt$p) / (pt$D / (n - 1 - pt$p))
    ghat <- max(F - 1, 0)
    expect_equal(fit_eb$shrinkage[i[m]], ghat / (1 + ghat), tolerance = 1e-6)
    expect_equal(fit_eb$logmarg[i[m]],
                 gamma_exact(pt, dat$y, g = ghat)[["logmarg"]],
                 tolerance = 1e-6, scale = 1)
  }
})

test_that("Gamma with prior weights and small samples", {
  set.seed(15)
  n <- 15
  X <- matrix(rnorm(n * 2), n)
  colnames(X) <- c("x1", "x2")
  w <- sample(1:3, n, replace = TRUE)
  mu <- exp(1 + 0.6 * X[, 1])
  dat <- data.frame(y = rgamma(n, shape = w, rate = w / mu), X, w = w)
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  fit <- bas.glm(y ~ x1 + x2, data = dat, weights = w,
                 family = Gamma(link = "log"), betaprior = g.prior(n),
                 modelprior = uniform(), method = "BAS", control = ctl)
  for (m in seq_along(fit$which)) {
    vars <- fit$namesx[fit$which[[m]][-1] + 1]
    f <- glm(if (length(vars)) reformulate(vars, "y") else y ~ 1,
             family = Gamma(link = "log"), data = dat, weights = w,
             control = ctl)
    p <- length(vars)
    Q <- 0
    if (p) {
      Xm <- as.matrix(dat[vars])
      Xc <- sweep(Xm, 2, colSums(w * Xm) / sum(w))
      b <- coef(f)[-1]
      Q <- drop(t(b) %*% crossprod(Xc * sqrt(w)) %*% b)
    }
    lmk <- function(t) {
      vapply(t, function(tt) {
        phi <- exp(tt)
        sum(dgamma(dat$y, w / phi, scale = fitted(f) * phi / w, log = TRUE)) +
          0.5 * log(2 * pi) - 0.5 * log(sum(w) / phi) -
          p / 2 * log1p(n) - Q / (2 * phi * (1 + n))
      }, numeric(1))
    }
    opt <- optimize(lmk, c(-8, 4), maximum = TRUE)
    expected <- log(integrate(function(t) exp(lmk(t) - opt$objective),
                              opt$maximum - 5, opt$maximum + 5,
                              rel.tol = 1e-11)$value) + opt$objective
    expect_equal(fit$logmarg[m], expected, tolerance = 1e-6, scale = 1)
  }
})

test_that("dispersion families, other priors and samplers", {
  dat <- gamma_data()
  fam <- Gamma(link = "log")
  fam$bas.dispersion <- "plugin"
  expect_error(bas.glm(y ~ ., data = dat, family = fam))
  expect_equal(gaussian_EB()$bas.dispersion, "EB")
  expect_equal(gaussian_FB()$bas.dispersion, "FB")
  expect_equal(quasipoisson_FB()$family, "quasipoisson")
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
    data = dat, family = Gamma(link = "log")))$dispersion, tolerance = 1e-4)

  # Jeffreys prior: the null model is dropped
  fit <- bas.glm(y ~ ., data = dat, family = Gamma(link = "log"),
                 betaprior = Jeffreys(), method = "BAS",
                 modelprior = uniform())
  expect_equal(length(fit$dispersion), fit$n.models)
  expect_true(all(lengths(fit$which) > 1))

  # every sampler, both methods; models with zero prior probability dropped
  for (method in c("BAS", "MCMC", "MCMC+BAS", "deterministic")) {
    for (fam in list(Gamma(link = "log"), Gamma_EB())) {
      set.seed(1)
      fit <- bas.glm(y ~ ., data = dat, family = fam,
                     betaprior = robust(), method = method, n.models = 8,
                     MCMC.iterations = 500,
                     modelprior = tr.beta.binomial(1, 1, 2))
      expect_equal(length(fit$dispersion), fit$n.models)
      expect_true(all(is.finite(fit$dispersion) & fit$dispersion > 0))
      expect_true(all(fit$shrinkage >= 0 & fit$shrinkage <= 1))
    }
  }
  # predictions with the EB dispersion use a normal posterior
  fit <- bas.glm(y ~ ., data = dat, family = Gamma_EB(),
                 betaprior = hyper.g(3), method = "BAS",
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

# GitHub issue #15: quasi-Poisson.  The Poisson fit with an unknown
# dispersion; the extended quasi-likelihood
#   -sum log(2 pi phi V(y) / w)/2 - D/(2 phi),  V(y) = y + 1/6,
# is the likelihood, so the closed form in g is exact apart from the ILA.
count_data <- function(n = 80, phi = 3) {
  set.seed(15)
  X <- matrix(rnorm(n * 3), n)
  colnames(X) <- paste0("x", 1:3)
  mu <- exp(1.5 + 0.4 * X[, 1] - 0.25 * X[, 2])
  data.frame(y = rnbinom(n, size = mu / (phi - 1), mu = mu), X)
}

test_that("quasi-Poisson marginal likelihoods, shrinkage and dispersion", {
  dat <- count_data()
  n <- nrow(dat)
  ctl <- glm.control(epsilon = 1e-12, maxit = 100)
  lC <- sum(-0.5 * log(2 * pi * (dat$y + 1 / 6)))
  lK <- lC + 0.5 * log(2 * pi) + lgamma((n - 1) / 2) + (n - 1) / 2 * log(2)
  parts <- function(object, m) {
    vars <- object$namesx[object$which[[m]][-1] + 1]
    f <- glm(if (length(vars)) reformulate(vars, "y") else y ~ 1,
             family = poisson(), data = dat, control = ctl)
    mu <- fitted(f)
    Q <- 0
    if (length(vars)) {
      Xm <- as.matrix(dat[vars])
      Xc <- sweep(Xm, 2, colSums(mu * Xm) / sum(mu))
      b <- coef(f)[-1]
      Q <- drop(t(b) %*% crossprod(Xc * sqrt(mu)) %*% b)
    }
    list(D = deviance(f), Q = Q, p = length(vars), Ja = sum(mu), fit = f)
  }
  fit <- bas.glm(y ~ ., data = dat, family = quasipoisson(),
                 betaprior = hyper.g(3), modelprior = uniform(),
                 method = "BAS", control = ctl)
  fit_g <- bas.glm(y ~ ., data = dat, family = quasipoisson(),
                   betaprior = g.prior(n), modelprior = uniform(),
                   method = "BAS", control = ctl)
  fit_p <- bas.glm(y ~ ., data = dat, family = poisson(),
                   betaprior = g.prior(n), modelprior = uniform(),
                   method = "BAS", control = ctl)
  expect_equal(fit$family$bas.dispersion, "FB")
  ig <- match(model_key(fit), model_key(fit_g))
  ip <- match(model_key(fit), model_key(fit_p))
  for (m in seq_along(fit$which)) {
    pt <- parts(fit, m)
    # the same fit as for the Poisson family
    expect_equal(fit$deviance[m], pt$D, tolerance = 1e-8)
    expect_equal(fit$Q[m], fit_p$Q[ip[m]], tolerance = 1e-8)
    expect_equal(fit$mle[[m]], fit_p$mle[[ip[m]]], tolerance = 1e-8)
    # standard errors with the Pearson estimate of the dispersion, as glm
    qfit <- glm(formula(pt$fit), family = quasipoisson(), data = dat,
                control = ctl)
    expect_equal(fit$mle.se[[m]], unname(sqrt(diag(vcov(qfit)))),
                 tolerance = 1e-6)
    base <- lK - 0.5 * log(pt$Ja)
    # g-prior: closed form
    A <- pt$D + pt$Q / (1 + n)
    expect_equal(fit_g$logmarg[ig[m]],
                 base - pt$p / 2 * log1p(n) * (pt$p > 0) - (n - 1) / 2 * log(A),
                 tolerance = 1e-9, scale = 1)
    # hyper-g: integral over u with density u^(-1/2)/2
    if (pt$p == 0) {
      expect_equal(fit$logmarg[m], base - (n - 1) / 2 * log(pt$D),
                   tolerance = 1e-9, scale = 1)
      next
    }
    k <- function(u, j) {
      0.5 * u^((pt$p - 1) / 2 + j) * (1 + pt$Q / pt$D * u)^(-(n - 1) / 2)
    }
    I0 <- integrate(k, 0, 1, j = 0, rel.tol = 1e-12)$value
    Eu <- integrate(k, 0, 1, j = 1, rel.tol = 1e-12)$value / I0
    expect_equal(fit$logmarg[m], base - (n - 1) / 2 * log(pt$D) + log(I0),
                 tolerance = 1e-9, scale = 1)
    expect_equal(fit$shrinkage[m], 1 - Eu, tolerance = 1e-8)
    expect_equal(fit$dispersion[m], (pt$D + pt$Q * Eu) / (n - 1),
                 tolerance = 1e-8)
  }

  # EB: maximizes the known-dispersion marginal likelihood with the extended
  # quasi-likelihood at phi
  fit_eb <- bas.glm(y ~ ., data = dat, family = quasipoisson_EB(),
                    betaprior = hyper.g(3), modelprior = uniform(),
                    method = "BAS", control = ctl)
  full <- which(lengths(fit_eb$which) == 4)
  pt <- parts(fit_eb, full)
  lm <- function(lphi) {
    phi <- exp(lphi)
    lC - n / 2 * log(phi) - pt$D / (2 * phi) + 0.5 * log(2 * pi) -
      0.5 * log(pt$Ja / phi) +
      log(integrate(function(u) 0.5 * u^(-0.5) * u^(pt$p / 2) *
                      exp(-pt$Q * u / (2 * phi)), 0, 1, rel.tol = 1e-12)$value)
  }
  opt <- optimize(lm, c(-3, 4), maximum = TRUE, tol = 1e-10)
  expect_equal(fit_eb$dispersion[full], exp(opt$maximum), tolerance = 1e-5)
  expect_equal(fit_eb$logmarg[full], opt$objective, tolerance = 1e-8)

  # overdispersion lowers the evidence relative to the Poisson model
  expect_true(all(fit_g$logmarg[ig] - fit_g$logmarg[model_key(fit_g) == "0"] <
                    fit_p$logmarg[ip] - fit_p$logmarg[model_key(fit_p) == "0"] + 1e-8))

  # AIC/BIC use the extended quasi-likelihood at the plug-in dispersion
  fit_bic <- bas.glm(y ~ ., data = dat, family = quasipoisson(),
                     betaprior = bic.prior(), modelprior = uniform(),
                     method = "BAS", control = ctl)
  pt <- parts(fit_bic, full <- which(lengths(fit_bic$which) == 4))
  disp <- pt$D / n
  expect_equal(fit_bic$logmarg[full],
               lC - n / 2 * log(disp) - pt$D / (2 * disp) - 3 / 2 * log(n),
               tolerance = 1e-8, scale = 1)

  # predictions: negative binomial draws for a dispersion above 1
  pred <- predict(fit, type = "response", se.fit = TRUE, estimator = "HPM")
  set.seed(5)
  ci <- confint(pred, parm = "pred")
  expect_true(all(ci[, 1] <= ci[, 3] & ci[, 3] <= ci[, 2]))
  expect_true(all(ci == round(ci) | col(ci) == 3))
  # with a dispersion below 1 the draws are Poisson
  dat$y <- rpois(n, exp(1 + 0.2 * dat$x1))
  fit <- bas.glm(y ~ x1, data = dat, family = quasipoisson(),
                 betaprior = g.prior(n), modelprior = uniform(),
                 method = "BAS")
  pred <- predict(fit, type = "response", se.fit = TRUE, estimator = "HPM")
  pred$dispersion <- rep(0.5, length(pred$dispersion))
  ci <- confint(pred, parm = "pred")
  expect_true(all(ci[, 1] <= ci[, 2]))
  expect_error(bas.glm(y ~ x1, data = dat, family = quasipoisson(link = "sqrt")))
})
