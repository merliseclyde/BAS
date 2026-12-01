context("null model in bas.glm")

# GitHub issue #112: the null model used for R2 and loglik_null was fit
# without the prior weights, and loglik_null was -0.5 * null deviance, which
# is the log-likelihood only for a binary response.  loglik_null is used by
# testBF.prior, whose log marginal likelihood is
#   0.5 * (-p log(1 + g) + z g / (1 + g)),
# with z the deviance difference between the null model and the model.

# glm for model m of a bas.glm object
# (weighted = TRUE uses the weights in data$w)
glm_model <- function(object, m, response, family, data, weighted = FALSE) {
  vars <- object$namesx[object$which[[m]][-1] + 1]
  formula <- if (length(vars) > 0) {
    reformulate(vars, response)
  } else {
    as.formula(paste(response, "~ 1"))
  }
  wts <- if (weighted) data$w else NULL
  glm(formula, data = data, family = family, weights = wts)
}

testBF_logmarg <- function(object, response, family, data, g,
                           weighted = FALSE) {
  vapply(seq_along(object$which), function(m) {
    fit <- glm_model(object, m, response, family, data, weighted)
    z <- fit$null.deviance - fit$deviance
    p <- length(object$which[[m]]) - 1
    0.5 * (-p * log(1 + g) + z * g / (1 + g))
  }, numeric(1))
}

test_that("R2 uses the weighted null deviance", {
  data(Pima.tr, package = "MASS")
  set.seed(2)
  Pima.tr$w <- sample(1:4, nrow(Pima.tr), replace = TRUE)
  fit <- bas.glm(type ~ glu + bmi + ped, data = Pima.tr, weights = w,
                 family = binomial(), betaprior = bic.prior(),
                 method = "BAS")
  R2 <- vapply(seq_along(fit$which), function(m) {
    glm_fit <- glm_model(fit, m, "type", binomial(), Pima.tr, weighted = TRUE)
    1 - glm_fit$deviance / glm_fit$null.deviance
  }, numeric(1))
  expect_equal(fit$R2, R2)
})

test_that("testBF.prior agrees with the deviance differences from glm", {
  data(Pima.tr, package = "MASS")
  set.seed(2)
  Pima.tr$w <- sample(1:4, nrow(Pima.tr), replace = TRUE)
  g <- 100
  # weighted binary and Poisson responses
  for (spec in list(list("type", binomial()), list("npreg", poisson()))) {
    fit <- bas.glm(reformulate(c("glu", "bmi", "ped", "age"), spec[[1]]),
                   data = Pima.tr, weights = w, family = spec[[2]],
                   betaprior = testBF.prior(g), method = "BAS")
    expect_equal(fit$logmarg,
                 testBF_logmarg(fit, spec[[1]], spec[[2]], Pima.tr, g,
                                weighted = TRUE))
  }
  # unweighted Poisson response
  fit <- bas.glm(npreg ~ glu + bmi + ped + age, data = Pima.tr,
                 family = poisson(), betaprior = testBF.prior(g),
                 method = "BAS")
  expect_equal(fit$logmarg,
               testBF_logmarg(fit, "npreg", poisson(), Pima.tr, g))

  # binomial counts with the number of trials
  set.seed(3)
  d <- data.frame(x1 = rnorm(50), x2 = rnorm(50))
  d$trials <- sample(3:8, 50, replace = TRUE)
  d$succ <- rbinom(50, d$trials, plogis(.3 * d$x1))
  fit <- bas.glm(cbind(succ, trials - succ) ~ x1 + x2, data = d,
                 family = binomial(), betaprior = testBF.prior(g),
                 method = "BAS")
  expect_equal(fit$logmarg,
               testBF_logmarg(fit, "cbind(succ, trials - succ)", binomial(),
                              d, g))
})

test_that("integer weights give the same results as replicated rows", {
  # for priors that do not depend on the sample size
  data(Pima.tr, package = "MASS")
  set.seed(2)
  Pima.tr$w <- sample(1:4, nrow(Pima.tr), replace = TRUE)
  replicated <- Pima.tr[rep(seq_len(nrow(Pima.tr)), Pima.tr$w), ]
  key <- function(object) sapply(object$which, paste, collapse = ",")
  for (betaprior in list(g.prior(100), testBF.prior(100), CCH(1, 2, 0),
                         EB.local())) {
    fit_w <- bas.glm(type ~ glu + bmi + ped, data = Pima.tr, weights = w,
                     family = binomial(), betaprior = betaprior,
                     method = "BAS")
    fit_r <- bas.glm(type ~ glu + bmi + ped, data = replicated,
                     family = binomial(), betaprior = betaprior,
                     method = "BAS")
    i <- match(key(fit_r), key(fit_w))
    expect_equal(fit_w$logmarg[i], fit_r$logmarg, tolerance = 1e-6)
    expect_equal(fit_w$R2[i], fit_r$R2)
    expect_equal(fit_w$postprobs[i], fit_r$postprobs, tolerance = 1e-6)
  }
})

test_that("Gamma: loglik_null on the same scale as the C code", {
  # the null model's log-likelihood equals the log marginal likelihood
  # computed in C for the null model under testBF.prior (where z = 0)
  data(Pima.tr, package = "MASS")
  fit <- bas.glm(glu ~ bmi + age, data = Pima.tr,
                 family = Gamma(link = "log"), betaprior = testBF.prior(100),
                 method = "BAS")
  null <- which(vapply(fit$which, length, integer(1)) == 1)
  expect_equal(fit$logmarg[null], 0)
})

test_that("family given as a variable inside a function", {
  # the null model evaluated the family from the call, which failed when
  # the family was a local variable
  fit_family <- function(fam) {
    data(Pima.tr, package = "MASS", envir = environment())
    bas.glm(type ~ glu + bmi, data = Pima.tr, family = fam,
            betaprior = bic.prior(), method = "BAS")
  }
  expect_no_error(fit <- fit_family(binomial()))
  expect_length(fit$which, 4)
})
