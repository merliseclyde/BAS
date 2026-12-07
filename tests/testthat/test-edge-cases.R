context("edge cases in bas.lm, bas.glm and bayesglm.fit")

# paths that the other tests did not reach (coverage review for GitHub
# issue #20)

data(UScrime, package = "MASS")
data(Hald)
pima <- MASS::Pima.tr

test_that("unsupported GLM families and links give errors", {
  set.seed(1)
  d <- data.frame(y = rgamma(30, 2), x = rnorm(30))
  expect_error(bas.glm(type ~ ., data = pima, family = binomial("probit")),
               "Only logit link")
  expect_error(bas.glm(y ~ x, data = d, family = Gamma("inverse")),
               "Only log link")
  expect_error(bas.glm(y ~ x, data = d, family = gaussian("log")),
               "Only identity link")
  expect_error(bas.glm(y ~ x, data = d, family = inverse.gaussian()),
               "not implemented")
  X <- cbind(1, as.matrix(pima[, 1:7]))
  expect_error(bayesglm.fit(X, pima$type, family = binomial("probit")),
               "Only logit link")
  expect_error(bayesglm.fit(X, d$y[1:5], family = gaussian()),
               "not implemented")
})

test_that("bayesglm.fit implements the information criteria only", {
  X <- cbind(1, as.matrix(pima[, 1:7]))
  y <- as.numeric(pima$type == "Yes")
  # g.prior() crashed R and the others gave obscure errors
  for (pr in list(g.prior(100), EB.local(), CCH(1, 2, 0))) {
    expect_error(bayesglm.fit(X, y, coefprior = pr), "only implements")
  }
  # the BIC penalty without n is log(n), not n
  expect_equal(bayesglm.fit(X, y, coefprior = bic.prior())$logmarglik,
               bayesglm.fit(X, y, coefprior = bic.prior(200))$logmarglik)
  # a character response is coded as a factor, with the first level 0
  expect_equal(bayesglm.fit(X, as.character(pima$type))$coefficients,
               bayesglm.fit(X, y)$coefficients)
  # Poisson regression, as glm()
  set.seed(2)
  dp <- data.frame(y = rpois(50, 4), x = rnorm(50))
  fp <- bayesglm.fit(cbind(1, dp$x), dp$y, family = poisson(),
                     coefprior = aic.prior())
  expect_equal(fp$coefficients,
               unname(coef(glm(y ~ x, data = dp, family = poisson()))),
               tolerance = 1e-6)
  # a rank deficient design: the aliased column has coefficient and
  # standard error 0 (the standard error was not set)
  fr <- bayesglm.fit(cbind(X, X[, 2]), y)
  expect_equal(fr$rank, 8)
  expect_equal(fr$se[9], 0)
  expect_equal(fr$se[1:8],
               unname(summary(glm(y ~ X - 1, family = binomial()))$coefficients[, 2]),
               tolerance = 1e-6)
})

test_that("initprobs may be given by name in bas.glm", {
  for (ip in c("eplogp", "marg-eplogp", "uniform", "Uniform")) {
    set.seed(3)
    f <- bas.glm(type ~ ., data = pima, family = binomial(), initprobs = ip,
                 betaprior = bic.prior(), n.models = 2^7)
    expect_true(all(is.finite(f$logmarg)))
  }
  # a two column binomial response
  pb <- data.frame(s = rbinom(40, 5, 0.4), x1 = rnorm(40), x2 = rnorm(40))
  fb <- bas.glm(cbind(s, 5 - s) ~ x1 + x2, data = pb, family = binomial(),
                initprobs = "marg-eplogp", betaprior = bic.prior())
  expect_equal(fb$n.models, 4)
  fp <- bas.glm(s ~ x1 + x2, data = pb, family = poisson(),
                initprobs = "marg-eplogp", betaprior = bic.prior())
  expect_equal(fp$n.models, 4)
  # the two spellings of uniform
  set.seed(3)
  f1 <- bas.glm(type ~ ., data = pima, family = binomial(),
                initprobs = "Uniform", betaprior = bic.prior())
  set.seed(3)
  f2 <- bas.glm(type ~ ., data = pima, family = binomial(),
                initprobs = "uniform", betaprior = bic.prior())
  expect_equal(f1$probne0, f2$probne0)
})

test_that("bas.lm without pivoting flags rank deficient models", {
  # a constant predictor is zero after centering
  d <- UScrime[, c("y", "M", "Ed")]
  d$k <- 1
  expect_warning(f <- bas.lm(log(y) ~ ., data = d, pivot = FALSE,
                             modelprior = uniform()),
                 "contain NA")
  expect_true(f$rank_deficient)
  with_k <- vapply(f$which, function(w) 3 %in% w, TRUE)
  expect_true(all(is.na(f$logmarg[with_k])))
  expect_false(any(is.na(f$logmarg[!with_k])))
  # as many coefficients as observations: no residual degrees of freedom
  expect_warning(g <- bas.lm(Y ~ ., data = Hald[1:4, ], pivot = FALSE,
                             modelprior = uniform()))
  expect_equal(g$n.models, 16)
})

test_that("saturated models under the hyper-g prior", {
  # with as many coefficients as observations the Bayes factor is 1 and the
  # shrinkage is the prior mean of g/(1 + g), 2/alpha
  expect_warning(
    f <- bas.lm(Y ~ ., data = Hald[1:5, ], prior = "hyper-g", alpha = 3,
                modelprior = uniform()),
    "recommended for p > n")
  full <- which(f$size == 5)
  expect_equal(f$shrinkage[full], 2 / 3)
})

test_that("BAS without growing vectors stops when all models are sampled", {
  # the last variable is all but certain to be included, so the probability
  # of the models without it is exhausted before n.models are sampled
  p <- ncol(Hald)
  f <- bas.lm(Y ~ ., data = Hald, GROW = FALSE, n.models = 2^(p - 1),
              initprobs = c(1, 0.5, 0.5, 0.5, 1 - 1e-12))
  expect_lt(f$n.models, 2^(p - 1))
  expect_equal(sum(f$postprobs), 1)
})

test_that("bas.glm MCMC without growing vectors, with thinning", {
  set.seed(5)
  f <- bas.glm(type ~ ., data = pima, family = binomial(), method = "MCMC",
               GROW = FALSE, MCMC.iterations = 1000, thin = 3,
               betaprior = bic.prior())
  expect_equal(anyDuplicated(lapply(f$which, sort)), 0)
})

test_that("MCMC+BAS starting from the full model", {
  set.seed(4)
  f <- bas.lm(Y ~ ., data = Hald, method = "MCMC+BAS", n.models = 2^4,
              MCMC.iterations = 500, initial_model = rep(1, 5))
  expect_equal(f$n.models, 2^4)
  set.seed(4)
  g <- bas.glm(type ~ ., data = pima, family = binomial(),
               method = "MCMC+BAS", MCMC.iterations = 500,
               initial_model = rep(1, 8), betaprior = bic.prior())
  expect_equal(g$n.models, 2^7)
})

test_that("1F1 and 2F1 special cases", {
  # 1F1(a; a; x) = exp(x); the Cephes function overflowed and the Laplace
  # approximation gave -Inf
  expect_equal(hypergeometric1F1(1, 1, 800), 800)
  expect_equal(hypergeometric1F1(2.5, 2.5, -3), -3)
  # otherwise, when the Cephes function fails, a Laplace approximation with
  # a warning
  expect_warning(hypergeometric1F1(2, 1, -2000), "Laplace")
  # Laplace approximation to 2F1
  expect_equal(hypergeometric2F1(2, 10, 20, 0.5, method = "Laplace"),
               hypergeometric2F1(2, 10, 20, 0.5), tolerance = 0.05)
  expect_equal(hypergeometric2F1(2, 1, 4, 1, method = "Laplace"),
               hypergeometric2F1(2, 1, 4, 1), tolerance = 1e-8)
})

test_that("contrasts are kept for predictions with newdata", {
  d <- UScrime[, c("y", "M", "Ed", "Po1")]
  d$y <- log(d$y)
  d$So <- factor(UScrime$So, labels = c("no", "yes"))
  # the contrasts were taken from the centered model matrix, which has none,
  # so that predictions with newdata used contr.treatment
  f <- bas.lm(y ~ ., data = d, contrasts = list(So = "contr.sum"),
              include.always = ~ So, modelprior = uniform())
  expect_equal(f$contrasts, list(So = "contr.sum"))
  expect_equal(predict(f, newdata = d)$fit, fitted(f))
  # bas.glm lost them when some weights are zero
  g <- bas.glm(I(y > 6.7) ~ ., data = d, family = binomial(),
               contrasts = list(So = "contr.sum"), include.always = ~ So,
               weights = rep(c(1, 1, 0), length.out = nrow(d)))
  expect_equal(g$contrasts, list(So = "contr.sum"))
  expect_equal(predict(g, newdata = d, type = "link")$fit, fitted(g))
})

test_that("the MPM with factors, and data that cannot be found", {
  d <- UScrime[, c("y", "M", "Ed", "Po1")]
  d$So <- factor(UScrime$So, labels = c("no", "yes"))
  f <- bas.lm(log(y) ~ ., data = d, contrasts = list(So = "contr.sum"))
  cf <- coef(f, estimator = "MPM")
  expect_equal(cf$namesx, f$namesx)
  # the data are not in the environment of the call or of the formula
  fit_local <- function(fm) {
    local_data <- UScrime
    bas.lm(fm, data = local_data, n.models = 8)
  }
  g <- fit_local(y ~ M + Ed + Po1)
  expect_error(coef(g, estimator = "MPM"), "not found")
})

test_that("plot options", {
  f <- bas.lm(Y ~ ., data = Hald)
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(f, which = 1, add.smooth = FALSE))
  # a long call is abbreviated in the caption
  g <- bas.lm(log(y) ~ log(M) + So + log(Ed) + log(Po1) + log(Po2) + log(LF) +
                log(M.F) + log(Pop) + log(NW) + log(U1) + log(U2),
              data = UScrime, n.models = 100)
  expect_silent(plot(g, which = 1))
  expect_silent(plot(g, which = 2))
})

test_that("counts of models with the heredity constraint", {
  fs <- list(y ~ x1 + x2 + x3, y ~ x1 * x2, y ~ x1 * x2 * x3,
             y ~ x1 + x2 + x3 + x1:x2:x3:x4, y ~ x1 * x2 + x3 * x4,
             y ~ x1 * x2 * x3 + x4, y ~ (x1 + x2 + x3 + x4)^2,
             y ~ x1 + x2 + x3 + x1:x2 + x1:x2:x3,
             # these need the counts for subsets of the terms (recursion)
             y ~ x1 * x2 * x3 + x2 * x4, y ~ x1 * x2 * x3 * x4)
  for (f in fs) {
    expect_equal(BAS:::count.heredity.models(f), brute_force(f))
  }
  expect_equal(BAS:::count.heredity.models(y ~ x1 + x2 + x3, 5), 5)
  expect_equal(BAS:::count.heredity.models(y ~ x1 + x2 + x3), 8)
})

test_that("BAS with growing vectors stops when all models are sampled (#20)", {
  # X4 is never included, so only 8 of the 12 models asked for exist;
  # n.models is reduced in R only when it is 2^(p - 1), so the sampler
  # exhausts the model space and resizes its vectors
  f <- bas.lm(Y ~ ., data = Hald, GROW = TRUE, n.models = 12,
              initprobs = c(1, 0.5, 0.5, 0.5, 0), modelprior = uniform())
  expect_equal(f$n.models, 8)
  expect_equal(lengths(list(f$logmarg, f$which, f$postprobs, f$size,
                            f$shrinkage, f$R2, f$mle, f$mle.se)),
               rep(8, 8))
  expect_equal(sum(f$postprobs), 1)
  expect_equal(f$probne0[5], 0)
  # the same models as without X4
  f3 <- bas.lm(Y ~ X1 + X2 + X3, data = Hald, modelprior = uniform())
  expect_equal(sort(f$logmarg), sort(f3$logmarg))
  expect_equal(f$probne0[1:4], f3$probne0, tolerance = 1e-10)

  data(Pima.tr, package = "MASS")
  g <- bas.glm(type ~ bmi + age + glu + npreg, data = Pima.tr,
               family = binomial(), GROW = TRUE, method = "BAS",
               n.models = 12, betaprior = bic.prior(),
               initprobs = c(1, 0.5, 0.5, 0.5, 0), modelprior = uniform())
  expect_equal(g$n.models, 8)
  expect_equal(lengths(list(g$logmarg, g$which, g$postprobs, g$size,
                            g$deviance, g$mle, g$shrinkage, g$Q)),
               rep(8, 8))
  expect_equal(sum(g$postprobs), 1)
  expect_equal(g$probne0[5], 0)
  g3 <- bas.glm(type ~ bmi + age + glu, data = Pima.tr, family = binomial(),
                method = "BAS", betaprior = bic.prior(),
                modelprior = uniform())
  expect_equal(sort(g$logmarg), sort(g3$logmarg), tolerance = 1e-8)
})
