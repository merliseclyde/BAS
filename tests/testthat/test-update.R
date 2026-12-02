context("update.bas")

test_that("update bas.lm", {
  data(Hald)
  hald_bic <- bas.lm(Y ~ .,
                     data = Hald, prior = "BIC",
                     initprobs = "eplogp", method="deterministic")

  # alpha defaults to the value used by bas.lm (n for the g-prior)
  hald_g <- update(hald_bic, newprior = "g-prior")
  expect_equal(hald_g$alpha, hald_bic$n)

  hald_EBG <- bas.lm(Y ~ .,
                     data = Hald, prior = "EB-global",
                     initprobs = "eplogp", method="deterministic")
  hald_update <- update(hald_bic, newprior="EB-global")

  expect_equal(hald_EBG$postprobs, hald_update$postprobs)
}
)

# update() should give the same results as fitting with the new prior, for
# every prior and with and without weights (including zero weights)
test_that("update agrees with bas.lm for every prior", {
  data(Hald)
  # NULL uses the default alpha for the prior
  alphas <- list("g-prior" = NULL, "hyper-g" = NULL, "EB-local" = NULL,
                 "BIC" = NULL, "ZS-null" = NULL, "ZS-full" = NULL,
                 "hyper-g-laplace" = NULL, "AIC" = NULL, "EB-global" = NULL,
                 "hyper-g-n" = NULL, "JZS" = NULL,
                 "g-prior" = 100, "hyper-g" = 4, "hyper-g-n" = 2.5,
                 "JZS" = 0.5)
  op <- options(lifecycle_verbosity = "quiet")
  on.exit(options(op))
  weights <- list(rep(1, 13), c(rep(1, 6), rep(2, 7)), c(0, rep(1, 12)))
  for (w in weights) {
    Hald$w <- w
    hald_bic <- bas.lm(Y ~ . - w, data = Hald, prior = "BIC", weights = w,
                       modelprior = uniform())
    for (i in seq_along(alphas)) {
      prior <- names(alphas)[i]
      fit <- bas.lm(Y ~ . - w, data = Hald, prior = prior, weights = w,
                    alpha = alphas[[i]], modelprior = uniform())
      upd <- update(hald_bic, newprior = prior, alpha = alphas[[i]])
      o <- match_models(upd, fit)
      label <- paste(prior, "alpha", format(alphas[[i]]), "weights",
                     paste(unique(w), collapse = ","))
      expect_identical(upd$prior, fit$prior, label = label)
      expect_equal(upd$alpha, fit$alpha, label = label)
      expect_equal(upd$logmarg[o], fit$logmarg, label = label)
      expect_equal(upd$shrinkage[o], fit$shrinkage, label = label)
      expect_equal(upd$postprobs[o], fit$postprobs, label = label)
      expect_equal(upd$probne0, fit$probne0, label = label)
    }
  }
})

test_that("update checks newprior and alpha", {
  data(Hald)
  hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC")
  expect_error(update(hald_bic, newprior = "hyper.g"), "newprior must be one of")
  expect_error(update(hald_bic, newprior = c("JZS", "BIC")),
               "newprior must be one of")
  expect_error(update(hald_bic, newprior = "hyper-g-n", alpha = 2),
               "greater than 2")
  expect_error(update(hald_bic, newprior = "JZS", alpha = -1), "positive")
})

test_that("update warns about perfect fits", {
  set.seed(115)
  d <- data.frame(x1 = rnorm(20), x2 = rnorm(20), x3 = rnorm(20))
  d$y <- 1 + 2 * d$x1 - d$x2
  fit_bic <- bas.lm(y ~ ., data = d, prior = "BIC")
  expect_warning(update(fit_bic, newprior = "hyper-g-n", alpha = 3),
                 "fit the data exactly")
  # no tolerance for rounding error is needed for a constant response
  fit_bic$Y[] <- 1
  expect_equal(BAS:::.perfect.fit.tol(fit_bic), 0)
})
