context("diagnostics")

test_that("diagnostics.R", {
 data(Hald)
 hald_gprior <- bas.lm(Y ~ ., data=Hald, method='MCMC', MCMC.iterations = 10^6)
 expect_null(diagnostics(hald_gprior))
 hald_gprior <- bas.lm(Y ~ ., data=Hald, method='MCMC+BAS', MCMC.iterations = 10^6)
 expect_error(diagnostics(hald_gprior))
})

test_that("diagnostics works when the method is not given explicitly", {
  # previously diagnostics() checked obj$call$method, which is NULL when the
  # default method is used, giving "argument is of length zero"
  data(Hald)
  pdf(NULL)
  on.exit(dev.off())
  hald_amcmc <- bas.lm(Y ~ ., data = Hald, method = "AMCMC",
                       MCMC.iterations = 5000)
  expect_null(diagnostics(hald_amcmc, type = "pip"))
  hald_glm <- bas.glm(Y > 90 ~ ., data = Hald, family = binomial(),
                      MCMC.iterations = 5000)
  expect_null(diagnostics(hald_glm, type = c("pip", "model")))
  hald_bas <- bas.lm(Y ~ ., data = Hald)
  expect_error(diagnostics(hald_bas), "only available")
})
