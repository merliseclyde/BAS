# Regression cases: fits whose results should not change between versions
# of BAS unless the change is intended (see known-changes.R).
#
# Each case is a function of the data directory that returns a fitted
# object.  Use only arguments that exist in the reference version (the
# release on CRAN), give every prior explicitly (defaults have changed), and
# keep each case to a few seconds so the whole set runs in a few minutes.
#
# 'type' is "exact" for enumeration and other deterministic fits (the same
# models in the same order), or "sampled" for BAS and MCMC sampling, where
# a tiny difference in a log marginal likelihood can change an MH decision
# and so the models visited; these are compared on the models found by both
# versions and on the marginal inclusion probabilities.
#
# 'tol' is the relative tolerance: about 1e-10 for linear models (closed
# form) and 1e-6 for GLMs (IRLS stops at a relative change in deviance of
# glm.control()$epsilon = 1e-8, so the coefficients are determined to about
# 1e-8 for canonical links and sqrt(1e-8) = 1e-4 relative to their standard
# error for non-canonical links).

read_data <- function(dir) {
  fls <- read.csv(file.path(dir, "FLS.csv"))[, -1]
  rac <- read.csv(file.path(dir, "rac3d.csv"))
  hsb <- read.csv(file.path(dir, "hsbdemo.csv"))
  hsb <- na.omit(hsb[, c("honors", "awards", "female", "read", "write",
                         "math", "science", "socst", "schtyp", "Dses_2",
                         "Dses_3")])
  data(UScrime, package = "MASS", envir = environment())
  UScrime[, -2] <- log(UScrime[, -2])
  data(Hald, package = "BAS", envir = environment())
  list(fls = fls, rac = rac, hsb = hsb, crime = UScrime, hald = Hald,
       pima = MASS::Pima.tr, birthwt = birthwt_data())
}

birthwt_data <- function() {
  bw <- MASS::birthwt
  bw$race <- factor(bw$race)
  bw$ptl <- as.numeric(bw$ptl > 0)
  bw$ftv <- factor(pmin(bw$ftv, 2))
  bw[, c("low", "age", "lwt", "race", "smoke", "ptl", "ht", "ui", "ftv")]
}

lm_case <- function(prior, alpha = NULL, data = "crime", method = "BAS",
                    type = "exact", ...) {
  force(prior); force(alpha); args <- list(...)
  list(type = type, tol = 1e-10, glm = FALSE, fun = function(d) {
    dat <- d[[data]]
    fm <- switch(data, crime = y ~ ., hald = Y ~ ., fls = Growth ~ .)
    do.call(bas.lm, c(list(formula = fm, data = dat, prior = prior,
                           alpha = alpha, method = method,
                           modelprior = uniform()), args))
  })
}

glm_case <- function(betaprior, data = "pima", family = binomial(),
                     method = "BAS", type = "exact", tol = 1e-6, ...) {
  # the prior and family are evaluated when the case is run, as the
  # reference version may not have them
  betaprior <- substitute(betaprior); family <- substitute(family)
  args <- list(...)
  list(type = type, tol = tol, glm = TRUE, fun = function(d) {
    betaprior <- eval(betaprior); family <- eval(family)
    dat <- d[[data]]
    fm <- switch(data, pima = type ~ ., birthwt = low ~ ., rac = DVISITS ~ .,
                 hsb = honors ~ . - awards, hsb_awards = awards ~ . - honors)
    if (data == "hsb_awards") dat <- d$hsb
    do.call(bas.glm, c(list(formula = fm, data = dat, family = family,
                            betaprior = betaprior, method = method,
                            modelprior = uniform()), args))
  })
}

cases <- list(
  ## linear models, enumeration (UScrime, p = 15)
  lm_g          = lm_case("g-prior", alpha = 47),
  lm_bic        = lm_case("BIC"),
  lm_aic        = lm_case("AIC"),
  lm_zs_null    = lm_case("ZS-null", alpha = 1),
  lm_hyper_g    = lm_case("hyper-g", alpha = 3),
  lm_hyper_g_lp = lm_case("hyper-g-laplace", alpha = 3),
  lm_hyper_g_n  = lm_case("hyper-g-n", alpha = 3),
  lm_eb_local   = lm_case("EB-local"),
  lm_eb_global  = lm_case("EB-global"),
  lm_jzs        = lm_case("JZS", alpha = 1),
  ## linear models: Hald with a variable always included and other model
  ## priors, sampling, MCMC
  lm_hald_incl  = lm_case("g-prior", alpha = 13, data = "hald",
                          include.always = ~ X4),
  lm_crime_bas  = lm_case("g-prior", alpha = 47, method = "BAS",
                          type = "sampled", n.models = 2000),
  lm_crime_mcmc = lm_case("hyper-g", alpha = 3, method = "MCMC",
                          type = "sampled", MCMC.iterations = 20000),
  lm_fls_mcmc   = lm_case("g-prior", alpha = 72, data = "fls",
                          method = "MCMC", type = "sampled",
                          MCMC.iterations = 50000),
  lm_fls_mcmc_thin = lm_case("BIC", data = "fls", method = "MCMC",
                             type = "sampled", MCMC.iterations = 20000,
                             thin = 5),
  ## GLMs, enumeration (Pima, p = 7; birthwt, p = 11)
  glm_bic       = glm_case(bic.prior()),
  glm_aic       = glm_case(aic.prior()),
  glm_g         = glm_case(g.prior(200)),
  glm_hyper_g   = glm_case(hyper.g(3)),
  glm_hyper_g_n = glm_case(hyper.g.n()),
  glm_cch       = glm_case(CCH(1, 2, 0)),
  glm_robust    = glm_case(robust()),
  glm_intrinsic = glm_case(intrinsic()),
  glm_tcch      = glm_case(tCCH(1, 2, 0, 3/2, 1, 1)),
  glm_beta_prime = glm_case(beta.prime()),
  glm_eb_local  = glm_case(EB.local()),
  glm_bw_bic    = glm_case(bic.prior(), data = "birthwt"),
  glm_bw_hg     = glm_case(hyper.g.n(), data = "birthwt"),
  ## BACE replication (Porwal & Raftery; JSS v117i04): Poisson regression
  ## of doctor visits (rac3d, n = 5190, p = 12) and the high school data
  glm_rac_bic   = glm_case(bic.prior(), data = "rac", family = poisson()),
  glm_rac_g     = glm_case(g.prior(5190), data = "rac", family = poisson()),
  glm_rac_eb    = glm_case(EB.local(), data = "rac", family = poisson()),
  glm_rac_mcmc  = glm_case(bic.prior(), data = "rac", family = poisson(),
                           method = "MCMC", type = "sampled",
                           MCMC.iterations = 10000),
  # honors is 1 exactly when write >= 60, so the MLEs of the models with
  # write do not exist (complete separation)
  glm_hsb_bic   = glm_case(bic.prior(), data = "hsb"),
  glm_hsb_awards = glm_case(bic.prior(), data = "hsb_awards",
                            family = poisson()),
  ## GLM MCMC
  glm_pima_mcmc = glm_case(bic.prior(), method = "MCMC", type = "sampled",
                           MCMC.iterations = 5000),
  glm_pima_mcmc_bas = glm_case(bic.prior(), method = "MCMC+BAS",
                               type = "sampled", MCMC.iterations = 2000)
)

## comparable summaries of a fit: per model (keyed by the variables in the
## model, so the order of the models does not matter) and overall
model_keys <- function(f) {
  vapply(f$which, function(w) paste(sort(w), collapse = ","), "")
}

summarize_fit <- function(f, glm) {
  key <- model_keys(f)
  keyed <- function(x) if (is.null(x)) NULL else setNames(x, key)
  cf <- tryCatch({
    co <- coef(f)
    cbind(postmean = co$postmean, postsd = co$postsd, probne0 = co$probne0)
  }, error = function(e) NULL)
  fit <- tryCatch(
    if (glm) predict(f, estimator = "BMA", type = "link")$fit
    else fitted(f, estimator = "BMA"),
    error = function(e) NULL)
  list(n.models = f$n.models,
       probne0 = f$probne0,
       logmarg = keyed(f$logmarg),
       postprobs = keyed(f$postprobs),
       priorprobs = keyed(f$priorprobs),
       shrinkage = keyed(f$shrinkage),
       freq = keyed(f$freq),
       mle = keyed(f$mle),
       mle.se = keyed(f$mle.se),
       coef = cf,
       fitted = as.vector(fit))
}
