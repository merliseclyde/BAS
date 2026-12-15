# Coefficients of models that were not stored (GitHub issue #20)
#
# With coefficients = FALSE, bas.lm() and bas.glm() keep only the summaries
# of each model (log marginal likelihood, shrinkage, R2 or deviance, rank,
# ...) and not the MLEs and their standard errors, which take most of the
# memory for large model spaces.  The functions that need them (coef(),
# predict(), fitted(), confint(), ...) compute them again for the models
# they use, with the same C code as the samplers.

# number of top models used by default when the coefficients were not
# stored: the fewest models with posterior probability 0.999, at most 10000
.n.models.refit <- function(object, prob = 0.999, max.models = 10000) {
  pp <- sort(object$postprobs, decreasing = TRUE)
  k <- which(cumsum(pp) >= prob * sum(pp))[1]
  if (is.na(k)) k <- length(pp) # nocov (only with NA probabilities)
  min(k, max.models)
}

# MLEs and standard errors of the models with indices 'models' in object
.refit.models <- function(object, models) {
  fc <- object$fit.control
  pos <- object$weights > 0
  which <- lapply(object$which[models], as.integer)
  X <- object$X[pos, , drop = FALSE]
  storage.mode(X) <- "double"
  if (inherits(object, "basglm")) {
    fit <- .Call(C_glm_refit,
      RY = as.numeric(object$Y[pos]), X = X,
      Roffset = as.numeric(object$offset[pos]),
      Rweights = as.numeric(object$weights[pos]),
      Rmodels = which, betaprior = object$betaprior,
      family = object$family, Rcontrol = fc$control,
      Rlaplace = as.integer(fc$laplace)
    )
  } else {
    # the samplers use the predictors centered at their weighted means
    X <- cbind(X[, 1], sweep(X[, -1, drop = FALSE], 2, object$mean.x))
    # the ridge priors: posterior means, from the scaled predictors with
    # scaled.X (as in bas.lm()); otherwise the MLEs (method -1)
    ridge <- .is.ridge(object$prior)
    if (!is.null(object$scale.x)) {
      X[, -1] <- sweep(X[, -1, drop = FALSE], 2, object$scale.x, FUN = "/")
    }
    fit <- .Call(C_lm_refit,
      Y = as.numeric(object$Y[pos]), X = X,
      Rweights = sqrt(as.numeric(object$weights[pos])),
      Rmodels = which, Rpivot = fc$pivot, Rtol = fc$tol,
      Ralpha = as.numeric(if (ridge) object$alpha else 0),
      Rmethod = as.integer(if (ridge) {
        switch(object$prior, "ridge-fixed" = 10, "ridge-half-cauchy" = 11,
               "ridge-hyper-g" = 12)
      } else -1)
    )
    if (!is.null(object$scale.x)) {
      un <- .ridge.unscale(fit$mle, fit$mle.se, object$which[models], object$scale.x)
      fit$mle <- un$mle
      fit$mle.se <- un$mle.se
    }
  }
  fit
}

# object with the MLEs and standard errors of 'models' available: if they
# were not stored, they are computed for these models only (the other
# entries are NULL)
.with.coef <- function(object, models) {
  if (!is.null(object$mle)) return(object)
  if (is.null(object$fit.control)) {
    stop("the coefficients were not stored and cannot be computed for ",
         "this object; refit with coefficients = TRUE")
  }
  models <- unique(models)
  fit <- .refit.models(object, models)
  mle <- mle.se <- vector("list", length(object$which))
  mle[models] <- fit$mle
  mle.se[models] <- fit$mle.se
  object$mle <- mle
  object$mle.se <- mle.se
  object
}
