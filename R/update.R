# Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
# This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
# License text is available at https://www.gnu.org/licenses/gpl-3.0.html
#
#' Update BAS object using a new prior
#'
#' Update a BMA object using a new prior distribution on the coefficients.
#'
#' Recomputes the marginal likelihoods for the new methods for models already
#' sampled in current object.
#'
#' @aliases update update.bas
#' @param object BMA object to update
#' @param newprior Update posterior model probabilities, probne0, shrinkage,
#' logmarg, etc, using prior based on newprior.  See \code{\link{bas}} for
#' available methods
#' @param alpha optional new value of hyperparameter in prior for method; if
#' \code{NULL} (the default), the default for \code{prior = newprior} in
#' \code{\link{bas.lm}} is used (for example, n for the g-prior and 3 for the
#' hyper-g priors)
#' @param ... optional arguments
#' @return A new object of class BMA
#' @author Merlise Clyde \email{clyde@@stat.duke.edu}
#' @seealso \code{\link{bas}} for available methods and choices of alpha
#' @references Clyde, M. Ghosh, J. and Littman, M. (2010) Bayesian Adaptive
#' Sampling for Variable Selection and Model Averaging. Journal of
#' Computational Graphics and Statistics.  20:80-101 \cr
#' \doi{10.1198/jcgs.2010.09049}
#' @keywords regression
#' @examples
#'
#' \donttest{
#' library(MASS)
#' data(UScrime)
#' UScrime[,-2] <- log(UScrime[,-2])
#' crime.bic <-  bas.lm(y ~ ., data=UScrime, n.models=2^10, prior="BIC",initprobs= "eplogp")
#' crime.ebg <- update(crime.bic, newprior="EB-global")
#' crime.jzs <- update(crime.bic, newprior="JZS")
#' }
#'
#' @rdname update
#' @method update bas
#' @family bas methods
#' @export
update.bas <- function(object, newprior, alpha = NULL, ...) {
  methods <- c(
    "g-prior" = 0, "hyper-g" = 1, "EB-local" = 2, "BIC" = 3, "ZS-null" = 4,
    "ZS-full" = 5, "hyper-g-laplace" = 6, "AIC" = 7, "EB-global" = 2,
    "hyper-g-n" = 8, "JZS" = 9
  )
  if (!(is.character(newprior) && length(newprior) == 1 &&
        newprior %in% names(methods))) {
    stop(paste0(
      "newprior must be one of ",
      paste0("\"", names(methods), "\"", collapse = ", ")
    ))
  }
  if (.is.ridge(object$prior)) {
    stop("update() cannot change the prior of a fit with a ridge prior; ",
         "fit the model again with bas.lm()")
  }
  method.num <- methods[[newprior]]
  if (newprior == "ZS-null") {
    lifecycle::deprecate_soft(
      "2.2.0", I('update(newprior = "ZS-null")'), I('update(newprior = "JZS")'),
      details = paste(
        "The Laplace approximation used for \"ZS-null\" can be inaccurate;",
        "\"JZS\" uses numerical integration."
      )
    )
  }
  if (newprior == "hyper-g-laplace") {
    lifecycle::deprecate_soft(
      "2.2.0", I('update(newprior = "hyper-g-laplace")'), I('update(newprior = "hyper-g")'),
      details = paste(
        "The Laplace approximation used for \"hyper-g-laplace\" can be inaccurate;",
        "\"hyper-g\" is exact."
      )
    )
  }
  if (is.null(alpha)) {
    # defaults as in bas.lm(); previously alpha had to be given for the g-prior
    # and the hyper-g priors, and was 0 for the others, which gave -Inf
    # marginal likelihoods for "JZS" (GitHub issue #114)
    alpha <- switch(newprior,
      "g-prior" = object$n, "hyper-g" = 3, "hyper-g-laplace" = 3,
      "hyper-g-n" = 3, "EB-local" = 2, "EB-global" = 2, "BIC" = object$n,
      "ZS-full" = object$n, "AIC" = 0, "ZS-null" = 1, "JZS" = 1
    )
  }
  .check.alpha(newprior, alpha)
  object$alpha <- alpha
  # previously the prior was not updated for "EB-global"
  object$prior <- newprior

  if (newprior == "EB-global") {
    object <- EB.global(object)
  } else {
    # weighted, as in bas.lm(); previously the weights were ignored here, so
    # that "ZS-full" gave the wrong marginal likelihoods for weighted fits
    w <- object$weights
    SSY <- sum(w * (object$Y - sum(w * object$Y) / sum(w))^2)
    R2Full <- summary(lm(object$Y ~ object$X[, -1], weights = w))$r.squared
    # outputs only: the old values may not be finite (e.g. BIC for a perfect
    # fit), which .C() does not allow
    logmarg <- double(length(object$which))
    shrinkage <- double(length(object$which))
    tmp <- .C(C_gexpectations_vect,
      nmodels = as.integer(length(object$which)),
      p = as.integer(object$n.vars), pmodel = as.integer(object$rank),
      nobs = as.integer(object$n), R2 = object$R2, alpha = as.double(alpha),
      method = as.integer(method.num), RSquareFull = as.double(R2Full), SSY = as.double(SSY),
      logmarg = logmarg, shrinkage = shrinkage
    )
    object$logmarg <- tmp$logmarg
    object$shrinkage <- tmp$shrinkage
    object$postprobs <- .renormalize.postprobs(object$logmarg, .logprior(object))
    which <- which.matrix(object$which, object$n.vars)
    object$probne0 <- as.vector(object$postprobs %*% which)
  }
  .warn.perfect.fit(object)
  return(object)
}

# The hyper-g priors are proper only for alpha > 2, and the JZS prior needs a
# positive scale (GitHub issue #115)
.check.alpha <- function(prior, alpha) {
  if (prior %in% c("hyper-g", "hyper-g-laplace", "hyper-g-n", "ridge-hyper-g") &&
      !(is.numeric(alpha) && length(alpha) == 1 && alpha > 2)) {
    stop(paste0("alpha must be greater than 2 for prior = \"", prior, "\""))
  }
  if (prior %in% c("JZS", "ridge-fixed", "ridge-half-cauchy") &&
      !(is.numeric(alpha) && length(alpha) == 1 && is.finite(alpha) && alpha > 0)) {
    stop(paste0("alpha must be positive for prior = \"", prior, "\""))
  }
  invisible(NULL)
}

# A model that fits the data exactly (R2 = 1) but has residual degrees of
# freedom has an infinite Bayes factor under the mixtures of g-priors, which
# is how they resolve the information paradox (GitHub issue #115).  The C
# code computes R2 from the uncentred sums of squares, so that for an exact
# fit 1 - R2 is rounding error, of order .Machine$double.eps * sum(w y^2) /
# SSY, which differs between platforms; the Bayes factor is then very large
# (R2 is capped at 1 - .Machine$double.eps) but depends on that rounding
# error.  Exact fits are detected allowing for it.
.perfect.fit.tol <- function(object) {
  w <- object$weights
  pos <- w > 0
  y <- object$Y[pos]
  w <- w[pos]
  ybar <- sum(w * y) / sum(w)
  SSY <- sum(w * (y - ybar)^2)
  if (!(SSY > 0)) return(0)
  1e3 * .Machine$double.eps * max(1, sum(w * y^2) / SSY)
}

.warn.perfect.fit <- function(object) {
  if (!(object$prior %in% c("JZS", "hyper-g", "hyper-g-n"))) return(invisible(NULL))
  # R2 and rank are NA for models that could not be fit (e.g. rank deficient
  # models with pivot = FALSE)
  perfect <- (1 - object$R2) <= .perfect.fit.tol(object) & object$rank > 1 &
    object$rank < object$n
  perfect <- !is.na(perfect) & perfect
  if (any(perfect)) {
    warning(paste0(
      sum(perfect), " model(s) fit the data exactly (R2 = 1 up to rounding ",
      "error) with residual degrees of freedom; their Bayes factors are ",
      "infinite under prior = \"", object$prior, "\" in theory, and are very ",
      "large but depend on rounding error here, so that they dominate the ",
      "posterior. Check for a response that is an exact linear function of ",
      "the predictors."
    ), call. = FALSE)
  }
  invisible(NULL)
}
