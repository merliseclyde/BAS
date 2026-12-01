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
#' @param alpha optional new value of hyperparameter in prior for method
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
  method.num <- switch(newprior,
    "g-prior" = 0,
    "hyper-g" = 1,
    "EB-local" = 2,
    "BIC" = 3,
    "ZS-null" = 4,
    "ZS-full" = 5,
    "hyper-g-laplace" = 6,
    "AIC" = 7,
    "EB-global" = 2,
    "hyper-g-n" = 8,
    "JZS" = 9,
  )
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
  if (is.null(alpha) &&
    (method.num == 0 || method.num == 1 || method.num == 6 || method.num == 8)) {
    stop(paste("Must specify a value of alpha for", newprior))
  }

  if (is.null(alpha)) {
    # as in bas.lm(); previously alpha = 0 was used for "JZS" (GitHub issue #114)
    alpha <- if (newprior %in% c("JZS", "ZS-null")) 1.0 else 0.0
  }
  .check.alpha(newprior, alpha)
  object$alpha <- alpha

  if (newprior == "EB-global") {
    object <- EB.global(object)
  } else {
    object$prior <- newprior
    SSY <- sum((object$Y - mean(object$Y))^2)
    R2Full <- summary(lm(object$Y ~ object$X[, -1]))$r.squared
    logmarg <- object$logmarg
    shrinkage <- object$shrinkage
    tmp <- .C(C_gexpectations_vect,
      nmodels = as.integer(length(object$which)),
      p = as.integer(object$n.vars), pmodel = as.integer(object$rank),
      nobs = as.integer(object$n), R2 = object$R2, alpha = as.double(alpha),
      method = as.integer(method.num), RSquareFull = as.double(R2Full), SSY = as.double(SSY),
      logmarg = logmarg, shrinkage = shrinkage
    )
    object$logmarg <- tmp$logmarg
    object$shrinkage <- tmp$shrinkage
    object$postprobs <- exp(object$logmarg - min(object$logmarg)) * object$priorprobs
    object$postprobs <- object$postprobs / sum(object$postprobs)
    which <- which.matrix(object$which, object$n.vars)
    object$probne0 <- as.vector(object$postprobs %*% which)
  }
  return(object)
}

# The hyper-g priors are proper only for alpha > 2, and the JZS prior needs a
# positive scale (GitHub issue #115)
.check.alpha <- function(prior, alpha) {
  if (prior %in% c("hyper-g", "hyper-g-laplace", "hyper-g-n") &&
      !(is.numeric(alpha) && length(alpha) == 1 && alpha > 2)) {
    stop(paste0("alpha must be greater than 2 for prior = \"", prior, "\""))
  }
  if (prior == "JZS" && !(is.numeric(alpha) && length(alpha) == 1 && alpha > 0)) {
    stop("alpha must be positive for prior = \"JZS\"")
  }
  invisible(NULL)
}
