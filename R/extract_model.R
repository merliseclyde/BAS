#' Extract a single model from a BAS object
#'
#' @description Returns a \code{bas} or \code{basglm} object for a single
#' model, such as the highest probability model (HPM), the median
#' probability model (MPM) or the best predictive model (BPM), or a model
#' given by a formula, variable names or a vector of indicators.  The object
#' may be used with \code{coef}, \code{confint}, \code{predict},
#' \code{summary} and other methods for BAS objects for inference
#' conditional on that model.
#'
#' @param object an object of class \code{"bas"} or \code{"basglm"}
#' @param model the model to extract: one of \code{"HPM"}, \code{"MPM"} or
#' \code{"BPM"}; a one-sided formula with the terms in the model, such as
#' \code{~ x1 + x2}; a character vector of names of columns of the design
#' matrix (as in \code{object$namesx}); or a logical or 0/1 vector of length
#' \code{object$n.vars} indicating which columns of the design matrix (with
#' the intercept first) are in the model.  The intercept is always included.
#' @param ... further arguments passed to \code{predict} when
#' \code{model = "BPM"}
#'
#' @return an object of class \code{"bas"} or \code{"basglm"} with the single
#' model, refit with \code{method = "BAS"} and \code{n.models = 1} using the
#' same prior distributions and other arguments as \code{object}.  Its
#' \code{probne0} are 1 for the variables in the model and 0 otherwise; the
#' marginal inclusion probabilities from \code{object} are returned as
#' \code{probne0.bma}.  For \code{model} one of \code{"HPM"}, \code{"MPM"}
#' or \code{"BPM"}, the name is returned as \code{estimator}.
#'
#' @details The model is refit by evaluating the call that created
#' \code{object}, with \code{n.models = 1}, \code{method = "BAS"} and
#' \code{bestmodel} set to the model, so the data used to fit \code{object}
#' must be available in the environment where \code{extract_model} is called.
#' The median probability model includes the variables with marginal
#' posterior inclusion probability greater than 0.5; it may not have been
#' sampled, which is one reason to refit rather than search the sampled
#' models.  The best predictive model is the model whose fitted values are
#' closest to the fitted values under BMA, as in \code{predict} with
#' \code{estimator = "BPM"}.  Variables in \code{include.always} must be in
#' the model.
#'
#' @examples
#' data(Hald)
#' hald_bic <- bas.lm(Y ~ ., data = Hald, prior = "BIC",
#'                    modelprior = uniform())
#' hald_mpm <- extract_model(hald_bic, "MPM")
#' coef(hald_mpm)
#' confint(coef(hald_mpm))
#'
#' # the same model given by a formula, names or indicators
#' extract_model(hald_bic, ~ X1 + X2 + X4)$which
#' extract_model(hald_bic, c("X1", "X2", "X4"))$which
#' extract_model(hald_bic, c(1, 1, 1, 0, 1))$which
#'
#' data(Pima.tr, package = "MASS")
#' pima_bas <- bas.glm(type ~ ., data = Pima.tr, method = "BAS",
#'                     betaprior = bic.prior(), family = binomial(),
#'                     modelprior = uniform())
#' pima_bpm <- extract_model(pima_bas, "BPM")
#' coef(pima_bpm)
#' @family bas methods
#' @seealso \code{\link{predict.bas}}, \code{\link{coef.bas}}
#' @export
extract_model <- function(object, model = "HPM", ...) {
  .extract_model(object, model, env = parent.frame(), ...)
}

# Used by extract_model, coef.bas and predict.bas.  The data and other
# arguments in object$call are evaluated in env (the caller of the user
# facing function) and, if that fails, in the environment of the formula, as
# when object was fit inside a function.
.extract_model <- function(object, model = "HPM", env = parent.frame(), ...) {
  if (!inherits(object, "bas")) {
    stop("object must be of class 'bas' or 'basglm'")
  }
  nvars <- object$n.vars
  estimator <- NULL

  if (is.character(model) && length(model) == 1 &&
      model %in% c("HPM", "MPM", "BPM")) {
    estimator <- model
    bestmodel <- switch(model,
      HPM = .model.indicators(object$which[[which.max(object$postprobs)]],
                              nvars),
      MPM = as.numeric(object$probne0 > 0.5),
      BPM = .model.indicators(predict(object, estimator = "BPM",
                                      ...)$bestmodel, nvars)
    )
  } else if (inherits(model, "formula")) {
    data <- .eval.call(object$call$data, object, env)
    rhs <- stats::delete.response(stats::terms(model, data = data))
    missing.vars <- setdiff(all.vars(rhs), names(data))
    if (length(missing.vars) > 0) {
      stop("variables not found in the data: ",
           paste(missing.vars, collapse = ", "))
    }
    contrasts <- object$contrasts
    if (!is.null(contrasts)) {
      contrasts <- contrasts[names(contrasts) %in% all.vars(rhs)]
    }
    X <- stats::model.matrix(rhs, data = data, contrasts.arg = contrasts)
    bestmodel <- .names.to.indicators(colnames(X), object$namesx)
  } else if (is.character(model)) {
    bestmodel <- .names.to.indicators(model, object$namesx)
  } else if ((is.numeric(model) || is.logical(model)) &&
             length(model) == nvars && all(model %in% c(0, 1))) {
    bestmodel <- as.numeric(model)
  } else {
    stop("model must be \"HPM\", \"MPM\" or \"BPM\", a formula, column ",
         "names from object$namesx or a 0/1 vector of length ", nvars)
  }
  # the intercept is always included
  bestmodel[1] <- 1

  if (!is.null(object$include.always) &&
      any(bestmodel[object$include.always] == 0)) {
    stop("model must include the variables in include.always: ",
         paste(object$namesx[object$include.always], collapse = ", "))
  }

  # refit the single model with the same arguments as object
  call <- object$call
  call[[1]] <- if (inherits(object, "basglm")) {
    quote(BAS::bas.glm)
  } else {
    quote(BAS::bas.lm)
  }
  call$n.models <- 1L
  call$method <- "BAS"
  call$initial_model <- bestmodel
  call$bestmodel <- NULL
  call$update <- NULL
  newobject <- .eval.call(call, object, env)

  if (!identical(.model.indicators(newobject$which[[1]], nvars), bestmodel)) {
    stop("refitting did not return the requested model; check that it ",
         "satisfies the constraints (e.g. force.heredity) used in fitting ",
         "object")
  }
  newobject$probne0.bma <- object$probne0
  newobject$estimator <- estimator
  newobject
}

# 0/1 indicators of length nvars for the (0-based) column indices in which
.model.indicators <- function(which, nvars) {
  indicators <- rep(0, nvars)
  indicators[which + 1] <- 1
  indicators
}

# 0/1 indicators for column names; "(Intercept)" or "Intercept" may be given
.names.to.indicators <- function(names, namesx) {
  names <- setdiff(names, c("(Intercept)", "Intercept"))
  unknown <- setdiff(names, namesx)
  if (length(unknown) > 0) {
    stop("not columns of the design matrix: ",
         paste(unknown, collapse = ", "),
         "; see object$namesx")
  }
  as.numeric(namesx %in% c(namesx[1], names))
}

# evaluate expr (from object$call) in env, or else in the environment of the
# formula used to fit object; the error from env is reported if both fail
.eval.call <- function(expr, object, env) {
  tryCatch(eval(expr, env), error = function(e) {
    formula.env <- environment(object$terms)
    if (is.null(formula.env) || identical(formula.env, env)) {
      stop(e)
    }
    tryCatch(eval(expr, formula.env), error = function(e2) stop(e))
  })
}
