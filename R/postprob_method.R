# The estimators of the posterior probabilities of models (postprob.method)
# and the use of the models of the first stage (keep.first.stage) of the
# two-stage samplers ("AMCMC" and "MCMC+BAS"), for bas.lm() and bas.glm().

# the estimators that use the sampling probabilities q of the second stage
# (importance sampling with "AMCMC", the BAS stage of "MCMC+BAS")
.q.postprob.methods <- c("HT", "HH", "Bayes_HT", "BFPS_Basu")

.postprob.methods.allowed <- function(method) {
  switch(method,
         "MCMC" = , "ASI" = c("MC.freq", "normalize.ML"),
         "AMCMC" = c("MC.freq", "normalize.ML", .q.postprob.methods),
         "MCMC+BAS" = c("normalize.ML", "BFPS_Basu"),
         "normalize.ML")   # BAS, deterministic
}

# Resolve postprob.method (with the deprecated estimator, renormalize and
# FPS), importance.sampling and keep.first.stage.  'fun' is "bas.lm" or
# "bas.glm" for the deprecation messages.  Returns a list with
# postprob.method, importance.sampling, keep.first.stage (FALSE for the
# one-stage methods) and keep.explicit (keep.first.stage given).
.postprob.setup <- function(fun, method, postprob.method = NULL,
                            estimator = deprecated(),
                            renormalize = deprecated(), FPS = NULL,
                            importance.sampling = FALSE,
                            keep.first.stage = NULL) {
  if (lifecycle::is_present(estimator)) {
    lifecycle::deprecate_soft(
      "2.2.0", paste0(fun, "(estimator)"), paste0(fun, "(postprob.method)"),
      details = paste('"renormalized" is "normalize.ML", and "BFPS" and',
                      '"Bayes_Basu" are "BFPS_Basu".'))
    if (!is.null(postprob.method)) {
      stop("use postprob.method, not estimator (deprecated)", call. = FALSE)
    }
    if (!is.null(estimator)) {
      postprob.method <- switch(estimator, renormalized = "normalize.ML",
                                BFPS = "BFPS_Basu", Bayes_Basu = "BFPS_Basu",
                                estimator)
    }
  }
  if (!is.null(FPS)) {
    .Deprecated(msg = "FPS is deprecated; use postprob.method")
    if (is.null(postprob.method) && method == "MCMC+BAS") {
      postprob.method <- switch(FPS, none = "normalize.ML",
                                Bayes_HT = "BFPS_Basu",
                                stop("FPS must be \"none\" or \"Bayes_HT\""))
    }
  }
  if (lifecycle::is_present(renormalize)) {
    lifecycle::deprecate_soft(
      "2.2.0", paste0(fun, "(renormalize)"), paste0(fun, "(postprob.method)"),
      details = paste('renormalize = TRUE is postprob.method = "normalize.ML"',
                      'and renormalize = FALSE is "MC.freq" (the default for',
                      'the MCMC samplers).'))
    if (!(is.logical(renormalize) && length(renormalize) == 1 &&
          !is.na(renormalize))) {
      stop("renormalize must be TRUE or FALSE")
    }
    # as before: ignored with importance sampling, and FALSE is the default
    if (is.null(postprob.method) && renormalize && !importance.sampling) {
      postprob.method <- "normalize.ML"
    }
  }

  allowed <- .postprob.methods.allowed(method)
  if (!is.null(postprob.method)) {
    if (!(is.character(postprob.method) && length(postprob.method) == 1 &&
          postprob.method %in% c("MC.freq", "normalize.ML", .q.postprob.methods))) {
      stop("postprob.method must be one of \"MC.freq\", \"normalize.ML\", ",
           "\"HT\", \"HH\", \"Bayes_HT\" or \"BFPS_Basu\"", call. = FALSE)
    }
  }
  if (method == "AMCMC") {
    # the estimators with q are those of importance sampling
    if (!is.null(postprob.method) && postprob.method %in% .q.postprob.methods) {
      importance.sampling <- TRUE
    } else if (importance.sampling && !is.null(postprob.method)) {
      stop("with importance.sampling = TRUE, postprob.method must be one of ",
           "\"HT\", \"HH\", \"Bayes_HT\" or \"BFPS_Basu\"", call. = FALSE)
    }
    if (is.null(postprob.method)) {
      postprob.method <- if (importance.sampling) "HT" else "MC.freq"
    }
  } else if (is.null(postprob.method)) {
    postprob.method <- allowed[1]
  }
  if (!(postprob.method %in% allowed)) {
    stop("postprob.method = \"", postprob.method, "\" is not available with ",
         "method = \"", method, "\"",
         if (method == "MCMC+BAS" && postprob.method == "Bayes_HT")
           paste0(": the inclusion probabilities of HT are not known for ",
                  "sampling without replacement from the tree"),
         "; use ", paste0("\"", allowed, "\"", collapse = " or "),
         call. = FALSE)
  }

  # the models of the first stage (burnin and training) of AMCMC and
  # MCMC+BAS: never used with the estimators with q, as they were not drawn
  # from q (q is what the first stage estimates)
  keep.explicit <- !is.null(keep.first.stage)
  if (method %in% c("AMCMC", "MCMC+BAS")) {
    if (keep.explicit && !(is.logical(keep.first.stage) &&
                           length(keep.first.stage) == 1 &&
                           !is.na(keep.first.stage))) {
      stop("keep.first.stage must be TRUE, FALSE or NULL", call. = FALSE)
    }
    if (isTRUE(keep.first.stage) && postprob.method %in% .q.postprob.methods) {
      stop("keep.first.stage = TRUE is not available with postprob.method = \"",
           postprob.method, "\": the models of the first stage were not drawn ",
           "from the sampling probabilities q that it estimates", call. = FALSE)
    }
    # the default: FALSE, except for the previous default of MCMC+BAS
    if (!keep.explicit) {
      keep.first.stage <- method == "MCMC+BAS" && postprob.method == "normalize.ML"
    }
  } else {
    if (keep.explicit) {
      warning("keep.first.stage is only used with method = \"AMCMC\" or ",
              "\"MCMC+BAS\"; it is ignored", call. = FALSE)
    }
    keep.first.stage <- FALSE
  }
  list(postprob.method = postprob.method,
       importance.sampling = importance.sampling,
       keep.first.stage = keep.first.stage, keep.explicit = keep.explicit)
}
