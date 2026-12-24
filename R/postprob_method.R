# The estimators of the posterior probabilities of models (postprob.method)
# and the use of the models of the first stage (keep.first.stage) of the
# two-stage samplers ("AMCMC" and "MCMC+BAS"), for bas.lm() and bas.glm().

# the estimators that use the sampling probabilities q of the second stage
# (importance sampling with "AMCMC", the BAS stage of "MCMC+BAS")
.q.postprob.methods <- c("HT", "HH", "BFPS")

.postprob.methods.allowed <- function(method) {
  switch(method,
         "MCMC" = , "ASI" = , "PARNI" = , "TGS" = c("MC.freq", "normalize.ML"),
         "AMCMC" = c("MC.freq", "normalize.ML", .q.postprob.methods),
         "MCMC+BAS" = c("normalize.ML", "BFPS"),
         "normalize.ML")   # BAS, deterministic
}

# the super-population models of postprob.method = "BFPS" (bfps.model):
# the variance of m / x ("Basu": constant; "GS", Ghosh and Sinha: 1 / (1 -
# x)) and the size x ("q", or "pi": 1 - exp(-tau q), calibrated so that its
# total over the models is the number sampled)
.bfps.variances <- c("Basu", "GS")
.bfps.sizes <- c("q", "pi")

.bfps.model.check <- function(bfps.model) {
  if (is.null(bfps.model)) bfps.model <- list()
  if (!is.list(bfps.model) ||
      !all(names(bfps.model) %in% c("variance", "size")) ||
      (length(bfps.model) > 0 && is.null(names(bfps.model)))) {
    stop("bfps.model must be a list with components variance and size",
         call. = FALSE)
  }
  v <- if (is.null(bfps.model$variance)) "Basu" else bfps.model$variance
  s <- if (is.null(bfps.model$size)) "q" else bfps.model$size
  if (!(is.character(v) && length(v) == 1 && v %in% .bfps.variances)) {
    stop("bfps.model$variance must be \"Basu\" or \"GS\"", call. = FALSE)
  }
  if (!(is.character(s) && length(s) == 1 && s %in% .bfps.sizes)) {
    stop("bfps.model$size must be \"q\" or \"pi\"", call. = FALSE)
  }
  list(variance = v, size = s)
}

# the code of the estimator in C (compute_FPS_estimates()): 1 HT, 2 HH,
# 4 + variance + 2 * size for BFPS, 0 otherwise
.postprob.code <- function(postprob.method, bfps.model) {
  switch(postprob.method, HT = 1L, HH = 2L,
         BFPS = 4L + as.integer(bfps.model$variance == "GS") +
           2L * as.integer(bfps.model$size == "pi"),
         0L)
}

# Resolve postprob.method (with the deprecated estimator, renormalize and
# FPS), bfps.model, importance.sampling and keep.first.stage.  'fun' is
# "bas.lm" or "bas.glm" for the deprecation messages.  Returns a list with
# postprob.method, bfps.model (NULL unless "BFPS"), code (the code of the
# estimator in C), importance.sampling, keep.first.stage (FALSE for the
# one-stage methods) and keep.explicit (keep.first.stage given).
.postprob.setup <- function(fun, method, postprob.method = NULL,
                            estimator = deprecated(),
                            renormalize = deprecated(), FPS = NULL,
                            importance.sampling = FALSE,
                            keep.first.stage = NULL, bfps.model = NULL) {
  model.from <- NULL
  if (lifecycle::is_present(estimator)) {
    lifecycle::deprecate_soft(
      "2.2.0", paste0(fun, "(estimator)"), paste0(fun, "(postprob.method)"),
      details = paste('"renormalized" is "normalize.ML"; "BFPS" and',
                      '"Bayes_Basu" are "BFPS"; and "Bayes_HT" is "BFPS" with',
                      'bfps.model = list(variance = "GS", size = "pi").'))
    if (!is.null(postprob.method)) {
      stop("use postprob.method, not estimator (deprecated)", call. = FALSE)
    }
    if (!is.null(estimator)) {
      postprob.method <- switch(estimator, renormalized = "normalize.ML",
                                BFPS = , Bayes_Basu = , Bayes_HT = "BFPS",
                                estimator)
      if (estimator == "Bayes_HT") model.from <- list(variance = "GS", size = "pi")
    }
  }
  if (!is.null(FPS)) {
    .Deprecated(msg = "FPS is deprecated; use postprob.method")
    if (is.null(postprob.method) && method == "MCMC+BAS") {
      postprob.method <- switch(FPS, none = "normalize.ML",
                                Bayes_HT = "BFPS",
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
           "\"HT\", \"HH\" or \"BFPS\"", call. = FALSE)
    }
  }
  if (method == "AMCMC") {
    # the estimators with q are those of importance sampling
    if (!is.null(postprob.method) && postprob.method %in% .q.postprob.methods) {
      importance.sampling <- TRUE
    } else if (importance.sampling && !is.null(postprob.method)) {
      stop("with importance.sampling = TRUE, postprob.method must be one of ",
           "\"HT\", \"HH\" or \"BFPS\"", call. = FALSE)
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
         if (method == "MCMC+BAS" && postprob.method == "HT")
           paste0(": the inclusion probabilities of HT are not known for ",
                  "sampling without replacement from the tree (the HT form ",
                  "is postprob.method = \"BFPS\" with bfps.model = ",
                  "list(variance = \"GS\", size = \"pi\"))"),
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
  # the super-population model of BFPS
  if (postprob.method == "BFPS") {
    bfps.model <- .bfps.model.check(if (is.null(bfps.model)) model.from else bfps.model)
  } else {
    if (!is.null(bfps.model)) {
      warning("bfps.model is only used with postprob.method = \"BFPS\"; ",
              "it is ignored", call. = FALSE)
    }
    bfps.model <- NULL
  }
  list(postprob.method = postprob.method, bfps.model = bfps.model,
       code = .postprob.code(postprob.method, bfps.model),
       importance.sampling = importance.sampling,
       keep.first.stage = keep.first.stage, keep.explicit = keep.explicit)
}
