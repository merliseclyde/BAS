# Copyright (c) 2024 Merlise Clyde and contributors to BAS. All rights reserved.
# This work is licensed under a GNU GENERAL PUBLIC LICENSE Version 3.0
# License text is available at https://www.gnu.org/licenses/gpl-3.0.html
#
#' Print a Summary of Bayesian Model Averaging objects from BAS
#'
#' \code{summary} and \code{print} methods for Bayesian model averaging objects
#' created by \code{bas} Bayesian Adaptive Sampling
#'
#' The print methods display a view similar to \code{print.lm} .  The summary
#' methods display a view specific to Bayesian model averaging giving the top 5
#' highest probability models represented by their inclusion indicators.
#' Summaries of the models include the Bayes Factor (BF) of each model to the
#' model with the largest marginal likelihood, the posterior probability of the
#' models, R2, dim (which includes the intercept) and the log of the marginal
#' likelihood.
#'
#' @aliases print.bas print
#' @param x object of class 'bas'
#' @param digits optional number specifying the number of digits to display
#' @param by.term with \code{force.heredity = TRUE}, show the inclusion
#' probability of a factor (and its interactions) once rather than for each
#' level; each degree of \code{poly()} is a term
#' @param ... other parameters to be passed to \code{print.default}
#' @author Merlise Clyde \email{clyde@@stat.duke.edu}
#' @seealso \code{\link{coef.bas}}
#' @keywords print regression
#' @examples
#' 
#' library(MASS)
#' data(UScrime)
#' UScrime[, -2] <- log(UScrime[, -2])
#' crime.bic <- bas.lm(y ~ ., data = UScrime, n.models = 2^15, prior = "BIC", initprobs = "eplogp")
#' print(crime.bic)
#' summary(crime.bic)
#' @rdname print.bas
#' @method print bas
#' @export
print.bas <- function(x, digits = max(3L, getOption("digits") - 3L),
                      by.term = TRUE, ...) {
  cat("\nCall:\n", paste(deparse(x$call),
    sep = "\n",
    collapse = "\n"
  ),
  "\n\n",
  sep = ""
  )
  if (!is.null(x$missing.mass)) {
    cat("\n postprob.method:", x$postprob.method,
        if (!is.null(x$bfps.model))
          paste0("(", x$bfps.model$variance, ", ", x$bfps.model$size, ")"),
        "  estimated probability of the models not sampled:",
        format(x$missing.mass, digits = digits), "\n")
  }
  cat("\n Marginal Posterior Inclusion Probabilities: \n")
  tg <- term.groups(x, by.term)
  out <- x$probne0[tg$first]
  names(out) <- tg$names
  print.default(format(out, digits = digits),
    print.gap = 2L,
    quote = FALSE
  )
  invisible()
}



#' Summaries of Bayesian Model Averaging objects from BAS
#'
#' \code{summary} and \code{print} methods for Bayesian model averaging objects
#' created by \code{bas} Bayesian Adaptive Sampling
#'
#' The print methods display a view similar to \code{print.lm} .  The summary
#' methods display a view specific to Bayesian model averaging giving the top 5
#' highest probability models represented by their inclusion indicators.
#' Summaries of the models include the Bayes Factor (BF) of each model to the
#' model with the largest marginal likelihood, the posterior probability of the
#' models, R2, dim (which includes the intercept) and the log of the marginal
#' likelihood.
#'
#' @aliases summary.bas summary
#' @param object object of class 'bas'
#' @param n.models optional number specifying the number of best models to
#' display in summary
#' @param by.term with \code{force.heredity = TRUE}, show a factor (and its
#' interactions) as one row rather than a row for each level; each degree of
#' \code{poly()} is a row
#' @param ... other parameters to be passed to \code{summary.default}
#' @author Merlise Clyde \email{clyde@@duke.edu}
#' @seealso \code{\link{coef.bas}}
#' @keywords print regression
#' @examples
#' data(UScrime, package = "MASS")
#' UScrime[, -2] <- log(UScrime[, -2])
#' crime.bic <- bas.lm(y ~ ., data = UScrime, n.models = 2^15, prior = "BIC", initprobs = "eplogp")
#' print(crime.bic)
#' summary(crime.bic)
#' @rdname summary
#' @family bas methods
#' @method summary bas
#' @export

summary.bas <- function(object, n.models = 5, by.term = TRUE, ...) {
  best <- order(-object$postprobs)
  n.models <- min(n.models, length(best))
  best <- best[1:n.models]
  tg <- term.groups(object, by.term)
  x <- cbind(
    list2matrix.which(object, best)[, tg$first, drop = FALSE],
    exp(object$logmarg[best] - max(object$logmarg[best])),
    round(object$postprobs[best], 4),
    round(object$R2[best], 4),
    object$size[best],
    object$logmarg[best]
  )
  x <- t(x)
  x <- cbind(NA, x)

  x[seq_along(tg$first), 1] <- object$probne0[tg$first]
  colnames(x) <- c("P(B != 0 | Y)", paste("model", 1:n.models))
  rownames(x) <- c(tg$names, "BF", "PostProbs", "R2", "dim", "logmarg")
  return(x)
}

# The columns of the model matrix grouped into terms for summaries
# (GitHub issue #20): with force.heredity = TRUE the levels of a factor (and
# of its interactions) are included together, so they are one row, named
# by the term; each degree of poly() is its own term, as "poly(x, 3)2" is in
# a model when the polynomial has degree 2 or more.  Without the
# constraints, or with by.term = FALSE, each column is a row.  Returns the
# first column of each group, the columns of each group and the names.
term.groups <- function(object, by.term = TRUE) {
  p <- object$n.vars
  if (!by.term || is.null(object$parents) || is.null(object$assign) ||
      nrow(object$parents) != p) {
    return(list(first = seq_len(p), columns = as.list(seq_len(p)),
                names = object$namesx))
  }
  P <- object$parents != 0
  same <- P & t(P)
  group <- integer(p)
  for (j in seq_len(p)) if (group[j] == 0L) group[same[j, ] | seq_len(p) == j] <- j
  first <- unique(group)
  columns <- lapply(first, function(j) which(group == j))
  labels <- attr(object$terms, "term.labels")
  names <- vapply(seq_along(first), function(k) {
    cols <- columns[[k]]
    if (length(cols) == 1 || is.null(labels)) return(object$namesx[cols[1]])
    # the term, with the degree of any poly() in it from the column name:
    # "poly(x, 3)2:gb" in the term "poly(x, 3):g" is "poly(x, 3)2:g"
    term <- strsplit(labels[object$assign[cols[1]]], ":", fixed = TRUE)[[1]]
    column <- strsplit(object$namesx[cols[1]], ":", fixed = TRUE)[[1]]
    if (length(term) == length(column)) {
      is.poly <- grepl("^(stats::)?poly\\(", term)
      term[is.poly] <- column[is.poly]
    }
    paste(term, collapse = ":")
  }, "")
  list(first = first, columns = columns, names = names)
}
