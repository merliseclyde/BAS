#' @importFrom lifecycle deprecated
NULL

# Resolve the model used to start sampling (GitHub issue #42).  The argument
# 'bestmodel' is renamed 'initial_model'; bas.lm and bas.glm signal the
# deprecation of 'bestmodel' with lifecycle::deprecate_soft() and pass its
# value here (NULL if it was not supplied).  method = "deterministic"
# enumerates models in order of their probability under initprobs and does
# not use an initial model, so a warning is given if one is supplied.
.initial.model <- function(initial_model, bestmodel, method) {
  if (!is.null(bestmodel)) {
    if (!is.null(initial_model)) {
      stop("use 'initial_model' rather than both 'initial_model' and ",
           "'bestmodel'")
    }
    initial_model <- bestmodel
  }
  if (!is.null(initial_model) && method == "deterministic") {
    warning("'initial_model' is not used with method = \"deterministic\", ",
            "which enumerates models in order of their probability under ",
            "'initprobs'; the first model includes the variables with ",
            "'initprobs' greater than 0.5", call. = FALSE)
    initial_model <- NULL
  }
  initial_model
}
