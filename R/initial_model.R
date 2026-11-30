# Package state, e.g. whether a message has been shown in this session
.bas_state <- new.env(parent = emptyenv())

# Resolve the model used to start sampling (GitHub issue #42).  The argument
# 'bestmodel' is renamed 'initial_model': 'bestmodel' still works, with a
# message the first time it is used in a session.  method = "deterministic"
# enumerates models in order of their probability under initprobs and does
# not use an initial model, so a warning is given if one is supplied.
.initial.model <- function(initial_model, bestmodel, method) {
  if (!is.null(bestmodel)) {
    if (!is.null(initial_model)) {
      stop("use 'initial_model' rather than both 'initial_model' and ",
           "'bestmodel'")
    }
    if (!isTRUE(.bas_state$bestmodel_message)) {
      message("The argument 'bestmodel' has been renamed 'initial_model' ",
              "and will be deprecated in a future version of BAS; please ",
              "use 'initial_model'.")
      .bas_state$bestmodel_message <- TRUE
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
