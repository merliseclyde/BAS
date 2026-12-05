# Run the regression cases with the version of BAS in one library.
#
#   Rscript run_cases.R <library> <output.rds> [case ...]
#
# Saves, for each case, the summaries from summarize_fit() (or the error),
# the time, and the version of BAS.  Run with each version in a separate R
# process, so that only one version of BAS is loaded.

args <- commandArgs(TRUE)
if (length(args) < 2)
  stop("usage: Rscript run_cases.R <library> <output.rds> [case ...]")
lib <- args[1]
out_file <- args[2]
here <- dirname(normalizePath(sub("--file=", "",
                grep("--file=", commandArgs(FALSE), value = TRUE)[1])))

suppressPackageStartupMessages(library(BAS, lib.loc = lib))
source(file.path(here, "cases.R"))
d <- read_data(file.path(here, "data"))
which_cases <- if (length(args) > 2) args[-(1:2)] else names(cases)

res <- list()
for (nm in which_cases) {
  cs <- cases[[nm]]
  set.seed(1000000)
  t0 <- proc.time()[3]
  fit <- tryCatch(suppressWarnings(cs$fun(d)),
                  error = function(e) structure(conditionMessage(e),
                                                class = "case_error"))
  t1 <- proc.time()[3] - t0
  res[[nm]] <- if (inherits(fit, "case_error")) {
    list(error = as.character(fit), time = t1)
  } else {
    c(summarize_fit(fit, cs$glm), list(time = t1))
  }
  cat(sprintf("%-20s %7.2f s%s\n", nm, t1,
              if (is.null(res[[nm]]$error)) "" else "  ERROR"))
}
attr(res, "version") <- as.character(packageVersion("BAS", lib.loc = lib))
saveRDS(res, out_file)
