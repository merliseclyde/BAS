# Compare the results of the regression cases from two versions of BAS.
#
#   Rscript compare.R <reference.rds> <new.rds> [report.csv]
#
# For each case and summary, reports the largest difference, scaled by
# max(1, |reference|), between the two versions on the models found by
# both, and the status:
#
#   identical  no difference at all
#   ok         differences within the tolerance of the case
#   DIFF       differences larger than the tolerance
#   MODELS     a deterministic case found different models
#   ERROR      the case failed in the new version (or in both)
#   new        the case fails in the reference version only (a new feature)
#
# Differences explained by an entry in known-changes.R (matching case and
# component, and no larger than its 'max') are reported as "known" with the
# reason.  Exits with status 1 if any case is DIFF, MODELS or ERROR and is
# not a known change.

args <- commandArgs(TRUE)
if (length(args) < 2)
  stop("usage: Rscript compare.R <reference.rds> <new.rds> [report.csv]")
here <- dirname(normalizePath(sub("--file=", "",
                grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "cases.R"))
source(file.path(here, "known-changes.R"))
ref <- readRDS(args[1])
new <- readRDS(args[2])

scaled_diff <- function(a, b) {
  if (is.null(a) || is.null(b)) return(NA_real_)
  if (is.list(a)) {
    keys <- intersect(names(a), names(b))
    if (is.null(keys)) keys <- seq_len(min(length(a), length(b)))
    d <- vapply(keys, function(k) {
      x <- a[[k]]; y <- b[[k]]
      if (length(x) != length(y)) return(Inf)
      if (length(x) == 0) return(0)
      max(c(0, abs(x - y) / pmax(1, abs(x))), na.rm = TRUE)
    }, 0)
    return(if (length(d)) max(d) else NA_real_)
  }
  if (!is.null(names(a)) && !is.null(names(b)) && is.null(dim(a))) {
    keys <- intersect(names(a), names(b))
    a <- a[keys]; b <- b[keys]
  }
  if (length(a) != length(b) || !identical(dim(a), dim(b))) return(Inf)
  if (length(a) == 0) return(0)
  x <- as.vector(a); y <- as.vector(b)
  both_na <- is.na(x) & is.na(y)
  if (any(is.na(x) != is.na(y))) return(Inf)
  max(c(0, abs(x - y)[!both_na] / pmax(1, abs(x[!both_na]))))
}

components <- c("probne0", "logmarg", "postprobs", "priorprobs", "shrinkage",
                "freq", "mle", "mle.se", "coef", "fitted")

rows <- list()
for (nm in union(names(ref), names(new))) {
  cs <- cases[[nm]]
  r <- ref[[nm]]; n <- new[[nm]]
  known <- Filter(function(k) grepl(k$cases, nm), known_changes)
  base <- data.frame(case = nm, component = "", difference = NA_real_,
                     only_ref = NA_integer_, only_new = NA_integer_,
                     time_ref = if (is.null(r)) NA else r$time,
                     time_new = if (is.null(n)) NA else n$time,
                     status = "", note = "", stringsAsFactors = FALSE)
  if (is.null(n) || !is.null(n$error)) {
    base$status <- "ERROR"
    base$note <- if (is.null(n)) "not run" else n$error
    rows[[length(rows) + 1]] <- base
    next
  }
  if (is.null(r) || !is.null(r$error)) {
    base$status <- "new"
    base$note <- if (is.null(r)) "not in reference" else r$error
    rows[[length(rows) + 1]] <- base
    next
  }
  kr <- names(r$logmarg); kn <- names(n$logmarg)
  only_ref <- length(setdiff(kr, kn)); only_new <- length(setdiff(kn, kr))
  for (comp in components) {
    d <- scaled_diff(r[[comp]], n[[comp]])
    if (is.na(d) && is.null(r[[comp]]) && is.null(n[[comp]])) next
    row <- base
    row$component <- comp
    row$difference <- d
    row$only_ref <- only_ref
    row$only_new <- only_new
    tol <- cs$tol
    # the sampled cases visit different models once a decision differs, and
    # the estimates from the sample then differ by Monte Carlo error
    if (cs$type == "sampled" && (only_ref + only_new) > 0 &&
        comp %in% c("probne0", "postprobs", "freq", "coef", "fitted")) {
      tol <- 0.05
      row$note <- "sampled models differ"
    }
    row$status <- if (is.na(d)) "DIFF" else if (d == 0) "identical" else
      if (d <= tol) "ok" else "DIFF"
    if (cs$type == "exact" && (only_ref + only_new) > 0) row$status <- "MODELS"
    if (row$status == "DIFF") {
      for (k in known) {
        if ((is.null(k$components) || comp %in% k$components) &&
            d <= k$max) {
          row$status <- "known"
          row$note <- k$reason
          break
        }
      }
    }
    rows[[length(rows) + 1]] <- row
  }
}
tab <- do.call(rbind, rows)

options(width = 200)
cat(sprintf("Reference BAS %s, new BAS %s\n\n", attr(ref, "version"),
            attr(new, "version")))
## one line per case: the worst component
worst <- do.call(rbind, lapply(split(tab, factor(tab$case, unique(tab$case))),
  function(x) {
    rank <- match(x$status, c("ERROR", "MODELS", "DIFF", "known", "new",
                              "ok", "identical"))
    x[order(rank, -x$difference)[1], ]
  }))
fmt <- function(x) ifelse(is.na(x), "", formatC(x, format = "e", digits = 1))
print(data.frame(case = worst$case, status = worst$status,
                 worst = worst$component, difference = fmt(worst$difference),
                 models = ifelse(is.na(worst$only_ref), "",
                                 paste0("-", worst$only_ref, "/+",
                                        worst$only_new)),
                 time_ref = round(worst$time_ref, 2),
                 time_new = round(worst$time_new, 2),
                 note = substr(worst$note, 1, 50)),
      row.names = FALSE, right = FALSE)
cat(sprintf("\nTotal time: reference %.1f s, new %.1f s\n",
            sum(sapply(ref, `[[`, "time")), sum(sapply(new, `[[`, "time"))))
if (length(args) > 2) write.csv(tab, args[3], row.names = FALSE)

bad <- worst$status %in% c("ERROR", "MODELS", "DIFF")
if (any(bad)) {
  cat("\nUnexpected changes in:", paste(worst$case[bad], collapse = ", "), "\n")
  quit(status = 1)
}
cat("\nNo unexpected changes.\n")
