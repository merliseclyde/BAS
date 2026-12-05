# Compare the results of the development version of BAS with a reference
# version: the release on CRAN, a git commit, tag or branch, or a version
# already installed in a library.
#
#   Rscript tools/regression/regression.R [options] [case ...]
#
#   --ref=cran          the release on CRAN (default)
#   --ref=git:<ref>     a commit, tag or branch of this repository, e.g.
#                       git:v2.1.0 or git:origin/devel (to check a change
#                       against the last commit, where nothing but the
#                       intended change should differ)
#   --ref=lib:<path>    BAS already installed in the library <path>
#   --new=<path>        the source of the new version (default: the
#                       package containing this script)
#   --new=lib:<path>    the new version already installed in <path>
#   --out=<dir>         where to keep the libraries, results and report
#                       (default: a temporary directory)
#
# Cases (see cases.R) default to all of them.  Run from anywhere; the
# packages BAS depends on must be installed.  Exits with status 1 if there
# are unexpected changes (see compare.R and known-changes.R).

args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
here <- dirname(normalizePath(sub("--file=", "",
                grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
pkg_dir <- normalizePath(file.path(here, "..", ".."))
ref <- opt("ref", "cran")
new <- opt("new", pkg_dir)
out <- opt("out", tempfile("bas-regression-"))
cases <- grep("^--", args, value = TRUE, invert = TRUE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")
rcmd <- file.path(R.home("bin"), "R")

install_source <- function(src, lib) {
  dir.create(lib, showWarnings = FALSE)
  status <- system2(rcmd, c("CMD", "INSTALL", "--no-docs", "--no-html",
                            "--no-multiarch", "--no-test-load",
                            paste0("--library=", shQuote(lib)), shQuote(src)),
                    stdout = file.path(out, paste0(basename(lib), ".log")),
                    stderr = file.path(out, paste0(basename(lib), ".log")))
  if (status != 0)
    stop("installing ", src, " failed; see ", out, "/", basename(lib), ".log")
  lib
}

get_lib <- function(spec, name) {
  lib <- file.path(out, name)
  if (startsWith(spec, "lib:")) return(normalizePath(sub("^lib:", "", spec)))
  if (spec == "cran") {
    dir.create(lib, showWarnings = FALSE)
    repos <- getOption("repos")
    if (is.null(repos) || any(repos == "@CRAN@"))
      repos <- "https://cloud.r-project.org"
    utils::install.packages("BAS", lib = lib, repos = repos,
                            dependencies = FALSE, quiet = TRUE)
    if (!dir.exists(file.path(lib, "BAS"))) stop("installing BAS from CRAN failed")
    return(lib)
  }
  if (startsWith(spec, "git:")) {
    src <- file.path(out, paste0(name, "-src"))
    unlink(src, recursive = TRUE)
    dir.create(src)
    status <- system(sprintf("git -C %s archive %s | tar -x -C %s",
                             shQuote(pkg_dir), shQuote(sub("^git:", "", spec)),
                             shQuote(src)))
    if (status != 0) stop("git archive of ", spec, " failed")
    return(install_source(src, lib))
  }
  install_source(normalizePath(spec), lib)
}

cat("Installing the reference version (", ref, ") ...\n", sep = "")
ref_lib <- get_lib(ref, "lib-ref")
cat("Installing the new version (", new, ") ...\n", sep = "")
new_lib <- get_lib(new, "lib-new")

run <- function(lib, file) {
  cat("\nRunning the cases with", lib, "\n")
  status <- system2(rscript, c(shQuote(file.path(here, "run_cases.R")),
                               shQuote(lib), shQuote(file), cases))
  if (status != 0) stop("running the cases with ", lib, " failed")
}
run(ref_lib, file.path(out, "ref.rds"))
run(new_lib, file.path(out, "new.rds"))

cat("\n")
status <- system2(rscript, c(shQuote(file.path(here, "compare.R")),
                             shQuote(file.path(out, "ref.rds")),
                             shQuote(file.path(out, "new.rds")),
                             shQuote(file.path(out, "report.csv"))))
cat("\nResults and the full report (report.csv) are in", out, "\n")
quit(status = status)
