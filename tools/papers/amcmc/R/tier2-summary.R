# The tier-2 summaries for the paper:
#   Rscript R/tier2-summary.R <tier2 out> <mcmc-reference out> [<pilot out> ...]
# <tier2 out>: tools/benchmarks/run.R --tier=2 --reps=10 --ref.methods=MCMC
# --ref.iterations=1e7 (~/bas-bench/tier2-v2.sh); <mcmc-reference out>:
# tools/benchmarks/mcmc-reference.R (~/bas-bench/mcmc-ref.sh), six runs of
# MCMC per case, of which the longest (1.6e7 iterations) are compared with
# the reference.  Writes data/tier2-summary.csv (means over the seeds, by
# case, variant and budget) and data/tier2-reference.csv (the spread of the
# reference runs, and their agreement with the long runs).  A <pilot out>
# (run.R on the same cases, seeds and references, e.g. ~/bas-bench/pilot-chains)
# adds its methods; those that <tier2 out> also has are named
# <method>@<basename of pilot out> (e.g. AMCMC@pilot-chains), so that a pilot
# is compared with its own baseline at equal time (the CPU times of two runs
# of the benchmark differ by up to about 25%).
args <- commandArgs(TRUE)
main <- args[1]; long <- args[2]
r <- read.csv(file.path(main, "results.csv"))
m0 <- unique(r$method)
for (extra in args[-(1:2)]) {
  x <- read.csv(file.path(extra, "results.csv"))[, names(r)]
  x$method <- ifelse(x$method %in% m0, paste0(x$method, "@", basename(extra)), x$method)
  r <- rbind(r, x)
}
stopifnot(all(is.na(r$error)))
r$variant <- paste0(r$method, ": ", r$estimator)
s <- aggregate(cbind(pip_rmse, pip_max, fit_rmse, cpu = cpu_time, n_models) ~
                 case + variant + budget + M, r, mean)
write.csv(s, "data/tier2-summary.csv", row.names = FALSE)

# the reference: the RMS over the variables of the standard deviation across
# its four runs, and its standard error; the long runs: the RMS over the
# variables of the difference between each run and the reference (range
# over the runs), and of the difference of their mean, against its
# standard error (that of the reference and of the mean of the long runs)
ref <- function(file) {
  x <- readRDS(file); case <- sub("\\.rds$", "", basename(file))
  P <- x$pips[-1, , drop = FALSE]
  v_ref <- apply(P, 1, var) / ncol(P)
  L <- lapply(list.files(file.path(long, "runs"),
                         pattern = paste0("^", case, "-[0-9]+-1.6e\\+07\\.rds$"),
                         full.names = TRUE), readRDS)
  Q <- sapply(L, function(z) z$mc[-1])
  ref_pip <- rowMeans(P)
  d <- sqrt(colMeans((Q - ref_pip)^2))
  data.frame(case = case, iterations = x$ref_iterations, p = x$p,
             runs = ncol(P), sd_MCMC = sqrt(mean(apply(P, 1, var))),
             se_ref = sqrt(mean(v_ref)),
             long_runs = ncol(Q), long_iterations = L[[1]]$L,
             long_diff_min = min(d), long_diff_max = max(d),
             long_mean_diff = sqrt(mean((rowMeans(Q) - ref_pip)^2)),
             long_mean_se = sqrt(mean(v_ref + apply(Q, 1, var) / ncol(Q))))
}
files <- list.files(file.path(main, "truth"), full.names = TRUE)
write.csv(do.call(rbind, lapply(files, ref)), "data/tier2-reference.csv",
          row.names = FALSE)
