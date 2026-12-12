# The tier-2 summaries for the paper, from tools/benchmarks/run.R:
#   Rscript R/tier2-summary.R <tier2 out> <tecator100 out>
# <tier2 out>: --tier=2 --reps=10, the reference from MCMC and AMCMC-RB;
# <tecator100 out>: --cases=tecator100 --ref.methods=MCMC
# --ref.iterations=1e7 (the AMCMC-RB reference is wrong there: its chains
# stay among models of about 50 variables).  Writes data/tier2-summary.csv
# (means over the seeds, by case, variant and budget) and
# data/tier2-reference.csv (the agreement of the reference runs).
args <- commandArgs(TRUE)
main <- args[1]; tec <- args[2]
r <- read.csv(file.path(main, "results.csv"))
r <- r[r$case != "tecator100", ]
r <- rbind(r, read.csv(file.path(tec, "results.csv")))
stopifnot(all(is.na(r$error)))
r$variant <- paste0(r$method, ": ", r$estimator)
s <- aggregate(cbind(pip_rmse, pip_max, fit_rmse, cpu = cpu_time, n_models) ~
                 case + variant + budget + M, r, mean)
write.csv(s, "data/tier2-summary.csv", row.names = FALSE)

# the reference runs: the RMS over the variables of the standard deviation
# across a sampler's four runs, the RMS difference between the samplers'
# means, and the standard error of the reference (the mean of all runs)
ref <- function(file, name) {
  x <- readRDS(file)
  P <- x$pips[-1, , drop = FALSE]; cn <- colnames(P)
  sdw <- function(s) if (any(cn == s)) sqrt(mean(apply(P[, cn == s], 1, var))) else NA
  d <- if (all(c("MCMC", "AMCMC-RB") %in% cn))
         x$pip_sampler[-1, "MCMC"] - x$pip_sampler[-1, "AMCMC-RB"] else NA
  v <- rowSums(sapply(unique(cn), function(s)
         sum(cn == s) * apply(P[, cn == s, drop = FALSE], 1, var))) / ncol(P)^2
  data.frame(case = name, file = basename(dirname(dirname(file))),
             iterations = x$ref_iterations, p = x$p,
             sd_MCMC = sdw("MCMC"), sd_AMCMC_RB = sdw("AMCMC-RB"),
             diff_rmse = sqrt(mean(d^2)), diff_max = max(abs(d)),
             se_ref = sqrt(mean(v)),
             cpu_MCMC = mean(x$ref_cpu[cn == "MCMC"]),
             cpu_AMCMC_RB = mean(x$ref_cpu[cn == "AMCMC-RB"]))
}
files <- list.files(file.path(main, "truth"), full.names = TRUE)
out <- do.call(rbind, lapply(files, function(f) ref(f, sub("\\.rds$", "", basename(f)))))
out <- rbind(out, ref(file.path(tec, "truth", "tecator100.rds"), "tecator100 (MCMC, 1e7)"))
write.csv(out, "data/tier2-reference.csv", row.names = FALSE)
