# The length of the MCMC stage of method = "MCMC+BAS" with postprob.method = "BFPS_Basu":
# train.iterations as a multiple of n.models (M), with no burnin, with the independent and
# dependent trees, with and without updating the dependent tree in the BAS
# stage (update = M + 1 is no update; NULL is the default, every M / 10
# models), on the tier 1 cases at the budgets 1 and 2 of run.R.
#
#   Rscript tools/benchmarks/mcmcbas-length.R --lib=LIB --out=DIR [--reps=5] [--cores=2]
#
# Uses the exact posteriors in DIR/truth (from run.R) and writes
# DIR/mcmcbas-length.rds and DIR/mcmcbas-length.csv (medians over replicates).

args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
lib <- opt("lib", NA)
out <- opt("out", "benchmark-results")
reps <- as.integer(opt("reps", 5))
cores <- as.integer(opt("cores", 2))
if (!is.na(lib)) .libPaths(c(lib, .libPaths()))

# the helpers of run.R (the cases, the truth, the budgets and the metrics)
src <- readLines(file.path("tools", "benchmarks", "run.R"))
start <- grep("^source\\(file.path", src)[1]
stop_ <- grep("^# ---- run ----", src) - 1
eval(parse(text = src[start:stop_]))
suppressMessages(library(BAS))
library(parallel)
cases <- tier1_cases()

grid <- rbind(
  expand.grid(frac = c(1/16, 1/8, 1/4, 1/2, 1, 2, 4), tree = "independent",
              upd = "none", stringsAsFactors = FALSE),
  expand.grid(frac = c(1/16, 1/8, 1/4, 1/2, 1, 2, 4), tree = "dependent",
              upd = c("none", "default"), stringsAsFactors = FALSE))
grid <- merge(grid, expand.grid(case = names(cases), budget = 1:2, seed = seq_len(reps),
                                stringsAsFactors = FALSE))

res <- mclapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]
  cs <- cases[[g$case]]
  tr <- truth_for(cs)
  M <- budget_models(tr$p, g$budget)
  set.seed(g$seed)
  t0 <- proc.time()[["elapsed"]]
  f <- tryCatch(suppressWarnings(
    bas.lm(cs$formula, data = cs$data, method = "MCMC+BAS", n.models = M,
           burnin.iterations = 0, train.iterations = max(1, round(g$frac * M)),
           postprob.method = "BFPS_Basu",
           tree.prob = g$tree, update = if (g$upd == "none") M + 1 else NULL)),
    error = function(e) NULL)
  if (is.null(f)) return(NULL)
  cpu <- proc.time()[["elapsed"]] - t0
  masks <- model_masks(f$which)
  p_true <- exp(tr$lw[masks + 1] - tr$logC)
  data.frame(g, M = M, cpu = cpu,
             pip_rmse = sqrt(mean((f$probne0 - tr$pip)[-1]^2)),
             tv = 0.5 * (sum(abs(f$postprobs - p_true)) + 1 - sum(p_true)),
             logC_err = f$logC - tr$logC,
             missing_bias = f$missing.mass - (1 - sum(p_true)))
}, mc.cores = cores)
res <- do.call(rbind, res)
saveRDS(res, file.path(out, "mcmcbas-length.rds"))
med <- aggregate(cbind(pip_rmse, tv, abs_logC_err = abs(logC_err), cpu) ~
                   case + budget + tree + upd + frac, res, median)
write.csv(med, file.path(out, "mcmcbas-length.csv"), row.names = FALSE)
print(aggregate(cbind(pip_rmse, tv, abs_logC_err) ~ budget + tree + upd + frac, med, median),
      digits = 3, row.names = FALSE)
