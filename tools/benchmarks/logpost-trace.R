# The best log posterior found so far against the iteration, for ADS
# (MCMC), CRAB (AMCMC), ASI and PARNI at the tier-2 settings of run.R, and
# for the four reference runs (MCMC, 1e7 iterations, the seeds of run.R's
# references).  Unlike the trace plots of Liang, Livingstone and Griffin
# (2022, Fig. 5), BAS keeps each model once, so what is plotted is the
# iteration at which each model was first discovered, and the running
# maximum of log p(Y | M) + log p(M) over the models discovered so far.
#
# Needs a BAS build that records the iteration of discovery: a scratch
# copy of the package in which SetModel_lm() stores the global
# bas_trace_iter in the R2 slot of each model, and the CPU time since the
# sampler started (clock()) in the shrinkage slot, and the samplers of
# lm_mcmc_grow.c, lm_amcmc_growable.c, lm_asi.c and lm_parni.c set it at
# each iteration (counted over all chains).  The patch is not in the
# package.  The R2 of such a build triggers a warning about R2 = 1, which is
# suppressed here.
#
#   Rscript tools/benchmarks/logpost-trace.R --lib=<trace lib> --out=DIR \
#     [--cases=tecator100,Boston103,concrete91,protein88] [--M=65536]
#     [--seeds=5] [--cores=8] [--ref=1] [--methods=MCMC,AMCMC,ASI,PARNI]
# CRAB runs use keep.first.stage = TRUE, so that the models found in the
# burn-in and training are in the output (the default drops them).
# (also AMCMC-burnADS, AMCMC-burnASI: CRAB with amcmc.control$burnin
# "add-delete-swap" or "ASI"; AMCMC-old: CRAB with the local moves of
# before 2026-12-21, ASI's with probability 0.3)
# Writes DIR/runs/<case>-<method>-<seed>.rds (each run's record curve, the
# top models and the PIPs), then logpost-trace.csv (the curves) and
# logpost-trace-top.csv (the best models of every run).
args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
lib <- opt("lib", NA); out <- opt("out", "logpost-trace")
cases <- strsplit(opt("cases", "tecator100,Boston103,concrete91,protein88"), ",")[[1]]
M <- as.integer(opt("M", "65536")); seeds <- seq_len(as.integer(opt("seeds", "5")))
cores <- as.integer(opt("cores", "8")); do_ref <- opt("ref", "1") == "1"
ref_L <- as.numeric(opt("ref.iterations", "1e7"))
suppressMessages(library(BAS, lib.loc = lib))
source(file.path("tools", "benchmarks", "cases.R"))
all_cases <- tier2_cases(); names(all_cases) <- sapply(all_cases, `[[`, "name")
dir.create(file.path(out, "runs"), showWarnings = FALSE, recursive = TRUE)

run_one <- function(case, method, seed, M) {
  f <- case$formula; d <- case$data
  set.seed(seed)
  t0 <- proc.time()[["elapsed"]]
  fit <- suppressWarnings(switch(method,
    "MCMC" = bas.lm(f, data = d, method = "MCMC", MCMC.iterations = 2 * M,
                    burnin.iterations = max(1, M %/% 4)),
    "AMCMC" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                     burnin.iterations = max(1, M %/% 4),
                     train.iterations = max(1, M %/% 4),
                     keep.first.stage = TRUE),
    # the defaults before 2026-12-21: ASI's local moves with probability 0.3
    "AMCMC-old" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                         burnin.iterations = max(1, M %/% 4),
                         train.iterations = max(1, M %/% 4), keep.first.stage = TRUE,
                         amcmc.control = list(local.moves = "ASI", local = 0.3)),
    "AMCMC-burnADS" = , "AMCMC-burnASI" =
      bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
             burnin.iterations = max(1, M %/% 4), train.iterations = max(1, M %/% 4),
                     keep.first.stage = TRUE,
             amcmc.control = list(burnin = c("AMCMC-burnADS" = "add-delete-swap",
                                             "AMCMC-burnASI" = "ASI")[[method]])),
    "ASI" = bas.lm(f, data = d, method = "ASI", MCMC.iterations = 2 * M,
                   burnin.iterations = max(1, M %/% 2)),
    "PARNI" = bas.lm(f, data = d, method = "PARNI", MCMC.iterations = 2 * M,
                     burnin.iterations = max(1, M %/% 2)),
    "REF" = bas.lm(f, data = d, method = "MCMC", MCMC.iterations = ref_L,
                   burnin.iterations = ref_L / 10)))
  cpu <- proc.time()[["elapsed"]] - t0
  lp0 <- fit$logmarg + log(fit$priorprobs)
  o <- order(fit$R2, seq_along(lp0)); iter <- fit$R2[o]; lp <- lp0[o]
  # the CPU time of discovery, in the shrinkage slot (REF: not used)
  tm <- if (method == "REF") rep(NA_real_, length(o)) else cummax(fit$shrinkage[o])
  cm <- cummax(lp); rec <- c(TRUE, diff(cm) > 0)
  top <- order(-lp0)[seq_len(min(50, length(lp0)))]
  keys <- vapply(fit$which[top], function(w) paste(sort(w), collapse = ","), "")
  idx <- unique(round(seq(1, length(iter), length.out = 200)))
  list(case = case$name, method = method, seed = seed, cpu = cpu,
       total = max(iter), n_models = length(lp),
       curve = data.frame(iter = iter[rec], best = cm[rec], time = tm[rec]),
       n_by_iter = data.frame(iter = iter[idx], n = idx),
       top = data.frame(key = keys, lp = lp0[top]),
       pip = fit$probne0.MCMC)
}

methods <- strsplit(opt("methods", "MCMC,AMCMC,ASI,PARNI"), ",")[[1]]
jobs <- expand.grid(seed = seeds, method = methods,
                    case = cases, stringsAsFactors = FALSE)
if (do_ref) jobs <- rbind(expand.grid(seed = 1000 + 1:4, method = "REF", case = cases,
                                      stringsAsFactors = FALSE), jobs)
jobs$file <- file.path(out, "runs", with(jobs, paste0(case, "-", method, "-", seed, ".rds")))
# the long reference runs first (concrete91's take about an hour)
todo <- which(!file.exists(jobs$file))
message(length(todo), " runs to do of ", nrow(jobs))
invisible(parallel::mclapply(todo, function(k) {
  r <- run_one(all_cases[[jobs$case[k]]], jobs$method[k], jobs$seed[k], M)
  saveRDS(r, jobs$file[k]); message(jobs$file[k], " ", round(r$cpu), " s")
  NULL
}, mc.cores = cores, mc.preschedule = FALSE))

runs <- lapply(jobs$file[file.exists(jobs$file)], readRDS)
# (runs from before the CPU time was recorded have no time)
curves <- do.call(rbind, lapply(runs, function(r) {
  if (is.null(r$curve$time)) r$curve$time <- NA_real_
  cbind(case = r$case, method = r$method, seed = r$seed, total = r$total, cpu = r$cpu, r$curve)
}))
tops <- do.call(rbind, lapply(runs, function(r) cbind(case = r$case, method = r$method, seed = r$seed, r$top)))
write.csv(curves, file.path(out, "logpost-trace.csv"), row.names = FALSE)
write.csv(tops, file.path(out, "logpost-trace-top.csv"), row.names = FALSE)
message("results in ", out)
