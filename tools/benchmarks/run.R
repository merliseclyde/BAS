# Benchmarks of the samplers and estimators of BAS against the exact
# posterior (tier 1: p <= 20, by enumeration).
#
#   Rscript tools/benchmarks/run.R [--lib=PATH] [--out=DIR] [--reps=10]
#                                  [--cores=2] [--cases=a,b] [--methods=a,b]
#
# Each sampler is run once per case, budget and seed, and every estimator
# that applies to its output is evaluated (one row of results.csv per
# case, method, estimator, budget and seed).  The budgets are fractions
# 1/128, 1/32 and 1/8 of the 2^p models (M models); the MCMC samplers run
# 2M iterations after a burnin of M/4 (MCMC) or M/2 (AMCMC, the MCMC stage
# of MCMC+BAS).  Metrics, against the exact posterior:
#   pip_rmse, pip_max   marginal inclusion probabilities (not the intercept)
#   tv                  total variation distance of the model probabilities,
#                       with probability 0 for the models not sampled
#   l1_sampled          sum of |error| over the models sampled
#   missing_est, missing_true  probability of the models not sampled
#   logC_err            error in log C, C = sum over models of
#                       p(Y | M) p(M) (for "renorm", the sum over the models
#                       sampled, a lower bound)
#   fit_rmse            BMA fitted values, RMSE / sd(y)
#   cpu                 elapsed seconds of the call to bas.lm()
#   n_models            distinct models in the result

args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a) == 0) default else sub(paste0("^--", name, "="), "", a[1])
}
lib <- opt("lib", NA)
out <- opt("out", "benchmark-results")
reps <- as.integer(opt("reps", "10"))
cores <- as.integer(opt("cores", "2"))
only_cases <- opt("cases", NA)
only_methods <- opt("methods", NA)

if (!is.na(lib)) {
  suppressMessages(library(BAS, lib.loc = lib))
} else {
  suppressMessages(library(BAS))
}
source(file.path("tools", "benchmarks", "cases.R"))
dir.create(file.path(out, "tasks"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "truth"), recursive = TRUE, showWarnings = FALSE)

# ---- helpers ---------------------------------------------------------------

# models as integer bit masks of the predictors (the intercept, 0, dropped)
model_masks <- function(which) {
  idx <- unlist(which)
  id <- rep(seq_along(which), lengths(which))
  keep <- idx > 0
  m <- numeric(length(which))
  s <- rowsum(2^(idx[keep] - 1), id[keep], reorder = TRUE)
  m[as.integer(rownames(s))] <- s[, 1]
  m
}

# BMA posterior mean of the slopes with model weights w:
# sum_i w_i E[g/(1+g) | Y, M_i] beta_hat_i
bma_slopes <- function(f, w) {
  idx <- unlist(f$which)
  b <- unlist(f$mle)
  wt <- rep(w * f$shrinkage, lengths(f$which))
  keep <- idx > 0
  s <- rowsum(wt[keep] * b[keep], idx[keep])
  beta <- numeric(f$n.vars - 1)
  beta[as.integer(rownames(s))] <- s[, 1]
  beta
}

centered_X <- function(case) {
  X <- model.matrix(case$formula, case$data)[, -1, drop = FALSE]
  sweep(X, 2, colMeans(X))
}

log_sum_exp <- function(x) {
  x <- x[is.finite(x)]
  m <- max(x)
  m + log(sum(exp(x - m)))
}

truth_for <- function(case) {
  file <- file.path(out, "truth", paste0(case$name, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  X <- centered_X(case)
  p <- ncol(X)
  ex <- bas.lm(case$formula, data = case$data, method = "BAS", n.models = 2^p)
  stopifnot(ex$n.models == 2^p)
  lw <- rep(-Inf, 2^p)
  lw[model_masks(ex$which) + 1] <- ex$logmarg + ex$logprior
  logC <- log_sum_exp(lw)
  beta <- bma_slopes(ex, ex$postprobs)
  y <- model.response(model.frame(case$formula, case$data))
  tr <- list(lw = lw, logC = logC, pip = ex$probne0, fitted = drop(X %*% beta),
             sdy = sd(y), p = p, namesx = ex$namesx)
  saveRDS(tr, file)
  tr
}

budget_models <- function(p, level) {
  max(16, round(2^p * c(1 / 128, 1 / 32, 1 / 8)[level]))
}

# ---- the samplers ----------------------------------------------------------

methods <- c("BAS", "MCMC", "MCMC+BAS", "MCMC+BAS-dep", "MCMC+BAS-dep-short",
             "AMCMC", "AMCMC-IS", "ASI")

# the length of the MCMC stage of MCMC+BAS: the recommendation from the
# experiments in tools/benchmarks/mcmcbas-length.R, at least twice the
# number of models and 2 p^2 (to estimate the covariance of the indicators
# for the dependent tree); "-short" is the previous setting, M / 2
mcmcbas_burnin <- function(M, p) as.integer(max(2 * M, 2 * p^2))

run_sampler <- function(case, method, M, p) {
  f <- case$formula
  d <- case$data
  switch(method,
    "BAS" = bas.lm(f, data = d, method = "BAS", n.models = M),
    "MCMC" = bas.lm(f, data = d, method = "MCMC", MCMC.iterations = 2 * M,
                    burnin.iterations = max(1, M %/% 4)),
    "MCMC+BAS" = bas.lm(f, data = d, method = "MCMC+BAS", n.models = M,
                        burnin.iterations = mcmcbas_burnin(M, p), estimator = "BFPS"),
    "MCMC+BAS-dep" = bas.lm(f, data = d, method = "MCMC+BAS", n.models = M,
                            burnin.iterations = mcmcbas_burnin(M, p),
                            estimator = "BFPS", tree.prob = "dependent"),
    "MCMC+BAS-dep-short" = bas.lm(f, data = d, method = "MCMC+BAS", n.models = M,
                                  burnin.iterations = max(1, M %/% 2),
                                  estimator = "BFPS", tree.prob = "dependent"),
    "AMCMC" = bas.lm(f, data = d, method = "AMCMC", MCMC.iterations = 2 * M,
                     burnin.iterations = max(1, M %/% 2)),
    "AMCMC-IS" = bas.lm(f, data = d, method = "AMCMC", importance.sampling = TRUE,
                        MCMC.iterations = 2 * M, burnin.iterations = max(1, M %/% 2)),
    "ASI" = bas.lm(f, data = d, method = "ASI", MCMC.iterations = 2 * M,
                   burnin.iterations = max(1, M %/% 2))
  )
}

# the estimators that apply to the output of a sampler: model probabilities
# (post), BMA weights (bma), PIPs, the estimated missing mass and log C
estimators_for <- function(f, method, M) {
  lw <- f$logmarg + f$logprior
  renorm <- list(post = f$postprobs.RN, bma = f$postprobs.RN, pip = f$probne0.RN,
                 missing = 0, logC = log_sum_exp(lw))
  freq <- list(post = f$freq / sum(f$freq), bma = f$freq / sum(f$freq),
               pip = f$probne0.MCMC, missing = 0, logC = NA)
  switch(method,
    "BAS" = list(renorm = list(post = f$postprobs, bma = f$postprobs, pip = f$probne0,
                               missing = 0, logC = log_sum_exp(lw))),
    "MCMC" = , "AMCMC" = list(freq = freq, renorm = renorm),
    # Rao-Blackwellized PIPs; the model probabilities are the frequencies
    "ASI" = list(freq = freq, renorm = renorm,
                 RB = modifyList(freq, list(pip = f$probne0.RB))),
    "MCMC+BAS" = , "MCMC+BAS-dep" = , "MCMC+BAS-dep-short" = list(
      renorm = renorm,
      BFPS = list(post = f$postprobs, bma = f$postprobs.bma, pip = f$probne0,
                  missing = f$missing.mass, logC = f$logC)),
    "AMCMC-IS" = {
      res <- list(renorm = renorm)
      for (est in c("HT", "HH", "Bayes_HT", "Bayes_Basu")) {
        r <- BAS:::.fps.estimates(est, f$logmarg, f$logprior, log(f$sampleprobs),
                                  f$freq, f$which, f$n.vars, 2 * M, f$Pq)
        res[[est]] <- list(post = r$postprobs,
                           bma = if (is.null(r$postprobs.bma)) r$postprobs else r$postprobs.bma,
                           pip = r$probne0, missing = r$missing.mass, logC = r$logC)
      }
      res
    })
}

run_task <- function(task, cases) {
  file <- file.path(out, "tasks", paste0(task$id, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  case <- cases[[task$case]]
  tr <- truth_for(case)
  X <- centered_X(case)
  M <- budget_models(tr$p, task$budget)
  set.seed(task$seed)
  t0 <- proc.time()[["elapsed"]]
  f <- tryCatch(suppressWarnings(run_sampler(case, task$method, M, tr$p)),
                error = function(e) e)
  cpu <- proc.time()[["elapsed"]] - t0
  base <- data.frame(case = task$case, method = task$method, budget = task$budget,
                     M = M, seed = task$seed, cpu = cpu)
  if (inherits(f, "error")) {
    res <- cbind(base, estimator = NA, error = conditionMessage(f))
    saveRDS(res, file)
    return(res)
  }
  masks <- model_masks(f$which)
  p_true <- exp(tr$lw[masks + 1] - tr$logC)
  sampled_true <- sum(p_true)
  rows <- lapply(names(ests <- estimators_for(f, task$method, M)), function(e) {
    v <- ests[[e]]
    beta <- bma_slopes(f, v$bma / sum(v$bma))
    l1 <- sum(abs(v$post - p_true))
    data.frame(base, estimator = e, error = NA,
               n_models = f$n.models,
               pip_rmse = sqrt(mean((v$pip - tr$pip)[-1]^2)),
               pip_max = max(abs(v$pip - tr$pip)[-1]),
               tv = 0.5 * (l1 + 1 - sampled_true),
               l1_sampled = l1,
               missing_est = v$missing, missing_true = 1 - sampled_true,
               logC_err = v$logC - tr$logC,
               fit_rmse = sqrt(mean((drop(X %*% beta) - tr$fitted)^2)) / tr$sdy)
  })
  res <- do.call(rbind, rows)
  saveRDS(res, file)
  res
}

# ---- run -------------------------------------------------------------------

cases <- tier1_cases()
if (!is.na(only_cases)) cases <- cases[strsplit(only_cases, ",")[[1]]]
if (!is.na(only_methods)) methods <- strsplit(only_methods, ",")[[1]]

# the exact posteriors first (each enumeration is large for p = 20)
for (k in names(cases)) {
  t0 <- proc.time()[["elapsed"]]
  invisible(truth_for(cases[[k]]))
  message(sprintf("truth %-10s %.0f s", k, proc.time()[["elapsed"]] - t0))
}

tasks <- expand.grid(seed = seq_len(reps), budget = 1:3, method = methods,
                     case = names(cases), stringsAsFactors = FALSE)
tasks$id <- with(tasks, paste(case, gsub("[^A-Za-z0-9]", "_", method), budget, seed, sep = "-"))
message(nrow(tasks), " runs")
results <- parallel::mclapply(split(tasks, seq_len(nrow(tasks))), run_task,
                              cases = cases, mc.cores = cores,
                              mc.preschedule = FALSE)
bad <- vapply(results, function(r) inherits(r, "try-error"), NA)
if (any(bad)) message(sum(bad), " runs failed in mclapply")
results <- do.call(rbind, lapply(results[!bad], function(r) {
  cols <- c("case", "method", "budget", "M", "seed", "cpu", "estimator", "error",
            "n_models", "pip_rmse", "pip_max", "tv", "l1_sampled", "missing_est",
            "missing_true", "logC_err", "fit_rmse")
  for (cc in setdiff(cols, names(r))) r[[cc]] <- NA
  r[, cols]
}))
write.csv(results, file.path(out, "results.csv"), row.names = FALSE)
message("results in ", file.path(out, "results.csv"))
