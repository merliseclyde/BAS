# Is a long MCMC run a good reference for tier 2?  For each case, seed and
# run length, MCMC (add-delete-swap) with coefficients = FALSE, and two
# estimates of the PIPs from the same run: the Monte Carlo frequencies
# (probne0.MCMC) and the renormalized marginal likelihoods of the models
# visited (probne0.RN).  If the chain has covered the posterior mass, the
# two agree to within the Monte Carlo error of the frequencies, which falls
# as N^(-1/2); if not, their difference levels off at the bias of the
# renormalized estimate (the mass of the models not visited).
#
#   Rscript tools/benchmarks/mcmc-reference.R [--lib=PATH] [--out=DIR]
#       [--cases=a,b] [--seeds=4] [--lengths=1e6,4e6,1.6e7] [--cores=8]
#
# Writes <out>/runs/<case>-<seed>-<length>.rds (resumes from them),
# <out>/summary.csv (by case and length) and <out>/mcmc-reference.pdf:
#   page 1  by case, against the number of iterations (log-log): the RMS
#           over variables of MC - RN (mean over seeds), the standard error
#           of the MC PIPs from the spread across seeds, and the same for
#           the RN PIPs; agreement means MC - RN near the MC SE;
#   page 2  by case, at the longest run, RN against MC PIPs (one colour per
#           seed), with the line y = x;
#   page 3  by case, MC - RN at the longest run by variable, with
#           +-2 SE of the MC PIPs (across seeds).
# The coverage (cov_hat) is estimated from the models visited often: for a
# model g, freq_g / N estimates pi(g), and RN_g = pi(g) / coverage, so over
# the models with freq >= 25, sum(freq / N) / sum(RN) estimates the
# posterior mass of the models visited.
# The seeds are 1001, 1002, ..., as the tier 2 reference of run.R.  Set
# VECLIB_MAXIMUM_THREADS=1.

args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a) == 0) default else sub(paste0("^--", name, "="), "", a[1])
}
lib <- opt("lib", NA)
out <- opt("out", "mcmc-reference")
seeds <- 1000 + seq_len(as.integer(opt("seeds", "4")))
lengths <- as.numeric(strsplit(opt("lengths", "1e6,4e6,1.6e7"), ",")[[1]])
cores <- as.integer(opt("cores", "8"))
only_cases <- opt("cases", NA)

if (!is.na(lib)) suppressMessages(library(BAS, lib.loc = lib)) else
  suppressMessages(library(BAS))
source(file.path("tools", "benchmarks", "cases.R"))
cases <- tier2_cases()
if (!is.na(only_cases)) cases <- cases[strsplit(only_cases, ",")[[1]]]
dir.create(file.path(out, "runs"), recursive = TRUE, showWarnings = FALSE)

run_one <- function(case, seed, L) {
  file <- file.path(out, "runs", sprintf("%s-%d-%g.rds", case$name, seed, L))
  if (file.exists(file)) return(readRDS(file))
  set.seed(seed)
  t0 <- proc.time()
  f <- bas.lm(case$formula, data = case$data, method = "MCMC",
              MCMC.iterations = L, burnin.iterations = L / 10,
              coefficients = FALSE)
  t1 <- proc.time() - t0
  N <- sum(f$freq)
  top <- f$freq >= 25
  res <- list(case = case$name, seed = seed, L = L, namesx = f$namesx,
              mc = f$probne0.MCMC, rn = f$probne0.RN, n_models = f$n.models,
              N = N, cov_hat = if (any(top)) sum(f$freq[top] / N) /
                                 sum(f$postprobs.RN[top]) else NA,
              size_mc = sum(f$size * f$freq) / N,
              size_rn = sum(f$size * f$postprobs.RN),
              cpu = t1[["user.self"]] + t1[["sys.self"]],
              elapsed = t1[["elapsed"]])
  saveRDS(res, file)
  res
}

# the longest runs first, so that they do not wait at the end
jobs <- expand.grid(seed = seeds, case = names(cases), L = sort(lengths, TRUE),
                    stringsAsFactors = FALSE)
runs <- parallel::mclapply(seq_len(nrow(jobs)), function(k) {
  t0 <- proc.time()[["elapsed"]]
  r <- tryCatch(run_one(cases[[jobs$case[k]]], jobs$seed[k], jobs$L[k]),
                error = function(e) e)
  if (inherits(r, "error")) {
    message(sprintf("%-13s seed %d L %g: ERROR %s", jobs$case[k], jobs$seed[k],
                    jobs$L[k], conditionMessage(r)))
    return(NULL)
  }
  message(sprintf("%-13s seed %d L %-7g %6.0f s  %8d models", jobs$case[k],
                  jobs$seed[k], jobs$L[k], proc.time()[["elapsed"]] - t0,
                  r$n_models))
  r
}, mc.cores = cores, mc.preschedule = FALSE)
runs <- Filter(Negate(is.null), runs)

# ---- summary ---------------------------------------------------------------

key <- sapply(runs, function(r) paste(r$case, r$L))
summ <- do.call(rbind, lapply(split(runs, key), function(rs) {
  mc <- sapply(rs, `[[`, "mc")[-1, , drop = FALSE]   # drop the intercept
  rn <- sapply(rs, `[[`, "rn")[-1, , drop = FALSE]
  k <- ncol(mc)
  d <- mc - rn
  se_mc <- if (k > 1) apply(mc, 1, sd) / sqrt(k) else NA
  data.frame(case = rs[[1]]$case, L = rs[[1]]$L, seeds = k,
             # one run: MC - RN, RMS over variables, mean over seeds
             diff_rms = mean(sqrt(colMeans(d^2))),
             diff_max = max(abs(d)),
             # sd of one run's PIPs across seeds, RMS over variables
             sd_mc = if (k > 1) sqrt(mean(apply(mc, 1, var))) else NA,
             sd_rn = if (k > 1) sqrt(mean(apply(rn, 1, var))) else NA,
             # the means over seeds: their difference against its SE
             mean_diff_rms = sqrt(mean(rowMeans(d)^2)),
             se_mc_rms = sqrt(mean(se_mc^2)),
             z_max = if (k > 1) max(abs(rowMeans(d)) / pmax(se_mc, 1e-4)) else NA,
             cov_hat = mean(sapply(rs, `[[`, "cov_hat")),
             n_models = mean(sapply(rs, `[[`, "n_models")),
             size_mc = mean(sapply(rs, `[[`, "size_mc")),
             size_rn = mean(sapply(rs, `[[`, "size_rn")),
             cpu = mean(sapply(rs, `[[`, "cpu")))
}))
summ <- summ[order(summ$case, summ$L), ]
rownames(summ) <- NULL
write.csv(summ, file.path(out, "summary.csv"), row.names = FALSE)
print(summ, digits = 3)

# ---- plots -----------------------------------------------------------------

pdf(file.path(out, "mcmc-reference.pdf"), width = 10, height = 7)
cs <- unique(summ$case)
grid <- c(ceiling(length(cs) / 3), min(3, length(cs)))

par(mfrow = grid, mar = c(4, 4, 2.5, 1), oma = c(0, 0, 2, 0))
for (cc in cs) {
  x <- summ[summ$case == cc, ]
  y <- cbind(x$diff_rms, x$sd_mc, x$sd_rn)
  matplot(x$L, y, log = "xy", type = "b", pch = 1:3, lty = 1,
          col = c("black", "steelblue", "darkorange"), xlab = "iterations",
          ylab = "RMS over variables", main = cc, ylim = range(y[y > 0], na.rm = TRUE))
  # the N^(-1/2) slope through the first MC sd
  if (!is.na(x$sd_mc[1]))
    lines(x$L, x$sd_mc[1] * sqrt(x$L[1] / x$L), lty = 3, col = "grey40")
  mtext(sprintf("coverage %.2f at %g", x$cov_hat[nrow(x)], x$L[nrow(x)]),
        side = 3, line = 0.1, cex = 0.7)
}
legend("bottomleft", c("MC - RN (one run)", "sd of MC across seeds",
                       "sd of RN across seeds", "N^(-1/2)"),
       col = c("black", "steelblue", "darkorange", "grey40"),
       lty = c(1, 1, 1, 3), pch = c(1:3, NA), bty = "n", cex = 0.8)
mtext("MCMC: frequencies (MC) against renormalized (RN) PIPs", outer = TRUE)

par(mfrow = grid, mar = c(4, 4, 2.5, 1), oma = c(0, 0, 2, 0))
Lmax <- max(sapply(runs, `[[`, "L"))
for (cc in cs) {
  rs <- Filter(function(r) r$case == cc && r$L == max(summ$L[summ$case == cc]), runs)
  plot(c(0, 1), c(0, 1), type = "n", xlab = "MC PIP", ylab = "RN PIP",
       main = sprintf("%s (%g iterations)", cc, rs[[1]]$L))
  abline(0, 1, col = "grey")
  for (i in seq_along(rs)) points(rs[[i]]$mc[-1], rs[[i]]$rn[-1], col = i, pch = 20, cex = 0.7)
}
mtext("PIPs from the longest runs, one colour per seed", outer = TRUE)

par(mfrow = grid, mar = c(4, 4, 2.5, 1), oma = c(0, 0, 2, 0))
for (cc in cs) {
  rs <- Filter(function(r) r$case == cc && r$L == max(summ$L[summ$case == cc]), runs)
  mc <- sapply(rs, `[[`, "mc")[-1, , drop = FALSE]
  rn <- sapply(rs, `[[`, "rn")[-1, , drop = FALSE]
  d <- mc - rn
  se <- if (ncol(mc) > 1) apply(mc, 1, sd) / sqrt(ncol(mc)) else rep(NA, nrow(mc))
  j <- seq_len(nrow(d))
  plot(j, rowMeans(d), pch = 20, xlab = "variable", ylab = "MC - RN",
       main = cc, ylim = range(c(d, 2 * se, -2 * se), na.rm = TRUE))
  for (i in seq_len(ncol(d))) points(j, d[, i], col = adjustcolor(i, 0.4), pch = ".")
  lines(j, 2 * se, col = "steelblue"); lines(j, -2 * se, col = "steelblue")
  abline(h = 0, col = "grey")
}
mtext("MC - RN by variable at the longest run: mean over seeds (dots), +-2 SE of the MC mean",
      outer = TRUE)
invisible(dev.off())
message("wrote ", file.path(out, "summary.csv"), " and ",
        file.path(out, "mcmc-reference.pdf"))
