# Score saved runs against a reference, from the PIP vectors each run keeps,
# so that the reference and the split of the variables can change without
# running the samplers again.  Efficiency and accuracy are against ADS
# (method = "MCMC" in run.R, "ADS" in gls-pips.R): above 1 favours the
# sampler.
#
#   Rscript tools/benchmarks/score-v4.R --kind=gls --runs=<dir>/ywj/runs \
#       --truth=<wTGS ref dir> --out=<csv>
#   Rscript tools/benchmarks/score-v4.R --kind=run --runs=<run.R out>/tasks \
#       --truth=<dir of <case>.rds references> --out=<csv>
#
# --kind=gls: gls-pips.R runs (runs/*.rds, one per sampler, rep and M); the
#   reference is the mean of the PIPs of <truth>/<case>-*.rds (wTGS chains).
#   The variables are split by the truth of the simulation (YWJ: the first
#   10 coefficients are non-zero; true / null) and, as Liang, Livingstone and
#   Griffin, by a reference PIP above 0.01 (imp / unimp).
# --kind=run: run.R tasks (tasks/*.rds, the PIPs of each estimator in
#   attr(, "pips"); the frequencies, estimator freq, are scored); the
#   reference is <truth>/<case>.rds (its pip, the intercept first).  Split
#   by a reference PIP above 0.01 only (no truth for real data).
#
# Output: one row per case, method and M: replicates, mean MSE of the PIPs
# (all, and each subset), mean CPU time, and accuracy and efficiency against
# ADS (the ratio of ADS's MSE, times its CPU time for efficiency); sampler
# gives a neutral label.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NA) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[1]) else default
}
kind <- opt("kind", "gls")
runs_dir <- path.expand(opt("runs"))
truth_dir <- path.expand(opt("truth"))
out_csv <- opt("out", "scores.csv")
cutoff <- as.numeric(opt("cutoff", "0.01"))

msub <- function(e, keep) if (any(keep)) mean(e[keep]^2) else NA_real_

label <- function(m) {
  m <- sub("^AMCMC", "CABS", m)
  lab <- c("MCMC" = "ADS", "ADS" = "ADS", "ASI" = "ASI", "PARNI" = "PARNI",
           "CABS-l0" = "CRAB", "CABS-a1" = "CRAB + ASI", "CABS" = "CRAB + PARNI",
           "CABS-m1" = "CRAB + PARNI + ASI")
  ifelse(m %in% names(lab), lab[m], m)
}

rows <- if (kind == "gls") {
  ref_cache <- list()
  reference <- function(case) {
    if (is.null(ref_cache[[case]])) {
      f <- list.files(truth_dir, paste0("^", case, "-"), full.names = TRUE)
      if (!length(f)) stop("no reference for ", case, " in ", truth_dir)
      ref_cache[[case]] <<- colMeans(do.call(rbind, lapply(f, function(x) readRDS(x)$pip)))
    }
    ref_cache[[case]]
  }
  lapply(list.files(runs_dir, "\\.rds$", full.names = TRUE), function(x) {
    r <- readRDS(x)
    ref <- reference(r$case)
    e <- r$pip - ref
    true <- seq_along(e) <= 10   # YWJ: beta*_1..10 non-zero
    data.frame(case = r$case, method = r$method, M = r$M, rep = r$rep, cpu = r$cpu,
               mse = mean(e^2), mse_true = msub(e, true), mse_null = msub(e, !true),
               mse_imp = msub(e, ref > cutoff), mse_unimp = msub(e, ref <= cutoff),
               n_imp = sum(ref > cutoff))
  })
} else {
  tr_cache <- list()
  lapply(list.files(runs_dir, "\\.rds$", full.names = TRUE), function(x) {
    t <- readRDS(x)
    pips <- attr(t, "pips")
    if (is.null(pips) || is.null(pips$freq)) return(NULL)
    case <- t$case[1]
    if (is.null(tr_cache[[case]])) {
      f <- file.path(truth_dir, paste0(case, ".rds"))
      if (!file.exists(f)) return(NULL)
      tr_cache[[case]] <<- readRDS(f)$pip
    }
    ref <- tr_cache[[case]][-1]
    e <- pips$freq[-1] - ref
    data.frame(case = case, method = t$method[1], M = t$M[1], rep = t$seed[1],
               cpu = t$cpu[1], mse = mean(e^2), mse_true = NA_real_, mse_null = NA_real_,
               mse_imp = msub(e, ref > cutoff), mse_unimp = msub(e, ref <= cutoff),
               n_imp = sum(ref > cutoff))
  })
}
d <- do.call(rbind, rows)
if (is.null(d) || !nrow(d)) stop("no runs scored")
cols <- c("mse", "mse_true", "mse_null", "mse_imp", "mse_unimp", "cpu")
a <- do.call(rbind, lapply(split(d, list(d$case, d$method, d$M), drop = TRUE), function(z)
  data.frame(case = z$case[1], method = z$method[1], M = z$M[1], reps = nrow(z),
             n_imp = z$n_imp[1], t(colMeans(z[, cols], na.rm = FALSE)))))
ads <- a[label(a$method) == "ADS", c("case", "M", cols)]
names(ads)[-(1:2)] <- paste0(cols, "_ads")
a <- merge(a, ads, by = c("case", "M"), all.x = TRUE)
for (s in c("", "_true", "_null", "_imp", "_unimp")) {
  # NA where ADS's error is at rounding level (e.g. true PIPs all 1 at SNR 3):
  # the ratio would only be noise, or the ratio of CPU times
  m0 <- a[[paste0("mse", s, "_ads")]]
  a[[paste0("accuracy", s)]] <- ifelse(m0 > 1e-14, m0 / a[[paste0("mse", s)]], NA_real_)
  a[[paste0("efficiency", s)]] <- a[[paste0("accuracy", s)]] * a$cpu_ads / a$cpu
}
a$sampler <- label(a$method)
a <- a[order(a$case, a$M, a$sampler), ]
write.csv(a, out_csv, row.names = FALSE)
cat("scored", nrow(d), "runs;", nrow(a), "rows in", out_csv, "\n")
