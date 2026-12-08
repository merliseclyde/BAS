# Summaries of the benchmark results (results.csv from run.R): tables and
# plots in base graphics.
#
#   Rscript tools/benchmarks/summarize.R --out=DIR
#
# Writes summary.csv (means over the replicates), breakdowns.csv (runs
# where an estimator fails badly) and plots (error against the number of
# distinct models and against CPU time) to DIR.

args <- commandArgs(TRUE)
out <- sub("^--out=", "", grep("^--out=", args, value = TRUE))
if (length(out) == 0) out <- "benchmark-results"

r <- read.csv(file.path(out, "results.csv"), stringsAsFactors = FALSE)
failed <- r[!is.na(r$error), ]
r <- r[is.na(r$error), ]
r$variant <- paste(r$method, r$estimator, sep = ": ")
r$missing_bias <- r$missing_est - r$missing_true

if (is.null(r$logC_est)) r$logC_est <- NA
metrics <- c("pip_rmse", "pip_max", "tv", "missing_bias", "logC_err",
             "fit_rmse", "cpu", "n_models", "logC_est")
s <- aggregate(r[, metrics], by = r[, c("case", "budget", "M", "method", "estimator", "variant")],
               FUN = mean, na.rm = TRUE)
s <- s[order(s$case, s$budget, s$method, s$estimator), ]
write.csv(s, file.path(out, "summary.csv"), row.names = FALSE)

# breakdowns: an estimate far from the truth in some run
bad <- r$tv > 0.5 | abs(r$logC_err) > 1 | abs(r$missing_bias) > 0.2 |
  r$pip_max > 0.3
bd <- r[!is.na(bad) & bad, ]
keys <- bd[, c("case", "budget", "variant")]
cnt <- aggregate(list(runs = rep(1, nrow(bd))), by = keys, FUN = sum)
mns <- aggregate(bd[, c("tv", "pip_max", "logC_err", "missing_bias")], by = keys,
                 FUN = mean, na.rm = TRUE)
bd <- merge(cnt, mns)
bd <- bd[order(bd$case, bd$budget, -bd$runs), ]
write.csv(bd, file.path(out, "breakdowns.csv"), row.names = FALSE)
if (nrow(failed)) write.csv(failed, file.path(out, "failed.csv"), row.names = FALSE)

# ---- plots -------------------------------------------------------------------

# the plots show the main estimator of each sampler (all are in the tables)
main_variants <- c("BAS: renorm", "MCMC: freq", "MCMC+BAS: BFPS", "MCMC+BAS-dep: BFPS",
                   "MCMC+BAS-dep-2M: BFPS", "AMCMC: freq", "AMCMC-IS: HT",
                   "AMCMC-IS: Bayes_HT", "AMCMC-IS: Bayes_Basu", "ASI: freq", "ASI-init: freq")
variants <- intersect(main_variants, unique(s$variant))
if (length(variants) == 0) variants <- unique(s$variant)
pal <- c("black", "grey50", "#a6761d", "#1b9e77", "#66c2a5", "#d95f02",
         "#7570b3", "#8da0cb", "#e7298a", "#66a61e", "#e6ab02", "#1f78b4")
cols <- setNames(rep(pal, length.out = length(variants)), variants)
ltys <- setNames(ifelse(grepl("renorm|freq|2M", variants), 2, 1), variants)

plot_metric <- function(metric, xvar, file, log_y = TRUE) {
  cs <- unique(s$case)
  png(file, width = 1600, height = 1200, res = 120)
  op <- par(mfrow = c(ceiling((length(cs) + 1) / 4), 4), mar = c(4, 4, 2, 1),
            oma = c(0, 0, 2, 0))
  for (k in cs) {
    d <- s[s$case == k, ]
    y <- abs(d[[metric]])
    if (log_y) y <- pmax(y, 1e-5)
    plot(d[[xvar]], y, type = "n", log = if (log_y) "xy" else "x",
         xlab = xvar, ylab = metric, main = k)
    for (v in variants) {
      dv <- d[d$variant == v, ]
      dv <- dv[order(dv[[xvar]]), ]
      yv <- abs(dv[[metric]])
      if (log_y) yv <- pmax(yv, 1e-5)
      lines(dv[[xvar]], yv, col = cols[v], lty = ltys[v], type = "b", pch = 16, cex = 0.6)
    }
  }
  # the legend in the next empty panel
  plot.new()
  legend("topleft", legend = variants, col = cols, lty = ltys, pch = 16,
         bty = "n", cex = 0.9)
  mtext(paste(metric, "against", xvar, "(means over replicates)"), outer = TRUE)
  par(op)
  dev.off()
}

# (tier 2 has no exact posterior: no tv, missing mass or log C error)
has <- function(m) any(is.finite(s[[m]]))
for (m in Filter(has, c("pip_rmse", "tv", "fit_rmse"))) {
  plot_metric(m, "n_models", file.path(out, paste0(m, "_vs_models.png")))
  plot_metric(m, "cpu", file.path(out, paste0(m, "_vs_cpu.png")))
}
if (has("missing_bias"))
  plot_metric("missing_bias", "n_models", file.path(out, "missing_bias_vs_models.png"))
if (has("logC_err"))
  plot_metric("logC_err", "n_models", file.path(out, "logC_err_vs_models.png"))

# the best variant per case and metric at the largest budget
best <- do.call(rbind, lapply(split(s[s$budget == 3, ], s$case[s$budget == 3]), function(d) {
  data.frame(case = d$case[1],
             pip = d$variant[which.min(d$pip_rmse)],
             model_probs = if (any(is.finite(d$tv))) d$variant[which.min(d$tv)] else NA,
             fitted = d$variant[which.min(d$fit_rmse)])
}))
write.csv(best, file.path(out, "best.csv"), row.names = FALSE)
print(best, row.names = FALSE)
