# Plot and summarize the output of logpost-trace.R.
#   Rscript tools/benchmarks/logpost-trace-plot.R --out=DIR [--floor=-20]
# Writes DIR/logpost-trace.pdf and .png (best log posterior found so far,
# relative to the best known model, against the CPU time, log scale; for
# each case three panels, each CRAB against two others) and
# DIR/logpost-trace-summary.csv.
args <- commandArgs(TRUE)
opt <- function(name, default) {
  a <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default
}
out <- opt("out", "logpost-trace"); floor_gap <- as.numeric(opt("floor", "-20"))
runs <- lapply(Sys.glob(file.path(out, "runs", "*.rds")), readRDS)
cases <- intersect(c("tecator100", "Boston103", "concrete91", "protein88"),
                   unique(sapply(runs, `[[`, "case")))
methods <- c(AMCMC = "CRAB", MCMC = "ADS", PARNI = "PARNI", ASI = "ASI",
             "AMCMC-old" = "CRAB, old local moves (ASI, 0.3)",
             "AMCMC-burnADS" = "CRAB, ADS burn-in", "AMCMC-burnASI" = "CRAB, ASI burn-in",
             REF = "Reference (MCMC, 1e7)")
methods <- methods[names(methods) %in% c(unique(sapply(runs, `[[`, "method")))]
# one colour per sampler in every panel, at most three colours in a panel
# (slots of the dataviz palette; the pairs within a panel checked for
# colour-vision deficiency in CIELAB, the weaker pairs also differ in line
# type); the references gray and dashed
col <- c(AMCMC = "#257de0", MCMC = "#00b894", PARNI = "#f47230", ASI = "#6a4ce2",
         "AMCMC-old" = "#ee7fac", "AMCMC-burnADS" = "#f2a600", "AMCMC-burnASI" = "#ec4647",
         REF = "#777777")
lty <- c(AMCMC = 1, MCMC = 1, PARNI = 1, ASI = 4, "AMCMC-old" = 3,
         "AMCMC-burnADS" = 4, "AMCMC-burnASI" = 3, REF = 2)
panels <- list("CRAB, ADS and PARNI" = c("AMCMC", "MCMC", "PARNI"),
               "CRAB, ASI and old CRAB" = c("AMCMC", "ASI", "AMCMC-old"),
               "CRAB burn-ins" = c("AMCMC", "AMCMC-burnADS", "AMCMC-burnASI"))
panels <- lapply(panels, function(p) intersect(p, names(methods)))
panels <- panels[lengths(panels) > 0]

# best known model of each case: the best over every run
best <- sapply(cases, function(cs) max(sapply(Filter(function(r) r$case == cs, runs),
                                              function(r) max(r$curve$best))))
# the x axis: CPU seconds at discovery (recorded by the trace build); the
# references (no time recorded) at their average CPU time per iteration
xtime <- function(r) {
  if (!is.null(r$curve$time) && !all(is.na(r$curve$time)))
    c(pmax(r$curve$time, 1e-3), r$cpu)
  else c(pmax(r$curve$iter, 1), r$total) * r$cpu / r$total
}
xr <- range(unlist(lapply(runs, xtime)))
draw <- function() {
  op <- par(mfrow = c(length(cases), length(panels)), mar = c(3.6, 4, 2, 0.8),
            mgp = c(2.2, 0.6, 0), las = 1, cex.axis = 0.8, fg = "#444444",
            col.axis = "#444444", oma = c(0, 1.5, 0, 0))
  on.exit(par(op))
  for (cs in cases) {
    rr <- Filter(function(r) r$case == cs, runs)
    for (pn in names(panels)) {
      plot(NA, log = "x", xlim = c(1e-3, xr[2]), ylim = c(floor_gap, 1),
           xlab = "CPU seconds (log scale)", ylab = if (pn == names(panels)[1]) "best log posterior - best known" else "",
           main = paste0(cs, ": ", pn), font.main = 1, cex.main = 0.95, xaxt = "n", bty = "l")
      at <- 10^(-3:4); at <- at[at <= xr[2] * 1.01]
      axis(1, at = at, labels = format(at, scientific = FALSE, drop0trailing = TRUE))
      abline(h = 0, col = "#bbbbbb"); abline(h = seq(-20, -5, 5), col = "#eeeeee")
      for (m in c("REF", rev(panels[[pn]])))
        for (r in Filter(function(r) r$method == m, rr)) {
          y <- c(r$curve$best, tail(r$curve$best, 1)) - best[[cs]]
          lines(xtime(r), pmax(y, floor_gap), type = "s", col = adjustcolor(col[[m]], 0.9),
                lty = lty[[m]], lwd = if (m == "AMCMC") 1.4 else 1.1)
        }
      if (cs == cases[1]) {
        lg <- c(panels[[pn]], "REF")
        legend("bottomright", legend = methods[lg], col = col[lg], lty = lty[lg], lwd = 1.5,
               bty = "o", bg = "white", box.col = NA, cex = 0.75, text.col = "#333333")
      }
    }
  }
}
pdf(file.path(out, "logpost-trace.pdf"), width = 11, height = 3 * length(cases)); draw(); dev.off()
png(file.path(out, "logpost-trace.png"), width = 2200, height = 600 * length(cases), res = 200); draw(); dev.off()

# summary: for each run, the gap at the end, whether it found the best known
# model, and when; for the references also the models in the union of the
# runs' top 50 that a reference missed (exact for models better than that
# reference's own 50th best, which it would have kept in its top 50)
summ <- do.call(rbind, lapply(runs, function(r) {
  g <- tail(r$curve$best, 1) - best[[r$case]]
  hit <- r$curve$iter[which(r$curve$best >= best[[r$case]] - 1e-8)[1]]
  tt <- xtime(r)[seq_along(r$curve$best)]
  tw <- function(d) tt[which(r$curve$best >= best[[r$case]] - d)[1]]
  data.frame(case = r$case, method = r$method, seed = r$seed, total = r$total,
             cpu = r$cpu, n_models = r$n_models, final_gap = g,
             found_best = !is.na(hit), iter_found_best = if (is.na(hit)) NA else hit,
             cpu_within5 = tw(5), cpu_within1 = tw(1), cpu_found_best = tw(1e-8))
}))
miss <- do.call(rbind, lapply(cases, function(cs) {
  rr <- Filter(function(r) r$case == cs, runs)
  u <- do.call(rbind, lapply(rr, `[[`, "top")); u <- u[!duplicated(u$key), ]
  w <- exp(u$lp - best[[cs]])
  do.call(rbind, lapply(Filter(function(r) r$method == "REF", rr), function(r) {
    thr <- min(r$top$lp); cand <- u$lp > thr
    missed <- cand & !(u$key %in% r$top$key)
    data.frame(case = cs, method = "REF", seed = r$seed, n_missed = sum(missed),
               missed_mass_rel = sum(w[missed]) / sum(w[cand]),
               best_missed_gap = if (any(missed)) max(u$lp[missed]) - best[[cs]] else NA)
  }))
}))
summ <- merge(summ, miss, all.x = TRUE)
write.csv(summ, file.path(out, "logpost-trace-summary.csv"), row.names = FALSE)
print(summ[order(summ$case, summ$method, summ$seed),
           c("case", "method", "seed", "final_gap", "found_best", "iter_found_best",
             "n_models", "cpu", "n_missed", "missed_mass_rel", "best_missed_gap")], row.names = FALSE)
