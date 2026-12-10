# Follow-up to R/run-adaptive-study.R (study 2), same targets, run lengths,
# replicates and starting models (so add-delete, ASI and the c = 64 runs are
# read from study 2's cache):
#  (a) stronger shrinkage: n_prior = 256 p, 1024 p;
#  (b) n_prior a fraction f of the run length (f = 0.05, 0.2);
#  (c) forgetting the early draws (S and t halved at t = 2^k), with c = 4, 64;
#  (d) reordering only in the first tenth of the run (c = 64);
#  (e) zeta ~ U(0, 1) and U(0, 1/2) against zeta tuned to tau (c = 64, 256);
# and (f) a trace of zeta and the acceptance along the run (coupled, tau and
# U(0,1), c = 64, 10^4 iterations, 5 replicates) for why tuned zeta beat a
# random one.  Writes data/adaptive-study3.rds and data/adaptive-trace.rds.
#   VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BAS_LIB=<lib> \
#     Rscript R/run-adaptive-study3.R [cores]
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args)) as.integer(args[1]) else 8
lib <- Sys.getenv("BAS_LIB", unset = NA)
if (!is.na(lib)) library(BAS, lib.loc = lib) else library(BAS)
source("R/exact-kernels.R"); source("R/exact-study.R"); source("R/adaptive-sampler.R")
targets <- c(study_targets(), study_targets12())
reps <- 20
iters <- c(2500, 10000, 40000)
cfg <- rbind(
  data.frame(sampler = c("add-delete", "ASI"), shrink = NA),
  expand.grid(sampler = "coupled, tau",
              shrink = c("c=64", "c=256", "c=1024", "f=0.05", "f=0.2",
                         "c=4 forget", "c=64 forget", "c=64 stop"), stringsAsFactors = FALSE),
  expand.grid(sampler = "independence", shrink = c("c=64", "c=256", "c=1024", "f=0.2"),
              stringsAsFactors = FALSE),
  expand.grid(sampler = c("coupled, U(0,1)", "coupled, U(0,.5)"), shrink = c("c=64", "c=256"),
              stringsAsFactors = FALSE))
jobs <- merge(merge(cfg, data.frame(target = names(targets))),
              expand.grid(iter = iters, rep = seq_len(reps)))
dir.create("cache/adaptive", recursive = TRUE, showWarnings = FALSE)
# n_prior, and the options, from the label
opts <- function(shrink, p, iter) {
  if (is.na(shrink)) return(list(np = p, forget = FALSE, ru = Inf))
  w <- strsplit(shrink, " ")[[1]]
  np <- if (grepl("^f=", w[1])) max(1, as.numeric(sub("f=", "", w[1])) * iter) else
    p * as.numeric(sub("c=", "", w[1]))
  list(np = np, forget = "forget" %in% w, ru = if ("stop" %in% w) iter / 10 else Inf)
}
run <- function(i) {
  jb <- jobs[i, ]
  file <- sprintf("cache/adaptive/%s_%s_%s_%d_%d.rds", jb$target, gsub("[^A-Za-z0-9]", "", jb$sampler),
                  gsub("[^A-Za-z0-9]", "", jb$shrink), jb$iter, jb$rep)
  if (file.exists(file)) return(readRDS(file)[, c(names(jb), "p", "pip_rmse", "tv", "acc", "zeta", "time")])
  tg <- targets[[jb$target]]
  p <- ncol(tg$G)
  set.seed(1000 * jb$rep + match(jb$target, names(targets)))
  x <- rbinom(p, 1, 0.5)
  o <- opts(jb$shrink, p, jb$iter)
  ad <- function(...) adaptive_sampler(tg, jb$iter, n_prior = o$np, x = x, forget = o$forget,
                                       reorder_until = o$ru, ...)
  tm <- system.time(r <- switch(jb$sampler,
    "add-delete" = ad_sampler(tg, jb$iter, x = x),
    "ASI" = adaptive_sampler(tg, jb$iter, dependent = FALSE, x = x),
    "coupled, tau" = ad(),
    "independence" = ad(eps = 1),
    "coupled, U(0,1)" = ad(zeta_rule = "uniform"),
    "coupled, U(0,.5)" = ad(zeta_rule = "uniform", zmax = 0.5)))
  out <- data.frame(jb, p = p, pip_rmse = sqrt(mean((r$pip - pips(tg))^2)),
                    tv = sum(abs(r$freq - tg$post)) / 2, acc = r$acc, zeta = r$zeta,
                    time = tm[["elapsed"]])
  saveRDS(out, file)
  out
}
res <- do.call(rbind, parallel::mclapply(sample(nrow(jobs)), run, mc.cores = cores,
                                         mc.preschedule = FALSE))
saveRDS(res, "data/adaptive-study3.rds")
cat("study 3 done:", nrow(res), "runs\n")

# (f) traces
tj <- expand.grid(target = names(targets), rep = 1:5, rule = c("tau", "uniform"),
                  stringsAsFactors = FALSE)
trun <- function(i) {
  jb <- tj[i, ]
  tg <- targets[[jb$target]]
  p <- ncol(tg$G)
  set.seed(1000 * jb$rep + match(jb$target, names(targets)))
  x <- rbinom(p, 1, 0.5)
  r <- adaptive_sampler(tg, 10000, n_prior = 64 * p, zeta_rule = jb$rule, x = x, trace = 10)
  data.frame(jb, r$trace)
}
tr <- do.call(rbind, parallel::mclapply(seq_len(nrow(tj)), trun, mc.cores = cores))
saveRDS(tr, "data/adaptive-trace.rds")
cat("traces done:", nrow(tr), "rows\n")
