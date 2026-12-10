# The adaptive samplers (R/adaptive-sampler.R) on the targets of
# R/exact-study.R, p = 8 and 12: the shrinkage of the covariance (prior
# weight n_prior = c p pseudo-observations, or Ledoit-Wolf) by run length.
# Writes data/adaptive-study2.rds.  From this directory, with one BLAS thread:
#   VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BAS_LIB=<lib> \
#     Rscript R/run-adaptive-study.R [cores]
args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args)) as.integer(args[1]) else 8
lib <- Sys.getenv("BAS_LIB", unset = NA)
if (!is.na(lib)) library(BAS, lib.loc = lib) else library(BAS)
source("R/exact-kernels.R"); source("R/exact-study.R"); source("R/adaptive-sampler.R")
targets <- c(study_targets(), study_targets12())
reps <- 20
iters <- c(2500, 10000, 40000)
shrinks <- c("c=1/8", "c=1", "c=4", "c=16", "c=64", "LW")
cfg <- rbind(data.frame(sampler = c("add-delete", "ASI"), shrink = NA),
             expand.grid(sampler = c("coupled, tau", "independence"), shrink = shrinks,
                         stringsAsFactors = FALSE))
jobs <- merge(merge(cfg, data.frame(target = names(targets))),
              expand.grid(iter = iters, rep = seq_len(reps)))
dir.create("cache/adaptive", recursive = TRUE, showWarnings = FALSE)
run <- function(i) {
  jb <- jobs[i, ]
  file <- sprintf("cache/adaptive/%s_%s_%s_%d_%d.rds", jb$target, gsub("[^A-Za-z0-9]", "", jb$sampler),
                  gsub("[^A-Za-z0-9]", "", jb$shrink), jb$iter, jb$rep)
  if (file.exists(file)) return(readRDS(file))
  tg <- targets[[jb$target]]
  p <- ncol(tg$G)
  set.seed(1000 * jb$rep + match(jb$target, names(targets)))
  x <- rbinom(p, 1, 0.5)
  np <- if (is.na(jb$shrink) || jb$shrink == "LW") p else
    p * eval(parse(text = sub("c=", "", jb$shrink)))
  sh <- if (!is.na(jb$shrink) && jb$shrink == "LW") "lw" else "fixed"
  tm <- system.time(r <- switch(jb$sampler,
    "add-delete" = ad_sampler(tg, jb$iter, x = x),
    "ASI" = adaptive_sampler(tg, jb$iter, dependent = FALSE, x = x),
    "coupled, tau" = adaptive_sampler(tg, jb$iter, n_prior = np, shrink = sh, x = x),
    "independence" = adaptive_sampler(tg, jb$iter, n_prior = np, shrink = sh, eps = 1, x = x)))
  out <- data.frame(jb, p = p, pip_rmse = sqrt(mean((r$pip - pips(tg))^2)),
                    tv = sum(abs(r$freq - tg$post)) / 2, acc = r$acc, zeta = r$zeta,
                    time = tm[["elapsed"]])
  saveRDS(out, file)
  out
}
res <- do.call(rbind, parallel::mclapply(sample(nrow(jobs)), run, mc.cores = cores,
                                         mc.preschedule = FALSE))
saveRDS(res, "data/adaptive-study2.rds")
cat("done:", nrow(res), "runs\n")
