# Summaries for the YWJ p = 500 example of the coupling paper
# (coupling.Rnw, Section sec:p500 and the supplement).
#
#   Rscript R/p500-summary.R [bench = ~/bas-bench]     (from tools/papers/amcmc)
#
# Inputs (tools/benchmarks/gls-pips.R --beta=gls --g=9 --gamma=h10p, BAS at
# d35d4da1 in lib-night, VECLIB_MAXIMUM_THREADS=1):
#   <bench>/fullcrab/ywj   full CRAB (method CABS: defaults, local = 0.3 with
#                          ASI's moves) and ASI, 20 paired reps, the pair case,
#                          M = 2^14, 2^16, 2^18
#   <bench>/night/defmix/ywj  the hybrid with ASI's moves at weight local =
#                          0, 0.1, ..., 0.9 (CABS-H-a<d>) and ASI: the pair case,
#                          50 reps at M = 2^16, 2^18; the 8 rho = 0.6 cases, 10
#                          reps at M = 2^16 (~/bas-bench/night.sh, part A)
#   <bench>/ywj/ref        the reference: 64 chains of 4e7 iterations (32 ADS,
#                          32 ASI) per case
# Outputs: data/p500-pair.csv (the pair case: one row per sampler and M) and
# data/p500-cases.csv (the 8 cases at M = 2^16).  MSE is the mean over the 500
# PIPs of the squared error against the reference, averaged over replicates;
# accuracy = MSE(ASI) / MSE, efficiency = accuracy x CPU(ASI) / CPU (equal
# CPU time); ASI is the paired ASI run of the same directory.

args <- commandArgs(trailingOnly = TRUE)
bench <- path.expand(if (length(args)) args[1] else "~/bas-bench")
pair <- "ywj_n1000_p500_r0.6_s1"

reference <- function(case) {
  f <- list.files(file.path(bench, "ywj/ref"), paste0("^", case, "-"), full.names = TRUE)
  colMeans(do.call(rbind, lapply(f, function(x) readRDS(x)$pip)))
}
runs <- function(dir, case) {
  f <- list.files(file.path(bench, dir, "runs"), paste0("^", case, "-"), full.names = TRUE)
  ref <- reference(case)
  do.call(rbind, lapply(f, function(x) {
    r <- readRDS(x)
    data.frame(case = case, method = r$method, M = r$M, rep = r$rep,
               mse = mean((r$pip - ref)^2), cpu = r$cpu,
               e2 = r$pip[2] - ref[2], e3 = r$pip[3] - ref[3],
               share23 = sum((r$pip[2:3] - ref[2:3])^2) / sum((r$pip - ref)^2))
  }))
}
label <- function(m) {
  w <- suppressWarnings(as.numeric(sub("^CABS-H-a", "", m)) / 10)
  ifelse(m == "ASI", "ASI", ifelse(m == "CABS", "CRAB",
         ifelse(grepl("^CABS-H-a", m), sprintf("hybrid CRAB, w = %.1f", w), m)))
}
summ <- function(d, dir) {
  a <- do.call(rbind, lapply(split(d, list(d$case, d$method, d$M), drop = TRUE), function(z)
    data.frame(case = z$case[1], method = z$method[1], M = z$M[1], reps = nrow(z),
               mse = mean(z$mse), cpu = mean(z$cpu), bias_x2 = mean(z$e2),
               rmse_x2 = sqrt(mean(z$e2^2)), share23 = median(z$share23))))
  s <- a[a$method == "ASI", c("case", "M", "mse", "cpu")]
  names(s)[3:4] <- c("mse_asi", "cpu_asi")
  a <- merge(a, s, by = c("case", "M"))
  a$accuracy <- a$mse_asi / a$mse
  a$efficiency <- a$accuracy * a$cpu_asi / a$cpu
  a$cpu_ratio <- a$cpu / a$cpu_asi
  a$weight_asi <- suppressWarnings(ifelse(grepl("^CABS-H-a", a$method),
                         as.numeric(sub("^CABS-H-a", "", a$method)) / 10,
                         ifelse(a$method == "CABS", 0.3, 1)))
  a$sampler <- label(a$method)
  a$source <- dir
  a[order(a$case, a$M, a$weight_asi, a$method), ]
}

full <- summ(runs("fullcrab/ywj", pair), "fullcrab")
mix <- summ(runs("night/defmix/ywj", pair), "defmix")
out <- rbind(full, mix)
write.csv(out, "data/p500-pair.csv", row.names = FALSE)
print(out[, c("source", "sampler", "M", "reps", "accuracy", "efficiency", "cpu_ratio",
              "bias_x2", "rmse_x2", "share23")], digits = 3, row.names = FALSE)

cases <- grep("r0[.]6", unique(sub("-(ASI|CABS).*", "", list.files(file.path(bench, "night/defmix/ywj/runs")))), value = TRUE)
allc <- do.call(rbind, lapply(cases, function(k) {
  d <- runs("night/defmix/ywj", k)
  summ(d[d$M == 65536, ], "defmix")
}))
allc$design <- sub("ywj_(n[0-9]+)_p500_r0.6_s(.*)", "\\1, SNR \\2", allc$case)
write.csv(allc, "data/p500-cases.csv", row.names = FALSE)
w <- reshape(allc[allc$method != "ASI", c("design", "weight_asi", "efficiency")],
             idvar = "design", timevar = "weight_asi", direction = "wide")
print(w, digits = 2, row.names = FALSE)
