# The exact comparison of samplers on small problems (p = 8): targets with
# independent, positively dependent (suppressor pairs, all-or-nothing
# blocks), negatively dependent (substitutes) and mixed (UScrime) posterior
# dependence.  Requires exact-kernels.R.

study_targets <- function(seed = 1) {
  # all of the data are simulated first: enumeration with method = "BAS"
  # uses the random number generator
  set.seed(seed)
  n <- 100
  # (a) nearly independent: orthogonal design, 3 signals of moderate size
  Xa <- qr.Q(qr(matrix(rnorm(n * 8), n, 8))) * sqrt(n)
  ya <- drop(Xa[, 1:3] %*% c(0.35, 0.25, 0.2)) + rnorm(n)
  # (b) suppressor pairs: y depends on x1 - x2 and x3 - x4, each pair
  # correlated 0.95, so that each variable is useless alone (positive
  # dependence: both or neither), plus four null variables
  z <- matrix(rnorm(n * 4), n, 4)
  e <- matrix(rnorm(n * 2), n, 2)
  Xb <- cbind(z[, 1], 0.95 * z[, 1] + sqrt(1 - 0.95^2) * e[, 1],
              z[, 2], 0.95 * z[, 2] + sqrt(1 - 0.95^2) * e[, 2],
              matrix(rnorm(n * 4), n, 4))
  yb <- drop(Xb[, 1:4] %*% c(2, -2, 2, -2)) + rnorm(n)
  # (c) substitutes: two pairs of nearly collinear variables (0.98), one of
  # each related to y (negative dependence: one or the other), a third
  # signal and nulls
  Xc <- matrix(rnorm(n * 8), n, 8)
  Xc[, 2] <- 0.98 * Xc[, 1] + sqrt(1 - 0.98^2) * Xc[, 2]
  Xc[, 4] <- 0.98 * Xc[, 3] + sqrt(1 - 0.98^2) * Xc[, 4]
  yc <- drop(Xc[, c(1, 3, 5)] %*% c(0.5, 0.5, 0.3)) + rnorm(n)
  out <- list()
  # (a) under a Bernoulli(1/2) model prior, and under the beta-binomial(1, 1)
  # prior (the default of bas.lm), which itself makes the indicators
  # dependent (exchangeable, through the model size)
  out$independent <- enum_posterior(y ~ ., data.frame(y = ya, Xa),
                                    modelprior = BAS::Bernoulli(0.5))
  out$`independent-BB` <- enum_posterior(y ~ ., data.frame(y = ya, Xa))
  out$suppressor <- enum_posterior(y ~ ., data.frame(y = yb, Xb))
  out$substitutes <- enum_posterior(y ~ ., data.frame(y = yc, Xc))
  # (d) UScrime, 8 variables including the collinear Po1 and Po2
  data(UScrime, package = "MASS")
  d <- UScrime
  d[, -2] <- log(d[, -2])
  out$UScrime8 <- enum_posterior(y ~ M + Ed + Po1 + Po2 + NW + U2 + Ineq + Prob,
                                 data = d)
  # (e) the block target of Proposition 4: four all-or-nothing pairs
  G <- all_models(8)
  agree <- sapply(1:4, function(b) G[, 2 * b - 1] == G[, 2 * b])
  out$blocks <- make_target(rowSums(ifelse(agree, log(0.99), log(0.01))))
  out
}

# For each target and sampler: zeta tuned to a mean acceptance of tau
# (ASI's rule) and the zeta that minimizes the mean IF of the PIPs.
exact_study <- function(targets, tau = 0.234, grid = seq(0.05, 1, by = 0.05)) {
  rows <- list()
  acc_range <- list()
  for (nm in names(targets)) {
    tg <- targets[[nm]]
    for (ty in c("ASI", "AMCMC", "AMCMC-zeta")) {
      zs <- if (ty == "AMCMC") 1 else grid
      sm <- t(sapply(zs, function(z) kernel_summary(tg, sampler(tg, ty, z))))
      acc_range[[paste(nm, ty)]] <- range(sm[, "acc"])
      pick <- if (ty == "AMCMC") c(indep = 1) else
        c(tuned = which.min(abs(sm[, "acc"] - tau)),
          best = which.min(replace(sm[, "IF_pip"], !is.finite(sm[, "IF_pip"]), Inf)))
      for (k in names(pick)) {
        i <- pick[[k]]
        rows[[length(rows) + 1]] <- data.frame(
          target = nm, sampler = ty, zeta_rule = k,
          zeta = if (ty == "AMCMC") NA else zs[i], t(sm[i, ]))
      }
    }
  }
  # the coupled proposal with zeta ~ Uniform(0, 1) at each iteration: no tuning
  for (nm in names(targets)) {
    sm <- kernel_summary(targets[[nm]], sampler(targets[[nm]], "AMCMC-random", 1))
    rows[[length(rows) + 1]] <- data.frame(target = nm, sampler = "AMCMC-random",
                                           zeta_rule = "uniform", zeta = NA, t(sm))
  }
  out <- do.call(rbind, rows)
  out <- out[order(match(out$target, names(targets))), ]
  attr(out, "acc_range") <- acc_range
  out
}

# the strength of the posterior dependence: the largest |log odds ratio| of
# a pair of inclusion indicators
max_log_or <- function(tg) {
  G <- tg$G
  p <- ncol(G)
  best <- 0
  for (i in 1:(p - 1)) for (j in (i + 1):p) {
    t11 <- sum(tg$post[G[, i] == 1 & G[, j] == 1])
    t00 <- sum(tg$post[G[, i] == 0 & G[, j] == 0])
    t10 <- sum(tg$post[G[, i] == 1 & G[, j] == 0])
    t01 <- sum(tg$post[G[, i] == 0 & G[, j] == 1])
    lor <- log(t11) + log(t00) - log(t10) - log(t01)
    if (is.finite(lor) && abs(lor) > abs(best)) best <- lor
  }
  best
}

# p = 12 versions of four of the targets (the samplers only; the kernels
# would be 4096 x 4096)
study_targets12 <- function(seed = 1) {
  set.seed(seed)
  n <- 100
  Xa <- qr.Q(qr(matrix(rnorm(n * 12), n, 12))) * sqrt(n)
  ya <- drop(Xa[, 1:3] %*% c(0.35, 0.25, 0.2)) + rnorm(n)
  z <- matrix(rnorm(n * 4), n, 4)
  e <- matrix(rnorm(n * 2), n, 2)
  Xb <- cbind(z[, 1], 0.95 * z[, 1] + sqrt(1 - 0.95^2) * e[, 1],
              z[, 2], 0.95 * z[, 2] + sqrt(1 - 0.95^2) * e[, 2],
              matrix(rnorm(n * 8), n, 8))
  yb <- drop(Xb[, 1:4] %*% c(2, -2, 2, -2)) + rnorm(n)
  out <- list()
  out$`independent-BB12` <- enum_posterior(y ~ ., data.frame(y = ya, Xa))
  out$suppressor12 <- enum_posterior(y ~ ., data.frame(y = yb, Xb))
  data(UScrime, package = "MASS")
  d <- UScrime
  d[, -2] <- log(d[, -2])
  out$UScrime12 <- enum_posterior(y ~ M + Ed + Po1 + Po2 + NW + U1 + U2 + GDP +
                                    Ineq + Prob + LF + Time, data = d)
  G <- all_models(12)
  agree <- sapply(1:6, function(b) G[, 2 * b - 1] == G[, 2 * b])
  out$blocks12 <- make_target(rowSums(ifelse(agree, log(0.99), log(0.01))))
  out
}
