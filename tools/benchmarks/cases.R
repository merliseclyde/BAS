# Benchmark cases: data sets and simulated designs for comparing the
# samplers and estimators of BAS.  Each case is a list with the name, the
# formula, the data, the tier and a short description.
#
# Tier 1: p <= 20, where the posterior is computed exactly by enumeration.
# Tier 2: p from 41 to 103, against a reference from long MCMC runs.
# (Tier 3, p >= 1000, is to come.)

bench_data_dir <- function() {
  d <- file.path("tools", "benchmarks", "data")
  if (!dir.exists(d)) d <- "data"
  d
}

load_rda <- function(file) {
  e <- new.env()
  load(file.path(bench_data_dir(), file), envir = e)
  as.list(e)
}

# simulated designs: n x p predictors (independent, or AR(1) with
# correlation rho), and y = X beta + N(0, 1)
simulate_case <- function(n, p, rho, beta, seed) {
  set.seed(seed)
  Z <- matrix(rnorm(n * p), n, p)
  if (rho > 0) {
    X <- Z
    for (j in 2:p) X[, j] <- rho * X[, j - 1] + sqrt(1 - rho^2) * Z[, j]
  } else {
    X <- Z
  }
  colnames(X) <- paste0("x", seq_len(p))
  y <- drop(X %*% beta) + rnorm(n)
  data.frame(y = y, X)
}

tier1_cases <- function() {
  cases <- list()
  add <- function(name, formula, data, description) {
    cases[[name]] <<- list(name = name, formula = formula, data = data,
                           tier = 1, description = description)
  }

  bf <- load_rda("../../../data/bodyfat.rda")$bodyfat
  add("bodyfat", Bodyfat ~ . - Density, bf,
      "body fat, 13 body measurements (n = 252)")

  data(UScrime, package = "MASS", envir = environment())
  uc <- UScrime
  uc[, -2] <- log(uc[, -2])
  add("UScrime", y ~ ., uc, "US crime, logs, 15 predictors (n = 47)")

  bh <- load_rda("BostonHousing.rda")$BostonHousing
  add("Boston", medv ~ ., bh, "Boston housing, 13 predictors (n = 506)")

  db <- load_rda("diabetes.RData")$diabetes
  dd <- data.frame(y = db$y, unclass(db$x))
  add("diabetes", y ~ ., dd, "diabetes, 10 predictors (n = 442)")

  pr <- read.table(gzfile(file.path(bench_data_dir(), "../../../data/protein.txt.gz")),
                   header = TRUE, stringsAsFactors = TRUE)
  pr <- pr[, c("prot.act1", "buf", "pH", "NaCl", "con", "ra", "det",
               "MgCl2", "temp")]
  add("protein", prot.act1 ~ ., pr,
      "protein activity, main effects of 8 factors (n = 96)")

  oz <- load_rda("Ozone.rda")$Ozone
  oz <- oz[, c("V4", paste0("V", 5:13))]
  oz <- oz[complete.cases(oz), ]
  num <- paste0("V", 5:13)
  oz[, num] <- scale(oz[, num])
  oz2 <- oz
  for (v in num) oz2[[paste0(v, "sq")]] <- oz[[v]]^2
  add("ozone", V4 ~ ., oz2,
      "ozone, 9 meteorological variables and their squares (n = 203)")

  tec <- scan(file.path(bench_data_dir(), "tecator_short.txt"), quiet = TRUE)
  tec <- matrix(tec, ncol = 125, byrow = TRUE)
  tec <- tec[1:172, ]
  tt <- data.frame(fat = tec[, 124], tec[, seq(1, 100, by = 5)])
  names(tt)[-1] <- paste0("a", seq(1, 100, by = 5))
  add("tecator20", fat ~ ., tt,
      "tecator, 20 of the 100 absorbances (every 5th; n = 172)")

  p <- 20
  add("sim_indep", y ~ .,
      simulate_case(100, p, 0, c(2, -1.5, 1, 0.75, 0.5, rep(0, p - 5)), 101),
      "simulated: independent predictors, 5 signals (n = 100, p = 20)")
  add("sim_ar09", y ~ .,
      simulate_case(100, p, 0.9, c(1, 0, 0, -1, 0, 0, 0.5, rep(0, p - 7)), 102),
      "simulated: AR(1) predictors with correlation 0.9, 3 signals (n = 100, p = 20)")
  add("sim_null", y ~ .,
      simulate_case(100, p, 0.3, rep(0, p), 103),
      "simulated: no signal, a flat posterior (n = 100, p = 20)")
  add("sim_weak", y ~ .,
      simulate_case(100, p, 0.3, c(rep(0.2, 10), rep(0, p - 10)), 104),
      "simulated: 10 weak signals (n = 100, p = 20)")
  cases
}

tier2_cases <- function() {
  cases <- list()
  add <- function(name, formula, data, description) {
    cases[[name]] <<- list(name = name, formula = formula, data = data,
                           tier = 2, description = description)
  }

  fls <- load_rda("datafls.rda")$datafls
  add("FLS", y ~ ., fls,
      "growth regressions of Fernandez, Ley and Steel (2001), 41 determinants (n = 72)")

  db <- load_rda("diabetes.RData")$diabetes
  x2 <- unclass(db$x2)
  colnames(x2) <- make.names(colnames(x2), unique = TRUE)
  add("diabetes64", y ~ ., data.frame(y = db$y, x2),
      "diabetes, 10 predictors, squares and interactions (64; n = 442)")

  oz <- load_rda("Ozone.rda")$Ozone
  oz <- oz[, c("V4", paste0("V", 5:13))]
  oz <- oz[complete.cases(oz), ]
  num <- paste0("V", 5:13)
  oz[, num] <- scale(oz[, num])
  oz3 <- oz
  for (v in num) oz3[[paste0(v, "sq")]] <- oz[[v]]^2
  for (a in 1:8) for (b in (a + 1):9) {
    oz3[[paste0(num[a], "x", num[b])]] <- oz[[num[a]]] * oz[[num[b]]]
  }
  add("ozone54", V4 ~ ., oz3,
      "ozone, 9 variables, squares and interactions (54; n = 203)")

  tec <- scan(file.path(bench_data_dir(), "tecator_short.txt"), quiet = TRUE)
  tec <- matrix(tec, ncol = 125, byrow = TRUE)
  tec <- tec[1:172, ]
  tt <- data.frame(fat = tec[, 124], tec[, 1:100])
  names(tt)[-1] <- paste0("a", 1:100)
  add("tecator100", fat ~ ., tt,
      "tecator, the 100 absorbances (n = 172; Griffin et al., 2021)")

  # the real-data cases of Griffin et al. (2021), from Schafer and Chopin
  # (2013, Sec. 6); the numeric main effects are standardized before their
  # squares and products are formed (as for ozone54)
  pw <- function(M) {   # M and the products of its pairs of columns
    out <- M
    for (i in 1:(ncol(M) - 1)) for (j in (i + 1):ncol(M)) {
      out <- cbind(out, M[, i] * M[, j])
      colnames(out)[ncol(out)] <- paste0(colnames(M)[i], "x", colnames(M)[j])
    }
    out
  }
  bh <- load_rda("BostonHousing.rda")$BostonHousing
  bx <- bh[, setdiff(names(bh), "medv")]
  bx$chas <- as.numeric(as.character(bx$chas))
  num <- setdiff(names(bx), "chas")
  bx[, num] <- scale(bx[, num])
  bx <- pw(as.matrix(bx))
  for (v in num) bx <- cbind(bx, setNames(data.frame(bx[, v]^2), paste0(v, "sq")))
  add("Boston103", y ~ ., data.frame(y = log(bh$medv), bx),
      paste("Boston housing, log(medv) on 13 variables, their interactions and",
            "squares (not chas): 103 (n = 506; GLS's p = 104 counts the intercept)"))

  cc <- read.csv(file.path(bench_data_dir(), "concrete.csv"))
  cx <- cc[, setdiff(names(cc), "strength")]
  for (v in c("cement", "water", "coarse", "fine", "age")) cx[[paste0("lg", v)]] <- log(cx[[v]])
  cx <- pw(scale(as.matrix(cx)))
  add("concrete91", y ~ ., data.frame(y = cc$strength, cx),
      paste("concrete strength, 8 components and the logs of 5, and their",
            "interactions: 91 (n = 1030; UCI, Yeh 1998; GLS report p = 79,",
            "Schafer and Chopin's construction is ambiguous)"))

  pr <- read.table(gzfile(file.path(bench_data_dir(), "../../../data/protein.txt.gz")),
                   header = TRUE, stringsAsFactors = TRUE)
  px <- model.matrix(~ buf + pH + NaCl + con + ra + det + MgCl2 + temp, pr)[, -1]
  quad <- c("pH", "NaCl", "con", "temp")                # 3 or more levels
  op <- lapply(quad, function(v) poly(pr[[v]], 2))     # orthogonal polynomials
  for (k in seq_along(quad)) px[, quad[k]] <- op[[k]][, 1]
  px[, "MgCl2"] <- scale(px[, "MgCl2"])                 # binary
  px <- pw(px)
  px <- px[, apply(px, 2, function(z) any(z != 0))]   # dummies of one factor
  for (k in seq_along(quad))
    px <- cbind(px, setNames(data.frame(op[[k]][, 2]), paste0(quad[k], "sq")))
  add("protein88", y ~ ., data.frame(y = pr$prot.act1, px),
      paste("protein activity (Clyde and Parmigiani, 1998), 8 variables",
            "(buf, ra, det factors, treatment coding), their interactions",
            "and orthogonal quadratics in pH, NaCl, con, temp: 88 (n = 96)"))

  p <- 100
  add("sim_indep100", y ~ .,
      simulate_case(100, p, 0, c(2, -1.5, 1, 0.75, 0.5, rep(0, p - 5)), 201),
      "simulated: independent predictors, 5 signals (n = 100, p = 100)")
  add("sim_ar09_100", y ~ .,
      simulate_case(200, p, 0.9, c(1, 0, 0, -1, 0, 0, 0.5, rep(0, p - 7)), 202),
      "simulated: AR(1) predictors with correlation 0.9, 3 signals (n = 200, p = 100)")
  cases
}
