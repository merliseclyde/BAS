skip_on_cran()
test_that("count.heredity.models", {
  
  # no_models_f(), brute_force() and analytic() are in helper-heredity-counts.R

  # see BayesFactor:::enumerateGeneralModels for a way to enumerate all possible models
  # accounting for the restrictions.
  # opts <- BayesFactor:::enumerateGeneralModels(y ~ x1 * x2 * x3 * x4, "withmain")
  # for (f in opts)
  #   cat(deparse(f, 300), ",\n", sep = "")
  fs <- list(
    y ~ x1,
    y ~ x2,
    y ~ x1 + x2,
    y ~ x1 + x2 + x1:x2,
    y ~ x3,
    y ~ x1 + x3,
    y ~ x2 + x3,
    y ~ x1 + x2 + x3,
    y ~ x1 + x2 + x1:x2 + x3,
    y ~ x1 + x3 + x1:x3,
    y ~ x1 + x2 + x3 + x1:x3,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3,
    y ~ x2 + x3 + x2:x3,
    y ~ x1 + x2 + x3 + x2:x3,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3,
    y ~ x4,
    y ~ x1 + x4,
    y ~ x2 + x4,
    y ~ x1 + x2 + x4,
    y ~ x1 + x2 + x1:x2 + x4,
    y ~ x3 + x4,
    y ~ x1 + x3 + x4,
    y ~ x2 + x3 + x4,
    y ~ x1 + x2 + x3 + x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4,
    y ~ x1 + x3 + x1:x3 + x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4,
    y ~ x2 + x3 + x2:x3 + x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4,
    y ~ x1 + x4 + x1:x4,
    y ~ x1 + x2 + x4 + x1:x4,
    y ~ x1 + x2 + x1:x2 + x4 + x1:x4,
    y ~ x1 + x3 + x4 + x1:x4,
    y ~ x1 + x2 + x3 + x4 + x1:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4 + x1:x4,
    y ~ x1 + x3 + x1:x3 + x4 + x1:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4 + x1:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x1:x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4 + x1:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x1:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4,
    y ~ x2 + x4 + x2:x4,
    y ~ x1 + x2 + x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x4 + x2:x4,
    y ~ x2 + x3 + x4 + x2:x4,
    y ~ x1 + x2 + x3 + x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4 + x2:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x2:x4,
    y ~ x2 + x3 + x2:x3 + x4 + x2:x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x2:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x2:x4,
    y ~ x1 + x2 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x3 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4,
    y ~ x1 + x2 + x1:x2 + x4 + x1:x4 + x2:x4 + x1:x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4,
    y ~ x3 + x4 + x3:x4,
    y ~ x1 + x3 + x4 + x3:x4,
    y ~ x2 + x3 + x4 + x3:x4,
    y ~ x1 + x2 + x3 + x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4 + x3:x4,
    y ~ x1 + x3 + x1:x3 + x4 + x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x3:x4,
    y ~ x2 + x3 + x2:x3 + x4 + x3:x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x3:x4,
    y ~ x1 + x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x3 + x1:x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x3:x4,
    y ~ x2 + x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x2:x4 + x3:x4,
    y ~ x2 + x3 + x2:x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x4 + x1:x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4 + x1:x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4 + x1:x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x1:x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4,
    y ~ x1 + x3 + x1:x3 + x4 + x1:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4 + x1:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x1:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4 + x1:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4 + x1:x3:x4,
    y ~ x2 + x3 + x2:x3 + x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x1:x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x1:x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x3:x4 + x1:x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4 + x1:x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4 + x1:x3:x4 + x2:x3:x4,
    y ~ x1 + x2 + x1:x2 + x3 + x1:x3 + x2:x3 + x1:x2:x3 + x4 + x1:x4 + x2:x4 + x1:x2:x4 + x3:x4 + x1:x3:x4 + x2:x3:x4 + x1:x2:x3:x4
  )
  
  # validate that analytic result matches brute force
  expect_equal(sapply(fs, brute_force), sapply(fs, count.heredity.models))
 
  f <- as.formula((paste("y ~", 
                  paste0("x", 1:4, collapse = " * "), " + ", paste0("x", 5:30, collapse = " + "))))
  
  expect_equal(11207180288, count.heredity.models(f))
  
  f <- y ~ x1 + x2 + x3 + x1:x2:x3:x4
  # main effects are present for the 4-way interaction, but
  # no 2-way or 3-way interactions are added
  expect_equal(brute_force(f), count.heredity.models(f))
 
})

test_that("full factorial models give the Dedekind numbers", {
  # with all interactions of k predictors, the models that satisfy the
  # heredity constraint correspond to the antichains of subsets of the k
  # predictors, counted (less the empty antichain) by the Dedekind numbers,
  # https://oeis.org/A014466: 2, 5, 19, 167, 7580 for k = 1, ..., 5
  dedekind <- c(2, 5, 19, 167, 7580)
  for (k in seq_along(dedekind)) {
    f <- as.formula(paste("y ~", paste0("x", seq_len(k), collapse = " * ")))
    expect_equal(count.heredity.models(f), dedekind[k])
  }
  # and the brute force enumeration where it is quick (2^15 models for k = 4)
  for (k in 1:4) {
    f <- as.formula(paste("y ~", paste0("x", seq_len(k), collapse = " * ")))
    expect_equal(brute_force(f), dedekind[k])
  }
})

test_that("models counted from the parents matrix, with terms always included", {
  set.seed(1)
  n <- 60
  d <- data.frame(y = rnorm(n), x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  x4 = rnorm(n), g = factor(sample(letters[1:3], n, TRUE)),
                  h = factor(sample(1:2, n, TRUE)))
  # the levels of a factor are a block of columns included together, the
  # columns of poly() enter by degree, and I(x^2) is a separate term
  fs <- list(y ~ x1 * x2, y ~ g + x1, y ~ g * x1, y ~ g * h,
             y ~ poly(x1, 3) + x2, y ~ poly(x1, 2) * x2,
             y ~ poly(x1, 2) * g, y ~ x1 + I(x1^2) + x2, y ~ g * x1 * x2,
             y ~ x1 * x2 * x3 + x2 * x4, y ~ g * x1 + h * x2)
  for (f in fs) {
    P <- make.parents.of.interactions(f, d)
    expect_equal(count.heredity.parents(P), brute_force_parents(P))
    # count.heredity.models() counts terms, so poly() is one term there
    if (!any(grepl("poly", attr(terms(f), "term.labels")))) {
      expect_equal(count.heredity.parents(P), count.heredity.models(f))
    }
    # each column always included, with the columns it requires
    for (j in 2:ncol(P)) {
      keep <- heredity.closure(j, P)
      expect_equal(count.heredity.parents(P, keep),
                   brute_force_parents(P, keep))
    }
  }
  # capped, and the Dedekind numbers
  P <- make.parents.of.interactions(y ~ x1 * x2 * x3 * x4, d)
  expect_equal(count.heredity.parents(P), 167)
  expect_equal(count.heredity.parents(P, max_models = 100), 100)
  expect_equal(count.heredity.parents(P, max_models = NULL), 167)
  expect_equal(count.heredity.parents(matrix(1, 1, 1)), 1)
})

test_that("include.always with force.heredity keeps the forced terms", {
  set.seed(2)
  n <- 80
  d <- data.frame(y = rnorm(n), x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  g = factor(sample(letters[1:3], n, TRUE)))
  d$yb <- rbinom(n, 1, 0.5)
  check <- function(b, f, n.models) {
    W <- which.matrix(b$which, b$n.vars)
    P <- make.parents.of.interactions(f, d)
    expect_true(all(apply(W, 1, function(m) check.heredity(m, P))))
    expect_true(all(W[, b$include.always] == 1))
    expect_equal(b$n.models, n.models)
    expect_equal(anyDuplicated(lapply(b$which, sort)), 0)
  }
  # the parents of a forced interaction are forced too (the forced term was
  # dropped, as the initial model failed the heredity check)
  expect_warning(
    b <- bas.lm(y ~ x1 * x2 * x3, data = d, force.heredity = TRUE,
                include.always = ~ x1:x2),
    "also including x1, x2")
  check(b, y ~ x1 * x2 * x3, 6)
  expect_warning(
    b <- bas.lm(y ~ g * x1 + x2, data = d, force.heredity = TRUE,
                include.always = ~ g:x1),
    "also including gb, gc, x1")
  check(b, y ~ g * x1 + x2, 2)
  # forced terms that satisfy heredity: no warning, and only the models
  # with them are counted (14 rather than 19)
  b <- bas.lm(y ~ x1 * x2 * x3, data = d, force.heredity = TRUE,
              include.always = ~ x1)
  check(b, y ~ x1 * x2 * x3, 14)
  # poly() by degree: none, degree 1 (with or without its interaction with
  # x2), or degrees 1 and 2 (with no, the first, or both interactions):
  # 6 models, times g in or out
  b <- bas.lm(y ~ poly(x1, 2) * x2 + g, data = d, force.heredity = TRUE,
              include.always = ~ x2)
  check(b, y ~ poly(x1, 2) * x2 + g, 12)
  # bas.glm counts the models too (BAS sampling enumerates them; the
  # default method in bas.glm is MCMC)
  expect_warning(
    g <- bas.glm(yb ~ x1 * x2 * x3, data = d, family = binomial(),
                 method = "BAS", force.heredity = TRUE,
                 include.always = ~ x1:x2),
    "also including x1, x2")
  check(g, yb ~ x1 * x2 * x3, 6)
  g <- bas.glm(yb ~ g * x1 + x2, data = d, family = binomial(),
               method = "BAS", force.heredity = TRUE)
  check(g, yb ~ g * x1 + x2, 10)
})

test_that("heredity holds whatever the order of the inclusion probabilities", {
  # the samplers check the constraint only against the variables sampled
  # earlier; an interaction sorted before its main effects (a more extreme
  # initprob, or a tie that qsort() orders differently on another platform)
  # could be sampled without them
  set.seed(3)
  n <- 60
  d <- data.frame(y = rnorm(n), x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  d$yb <- rbinom(n, 1, 0.5)
  f <- y ~ x1 * x2 * x3
  P <- make.parents.of.interactions(f, d)
  for (ip in list(c(1, rep(0.3, 3), rep(0.9, 4)),
                  c(1, rep(0.05, 3), rep(0.5, 4)))) {
    set.seed(4)
    b <- bas.lm(f, data = d, force.heredity = TRUE, initprobs = ip)
    W <- which.matrix(b$which, b$n.vars)
    expect_true(all(apply(W, 1, function(m) check.heredity(m, P))))
    expect_equal(b$n.models, 19)
    set.seed(4)
    g <- bas.glm(yb ~ x1 * x2 * x3, data = d, family = binomial(),
                 method = "BAS", force.heredity = TRUE, initprobs = ip)
    W <- which.matrix(g$which, g$n.vars)
    expect_true(all(apply(W, 1, function(m) check.heredity(m, P))))
    expect_equal(g$n.models, 19)
  }
})

test_that("poly() terms enter by degree under force.heredity", {
  set.seed(5)
  n <- 60
  d <- data.frame(y = rnorm(n), x1 = rnorm(n), x2 = rnorm(n), z = rnorm(n),
                  g = factor(sample(letters[1:3], n, TRUE)))
  # a column of degree d requires those of lower degree, in main effects
  # and in interactions; the levels of a factor stay together
  P <- make.parents.of.interactions(y ~ poly(x1, 3), d)
  expect_equal(unname(P[-1, -1]), matrix(c(1, 1, 1, 0, 1, 1, 0, 0, 1), 3))
  expect_equal(count.heredity.parents(P), 4)
  P <- make.parents.of.interactions(y ~ poly(x1, 2) * x2, d)
  expect_equal(unname(P["poly(x1, 2)1:x2", -1]), c(1, 0, 1, 1, 0))
  expect_equal(unname(P["poly(x1, 2)2:x2", -1]), c(1, 1, 1, 1, 1))
  expect_equal(count.heredity.parents(P), 9)
  P <- make.parents.of.interactions(y ~ poly(x1, 2, raw = TRUE) + g, d)
  expect_equal(count.heredity.parents(P), 6)
  # a multivariate polynomial stays one term
  P <- make.parents.of.interactions(y ~ poly(x1, z, degree = 2), d)
  expect_true(all(P[-1, -1] == 1))
  expect_length(BAS:::.poly.degrees(c("x1", "poly(x1, 2):x2"),
                                    c("x1", "poly(x1, 2)2:x2"))[[1]], 0)
  expect_equal(BAS:::.poly.degrees("poly(x1, 2):x2", "poly(x1, 2)2:x2")[[1]],
               c("poly(x1, 2)" = 2L))

  # the samplers find exactly these models
  for (method in c("BAS", "MCMC+BAS")) {
    set.seed(6)
    b <- bas.lm(y ~ poly(x1, 2) * x2, data = d, force.heredity = TRUE,
                method = method, MCMC.iterations = 1000)
    W <- which.matrix(b$which, b$n.vars)
    P <- make.parents.of.interactions(y ~ poly(x1, 2) * x2, d)
    expect_true(all(apply(W, 1, function(m) check.heredity(m, P))))
    expect_equal(b$n.models, 9)
  }
})

test_that("x:z with poly(x, 2) as the main effect requires its linear term", {
  set.seed(8)
  n <- 80
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                  g = factor(sample(letters[1:3], n, TRUE)))
  d$y <- d$x1 + 0.5 * d$x1^2 + 0.5 * d$x1 * d$x2 + rnorm(n)
  # the squares and the products of the linear terms, as in a response
  # surface: x1:x2 and g:x1 require poly(x1, 2)1 (and poly(x2, 2)1, g), not
  # the squares
  f <- y ~ poly(x1, 2) + poly(x2, 2) + g + x1:x2 + g:x1
  P <- make.parents.of.interactions(f, d)
  nm <- colnames(P)
  req <- function(col) nm[P[col, ] == 1 & nm != col]
  expect_setequal(req("x1:x2"), c("poly(x1, 2)1", "poly(x2, 2)1"))
  expect_setequal(req("gb:x1"), c("poly(x1, 2)1", "gb", "gc", "gc:x1"))
  expect_setequal(req("poly(x1, 2)2"), "poly(x1, 2)1")
  # every model that satisfies these, by brute force over the 2^9 subsets
  p <- ncol(P) - 1
  all.m <- as.matrix(expand.grid(rep(list(0:1), p)))
  ok <- apply(cbind(1, all.m), 1, function(m) check.heredity(m, P))
  b <- bas.lm(f, data = d, force.heredity = TRUE, method = "BAS",
              modelprior = uniform())
  expect_equal(b$n.models, sum(ok))
  expect_true(all(apply(which.matrix(b$which, b$n.vars), 1,
                        function(m) check.heredity(m, P))))
  # AMCMC samples only these models, with the PIPs of the enumeration
  set.seed(9)
  a <- bas.lm(f, data = d, force.heredity = TRUE, method = "AMCMC",
              modelprior = uniform(), MCMC.iterations = 20000)
  expect_true(all(apply(which.matrix(a$which, a$n.vars), 1,
                        function(m) check.heredity(m, P))))
  expect_lt(max(abs(a$probne0.MCMC - b$probne0)), 0.03)
  # poly() written as stats::poly(), and a variable with both a term of its
  # own and a polynomial (the term is used)
  expect_equal(BAS:::.poly.main.terms(c("stats::poly(x1, 2)", "poly(x1, z, degree = 2)",
                                        "x2", "poly(x2, 2)", "x1:x2")),
               c(x1 = "stats::poly(x1, 2)"))
  # an interaction with a variable that is neither a term nor a polynomial
  expect_error(make.parents.of.interactions(y ~ poly(x1, 2) + x1:x2, d),
               "requires x2, which is not a term")
})

test_that("MCMC+BAS keeps the heredity constraint", {
  set.seed(7)
  n <- 60
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
                  g = factor(sample(letters[1:3], n, TRUE)))
  d$y <- rnorm(n)
  d$yb <- rbinom(n, 1, 0.5)
  for (f in list(y ~ x1 * x2 * x3, y ~ g * x1 + x2, y ~ poly(x1, 3) + x2)) {
    P <- make.parents.of.interactions(f, d)
    k <- count.heredity.parents(P)
    for (ip in list("eplogp", c(1, rep(0.2, 3), rep(0.8, ncol(P) - 4)))) {
      set.seed(8)
      b <- bas.lm(f, data = d, force.heredity = TRUE, method = "MCMC+BAS",
                  initprobs = ip, MCMC.iterations = 500)
      W <- which.matrix(b$which, b$n.vars)
      expect_true(all(apply(W, 1, function(m) check.heredity(m, P))))
      expect_equal(b$n.models, k)
    }
    # bas.glm runs only the burn in for MCMC, which may stay at the initial
    # model: the tree was then not updated (its nodes had the stamp of the
    # first model) and BAS stopped after two models
    set.seed(8)
    g <- bas.glm(update(f, yb ~ .), data = d, family = binomial(),
                 force.heredity = TRUE, method = "MCMC+BAS",
                 burnin.iterations = 1)
    W <- which.matrix(g$which, g$n.vars)
    expect_true(all(apply(W, 1, function(m) check.heredity(m, P))))
    expect_equal(g$n.models, k)
  }
  # not implemented for the deterministic search
  expect_warning(bas.lm(y ~ x1 * x2, data = d, force.heredity = TRUE,
                        method = "deterministic"),
                 "not implemented")
  expect_warning(bas.glm(yb ~ x1 * x2, data = d, family = binomial(),
                         force.heredity = TRUE, method = "deterministic"),
                 "not implemented")
})

test_that("MCMC under heredity samples models in proportion to their probability", {
  # moves of whole terms with the Metropolis-Hastings ratio for the numbers
  # of possible moves; the previous moves (flip a column, then add its
  # parents or drop its children) had no reverse of the same kind and
  # overstated the inclusion of the interactions (by 0.02 to 0.035 here)
  set.seed(3)
  n <- 100
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n))
  d$y <- rnorm(n)
  f <- y ~ x1 * x2 * x3
  ex <- bas.lm(f, data = d, force.heredity = TRUE, method = "BAS",
               modelprior = uniform(), prior = "g-prior", alpha = 100)
  set.seed(1)
  mc <- bas.lm(f, data = d, force.heredity = TRUE, method = "MCMC",
               MCMC.iterations = 30000, modelprior = uniform(),
               prior = "g-prior", alpha = 100)
  expect_lt(abs(sum(mc$probne0.MCMC[5:7]) - sum(ex$probne0[5:7])), 0.01)
  expect_lt(max(abs(mc$probne0.MCMC - ex$probne0)), 0.015)
  W <- which.matrix(mc$which, mc$n.vars)
  P <- make.parents.of.interactions(f, d)
  expect_true(all(apply(W, 1, function(m) check.heredity(m, P))))
  # terms of a factor and of poly() move together, by degree
  d$g <- factor(sample(letters[1:3], n, TRUE))
  f <- y ~ poly(x1, 2) * x2 + g
  P <- make.parents.of.interactions(f, d)
  set.seed(2)
  mc <- bas.lm(f, data = d, force.heredity = TRUE, method = "MCMC",
               MCMC.iterations = 5000, modelprior = uniform())
  W <- which.matrix(mc$which, mc$n.vars)
  expect_true(all(apply(W, 1, function(m) check.heredity(m, P))))
  set.seed(2)
  mg <- bas.glm(I(y > 0) ~ poly(x1, 2) * x2 + g, data = d,
                family = binomial(), force.heredity = TRUE,
                MCMC.iterations = 5000, modelprior = uniform())
  W <- which.matrix(mg$which, mg$n.vars)
  expect_true(all(apply(W, 1, function(m) check.heredity(m, P))))
})

test_that("summaries by term with force.heredity (#20)", {
  set.seed(10)
  n <- 150
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                  g = factor(sample(letters[1:4], n, TRUE)))
  d$y <- 0.5 * d$x1 + 0.3 * d$x1^2 + c(0, 0.6, -0.4, 0.3)[d$g] + rnorm(n)
  b <- bas.lm(y ~ poly(x1, 3) * g + x2, data = d, force.heredity = TRUE,
              modelprior = uniform())
  tg <- term.groups(b)
  expect_equal(tg$names, c("Intercept", "poly(x1, 3)1", "poly(x1, 3)2",
                           "poly(x1, 3)3", "g", "x2", "poly(x1, 3)1:g",
                           "poly(x1, 3)2:g", "poly(x1, 3)3:g"))
  # the levels of a block are included together
  for (cols in tg$columns) {
    expect_equal(b$probne0[cols], rep(b$probne0[cols[1]], length(cols)))
  }
  s <- summary(b)
  expect_equal(rownames(s)[1:9], tg$names)
  expect_equal(unname(s[1:9, 1]), b$probne0[tg$first])
  s.col <- summary(b, by.term = FALSE)
  expect_equal(rownames(s.col)[1:b$n.vars], b$namesx)
  expect_output(print(b), "poly(x1, 3)2:g", fixed = TRUE)
  expect_output(print(b, by.term = FALSE), "poly(x1, 3)2:gc", fixed = TRUE)
  pdf(NULL)
  expect_silent(image(b, rotate = FALSE))
  expect_silent(image(b, by.term = FALSE, subset = 1:8))
  expect_silent(image(b, drop.always.included = TRUE))
  expect_silent(image(b, subset = -1))
  expect_silent(plot(b, which = 4, ask = FALSE, subset = -(1:2)))
  expect_silent(plot(b, which = 4, ask = FALSE))
  expect_silent(plot(b, which = 4, ask = FALSE, by.term = FALSE))
  dev.off()

  # without the constraints the summaries are by column
  b0 <- bas.lm(y ~ g + x2, data = d, modelprior = uniform())
  expect_null(b0$parents)
  expect_equal(term.groups(b0)$names, b0$namesx)

  g <- bas.glm(I(y > 0) ~ g * x2 + x1, data = d, family = binomial(),
               force.heredity = TRUE, method = "BAS")
  expect_equal(term.groups(g)$names, c("Intercept", "g", "x2", "x1", "g:x2"))
  expect_equal(rownames(summary(g))[1:5], term.groups(g)$names)
})
