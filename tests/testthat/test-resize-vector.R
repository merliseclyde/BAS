# Tests for resizeVector() in src/resizeVectors.c, through the internal
# wrapper BAS:::.resize_vector().  The samplers use it to grow and shrink
# integer, double and list output; the other types are tested so that the
# function can be relied on for them too.  Results are compared with base R's
# length<-, which resizeVector() is based on (xlengthgets() in R's
# builtin.c).

resize <- BAS:::.resize_vector

# x with length n using base R
base_resize <- function(x, n) {
  length(x) <- n
  x
}

test_that("resizeVector grows and shrinks each vector type as length<- does", {
  values <- list(
    logical = c(TRUE, FALSE, NA, TRUE),
    integer = c(1L, -2L, NA, 4L),
    double = c(1.5, -2, NA, 4e10),
    complex = complex(real = 1:4, imaginary = c(-1, 0, NA, 2)),
    character = c("a", "b", NA, "d"),
    list = list(1, "b", NULL, list(2, 3)),
    raw = as.raw(c(1, 2, 255, 0))
  )
  for (type in names(values)) {
    x <- values[[type]]
    for (n in c(0, 1, 3, 6, 10)) {
      out <- resize(x, n)
      expect_identical(out, base_resize(x, n), label = paste(type, n))
      expect_identical(typeof(out), typeof(x))
      expect_length(out, n)
    }
  }
})

test_that("new elements are NA, NULL or 00", {
  # previously the new elements of a double vector were not initialised
  expect_identical(resize(c(1, 2), 5), c(1, 2, NA, NA, NA))
  expect_identical(resize(numeric(0), 3), rep(NA_real_, 3))
  expect_identical(resize(1:2, 4), c(1L, 2L, NA, NA))
  expect_identical(resize(TRUE, 3), c(TRUE, NA, NA))
  expect_identical(resize("a", 2), c("a", NA))
  expect_identical(resize(1i, 2), c(1i, NA_complex_))
  expect_identical(resize(list(1), 3), list(1, NULL, NULL))
  expect_identical(resize(as.raw(7), 3), as.raw(c(7, 0, 0)))
  # large vectors, as for the samplers' output
  x <- as.double(seq_len(1e5))
  y <- resize(x, 2e5)
  expect_identical(y[seq_len(1e5)], x)
  expect_true(all(is.na(y[-seq_len(1e5)])))
  expect_identical(resize(y, 10), x[1:10])
})

test_that("names are kept, with empty names for new elements, as length<-", {
  named <- list(
    double = c(a = 1, b = 2, c = 3),
    integer = c(a = 1L, b = 2L),
    character = c(x = "u", y = "v"),
    list = list(a = 1, b = "x"),
    complex = c(a = 1i, b = 2),
    raw = setNames(as.raw(1:2), c("a", "b"))
  )
  for (type in names(named)) {
    x <- named[[type]]
    for (n in c(0, 1, length(x) + 2)) {
      expect_identical(resize(x, n), base_resize(x, n),
                       label = paste(type, n))
    }
  }
  expect_identical(names(resize(c(a = 1, b = 2), 4)), c("a", "b", "", ""))
})

test_that("other attributes are dropped, as for x[1:n]", {
  m <- matrix(1:6, 2, 3)
  expect_identical(resize(m, 4), 1:4)
  f <- structure(c(1, 2), class = "myclass", extra = "a")
  expect_identical(resize(f, 3), c(1, 2, NA))
})

test_that("x is returned unchanged when the length is the same", {
  m <- matrix(1:6, 2, 3)
  expect_identical(resize(m, 6), m)
  x <- c(a = 1, b = 2)
  expect_identical(resize(x, 2L), x)
  expect_identical(resize(NULL, 0), NULL)
})

test_that("pairlists are resized", {
  p <- pairlist(a = 1, b = "x", c = TRUE)
  expect_identical(resize(p, 2), pairlist(a = 1, b = "x"))
  grown <- resize(p, 4)
  expect_identical(typeof(grown), "pairlist")
  expect_length(grown, 4)
  expect_identical(as.list(grown)[1:3], list(a = 1, b = "x", c = TRUE))
  expect_null(grown[[4]])
})

test_that("NULL cannot be resized", {
  expect_warning(out <- resize(NULL, 3), "length of NULL cannot be changed")
  expect_null(out)
})

test_that("invalid input gives an error", {
  expect_error(resize(1:3, -1), "invalid value for resizing vector")
  expect_error(resize(1:3, c(1, 2)), "single number")
  expect_error(resize(1:3, NA), "finite")
  expect_error(resize(1:3, Inf), "finite")
  expect_error(resize(sum, 2), "non-\\(vector or list\\)")
  expect_error(resize(new.env(), 2), "non-\\(vector or list\\)")
  expect_error(resize(quote(f(x)), 2), "non-\\(vector or list\\)")
  # expression vectors are vectors, but are not handled
  expect_error(resize(expression(a, b), 3),
               "cannot set length of object of type 'expression'")
})
