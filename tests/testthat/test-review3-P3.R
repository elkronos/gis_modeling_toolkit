# A response from tapply() or table() is a one-dimensional array; the forest
# is the one grown on the same numbers as a plain vector.

test_that("fit_rf_model() and cv_rf() take a one-dimensional array response", {
  skip_if_not_installed("ranger")
  set.seed(4)
  n <- 60L
  p <- sf::st_as_sf(data.frame(x = runif(n, 0, 1000), y = runif(n, 0, 1000),
                               z = rnorm(n), e = rnorm(n)), coords = 1:2, crs = 32633)
  fit <- function(d) fitted(fit_rf_model(d, "z", "e", num_trees = 50))
  u <- p; u$z <- tapply(p$z, seq_len(n), sum)
  expect_identical(dim(u$z), n)
  expect_identical(fit(u), fit(p))
  expect_equal(residuals(fit_rf_model(u, "z", "e", num_trees = 50)),
               residuals(fit_rf_model(p, "z", "e", num_trees = 50)))

  k <- p; k$z <- table(factor(rep(seq_len(n), rpois(n, 4)), seq_len(n)))
  kv <- p; kv$z <- as.vector(k$z)
  expect_identical(fit(k), fit(kv))

  folds <- rep(1:3, length.out = n)
  cv <- function(d) suppressWarnings(cv_rf(d, "z", "e", folds = folds, num_trees = 50))
  expect_equal(cv(u)$overall, cv(p)$overall)
  expect_identical(cv(u)$n_folds_succeeded, 3L)
})
