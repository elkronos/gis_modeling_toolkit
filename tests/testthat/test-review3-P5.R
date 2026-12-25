# Column names a formula or nlme gives a meaning of its own: `.` is every
# other column of the data, and nlme::gls() takes `pi` for the constant.
# Each result is the one on the same columns named z and e.

p5_range <- function(resp, pred, detrend) {
  set.seed(4)
  n <- 120L
  xy <- matrix(runif(2 * n, 0, 1000), n)
  r <- exp(-as.matrix(dist(xy)) / 120) + diag(1e-6, n)
  e <- rnorm(n)
  z <- drop(t(chol(r)) %*% rnorm(n)) + e
  d <- data.frame(xy, z, e, near = z + rnorm(n, sd = 0.01))
  names(d)[1:4] <- c("x", "y", resp, pred)
  r <- suppressWarnings(estimate_sac_range(
    sf::st_as_sf(d, coords = 1:2, crs = 32633), resp, pred, detrend = detrend))
  list(range = as.numeric(r), method = attr(r, "detrend_method"))
}

test_that("REML detrending takes columns named `pi` and `.`", {
  skip_if_not_installed("gstat")
  skip_if_not_installed("nlme")
  ref <- p5_range("z", "e", "reml")
  expect_identical(ref$method, "reml")
  for (v in c("pi", ".")) {
    expect_equal(p5_range("z", v, "reml"), ref)
    expect_equal(p5_range(v, "e", "reml"), ref)
  }
})

test_that("OLS detrending on a predictor named `.` uses that column alone", {
  skip_if_not_installed("gstat")
  ref <- p5_range("z", "e", "ols")
  expect_gt(ref$range, 0)
  expect_equal(p5_range("z", ".", "ols"), ref)
  expect_equal(p5_range(".", "e", "ols"), ref)
})
