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

test_that("a factor predictor named `.` is detrended on itself", {
  skip_if_not_installed("gstat")
  set.seed(4)
  n <- 150L
  xy <- matrix(runif(2 * n, 0, 1000), n)
  f <- factor(rep(c("a", "b"), n / 2))
  r <- exp(-as.matrix(dist(xy)) / 120) + diag(1e-6, n)
  z <- drop(t(chol(r)) %*% rnorm(n)) + (f == "a")
  near <- z + rnorm(n, sd = 0.01)
  range_on <- function(name, m) {
    d <- data.frame(xy, z, f, near)
    names(d)[1:4] <- c("x", "y", "z", name)
    as.numeric(suppressWarnings(estimate_sac_range(
      sf::st_as_sf(d, coords = 1:2, crs = 32633), "z", name, detrend = m)))
  }
  for (m in c("ols", if (requireNamespace("nlme", quietly = TRUE)) "reml")) {
    expect_gt(range_on("k", m), 0)
    expect_equal(range_on(".", m), range_on("k", m))
  }
})

test_that("a column with a name used inside the detrending keeps its values", {
  skip_if_not_installed("gstat")
  set.seed(4)
  n <- 120L
  xy <- matrix(runif(2 * n, 0, 1000), n)
  e <- rnorm(n)
  h <- rnorm(n)
  r <- exp(-as.matrix(dist(xy)) / 120) + diag(1e-6, n)
  z <- drop(t(chol(r)) %*% rnorm(n)) + e + 0.5 * h
  # The response and two predictors under the names `nm`.
  run <- function(nm, m, second = h) {
    d <- data.frame(xy, z, e)
    d$h <- second
    names(d) <- c("x", "y", nm)
    estimate_sac_range(sf::st_as_sf(d, coords = 1:2, crs = 32633), nm[1L], nm[-1L],
                       detrend = m)
  }
  read <- function(nm, m) {
    r <- run(nm, m)
    list(range = as.numeric(r), method = attr(r, "detrend_method"))
  }
  for (m in c("ols", if (requireNamespace("nlme", quietly = TRUE)) "reml")) {
    ref <- read(c("z", "e", "h"), m)
    expect_identical(ref$method, m)
    expect_gt(ref$range, 0)
    for (nm in list(c(".", ".sac_dot", "h"), c("z", ".", ".sac_dot"),
                    c(".", ".sac_dot1", ".sac_dot_1"), c("z", ".sac_x", "pi"),
                    c("z", ".sac_x", ".sac_y"), c(".sac_y", "e", ".")))
      expect_equal(expect_no_warning(read(nm, m)), ref, info = paste(m, toString(nm)))
    # What R says of a column it cannot use names that column.
    for (v in c(".", ".sac_x", if (m == "reml") "band 4")) {
      w <- capture_warnings(run(c("z", "e", v), m, as.list(h)))
      expect_match(w, sprintf("'%s'", v), fixed = TRUE, all = TRUE)
      expect_no_match(w, "'.sac_[dv]")
    }
  }
})

test_that("an unused column whose name is NA changes nothing", {
  skip_if_not_installed("gstat")
  set.seed(4)
  n <- 120L
  xy <- matrix(runif(2 * n, 0, 1000), n)
  e <- rnorm(n)
  r <- exp(-as.matrix(dist(xy)) / 120) + diag(1e-6, n)
  z <- drop(t(chol(r)) %*% rnorm(n)) + e
  layer <- function(nm) {
    d <- data.frame(xy, z, e, 1)
    names(d) <- c("x", "y", "z", nm)
    sf::st_as_sf(d, coords = 1:2, crs = 32633)
  }
  for (m in c("ols", if (requireNamespace("nlme", quietly = TRUE)) "reml")) {
    ref <- as.numeric(estimate_sac_range(layer(c("e", "k")), "z", "e", detrend = m))
    expect_gt(ref, 0)
    for (v in c("e", "."))
      expect_equal(as.numeric(estimate_sac_range(layer(c(v, NA)), "z", v, detrend = m)), ref)
  }
  expect_no_warning(make_folds(layer(c("e", NA)), 3, method = "block_kfold",
                               response_var = "z", predictor_vars = "e", seed = 1))
})
