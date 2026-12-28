# A predictor or response of class units is read as its numbers where the
# variogram code centres it; every result is the one on the plain column.

p2_layer <- function(unit = character(0), n = 150L) {
  set.seed(4)
  xy <- matrix(runif(2 * n, 0, 1000), n)
  r <- exp(-as.matrix(dist(xy)) / 120) + diag(1e-6, n)
  z <- drop(t(chol(r)) %*% rnorm(n))
  d <- data.frame(x = xy[, 1], y = xy[, 2], z = z, e = rnorm(n, 300, 40), o = 1e8 + rnorm(n))
  d$z <- d$z + 0.01 * d$e
  for (v in unit) d[[v]] <- units::set_units(d[[v]], "m", mode = "standard")
  sf::st_as_sf(d, coords = c("x", "y"), crs = 32633)
}

test_that(".centre_columns() takes a units column as its numbers", {
  skip_if_not_installed("units")
  p <- sf::st_drop_geometry(p2_layer())
  u <- sf::st_drop_geometry(p2_layer(c("e", "o")))
  cp <- spatialkit:::.centre_columns(p[c("e", "o")])
  cu <- spatialkit:::.centre_columns(u[c("e", "o")])
  expect_identical(cu$o, cp$o)
  expect_identical(attr(cu, "centres"), attr(cp, "centres"))
  # A column that needs no centre is returned as it came.
  expect_identical(cu$e, u$e)
})

test_that("estimate_sac_range() detrends on a units predictor and response", {
  skip_if_not_installed("units")
  skip_if_not_installed("gstat")
  for (m in c("ols", if (requireNamespace("nlme", quietly = TRUE)) "reml"))
    for (v in c("e", "o")) {
      est <- function(d) as.numeric(suppressWarnings(
        estimate_sac_range(d, "z", v, detrend = m)))
      ref <- est(p2_layer())
      expect_gt(ref, 0)
      expect_equal(est(p2_layer(v)), ref)
      expect_equal(est(p2_layer(c("z", v))), ref)
    }
})

test_that("a units predictor keeps the leakage warning and auto_range", {
  skip_if_not_installed("units")
  skip_if_not_installed("gstat")
  mk <- function(d, ...) make_folds(d, k = 3, method = "block_kfold", response_var = "z",
                                    predictor_vars = "e", seed = 1, ...)
  expect_warning(mk(p2_layer("e"), block_size = 100), "autocorrelation range")
  expect_equal(suppressWarnings(mk(p2_layer("e"), auto_range = TRUE))$folds,
               suppressWarnings(mk(p2_layer(), auto_range = TRUE))$folds)
})

test_that("a check of the blocks that could not run says so", {
  skip_if_not_installed("gstat")
  p <- p2_layer()
  p$kind <- factor(rep(c("a", "b"), length.out = nrow(p)))
  expect_warning(
    f <- make_folds(p, k = 3, method = "block_kfold", response_var = "kind", seed = 1),
    "were not checked against the autocorrelation range.*'kind' is a factor")
  expect_identical(f$folds, make_folds(p, k = 3, method = "block_kfold", seed = 1)$folds)
})

test_that("a layer of few repeated sites gets no warning from that check", {
  skip_if_not_installed("gstat")
  set.seed(1)
  s <- sf::st_as_sf(data.frame(x = runif(20), y = runif(20)) * 1000,
                    coords = 1:2, crs = 32633)[rep(1:20, 6), ]
  s$z <- rnorm(120)
  expect_no_warning(make_folds(s, 3, method = "block_kfold", response_var = "z", seed = 1))
})
