# tests/testthat/test-review3-G1.R
# ---------------------------------------------------------------------------
# G1: fitted() on a copy of a bayesian_fit given other data recomputed the
# posterior expectation without holding the GP boundary at the fitted one, so
# on brms < 2.23.0 it differed from predict() on the same rows by up to 2 SD
# of the response.  No Stan here: the stand-in for posterior_epred() rebuilds
# L = c * max(1, pooled range of the unique centred rows), as brms does.
# ---------------------------------------------------------------------------

.g1_pts <- function(xy, seed = 5) {
  set.seed(seed)
  sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2], a = rnorm(nrow(xy)),
                          z = rnorm(nrow(xy))),
               coords = c("x", "y"), crs = 32632)
}

.g1_xy <- function(n = 30) {
  set.seed(4)
  cbind(5e5 + runif(n, 0, 1000), 5e6 + runif(n, 0, 1000))
}

.g1_fit <- function(xy = .g1_xy(), c_fit = 1.5) {
  d  <- .g1_pts(xy)
  s  <- cbind(xy[, 1] - 5e5, xy[, 2] - 5e6) / 300
  cm <- colMeans(s)
  f  <- stats::as.formula(paste("z ~ a +",
                                spatialkit:::.gp_formula_term(5L, c_fit)))
  spatialkit:::new_spatial_fit(
    "bayesian_fit",
    engine = structure(list(formula = list(formula = f), cm = cm),
                       class = "brmsfit"),
    formula = z ~ a, response_var = "z", predictor_vars = "a", data_sf = d,
    info = list(.cache = new.env(parent = emptyenv()),
                coord_scaling = list(x_center = 5e5, x_scale = 300,
                                     y_center = 5e6, y_scale = 300),
                gp_xy_range = list(x = range(s[, 1]), y = range(s[, 2])),
                gp_cmeans = cm, gp_c = c_fit,
                gp_S = diff(range(sweep(s, 2L, cm)))))
}

# One "eigenfunction" per axis, on the L brms < 2.23.0 would build.
.g1_surface <- function(X, L)
  sin(pi * (X[, 1] + L) / (2 * L)) + sin(pi * (X[, 2] + L) / L)

.g1_epred <- function(object, newdata, ...) {
  gp_call <- object$formula$formula[[3L]][[3L]]
  X  <- sweep(cbind(newdata[["..x"]], newdata[["..y"]]), 2L, object$cm)
  mu <- .g1_surface(X, gp_call[["c"]] * max(1, diff(range(unique(X)))))
  rbind(mu - 0.1, mu + 0.1)
}

.g1_truth <- function(fit, d) {
  xy <- sf::st_coordinates(d)
  X  <- sweep(cbind(xy[, 1] - 5e5, xy[, 2] - 5e6) / 300, 2L, fit$info$gp_cmeans)
  .g1_surface(X, fit$info$gp_c * fit$info$gp_S)
}

.g1_copy <- function(fit, xy) {
  fit$data_sf <- .g1_pts(xy)
  fit
}

test_that("fitted() on a copy with narrower data keeps the fitted GP boundary", {
  skip_if_not_installed("brms")
  local_mocked_bindings(posterior_epred = .g1_epred, .package = "brms")
  fit  <- .g1_fit()
  xy   <- .g1_xy()
  f0   <- fitted(fit)
  expect_equal(f0, .g1_truth(fit, fit$data_sf))

  ctr  <- colMeans(xy)
  copy <- .g1_copy(fit, sweep(0.4 * sweep(xy, 2L, ctr), 2L, ctr, "+"))
  want <- .g1_truth(fit, copy$data_sf)
  expect_equal(fitted(copy), want)
  expect_equal(fitted(copy), suppressMessages(predict(copy, copy$data_sf)))
  expect_equal(predict(copy), want)
  expect_equal(residuals(copy), copy$data_sf$z - want)
  # The copy's values do not reach the original through the shared cache.
  expect_identical(fitted(fit), f0)
})

test_that("fitted() on a copy with wider data agrees with predict()", {
  skip_if_not_installed("brms")
  skip_if(utils::packageVersion("brms") >= "2.23.0",
          "this brms stores the boundary; the stand-in mimics one that does not")
  local_mocked_bindings(posterior_epred = .g1_epred, .package = "brms")
  fit <- .g1_fit()
  xy  <- .g1_xy()
  xy[1, 1] <- 5e5 + 1300
  copy <- .g1_copy(fit, xy)
  expect_equal(fitted(copy), .g1_truth(fit, copy$data_sf))

  # Past the edge of the basis: NA with a warning, as predict() gives, and the
  # other rows do not move.
  xy[1, 1] <- 5e5 + 9000
  copy <- .g1_copy(fit, xy)
  expect_warning(got <- fitted(copy),
                 "^fitted\\.bayesian_fit\\(\\): 1 of 30 row\\(s\\) of the fit's `data_sf` lie beyond the GP boundary")
  expect_identical(which(is.na(got)), 1L)
  expect_equal(got[-1L], .g1_truth(fit, copy$data_sf)[-1L])
  expect_equal(got, suppressWarnings(predict(copy, copy$data_sf)))
})

test_that("fitted() on the fit's own data hands brms the training rows alone", {
  skip_if_not_installed("brms")
  fit  <- .g1_fit()
  seen <- NULL
  local_mocked_bindings(
    posterior_epred = function(object, newdata, ...) {
      seen <<- list(object = object, newdata = newdata)
      .g1_epred(object, newdata)
    },
    .package = "brms")
  fitted(fit)
  expect_identical(seen$object, fit$engine)
  expect_identical(seen$newdata,
                   spatialkit:::.prepare_brms_pred_df(fit, fit$data_sf))
})
