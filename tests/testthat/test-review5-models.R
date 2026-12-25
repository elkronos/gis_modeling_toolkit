# Defects found in the second review after 3.0.0: the GAM backend, `units`
# columns, model comparison and model_outcomes().

r5_num <- function(n = 100, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = 5e5 + runif(n, 0, 1e4), y = 5e6 + runif(n, 0, 1e4),
                  a = rnorm(n), b = runif(n))
  d$z <- 5 + 2 * d$a + d$b + rnorm(n, 0, .3)
  sf::st_as_sf(d, coords = c("x", "y"), crs = 32632)
}

test_that("a GAM keeps a predictor whose offset dwarfs its spread", {
  skip_if_not_installed("mgcv")
  d <- mk_gam_pts()
  d$t  <- as.POSIXct("2026-02-01 10:00", tz = "UTC") + d$a * 200
  d$a7 <- d$a + 1e7
  for (e in c("gam", "bam")) {
    m0 <- fit_gam_model(d, "price", "a", engine = e)
    m  <- fit_gam_model(d, "price", "t", engine = e)
    expect_equal(coef(m)["t", 1], coef(m0)["a", 1] / 200, tolerance = 1e-5)
    expect_equal(predict(m, d), predict(m0, d), tolerance = 1e-5)
    # The coefficients are those of the predictor as supplied.
    m7 <- fit_gam_model(d, "price", "a7", engine = e)
    expect_equal(coef(m7)[1, 1], coef(m0)[1, 1] - 1e7 * coef(m7)["a7", 1], tolerance = 1e-6)
  }
  expect_null(m0$info$predictor_centre)
  expect_named(m7$info$predictor_centre, "a7")
})

test_that("bam() does not round a skewed smooth predictor away", {
  skip_if_not_installed("mgcv")
  d <- mk_gam_pts(2100, seed = 9); set.seed(3)
  sk <- exp(rnorm(2100)); d$sk <- sk
  d$yy <- 10 + 2 * log(sk) + rnorm(2100, 0, .3)
  rmse <- function(e) sqrt(mean((10 + 2 * log(sk) - predict(
    fit_gam_model(d, "yy", "sk", smooth_vars = "sk", spatial_k = 10, engine = e), d))^2))
  expect_equal(rmse("bam"), rmse("gam"), tolerance = 0.05)
})

test_that("fit_gam_model() says what it cannot fit", {
  skip_if_not_installed("mgcv")
  d <- mk_gam_pts()
  d$rate <- 2 * d$share
  expect_error(fit_gam_model(d, "rate", "a", family = "beta"), "outside 0 to 1")
  d$big <- d$price * 1e150
  expect_error(fit_gam_model(d, "big", "a"), "another unit")
  tr <- d
  sf::st_geometry(tr) <- sf::st_sfc(lapply(1:220, function(i)
    sf::st_point(c(5e5 + 10 * i, 5e6))), crs = 32632)
  expect_error(fit_gam_model(tr, "price", "a"), "share one y coordinate")
  sf::st_geometry(tr) <- sf::st_sfc(lapply(1:220, function(i)
    sf::st_point(c(5e5 + 10 * i, 5e6 + 3 * i))), crs = 32632)
  expect_s3_class(suppressWarnings(fit_gam_model(tr, "price", "a")), "gam_fit")
  if (requireNamespace("units", quietly = TRUE)) {
    d$area <- units::set_units(d$price, "m^2")
    expect_error(fit_gam_model(d, "area", "a"), "'units' column")
  }
  # Ten locations with thirty rows each: the default basis was refused.
  set.seed(1); r <- d[rep(1:10, 30), ]; r$price <- r$price + rnorm(300, 0, .1)
  expect_identical(fit_gam_model(r, "price", character(0))$info$spatial_k, 4L)
})

test_that("a GAM that did not converge is named", {
  skip_if_not_installed("mgcv")
  d <- mk_gam_pts(100)
  f <- suppressWarnings(fit_gam_model(d, "cases", "a", family = "poisson",
                                      control = list(maxit = 1)))
  expect_false(f$info$converged)
  expect_warning(r <- compare_models(list(m = f)), "did not converge")
  expect_false(r$convergence_ok)
  expect_match(paste(capture.output(print(summary(f))), collapse = " "), "NOT CONVERGED")
})

test_that("model_metrics() refuses the link scale", {
  skip_if_not_installed("mgcv")
  d <- mk_gam_pts(100)
  f <- fit_gam_model(d, "cases", "a", family = "poisson")
  expect_error(model_metrics(f, d, type = "link"), "link")
})

test_that("a new level is reported once for a surface, whatever the chunks", {
  skip_if_not_installed("mgcv")
  d <- mk_gam_pts(120)
  f <- fit_gam_model(d, "price", c("a", "g"))
  g <- d[, c("a", "g")]; g$g <- as.character(g$g); g$g[c(5, 60, 115)] <- "new"
  for (cs in c(1000, 20)) {
    n <- 0L
    s <- withCallingHandlers(
      predict_surface(f, grid = g, chunk_size = cs),
      spatialkit_new_levels = function(w) {
        n <<- n + 1L; expect_match(conditionMessage(w), "3 of 120")
        invokeRestart("muffleWarning")
      })
    expect_identical(n, 1L)
    expect_identical(which(is.na(s$.pred)), c(5L, 60L, 115L))
    expect_identical(s$g[5], "new")
  }
})

test_that("a `units` predictor is read in the unit of the fit or refused", {
  skip_if_not_installed("units"); skip_if_not_installed("ranger")
  s <- r5_num(); s$dist <- units::set_units(s$b * 5000, "m")
  f <- fit_rf_model(s, "z", c("a", "dist"), num_trees = 20, seed = 1)
  km <- s; km$dist <- units::set_units(km$dist, "km")
  expect_length(predict(f, s), 100L)
  expect_error(predict(f, km), "was in \\[m\\] at fit time")
  tr <- sf::st_drop_geometry(s)[, c("a", "dist")]
  nw <- tr[1:20, ]; nw$dist <- units::set_units(nw$dist, "km")
  r <- area_of_applicability(nw, train_sf = tr, predictor_vars = c("a", "dist"))
  expect_equal(max(r$aoa$DI), 0, tolerance = 1e-8)
  nw$dist <- units::set_units(as.numeric(nw$dist), "kg")
  expect_error(area_of_applicability(nw, train_sf = tr, predictor_vars = c("a", "dist")),
               "'dist'")
  s$area <- units::set_units(s$z, "m^2")
  expect_error(fit_rf_model(s, "area", "a", num_trees = 5), "'units' column")
})

test_that("models are compared on the held-out rows both predicted, fold by fold", {
  skip_if_not_installed("GWmodel"); skip_if_not_installed("ranger")
  set.seed(4); n <- 100
  d <- data.frame(x = 5e5 + runif(n, 0, 1e4), y = 4e6 + runif(n, 0, 1e4), a = rnorm(n))
  d$z <- 10 + 2 * d$a + sin(d$x / 1500) * 3 + rnorm(n, 0, .3)
  s <- sf::st_as_sf(d, coords = c("x", "y"), crs = 32633)
  lab <- sample(rep(1:4, length.out = n)); half <- ifelse(d$x < 5.05e5, 1, 2)
  fo <- c(lapply(1:4, function(k) list(train = which(lab != k), test = which(lab == k))),
          lapply(1:2, function(k) list(train = which(half != k), test = which(half == k))))
  o <- suppressMessages(suppressWarnings(compare_models_cv(
    s, "z", "a", models = c("GWR", "RF"), folds = fo, quiet = TRUE,
    gwr_args = list(bandwidth = 2500, adaptive = FALSE), rf_args = list(num_trees = 20))))
  # The GWR cannot reach part of the other half, so it has fewer rows.
  expect_lt(sum(is.finite(o$gwr_cv$predictions$yhat)), nrow(o$rf_cv$predictions))
  expect_identical(o$overall$n_pred[1], o$overall$n_pred[2])
})

test_that("models scored on as many rows, but other rows, are not taken as alike", {
  skip_if_not_installed("ranger")
  s <- r5_num(160)
  A <- fit_rf_model(s[1:100, ], "z", "a", num_trees = 60, seed = 1)
  B <- fit_rf_model(s[1:100, ], "z", "b", num_trees = 60, seed = 1)
  nd <- s[101:160, ]
  expect_no_warning(evaluate_insample(list(A = A, B = B), newdata = nd))
  nd$a[1:10] <- NA; nd$b[21:30] <- NA
  expect_warning(evaluate_insample(list(A = A, B = B), newdata = nd), "not on the same rows")
})

test_that("supplied Moran weights stay sparse", {
  skip_if_not_installed("spdep")
  s <- r5_num(4000)
  f <- lm_spatial_fit(s, "z", "a")
  a <- residual_morans_i(f, keep_weights = TRUE)
  r <- residual_morans_i(f, weights = a$weights)
  expect_equal(r$z, a$z)
  # 4000 x 4000 numbers are 128 MB; the sparse weights are under 1 MB.
  gc(reset = TRUE)
  residual_morans_i(f, weights = a$weights)
  with_w <- gc()[2, 6]
  gc(reset = TRUE)
  residual_morans_i(f)
  expect_lt(with_w - gc()[2, 6], 60)
})

test_that("a metric cannot take the name of a column of the outcomes table", {
  skip_if_not_installed("mgcv")
  d <- mk_gam_pts(80)
  expect_error(model_outcomes(d, "price", "a", k = 3, quiet = TRUE,
                              metrics = function(y, yhat) c(bias = mean(yhat - y), n = 1)),
               "`metrics` returns")
})
