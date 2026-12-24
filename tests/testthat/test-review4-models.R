# Defects found in the review after 3.0.0: the model fitters, their
# predictions and the surfaces and applicability areas built on them.

r4_dat <- function(n = 90, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
                  a = rnorm(n), b = rnorm(n))
  d$z <- 10 + 2 * d$a - d$b + rnorm(n, 0, .3)
  sf::st_as_sf(d, coords = c("x", "y"), crs = 32632)
}

test_that("predict() refuses a time predictor of another class or unit", {
  skip_if_not_installed("ranger")
  d <- r4_dat()
  d$dt <- as.Date("2020-01-01") + seq_len(90)
  f <- fit_rf_model(d, "z", c("a", "dt"), num_trees = 20)
  expect_length(predict(f, d), 90L)
  for (as_other in list(as.character, as.POSIXct, function(x) factor(as.character(x)))) {
    nd <- d; nd$dt <- as_other(d$dt)
    expect_error(predict(f, nd), "'dt' was of class Date")
  }
  nd <- d; nd$dt <- NA
  expect_true(all(is.na(predict(f, nd))))
  d$el <- as.difftime(seq_len(90), units = "days")
  f <- fit_rf_model(d, "z", c("a", "el"), num_trees = 20)
  nd <- d; units(nd$el) <- "hours"
  expect_error(predict(f, nd), "days at fit time but is in hours")
})

test_that("predict() of a forest refuses type = \"se\", which ranger answers beside", {
  skip_if_not_installed("ranger")
  d <- r4_dat()
  f <- fit_rf_model(d, "z", c("a", "b"), num_trees = 30, keep.inbag = TRUE)
  expect_error(predict(f, d, type = "se"), "type = \"se\"")
})

test_that("fit_rf_model() refuses what it cannot honour", {
  skip_if_not_installed("ranger")
  d <- r4_dat()
  expect_error(fit_rf_model(d, "z", "a", classification = TRUE), "classification")
  expect_error(fit_rf_model(d, "z", "a", probability = TRUE), "probability")
  expect_error(fit_rf_model(d, "z", "a", include_coords = 1), "include_coords")
  expect_error(fit_rf_model(d, c("z", "b"), "a"), "single column name")
  expect_error(fit_rf_model(d, NULL, "a"), "single column name")
  d$..x <- d$a
  expect_error(fit_rf_model(d, "z", "..x", include_coords = TRUE), "..x")
  expect_s3_class(fit_rf_model(d, "z", "..x", num_trees = 60), "rf_fit")
})

test_that("a poisson split takes large counts as they are", {
  expect_identical(spatialkit:::.rf_response(1e7 + c(0, 5, 9), "poisson")$centre, 0)
  expect_gt(spatialkit:::.rf_response(1e7 + c(0, 5, 9))$centre, 0)
})

test_that("an error in small units does not print as 0.0000", {
  expect_identical(spatialkit:::.fmt_err(4.1234e-8), "4.123e-08")
  expect_identical(spatialkit:::.fmt_err(1.23456), "1.2346")
  expect_identical(spatialkit:::.fmt_err(0), "0.0000")
  expect_identical(spatialkit:::.fmt_err(NA), "NA")
  skip_if_not_installed("ranger")
  d <- r4_dat(); d$z <- d$z * 1e-8
  f <- fit_rf_model(d, "z", c("a", "b"), num_trees = 30)
  expect_no_match(capture.output(print(f), print(summary(f))), "(RMSE|MAE).*0\\.0000( |$)")
})

test_that("model_metrics() names a predict() method that breaks the contract", {
  skip_if_not_installed("ranger")
  d <- r4_dat()
  f <- fit_rf_model(d, "z", "a", num_trees = 60)
  class(f) <- c("r4_short", class(f))
  registerS3method("predict", "r4_short", function(object, newdata, ...) 1:3,
                   envir = asNamespace("stats"))
  expect_error(model_metrics(f, newdata = d), "r4_short.*3 value.*90")
})

test_that("a Bayesian fit's newdata takes 0/1 for a logical and ignores the response", {
  d <- r4_dat(20)
  d$lg <- d$a > 0; d$num <- as.integer(d$b > 0)
  obj <- structure(list(data_sf = d, response_var = "z", predictor_vars = c("lg", "num"),
                        info = list(predictor_scaling = list(num = list(center = .5, scale = 2)))),
                   class = c("bayesian_fit", "spatial_fit"))
  prep <- function(nd) spatialkit:::.prepare_brms_pred_df(obj, nd)
  testthat::local_mocked_bindings(.bayes_fit_levels = function(object) list())
  ref <- prep(d)
  nd <- d; nd$lg <- as.integer(d$lg); nd$num <- d$num == 1L; nd$z <- "to be measured"
  expect_equal(prep(nd), ref)
  expect_false("z" %in% names(ref))
  nd$lg[1] <- 2L
  expect_error(prep(nd), "'lg' was logical")
})

test_that("the GP's share of the variance is read only under an identity link", {
  skip_if_not_installed("brms")
  id <- spatialkit:::.bayes_identity_link
  expect_true(id(gaussian()))
  expect_true(id("gaussian"))
  expect_true(id(brms::lognormal()))
  expect_false(id(gaussian(link = "log")))
  expect_false(id("poisson"))
})

test_that("a GP over one location is refused", {
  skip_if_not_installed("brms")
  d <- r4_dat(30)
  sf::st_geometry(d) <- sf::st_sfc(rep(list(sf::st_point(c(5e5, 5e6))), 30), crs = 32632)
  expect_error(suppressWarnings(fit_bayesian_spatial_model(d, "z", "a")), "share one location")
})

test_that("the GWR entry points refuse the same responses and settings", {
  d <- r4_dat()
  d$lab <- ifelse(d$z > 10, "high", "low"); d$bin <- as.integer(d$z > 10)
  expect_error(gwr_model_selection(d, "lab", c("a", "b"), bandwidth = 40), "not numeric")
  expect_error(gwr_model_selection(d, "bin", c("a", "b"), bandwidth = 40), "binary")
  for (v in list(1, NA, "yes")) {
    expect_error(fit_gwr_model(d, "z", "a", adaptive = v, bandwidth = 40), "`adaptive`")
    expect_error(gwr_model_selection(d, "z", "a", adaptive = v), "`adaptive`")
    expect_error(cv_gwr(d, "z", "a", adaptive = v, bandwidth = 40), "`adaptive`")
  }
})

test_that("print() of a model selection takes n = Inf", {
  d <- r4_dat()
  s <- suppressWarnings(gwr_model_selection(d, "z", c("a", "b"), bandwidth = 40))
  expect_identical(capture.output(print(s, n = Inf)), capture.output(print(s, n = nrow(s$table))))
})

test_that("predict_surface(se = TRUE) carries a GWR's standard errors", {
  d <- r4_dat(120)
  f <- suppressWarnings(fit_gwr_model(d, "z", c("a", "b"), bandwidth = 60))
  s <- suppressWarnings(predict_surface(f, covariates = d, n_cells = 50, se = TRUE))
  expect_true(".pred_se" %in% names(s))
  expect_true(all(s$.pred_se[is.finite(s$.pred_se)] > 0))
  expect_error(suppressWarnings(predict_surface(f, covariates = d, n_cells = 50, se.fit = TRUE)), "se.fit")
})

test_that("a transect along an axis takes a cell size", {
  skip_if_not_installed("ranger")
  d <- r4_dat(50)
  sf::st_geometry(d) <- sf::st_sfc(lapply(1:50, function(i) sf::st_point(c(5e5, 5e6 + i * 10))),
                                   crs = 32632)
  f <- fit_rf_model(d, "z", "a", num_trees = 60)
  s <- suppressWarnings(predict_surface(f, covariates = d, cell_size = 10))
  expect_true(nrow(s) %in% 49:51)
})

test_that("the applicability of a lattice's own locations does not move with the unit", {
  e <- expand.grid(x = 0:9 * 100, y = 0:9 * 100); set.seed(1); e$a <- rnorm(100)
  h <- expand.grid(x = -1:10 * 100, y = -1:10 * 100); h$a <- 0
  for (off in list(c(0, 0), c(123.456, 789.1))) for (s in c(1, .3048, 1 / 3)) {
    f <- function(d) sf::st_as_sf(transform(d, x = (x + off[1]) * s, y = (y + off[2]) * s),
                                  coords = c("x", "y"), crs = 32632)
    r <- area_of_applicability(f(h), train_sf = f(e), predictor_vars = "a", coords = "yes",
                               threshold = 1e9)
    expect_identical(as.integer(r$n_outside), 4L)
    expect_false(any(r$location$train_DI > r$location$threshold))
  }
})

test_that("area_of_applicability() takes dates, clears old columns, and checks its sample size", {
  tr <- r4_dat(); nw <- r4_dat(20, 2)
  a1 <- area_of_applicability(nw, train_sf = tr, predictor_vars = c("a", "b"), coords = "yes")
  a2 <- area_of_applicability(a1$aoa, train_sf = tr, predictor_vars = c("a", "b"), coords = "no")
  expect_false("DI_location" %in% names(a2$aoa))
  days <- tr; days$d <- seq_len(90); nd <- nw; nd$d <- 1:20
  ref <- area_of_applicability(nd, train_sf = days, predictor_vars = c("a", "d"))
  days$d <- as.Date("2020-01-01") + days$d; nd$d <- as.Date("2020-01-01") + nd$d
  expect_equal(area_of_applicability(nd, train_sf = days, predictor_vars = c("a", "d"))$aoa$DI,
               ref$aoa$DI)
  # In another class days would be read as seconds; a duration changes unit.
  px <- nd; px$d <- as.POSIXct(nd$d)
  expect_error(area_of_applicability(px, train_sf = days, predictor_vars = c("a", "d")),
               "'d' is of class Date")
  days$d <- as.difftime(seq_len(90), units = "days")
  nd$d   <- as.difftime(1:20 * 24, units = "hours")
  expect_equal(area_of_applicability(nd, train_sf = days, predictor_vars = c("a", "d"))$aoa$DI,
               ref$aoa$DI)
  for (v in list(1, -5, "b", NA, c(50, 60)))
    expect_error(area_of_applicability(nw, train_sf = tr, predictor_vars = "a",
                                       normalizer_max_n = v), "normalizer_max_n")
})

test_that("a plot of many folds has no legend", {
  skip_if_not_installed("ggplot2")
  d <- r4_dat(40)
  many <- plot_folds(make_folds(d, method = "buffered_loo", buffer = 50), d)
  few  <- plot_folds(make_folds(d, k = 4, seed = 1), d)
  has <- function(p) any(grepl("guide-box", vapply(ggplot2::ggplotGrob(p)$grobs, function(g) g$name %||% "", "")))
  expect_true(has(few)); expect_false(has(many))
})
