# =============================================================================
# Spatial GAM backend
# =============================================================================

skip_if_not_installed("mgcv")

test_that("fit_gam_model() is the mgcv model it says it is", {
  d <- mk_gam_pts()
  fit <- fit_gam_model(d, "cases", "a", family = "poisson", spatial_k = 40)
  xy <- sf::st_coordinates(d)
  # A thin plate spline does not change under a common shift and scale.
  ref <- mgcv::gam(cases ~ a + s(X, Y, k = 40), family = poisson(), method = "REML",
                   data = data.frame(cases = d$cases, a = d$a,
                                     X = (xy[, 1] - 5e5) / 100, Y = (xy[, 2] - 5e6) / 100))
  expect_s3_class(fit, c("gam_fit", "spatial_fit"), exact = TRUE)
  expect_equal(fitted(fit), as.numeric(fitted(ref)), tolerance = 1e-3)
  expect_equal(coef(fit)["a", "Estimate"], coef(ref)[["a"]], tolerance = 1e-3)
  expect_equal(coef(fit)["a", "Estimate"], 0.4, tolerance = 0.25)
  expect_equal(residuals(fit), d$cases - fitted(fit))
})

test_that("each family fits its response and predicts inside its range", {
  d <- mk_gam_pts()
  d$flag <- d$present == 1
  cases <- list(c("price", "gaussian"), c("cases", "nb"), c("present", "binomial"),
                c("flag", "bernoulli"), c("share", "beta"), c("cost", "gamma"),
                c("cost", "tweedie"))
  for (cs in cases) {
    fit <- fit_gam_model(d, cs[1], "a", family = cs[2], spatial_k = 20)
    p <- predict(fit, newdata = d)
    expect_equal(p, fitted(fit), tolerance = 1e-6, info = cs[2])
    expect_true(is.finite(model_metrics(fit)$RMSE), info = cs[2])
    if (cs[2] != "gaussian") expect_true(all(p > 0), info = cs[2])
    if (cs[2] %in% c("binomial", "bernoulli", "beta"))
      expect_true(all(p < 1), info = cs[2])
  }
  # Fitted values on the response scale for a family with its own predict().
  zi <- fit_gam_model(d, "cases", "a", family = mgcv::ziP(), spatial_k = 20)
  expect_equal(fitted(zi), predict(zi, newdata = d), tolerance = 1e-6)
  expect_true(all(fitted(zi) >= 0))
})

test_that("two fits of one family object do not share its theta", {
  d <- mk_gam_pts()
  set.seed(1)
  d$wide <- rnbinom(nrow(d), size = 0.5, mu = 3)
  d$tight <- rnbinom(nrow(d), size = 20, mu = 3)
  fam <- mgcv::nb()
  f1 <- fit_gam_model(d, "wide", "a", family = fam, spatial_k = 10)
  th <- f1$engine$family$getTheta(TRUE)
  f2 <- fit_gam_model(d, "tight", "a", family = fam, spatial_k = 10)
  expect_identical(f1$engine$family$getTheta(TRUE), th)
  expect_gt(f2$engine$family$getTheta(TRUE), th)
})

test_that("bam() predictions do not depend on the rows that share the call", {
  d <- mk_gam_pts()
  fit <- fit_gam_model(d, "cases", "a", family = "poisson", engine = "bam")
  expect_identical(fit$info$engine, "bam")
  expect_equal(predict(fit, d)[1:7], predict(fit, d[1:7, ]), tolerance = 1e-10)
  g <- d[c("a")]
  s1 <- predict_surface(fit, grid = g, se = TRUE)
  s2 <- predict_surface(fit, grid = g, se = TRUE, chunk_size = 50)
  expect_equal(s1$.pred, s2$.pred, tolerance = 1e-10)
  expect_true(all(s1$.pred_se > 0))
})

test_that("predict.gam_fit() aligns rows, CRS and levels", {
  d <- mk_gam_pts()
  fit <- fit_gam_model(d, "price", c("a", "g"), smooth_vars = "a")
  p <- predict(fit, newdata = d)
  nd <- d[1:6, ]; nd$price <- NULL
  nd$a[2] <- NA
  expect_equal(predict(fit, nd), replace(p[1:6], 2, NA))
  expect_equal(predict(fit, sf::st_transform(d[1:6, ], 4326)), p[1:6],
               tolerance = 1e-6)
  nd <- d[1:4, ]; nd$g[3] <- "new"
  expect_warning(q <- predict(fit, nd), class = "spatialkit_new_levels")
  expect_equal(q, replace(p[1:4], 3, NA))
  l <- predict(fit, d[1:4, ], type = "link", se.fit = TRUE)
  expect_named(l, c("fit", "se.fit"))
  expect_equal(l$fit, p[1:4])
})

test_that("fit_gam_model() refuses what it cannot model", {
  d <- mk_gam_pts(60)
  d$one <- 1
  expect_error(fit_gam_model(d, "g", "a", family = "binomial"), "is character")
  expect_error(fit_gam_model(d, "one", "a"), "nothing to model")
  expect_error(fit_gam_model(d, "price", "a", family = "poison"), "unknown `family`")
  expect_error(fit_gam_model(d, "price", "a", family = mgcv::ocat(R = 3)),
               "no single expected value")
  expect_error(fit_gam_model(d, "price", "a", family = mgcv::gaulss()),
               "no single expected value")
  expect_error(fit_gam_model(d, "price", "a", spatial_k = 500), "take at most")
  expect_error(fit_gam_model(d, "price", "a", smooth_vars = "b"), "not among")
  expect_error(fit_gam_model(d, "price", "a", weights = 1:60), "`weights` cannot")
  d$cases[1] <- -1
  expect_error(fit_gam_model(d, "cases", "a", family = "poisson"),
               "failed for response 'cases'.*negative")
})

test_that("a surface alone can be fitted, and saved without the data twice", {
  d <- mk_gam_pts()
  fit <- fit_gam_model(d, "price", character(0))
  expect_identical(rownames(coef(fit)), "(Intercept)")
  expect_identical(environment(fit$formula), globalenv())
  expect_output(print(fit), "Family  : gaussian")
})

test_that("cv_gam() is reproducible in parallel and joins the comparison", {
  d <- mk_gam_pts()
  folds <- make_folds(d, k = 3, method = "block_kfold", seed = 1)
  one <- cv_gam(d, "cases", "a", family = "poisson", folds = folds)
  expect_identical(one$n_folds_succeeded, 3L)
  expect_error(cv_gam(d, "cases", "a", family = "nope", folds = folds), "cv_gam")
  cmp <- compare_models_cv(d, "cases", "a", models = "GAM", folds = folds,
                           gam_args = list(family = "poisson"), quiet = TRUE)
  expect_identical(cmp$overall$model, "GAM")
  expect_equal(cmp$overall$RMSE, one$overall$RMSE)
  skip_on_os("windows")
  two <- suppressMessages(cv_gam(d, "cases", "a", family = "poisson",
                                 folds = folds, parallel = 2))
  expect_identical(two$predictions, one$predictions)
})

test_that("area_of_applicability() measures location for a GAM", {
  d <- mk_gam_pts()
  fit <- fit_gam_model(d, "price", "a")
  far <- d[1:3, ]
  sf::st_geometry(far) <- sf::st_geometry(far) + c(20000, 0)
  sf::st_crs(far) <- sf::st_crs(d)
  aoa <- area_of_applicability(far, model = fit)
  expect_true(all(!aoa$aoa$AOA))
})
