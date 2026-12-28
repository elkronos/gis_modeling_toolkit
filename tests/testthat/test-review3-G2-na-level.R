# tests/testthat/test-review3-G2-na-level.R
# ---------------------------------------------------------------------------
# G2: a factor from addNA() has NA among its levels, and assigning NA to it
# stores that level.  predict() on a Bayesian fit marked the rows it has no
# prediction for that way, so they were kept and got the value of another
# level, under a warning that said NA.  No Stan here: the stand-in for
# posterior_epred() gives a missing level the NA level's value when the model
# has one and the reference level's otherwise, as brms does.
# ---------------------------------------------------------------------------

.g2n_fit <- function(na_level = FALSE, n = 30) {
  set.seed(6)
  g <- rep(c("u", "v", if (na_level) NA else "w"), length.out = n)
  d <- sf::st_as_sf(
    data.frame(x = runif(n, 0, 1000), y = runif(n, 0, 1000), z = rnorm(n)),
    coords = c("x", "y"), crs = 32632)
  d$g <- if (na_level) addNA(factor(g)) else factor(g)
  spatialkit:::new_spatial_fit(
    "bayesian_fit", engine = structure(list(), class = "brmsfit"),
    formula = z ~ g, response_var = "z", predictor_vars = "g", data_sf = d,
    info = list(.cache = new.env(parent = emptyenv()),
                predictor_levels = spatialkit:::.bayes_predictor_levels(
                  sf::st_drop_geometry(d), "g")))
}

.g2n_epred <- function(na_level) function(object, newdata, ...) {
  lv <- as.integer(newdata$g)
  lv[is.na(lv)] <- if (na_level) 3L else 1L
  rbind(10 * lv - 0.1, 10 * lv + 0.1)
}

test_that("an unfitted level in a factor with an NA level has no prediction", {
  skip_if_not_installed("brms")
  for (na_level in c(FALSE, TRUE)) {
    local_mocked_bindings(posterior_epred = .g2n_epred(na_level), .package = "brms")
    fit <- .g2n_fit(na_level)
    nd  <- fit$data_sf
    p0  <- predict(fit, nd)
    expect_false(anyNA(p0))
    nd$g <- addNA(factor(replace(as.character(nd$g), c(2, 5), "other")))
    expect_warning(p <- predict(fit, nd), "2 of 30 row",
                   class = "spatialkit_new_levels")
    expect_identical(p, replace(p0, c(2, 5), NA))
    d <- suppressWarnings(predict(fit, nd, draws = TRUE))
    expect_identical(which(is.na(d[1, ])), c(2L, 5L))

    expect_warning(s <- predict_surface(fit, grid = nd),
                   class = "spatialkit_new_levels")
    expect_identical(s$.pred, p)
    expect_identical(s$g, nd$g)
  }
})

test_that("an NA held as a level is missing unless the model was fitted with it", {
  skip_if_not_installed("brms")
  local_mocked_bindings(posterior_epred = .g2n_epred(FALSE), .package = "brms")
  fit <- .g2n_fit()
  nd  <- fit$data_sf
  p0  <- predict(fit, nd)
  # The level alone, with no row at it, changes nothing.
  nd$g <- addNA(nd$g)
  expect_identical(predict(fit, nd), p0)
  nd$g[2] <- NA
  expect_no_warning(p <- suppressMessages(predict(fit, nd)))
  expect_identical(p, replace(p0, 2, NA))

  local_mocked_bindings(posterior_epred = .g2n_epred(TRUE), .package = "brms")
  fit <- .g2n_fit(TRUE)
  expect_identical(predict(fit, fit$data_sf)[3], 30)
})

test_that("a GAM keeps giving NA for these rows", {
  skip_if_not_installed("mgcv")
  set.seed(3)
  n <- 80
  d <- sf::st_as_sf(
    data.frame(x = runif(n, 0, 1000), y = runif(n, 0, 1000),
               g = factor(rep(c("u", "v"), n / 2)), z = rnorm(n)),
    coords = c("x", "y"), crs = 32632)
  fit  <- fit_gam_model(d, "z", "g")
  p0   <- predict(fit, d)
  d$g  <- addNA(factor(replace(as.character(d$g), 2:3, c("other", NA))))
  expect_warning(p <- suppressMessages(predict(fit, d)),
                 class = "spatialkit_new_levels")
  expect_equal(p, replace(p0, 2:3, NA))
})
