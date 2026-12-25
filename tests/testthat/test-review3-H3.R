# tests/testthat/test-review3-H3.R
# ---------------------------------------------------------------------------
# Values nothing checked: the .pred_se of predict_surface(), and what is drawn
# at each place by the map of local GWR coefficients, by the cell fill of
# plot_tessellation_map() and by the per-fold points of plot_calibration().
# A standard error ten times too large, coefficients or fills in reverse
# order, and a per-fold coverage halved at 80% and 95% passed every test.
# ---------------------------------------------------------------------------

h3_points <- function(n = 80) {
  set.seed(1)
  d <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000), a = rnorm(n))
  # The slope of `a` runs from 0 in the west to 4 in the east.
  d$z <- 4 * d$a * (d$x - 5e5) / 1000 + rnorm(n, sd = 0.2)
  sf::st_as_sf(d, coords = c("x", "y"), crs = 32632)
}
h3_new <- function(n = 17) {
  set.seed(2)
  sf::st_as_sf(data.frame(x = 5e5 + runif(n, 100, 900), y = 5e6 + runif(n, 100, 900),
                          a = rnorm(n)), coords = c("x", "y"), crs = 32632)
}


# ---- predict_surface(se = TRUE) ---------------------------------------------

test_that(".pred_se of a GAM surface is mgcv's standard error at each cell", {
  skip_if_not_installed("mgcv")
  m <- fit_gam_model(h3_points(), "z", "a")
  new <- h3_new()
  p <- predict(m, newdata = new, se.fit = TRUE)
  s <- predict_surface(m, grid = new, se = TRUE, chunk_size = 5)
  expect_gt(diff(range(p$se.fit)), 0)
  expect_equal(s$.pred_se, as.numeric(p$se.fit))
  expect_equal(s$.pred, as.numeric(p$fit))
  # The scale, from the model itself: the standard errors of the fitted
  # values are the root of the diagonal of X V X'.
  X <- stats::predict(m$engine, type = "lpmatrix")
  at_train <- predict_surface(m, grid = m$data_sf, se = TRUE, chunk_size = 30)
  expect_equal(at_train$.pred_se,
               unname(sqrt(rowSums((X %*% stats::vcov(m$engine)) * X))))
})

test_that(".pred_se of a GWR surface is predict()'s standard error at each cell", {
  skip_if_not_installed("sp")
  skip_if_not_installed("GWmodel")
  m <- suppressWarnings(fit_gwr_model(h3_points(), "z", "a"))
  new <- h3_new()
  p <- predict(m, newdata = new, se.fit = TRUE)
  s <- predict_surface(m, grid = new, se = TRUE, chunk_size = 5)
  expect_gt(diff(range(p$se.fit)), 0)
  expect_equal(s$.pred_se, as.numeric(p$se.fit))
  expect_equal(s$.pred, as.numeric(p$fit))
})

test_that(".pred_se of a backend with draws is the SD of each cell's draws", {
  # Draws of cell j: a_j + (1, ..., 5) |a_j|, so mean a_j + 3 |a_j| and SD
  # |a_j| sqrt(2.5), exactly.
  predict_h3 <- function(object, newdata, draws = FALSE, ...) {
    if (!isTRUE(draws)) return(newdata$a)
    outer(1:5, newdata$a, function(i, a) a + i * abs(a))
  }
  registerS3method("predict", "h3draws_fit", predict_h3, envir = asNamespace("stats"))
  pts <- h3_points()
  m <- new_spatial_fit(subclass = "h3draws_fit", engine = list(), formula = z ~ a,
                       response_var = "z", predictor_vars = "a", data_sf = pts)
  new <- h3_new()
  s <- predict_surface(m, grid = new, se = TRUE, chunk_size = 5)
  expect_equal(s$.pred_se, abs(new$a) * sqrt(2.5))
  expect_equal(s$.pred, new$a + 3 * abs(new$a))
})


# ---- plot(type = "coefficients") --------------------------------------------

test_that("the map of local GWR coefficients draws each one at its own location", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("sp")
  skip_if_not_installed("GWmodel")
  pts <- h3_points()
  m <- suppressWarnings(fit_gwr_model(pts, "z", "a"))
  xy <- sf::st_coordinates(pts)
  cf <- coef(m)
  for (term in c("a", "Intercept")) {
    p <- plot(m, type = "coefficients", term = term, mask = FALSE)
    d <- p$layers[[1]]$data
    expect_identical(nrow(d), nrow(pts), info = term)
    expect_equal(unname(sf::st_coordinates(d)), unname(xy), info = term)
    expect_equal(d$.coef, as.numeric(cf[[term]]), info = term)
  }
  # And against the truth, whatever coef() says: slopes rise from west to east.
  p <- plot(m, type = "coefficients", term = "a")
  d <- p$layers[[1]]$data
  expect_gt(nrow(d), 40L)
  truth <- 4 * (sf::st_coordinates(d)[, 1] - 5e5) / 1000
  expect_gt(stats::cor(d$.coef, truth), 0.9)
  expect_lt(max(abs(d$.coef - truth)), 2)
  # The colour drawn is that of the coefficient.
  built <- ggplot2::ggplot_build(p)
  expect_identical(built$data[[1]]$colour,
                   built$plot$scales$get_scales("colour")$map(d$.coef))
})


# ---- plot_tessellation_map(fill_col = ) -------------------------------------

test_that("plot_tessellation_map() fills each cell with its own value", {
  skip_if_not_installed("ggplot2")
  v <- c(5, 1, 9, 2, 7, 3)
  sq <- function(i) sf::st_polygon(list(cbind(5e5 + 150 * i + c(0, 100, 100, 0, 0),
                                              5e6 + c(0, 0, 100, 100, 0))))
  cells <- sf::st_sf(id = 1:6, v = v, geometry = sf::st_sfc(lapply(1:6, sq), crs = 32632))
  cells$area <- sf::st_area(cells) * v          # a units column
  cells$wait <- as.difftime(v, units = "mins")
  cells$kind <- letters[v]
  want <- list(v = v, area = 1e4 * v, wait = v, kind = letters[v])
  for (col in names(want)) {
    p <- plot_tessellation_map(cells, fill_col = col)
    b <- ggplot2::ggplot_build(p)
    d <- p$layers[[1]]$data
    expect_identical(d$id, 1:6, info = col)
    expect_equal(d[["..__fill__"]], want[[col]], info = col)
    # Read off the drawing: which cell, by where it lies, has which colour.
    drawn <- b$data[[1]]
    at <- vapply(drawn$geometry, function(g) unname(sf::st_bbox(g)["xmin"]), numeric(1))
    expect_equal(at, 5e5 + 150 * (1:6), info = col)
    expect_identical(drawn$fill, b$plot$scales$get_scales("fill")$map(want[[col]]), info = col)
    expect_identical(length(unique(drawn$fill)), 6L, info = col)
  }
})


# ---- plot_calibration() -----------------------------------------------------

test_that("plot_calibration() draws every fold's coverage at every level", {
  skip_if_not_installed("ggplot2")
  fm <- data.frame(fold = 1:3, n_pred = c(40, 38, 42),
                   coverage_50 = c(0.40, 0.45, 0.38),
                   coverage_80 = c(0.70, NA, 0.69),
                   coverage_97.5 = c(0.90, 0.88, 0.91), check.names = FALSE)
  cv <- list(overall = data.frame(RMSE = 1), fold_metrics = fm,
             predictive_coverage = list(coverage_50 = 0.41, coverage_80 = 0.695,
                                        coverage_97.5 = 0.897))
  with_levels <- cv
  with_levels$coverage_levels <- c(coverage_50 = 0.5, coverage_80 = 0.8, coverage_97.5 = 0.975)
  for (res in list(cv, with_levels)) {
    p <- plot_calibration(res)
    pts <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))
    d <- p$layers[[pts[1L]]]$data
    expect_equal(d$fold, c(1, 2, 3, 1, 3, 1, 2, 3))
    b <- ggplot2::ggplot_build(p)$data[[pts[1L]]]
    expect_equal(b$x, rep(c(0.5, 0.8, 0.975), c(3, 2, 3)))
    expect_equal(b$y, c(0.40, 0.45, 0.38, 0.70, 0.69, 0.90, 0.88, 0.91))
  }
  # Without a pooled value the levels are pooled from the same per-fold
  # points, weighted by the rows held out.
  cv$predictive_coverage <- NULL
  p <- plot_calibration(cv)
  pts <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), logical(1)))
  expect_equal(ggplot2::ggplot_build(p)$data[[pts[2L]]]$y,
               c(sum(fm$coverage_50 * fm$n_pred) / 120,
                 (0.70 * 40 + 0.69 * 42) / 82,
                 sum(fm$coverage_97.5 * fm$n_pred) / 120))
})
