# Defects found in the review after 3.0.0: assigning features to cells,
# summarising the cells, and the numbers read off them.

r4_sq <- function(x, y, s)
  sf::st_polygon(list(rbind(c(x, y), c(x + s, y), c(x + s, y + s), c(x, y + s), c(x, y))))
r4_grid <- function(k = 4, s = 100) {
  e <- expand.grid(x = 5e5 + (seq_len(k) - 1) * s, y = 5e6 + (seq_len(k) - 1) * s)
  sf::st_sf(poly_id = seq_len(k^2),
            geometry = sf::st_sfc(Map(function(a, b) r4_sq(a, b, s), e$x, e$y), crs = 32632))
}
r4_pts <- function(n = 160, w = 400, seed = 1) {
  set.seed(seed)
  sf::st_as_sf(data.frame(x = 5e5 + runif(n, 0, w), y = 5e6 + runif(n, 0, w), val = rnorm(n)),
               coords = c("x", "y"), crs = 32632)
}

test_that("an empty row does not change the overlap rule of the other rows", {
  g <- r4_grid()
  set.seed(1)
  x <- 5e5 + runif(60, 30, 330); y <- 5e6 + runif(60, 30, 330)
  f <- sf::st_sf(k = 1:60, geometry = sf::st_sfc(Map(function(a, b) r4_sq(a, b, 40), x, y),
                                                 crs = 32632))
  e <- sf::st_sf(k = 61L, geometry = sf::st_sfc(sf::st_geometrycollection(), crs = 32632))
  a <- assign_features_to_polygons(f, g)
  b <- suppressWarnings(assign_features_to_polygons(rbind(f, e), g, keep_unassigned = TRUE))
  expect_identical(b$poly_id[1:60], a$poly_id)
})

test_that("points among the polygons say that the overlap is not used", {
  g <- r4_grid()
  f <- sf::st_buffer(r4_pts(20), 30)["geometry"]
  mixed <- rbind(f, sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(5e5 + 50, 5e6 + 50)),
                                                    crs = 32632)))
  expect_warning(assign_features_to_polygons(mixed, g), "largest")
})

test_that("a predictor named like a response mean keeps its own numbers", {
  p <- r4_pts()
  p$resp_mean_val <- rnorm(160, 100)
  q <- assign_features_to_polygons(p, r4_grid())
  s <- summarize_by_cell(q, "val", "resp_mean_val", estimate = "mean")
  expect_equal(s$pred_mean_resp_mean_val,
               as.numeric(tapply(q$resp_mean_val, q$poly_id, mean)))
  expect_equal(s$..sd_pred_resp_mean_val,
               as.numeric(tapply(q$resp_mean_val, q$poly_id, sd)))
})

test_that("a partly named agg_funs keeps its names and refuses a repeated one", {
  q <- assign_features_to_polygons(r4_pts(), r4_grid())
  s <- summarize_by_cell(q, "val", agg_funs = list(mean = mean, median), estimate = "mean")
  expect_true("resp_mean_val" %in% names(s))
  s <- summarize_by_cell(q, "val", agg_funs = list(function(x) max(x), agg1 = median),
                         estimate = "mean")
  expect_equal(s$resp_agg1_val, as.numeric(tapply(q$val, q$poly_id, median)))
  expect_error(summarize_by_cell(q, "val", agg_funs = list(q = min, q = max),
                                 estimate = "mean"), "agg_funs")
})

test_that("an ID column named like a result column is refused", {
  q <- assign_features_to_polygons(r4_pts(), r4_grid())
  q$cell_weight <- q$n <- q$poly_id
  expect_error(summarize_by_cell(q, "val", id_col = "cell_weight", estimate = "mean"),
               "cell_weight")
  expect_error(summarize_by_cell(q, "val", id_col = "n", estimate = "mean"), "'n'|\u2018n\u2019|`n`")
  expect_error(summarize_by_cell(q, "poly_id", estimate = "mean"), "poly_id")
})

test_that("cell_values_at() takes a layer with an empty cell of any kind", {
  g <- r4_grid(5)
  q <- assign_features_to_polygons(r4_pts(300, 500), g)
  nd <- r4_pts(5, 500, 2)["geometry"]
  value <- function(cells) {
    s <- suppressWarnings(summarize_by_cell(q, "val", cells_sf = cells))
    suppressWarnings(cell_values_at(nd, s, q, "val"))$value
  }
  for (e in list(sf::st_polygon(), sf::st_geometrycollection()))
    expect_length(value(rbind(g, sf::st_sf(poly_id = 26L, geometry = sf::st_sfc(e, crs = 32632)))), 5L)
})

test_that("the design effect of the rows without a cell reads their scored rows", {
  skip_if_not_installed("gstat")
  g <- r4_grid(6); n <- 300
  set.seed(2)
  x <- runif(n, -60, 660); y <- runif(n, -60, 660)
  z <- drop(t(chol(exp(-as.matrix(dist(cbind(x, y))) / 120) + diag(.2, n))) %*% rnorm(n))
  p <- sf::st_as_sf(data.frame(x = 5e5 + x, y = 5e6 + y, val = z), coords = c("x", "y"), crs = 32632)
  q <- suppressWarnings(assign_features_to_polygons(p, g, keep_unassigned = TRUE))
  sac <- structure(360, variogram_model = gstat::vgm(1, "Exp", 120, .2), crs = sf::st_crs(32632))
  row <- function(q) {
    s <- suppressWarnings(summarize_by_cell(q, "val", deff = "variogram", sac = sac,
                                            estimate = "mean"))
    s[is.na(s$poly_id), ]
  }
  u  <- which(is.na(q$poly_id))
  q2 <- q; q2$val[u[1L]] <- NA
  R <- exp(-as.matrix(dist(sf::st_coordinates(q)[u, ])) / 120) / 1.2; diag(R) <- 1
  m <- length(u); d <- sum(R) / m
  expect_equal(row(q)$..se_resp_val, sd(q$val[u]) * sqrt(d / m) * sqrt((m - 1) / (m - d)),
               tolerance = 1e-6)
  # One value fewer moves the standard error a little, not by a factor.
  expect_equal(row(q2)$..se_resp_val, row(q)$..se_resp_val, tolerance = 0.1)
  expect_identical(row(q2)$deff_method, row(q)$deff_method)
})

test_that("kriging_adequacy() takes a large nmax and refuses an ID column it would replace", {
  skip_if_not_installed("gstat")
  g <- r4_grid()
  q <- assign_features_to_polygons(r4_pts(), g)
  sac <- structure(360, variogram_model = gstat::vgm(1, "Exp", 120, .2), crs = sf::st_crs(32632))
  k <- suppressWarnings(kriging_adequacy(q, "val", g, sac = sac, nmax = 1e10))
  expect_equal(sf::st_drop_geometry(k),
               sf::st_drop_geometry(suppressWarnings(kriging_adequacy(q, "val", g, sac = sac,
                                                                      nmax = 160))),
               ignore_attr = TRUE)
  q$se <- q$poly_id; g$se <- g$poly_id
  expect_error(kriging_adequacy(q, "val", g, id_col = "se", sac = sac), "se")
  # Rows of the result print as a subset, not as the fitted summary.
  expect_match(capture.output(print(sf::st_drop_geometry(k)[3:16, ]))[1L], "subset")
})
