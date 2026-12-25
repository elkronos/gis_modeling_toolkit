# Distinct whole-number IDs held as doubles that as.character() writes as one
# text (1.6801e15 + 0:5 in R 4.3.3) are separate cells, sites and folds.  Each
# result is compared with the one on the IDs 1:9, which must differ in
# nothing but the ID column.

p1_ids <- 1680100000000000 + 1:9
p1_grid <- function(id) sf::st_sf(poly_id = id, geometry = sf::st_make_grid(
  sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 300, ymax = 300), crs = 32633)),
  n = 3))
p1_points <- function(id, n = 180L) {
  set.seed(1)
  p <- sf::st_as_sf(data.frame(x = runif(n, 0, 300), y = runif(n, 0, 300)),
                    coords = 1:2, crs = 32633)
  k <- as.integer(assign_features_to_polygons(p, p1_grid(1:9))$poly_id)
  p$z <- rnorm(9)[k] + rnorm(n)
  p$w <- rnorm(9)[k] + rnorm(n)
  p$poly_id <- id[k]
  p
}
p1_numbers <- function(s) {
  s <- if (inherits(s, "sf")) sf::st_drop_geometry(s) else s
  as.list(as.data.frame(s))[setdiff(names(s), "poly_id")]
}

test_that("the IDs of these tests are distinct doubles that can print alike", {
  expect_identical(length(unique(p1_ids)), 9L)
  expect_identical(spatialkit:::.id_pos(rev(p1_ids), p1_ids), 9:1)
  expect_identical(length(unique(spatialkit:::.id_key(p1_ids))), 9L)
})

test_that("IDs that print apart keep the text as.character() gives them", {
  for (id in list(c(1e5, 2, NA), 1:3, c("a", "", NA), factor(c("b", "a")), c(0.5, 1e20)))
    expect_identical(spatialkit:::.id_key(id), as.character(id))
})

test_that("summarize_by_cell() keeps 16-digit cells apart under every deff", {
  small <- p1_points(as.numeric(1:9)); big <- p1_points(p1_ids)
  small$z[c(3, 40)] <- NA; big$z[c(3, 40)] <- NA
  sac <- if (requireNamespace("gstat", quietly = TRUE))
    suppressWarnings(estimate_sac_range(small, "z"))
  for (d in c(list(1, 2, "kish"), if (!is.null(sac)) list("variogram"))) {
    run <- function(a, id) suppressWarnings(summarize_by_cell(
      a, response_var = "z", predictor_vars = "w", deff = d,
      sac = if (identical(d, "variogram")) sac, cells_sf = p1_grid(id)))
    s <- run(small, as.numeric(1:9)); b <- run(big, p1_ids)
    expect_identical(b$poly_id, p1_ids)
    # Not identical(): the ICC's sums can run over the cells in another order.
    expect_equal(p1_numbers(b), p1_numbers(s), tolerance = 1e-12)
    expect_equal(attr(b, "deff_applied"), attr(s, "deff_applied"), tolerance = 1e-12)
    expect_equal(attr(b, "icc"), attr(s, "icc"), tolerance = 1e-12)
  }
})

test_that("an ICC is withheld only for a column with a cell of two values", {
  a <- p1_points(p1_ids)[1:9, ]
  a$poly_id <- p1_ids
  expect_no_warning(summarize_by_cell(a, response_var = "z", deff = "kish"),
                    class = "spatialkit_icc_unavailable")
})

test_that("overlapping polygons with 16-digit IDs: the smallest area wins", {
  sq <- function(s) sf::st_polygon(list(rbind(c(0, 0), c(s, 0), c(s, s), c(0, s), c(0, 0))))
  po <- sf::st_sf(poly_id = p1_ids[1:2], geometry = sf::st_sfc(sq(100), sq(50), crs = 32633))
  pt <- sf::st_sf(a = 1, geometry = sf::st_sfc(sf::st_point(c(20, 20)), crs = 32633))
  expect_identical(assign_features_to_polygons(pt, po)$poly_id, p1_ids[2])
})

test_that("leave-location-out holds each 16-digit location out on its own", {
  f <- make_folds(p1_points(p1_ids), k = 9, method = "leave_location_out",
                  group_var = "poly_id", seed = 1)
  g <- make_folds(p1_points(as.numeric(1:9)), k = 9, method = "leave_location_out",
                  group_var = "poly_id", seed = 1)
  expect_identical(f$params$n_groups, 9L)
  expect_identical(f$folds, g$folds)
})

test_that("a vector of 16-digit fold labels gives one fold per label", {
  d <- data.frame(..row_id = 1:18)
  lab <- rep(c(3, 1, 2, 9:4), 2)
  expect_identical(
    spatialkit:::.folds_from_labels(p1_ids[lab], d, "cv_spatial"),
    spatialkit:::.folds_from_labels(as.numeric(lab), d, "cv_spatial"))
  p <- sf::st_as_sf(data.frame(x = 1:18, y = 1:18), coords = 1:2)
  expect_identical(spatialkit:::.fold_labels_for(p1_ids[lab], p), as.integer(lab))
  # Numbers keep their numeric order, and a label of 1e5 its place.
  expect_identical(spatialkit:::.fold_labels_for(rep(c(1e5, 20, 3), 6), p), rep(3:1, 6))
})

test_that("fold row IDs missing from the data are counted one by one", {
  d <- data.frame(..row_id = 1:4)
  f <- list(list(train = 3:4, test = c(1, p1_ids[1:3])),
            list(train = 1:2, test = c(3, 4)))
  r <- suppressWarnings(spatialkit:::.remap_folds(f, 1:4))
  expect_identical(attr(r, "n_unknown_ids"), 3L)
})

test_that("16-digit fold labels reach area_of_applicability() and kriging_adequacy()", {
  set.seed(1)
  n <- 198L
  p <- sf::st_as_sf(data.frame(x = runif(n, 0, 300), y = runif(n, 0, 300), e = rnorm(n)),
                    coords = 1:2, crs = 32633)
  p$z <- p$e + rnorm(n)
  label <- rep(1:9, 22)
  if (requireNamespace("ranger", quietly = TRUE)) {
    fit <- fit_rf_model(p, "z", "e", num_trees = 20)
    aoa <- function(f) suppressWarnings(area_of_applicability(p, model = fit, folds = f))
    expect_identical(aoa(p1_ids[label])$params$n_folds, 9L)
    expect_equal(aoa(p1_ids[label])$threshold, aoa(label)$threshold)
  }
  skip_if_not_installed("gstat")
  s <- assign_features_to_polygons(p, p1_grid(1:9))
  adequacy <- function(f) as.data.frame(suppressWarnings(kriging_adequacy(s, "z", p1_grid(1:9), folds = f)))
  expect_equal(adequacy(p1_ids[label]), adequacy(label))
})
