# Whole-number double IDs of 2^53 or more are exact doubles, and distinct ones
# stay distinct once they are text.

test_that("each whole double has a text of its own at any size", {
  txt <- spatialkit:::.id_as_character
  expect_identical(txt(9.1e15 + 2 * (0:2)),
                   c("9100000000000000", "9100000000000002", "9100000000000004"))
  for (b in c(2^53, 9.1e15, 1.2e16, 1.23456789e17, 1e20)) {
    v <- unique(b * (1 + (0:999) * 2 * .Machine$double.eps))
    expect_identical(anyDuplicated(txt(v)), 0L, info = format(b))
    expect_identical(anyDuplicated(txt(-v)), 0L, info = format(b))
  }
  # Below 2^53, and for what is no whole number, nothing moves.
  expect_identical(txt(c(1e5, 2.5, NA, -0, -7, 2^53 - 1, NaN, Inf)),
                   c("100000", "2.5", NA, "0", "-7", "9007199254740991", "NaN", "Inf"))
})

test_that("sites, fold labels and cells with such IDs are not merged", {
  set.seed(1)
  n <- 200
  g <- seq_len(n) %% 10
  d <- sf::st_as_sf(data.frame(z = rnorm(n), x = runif(n) * 1e4, y = runif(n) * 1e4),
                    coords = c("x", "y"), crs = 32616)
  d$site <- 9.1e15 + 2 * g
  f <- make_folds(d, k = 10, method = "leave_location_out", group_var = "site")
  expect_length(f$folds, 10L)
  expect_true(all(vapply(f$folds, function(s) length(unique(g[s$test])), 1L) == 1L))

  d$..row_id <- seq_len(n)
  expect_length(spatialkit:::.folds_from_labels(d$site, d, "cv_rf"), 10L)
  expect_identical(spatialkit:::.fold_labels_for(d$site, d), as.integer(g) + 1L)
})

test_that("kriging_adequacy() and cell_values_at() take cells with such IDs", {
  set.seed(1)
  n <- 200
  d <- sf::st_as_sf(data.frame(z = rnorm(n), x = runif(n) * 1e4, y = runif(n) * 1e4),
                    coords = c("x", "y"), crs = 32616)
  cells <- create_grid_polygons(sf::st_as_sfc(sf::st_bbox(
    c(xmin = 0, ymin = 0, xmax = 1e4, ymax = 1e4), crs = sf::st_crs(32616))),
    target_cells = 10)
  at <- cells
  cells$poly_id <- 9.1e15 + 2 * (seq_len(nrow(cells)) - 1)
  a <- suppressMessages(assign_features_to_polygons(d, cells))
  a1 <- suppressMessages(assign_features_to_polygons(d, at))
  means <- summarize_by_cell(a, "z", cells_sf = cells)
  means1 <- summarize_by_cell(a1, "z", cells_sf = at)
  read <- function(m, pts) {
    r <- suppressMessages(cell_values_at(d, m, pts, "z"))
    sf::st_drop_geometry(r)[setdiff(names(r), c("poly_id", attr(r, "sf_column")))]
  }
  expect_equal(read(means, a), read(means1, a1), ignore_attr = TRUE)

  skip_if_not_installed("gstat")
  ka <- function(a, p) suppressWarnings(suppressMessages(
    kriging_adequacy(a, "z", p, seed = 1)))
  expect_identical(ka(a, cells)$n, ka(a1, at)$n)
})
