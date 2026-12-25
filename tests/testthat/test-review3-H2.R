# tests/testthat/test-review3-H2.R
# ---------------------------------------------------------------------------
# plot_folds() numbered the rows of a layer without `..row_id` by position and
# never read the provenance make_folds() records, so a re-sorted layer, or an
# unrelated one of the same size, was drawn in the wrong folds with nothing
# said, where fold_separation() and the cv_*() functions refuse it.
# ---------------------------------------------------------------------------

skip_if_not_installed("ggplot2")

h2_points <- function(n = 80, seed = 1) {
  set.seed(seed)
  sf::st_as_sf(data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000)),
               coords = c("x", "y"), crs = 32632)
}
h2_folds <- function(x, ...)
  make_folds(x, k = 5, method = "block_kfold", block_size = 300, seed = 1, ...)
# The layer of points as drawn (the last layer), and the fold of each row ID.
h2_drawn <- function(p) {
  expect_no_error(ggplot2::ggplot_build(p))
  p$layers[[length(p$layers)]]$data
}
h2_fold_of <- function(f, id) f$assignment$fold[match(id, f$assignment$row_id)]
expect_right_folds <- function(p, f, ids) {
  d <- h2_drawn(p)
  expect_identical(as.character(d$..row_id), as.character(ids))
  expect_identical(as.character(d$.fold), as.character(h2_fold_of(f, ids)))
}

test_that("plot_folds() refuses a re-sorted or unrelated layer, as fold_separation() does", {
  pts <- h2_points()
  f <- h2_folds(pts)
  resorted <- pts[order(sf::st_coordinates(pts)[, 1]), ]
  for (bad in list(resorted, h2_points(seed = 2), sf::st_transform(resorted, 4326))) {
    expect_error(fold_separation(f, bad), "built from different data")
    expect_error(plot_folds(f, bad),
                 "plot_folds\\(\\): the supplied `folds` were built from different data")
  }
  # `..row_id` that names other features is no better than none.
  other <- h2_points(seed = 2); other$..row_id <- 1:80
  expect_error(plot_folds(f, other), "built from different data")
  # Rows dropped without `..row_id`: every later one takes its neighbour's fold.
  expect_error(plot_folds(f, pts[-2, ]), "built from different data")
})

test_that("plot_folds() draws the layer the folds came from, in any order or CRS its IDs allow", {
  pts <- h2_points()
  f <- h2_folds(pts)
  expect_right_folds(plot_folds(f, pts), f, 1:80)
  expect_right_folds(plot_folds(f, sf::st_transform(pts, 4326)), f, 1:80)
  expect_right_folds(plot_folds(f, sf::st_transform(pts, 3857)), f, 1:80)
  id <- pts; id$..row_id <- 1:80
  o <- order(sf::st_coordinates(pts)[, 1])
  expect_right_folds(plot_folds(f, id[o, ]), f, o)
  expect_right_folds(plot_folds(f, id[c(70, 3, 41), ]), f, c(70, 3, 41))
  # The caller's own IDs, not numbers.
  named <- pts; named$..row_id <- paste0("p", 1:80)
  fn <- h2_folds(named)
  expect_right_folds(plot_folds(fn, named[o, ]), fn, paste0("p", o))
})

test_that("plot_folds() draws the layer moved to a CRS on another datum", {
  # GDA94 to GDA2020 and AGD66: 1.3e-5 degrees and more apart in EPSG:4326.
  pts <- h2_points()
  pts <- sf::st_as_sf(as.data.frame(sf::st_coordinates(pts) + rep(c(0, 8e5), each = 80)),
                      coords = c("X", "Y"), crs = 28355)
  f <- h2_folds(pts)
  id <- pts; id$..row_id <- 1:80
  for (e in c(4283, 7855, 7844, 20255)) {
    expect_right_folds(plot_folds(f, sf::st_transform(pts, e)), f, 1:80)
    expect_right_folds(plot_folds(f, sf::st_transform(id[80:1, ], e)), f, 80:1)
    expect_error(plot_folds(f, sf::st_transform(pts[80:1, ], e)), "built from different data")
  }
})

test_that("plot_folds() draws a subset with ..row_id that holds none of the probed rows", {
  # make_folds() records the location of 64 rows at most; a subset of the
  # others leaves nothing to compare, which is not evidence of other data.
  pts <- h2_points(n = 200); pts$..row_id <- 1:200
  f <- h2_folds(pts)
  rest <- setdiff(1:200, f$params$row_probe$row_id)
  expect_gt(length(rest), 100L)
  expect_right_folds(plot_folds(f, pts[rest, ]), f, rest)
})

test_that("plot_folds() draws layers whose locations cannot be compared with the folds'", {
  # L-shaped polygons: the centroid is not the point coerce_to_points() gives.
  L <- function(x, y) sf::st_polygon(list(cbind(x + c(0, 90, 90, 10, 10, 0, 0),
                                                y + c(0, 0, 10, 10, 90, 90, 0))))
  g <- expand.grid(i = 0:7, j = 0:7)
  poly <- sf::st_sf(id = 1:64, geometry = sf::st_sfc(
    Map(L, 5e5 + 100 * g$i, 5e6 + 100 * g$j), crs = 32632))
  as_pts <- coerce_to_points(poly)
  fp <- suppressWarnings(h2_folds(poly))
  expect_right_folds(plot_folds(fp, poly), fp, 1:64)
  expect_right_folds(plot_folds(fp, as_pts), fp, 1:64)
  fq <- suppressWarnings(h2_folds(as_pts))
  expect_right_folds(plot_folds(fq, poly), fq, 1:64)

  # Folds from before the probe was recorded.
  pts <- h2_points()
  f <- h2_folds(pts)
  old <- f; old$params$row_probe <- NULL
  expect_right_folds(plot_folds(old, pts), f, 1:80)
  # One side without a CRS.
  expect_right_folds(suppressWarnings(plot_folds(f, sf::st_set_crs(pts, NA))), f, 1:80)
})
