# tests/testthat/test-review3-H2-datum.R
# ---------------------------------------------------------------------------
# The provenance check of folds compared locations in EPSG:4326 alone.  PROJ's
# routes there from two datums need not agree (GDA94 gets a null shift, GDA2020
# a real one), so the layer the folds were built on, moved to a CRS on another
# datum, was refused as "built from different data".
# ---------------------------------------------------------------------------

h2d_points <- function(seed = 1, n = 80) {
  set.seed(seed)
  sf::st_as_sf(data.frame(x = 5e5 + runif(n, 0, 1000), y = 5.8e6 + runif(n, 0, 1000)),
               coords = c("x", "y"), crs = 28355)
}
h2d_folds <- function(x) make_folds(x, k = 5, method = "random_kfold", seed = 1)
h2d_check <- function(f, x) {
  if (!("..row_id" %in% names(x))) x$..row_id <- seq_len(nrow(x))
  .check_fold_probe(f, x, "cv_probe")
}

test_that("folds are accepted on their own layer moved to a CRS on another datum", {
  pts <- h2d_points()
  # GDA94 projected and in degrees, GDA2020 the same, AGD66.
  layers <- lapply(c(28355, 4283, 7855, 7844, 20255), function(e) sf::st_transform(pts, e))
  for (a in layers) {
    f <- h2d_folds(a)
    for (b in layers) {
      there <- sf::st_transform(a, sf::st_crs(b))
      expect_silent(h2d_check(f, there))
      expect_silent(suppressMessages(fold_separation(f, there)))
    }
  }
})

test_that("a move that does not come back to the same place is followed forwards", {
  # From EPSG:3577 (GDA94) to EPSG:20255 (AGD66) and back, PROJ takes another
  # shift at some places and misses by 0.3 m.
  set.seed(8)
  g <- sf::st_as_sf(data.frame(x = runif(50, 145, 149), y = runif(50, -37, -33)),
                    coords = c("x", "y"), crs = 4326)
  a <- sf::st_transform(g, 3577)
  b <- sf::st_transform(a, 20255)
  expect_silent(h2d_check(h2d_folds(a), b))
  expect_silent(h2d_check(h2d_folds(b), sf::st_transform(b, 3577)))
  expect_error(h2d_check(h2d_folds(a), b[50:1, ]), "built from different data -- 50 of 50")
})

test_that("folds of another layer are still refused across datums", {
  pts <- h2d_points()
  f <- h2d_folds(pts)
  for (e in c(4283, 7855, 7844, 20255)) {
    resorted <- sf::st_transform(pts[order(sf::st_coordinates(pts)[, 1]), ], e)
    expect_error(h2d_check(f, resorted), "built from different data")
    expect_error(h2d_check(f, sf::st_transform(h2d_points(2), e)),
                 "built from different data -- 64 of 64 checked row IDs sit at a different location")
    # One row moved by a metre: that one alone is counted.
    one <- pts
    sf::st_geometry(one)[1] <- sf::st_geometry(one)[1] + c(1, 0)
    expect_error(h2d_check(f, sf::st_transform(one, e)),
                 "built from different data -- 1 of 64")
  }
  # Another layer, two metres away, in the CRS of the folds.
  off <- sf::st_set_crs(sf::st_set_geometry(pts, sf::st_geometry(pts) + c(2, 0)), 28355)
  expect_error(h2d_check(f, off), "built from different data -- 64 of 64")
})

test_that("folds saved without the CRS of their layer are compared in the one they were built in", {
  pts <- h2d_points()
  f <- make_folds(pts, k = 5, method = "block_kfold", block_size = 300, seed = 1)
  expect_identical(f$params$row_probe$crs, sf::st_crs(pts)$wkt)
  f$params$row_probe$crs <- NULL
  expect_silent(h2d_check(f, sf::st_transform(pts, 7855)))
  expect_error(h2d_check(f, sf::st_transform(pts[80:1, ], 7855)), "built from different data")
  # With no CRS to go back to, the first comparison stands.
  f$params$crs <- NULL
  expect_error(h2d_check(f, sf::st_transform(pts, 7855)), "built from different data")
})

test_that("a polygon layer moved to another datum is its own layer", {
  poly <- sf::st_sf(geometry = sf::st_make_grid(
    sf::st_as_sfc(sf::st_bbox(c(xmin = 5e5, ymin = 5.8e6, xmax = 5.05e5, ymax = 5.805e6),
                              crs = sf::st_crs(28355))), n = 6))
  f <- suppressWarnings(h2d_folds(poly))
  expect_silent(h2d_check(f, sf::st_transform(poly, 7844)))
  expect_error(h2d_check(f, sf::st_transform(poly[36:1, ], 7844)), "built from different data")
})

test_that("longitudes 180 and -180 are the same place", {
  a <- sf::st_as_sf(data.frame(x = c(-180, 180, 179, -179, 178, -178), y = 1:6),
                    coords = c("x", "y"), crs = 4326)
  f <- suppressWarnings(h2d_folds(a[c(1:6, 3:6), ]))
  b <- a[c(1:6, 3:6), ]
  sf::st_geometry(b)[1:2] <- sf::st_sfc(sf::st_point(c(180, 1)), sf::st_point(c(-180, 2)),
                                        crs = 4326)
  expect_silent(h2d_check(f, b))
  sf::st_geometry(b)[1] <- sf::st_sfc(sf::st_point(c(0, 1)), crs = 4326)
  expect_error(h2d_check(f, b), "1 of 10")
})
