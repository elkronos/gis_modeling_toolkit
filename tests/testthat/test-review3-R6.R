# Rows without a location on a layer covering the globe.  Distances there are
# taken along great circles, and .sphere_xyz() indexed an assignment with the
# NA longitudes of such rows, which R refuses once there are two of them.

globe_layer <- function(bad = integer(), lon = c(-180, 180)) {
  set.seed(1)
  n <- 120L
  x <- sf::st_as_sf(data.frame(x = stats::runif(n, lon[1L], lon[2L]),
                               y = asin(stats::runif(n, -1, 1)) * 180 / pi),
                    coords = c("x", "y"), crs = 4326)
  for (i in bad) sf::st_geometry(x)[i] <- sf::st_point()
  x
}
quiet <- function(e) suppressWarnings(suppressMessages(e))

splits <- function(rows, fold) {
  lapply(1:5, function(k) list(train = rows[fold[rows] != k], test = rows[fold[rows] == k]))
}

test_that("fold_separation() skips the unlocated rows of a global layer", {
  bad  <- c(3L, 9L, 20L)
  fold <- rep(1:5, length.out = 120L)
  for (lon in list(c(-180, 180), c(0, 360))) for (k in 1:3) {
    gone <- bad[seq_len(k)]
    # The same folds without those rows, over the complete layer.
    want <- quiet(fold_separation(splits(setdiff(1:120, gone), fold), globe_layer(lon = lon)))
    got  <- quiet(fold_separation(splits(1:120, fold), globe_layer(gone, lon)))
    expect_true(all(is.finite(want$min_dist)))
    expect_equal(got$min_dist, want$min_dist)
  }
})

test_that("folds built on distances over the globe can be measured with rows unlocated", {
  x <- globe_layer(c(3L, 9L))
  f <- quiet(make_folds(x, method = "buffered_loo", buffer = 7e5, seed = 1))
  s <- quiet(fold_separation(f, x))
  expect_true(any(is.finite(s$min_dist)))
  expect_gte(min(s$min_dist, na.rm = TRUE), 7e5 * (1 - 1e-9))
})
