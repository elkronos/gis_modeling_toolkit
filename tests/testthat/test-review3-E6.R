# On a lon/lat layer covering the globe buffered_loo, nndm, knndm and
# fold_separation() measured distances in Web Mercator: with a buffer of
# 1000 km, 104 of 300 folds kept training points nearer than it.  They are
# great-circle metres now.  The oracle is sf::st_distance() in EPSG:4326.

.e6_sf <- function(lon, lat, crs = 4326)
  sf::st_as_sf(data.frame(lon = lon, lat = lat), coords = c("lon", "lat"), crs = crs)
.e6_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
.e6_D <- function(a, b = a) {
  old <- suppressMessages(sf::sf_use_s2(TRUE))
  on.exit(suppressMessages(sf::sf_use_s2(old)))
  unname(matrix(as.numeric(sf::st_distance(a, b)), nrow(a)))
}
# Points around the globe, with some on both sides of longitude 180, near and
# on the poles, one location written as 180 and as -180, and two repeats.
.e6 <- local({
  set.seed(3); n <- 90
  lon <- c(runif(n, -180, 180), 179.9, -179.9, 180, -180, 10, 190 - 360, 0, 120, -60, 0)
  lat <- c(asin(runif(n, -0.9, 0.95)) * 180 / pi, 60, 60.1, -20, -20, 89.5, 89.6, 90, 90, -89.9, -90)
  s <- .e6_sf(c(lon, lon[1:2]), c(lat, lat[1:2]))
  # Samples mostly in the north and prediction points everywhere.
  list(s = s, north = .e6_sf(runif(80, -180, 180), c(runif(64, 55, 72), runif(16, -40, 40))),
       p = .e6_sf(runif(150, -180, 180), asin(runif(150, -0.7, 0.7)) * 180 / pi))
})
.e6_held <- function(f, D)
  lapply(f$folds, function(z) apply(D[z$test, z$train, drop = FALSE], 1, min))

test_that("buffered_loo excludes what lies within the buffer along great circles", {
  s <- .e6$s; D <- .e6_D(s)
  for (buf in c(1, 1e6, 5e6)) {
    f <- .e6_quiet(make_folds(s, method = "buffered_loo", buffer = buf))
    for (i in seq_len(nrow(s)))
      expect_identical(f$folds[[i]]$train, which(D[i, ] > buf))
  }
  expect_identical(f$params$crs, "EPSG:4326")
  # One location: repeats, 180 and -180, and the pole under two longitudes.
  f1 <- .e6_quiet(make_folds(s, method = "buffered_loo", buffer = 1))
  excl <- function(i) setdiff(seq_len(nrow(s)), f1$folds[[i]]$train)
  expect_identical(excl(1L), c(1L, 101L))
  expect_identical(excl(93L), c(93L, 94L))
  expect_identical(excl(97L), c(97L, 98L))
  # A subset of the held-out points gets the folds the full design has.
  m <- .e6_quiet(make_folds(s, method = "buffered_loo", buffer = 5e6, max_test = 9, seed = 1))
  at <- vapply(m$folds, `[[`, 1L, "test")
  expect_identical(m$folds, f$folds[at])
  expect_error(.e6_quiet(make_folds(s, method = "buffered_loo", buffer = 3e7)),
               "spans the data")
})

test_that("nndm matches great-circle distances on a global layer", {
  s <- .e6$north; p <- .e6$p; D <- .e6_D(s); n <- nrow(s)
  f <- .e6_quiet(make_folds(s, method = "nndm", prediction_points = p))
  expect_equal(f$params$target_distances, apply(.e6_D(p, s), 1, min), tolerance = 1e-9)
  held <- unlist(.e6_held(f, D))
  expect_equal(f$params$realised_distances, held, tolerance = 1e-9)
  # The points left out are the nearest ones.
  for (i in seq_len(n)) {
    out <- setdiff(seq_len(n), c(i, f$folds[[i]]$train))
    if (length(out)) expect_lt(max(D[i, out]), held[i])
  }
  tg <- apply(.e6_D(p, s), 1, min)
  at <- sort(c(held, tg))
  expect_lt(max(ecdf(held)(at) - ecdf(tg)(at)), 1.5 / n)
  # Turning the globe under the layer moves no distance.  (Mutual nearest
  # neighbours tie, and the tie goes by longitude, so nndm's folds can differ.)
  turn <- function(x) {
    xy <- sf::st_coordinates(x); .e6_sf((xy[, 1] + 100 + 180) %% 360 - 180, xy[, 2])
  }
  f2 <- .e6_quiet(make_folds(turn(s), method = "nndm", prediction_points = turn(p)))
  expect_equal(f2$params[c("target_distances", "wasserstein_loo")],
               f$params[c("target_distances", "wasserstein_loo")], tolerance = 1e-9)
  b <- lapply(list(s, turn(s)), function(x)
    .e6_quiet(make_folds(x, method = "buffered_loo", buffer = 3e6))$folds)
  expect_identical(b[[1]], b[[2]])
})

test_that("knndm scores and clusters on the sphere", {
  s <- .e6$north; p <- .e6$p; D <- .e6_D(s)
  f <- .e6_quiet(make_folds(s, k = 4, method = "knndm", prediction_points = p, seed = 1))
  held <- .e6_held(f, D)
  expect_equal(f$params$realised_distances[unlist(lapply(f$folds, `[[`, "test"))],
               unlist(held), tolerance = 1e-9)
  expect_equal(f$params$target_distances, apply(.e6_D(p, s), 1, min), tolerance = 1e-9)
  # Two regions, one of them across longitude 180, are the two folds.
  set.seed(1)
  two <- .e6_sf(c(((runif(30, 175, 185) + 180) %% 360) - 180, runif(30, -5, 5)),
                c(runif(30, -5, 5), runif(30, -5, 5)))
  far <- .e6_sf(c(90, 85, 95, -90, -85, -95), c(0, 3, -3, 0, 3, -3))
  g <- .e6_quiet(make_folds(rbind(two, .e6_sf(c(90, -90), c(-50, 50))), k = 2,
                            method = "knndm", prediction_points = far, seed = 1))
  expect_length(unique(g$assignment$fold[1:30]), 1L)
  # Past the size Ward's method takes whole, k-means comes first.
  xyz <- .measure_xy(s)
  gt <- .nn_dist_to(p, s)
  r <- withr::with_seed(1, .knndm_folds(xyz, gt, 4L, ward_max = 30L))
  expect_identical(r$clustering, "kmeans+ward")
  expect_equal(r$realised, vapply(seq_len(nrow(s)), function(i)
    min(D[i, r$fold != r$fold[i]]), 0), tolerance = 1e-9)
})

test_that("fold_separation() agrees with the folds on a global layer", {
  s <- .e6$north; p <- .e6$p; D <- .e6_D(s)
  said <- character(0)
  watch <- function(expr) withCallingHandlers(expr,
    spatialkit_global_distances = function(w) said <<- c(said, conditionMessage(w)))
  f <- suppressMessages(watch(make_folds(s, k = 5, seed = 1)))
  sep <- suppressMessages(watch(fold_separation(f, s, sac = 2e6, prediction_points = p)))
  held <- .e6_held(f, D)
  expect_equal(sep$min_dist, vapply(held, min, 0), tolerance = 1e-9)
  expect_equal(sep$median_dist, vapply(held, median, 0), tolerance = 1e-9)
  Dp <- .e6_D(p, s)
  expect_equal(sep$target_median_dist, vapply(f$folds, function(z)
    median(apply(Dp[, z$train], 1, min)), 0), tolerance = 1e-9)
  expect_identical(attr(sep, "crs"), "EPSG:4326")
  expect_output(print(sep), "in metres, like the distances")
  b <- suppressMessages(watch(make_folds(s, method = "buffered_loo", buffer = 1e6)))
  bs <- suppressMessages(watch(fold_separation(b, s)))
  expect_gt(min(bs$min_dist), 1e6)
  expect_equal(bs$min_dist, unlist(.e6_held(b, D)), tolerance = 1e-9)
  # NNDM folds carry a target in the same distances.
  nn <- .e6_quiet(make_folds(s, method = "nndm", prediction_points = p))
  ns <- suppressMessages(watch(fold_separation(nn, s)))
  expect_equal(attr(ns, "target")$target_mean, mean(apply(Dp, 1, min)), tolerance = 1e-9)
  expect_length(said, 0L)
  # A range that is a length in Web Mercator is still compared there.
  expect_warning(ms <- suppressMessages(
    fold_separation(f, s, sac = structure(2e6, crs = sf::st_crs(3857)))),
    class = "spatialkit_global_distances")
  expect_identical(attr(ms, "crs"), "EPSG:3857")
})

test_that("what is said of folds on a global layer gives their lengths in metres", {
  s <- .e6$north; p <- .e6$p
  b <- .e6_quiet(make_folds(s, method = "buffered_loo", buffer = 1e6))
  # Points 40 degrees apart: a buffer of 10 excludes none.
  apart <- .e6_sf(seq(-160, 160, by = 40), rep(c(-30, 0, 30), 3))
  w <- expect_warning(suppressMessages(
    make_folds(apart, method = "buffered_loo", buffer = 10)), "excludes no neighbour")
  expect_match(conditionMessage(w), "`buffer` is in great-circle metres")
  expect_no_match(conditionMessage(w), "EPSG:4326", fixed = TRUE)
  skip_if_not_installed("ggplot2")
  sub <- function(f, x = s) .e6_quiet(plot_folds(f, x))$labels$subtitle
  expect_identical(sub(b), "Leave-one-out with a 1,000,000 m buffer")
  expect_identical(sub(b, sf::st_transform(s, "+proj=eqearth +datum=WGS84")), sub(b))
  nn <- .e6_quiet(make_folds(s, method = "nndm", prediction_points = p))
  expect_match(sub(nn), "^Distance-matched exclusion, median [0-9,.]+ m$")
  for (f in list(.e6_quiet(make_folds(s, k = 4, method = "knndm", prediction_points = p, seed = 1)),
                 .e6_quiet(make_folds(s, k = 4, method = "block_kfold", block_size = 3e6, seed = 1))))
    expect_no_match(sub(f), "degrees")
})

test_that("the form the global layer comes in does not change its folds", {
  s <- .e6$s; p <- .e6$p
  xy <- sf::st_coordinates(s)
  ref  <- .e6_quiet(make_folds(s, method = "buffered_loo", buffer = 2e6))
  refn <- .e6_quiet(make_folds(s, method = "nndm", prediction_points = p))
  for (x in list(sf::st_set_crs(s, NA), .e6_sf(xy[, 1] %% 360, xy[, 2])))
    expect_identical(.e6_quiet(make_folds(x, method = "buffered_loo", buffer = 2e6))$folds,
                     ref$folds)
  # Prediction points in a projected CRS, without one, and as cells.
  for (q in list(sf::st_transform(p, "+proj=eqearth +datum=WGS84"), sf::st_set_crs(p, NA)))
    expect_equal(.e6_quiet(make_folds(s, method = "nndm", prediction_points = q))$params$target_distances,
                 refn$params$target_distances, tolerance = 1e-6)
  cells <- sf::st_as_sf(sf::st_make_grid(p, n = c(6, 4)))
  tc <- .e6_quiet(make_folds(s, method = "nndm", prediction_points = cells))$params
  expect_identical(tc$n_prediction_points, 24L)
  # Not s2's switch either.
  old <- suppressMessages(sf::sf_use_s2(FALSE))
  off <- tryCatch(.e6_quiet(make_folds(s, method = "nndm", prediction_points = p)),
                  finally = suppressMessages(sf::sf_use_s2(old)))
  expect_identical(off$folds, refn$folds)
})

test_that("a global layer whose CRS is EPSG:4326 by another name is measured alike", {
  s <- .e6$north; p <- .e6$p
  # sf calls these CRS equal to EPSG:4326, and the folds kept their names, so
  # fold_separation() did not compare the target of folds built under one.
  other <- list(sf::st_crs("OGC:CRS84"), sf::st_crs("+proj=longlat +datum=WGS84 +no_defs"))
  file_crs <- sf::st_crs(4326); file_crs$input <- "WGS 84"
  other <- c(other, list(file_crs))
  for (m in c("nndm", "knndm", "buffered_loo")) {
    build <- function(x, q) .e6_quiet(switch(m,
      buffered_loo = make_folds(x, method = m, buffer = 2e6),
      make_folds(x, k = 4, method = m, prediction_points = q, seed = 1)))
    ref <- build(s, p)
    sep <- .e6_quiet(fold_separation(ref, s))
    if (m != "buffered_loo") expect_false(is.null(attr(sep, "target")))
    for (cr in other) {
      # The coordinates as they are, under the other name.
      as_other <- function(x) suppressWarnings(sf::st_set_crs(sf::st_set_crs(x, NA), cr))
      s2 <- as_other(s)
      f <- expect_no_warning(suppressMessages(build(s2, as_other(p))))
      expect_identical(f$params$crs, "EPSG:4326")
      expect_identical(f$folds, ref$folds)
      # Either of the two layers with the folds of either.
      expect_equal(.e6_quiet(fold_separation(f, s)), sep)
      expect_equal(.e6_quiet(fold_separation(ref, s2)), sep)
    }
  }
})

test_that("a point at no place on the Earth is still left out", {
  s <- .e6$s; p <- .e6$p
  bad <- suppressWarnings(rbind(s, .e6_sf(20, 95)))
  f <- .e6_quiet(make_folds(bad, method = "buffered_loo", buffer = 2e6))
  expect_identical(f$folds, .e6_quiet(make_folds(s, method = "buffered_loo", buffer = 2e6))$folds)
  q <- suppressWarnings(rbind(p, .e6_sf(20, 95)))
  n1 <- .e6_quiet(make_folds(s, method = "nndm", prediction_points = q))
  expect_identical(n1$params$n_prediction_points, 150L)
  sp <- .e6_quiet(fold_separation(f, bad, prediction_points = q))
  expect_identical(attr(sp, "target")$n_prediction_points, 150L)
  skip_if_not_installed("ggplot2")
  bad$..row_id <- seq_len(nrow(bad))
  expect_warning(suppressMessages(plot_folds(f, bad)), "1 row")
})

test_that("a layer with a projection of its own is measured in it", {
  set.seed(5); n <- 40
  for (d in list(.e6_sf(runif(n, 5, 9), runif(n, 45, 49)),
                 .e6_sf(((runif(n, 170, 190) + 180) %% 360) - 180, runif(n, -20, -10)),
                 .e6_sf(runif(n, -180, 180), runif(n, -89, -65)),
                 sf::st_transform(.e6$s[1:n, ], 3857))) {
    pr <- .e6_quiet(ensure_projected(d))
    f <- .e6_quiet(make_folds(d, method = "buffered_loo", buffer = 1e5))
    D <- unname(as.matrix(dist(sf::st_coordinates(pr))))
    expect_identical(f$params$crs, .fold_crs_key(pr))
    for (i in seq_len(n)) expect_identical(f$folds[[i]]$train, unname(which(D[i, ] > 1e5)))
    expect_equal(.e6_quiet(fold_separation(f, d))$min_dist,
                 vapply(seq_len(n), function(i) min(D[i, D[i, ] > 1e5]), 0))
  }
})
