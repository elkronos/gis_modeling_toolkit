# A very wide lon/lat layer gets a local projection that is off by a third at
# its edges, and buffered_loo, nndm, knndm and fold_separation() measured in
# it: with a buffer of 1000 km a training point 756 km away was kept.  Over
# .WIDE_DISTANCE_ERROR they measure great-circle metres, and up to it they
# measure as before.  The oracle is sf::st_distance() in EPSG:4326.

.r5_sf <- function(lon, lat, crs = 4326)
  sf::st_as_sf(data.frame(lon = (lon + 180) %% 360 - 180, lat = lat),
               coords = c("lon", "lat"), crs = crs)
.r5_box <- function(b, n = 80, seed = 1) {
  set.seed(seed)
  s <- .r5_sf(runif(n, b[1], b[2]), runif(n, b[3], b[4]))
  s[c(seq_len(n), 1:2), ]                             # two repeated locations
}
.r5_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
.r5_D <- function(a, b = a) {
  old <- suppressMessages(sf::sf_use_s2(TRUE))
  on.exit(suppressMessages(sf::sf_use_s2(old)))
  unname(matrix(as.numeric(sf::st_distance(a, b)), nrow(a)))
}
.r5_err <- function(x) {
  ch <- attr(.r5_quiet(ensure_projected(x)), "crs_choice")
  ch$distance_error[ch$chosen]
}
.r5_wide <- list(north = c(-180, 180, 0, 90), south = c(-180, 180, -60, -1),
                 wide = c(-130, 40, -50, 70), atlantic = c(-97, 40, -60, 70),
                 pacific = c(120, 290, -55, 60), asia = c(26, 170, -10, 75))

test_that("a buffer on a very wide layer is kept along great circles", {
  for (nm in names(.r5_wide)) {
    s <- .r5_box(.r5_wide[[nm]]); D <- .r5_D(s)
    expect_gt(.r5_err(s), 0.1)
    f <- expect_no_warning(suppressMessages(
      make_folds(s, method = "buffered_loo", buffer = 1e6)))
    expect_identical(f$params$crs, "EPSG:4326", info = nm)
    for (i in seq_len(nrow(s)))
      expect_identical(f$folds[[i]]$train, which(D[i, ] > 1e6), info = nm)
    # fold_separation() reads the same distances.
    sep <- expect_no_warning(suppressMessages(fold_separation(f, s)))
    expect_equal(sep$min_dist, vapply(f$folds, function(z) min(D[z$test, z$train]), 0),
                 tolerance = 1e-9, info = nm)
    expect_identical(attr(sep, "crs"), "EPSG:4326")
  }
})

test_that("nndm and knndm match great-circle distances on a very wide layer", {
  s <- .r5_box(.r5_wide$north); p <- .r5_box(c(-180, 180, -80, 80), 60, 2)
  D <- .r5_D(s); tg <- apply(.r5_D(p, s), 1, min)
  for (m in c("nndm", "knndm")) {
    f <- .r5_quiet(make_folds(s, k = 4, method = m, prediction_points = p, seed = 1))
    expect_identical(f$params$crs, "EPSG:4326")
    # No prediction point is lost, those near the other pole included.
    expect_equal(f$params$target_distances, tg, tolerance = 1e-9)
    held <- lapply(f$folds, function(z) apply(D[z$test, z$train, drop = FALSE], 1, min))
    # The target the folds carry is compared, and is the one measured here.
    a <- .r5_quiet(fold_separation(f, s))
    expect_equal(a$min_dist, vapply(held, min, 0), tolerance = 1e-9)
    expect_equal(attr(a, "target")$target_mean, mean(tg), tolerance = 1e-9)
    b <- .r5_quiet(fold_separation(f, s, prediction_points = p))
    expect_equal(attr(b, "target")$target_all_mean, mean(tg), tolerance = 1e-9)
  }
  # Prediction points without a CRS in the layer's own projection keep their
  # places: they are read in it.
  local <- sf::st_crs(.r5_quiet(ensure_projected(s)))
  q <- .r5_box(c(-180, 180, 20, 80), 40, 3)
  bare <- sf::st_set_crs(sf::st_transform(q, local), NA)
  want <- apply(.r5_D(q, s), 1, min)
  f <- .r5_quiet(make_folds(s, method = "nndm", prediction_points = bare))
  expect_equal(f$params$target_distances, want, tolerance = 1e-6)
  a <- .r5_quiet(fold_separation(f, s, prediction_points = bare))
  expect_equal(attr(a, "target")$target_all_mean, mean(want), tolerance = 1e-6)
})

test_that("a range measured in the local projection is read in metres", {
  s <- .r5_box(.r5_wide$atlantic); D <- .r5_D(s)
  local <- sf::st_crs(.r5_quiet(ensure_projected(s)))
  rng <- structure(1.5e6, crs = local)
  ref <- .r5_quiet(make_folds(s, method = "buffered_loo", buffer = 1.5e6))
  f <- expect_no_warning(suppressMessages(
    make_folds(s, method = "buffered_loo", buffer = rng)))
  expect_identical(f$folds, ref$folds)
  a <- expect_no_warning(suppressMessages(fold_separation(f, s, sac = rng)))
  b <- .r5_quiet(fold_separation(f, s, sac = 1.5e6))
  expect_equal(a, b)
  expect_gt(min(a$min_dist), 1.5e6)
  km <- structure(1500, crs = sf::st_crs("+proj=laea +lat_0=5 +lon_0=-30 +units=km"))
  expect_equal(.r5_quiet(fold_separation(f, s, sac = km)), b)
  # So is a range from one region on a layer that covers the globe.
  globe <- .r5_box(c(-180, 180, -80, 80))
  r <- .r5_quiet(make_folds(globe, k = 4, seed = 1))
  utm <- structure(1.5e6, crs = sf::st_crs(32632))
  expect_equal(.r5_quiet(fold_separation(r, globe, sac = utm)),
               .r5_quiet(fold_separation(r, globe, sac = 1.5e6)))
  # Blocks keep the projection, with no warning; the range they carry and the
  # distances of their folds are read alike.
  g <- expect_no_warning(suppressMessages(
    make_folds(s, k = 4, method = "block_kfold", block_size = rng, seed = 1)))
  expect_identical(sf::st_crs(g$params$blocks), local)
  expect_identical(g$params$crs, .fold_crs_key(sf::st_transform(s, local)))
  sep <- expect_no_warning(suppressMessages(fold_separation(g, s, sac = rng)))
  expect_equal(sep$min_dist, vapply(g$folds, function(z) min(D[z$test, z$train]), 0),
               tolerance = 1e-9)
  # Lengths in Web Mercator depend on the latitude: said, as on the globe.
  m <- structure(1.5e6, crs = sf::st_crs(3857))
  expect_warning(h <- suppressMessages(make_folds(s, method = "buffered_loo", buffer = m)),
                 "off by more than 10 percent", class = "spatialkit_global_distances")
  expect_identical(h$folds, ref$folds)
  expect_warning(hs <- suppressMessages(fold_separation(ref, s, sac = m)),
                 "off by more than 10 percent", class = "spatialkit_global_distances")
  expect_identical(attr(hs, "crs"), "EPSG:3857")
})

test_that("the form a very wide layer comes in does not change its folds", {
  s <- .r5_box(.r5_wide$pacific); xy <- sf::st_coordinates(s)
  local <- sf::st_crs(.r5_quiet(ensure_projected(s)))
  ref <- .r5_quiet(make_folds(s, method = "buffered_loo", buffer = 2e6))
  east <- sf::st_as_sf(data.frame(x = xy[, 1] %% 360, y = xy[, 2]), coords = 1:2, crs = 4326)
  for (x in list(sf::st_set_crs(s, NA), east)) {
    f <- .r5_quiet(make_folds(x, method = "buffered_loo", buffer = 2e6))
    expect_identical(f$folds, ref$folds)
    expect_equal(.r5_quiet(fold_separation(f, x, sac = structure(2e6, crs = local))),
                 .r5_quiet(fold_separation(ref, s, sac = 2e6)))
  }
  # A latitude beyond 90 is still left out.
  bad <- suppressWarnings(rbind(s, .r5_sf(150, 95)))
  expect_identical(.r5_quiet(make_folds(bad, method = "buffered_loo", buffer = 2e6))$folds,
                   ref$folds)
  # A layer the caller projected is measured in its CRS, with the record of
  # the choice still on it.
  pr <- .r5_quiet(ensure_projected(s))
  f <- .r5_quiet(make_folds(pr, method = "buffered_loo", buffer = 2e6))
  expect_identical(f$params$crs, .fold_crs_key(pr))
  skip_if_not_installed("ggplot2")
  expect_identical(.r5_quiet(plot_folds(ref, s))$labels$subtitle,
                   "Leave-one-out with a 2,000,000 m buffer")
})

test_that("several rows without a location are skipped on great circles", {
  for (b in list(.r5_wide$north, c(-180, 180, -80, 80))) {   # wide, and the globe
    s <- .r5_box(b); D <- .r5_D(s); lost <- c(3, 9, 20, 41)
    # Two empty points and two latitudes beyond 90.
    g <- sf::st_geometry(s)
    g[lost[1:2]] <- sf::st_sfc(sf::st_point(), sf::st_point(), crs = 4326)
    g[lost[3:4]] <- sf::st_geometry(.r5_sf(c(20, -70), c(95, -95)))
    x <- sf::st_set_geometry(s, g)
    kept <- setdiff(seq_len(nrow(s)), lost)
    held <- function(f) vapply(f$folds, function(z)
      min(D[intersect(z$test, kept), intersect(z$train, kept)]), 0)
    for (m in c("buffered_loo", "nndm", "knndm", "random_kfold")) {
      p <- if (m %in% c("nndm", "knndm")) .r5_box(b, 40, 2)
      f <- .r5_quiet(make_folds(x, k = 4, method = m, seed = 1, prediction_points = p,
                                buffer = if (m == "buffered_loo") 7e5))
      sep <- .r5_quiet(fold_separation(f, x))
      expect_equal(sep$min_dist, held(f), tolerance = 1e-9, info = m)
      expect_identical(attr(sep, "crs"), "EPSG:4326")
    }
  }
})

test_that("up to the threshold the local projection is used", {
  expect_identical(.WIDE_DISTANCE_ERROR, 0.10)
  for (b in list(c(-125, -67, 25, 49), c(-18, 51, -35, 37), c(-180, 180, 60, 90),
                 c(170, 190, -20, -10))) {
    s <- .r5_box(b); pr <- .r5_quiet(ensure_projected(s))
    expect_lt(.r5_err(s), 0.1)
    D <- unname(as.matrix(dist(sf::st_coordinates(pr))))
    f <- .r5_quiet(make_folds(s, method = "buffered_loo", buffer = 5e5))
    expect_identical(f$params$crs, .fold_crs_key(pr))
    for (i in seq_len(nrow(s))) expect_identical(f$folds[[i]]$train, unname(which(D[i, ] > 5e5)))
    a <- .r5_quiet(fold_separation(f, s, sac = structure(5e5, crs = sf::st_crs(pr))))
    expect_equal(a, .r5_quiet(fold_separation(f, s, sac = 5e5)))
    expect_identical(attr(a, "crs"), .fold_crs_key(pr))
  }
  # Either side of it, on the error recorded for the layer.
  s <- .r5_box(.r5_wide$north); pr <- .r5_quiet(ensure_projected(s))
  at <- function(e) {
    ch <- attr(pr, "crs_choice"); ch$distance_error[ch$chosen] <- e
    attr(pr, "crs_choice") <- ch; .on_great_circles(s, pr)
  }
  expect_identical(c(at(0.10), at(0.1001), at(NA)), c(FALSE, TRUE, FALSE))
})
