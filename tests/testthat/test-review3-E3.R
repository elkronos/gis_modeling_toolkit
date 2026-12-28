# On a lon/lat layer covering the globe the folds measured their distances in
# EPSG:3857: with a buffer of 1000 km, points 400 km away stayed in training,
# and only a log line said that the projection was the global one.  What is
# still measured there warns; buffered_loo, nndm, knndm and fold_separation()
# are measured along great circles (test-review3-E6.R) and do not.

.e3_pts <- function(lon, lat) {
  d <- sf::st_as_sf(data.frame(lon = lon, lat = lat, a = seq_along(lon) %% 7),
                    coords = c("lon", "lat"), crs = 4326)
  d$z <- d$a + sin(seq_along(lon))
  d
}
.e3 <- local({
  set.seed(3); n <- 80
  list(globe  = .e3_pts(runif(n, -180, 180), runif(n, -50, 70)),
       region = .e3_pts(runif(n, 5, 9), runif(n, 45, 49)),
       over180 = .e3_pts(((runif(n, 170, 190) + 180) %% 360) - 180, runif(n, -20, -10)),
       polar  = .e3_pts(runif(n, -180, 180), runif(n, -89, -65)))
})
.e3_said <- function(expr) {
  w <- character(0)
  withCallingHandlers(expr,
    warning = function(c) {
      if (inherits(c, "spatialkit_global_distances")) w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage"))
  w
}

test_that("make_folds() warns once when folds rest on a distance on a global layer", {
  g <- .e3$globe
  at <- .e3$globe[1:20, ]
  expect_length(.e3_said(make_folds(g, method = "buffered_loo", buffer = 1e6)), 0L)
  expect_length(.e3_said(make_folds(g, method = "nndm", prediction_points = at)), 0L)
  expect_length(.e3_said(make_folds(g, k = 4, method = "knndm", prediction_points = at)), 0L)
  for (said in list(
    .e3_said(make_folds(g, k = 4, method = "block_kfold", block_size = 5e6)),
    .e3_said(make_folds(g, k = 4, method = "block_kfold", auto_range = TRUE,
                        response_var = "z")))) {
    expect_length(said, 1L)
    expect_match(said, "^make_folds\\(\\).*EPSG:3857.*not true metres")
  }
  # A layer without a CRS that is taken for lon/lat is projected alike.
  expect_length(.e3_said(make_folds(sf::st_set_crs(g, NA), k = 4, method = "block_kfold",
                                    block_size = 5e6)), 1L)
})

test_that("folds that rest on no distance do not warn", {
  g <- .e3$globe; g$site <- rep(1:20, 4)
  expect_length(.e3_said(make_folds(g, k = 4)), 0L)
  expect_length(.e3_said(make_folds(g, k = 4, method = "block_kfold")), 0L)
  expect_length(.e3_said(make_folds(g, k = 4, method = "leave_location_out",
                                    group_var = "site")), 0L)
})

test_that("a layer with a projection of its own does not warn", {
  for (d in .e3[c("region", "over180", "polar")])
    expect_length(.e3_said(make_folds(d, method = "buffered_loo", buffer = 1e5)), 0L)
  # Nor does a layer the caller projected.
  expect_length(.e3_said(make_folds(sf::st_transform(.e3$globe, 3857),
                                    method = "buffered_loo", buffer = 1e6)), 0L)
})

test_that("the functions that build the blocks or measure distances say it too, once", {
  fit <- function(tr) lm_spatial_fit(tr, "z", "a")
  g <- .e3$globe
  said <- .e3_said(cv_spatial(g, "z", "a", fit_fn = fit, k = 3, block_size = 5e6))
  expect_length(said, 1L)
  expect_match(said, "^cv_spatial\\(\\).*`block_size` is read on them")
  expect_length(.e3_said(cv_spatial(g, "z", "a", fit_fn = fit, k = 3)), 0L)
  expect_length(.e3_said(cv_block_size_sweep(
    g, "z", "a", fit_fn = fit, k = 3, block_sizes = c(4e6, 5e6), sac = 1e6,
    include_random = FALSE, quiet = TRUE)), 1L)
  expect_length(.e3_said(fold_separation(make_folds(g, k = 4), g)), 0L)
  expect_length(.e3_said(fold_separation(make_folds(.e3$region, k = 4), .e3$region)), 0L)
  skip_if_not_installed("mgcv")
  expect_length(.e3_said(compare_models_cv(g, "z", "a", models = "GAM", k = 3,
                                           block_size = 5e6, quiet = TRUE)), 1L)
  expect_length(.e3_said(model_outcomes(g, "z", "a", model = "GAM", k = 3, fit = FALSE,
                                        block_size = 5e6, quiet = TRUE)), 1L)
  # EPSG:3857 taken from a projected boundary is the caller's choice.
  b <- sf::st_as_sfc(sf::st_bbox(sf::st_transform(g, 3857)))
  expect_length(.e3_said(cv_spatial(g, "z", "a", fit_fn = fit, k = 3,
                                    block_size = 5e6, boundary = b)), 0L)
})

test_that("estimate_sac_range() says it", {
  skip_if_not_installed("gstat")
  expect_length(.e3_said(estimate_sac_range(.e3$globe, "z")), 1L)
  expect_length(.e3_said(estimate_sac_range(.e3$region, "z")), 0L)
})

test_that("a regional layer measured in Web Mercator by request is not called global", {
  r <- .e3$region
  wm <- sf::st_transform(r, 3857)
  # The range says which CRS to measure in, passed or carried by the folds.
  sac <- structure(1e5, crs = sf::st_crs(3857))
  f <- make_folds(r, k = 4)
  expect_length(.e3_said(fs <- fold_separation(f, r, sac = sac)), 0L)
  expect_s3_class(fs, "fold_separation")
  f$params$sac_range <- sac
  expect_length(.e3_said(fold_separation(f, r)), 0L)
  for (d in .e3[c("over180", "polar")])
    expect_length(.e3_said(fold_separation(make_folds(d, k = 4), d, sac = sac)), 0L)
  # Coordinates without a CRS that are not degrees have no extent on the Earth.
  expect_length(.e3_said(fold_separation(make_folds(wm, k = 4),
                                         sf::st_set_crs(wm, NA), sac = sac)), 0L)
  # A range in EPSG:3857 has the distances of a global layer read there too.
  g <- .e3$globe
  said <- .e3_said(fold_separation(make_folds(g, k = 4), g, sac = sac))
  expect_length(said, 1L)
  expect_match(said, "no local projection fits the extent of this lon/lat layer")
})

test_that("a global lon/lat boundary around regional data is named as the cause", {
  fit <- function(tr) lm_spatial_fit(tr, "z", "a")
  world <- sf::st_as_sfc(paste0("POLYGON((-170 -60,-60 -60,60 -60,170 -60,170 75,",
                                "60 75,-60 75,-170 75,-170 -60))"), crs = 4326)
  r <- .e3$region
  said <- .e3_said(cv_spatial(r, "z", "a", fit_fn = fit, k = 3, block_size = 1e5,
                              boundary = world))
  expect_length(said, 1L)
  expect_match(said, "take their projection from `boundary`.*Crop `boundary`")
  expect_no_match(said, "this lon/lat layer|Split the layer")
  # A boundary around the data has a projection of its own.
  near <- sf::st_as_sfc(sf::st_bbox(r))
  expect_length(.e3_said(cv_spatial(r, "z", "a", fit_fn = fit, k = 3,
                                    block_size = 1e5, boundary = near)), 0L)
  # make_folds() keeps the data's projection and brings the boundary to it.
  expect_length(.e3_said(make_folds(r, k = 3, method = "block_kfold",
                                    block_size = 1e5, boundary = world)), 0L)
  # Global data in a global boundary: the layer is the cause.
  said <- .e3_said(cv_spatial(.e3$globe, "z", "a", fit_fn = fit, k = 3,
                              block_size = 5e6, boundary = world))
  expect_length(said, 1L)
  expect_match(said, "extent of this lon/lat layer.*Split the layer and `boundary`")
})
