# tests/testthat/test-review3-A2.R
# ---------------------------------------------------------------------------
# coerce_to_points() takes its points type by type.  From a layer XYZ
# throughout, a POINT kept and the midpoint of a line have a Z, and GEOS's
# point of a polygon, a multipoint or a collection is XY.  The points came
# back in one column that mixed the two, which sf::st_coordinates() and
# sf::st_distance() read in the dimension of the first.
# ---------------------------------------------------------------------------

.r3a2_pg <- function(z = NULL) sf::st_polygon(list(cbind(c(2, 4, 4, 2, 2), c(0, 0, 2, 2, 0), z)))
.r3a2_ln <- function(z = NULL) sf::st_linestring(cbind(c(10, 12), c(0, 0), z))
.r3a2_pt <- function(z = NULL) sf::st_point(c(20, 5, z))
.r3a2_mp <- function(z = NULL) sf::st_multipoint(cbind(c(30, 32), c(1, 1), z))

.r3a2_run <- function(expr) {
  zm <- list()
  value <- withCallingHandlers(expr,
    spatialkit_zm_dropped = function(w) zm[[length(zm) + 1L]] <<- w,
    warning = function(w) invokeRestart("muffleWarning"),
    message = function(m) invokeRestart("muffleMessage"))
  list(value = value, zm = zm)
}
.r3a2_layer <- function(..., crs = 32615)
  sf::st_sf(id = seq_along(list(...)), geometry = sf::st_sfc(..., crs = crs))

test_that("points of a layer XYZ throughout that mixes types come back in XY, with a warning", {
  cases <- list(
    list("auto", list(.r3a2_pt, .r3a2_pg), 1L),
    list("auto", list(.r3a2_pg, .r3a2_pt), 2L),
    list("auto", list(.r3a2_ln, .r3a2_pg), 1L),
    list("auto", list(.r3a2_mp, .r3a2_pt, .r3a2_ln), 2:3),
    list("line_midpoint", list(.r3a2_ln, .r3a2_pg), 1L),
    list("line_midpoint", list(.r3a2_pt, .r3a2_ln), 2L),
    list("point_on_surface", list(.r3a2_ln, .r3a2_pg), 1L),
    list("surface", list(.r3a2_pg, .r3a2_ln), 2L))
  for (crs in c(32615, 4326)) for (k in cases) {
    info <- paste(crs, k[[1L]], length(k[[2L]]))
    lz  <- do.call(.r3a2_layer, c(lapply(k[[2L]], function(f) f(9)), crs = crs))
    lx  <- do.call(.r3a2_layer, c(lapply(k[[2L]], function(f) f()), crs = crs))
    expect_false(.mixes_zm(lz))
    r   <- .r3a2_run(coerce_to_points(lz, k[[1L]]))
    ref <- .r3a2_run(coerce_to_points(lx, k[[1L]]))
    expect_identical(r$value, ref$value, info = info)
    expect_length(r$zm, 1L)
    expect_identical(r$zm[[1L]]$rows, k[[3L]], info = info)
    expect_length(ref$zm, 0L)
  }
  # What a reader of the points gets.
  r <- .r3a2_run(coerce_to_points(.r3a2_layer(.r3a2_pt(9), .r3a2_pg(7))))$value
  expect_equal(unname(sf::st_coordinates(r)), rbind(c(20, 5), c(3, 1)))
  expect_equal(as.numeric(sf::st_distance(r)[1, 2]), sqrt(17^2 + 4^2))
})

test_that("a layer whose points all have a Z keeps it, and an empty row takes their dimension", {
  r <- .r3a2_run(coerce_to_points(.r3a2_layer(.r3a2_pt(9), .r3a2_ln(4))))
  expect_length(r$zm, 0L)
  expect_equal(unname(sf::st_coordinates(r$value)), rbind(c(20, 5, 9), c(11, 0, 4)))
  # An empty line or polygon beside them, and an empty point beside polygons.
  for (m in c("auto", "line_midpoint")) {
    r <- .r3a2_run(coerce_to_points(
      .r3a2_layer(.r3a2_ln(4), sf::st_linestring(matrix(0, 0, 3)), .r3a2_ln(6)), m))
    expect_length(r$zm, 0L)
    expect_identical(.geom_dims(r$value), "XYZ")
    expect_identical(sf::st_is_empty(r$value), c(FALSE, TRUE, FALSE))
    expect_equal(unname(sf::st_coordinates(r$value))[c(1, 3), ], rbind(c(11, 0, 4), c(11, 0, 6)))
  }
  r <- .r3a2_run(coerce_to_points(
    .r3a2_layer(.r3a2_pg(7), sf::st_point(rep(NA_real_, 3)))))
  expect_length(r$zm, 0L)
  expect_identical(.geom_dims(r$value), "XY")
  expect_identical(sf::st_is_empty(r$value), c(FALSE, TRUE))
})

test_that("a function that only reads the points says nothing about their Z", {
  set.seed(1)
  g <- lapply(1:24, function(i) {
    p <- c(5e5, 4e6) + 1000 * c(i %% 5, i %/% 5)
    if (i %% 2) sf::st_point(c(p, 3))
    else sf::st_polygon(list(cbind(p[1] + c(0, 9, 9, 0, 0), p[2] + c(0, 0, 9, 9, 0), 3)))
  })
  d <- sf::st_sf(v = stats::rnorm(24), a = stats::rnorm(24), geometry = sf::st_sfc(g, crs = 32615))
  for (f in list(function(x) prep_model_data(x, "v", "a"),
                 function(x) make_folds(x, k = 3, method = "random_kfold", seed = 1))) {
    r <- .r3a2_run(f(d))
    expect_length(r$zm, 0L)
    expect_identical(r$value, .r3a2_run(f(sf::st_zm(d)))$value)
  }
})

test_that("the way out the page gives for points that carry M beside an empty geometry works", {
  x <- sf::st_sf(geometry = sf::st_sfc(
    sf::st_point(c(5e5, 4e6, 1), dim = "XYM"), sf::st_polygon(dim = "XYM"),
    sf::st_point(c(5.1e5, 4.1e6, 1), dim = "XYM"), crs = 32615))
  for (y in list(sf::st_zm(x), x[c(1, 3), ])) {
    r <- .r3a2_run(coerce_to_points(y))
    expect_length(r$zm, 0L)
    expect_length(unique(.geom_dims(r$value)), 1L)
    at <- which(!sf::st_is_empty(r$value))
    expect_equal(unname(sf::st_coordinates(r$value))[at, 1:2],
                 rbind(c(5e5, 4e6), c(5.1e5, 4.1e6)))
    expect_equal(max(as.numeric(sf::st_distance(r$value)), na.rm = TRUE),
                 sqrt(1e4^2 + 1e5^2))
  }
})
