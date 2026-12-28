# tests/testthat/test-review3-A3.R
# ---------------------------------------------------------------------------
# Whether a layer without a CRS is in degrees is one decision for the layer.
# coerce_to_points() took it again on the rows of one line type before it
# projected them for their midpoints, so a short line of a planar layer was
# read as degrees when the rows of other types were what showed the layer to
# be planar, and got a point off its middle.
# ---------------------------------------------------------------------------

.r3a3_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
.r3a3_layer <- function(...) sf::st_sf(geometry = sf::st_sfc(...))
.r3a3_at <- function(...) unname(sf::st_coordinates(.r3a3_quiet(coerce_to_points(...))))
.r3a3_ln  <- rbind(c(10, 10), c(20, 60))
.r3a3_far <- rbind(c(1000, 1000), c(1050, 1020))

test_that("a planar layer without a CRS gives planar midpoints whatever its other rows are", {
  ln  <- sf::st_linestring(.r3a3_ln)
  mln <- sf::st_multilinestring(list(.r3a3_ln))
  others <- list(line = sf::st_linestring(.r3a3_far), point = sf::st_point(c(1000, 1000)),
                 multiline = sf::st_multilinestring(list(.r3a3_far)),
                 polygon = sf::st_polygon(list(rbind(.r3a3_far, c(1000, 1020), c(1000, 1000)))))
  for (o in names(others)) {
    l <- .r3a3_layer(ln, others[[o]])
    expect_true(is.na(sf::st_crs(.r3a3_quiet(ensure_projected(l)))))
    expect_equal(.r3a3_at(l)[1, ], c(15, 35), info = o)
    expect_equal(.r3a3_at(.r3a3_layer(mln, others[[o]]))[1, ], c(15, 35), info = o)
    if (o != "multiline")
      expect_equal(.r3a3_at(l, "line_midpoint")[1, ], c(15, 35), info = o)
  }
  # Nothing is read as degrees, so nothing says so.
  expect_no_warning(coerce_to_points(.r3a3_layer(ln, others$point)))
})

test_that("a layer without a CRS read as degrees has its lines read so too", {
  # On its own the line has whole-number ends less than 1.1 units apart, which
  # the test does not take for degrees; beside the point the layer is.
  ln <- sf::st_linestring(rbind(c(10, 60), c(11, 60)))
  pt <- sf::st_point(c(12.3456, 58.1234))
  expect_false(isTRUE(.looks_like_lonlat(.r3a3_layer(ln))$lonlat))
  expect_true(isTRUE(.looks_like_lonlat(.r3a3_layer(ln, pt))$lonlat))
  ref <- .r3a3_at(sf::st_set_crs(.r3a3_layer(ln, pt), 4326))
  expect_warning(r <- suppressMessages(coerce_to_points(.r3a3_layer(ln, pt))),
                 "its lines are read as EPSG:4326", fixed = TRUE)
  expect_true(is.na(sf::st_crs(r)))
  expect_equal(unname(sf::st_coordinates(r)), ref, tolerance = 1e-9)
  # The midpoint on the sphere lies north of the parallel.
  expect_gt(ref[1, 2], 60.0005)
  # Lines the test takes for degrees by themselves are read as they were.
  l <- .r3a3_layer(sf::st_linestring(rbind(c(10.123, 60), c(14.567, 61))), pt)
  expect_equal(.r3a3_at(l), .r3a3_at(sf::st_set_crs(l, 4326)), tolerance = 1e-9)
})

# L-shaped tracks in the corner of a planar site 1 km wide.  Tested alone they
# are taken for degrees.
.r3a3_site <- function() {
  set.seed(3)
  tracks <- lapply(1:12, function(i) {
    a <- runif(1, 0, 20); b <- runif(1, 60, 85); w <- runif(1, 30, 70)
    sf::st_linestring(rbind(c(a, b), c(a + w, b), c(a + w, b - 55)))
  })
  pts <- lapply(1:28, function(i) sf::st_point(runif(2, 0, if (i < 14) 100 else 1000)))
  sf::st_sf(a = rnorm(40), v = rnorm(40), cell_id = rep(1:4, 10),
            geometry = sf::st_sfc(c(tracks, pts)))
}
.r3a3_planar <- function(d) .r3a3_quiet(coerce_to_points(d, tmp_project = FALSE))

test_that("rows of a layer marked as planar are read as planar in every mode", {
  d <- .r3a3_site()
  m <- .r3a3_quiet(ensure_projected(d))
  expect_identical(attr(m, "crs_assumed"), "none")
  expect_true(isTRUE(.looks_like_lonlat(d[1, ])$lonlat))
  want <- unname(sf::st_coordinates(.r3a3_planar(d)))
  expect_equal(.r3a3_at(m[1, ]), want[1, , drop = FALSE])
  expect_equal(.r3a3_at(m[1:12, ], "line_midpoint"), want[1:12, ])
  expect_no_warning(coerce_to_points(m[1, ]))

  # Rows wider than 180 units are not read across longitude 180.
  ring <- rbind(c(-170, 10), c(-170, 30), c(170, 30), c(170, 10), c(-170, 10))
  ends <- rbind(c(-170, 10), c(170, 20))
  w <- .r3a3_layer(sf::st_polygon(list(ring)), sf::st_multipoint(ends),
                   sf::st_linestring(ends), sf::st_multilinestring(list(ends)),
                   sf::st_point(c(1000, 1000)))
  # R drops a layer's attributes with its rows when geometry is its only column.
  w$id <- 1:5
  mw <- .r3a3_quiet(ensure_projected(w))
  for (mode in c("auto", "centroid", "point_on_surface", "bbox_center")) {
    whole <- .r3a3_at(w, mode)
    for (i in 1:4)
      expect_equal(.r3a3_at(mw[i, ], mode), whole[i, , drop = FALSE],
                   info = paste(mode, i))
  }
})

test_that("predict() places a few training lines of a planar layer where the fit did", {
  skip_if_not_installed("GWmodel")
  d   <- .r3a3_site()
  fit <- .r3a3_quiet(fit_gwr_model(d, "v", "a"))
  f   <- as.numeric(fitted(fit))
  p   <- function(i) .r3a3_quiet(as.numeric(predict(fit, newdata = d[i, ])))
  expect_equal(p(1:12), f[1:12], tolerance = 1e-8)
  expect_equal(p(1), f[1], tolerance = 1e-8)
})

test_that("lines measured against a planar layer are read as that layer is", {
  d <- .r3a3_site(); pt <- .r3a3_planar(d); s <- 1:12

  aoa <- function(tr, nw) sf::st_drop_geometry(.r3a3_quiet(
    area_of_applicability(nw, train_sf = tr, predictor_vars = "a", coords = "yes"))$aoa)
  expect_equal(aoa(d, d[s, ]), aoa(pt, pt[s, ]), tolerance = 1e-8)
  added <- .r3a3_quiet(.aoa_add_coords(d[s, ], "`newdata`", beside = d))
  expect_equal(cbind(added$..x, added$..y),
               unname(sf::st_coordinates(pt))[s, ], tolerance = 1e-10)

  cells <- sf::st_sf(cell_id = 1:4, geometry = sf::st_make_grid(
    sf::st_as_sfc(sf::st_bbox(c(xmin = -1, ymin = -1, xmax = 1001, ymax = 1001))), n = 2))
  at <- function(tr, nw) {
    v <- .r3a3_quiet(summarize_by_cell(tr, "v", id_col = "cell_id", cells_sf = cells))
    sf::st_drop_geometry(as.data.frame(
      .r3a3_quiet(cell_values_at(nw, v, tr, "v", id_col = "cell_id"))))
  }
  drop_geom <- function(x) x[!vapply(x, inherits, logical(1), "sfc")]
  expect_equal(drop_geom(at(d, d[s, ])), drop_geom(at(pt, pt[s, ])), tolerance = 1e-8)

  folds <- .r3a3_quiet(make_folds(pt, k = 4, seed = 1))
  sep <- function(tr, nw) .r3a3_quiet(fold_separation(folds, tr, prediction_points = nw))
  expect_equal(sep(d, d[s, ]), sep(pt, pt[s, ]), tolerance = 1e-8, ignore_attr = TRUE)

  # The far point makes the points of `far` planar on their own too.
  far  <- rbind(d[s, "a"], sf::st_sf(a = 0, geometry = sf::st_sfc(sf::st_point(c(900, 900)))))
  nndm <- function(tr, nw) lapply(.r3a3_quiet(
    make_folds(tr, k = 4, method = "nndm", seed = 1, prediction_points = nw))$folds,
    `[[`, "train")
  expect_equal(nndm(d, far), nndm(pt, .r3a3_planar(far)))
  expect_no_error(nndm(d, d[s, ]))
})
