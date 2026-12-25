# assign_features_to_polygons(): the join's own column names do not touch the
# features' columns.

rc2_sq <- function(x, y, w, h = w)
  sf::st_polygon(list(cbind(5e5 + x + c(0, w, w, 0, 0), 5e6 + y + c(0, 0, h, h, 0))))
rc2_cells <- function() sf::st_sf(poly_id = 1:4, geometry = sf::st_sfc(
  rc2_sq(0, 0, 100), rc2_sq(100, 0, 100), rc2_sq(0, 100, 100), rc2_sq(100, 100, 100),
  crs = 32632))
# Each feature lies mostly in the cell of its row, and partly in another.
rc2_parcels <- function() sf::st_sf(k = 1:4, geometry = sf::st_sfc(
  rc2_sq(50, 10, 60, 30), rc2_sq(90, 20, 60, 30), rc2_sq(50, 110, 60, 30),
  rc2_sq(90, 120, 60, 30), crs = 32632))
rc2_edge <- function() sf::st_as_sf(data.frame(k = 1:2, x = 5e5 + c(100, 30), y = 5e6 + 50),
                                    coords = c("x", "y"), crs = 32632)
rc2_names <- c(".grp_a", ".grp_b", ".size", "..pre_join_row_id", "..poly_area", "..poly_id")

test_that("a features column named like one of the join's keeps its values and the IDs", {
  for (nm in rc2_names) {
    f <- rc2_parcels(); f[[nm]] <- 4:1
    expect_no_warning(r <- assign_features_to_polygons(f, rc2_cells()))
    expect_identical(r$poly_id, 1:4, label = nm)
    expect_identical(r[[nm]], 4:1, label = nm)
    # Points, one of them on an edge, so the tie-break runs.
    p <- rc2_edge(); p[[nm]] <- 8:7
    expect_no_warning(r <- assign_features_to_polygons(p, rc2_cells()))
    expect_identical(r$poly_id, c(1L, 1L), label = nm)
    expect_identical(r[[nm]], 8:7, label = nm)
  }
})

test_that("a geometry column named like one of the join's is kept, in either layer", {
  for (nm in rc2_names) {
    f <- rc2_parcels(); sf::st_geometry(f) <- nm
    p <- rc2_cells();   sf::st_geometry(p) <- nm
    r <- assign_features_to_polygons(f, p)
    expect_identical(r$poly_id, 1:4, label = nm)
    expect_identical(attr(r, "sf_column"), nm)
    expect_equal(sf::st_geometry(r), sf::st_geometry(f))
  }
})

test_that("columns, rows and class come back as the features had them", {
  f <- rc2_parcels(); row.names(f) <- letters[1:4]
  f$l <- I(as.list(1:4)); f$fa <- factor(letters[4:1])
  r <- assign_features_to_polygons(f, rc2_cells())
  expect_identical(names(r), c("k", "l", "fa", "poly_id", "geometry"))
  expect_identical(row.names(r), letters[1:4])
  expect_identical(names(sf::st_agr(r)), c("k", "l", "fa", "poly_id"))
  expect_identical(sf::st_drop_geometry(r)[1:3], sf::st_drop_geometry(f))
  far <- rc2_edge(); sf::st_geometry(far)[1] <- sf::st_sfc(sf::st_point(c(0, 0)))
  r <- suppressWarnings(assign_features_to_polygons(far, rc2_cells()))
  expect_identical(r$k, 2L)
  expect_identical(attr(r, "unassigned")$which, 1L)
  skip_if_not_installed("tibble")
  tb <- sf::st_as_sf(tibble::as_tibble(rc2_edge()))
  expect_s3_class(assign_features_to_polygons(tb, rc2_cells()), "tbl_df")
})

test_that("a second geometry column is kept as it is", {
  f <- rc2_parcels()
  ctr <- sf::st_centroid(sf::st_geometry(f))
  two <- sf::st_sf(ctr = ctr, k = 1:4, geom = sf::st_geometry(f), sf_column_name = "geom")
  r <- assign_features_to_polygons(two, rc2_cells())
  expect_identical(attr(r, "sf_column"), "geom")
  expect_equal(r$ctr, ctr)
  expect_identical(r$poly_id, 1:4)
})

test_that("a predicate of the caller's still reads the features' columns", {
  p <- rc2_edge()
  only <- function(x, y, ...) {
    hit <- sf::st_intersects(x, y)
    lapply(seq_along(hit), function(i) if (x$k[i] == 2L) hit[[i]] else integer(0))
  }
  r <- assign_features_to_polygons(p, rc2_cells(), predicate = only, keep_unassigned = TRUE)
  expect_identical(r$poly_id, c(NA, 1L))
})

test_that("a predicate of the caller's reads the polygons' own geometry column and class", {
  f <- rc2_edge()
  for (nm in c("the_geom", "geom", "x", "..poly_id")) {
    p <- rc2_cells(); sf::st_geometry(p) <- nm
    within <- function(x, y, ...) sf::st_within(sf::st_geometry(x), y[[nm]])
    r <- assign_features_to_polygons(f, p, predicate = within, keep_unassigned = TRUE)
    expect_identical(r$poly_id, c(NA, 1L), label = nm)
  }
  skip_if_not_installed("tibble")
  seen <- NULL
  assign_features_to_polygons(f, sf::st_as_sf(tibble::as_tibble(p)),
                              predicate = function(x, y, ...) {
                                seen <<- class(y)
                                sf::st_intersects(x, y)
                              })
  expect_true("tbl_df" %in% seen)
})

test_that("a geometry column named as the polygon ID column is refused by name", {
  f <- rc2_parcels(); sf::st_geometry(f) <- "poly_id"
  expect_error(assign_features_to_polygons(f, rc2_cells()), "geometry column of `features_sf`")
})
