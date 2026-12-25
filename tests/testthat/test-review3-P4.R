# The cell ID "" is an ID like any other: a lookup by name finds nothing for
# it, so summarize_by_cell() reads its cells by position.  Each result is the
# one on the same cells with "zz" in place of "".

p4_run <- function(id, deff, na_row = FALSE) {
  set.seed(4)
  n <- 250L
  xy <- matrix(runif(2 * n, 0, 1000), n)
  r <- exp(-as.matrix(dist(xy)) / 120) + diag(1e-6, n)
  z <- drop(t(chol(r)) %*% rnorm(n))
  p <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2], z = z), coords = 1:2, crs = 32633)
  cells <- sf::st_sf(poly_id = c(id, letters[1:8]), geometry = sf::st_make_grid(
    sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 1000, ymax = 1000), crs = 32633)),
    n = 3))
  a <- assign_features_to_polygons(p, cells)
  if (na_row) a$z[which(a$poly_id == id)[1L]] <- NA
  s <- suppressWarnings(summarize_by_cell(a, "z", deff = deff, cells_sf = cells))
  i <- match(cells$poly_id, s$poly_id)
  list(cols = as.list(sf::st_drop_geometry(s)[i, setdiff(names(s), c("poly_id", "geometry"))]),
       rec = lapply(attr(s, "deff_applied")[c("deff", "deff_rows", "rbar")],
                    function(v) if (is.null(v)) NULL else v[i]))
}

test_that("an empty cell ID keeps its record of the Kish design effect", {
  expect_equal(p4_run("", "kish"), p4_run("zz", "kish"), tolerance = 1e-12)
  expect_false(anyNA(p4_run("", "kish")$rec$deff))
})

test_that("an empty cell ID is summarised under the variogram design effect", {
  skip_if_not_installed("gstat")
  ref <- p4_run("zz", "variogram")
  # The variogram was used, and the cell has a correlation to lose.
  expect_gt(ref$rec$rbar[1], 0)
  expect_equal(p4_run("", "variogram"), ref, tolerance = 1e-12)
  expect_equal(p4_run("", "variogram", TRUE), p4_run("zz", "variogram", TRUE),
               tolerance = 1e-12)
})
