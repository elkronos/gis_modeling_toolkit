# tests/testthat/test-review3-A1-area.R
# ---------------------------------------------------------------------------
# .crs_area_error() took the planar area of the layer's polygons as given.
# GEOS refuses one that carries M, so such a layer measured NA and
# ensure_projected(purpose = "area") quoted the distortion of a grid over the
# bounding box in place of its polygons'.
# ---------------------------------------------------------------------------

test_that("the area error of polygons that carry M is that of the same polygons in XY", {
  xy <- sf::st_transform(sf::st_sfc(lapply(seq(-120, -70, by = 5), function(x)
    sf::st_polygon(list(cbind(x + c(0, 1, 1, 0, 0),
                              30 + (x + 120) / 3 + c(0, 0, 1, 1, 0))))), crs = 4326), 3857)
  with_m <- function(dim, extra) sf::st_sfc(lapply(xy, function(p)
    sf::st_polygon(list(cbind(p[[1L]], extra)), dim = dim)), crs = 3857)
  ref <- .crs_area_error(xy)
  expect_gt(ref, 0.1)
  expect_equal(.crs_area_error(with_m("XYM", 1)), ref)
  expect_equal(.crs_area_error(with_m("XYZM", cbind(rep(1, 5), 2))), ref)
  # The grid is another measurement, so falling back on it is not the same.
  expect_false(isTRUE(all.equal(.crs_area_error(xy, grid = TRUE), ref)))
})
