# summarize_by_cell(cells_sf =) with an ordered factor as the cell ID.

test_that("ordered IDs with other levels are joined as text", {
  g <- sf::st_sf(poly_id = factor(c("low", "mid", "high", "top"),
                                  c("low", "mid", "high", "top"), ordered = TRUE),
                 geometry = sf::st_make_grid(sf::st_as_sfc(sf::st_bbox(
                   c(xmin = 5e5, ymin = 5e6, xmax = 500200, ymax = 5000200),
                   crs = sf::st_crs(32632))), n = 2))
  xy <- expand.grid(x = 5e5 + c(20, 60, 140, 180), y = 5e6 + c(20, 60, 140, 180))
  p <- assign_features_to_polygons(
    sf::st_as_sf(transform(xy, z = 1:16), coords = c("x", "y"), crs = 32632), g)
  p <- p[p$poly_id != "mid", ]
  run <- function(p, g) summarize_by_cell(p, "z", cells_sf = g, estimate = "mean")
  want <- run(p, g)
  expect_s3_class(want$poly_id, "ordered")
  expect_identical(want$n, c(4L, NA, 4L, 4L))

  dropped <- p; dropped$poly_id <- droplevels(p$poly_id)
  turned  <- p; turned$poly_id  <- factor(p$poly_id, rev(levels(p$poly_id)), ordered = TRUE)
  for (q in list(dropped, turned)) {
    r <- run(q, g)
    expect_identical(r$poly_id, c("low", "mid", "high", "top"))
    expect_identical(r$n, want$n)
    expect_equal(r$resp_mean_z, want$resp_mean_z)
  }
  g3 <- g[g$poly_id != "mid", ]; g3$poly_id <- droplevels(g3$poly_id)
  expect_identical(run(p, g3)$n, c(4L, 4L, 4L))
})
