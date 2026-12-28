# summarize_by_cell(cells_sf =): a geometry column with the name of a column
# of the summary is refused, any other is kept.

rc5_cells <- function(geom) {
  g <- sf::st_sf(poly_id = 1:4, geometry = sf::st_make_grid(
    sf::st_as_sfc(sf::st_bbox(c(xmin = 5e5, ymin = 5e6, xmax = 500200, ymax = 5000200),
                              crs = sf::st_crs(32632))), n = 2))
  sf::st_geometry(g) <- geom
  g
}
rc5_rows <- function() {
  xy <- expand.grid(x = 5e5 + c(20, 60, 140, 180), y = 5e6 + c(20, 60, 140, 180))
  assign_features_to_polygons(
    sf::st_as_sf(transform(xy, z = 1:16), coords = c("x", "y"), crs = 32632),
    rc5_cells("geometry"))
}

test_that("cells whose geometry column has a summary column's name are refused", {
  a <- rc5_rows()
  for (nm in c("n", "resp_mean_z", "..se_resp_z", "cell_weight"))
    expect_error(summarize_by_cell(a, "z", cells_sf = rc5_cells(nm), estimate = "mean"),
                 "geometry column of `cells_sf`", label = nm)
  for (nm in c("cell_area", "n_per_area"))
    expect_error(summarize_by_cell(a, "z", cells_sf = rc5_cells(nm), estimate = "mean",
                                   area = TRUE), "geometry column of `cells_sf`", label = nm)
  expect_error(summarize_by_cell(a, "z", cells_sf = rc5_cells("deff_method"),
                                 estimate = "mean", deff = 2), "geometry column of `cells_sf`")
  # The cells' own ID column read from a fallback, beside a geometry column
  # called as the rows' ID column.
  b <- a; names(b)[names(b) == "poly_id"] <- "zone"
  expect_error(summarize_by_cell(b, "z", id_col = "zone", cells_sf = rc5_cells("zone"),
                                 estimate = "mean"), "geometry column of `cells_sf`")
})

test_that("a name this call does not make is kept as the geometry column", {
  a <- rc5_rows()
  for (nm in c("geom", "cell_area", "deff_method", "..pooled_resp_z")) {
    r <- summarize_by_cell(a, "z", cells_sf = rc5_cells(nm), estimate = "mean")
    expect_identical(attr(r, "sf_column"), nm)
    expect_identical(r$n, rep(4L, 4))
    expect_s3_class(sf::st_geometry(r), "sfc_POLYGON")
  }
})
