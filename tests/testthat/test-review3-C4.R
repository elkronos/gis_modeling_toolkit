# summarize_by_cell(): neither the ID column nor the cells' geometry column
# may have the name of a column the summary makes.

rc4_cells <- function() sf::st_sf(poly_id = 1:4, geometry = sf::st_make_grid(
  sf::st_as_sfc(sf::st_bbox(c(xmin = 5e5, ymin = 5e6, xmax = 500200, ymax = 5000200),
                            crs = sf::st_crs(32632))), n = 2))
rc4_rows <- function() {
  set.seed(1)
  xy <- expand.grid(x = 5e5 + c(20, 60, 90, 140, 180), y = 5e6 + c(20, 60, 90, 140, 180))
  assign_features_to_polygons(
    sf::st_as_sf(transform(xy, z = rnorm(25), w = rnorm(25)), coords = c("x", "y"),
                 crs = 32632), rc4_cells())
}

test_that("an ID column named like any column the call makes is refused", {
  a <- rc4_rows()
  calls <- list(
    list(response_var = "z", predictor_vars = "w", conf_level = 0.9, obs_level = 0.9,
         agg_funs = list(mean = mean, top = max)),
    list(response_var = "z", estimate = "mean"),
    list(predictor_vars = c("z", "w"), estimate = "mean", deff = 2, conf_level = 0.9))
  for (args in calls) {
    run <- function(d, id) suppressWarnings(
      do.call(summarize_by_cell, c(list(d, id_col = id), args)))
    made <- setdiff(names(run(a, "poly_id")), "poly_id")
    for (nm in made) {
      b <- a; names(b)[names(b) == "poly_id"] <- nm
      expect_error(run(b, nm), "has the name of a column of the summary", label = nm)
    }
    # The names those columns have inside summarise().
    fixed <- c("n", "cell_weight", "deff_applied", "deff_method")
    for (nm in c("..n_rows", paste0("..out_", setdiff(made, fixed)))) {
      b <- a; names(b)[names(b) == "poly_id"] <- nm
      expect_error(run(b, nm), "has the name of a column the summary uses", label = nm)
    }
  }
})

test_that("a name this call does not make is still an ID column", {
  a <- rc4_rows()
  for (nm in c("resp_median_z", "..ci_lo_resp_z", "..pooled_resp_z", "pred_mean_z",
               "..out_zone")) {
    b <- a; names(b)[names(b) == "poly_id"] <- nm
    r <- summarize_by_cell(b, "z", id_col = nm, estimate = "mean")
    expect_identical(names(r)[1], nm)
    expect_identical(as.integer(r[[nm]]), 1:4)
  }
})
