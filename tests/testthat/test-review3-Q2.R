# area_of_applicability() and predict_surface() add columns to the layer they
# return.  A predictor of the model with such a name is lost from it: that is
# said in a classed warning.  Columns left by an earlier call are replaced
# without one.

testthat::local_edition(3)

.rq2_layer <- function(v, n = 60) {
  set.seed(2)
  d <- data.frame(a = rnorm(n, 50, 10), b = rnorm(n),
                  x = 5e5 + runif(n, 0, 1e4), y = 5e6 + runif(n, 0, 1e4))
  d$z <- 2 * d$a + d$b + rnorm(n, 0, 0.1)
  names(d)[1] <- v
  sf::st_as_sf(d, coords = c("x", "y"), crs = 32632)
}

test_that("a predictor named like an index column is reported", {
  for (v in c("DI", "AOA", "DI_location")) {
    d <- .rq2_layer(v)
    m <- lm_spatial_fit(d, "z", c(v, "b"))
    expect_warning(r <- area_of_applicability(d, model = m),
                   class = "spatialkit_predictor_replaced", regexp = v)
    # The index itself read the predictor.
    ref <- .rq2_layer("elev")
    q <- expect_no_warning(area_of_applicability(
      ref, model = lm_spatial_fit(ref, "z", c("elev", "b"))))
    expect_equal(r$aoa$AOA, q$aoa$AOA)
    expect_equal(r$threshold, q$threshold)
  }
  # Without a model, the predictors are those named.
  d <- .rq2_layer("DI")
  expect_warning(area_of_applicability(d, train_sf = d, predictor_vars = c("DI", "b")),
                 class = "spatialkit_predictor_replaced")
})

test_that("a predictor named like a surface column is reported", {
  for (v in c(".pred", ".pred_se")) {
    d <- .rq2_layer(v)
    m <- lm_spatial_fit(d, "z", c(v, "b"))
    w <- expect_warning(s <- predict_surface(m, grid = d),
                        class = "spatialkit_predictor_replaced")
    expect_identical(w$columns, v)
    expect_equal(s$.pred, predict(m, d))
    # Taken from `covariates`, the predictor is lost from the surface too.
    expect_warning(predict_surface(m, n_cells = 20, covariates = d),
                   class = "spatialkit_predictor_replaced")
  }
})

test_that("a second run on an earlier result stays silent", {
  d <- .rq2_layer("elev")
  m <- lm_spatial_fit(d, "z", c("elev", "b"))
  expect_no_warning({
    s1 <- predict_surface(m, grid = d, se = TRUE)
    s2 <- predict_surface(m, grid = s1)
    a1 <- area_of_applicability(s2, model = m)$aoa
    a1$DI_location <- 1
    a2 <- area_of_applicability(a1, model = m)$aoa
  })
  expect_null(s2$.pred_se)
  expect_null(a2$DI_location)
  expect_equal(a2$DI, a1$DI)
})
