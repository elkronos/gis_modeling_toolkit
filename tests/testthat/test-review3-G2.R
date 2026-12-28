# tests/testthat/test-review3-G2.R
# ---------------------------------------------------------------------------
# G2: fitted() on a copy of a bayesian_fit whose data_sf was replaced sent a
# row with an unfitted or missing level of a categorical predictor to brms,
# which gave it the reference level's value, silently; predict() on the same
# rows gives NA.  No Stan here: the stand-in for posterior_epred() gives an NA
# level the reference level's value, as brms does.
# ---------------------------------------------------------------------------

.g2_fit <- function(n = 30, crs = 32632, scale = 1000) {
  set.seed(6)
  d <- sf::st_as_sf(
    data.frame(x = runif(n, 0, scale), y = runif(n, 0, scale),
               g = factor(rep(c("u", "v", "w"), length.out = n)),
               a = rnorm(n), z = rnorm(n)),
    coords = c("x", "y"), crs = crs)
  spatialkit:::new_spatial_fit(
    "bayesian_fit", engine = structure(list(), class = "brmsfit"),
    formula = z ~ g + a, response_var = "z", predictor_vars = c("g", "a"),
    data_sf = d,
    info = list(.cache = new.env(parent = emptyenv()),
                predictor_levels = spatialkit:::.bayes_predictor_levels(
                  sf::st_drop_geometry(d), c("g", "a"))))
}

.g2_epred <- function(object, newdata, ...) {
  lv <- as.integer(newdata$g)
  lv[is.na(lv)] <- 1L
  mu <- 10 * lv + newdata$a
  rbind(mu - 0.1, mu + 0.1)
}

.g2_with <- function(fit, col, i, value) {
  if (is.character(value)) fit$data_sf[[col]] <- as.character(fit$data_sf[[col]])
  fit$data_sf[[col]][i] <- value
  fit
}

test_that("fitted() on a copy is NA, with predict()'s warning, for an unfitted level", {
  skip_if_not_installed("brms")
  local_mocked_bindings(posterior_epred = .g2_epred, .package = "brms")
  fit  <- .g2_fit()
  f0   <- fitted(fit)
  copy <- .g2_with(fit, "g", c(2L, 5L), "other")
  expect_warning(got <- fitted(copy), class = "spatialkit_new_levels",
                 regexp = "^fitted\\.bayesian_fit\\(\\): 2 of 30 row\\(s\\) of the fit's `data_sf` carry a level .*'g': 'other'")
  expect_identical(which(is.na(got)), c(2L, 5L))
  expect_identical(got[-c(2, 5)], f0[-c(2, 5)])
  expect_identical(got, suppressWarnings(predict(fit, copy$data_sf)))

  # What reads fitted() follows, from the cache or not.
  expect_identical(predict(copy), got)
  expect_identical(residuals(copy), copy$data_sf$z - got)
  expect_equal(model_metrics(copy)$n, 28)
  # The original's values are untouched.
  expect_no_warning(again <- fitted(fit))
  expect_identical(again, f0)
})

test_that("fitted() on a copy is NA for a missing or non-finite predictor", {
  skip_if_not_installed("brms")
  local_mocked_bindings(posterior_epred = .g2_epred, .package = "brms")
  fit <- .g2_fit()
  f0  <- fitted(fit)
  for (copy in list(.g2_with(fit, "g", 2L, NA), .g2_with(fit, "a", 2L, NA),
                    .g2_with(fit, "a", 2L, Inf))) {
    expect_no_warning(got <- suppressMessages(fitted(copy)))
    expect_identical(which(is.na(got)), 2L)
    expect_identical(got[-2L], f0[-2L])
    expect_identical(got, suppressMessages(predict(fit, copy$data_sf)))
  }
  # The same for a factor that holds NA as a level (addNA()).
  held <- fit
  held$data_sf$g <- addNA(factor(replace(as.character(fit$data_sf$g), c(2, 5), c("other", NA))))
  expect_warning(got <- fitted(held), "1 of 30 row", class = "spatialkit_new_levels")
  expect_identical(got, replace(f0, c(2, 5), NA))
  # No row left to draw for.
  none <- .g2_with(fit, "g", 1:30, NA)
  expect_identical(suppressMessages(fitted(none)), rep(NA_real_, 30))
})

test_that("fitted() on a copy still refuses rows that do not match its n", {
  skip_if_not_installed("brms")
  local_mocked_bindings(posterior_epred = .g2_epred, .package = "brms")
  copy <- .g2_with(.g2_fit(), "g", 2L, NA)
  copy$data_sf <- copy$data_sf[1:20, ]
  expect_error(suppressMessages(fitted(copy)), "draws x 29 matrix was expected")
  copy$data_sf$g[] <- NA
  expect_error(suppressMessages(fitted(copy)))
})

test_that("fitted() on the fit's own data hands brms every row, and says nothing", {
  skip_if_not_installed("brms")
  seen <- NULL
  local_mocked_bindings(
    posterior_epred = function(object, newdata, ...) {
      seen <<- newdata
      .g2_epred(object, newdata)
    },
    .package = "brms")
  # The last one has no CRS and coordinates that could pass for lon/lat.
  for (fit in list(.g2_fit(), .g2_fit(crs = NA), .g2_fit(crs = NA, scale = 80))) {
    expect_no_warning(expect_no_message(got <- fitted(fit)))
    expect_identical(seen, spatialkit:::.prepare_brms_pred_df(fit, fit$data_sf))
    expect_identical(got, colMeans(.g2_epred(NULL, seen)))
  }
})
