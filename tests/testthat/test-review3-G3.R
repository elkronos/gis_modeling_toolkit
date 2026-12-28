# tests/testthat/test-review3-G3.R
# ---------------------------------------------------------------------------
# G3: a GAM on a factor with NA among its levels (addNA()).  The row cleaning
# kept the rows at that level and mgcv dropped them, so residuals() recycled a
# short fitted vector and Moran's I was computed from the wrong residuals.
# The level is now fitted like any other, so every number is that of the same
# data with the level under an ordinary name.
# ---------------------------------------------------------------------------

.g3_pts <- function(n = 90, n_na = 45) {
  set.seed(1)
  x <- runif(n); y <- runif(n); a <- rnorm(n)
  g <- rep(c("a", "b"), length.out = n)
  g[sample(n, n_na)] <- NA
  d <- sf::st_as_sf(data.frame(x = 5e5 + 1000 * x, y = 5e6 + 1000 * y, a = a),
                    coords = c("x", "y"), crs = 32632)
  d$z <- 10 + 2 * a + ifelse(is.na(g), 5, ifelse(g == "a", 0, 2)) +
    sin(6 * x) + rnorm(n, 0, 0.3)
  d$lev   <- addNA(factor(g))
  # The same order of levels, so the same contrasts.
  d$named <- factor(ifelse(is.na(g), "none", g), levels = c("a", "b", "none"))
  d
}

test_that("a GAM fits the NA level of a factor as a level", {
  skip_if_not_installed("mgcv")
  # 45 of 90 used rows recycled without even base R's warning.
  for (n_na in c(1, 45)) {
    d <- .g3_pts(n_na = n_na)
    expect_no_warning(f <- fit_gam_model(d, "z", c("a", "lev"), spatial_k = 15))
    r <- fit_gam_model(d, "z", c("a", "named"), spatial_k = 15)
    expect_length(fitted(f), 90)
    expect_equal(fitted(f), fitted(r))
    expect_equal(residuals(f), d$z - fitted(r))
    expect_equal(residual_morans_i(f)$observed, residual_morans_i(r)$observed)
    expect_equal(model_metrics(f), model_metrics(r))
    expect_equal(unname(coef(f)), unname(coef(r)))
    expect_true("levNA" %in% rownames(coef(f)))
  }

  # predict(): in any order, and with other levels absent from the call.
  i <- rev(which(is.na(as.character(d$lev))))
  expect_equal(predict(f, d[i, ]), fitted(f)[i])
  expect_equal(predict(f, d, se.fit = TRUE), predict(r, d, se.fit = TRUE))
  # A value that is missing, not at the level, still has no prediction.
  nd <- d[1:3, ]
  nd$lev <- factor(c("a", NA, "b"))
  expect_identical(is.na(suppressMessages(predict(f, nd))), c(FALSE, TRUE, FALSE))
})

test_that("a level named \"NA\" beside the NA level stays its own", {
  skip_if_not_installed("mgcv")
  d <- .g3_pts()
  # Built whole: `levels<-` would drop the NA level.
  d$lev <- factor(c("a", "NA", NA)[as.integer(d$named)],
                  levels = c("a", "NA", NA), exclude = NULL)
  f <- fit_gam_model(d, "z", c("a", "lev"), spatial_k = 15)
  r <- fit_gam_model(d, "z", c("a", "named"), spatial_k = 15)
  expect_equal(fitted(f), fitted(r))
  expect_equal(predict(f, d), predict(r, d))
})

test_that("bam() and cv_gam() use the rows at the NA level", {
  skip_if_not_installed("mgcv")
  d <- .g3_pts()
  f <- fit_gam_model(d, "z", c("a", "lev"), spatial_k = 15, engine = "bam")
  r <- fit_gam_model(d, "z", c("a", "named"), spatial_k = 15, engine = "bam")
  expect_equal(fitted(f), fitted(r))
  expect_equal(predict(f, d), predict(r, d))

  fo <- make_folds(d, k = 3, method = "random_kfold", seed = 1)
  a <- cv_gam(d, "z", c("a", "lev"), folds = fo, spatial_k = 15)
  b <- cv_gam(d, "z", c("a", "named"), folds = fo, spatial_k = 15)
  expect_equal(a$overall$n_pred, 90)
  expect_equal(a$overall, b$overall)
})
