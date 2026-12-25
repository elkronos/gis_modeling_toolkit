# Cross-validate a spatial GAM

[`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
with
[`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md)
as the learner, so the folds, metrics and return value are the same as
for every other backend.

## Usage

``` r
cv_gam(
  data_sf,
  response_var,
  predictor_vars,
  family = NULL,
  folds = NULL,
  k = 5,
  seed = 123,
  parallel = FALSE,
  block_size = NULL,
  auto_range = FALSE,
  boundary = NULL,
  pointize = "auto",
  metrics = NULL,
  ...
)
```

## Arguments

- data_sf:

  An sf object with response, predictors and geometry.

- response_var:

  Response column name.

- predictor_vars:

  Predictor column names.

- family:

  The type of the response; see "Families" in
  [`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md).

- folds, k, seed, block_size, auto_range, boundary, pointize, metrics:

  Passed to
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md).

- parallel:

  Logical or positive integer: fit the folds in parallel, as in
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md).
  Each fold then uses one thread unless `num_threads` is given.

- ...:

  Passed to
  [`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md)
  on every fold: `smooth_vars`, `spatial_k` and so on. A `spatial_k`
  left out is derived from each fold's training rows.

## Value

The
[`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
result. Predictions and metrics are on the scale of the response. A
held-out row with a factor level that the fold's training rows lack is
predicted as `NA`.

## See also

[`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
to score it beside the other backends.

Other cross-validation:
[`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md),
[`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md),
[`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md),
[`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md),
[`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md),
[`model_outcomes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_outcomes.md),
[`plot_calibration()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_calibration.md),
[`plot_cv_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_cv_metrics.md)

## Examples

``` r
library(sf)
set.seed(1)
n <- 200
x <- runif(n); y <- runif(n); a <- rnorm(n)
dat <- st_as_sf(
  data.frame(x = 5e5 + 1000 * x, y = 5e6 + 1000 * y, a = a,
             cases = rpois(n, exp(0.5 + 0.4 * a + sin(5 * x)))),
  coords = c("x", "y"), crs = 32632
)
folds <- make_folds(dat, k = 4, method = "block_kfold", seed = 1)
# Poisson deviance beside the built-in metrics.
dev <- function(y, yhat)
  c(deviance = mean(poisson()$dev.resids(y, yhat, rep(1, length(y)))))
cv_gam(dat, "cases", "a", family = "poisson", folds = folds,
       metrics = dev)$overall
#>       RMSE      MAE     MAPE    SMAPE        R2 Adj_R2 n_pred n_MAPE n_SMAPE
#> 1 1.952106 1.407989 56.14165 77.26779 0.3545326     NA    200    164     200
#>   deviance
#> 1 1.499099
```
