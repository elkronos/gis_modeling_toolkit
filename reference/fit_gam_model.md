# Fit a spatial generalised additive model with mgcv

Fits a regression with a smooth surface over the coordinates, for a
response of almost any type: continuous, count, 0/1, proportion, or
positive and skewed. The type is chosen with `family`. It takes seconds
where
[`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
takes minutes, so it is the backend to use for many outcomes (see
[`model_outcomes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_outcomes.md))
or many rows. The result is a `spatial_fit`, like that of every other
backend.

## Usage

``` r
fit_gam_model(
  data_sf,
  response_var,
  predictor_vars,
  family = NULL,
  smooth_vars = NULL,
  spatial_k = NULL,
  engine = c("auto", "gam", "bam"),
  num_threads = NULL,
  .already_prepped = FALSE,
  ...
)
```

## Arguments

- data_sf:

  An sf object with response, predictors and geometry.

- response_var:

  Response column name.

- predictor_vars:

  Predictor column names. `character(0)` fits the surface alone.

- family:

  The type of the response; see "Families". Default `NULL`, gaussian.

- smooth_vars:

  Names among `predictor_vars` of numeric predictors to enter as smooth
  curves in place of straight lines. Default `NULL`, none.

- spatial_k:

  Basis size of the spatial surface; see "Size of the spatial basis".
  Default `NULL`, derived from the data.

- engine:

  `"auto"` (default), `"gam"` or `"bam"`.

- num_threads:

  Threads for [`mgcv::bam()`](https://rdrr.io/pkg/mgcv/man/bam.html).
  Default `NULL` means `getOption("mc.cores", 1L)`.
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) fits do not use
  it.

- .already_prepped:

  Internal; leave at the default.

- ...:

  Passed to [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) or
  [`mgcv::bam()`](https://rdrr.io/pkg/mgcv/man/bam.html), for example
  `select = TRUE` or `gamma = 1.4`. Arguments this function sets, and
  those that hold one value per row (`weights`, `offset`, `subset`), are
  refused: rows are dropped and split into folds here, so the values
  would no longer match them.

## Value

A `gam_fit` object (inherits from `spatial_fit`). `$engine` is the mgcv
fit. `$info` carries `family` and `link`, `engine` (`"gam"` or `"bam"`),
`smooth_vars`, `spatial_k` and `spatial_edf` (the effective degrees of
freedom the surface uses, at most `spatial_k - 1`),
`deviance_explained`, `converged`, `coord_centre` and `coord_scale`,
`predictor_levels`, `predictor_centre` (the values taken off predictors
with a large offset before fitting; `$engine` holds the coefficients of
the centred ones) and `n_dropped`.

## The model

The link of the expected response is the sum of an intercept, the
predictors and a thin plate regression spline over the coordinates,
`s(..x, ..y)`. Predictors enter linearly unless named in `smooth_vars`;
factors enter as contrasts. An NA that is a level of its factor
([`addNA()`](https://rdrr.io/r/base/factor.html)) is fitted as a level
like the others; a row with any other missing value is dropped. How
smooth the surface is is estimated from the data by (fast) REML (Wood
2011). The coordinates are centred and divided by one common scale
before fitting.

Below 2000 rows the model is fitted with
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), and from 2000
with [`mgcv::bam()`](https://rdrr.io/pkg/mgcv/man/bam.html), which
rounds each covariate to a grid of at most 10,000 values to save time
(Wood et al. 2017). `engine` overrides this.

## Size of the spatial basis

`spatial_k` is an upper limit on how detailed the surface can be; the
penalty decides how much of it is used. `NULL` takes a third of the
distinct locations, at least 4 and at most 100. When the surface uses
more than 90 percent of the limit, a line in the log says so: refit with
a larger `spatial_k`.
[`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
shows whether the residuals still hold spatial structure.

## Families

`family` takes a name, a family function or a family object of stats or
mgcv:

|  |  |
|----|----|
| Response | `family` |
| continuous | `"gaussian"` (default), `"student"` for heavy tails |
| count | `"poisson"`, `"nb"` (or `"negbinomial"`) for more spread |
| 0/1 or logical | `"binomial"` (or `"bernoulli"`) |
| proportion inside (0, 1) | `"beta"` |
| positive, skewed | `"gamma"` (log link) |
| zero or positive, continuous | `"tweedie"` |
| zero-inflated count | [`mgcv::ziP()`](https://rdrr.io/pkg/mgcv/man/ziP.html) |

`"quasipoisson"` and `"quasibinomial"` are accepted too. Families
without one expected value per row (ordinal, multinomial,
location-scale, survival) are refused. RMSE and MAE apply to every
family here; for the other metrics read "Which metrics survive a
non-Gaussian response" in
[`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md).

## References

Wood, S. N. (2011). Fast stable restricted maximum likelihood and
marginal likelihood estimation of semiparametric generalized linear
models. *Journal of the Royal Statistical Society B* 73(1), 3–36.
[doi:10.1111/j.1467-9868.2010.00749.x](https://doi.org/10.1111/j.1467-9868.2010.00749.x)

Wood, S. N., Li, Z., Shaddick, G. and Augustin, N. H. (2017).
Generalized additive models for gigadata: modeling the U.K. black smoke
network daily data. *Journal of the American Statistical Association*
112(519), 1199–1210.
[doi:10.1080/01621459.2016.1195744](https://doi.org/10.1080/01621459.2016.1195744)

## See also

[`cv_gam()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gam.md)
to score the model on spatial folds, and
[`model_outcomes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_outcomes.md)
to fit and score many outcomes.

Other model fitting:
[`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md),
[`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md),
[`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md),
[`gp_lengthscale_bounds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gp_lengthscale_bounds.md),
[`new_spatial_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/new_spatial_fit.md)

## Examples

``` r
library(sf)
set.seed(1)
n <- 200
x <- runif(n); y <- runif(n); a <- rnorm(n)
surface <- sin(5 * x) + cos(4 * y)
dat <- st_as_sf(
  data.frame(x = 5e5 + 1000 * x, y = 5e6 + 1000 * y, a = a,
             cases = rpois(n, exp(0.5 + 0.4 * a + surface))),
  coords = c("x", "y"), crs = 32632
)
fit <- fit_gam_model(dat, "cases", "a", family = "poisson")
fit
#> <Spatial GAM (mgcv)> spatial model fit
#>   Formula : cases ~ a + s(..x, ..y, k = 66)
#>   Family  : poisson (link = log)
#>   n       : 200
#>   CRS     : EPSG:32632
#>   Surface : 19.0 of at most 65 degrees of freedom
#>   Deviance explained: 73.8%
coef(fit)                             # on the log scale
#>              Estimate Std. Error  z value     Pr(>|z|)
#> (Intercept) 0.5432356 0.06927247 7.842012 4.433829e-15
#> a           0.3901023 0.04271823 9.131986 6.725423e-20
predict(fit, newdata = dat[1:3, ])    # expected counts
#> [1]  7.942348 15.296813  2.227846
```
