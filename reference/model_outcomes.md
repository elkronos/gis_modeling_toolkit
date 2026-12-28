# Model many outcomes in one call

Fits and cross-validates one model per outcome on the same layer and the
same spatial folds, each with its own response type, predictors and
backend, and returns one table of scores. An outcome that fails is
reported in the table and does not stop the others.

## Usage

``` r
model_outcomes(
  data_sf,
  outcomes,
  predictor_vars = NULL,
  model = "GAM",
  family = NULL,
  model_args = list(),
  cv = TRUE,
  fit = TRUE,
  folds = NULL,
  k = 5,
  seed = 123,
  block_size = NULL,
  boundary = NULL,
  pointize = "auto",
  metrics = NULL,
  parallel = FALSE,
  quiet = FALSE
)

# S3 method for class 'outcome_models'
print(x, ...)
```

## Arguments

- data_sf:

  An sf object with the responses, predictors and geometry.

- outcomes:

  The responses: a character vector, or a data frame; see "Describing
  the outcomes".

- predictor_vars:

  Predictor column names for the outcomes that name none of their own.

- model:

  Backend for the outcomes that name none: `"GAM"` (default), `"RF"`,
  `"GWR"` or `"Bayesian"`.

- family:

  Family for the outcomes that name none. Default `NULL`, gaussian.

- model_args:

  Extra fitting arguments, as a list named by backend, for example
  `list(GAM = list(spatial_k = 60), RF = list(num_trees = 300))`. They
  apply to every outcome of that backend, in the cross-validation and in
  the final fit.

- cv:

  Logical; cross-validate each model. Default `TRUE`.

- fit:

  Logical; fit each model to all its rows and keep the fit. Default
  `TRUE`. `FALSE` saves time and memory when only the scores are wanted.

- folds:

  Folds from
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md),
  or a vector with one fold label per row. Default `NULL`: `k` spatial
  blocks.

- k, block_size, boundary:

  Number of folds, smallest block edge and study area, passed to
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  when `folds` is `NULL`. Lon/lat data, and data without a CRS, take
  their CRS from `boundary`; projected data keep theirs, so `block_size`
  and a distance in `model_args` are in the units of the data.

- seed:

  Seed for the folds and every model. Default 123.

- pointize:

  How a feature that is not a point is reduced to one; see
  [`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md).

- metrics:

  Optional scoring function `function(y, yhat)`, applied to every
  outcome; see "Your own metrics" in
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md).

- parallel:

  Logical or positive integer: the number of outcomes to run at a time.
  Default `FALSE`.

- quiet:

  Logical; do not print a line per outcome.

- x:

  An `outcome_models` object.

- ...:

  Not used.

## Value

An object of class `outcome_models`, a list with

- `table`:

  One row per model, in the order of `outcomes`: `label`,
  `response_var`, `model`, `family`, `status` (`"ok"`; `"partial"` when
  some folds, or one of the two steps, failed; `"failed"`), `n` (rows in
  the final fit), `n_folds` and `n_folds_ok`, the pooled out-of-sample
  metrics of
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  with your own, `n_warnings` and `error` (why a fold, a
  cross-validation or a fit failed).

- `fits`:

  The fitted models, a list named by `label`; `NULL` for one that
  failed, or for all with `fit = FALSE`.

- `cv`:

  The full cross-validation results, named the same way.

- `warnings`:

  A data frame with `label` and `message`: the warnings each model
  raised, which are collected here and not raised one by one.

- `folds`:

  The folds used; `NULL` with `cv = FALSE`.

A warning of class `spatialkit_outcomes_incomplete` names the outcomes
whose status is not `"ok"`.

## Describing the outcomes

When every outcome is modelled the same way, `outcomes` is a character
vector of response columns. Otherwise it is a data frame with one row
per model:

- `response_var`:

  The response column. Required. The same response can take several
  rows, to compare models of it.

- `family`:

  A family name such as `"poisson"`, or a list column of family objects.

- `model`:

  `"GAM"`, `"RF"`, `"GWR"` or `"Bayesian"`.

- `predictor_vars`:

  A list column of character vectors.

- `label`:

  A name for the row; by default the response, with the model added
  where a response is repeated.

A column left out, or an `NA` (`NULL` in a list column), takes the
argument of the same name. Only the GAM and the Bayesian GP have a
family; one other than gaussian given for `"RF"` or `"GWR"` is an error.
Names follow the backend: see "Families" in
[`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md),
and
[`brms::brmsfamily()`](https://paulbuerkner.com/brms/reference/brmsfamily.html).

## Shared folds and missing values

The folds are built once, on the rows where at least one outcome is
observed, and used for every outcome. Each model then drops the rows
where its own response or predictors are missing, so `n_pred` can differ
between outcomes. An outcome that is missing over a whole block has
fewer scored folds, which `n_folds_ok` shows.

## Comparing the scores

RMSE and MAE are in the units of their response, so they compare models
of one response and not one response with another. `R2` has no units but
suits continuous responses best; see "Which metrics survive a
non-Gaussian response" in
[`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md),
and pass a score of your own as `metrics`. When many outcomes are
screened, some score well by chance.

## Parallel runs

`parallel` runs outcomes side by side, each on one thread, and gives the
same results as a sequential run. GWR models run afterwards, one at a
time, for the reason
[`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
does not run its folds in parallel. So do Bayesian models: Stan's
compiler for rstan can crash in a parallel worker. Their chains can run
in parallel instead, with
`model_args = list(Bayesian = list(cores = 4))`. Windows runs everything
in sequence.

## See also

[`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
to compare backends on one response, scored on the same rows.

Other cross-validation:
[`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md),
[`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md),
[`cv_gam()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gam.md),
[`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md),
[`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md),
[`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md),
[`plot_calibration()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_calibration.md),
[`plot_cv_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_cv_metrics.md)

## Examples

``` r
library(sf)
set.seed(1)
n <- 200
x <- runif(n); y <- runif(n); a <- rnorm(n)
eta <- 0.4 * a + sin(5 * x)
dat <- st_as_sf(
  data.frame(x = 5e5 + 1000 * x, y = 5e6 + 1000 * y, a = a,
             price   = 10 + eta + rnorm(n, 0, 0.3),
             cases   = rpois(n, exp(0.5 + eta)),
             present = rbinom(n, 1, plogis(eta))),
  coords = c("x", "y"), crs = 32632
)
res <- model_outcomes(
  dat,
  data.frame(response_var = c("price", "cases", "present"),
             family       = c("gaussian", "poisson", "binomial")),
  predictor_vars = "a", k = 4, quiet = TRUE)
res
#> <outcome_models> 3 model(s): 3 ok, 0 partial, 0 failed
#>    label model   family status   n n_pred  RMSE   MAE     R2
#>    price   GAM gaussian     ok 200    200 0.339 0.264 0.8570
#>    cases   GAM  poisson     ok 200    200 1.706 1.300 0.5973
#>  present   GAM binomial     ok 200    200 0.497 0.471 0.0715
#> RMSE and MAE are in each response's own units.
predict(res$fits$cases, newdata = dat[1:3, ])
#> [1] 5.613398 9.852378 4.492082
```
