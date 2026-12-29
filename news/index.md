# Changelog

## spatialkit 3.0.0.9000

Fixes from a review of every file under `R/`. Results change only where
an entry says so.

### New features

- **[`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md)
  and
  [`cv_gam()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gam.md)**
  fit and score a spatial GAM with ‘mgcv’: predictors plus a smooth
  surface over the coordinates, for a continuous, count, 0/1, proportion
  or skewed positive response through `family`. It needs no Stan.
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  takes it as `models = "GAM"`, with `gam_args`.

- **[`model_outcomes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_outcomes.md)**
  fits and cross-validates many outcomes in one call, each with its own
  family, predictors and backend, on one set of spatial folds, and
  returns one table. An outcome that fails is reported there and does
  not stop the others. `parallel` runs outcomes side by side.

### Results that change

- **`spatialkit` requires sf 1.0-18 or later.** With older releases a
  layer that mixes XY and XYZ geometries stopped
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md),
  [`harmonize_crs()`](https://elkronos.github.io/gis_modeling_toolkit/reference/harmonize_crs.md),
  [`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md),
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  and
  [`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md).

- **Projected data keep their CRS in cross-validation when `boundary` is
  in another one.**
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md),
  [`cv_gam()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gam.md),
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md),
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md),
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md),
  [`cv_block_size_sweep()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_block_size_sweep.md),
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  and
  [`model_outcomes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_outcomes.md)
  moved the data to the CRS of the boundary, so a `block_size`, a fixed
  GWR `bandwidth` or a `gp_resolution` in the data’s units (US feet,
  say) was read in others (metres). The boundary now moves to the data,
  as in
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md).
  Folds and scores change for such calls, and the fits
  [`model_outcomes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_outcomes.md)
  returns are in the CRS of the data. Use
  [`sf::st_transform()`](https://r-spatial.github.io/sf/reference/st_transform.html)
  first to model data in the boundary’s CRS. Data without a CRS, or in
  longitude and latitude, still take theirs from the boundary.

- **Folds on a layer that covers the globe are measured along great
  circles.** On a lon/lat layer that no local projection fits,
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  with `"buffered_loo"`, `"nndm"` or `"knndm"`, and
  [`fold_separation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fold_separation.md),
  used Web Mercator lengths, and a buffer of 1000 km left training
  points nearer than that in about a third of the folds. `params$crs` of
  such folds is `"EPSG:4326"`.

- **Very wide lon/lat layers are measured along great circles too.**
  Where the local projection of such a layer (a hemisphere, all of Asia,
  the Atlantic with its coasts) is off by more than 10 percent,
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  with `"buffered_loo"`, `"nndm"` or `"knndm"`, and
  [`fold_separation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fold_separation.md),
  use great-circle metres. They used the projection, off by about a
  third on a hemisphere, and a buffer of 1000 km left training points
  756 km away. Folds and scores change for such layers. A range given as
  `sac` is then read in metres, unless it was measured in Web Mercator.
  Folds on layers with a better projection, such as a continent the size
  of Europe or Africa, and blocks on any layer are unchanged.

- **Columns of class `integer64` are read as the numbers they hold.**
  Fits, predictions and summaries read their bytes as doubles, so 5
  became 2.5e-323 and a negative number `NaN`. Values beyond 2^53 are
  rounded to the nearest double.

- **The anisotropy of a variogram given as `sac` is followed
  throughout.**
  [`kriging_adequacy()`](https://elkronos.github.io/gis_modeling_toolkit/reference/kriging_adequacy.md)
  read the variances of its blocks, and
  [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  the reliability, as if every pair lay in one direction; `kr_gain`
  could fall below 0.

- **Distinct 16-digit IDs stored as doubles are no longer merged.** sf
  reads Integer64 fields that way.
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  gave such cells wrong weights and too small Kish standard errors,
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  dropped features in overlapping polygons, and folds by location or by
  label held several sites or folds out as one. Such an ID is now
  written digit by digit, so text IDs made with
  [`as.character()`](https://rdrr.io/r/base/character.html) from numbers
  of 2^53 or more (“9.1e+15”) no longer match it.

- **[`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md)
  and
  [`cv_gam()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gam.md)
  fit the NA level of a factor as a level.** Rows at the level
  [`addNA()`](https://rdrr.io/r/base/factor.html) makes were counted in
  `n` but dropped by ‘mgcv’, and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  and the diagnostic plots matched rows to the wrong fitted values.
  Refit any GAM that has such a predictor.

- **[`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  returns the points of one layer in one dimension.** From a layer that
  is XYZ throughout but mixes geometry types it returned XYZ and XY
  points together, whose coordinates and distances sf misreads. They now
  come back in XY, with a warning of class `spatialkit_zm_dropped`.

- **[`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  decides once, for the whole layer, whether coordinates without a CRS
  are degrees.** A short line in a planar layer could get a midpoint
  computed as if in degrees.

- **Random and k-means seeds fall on both sides of longitude 180.** In a
  longitude/latitude `boundary` that crosses it, however it is written
  (175 to 185, 175 to -175, or cut at 180),
  [`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md)
  and
  [`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md)
  left one side empty, or never returned. A boundary round a pole is
  seeded up to the pole, with or without ‘lwgeom’, and the box of the
  whole globe is seeded where it stopped with an error. A boundary that
  s2 reads as ground outside its bounding box stops with an error of
  class `spatialkit_box_missed`.

- **Cells built across longitude 180 and returned in degrees keep their
  ground.** With a `boundary` cut at 180, s2 refused some cells of every
  method, and triangles across 180 could come back with areas up to 43%
  off.
  [`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md)
  repairs polygons across 180 in one piece.

- **A grid sized by `cellsize` in degrees covers its whole boundary.**
  Over a boundary across longitude 180,
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  and
  [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  left up to nearly all of it without a cell and said nothing, or
  stopped with “zero cells”. The grid is laid across 180 now, including
  over boundaries more than half the globe wide or round it, and with
  cells wider than the boundary. Edges over a degree long follow the
  parallel, not the great circle: a box from 10 to 50 east at 50 to 55
  north lost a fifth of its ground. Grids whose cells and boundary edges
  span a degree or less, away from 180, are unchanged.

- **Polygons and lines without a CRS are read as degrees only when their
  shapes fit longitude and latitude.** They were judged by the points
  that stand for them, so planar shapes round centres within 180 and 90
  were moved as degrees. A boundary or `blocks` without a CRS that meets
  such planar data is read in their plane; one apart from them (degrees
  beside UTM metres) is judged on its own, as before.

- **[`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  and
  [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md)
  keep AICc and LOOIC for copies of a layer on two datums.** Moved back
  to EPSG:4326, copies on WGS 84 and ED50 or NAD27 could lie metres
  apart, and the fits were said to be on different rows. They are
  compared from the coordinates they were given with, within what PROJ’s
  own paths between the two CRSs differ by.

- **A row that a supplied fold repeats in `test` is scored once,** with
  a warning of class `spatialkit_fold_test_repeated`. It was scored as
  often as it was named.

- **[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) on a copy
  of a Bayesian fit given other data agrees with
  [`predict()`](https://rdrr.io/r/stats/predict.html).** With ‘brms’
  before 2.23.0 the values could differ by up to two standard deviations
  of the response. With any version, a row whose categorical predictor
  is missing, or has a level the model was not fitted with, got the
  reference level’s value; it is now `NA`.
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md)
  return `NA` for such a row also when the factor has `NA` among its
  levels.

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  detrends correctly on columns named `.`, `pi`, `.sac_dot`, `.sac_x` or
  `.sac_y`.

- [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  gives the right polygon IDs, and keeps the columns, of features that
  have a column named `.grp_a`, `.grp_b`, `..pre_join_row_id` or
  `..poly_area`, or a second geometry column.

- **Voronoi cells of points on one circle could overlap or be missing.**
  For a ring of points, or a grid turned by some angle, GEOS can return
  a diagram that does not tile the plane, and
  [`create_voronoi_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_voronoi_polygons.md)
  and `build_tessellation(method = "voronoi")` passed it on, often
  without a warning: the 108 cells of an 18 x 6 grid turned 15 degrees
  summed to 11.8 times the area they stand in. The diagram is now
  checked, and drawn again with the points moved by a few parts in 10^9
  of the extent, or at most three in 10^7, when it is not a partition.

- **`build_tessellation(method = "triangles")` no longer returns
  triangles without area** on a turned grid, nor assigns points to them.

- **Longitudes written 0 to 360 are read on the circle.** A layer on
  both sides of Greenwich in that form was projected about longitude
  180, with distances 0.8 to 1.3 times the true ones over Britain. Lines
  that cross longitude 180 in a layer that covers the globe keep their
  own midpoint, and a polygon written from 359 to 1 is centred on 0.

- **Mallows’ `cp` counts only cells that hold a response.** Where the
  response covers part of the points,
  [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  charged for cells that carry no mean, which pulled the count that `cp`
  chooses to coarser ones. Layers with a response on every row are
  unchanged.

- **[`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  and
  [`cv_block_size_sweep()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_block_size_sweep.md)
  build their folds on the rows a model can use**, as the `cv_*()`
  functions do. On a layer that also carries rows without a response,
  blocks were laid out and balanced over those rows too.

- [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  no longer places a grid’s own locations outside the area by the last
  bits of their coordinates.

- [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  keeps the largest-overlap rule when one row is empty, and warns when
  points or lines among the polygons stop it from being used.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  returns the right mean and standard deviation for a predictor named
  like one of its own output columns (`resp_mean_*`), and the right
  design effect for the rows without a cell when one of them has no
  response. A partly named `agg_funs`, such as
  `list(mean, md = median)`, keeps the names it has: the second gives
  `resp_md_*`, not `resp_agg2_*`.

- The spatial share of a Gaussian process is reported only under an
  identity link. With `gaussian(link = "log")` it mixed two scales, and
  a strong surface could read as “no signal above floor”.

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  detrends on predictors whose names are not syntactic, in place of
  falling back to the raw response.

- **Edges of a boundary in longitude and latitude are followed when it
  is projected.** Only its corners were moved, and straight lines drawn
  between them cut off ground: of 2,000 points inside a rectangle around
  the United States, 243 were in no cell and got no surface. Long edges
  are now given more vertices first, the same ones in polygons that
  share an edge.

- **A boundary more than 180 degrees wide is no longer read as one
  across longitude 180** when the points show which it is, or when it
  runs the whole way round. Hexagons and squares on a box from -170 to
  170 were laid on the other side of the globe, and a box from -180 to
  180 was refused.

- **`reliability` in
  [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  counted the nugget twice**, in the correlation and in the noise, so it
  was too low on noisy data and could choose a coarser level. The mean
  correlation inside a cell and over the layer is now also right where
  the range is short against the block: it was up to a third too low at
  a range of 3 percent of the side.

- **The degrees of freedom of a cell with more than `deff_max_n` rows
  were too high**, by about the number of rows over `deff_max_n`, under
  `deff = "variogram"`: 53 for 18 in a cell of 1,500 rows. Its intervals
  are wider now.

- **`estimate_sac_range(detrend = "reml")` fits by REML** when a column
  name is not syntactic or a factor has a level no row holds. It fell
  back to least squares and said that REML had not converged.

- **[`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  compares repeated folds row by row and fold by fold.** With a row held
  out more than once, a model that could not predict its hardest rows
  was scored without them beside one that was scored with them.

- **One row that cannot be predicted no longer takes its fold out of the
  coverage and CRPS of
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md).**

- The score on the held-out part in
  `select_features_forward(select_on = "split")` follows `seed`, and the
  call leaves the session’s random stream as it was.
  [`cv_block_size_sweep()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_block_size_sweep.md)
  lays its folds with the `boundary` and `pointize` in `...`, as it
  already scored with them.

- The clusters of `make_folds(method = "knndm")` and the triangles of a
  lattice do not depend on the order of the rows. Both can differ from
  the earlier ones for the same `seed`.

- The midpoint of a long line in degrees follows the line, and no longer
  depends on the other rows. In a layer that covers the globe it was
  measured in Mercator: 35 degrees north for a line from 0 to 60, now
  30.

- A `units` predictor in
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  is converted to the unit of the training data. Metres and kilometres
  were compared as bare numbers.

### New warnings and errors

- [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  warns when a grid laid in degrees leaves more than a percent of
  `boundary` without a cell, with class `spatialkit_grid_partial`, and
  when it reads a boundary edge over 180 degrees wide the short way
  round, across longitude 180.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  with blocks of a given size or `auto_range`, and
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md),
  warn on a layer that covers the globe, with class
  `spatialkit_global_distances`: they measure in Web Mercator there.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  warns when `buffer`, `block_size` or `phi` is a result of
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  measured in a CRS whose lengths differ from those of the folds, such
  as feet on a layer in metres. The number is used as given.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  warns, with the reason, when it could not compare the blocks with the
  autocorrelation range.

- [`kriging_adequacy()`](https://elkronos.github.io/gis_modeling_toolkit/reference/kriging_adequacy.md),
  `summarize_by_cell(deff = "variogram")` and
  [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  refuse a variogram model tilted out of the plane (gstat’s `ang2`,
  `ang3` and `anis2`), which they ignored.

- [`plot_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_folds.md)
  refuses a layer the folds were not built on, such as the same one
  re-sorted without `..row_id`; it drew the points in the wrong folds.
  The `$folds` of a
  [`model_outcomes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_outcomes.md)
  result are refused there and in the `cv_*()` functions too: they had
  lost the record of their layer.

- [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  and
  [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md)
  warn, with class `spatialkit_predictor_replaced`, when a column they
  add replaces a predictor of the model (`DI`, `DI_location`, `AOA`,
  `.pred`, `.pred_se`).

- `predict_surface(se = TRUE)` warns, with class `spatialkit_se_failed`
  and the backend’s own error, when the posterior draws fail.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  also refuses an ID column named like one of its per-variable columns,
  and a geometry column of `cells_sf` named like a column of its result.

- [`predict()`](https://rdrr.io/r/stats/predict.html) stops when a date,
  date-time or duration predictor arrives in another class or unit, and
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  when it comes in another class than the training data’s. A random
  forest read the other unit without a word.

- [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md)
  and
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  warn when the models are scored on different numbers of rows.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  warns, with class `spatialkit_fold_args_ignored`, of an argument the
  chosen `method` does not read, and stops on a misspelt
  `predictor_vars` or an invalid `range_frac`, which switched its
  leakage check off. It and
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  stop when the response is among `predictor_vars`.

- [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  warns of the `levels` it drops and names `sample_n` where that is the
  bound.

- [`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md)
  stops at once on a response among the candidates or a name no formula
  can hold, and warns with the reason when a set cannot be
  cross-validated.

- [`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  refuses `classification` and `probability` forests, a non-logical
  `include_coords`, and a predictor named `..x` or `..y` beside
  `include_coords = TRUE`.
  [`predict()`](https://rdrr.io/r/stats/predict.html) on a forest
  refuses `type = "se"`, which returned the predictions.

- [`gwr_model_selection()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gwr_model_selection.md)
  refuses the categorical and binary responses
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  refuses, and the GWR functions refuse an `adaptive` that is not `TRUE`
  or `FALSE`.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  and
  [`kriging_adequacy()`](https://elkronos.github.io/gis_modeling_toolkit/reference/kriging_adequacy.md)
  refuse an ID column named like a column of their result, and
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  a name used twice in `agg_funs`.

- [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  refuses rows that all share one location.

- [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  returns `NULL` with a warning, and
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  a table without it, where rows that share a location would make more
  than 50 million neighbour weights, about 7,000 rows at one place.

- [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md),
  [`cv_block_size_sweep()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_block_size_sweep.md),
  [`gp_lengthscale_bounds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gp_lengthscale_bounds.md),
  [`fold_separation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fold_separation.md)
  and
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  name a setting they cannot use, in place of a base R error.

- [`predict()`](https://rdrr.io/r/stats/predict.html) stops when a
  `units` predictor arrives in another unit than at fit time, and the
  fitters refuse a `units` response, which failed later with an
  unrelated message.

- [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md)
  and
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  also warn when the models are scored on as many rows but not on the
  same ones, and
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  when a GAM did not converge.
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md)
  refuses `type = "link"`.

- [`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md)
  refuses values outside 0 to 1 under `family = "beta"`, locations that
  share one coordinate, and a response beyond about 1e75.

- [`model_outcomes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_outcomes.md)
  refuses a metric named like a column of its table.

- `cv_bayes(parallel = )` fits the folds one at a time, with a warning,
  when ‘rstan’ is already loaded: its compiler crashed in every forked
  worker.
  [`model_outcomes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_outcomes.md)
  never forks for a Bayesian model.

### Other fixes

- [`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md),
  [`cv_gam()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gam.md)
  and `estimate_sac_range(detrend = "reml")` no longer hang where
  `OMP_THREAD_LIMIT` is below the number of threads an OpenMP build of
  OpenBLAS asks for. Loading the package lowers the number of OpenMP
  threads to that limit, through the suggested package ‘RhpcBLASctl’;
  without it a message says what to do. The examples and vignettes hung
  the same way, which was the error on CRAN’s two Fedora machines. See
  [`?"spatialkit-options"`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit-options.md).

- [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  keeps its result when `fold_info_fn` returns different types in
  different folds: the column comes back as character, with a warning of
  class `spatialkit_fold_info_types`. It stopped after every fit.

- Folds are no longer refused as built from other data when their own
  layer has moved to a CRS on another datum (GDA94 to GDA2020, say),
  when a longitude of 180 has become -180, or when the data are a small
  part of the layer they were built on.

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  takes predictors of class `units`, and
  `summarize_by_cell(conf_level = )` columns of that class.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  joins ordered cell IDs whose levels differ, and takes an ID that is an
  empty string.

- [`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md)
  checks the values of the response only on the rows it fits.

- [`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  accepts a response from
  [`tapply()`](https://rdrr.io/r/base/tapply.html) or
  [`table()`](https://rdrr.io/r/base/table.html).

- [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  stops, naming the column, when `polygon_id_col` is the geometry column
  of the polygons.

- Distinct negative `integer64` cell IDs no longer make
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  warn of “0 duplicated value(s)”.

- `ensure_projected(purpose = "area")` measures the distortion of
  polygons that carry M on the polygons, not on a grid over their
  bounding box, and it and
  [`harmonize_crs()`](https://elkronos.github.io/gis_modeling_toolkit/reference/harmonize_crs.md)
  no longer keep an outdated `crs_assumed` attribute, which made
  [`predict()`](https://rdrr.io/r/stats/predict.html) refuse the
  training rows.

- The line of [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  on an anisotropic range is labelled as the east-west section of the
  model.

- `predict_surface(se = TRUE)` returns `.pred_se` for a GWR.

- [`predict()`](https://rdrr.io/r/stats/predict.html) on a Bayesian fit
  takes 0/1 for a logical predictor and the reverse, and ignores a
  response column of any type in `newdata`. Each made every prediction
  `NA`.

- [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  accepts dates, date-times and durations, and removes a `DI_location`
  column left by an earlier call.

- [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  gives the same test for `weights` in any unit; small ones were
  refused.

- A seed count that is not whole is rounded down;
  [`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md)
  and
  [`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md)
  stopped on it.

- `build_tessellation(method = "triangles")` takes one MULTIPOINT of
  three or more vertices.

- [`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  fits `splitrule = "poisson"` on large counts.

- [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md)
  takes `cell_size` for points along one axis and `n_cells` up to its
  documented maximum.
  [`kriging_adequacy()`](https://elkronos.github.io/gis_modeling_toolkit/reference/kriging_adequacy.md)
  takes neighbour limits above R’s largest integer.
  [`cell_values_at()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cell_values_at.md)
  takes cells with an empty geometry of any type.

- Folds keep a CRS that has no name, so a layer in another unit is not
  compared with them as if it were in the same one.

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) show errors below
  0.001 or from 1e6 to four significant digits,
  [`print()`](https://rdrr.io/r/base/print.html) on a GWR selection
  takes `n = Inf`,
  [`plot_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_folds.md)
  leaves out the legend above 20 folds, and the `formula` of
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  and
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  is one string.

- Faster: clipping cells to a detailed boundary (about 5 times on 5,000
  cells), Moran’s I with many rows at one location,
  [`fold_separation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fold_separation.md)
  on leave-one-out folds, the design effect over many cells, and the
  reduction of MULTIPOINT and MULTILINESTRING layers to points.

- [`fit_gam_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gam_model.md)
  keeps a predictor whose offset is far larger than its spread, such as
  a date-time over a few minutes; it was dropped without a word. A
  skewed predictor in `smooth_vars` is no longer rounded away from 2,000
  rows, and as few as 4 distinct locations are enough by default.

- [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  and
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  take a model without predictors, and
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  matches a vector of fold labels to row ids of any type.

- [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md)
  keeps to `n_cells` on a layer that is almost a line (one of 100 km by
  0.1 m got 100,000 cells for 10,000, and by rounding error alone a
  billion), and warns of new levels once for the whole surface.

- Points held in a general geometry column (`sfc_GEOMETRY`) are read;
  under some releases of sf every function stopped on them.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  leaves a cell without an ID empty, where it got the rows that are in
  no cell.

- [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  and
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  take very large and infinite counts, or name the argument.

- Less memory for
  [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  with sparse `weights` (64 MB for 1.7 GB at 12,000 rows), and faster
  assignment of polygons that overlap two cells equally.

## spatialkit 3.0.0

CRAN release: 2026-11-23

This release follows 2.0.0, published on CRAN on 2026-09-11. It adds a
choice of the number of cells from the data
([`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md),
[`select_resolution()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_resolution.md)),
pooled cell values with intervals as the default of
[`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md),
density-weighted seeds as the default partition, and a GWR the package
solves itself, without GWmodel. Read Breaking changes before upgrading a
running analysis.

### Breaking changes

#### Defaults that change results

- **[`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  adds pooled values by default (`estimate = "pooled"`).** Beside each
  mean it returns `..pooled_*`, `..pooled_w_*` and `..pooled_target_*`
  for every numeric response and predictor, and the attributes
  `"pooled"` and `"intervals"`. Every column 2.0.0 returned is
  unchanged. The default call can now raise the warnings of the pooled
  values (`spatialkit_pool_unavailable`, `spatialkit_pool_degenerate`,
  `spatialkit_pool_few_cells`, `spatialkit_no_structure` and others),
  and small or unstructured layers raise several. `estimate = "mean"`
  leaves the pooled columns and their attributes out.

- **`get_voronoi_seeds(method = "kmeans")` and
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md)
  build density-weighted seeds by default (`partition = "density"`).**
  Each point is weighted by its local density, so cells are small where
  observations are dense and hold about the same number of observations
  each once there are more cells than dense places. The seeds are the
  best of 3 k-means++ starts (`kmeans_nstart = NULL`, `nstart = NULL`).
  Every default call returns other seeds and other cells.
  `partition = "kmeans"` restores
  [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html) from 10
  random starts; on gridded locations its seeds can still differ,
  because the coordinates are now centred and scaled before clustering.

- **[`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md)
  draws from the session’s random stream by default
  (`set_seed = NULL`).** The 2.0.0 default, 456, returned the same
  seeding on every call, even inside a loop over
  [`set.seed()`](https://rdrr.io/r/base/Random.html). `set_seed = 456`
  restores the 2.0.0 seeds.

- **[`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  weights the predictors by the model’s variable importance by default
  (`weights = "auto"`).** It uses `pmax(importance, 0)` when the model
  carries a finite importance for every predictor and has out-of-bag
  skill, and equal weights otherwise; `params$weights_source` says
  which. `weights = NULL` restores the equal weights of 2.0.0.

- **[`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  measures location for models that predict from it.** A GWR fit, a
  Bayesian GP fit and a random forest fitted with
  `include_coords = TRUE` get a location index (`DI_location`), and a
  point is inside only when it is inside on both indices. The location
  index refuses a `train_sf` in a geographic CRS; project it or pass
  `coords = "no"`. For a forest, a row outside on location is `FALSE`
  where a missing predictor made it `NA`. `coords = "no"` restores the
  2.0.0 result for a GWR or Bayesian fit; for a forest it leaves the
  coordinates out of both indices.

- **[`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  splits an unordered factor or character predictor with
  `respect.unordered.factors = "order"`.** ranger’s default, `"ignore"`,
  splits on the order in which the levels are stored, so forests with
  such a predictor change. `$info$respect_unordered_factors` records the
  setting and [`print()`](https://rdrr.io/r/base/print.html) shows it.
  Passing `respect.unordered.factors = "ignore"` through `...` restores
  the 2.0.0 forest.

- **[`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  samples with `adapt_delta = 0.99` by default, up from 0.9.**
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md),
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  and any other call that leaves `control` unset do the same. At 0.9
  ordinary layers left a few divergent transitions, and a single one
  sets `convergence_ok` to `FALSE`. Sampling takes longer, and a fit at
  a given seed draws different values.
  `control = list(adapt_delta = 0.9)` restores the 2.0.0 setting.

- **`fit_bayesian_spatial_model(standardize_predictors = TRUE)` scales
  its automatic slope prior to the response.** The prior is
  `normal(0, 2.5 * sd(y))` under an identity link and
  `normal(0, 2.5 * sd(log(y)))` for the lognormal families; other links
  keep `normal(0, 5)`, the 2.0.0 prior for every family. On a response
  in dollars the fixed prior shrank a real slope to almost nothing.
  `$info$b_prior` records the prior used. Passing
  `prior = brms::set_prior("normal(0, 5)", class = "b")` restores the
  2.0.0 prior.

- **[`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md)
  accepts a candidate by the rule `rule = "se"`.** Its pooled gain must
  exceed `tol` and the mean of its per-fold gains must exceed `se_mult`
  (default 1) standard errors of that mean. With the 2.0.0 default,
  `tol = 0`, any gain was accepted, so the selections change.
  `rule = "tol"` restores the 2.0.0 test.

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  returns `NA` where its WSS curve has no elbow
  (`on_no_elbow = "na"`).** The count it returned there was where the
  chord rule lands on a curve with no bend, about the square root of
  `max_levels` whatever the points. A layer of one or two points, or of
  one location, also gives `NA`, where it gave 1. A warning of class
  `spatialkit_no_elbow` carries the count. `on_no_elbow = "warn"`
  returns the count with that warning.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  bins the variogram at adaptive lags (`lags = "adaptive"`).** The first
  bin ends where the closest `max(50, n / 4)` pairs lie and the rest
  widen geometrically to the cutoff. The 2.0.0 fifteen equal bins hid
  structure shorter than the first bin. Ranges, nuggets and the block
  sizes of `make_folds(auto_range = TRUE)` change. `lags = "equal"`
  restores the 2.0.0 bins.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  tests for spatial structure before it returns a range
  (`structure_alpha = 0.05`).** The test is Moran’s I of the modelled
  variable on its 2, 4, 8 and 16 nearest neighbours,
  Bonferroni-adjusted. When it finds none, the result is `NA` with the
  `rejected_reason` “no spatial structure detected at the
  nearest-neighbour scale”. `structure_alpha = 1` switches the test off.

- **The GWR functions choose the default bandwidth by a search of their
  own.** With `bandwidth = NULL`,
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md),
  [`gwr_model_selection()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gwr_model_selection.md)
  and
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  score 16 log-spaced bandwidths and refine the best, where
  [`GWmodel::bw.gwr()`](https://rdrr.io/pkg/GWmodel/man/bw.gwr.html)’s
  golden-section search returned a near-global bandwidth when AICc had
  two minima. When rows share a location, the search minimises the
  leave-one-location-out sum of squares, not AICc, with a warning of
  class `spatialkit_gwr_repeated_locations`. `info$bandwidth_search`
  keeps the scored curve. Supplying `bandwidth` fixes it; no argument
  reruns the 2.0.0 search.

- **`plot_tessellation_map(labels = TRUE)` reads the first ID column the
  layer has (`label_col = NULL`).** The order is `poly_id`,
  `polygon_id`, `id`, `cell_id` and `grid_id`, the order in which
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  reads a polygon layer’s IDs. The 2.0.0 default read `grid_id` alone,
  which no layer the package builds carries, so it drew no labels.
  `label_col = "grid_id"` restores it.

#### Across the pipeline

- **FNN moves from Suggests to Imports.** The nearest-neighbour searches
  use it, the one behind the density partition among them. The package’s
  exact searches remain for a session in which FNN cannot be loaded;
  they give the same results in a time that grows with the square of the
  number of locations.

#### Measure spatial autocorrelation

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  fits its variogram model without iteration.** For each trial range the
  nugget and partial sill are solved exactly under gstat’s criterion, so
  the same layer gives the same verdict, range and nugget in any unit
  and row order. Every range and nugget moves a little, only the
  exponential family is fitted, and the `rejected_reason` “variogram
  model did not converge” no longer occurs. No argument restores the
  2.0.0 fit.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  never returns the largest directional range in place of an all-pairs
  fit.** Where the all-pairs fit identifies no range, or its range runs
  past the largest lag fitted, the result is `NA`. The directional
  ranges are still attached, and `anisotropy_used` is always `FALSE`. No
  argument restores the 2.0.0 result.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  needs 30 distinct locations as well as 30 rows.** Rows that share a
  location are one place to the variogram and to the test for structure.
  A layer of 30 or more rows at fewer distinct locations gets the
  unclassed `NA` whose `rejected_reason` gives the count. So
  `summarize_by_cell(deff = "variogram")` falls back to Kish and
  `make_folds(auto_range = TRUE)` builds geometric blocks on such
  layers. No argument restores the 2.0.0 result.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  words one `rejected_reason` differently.** Where fewer than three lag
  bins hold point pairs it reads “no variogram model could be fitted:
  fewer than three lag bins hold point pairs”, where 2.0.0 read “no
  variogram model could be fitted (singular fits)”. Both start “no
  variogram model could be fitted”, which a script can compare instead.

#### Choose a resolution

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  fits each count as the best of 25 k-means++ restarts**, where 2.0.0
  ran `stats::kmeans(nstart = 5)`. Its WSS curve rose at one or two
  steps on clustered layouts, and the elbow rule could select such a
  bump. The elbow is now read on log-log axes and counts only where the
  curve sags clearly below a straight line. Counts can differ from
  2.0.0’s, most on clustered layers. No argument restores the 2.0.0
  sweep.

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  keeps the criterion it is given.** Supplying both `response_var` and
  `predictor_vars` switched the default `criterion = "geometric"` to
  `"combined"`, also when `"geometric"` was named. Such a call now
  returns what the call without the two variables returns. Naming
  `criterion = "combined"` takes the path of the switch; no argument
  restores its 2.0.0 ranking.

- **`determine_optimal_levels(criterion = "combined")` ranks the counts
  around the elbow by the log-log sag of the WSS curve alone.** Moran’s
  z of the cell means stays in `attr(, "diagnostics")` but no longer
  ranks: its \|z\| is near 0 at the coarsest counts it scores whatever
  the response, so it put the lowest count first. With an elbow the
  elbow comes first; with none the order is that of `"geometric"`. No
  argument restores the 2.0.0 ranking.

- **`determine_optimal_levels(criterion = "morans_i")` raises a warning
  of class `spatialkit_diagnostic_ranking`.** It still ranks by Moran’s
  z of the cell means, which grows as cells get finer than the
  autocorrelation range and so favours fine counts whatever the data.
  The warning names
  [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  and
  [`select_resolution()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_resolution.md)
  as the alternative. The counts are unchanged.

#### Build the cells

- **`build_tessellation(method = "voronoi")` on seeds builds cells over
  the data the seeds stand for.** Without a boundary, 2.0.0 clipped the
  cells to the seeds’ own hull, and the assignment dropped the
  observations outside it. The seeding functions now attach the boundary
  they drew in, or the hull of the points they clustered, as
  `attr(, "cover")`, and the cells are built over it. Passing `boundary`
  sets the extent; no argument restores the clip to the seeds’ hull.

- **[`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md)
  stops on a number of starts that is not whole**, such as
  `kmeans_nstart = 2.5`, under the default density partition, with
  “`kmeans_nstart` must be NULL or a single positive whole number of
  starts”. With `partition = "kmeans"` the call returns as in 2.0.0.

#### Assign and summarise

- **[`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  stops on a duplicated or missing value in the polygon ID column.** In
  2.0.0 nine polygons keyed by a zone attribute called `id`, which
  repeats, came back as three. When rows that share an ID are parts of
  one unit, merge them first, for example with
  `dplyr::summarise(dplyr::group_by(polygons_sf, <ID column>))`. No
  argument restores the 2.0.0 result.

- **`summarize_by_cell(deff = "variogram")` falls back to `"kish"`, not
  to the uncorrected standard error, when no usable variogram exists.**
  A warning of class `spatialkit_deff_fallback` gives the reason, and a
  new column `deff_method` names the correction each row carries. A
  variogram refused for want of spatial structure gives a design effect
  of 1, with a warning of class `spatialkit_deff_no_structure` naming
  the predictor columns. `deff = 1` gives the uncorrected standard
  errors.

- **`summarize_by_cell(deff = "kish")` estimates one ICC per
  predictor.** 2.0.0 pooled one ICC over every predictor listed, so
  listing a second predictor changed the first one’s standard error.
  `attr(, "icc")$pred` and `attr(, "deff_applied")$icc_pred` are vectors
  named by predictor. No argument restores the pooled ICC.

- **`summarize_by_cell(deff = "kish")` returns `NA` standard errors for
  a column whose ICC cannot be estimated.** That is a column with values
  in one cell only, or fewer than two cells holding two or more of its
  values. 2.0.0 returned the uncorrected standard errors under the
  corrected label. `..neff_*`, `..ci_*` and `cell_weight` are `NA` in
  those cells too, and a warning of class `spatialkit_icc_unavailable`
  names the columns. `deff = 1` gives the uncorrected standard errors.

#### Fit a model

- **[`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  sets `$info$convergence_ok` by stricter checks.** It is `FALSE` on any
  divergent transition, an R-hat above 1.05, an R-hat above 1.01 with
  fewer than 100 effective draws per chain, a bulk or tail effective
  sample size under 100 per chain, or an E-BFMI under 0.3. Short runs
  that passed in 2.0.0 can fail. One warning of class
  `spatialkit_convergence` names each failed check and its remedy. No
  argument restores the 2.0.0 checks.

- **[`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  solves the local regressions itself, and GWmodel is no longer needed**
  to fit, predict, cross-validate or select (`sp` still is). The solve
  is pivoted QR on predictors centred in each window. A coefficient a
  rank-deficient window cannot estimate is `NA`, with a warning of class
  `spatialkit_gwr_rank_deficient`, where 2.0.0 stopped the fit. On
  windows of full rank the results equal
  [`GWmodel::gwr.basic()`](https://rdrr.io/pkg/GWmodel/man/gwr.basic.html)’s
  to rounding. `fit$engine` is a list in GWmodel’s layout, not an object
  of class `gwrm`. No argument restores the 2.0.0 engine.

- **[`new_spatial_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/new_spatial_fit.md)
  stops on a fit its methods cannot use.** The error names the argument:
  `data_sf` must be an sf object with a geometry column, `response_var`
  one attribute column, `predictor_vars` attribute columns other than
  the response, and `formula` must hold the response on its left and use
  the columns `predictor_vars` names on its right. A `fit_fn` that
  passed `st_drop_geometry(train_sf)` must pass `train_sf`; a column
  derived inside `fit_fn` must be added to `train_sf` or left out of
  `predictor_vars`. No argument restores the 2.0.0 checks.

#### Check a fit in sample

- **The metrics frames gain `n_MAPE` and `n_SMAPE`.**
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md),
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  and the `overall` and `fold_metrics` of the `cv_*()` functions and
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  carry the rows each percentage error was averaged over. The columns
  follow `Adj_R2`, so code that addresses the metric columns by position
  is unaffected; code that pins the exact column set needs the two
  names.
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)’s
  `fold_metrics` and
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  gain `convergence_ok` in the same way. No argument removes the new
  columns.

#### Cross-validate and compare

- **[`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  stops when it cannot build its shared fold set.** In 2.0.0 it logged a
  line and fell back to each backend’s default blocks, so the comparison
  ran on folds the caller had not asked for. The error gives the reason.
  No argument restores the fallback.

#### Choose predictors

- **[`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md)
  gives every learner a baseline to beat.** A forest or a GWR in 2.0.0
  had none, so at least one variable was always selected. The baseline
  is now the learner’s own null model (a GWR fits one), the new
  `null_fn`, or the mean of each training fold, and the selection can be
  empty. No argument restores the 2.0.0 behaviour.

#### Set options, catch conditions and clear caches

- **[`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md),
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  and
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  raise classed R warnings where they logged a line**, so
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html),
  [`withCallingHandlers()`](https://rdrr.io/r/base/conditions.html) and
  `options(warn = 2)` see them. They cover rows dropped before a fit
  (`spatialkit_rows_dropped`), a constant predictor
  (`spatialkit_constant_predictor`), features in no polygon
  (`spatialkit_unassigned`) and fewer folds than asked for
  (`spatialkit_k_reduced`, with fields `k_requested` and `k`).
  [`?"spatialkit-conditions"`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit-conditions.md)
  lists every class. No argument restores the log lines.

### New features

#### New functions

- [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  and
  [`select_resolution()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_resolution.md)
  choose the number of cells from the data. By default the profile
  scores one size, about 4.5 observations per cell
  (`obs_per_cell = "auto"`), for pooled cell values
  (`estimate = "auto"`). `levels` or `n_levels` give a ladder of counts
  instead, scored by Mallows’ Cp, the reliability of the cell means, the
  WSS elbow and the leave-one-out error.
  [`select_resolution()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_resolution.md)
  reads a count off the profile with its flat region, and
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) set the
  criteria side by side.
  [`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md),
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md)
  and
  [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  take a profile or a selection as the count. See
  [`vignette("resolution")`](https://elkronos.github.io/gis_modeling_toolkit/articles/resolution.md).

- [`cell_values_at()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cell_values_at.md)
  returns the value and interval of the cell at other locations, with
  each location’s distance from the nearest observation. See
  [`vignette("cells")`](https://elkronos.github.io/gis_modeling_toolkit/articles/cells.md).

- [`kriging_adequacy()`](https://elkronos.github.io/gis_modeling_toolkit/reference/kriging_adequacy.md)
  computes, beside the plain means, what block kriging would give each
  cell from a fitted variogram: the kriged estimate and variance, the
  error variance of the plain mean under the same variogram
  (`plain_var`) and the share of it kriging removes (`kr_gain`), with a
  cross-validated check of the kriging variance. See
  [`vignette("cells")`](https://elkronos.github.io/gis_modeling_toolkit/articles/cells.md).

- [`sac_nugget()`](https://elkronos.github.io/gis_modeling_toolkit/reference/sac_nugget.md)
  returns the nugget variance behind an
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  result. See
  [`vignette("spatial-cross-validation")`](https://elkronos.github.io/gis_modeling_toolkit/articles/spatial-cross-validation.md).

- [`fold_separation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fold_separation.md)
  measures, for each fold, the distance from every held-out point to its
  nearest training point. Given `prediction_points`, it sets those
  distances beside the distances from the locations to be predicted to
  the data, and says whether the cross-validated error tends to read low
  or high for that map. See
  [`vignette("spatial-cross-validation")`](https://elkronos.github.io/gis_modeling_toolkit/articles/spatial-cross-validation.md).

- [`cv_block_size_sweep()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_block_size_sweep.md)
  runs one cross-validation at a ladder of block sizes, with random
  folds as the reference, and returns the error at each size with its
  fold-to-fold spread and the estimated autocorrelation range;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  curve. A fit budget (`max_fits`) refuses a sweep that would run past
  it. See
  [`vignette("spatial-cross-validation")`](https://elkronos.github.io/gis_modeling_toolkit/articles/spatial-cross-validation.md).

- [`plot_cv_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_cv_metrics.md)
  draws one point per fold for a metric of a `cv_*()` or
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  result, sized by the held-out rows, with the pooled value as a dashed
  line.
  [`plot_calibration()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_calibration.md)
  draws the observed against the nominal coverage of
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)’s
  predictive intervals, pooled and per fold. See
  [`vignette("spatial-cross-validation")`](https://elkronos.github.io/gis_modeling_toolkit/articles/spatial-cross-validation.md).

#### Prepare the data

- [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  gains `purpose = c("distance", "area")`. `"area"` chooses among
  equal-area projections, for densities or rates per cell. The CRS
  chosen for lon/lat input comes with `attr(, "crs_choice")`, the
  candidates and each one’s measured distance error, and projected input
  has its area distortion measured and logged as a warning above 1
  percent.

- [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  records the rows it drops in `attr(x, "dropped")` (`n`, `which`,
  `row_id`, `reason`). Every fit carries the count as `$info$n_dropped`,
  and every `cv_*()` result as `n_dropped`. The prepared layer has the
  class `"spatialkit_rows"` after `"sf"`; `[` and the `dplyr` row verbs
  return it without the record.

#### Measure spatial autocorrelation

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  gains `detrend = c("ols", "reml")` and `reml_max_n`. A variogram of
  least-squares residuals underestimates the range (Lark, Cullis and
  Welham 2006). `"reml"` fits the trend and an exponential-plus-nugget
  covariance together with
  [`nlme::gls()`](https://rdrr.io/pkg/nlme/man/gls.html), on at most
  `reml_max_n` points. The default `"ols"` detrends as 2.0.0 did. nlme
  joins Suggests.

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  reads rows that share a location as one place: the test for structure
  uses the location means, pairs at zero separation enter no lag bin,
  and their semivariance is returned as `zero_lag_semivariance`. It
  refuses a variogram that falls with distance over its shorter lags,
  and a fitted range shorter than the shortest lag fitted, each with its
  own `rejected_reason`.

- Every classed
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  result carries its nugget (`attr(, "nugget")`), whether the nugget
  sits at the bound of the fit (`nugget_at_bound`), the shortest lag
  resolved (`first_lag`) and the semivariance of nearest-neighbour pairs
  (`short_lag_semivariance`). It also keeps the four directional
  variograms with `directional_status`. The result gains a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method, and
  [`print()`](https://rdrr.io/r/base/print.html) names the unit and the
  CRS of the range.

#### Choose a resolution

- `build_tessellation(approx_n_cells = )`, `get_voronoi_seeds(n = )`,
  `create_grid_polygons(target_cells = )` and
  `create_grid_polygons_cached(target_cells = )` accept the ranked
  counts of
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  (the first is used), a
  [`select_resolution()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_resolution.md)
  result or a
  [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md).
  Given a selection or a profile, the k-means seeding functions return
  the centres the profile scored.

- [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  gains `on_no_elbow = c("na", "warn", "error")` and
  `select_on = c("all", "split")`. `"split"` reads the response on one
  of two spatially blocked halves and returns the row positions of both,
  so estimates can be made on the half the selection never saw.
  [`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  and
  [`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md)
  take `select_on` too. The model-aware criteria of
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  now run with a response and no predictors.

#### Build the cells

- [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  and
  [`create_voronoi_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_voronoi_polygons.md)
  gain `cover`, the observations or polygon the cells must hold when the
  seeds were made elsewhere. Seeds with neither a boundary nor a cover
  raise a warning of class `spatialkit_no_cover`. A hex or square
  lattice records `params$cells_occupied` and `params$cells_empty`, and
  points snapped to a cell are recorded in `params$snapped`.

- `get_voronoi_seeds(method = "kmeans")` and
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md)
  gain `partition`, `init`, `density_power` and `density_k`;
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md)
  also gains `nstart` and `iter_max`. A seeding that is not plain
  k-means from its own starts records itself in `attr(, "partition")`,
  and
  [`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md)
  returns its clustering as `attr(, "kmeans")`.

#### Assign and summarise

- [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  records the features no polygon holds as `attr(, "unassigned")` and
  the features a tie-break decided as `attr(, "ties")`. It names the
  column it read the polygon IDs from when `polygon_id_col` is absent,
  and the new `quiet` silences that message.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  gains `estimate` (pooled values by default), `obs_level`, `conf_level`
  and `area`. A pooled value is the cell’s mean pulled toward the mean
  of the observations in the 8 nearest cells. `obs_level` adds a range
  for one further observation in the cell, `conf_level` a t interval for
  the cell mean, and `area = TRUE` the cell’s area and a point density,
  refused where the CRS distorts areas across the cells by more than 1
  percent. `attr(, "intervals")` says what each interval covers.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  returns more of what it computes: the Kish ICCs as `attr(, "icc")`
  whether or not they were applied, a `deff_applied` column whenever a
  design effect is requested, and under `deff = "variogram"` the
  per-cell design effects as `deff_rows`.

#### Make folds

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  gains `method = "knndm"`, k-fold nearest-neighbour distance matching
  (Linnenbrink et al. 2024), which has no row limit; `max_test` for
  `"buffered_loo"` and `"nndm"`, which builds folds for a random subset
  of held-out points; `blocks`, a polygon layer to use as the blocks of
  `"block_kfold"`; and `balance_tol`, the fold-size ratio above which it
  warns that the folds are imbalanced.

- `make_folds(method = "block_kfold")` returns the block design: a
  `block_id` column in `assignment`, and `params$blocks` (the block
  polygons), `params$block_sizes` and `params$fold_blocks`.
  [`plot_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_folds.md)
  draws the block outlines under the points (`blocks = FALSE` hides
  them), and its subtitle gives the size of the blocks built beside the
  `block_size` asked for, in the CRS’s unit.

#### Fit a model

- [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  reports what its GP basis resolves (`$info$gp_resolution`) and gains
  `gp_resolution` to ask for a finer one. After sampling,
  `$info$gp_adequacy$status` says whether the posterior shows structure
  the basis cannot represent, with a warning of class
  `spatialkit_gp_adequacy` when it does.

- `fit_gwr_model(predictor_vars = character(0))` fits a local intercept
  alone, the baseline a GWR with predictors has to beat.
  [`gwr_model_selection()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gwr_model_selection.md)
  scores it as `<none>` and gains `delta`, and its result has a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.
  [`predict()`](https://rdrr.io/r/stats/predict.html) on a GWR fit
  warns, with class `spatialkit_gwr_extrapolation`, when a location lies
  beyond the reach of every training kernel.

- [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  surveys the collinearity of every fitting window
  (`info$local_collinearity`, with condition indices with and without
  the intercept), and `plot(fit, type = "coefficients")` maps one local
  coefficient, drawing the windows whose estimate is unstable hollow and
  grey (`mask = FALSE` draws them plainly).

- [`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  gains `replace` and `sample_fraction`, passed to
  [`ranger::ranger()`](http://imbs-hl.github.io/ranger/reference/ranger.md)
  and recorded in `$info`. The defaults are ranger’s, so no forest
  changes.

#### Use a fitted model

- [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) on a GWR fit give
  standard errors. `coef(fit, se = TRUE)` returns the local estimates
  with their standard errors and t values, and
  `predict(fit, newdata, se.fit = TRUE)` returns `se.fit` and `se.pred`.
  Both follow GWmodel’s definitions, treat the bandwidth as known, and
  make no adjustment for the number of local tests.
  `print(summary(fit))` adds the effective number of parameters and a
  global least-squares fit on the same rows (`info$global_ols`).

- `plot(fit, type = "variogram")` draws the response’s own variogram
  beside the residual variogram (`response = FALSE` draws the residuals
  alone).

#### Check a fit in sample

- [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  returns the weights it used as a one-line description
  (`weights_summary`) and the matrix itself only under the new
  `keep_weights = TRUE`, and its result has a
  [`print()`](https://rdrr.io/r/base/print.html) method.

#### Cross-validate and compare

- [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  gains `block_size` and `auto_range`, passed to the shared folds; with
  the defaults the folds are those of 2.0.0. Its `overall` carries the
  Bayesian GP’s interval coverage and mean CRPS when that model runs.

- Every `cv_*()` result accounts for each fold and row: `fold_status`
  (one row per fold: `"ok"`, `"error"` with the error text, `"skipped"`,
  `"dropped"` or `"worker_error"`), `orphan_rows`, `n_unknown_ids` and
  `n_dropped`.

- [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md),
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md),
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md),
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md)
  and
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  gain `metrics`, a scoring function of your own, `function(y, yhat)`
  returning a named numeric vector. It is applied per fold and to the
  pooled predictions, beside the built-in metrics.

#### Choose predictors

- [`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md)
  gains `null_fn`, a function that fits the model with no predictors for
  a learner that cannot, and `auto_range` for its inner folds. `history`
  starts with the step-0 row and gains `gain`, `fold_gain` and
  `fold_gain_se`. The result gains `baseline` and `fold_scores`, carries
  the class `"feature_selection"`, and has a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.

#### Predict a surface

- [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  gains `categorical = c("refuse", "indicator", "drop")` for factor and
  character predictors, and `coords`, which sets whether location gets
  an index of its own. The result records the `scaling` of the
  predictors and the method of the folds its threshold came from
  (`params$folds_method`), and has a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.

### Bug fixes

#### Across the pipeline

- **Rows without a location were read as located, or stopped calls with
  a bare message.** A row with an empty geometry, a coordinate that is
  `NA`, not finite or beyond 1e150, or a latitude beyond 90 in a
  geographic CRS now has no location wherever the package reads one,
  before and after any move to another CRS.
  [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  and the fits drop and count it,
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md),
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  and
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  leave it out,
  [`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  gives it an empty point,
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  leaves it unassigned, the seeders drop it, and
  [`plot_tessellation_map()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_tessellation_map.md)
  and
  [`plot_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_folds.md)
  leave it out with a warning. Layers without such rows give the same
  results.

- **Results on gridded locations changed with the unit and the origin of
  the coordinates.** Where a point lay on a cell, block or kernel edge,
  or as near two neighbours, the last bits of its coordinates chose
  between them. The package now treats squared distances within one part
  in ten million as equal and breaks such ties in a fixed order (lower
  x, then lower y, then row). This applies to
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md),
  [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md),
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md),
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  (block, buffered and NNDM folds),
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md),
  [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md),
  [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md)
  and the boxcar kernel of the GWR functions.

- **k-means seeds, Delaunay triangles and merged duplicates changed with
  the unit and the origin of the coordinates.**
  [`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md),
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md),
  `build_tessellation(method = "triangles")` and
  [`create_voronoi_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_voronoi_polygons.md)
  now hand [`stats::kmeans()`](https://rdrr.io/r/stats/kmeans.html) and
  qhull the coordinates centred on their bounding box, divided by its
  diagonal and rounded to about a billionth of it, and merge points that
  round to one point there. On gridded locations the cells can differ
  from 2.0.0’s, and elsewhere the seeds can come in another order.
  `build_tessellation(method = "triangles")` no longer drops most points
  at UTM coordinates.

- **A response or predictor far from zero, or in very small or very
  large units, lost its spread to rounding.** Tests for a constant
  column used absolute floors, and least-squares fits lost a predictor
  at a large offset.
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md),
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md),
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md),
  [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md),
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md),
  the three fitters,
  [`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md)
  and the metrics now judge spread relative to the values, and centre a
  column whose centre is more than 1,000 times its spread. Results are
  those of the same values shifted to zero, to rounding.

- **Coordinates or a response too far from zero for doubles to hold a
  millionth of their spread raised no warning.**
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md),
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md),
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md),
  [`create_voronoi_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_voronoi_polygons.md),
  [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  and
  [`clip_target_for()`](https://elkronos.github.io/gis_modeling_toolkit/reference/clip_target_for.md)
  warn with class `spatialkit_xy_imprecise` where the spacing of doubles
  at the coordinates exceeds a millionth of the layer’s extent.
  [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md),
  and so every fit and `cv_*()` function, and
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  warn with class `spatialkit_response_imprecise` for such a response.
  Both say to shift the values nearer zero.

- **Several results depended on the order of the rows.**
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md),
  the `n_max` subsample of
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md),
  the `deff_max_n` subsample of `summarize_by_cell(deff = "variogram")`,
  the `normalizer_max_n` subsample of
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md),
  the `max_n` subsample of
  [`gp_lengthscale_bounds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gp_lengthscale_bounds.md),
  the sample
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  scores its candidates on, and the tie-breaks of
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  now put the rows in a fixed order first. Any permutation of a layer
  gives the same result. Fold numbers no longer depend on the machine’s
  collation: character fold labels are sorted in C order.

- **A layer that mixed XY and XYZ (or XYM) geometries, or whose
  geometries carry M, stopped calls or was read by its first row.** sf
  and GEOS took the dimension of the first row, or stopped with “GEOS
  does not support XYM or XYZM geometries”. Every function now reads
  such layers in x and y. Where a copy of the caller’s rows comes back,
  as from
  [`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  or
  [`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md),
  it is XY, with a warning of class `spatialkit_zm_dropped`.
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  no longer mixes a Z coordinate into its distances.

- **A layer whose geometry column has the class `sfc_GEOMETRY` but holds
  only points stopped most functions** with sf’s “not implemented for
  objects of class sfc_GEOMETRY”. `sf::st_cast(x, "GEOMETRY")` builds
  such a column. The fits, the `cv_*()` functions,
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md),
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md),
  the seeders, the tessellation builders and
  [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md)
  now read it as the same POINT or MULTIPOINT layer. A layer that mixes
  points with other geometry types is read as before.

- **A layer without a CRS could be stamped with the wrong one.** A layer
  whose coordinates cannot be longitude and latitude is refused a
  geographic CRS, with an error that names the argument; 2.0.0 stamped
  it, and drew cells in metres at “latitude” 4,000,000. When only one of
  the points and the boundary has a CRS, the tessellation builders read
  the other in it, with a warning, where they stopped on sf’s “st_crs(x)
  == st_crs(y) is not TRUE”.
  [`create_voronoi_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_voronoi_polygons.md)
  and the k-means seeders read CRS-less lon/lat points as lon/lat, as
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  does.

- **Lon/lat polygons that s2 refuses stopped calls with s2’s bare
  message, and some results changed with
  [`sf::sf_use_s2()`](https://r-spatial.github.io/sf/reference/s2.html).**
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  stops with an error of class `spatialkit_cells_degenerate` that names
  the rows and says to transform the polygons to a projected CRS.
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md),
  [`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  and
  [`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md)
  repair such polygons first. Areas, unions and sort keys in degrees are
  taken on the sphere whatever the session setting, so lwgeom is no
  longer needed with s2 off and the results are those of an s2 session.

- **A move to another CRS that could not place a row returned it emptied
  or short of a vertex, with no warning.**
  [`harmonize_crs()`](https://elkronos.github.io/gis_modeling_toolkit/reference/harmonize_crs.md),
  `ensure_projected(target_crs = )` and every function that moves a
  layer it is given into the CRS of its data now warn with class
  `spatialkit_rows_unplaced`, naming the rows and the argument. The rows
  come back as before.

- **`citation("spatialkit")` gave the year it was called in**, not the
  year of the release. It now reads the CRAN publication date, then
  `Date`, then the build date.

- **The plots’ size arguments did nothing on ggplot2 older than 3.4.0.**
  Suggests now asks for ggplot2 (\>= 3.4.0), and testthat (\>= 3.1.7)
  for the test suite.

#### Prepare the data

- **[`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  ended the R session on an empty line feature, and on a lon/lat line
  its temporary projection could not place.** An empty feature now gives
  an empty POINT, and a line the projection cannot place in full stops
  with an error of class `spatialkit_features_degenerate` that offers
  `mode = "centroid"` or `tmp_project = FALSE`. A centroid that falls
  outside the bounding box of an invalid projected polygon stops with
  the same class.

- **[`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  put the point of a lon/lat geometry written across longitude 180 on
  the far side of the globe.** Points on the surface, box centres and
  planar centroids now read such a geometry’s longitudes from 0 to 360
  and bring the point back into -180 to 180. sf’s warning
  “st_point_on_surface may not give correct results for
  longitude/latitude data” is no longer passed on, since the point lies
  on the polygon as
  [`?coerce_to_points`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  describes.

- **[`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  put line midpoints off the middle in a CRS whose unit sf has no name
  for.**
  [`sf::st_line_sample()`](https://r-spatial.github.io/sf/reference/st_line_sample.html)
  measures such a line in metres, so in a unit of 2 m a line’s midpoint
  landed at its end. The midpoint is now taken at half the planar length
  in the CRS’s own unit. Among parts of a MULTILINESTRING of equal
  greatest length, the midpoint lowest in x, then y, is taken. The error
  for `mode = "line_midpoint"` names `mode`, where it said `method`.

- **[`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  chose its projection from rows that should not decide it.** The
  candidates are now scored on a sample of the distinct locations sorted
  by coordinate. Pairs shorter than 1 mm, rows without a location and
  rows with Z or M coordinates (scored as their XY copy) no longer shape
  the score, and a candidate that cannot place every vertex is not
  chosen. Data wholly on one side of the equator get a Lambert azimuthal
  projection centred on the pole where it distorts distances less than
  Web Mercator. The chosen CRS can differ from 2.0.0’s on such layers.

- **[`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  stopped with “invalid crs” on some lon/lat layers.** A layer whose box
  has no height and whose centre lies within 5 degrees of a pole gave an
  Albers candidate with a parallel beyond 90; such a candidate is now
  left out. Its warning on a layer across a pole, or with longitudes
  outside -180 to 180, gave an offset from the UTM zone’s central
  meridian beyond 180 degrees; the offset is now wrapped.

- **[`harmonize_crs()`](https://elkronos.github.io/gis_modeling_toolkit/reference/harmonize_crs.md)
  refused an sf layer as `target_crs`.** An sf or sfc target now means
  its CRS. The tessellation builders take an sf layer as `crs` in the
  same way.

#### Measure spatial autocorrelation

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  drew its `n_max` subsample over rows with nothing to model, and fitted
  the raw response when one value was infinite.** Rows with a missing or
  non-finite response or predictor are now left out of the subsample,
  the detrending fit and the variogram, with a logged count.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  returned `NA` or an R error for a bad argument without naming it.**
  `cutoff`, `range_frac`, `n_max` and `seed` are checked, and a bad
  value is an error that names the argument; `cutoff` above 1 and
  `n_max` below 30 are errors. With `range_frac` below 1, the reason for
  a refused range no longer says that it exceeded the largest lag.

- **[`print()`](https://rdrr.io/r/base/print.html) on an
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  result showed a bare number.** It now names the unit and the CRS of
  the range (“in metres of EPSG:32617”) and whether the variogram is of
  the response or of its residuals.

#### Choose a resolution

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  read a misspelt `response_var` or `predictor_vars` as absent and
  changed the criterion.** A named column that is not in the layer is
  now an error. A model-aware criterion given no predictors, or no
  response, says which is missing in an R warning.

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  dropped Moran’s I when a few predictor values were missing.** Rows
  with a missing or non-finite response or predictor now stay in the WSS
  sweep and the cells and are left out of Moran’s I, with a logged
  count.

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  stopped one count short when locations repeat.** Its cap is now the
  number of distinct locations. On five stations visited many times it
  warned of no cluster structure and returned other counts; it now
  returns the stations’ count first.

- **`determine_optimal_levels(criterion = "morans_i")` gave a count
  different cells when `top_n` or `max_levels` changed.** Each count’s
  re-run is now seeded from one integer drawn before the sweep plus the
  count, so for one `set_seed` a count gets the same cells in any window
  that holds it. With `set_seed = NULL` the re-runs no longer draw from
  the caller’s stream.

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  returned 1 for a layer with no rows.** It is now an error.

- **[`resolution_profile()`](https://elkronos.github.io/gis_modeling_toolkit/reference/resolution_profile.md)
  only logged a range floor above the ceiling that `sample_n` sets.**
  The floor is then above every level and is not applied, and
  [`select_resolution()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_resolution.md)
  cannot hold `reliability` to it. It is now an R warning of class
  `spatialkit_floor_above_ceiling`, which asks for a larger `sample_n`.
  `supported` stays `TRUE`, since the layer supports the floor.

- **`attr(resolution_profile(), "bounds")` did not say that a range
  floor above the ceiling was not applied.** Under `range_floor = TRUE`
  it recorded `range_floor` as `TRUE` beside a floor above every level,
  which nothing applied. The bounds of such a profile now carry
  `floor_applied = FALSE`. The field is added in that case only, so the
  bounds of every other profile are as they were.

- **`select_resolution(criterion = "reliability")` said nothing when the
  range floor lay above every level.** `range_floor = TRUE` could not
  hold the floor, so every level was read and the optimum was a count
  whose cells are wider than the range, while `range_floor` in the
  result was `NA` as when no floor is asked for. `note` now says so, in
  an element named `floor`.

#### Build the cells

- **[`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  with a geographic `crs` built every method in degrees.** The cells are
  now built and indexed in the projected CRS
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  picks, then returned in the geographic CRS with long edges densified,
  and Delaunay triangles hold their own points. Over a near-global
  boundary, where that CRS distorts areas by more than 1 percent,
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  and the hex and square lattices use the equal-area CRS
  `ensure_projected(purpose = "area")` picks, not Web Mercator.

- **[`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  on cells in degrees held its snap tolerance in degrees against
  distances in metres**, and stopped with “there is no package called
  ‘lwgeom’” with s2 off. The tolerance is now an arc of the sphere, and
  the snap is taken on the sphere whatever
  [`sf::sf_use_s2()`](https://r-spatial.github.io/sf/reference/s2.html)
  says.

- **`build_tessellation(method = "triangles")` gave an empty
  triangulation for collinear points and recorded an `approx_n_cells` it
  had ignored.** It now stops with a message that says the points are
  collinear and points to `method = "voronoi"`, and
  `params$approx_n_cells` is `NULL`. A warning says that
  `approx_n_cells` and `cellsize` size only the hex and square lattices.

- **[`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  and
  [`create_voronoi_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_voronoi_polygons.md)
  failed on a whole
  [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  result passed as `boundary`** with sf’s “no applicable method for
  ‘st_geometry’”. The error now says to pass its `$boundary`.
  [`clip_target_for()`](https://elkronos.github.io/gis_modeling_toolkit/reference/clip_target_for.md)
  and
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  refuse a `boundary` that is not an sf or sfc layer by name.

- **[`clip_target_for()`](https://elkronos.github.io/gis_modeling_toolkit/reference/clip_target_for.md)
  returned the wrong target for points far from the origin, very close
  together or without a location.** Far from the origin it returned
  disks around points whose bounding box it should return; points less
  than about 3e-153 apart got a point or an empty line; points none of
  which has a location stopped with “missing value where TRUE/FALSE
  needed”. The box is now read against its span, near-coincident points
  get the same disk as points at one location, and points with no
  location are refused. The message for points at one location gives the
  radius and its unit.

- **[`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  sized grids badly in three cases.** A transect with sub-millimetre
  scatter got a sliver study area and a grid of many times the cells
  asked for; a box whose short side is below a millionth of the long
  side is now treated as degenerate. Hex cell size depended on which way
  the boundary lay. A side that is a whole number of cells got an extra
  row of slivers in some units. A clip that leaves no cell is now an
  error.

- **[`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  ignored `target_cells`, with no warning, when `cellsize` or `n` was
  also given.** `cellsize` and `n` still win, and a logged warning now
  says that `target_cells` was ignored.

- **[`create_grid_polygons_cached()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons_cached.md)
  could return another site’s grid, or a grid that differs from
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)’s.**
  The cache key now hashes the CRS’s WKT and, for a grid returned in
  degrees, the
  [`sf::sf_use_s2()`](https://r-spatial.github.io/sf/reference/s2.html)
  setting. With `crs` given, the cached grid is the one
  `ensure_stable_poly_id(create_grid_polygons())` returns.
  `target_cells` defaults to `NULL`, so `cellsize =` or `n =` work
  without it.

- **[`create_voronoi_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_voronoi_polygons.md)
  and `build_tessellation(method = "voronoi")` grew a small layer’s hull
  too much in coarse units.** The margin is 2 percent of the diagonal of
  the hull’s bounding box, but the diagonal was floored at 1 CRS unit,
  so a layer less than 1 unit across, such as a small layer in a
  kilometre CRS, grew by more. The margin is now 2 percent of the
  diagonal in every unit. Layers whose diagonal is 1 unit or more get
  the same cells.

- **[`create_voronoi_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_voronoi_polygons.md)
  and `build_tessellation(method = "voronoi")` with `expand > 0`
  returned the boundary before it was grown**, and dropped a clipped
  cell that also touched the boundary from outside, leaving its points
  in no cell. They now return the grown boundary and keep each cell’s
  polygonal part. A seed outside a boundary that is not convex gets its
  cell in `index`, where it got `NA`.

- **[`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md)
  failed on, or moved, valid polygons.** It stopped on a cell that is
  valid in its own CRS and crosses itself in lon/lat, which also stopped
  `build_tessellation(method = "voronoi")`. It moved the corners of
  valid polygons in degrees with s2 on, numbered a layer far from its
  CRS’s origin by the row order, and turned empty polygons into lines.
  It now repairs only the rows s2 or GEOS calls invalid, measures the
  rest as given, and returns empty polygons as they came.

- **[`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md)
  ignored `seeds` under `method = "kmeans"` and `"random"`, and
  `sample_points` under `"random"`, with no warning.** It now warns that
  the method ignores the argument. Random and k-means seeding on a
  lon/lat boundary no longer warn “install package lwgeom” on every
  call.

- **[`plot_tessellation_map()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_tessellation_map.md)
  failed at print on some columns.** A fill column of units, Date,
  POSIXct or difftime values is now drawn on a continuous or time scale,
  a units label is drawn with its unit, and a cell with an `NA` ID or an
  empty geometry gets no label. On lon/lat layers the labels no longer
  warn at print.

- **[`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md)
  gave the distinct positions as the reason for a clamp set by the
  number of points.** The warning now uses the words of
  [`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md)
  for the same clamp, and both give a count that is not whole as
  requested. `voronoi_seeds_kmeans(k = )`, `voronoi_seeds_random(k = )`
  and a malformed `expand` are refused by name.

- **[`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md)
  and
  [`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md)
  stopped, ran out of memory or never returned on some boundaries.**
  They exhausted memory on a boundary whose bounding box is far larger
  than its area, stopped on a lon/lat boundary of small pieces far apart
  or with crossing edges, and never returned on a lon/lat ring along a
  parallel. Such boundaries are now sampled piece by piece, repaired, or
  refused at once with the remedy. A boundary row with a latitude beyond
  90, or whose repair leaves no polygon, is refused or left out.

#### Assign and summarise

- **[`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  let invalid polygons change the join.** One invalid polygon switched
  the whole layer to another assignment rule, and the smallest-area
  tie-break took a polygon whose ring crosses itself as the smallest.
  Invalid features and cells are now repaired with
  [`sf::st_make_valid()`](https://r-spatial.github.io/sf/reference/valid.html)
  for the join only, with a warning that counts them.

- **[`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  joined lon/lat features to projected cells on bent cell edges.** The
  join now runs in the cells’ CRS whenever it is projected, and the
  features come back with their own geometry, so lon/lat points near a
  cell edge can change cell to match a join done in the projected CRS.

- **[`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  let the row order of `polygons_sf` decide ties.**
  `tie_break = "smallest_area"` decides equal areas by the lowest, then
  leftmost, centre, and `largest = TRUE` decides an exact tie in overlap
  by `tie_break`; a feature its rules cannot place is left unassigned
  with a warning of class `spatialkit_ties_unresolved`. With
  `largest = TRUE` a polygon feature that only touches the cells is
  unassigned, and sf’s “attribute variables are assumed to be spatially
  constant” warning is muffled.

- **[`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  dropped the features’ own `id` column when the cells were keyed by
  `id`.** Only a column named `polygon_id_col` is replaced now. With s2
  off in degrees the join no longer needs lwgeom.

- **[`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  let infinite values and malformed arguments through.** An infinite
  value is now left out of every statistic of its column, with a warning
  of class `spatialkit_nonfinite`. A `deff` that is not a single finite
  number of at least 1 falls back to 1 with a warning, a `deff_max_n`
  below 2 is an error, and a misspelt or non-numeric `response_var` or
  predictor, which was dropped, now raises a warning.

- **`summarize_by_cell(cells_sf = )` lost or missed cells.** A double
  cell ID of 100000 lost its cell, because whole numbers were written in
  scientific notation; they are now written in full. The cells are now
  searched for the ID columns
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  writes, and a summarised ID that matches no cell is reported with a
  warning.

- **`summarize_by_cell(deff = "variogram")` misread the variogram it was
  given.** It read an anisotropic variogram as isotropic, ignored a
  `sac` that carried no variogram model, said “Falling back to deff = 1”
  for a rejected `sac` and then applied a design effect, and corrected
  the response with a residual variogram. Each case now applies the
  model as gstat does, or says in a warning what it used instead.

- **`summarize_by_cell(deff = "variogram")` mishandled empty points and
  calls without a value column.** An empty point gave its cell a design
  effect of 1; such points now count towards their cell’s values and not
  towards its correlation. A call with no value column now returns the
  counts and `cell_weight`, where it stopped, and each cell’s
  correlation matrix is built fewer times.

- **[`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  recorded corrections wrongly.** The rows with no cell ID got a
  `cell_weight` of 0, a fixed `deff` with one populated cell recorded
  `attr(, "deff_applied")$deff` as `NA`, and `deff = "kish"` recorded no
  correction when only the predictors were corrected. Each is now
  counted and recorded as for any other cell or correction.

#### Make folds

- **`make_folds(drop_empty_blocks = FALSE)` could return folds with no
  test points.** `k` is now lowered to the number of blocks that hold
  points. Wherever
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  returns fewer folds than `k` (`"random_kfold"` with more folds than
  rows, `"block_kfold"` with fewer occupied blocks than `k`,
  `"leave_location_out"` with more folds than groups), its warning gives
  a setting that works.

- **`make_folds(method = "block_kfold")` built uneven or degenerate
  grids.** The automatic grid gave an east-west corridor more than twice
  the blocks of the same corridor running north-south; both now get the
  same count. `block_nx` or `block_ny` given alone was ignored and is
  now used, with the other derived from the extent. A boundary that is
  not rectangular left zero-area slivers as blocks; only the areal part
  of the grid is kept.

- **[`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  checked arguments with R’s own errors or not at all.** A missing `k`,
  an invalid `buffer`, any `block_multiplier`, and a `units` object for
  `buffer`, `block_size`, `block_nx`, `block_ny`, `phi` or `min_train`
  are now refused by name. The refusal of a grid above 1,000,000 blocks
  names what produced it, where it blamed a `block_size` the caller
  never passed.

- **[`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  gave its warnings about range and leakage too rarely, or with advice
  that failed.** The leakage warning of `"block_kfold"` now fires
  whenever a `response_var` is available, since a range is estimated for
  it alone, and its advice gives settings that build `k` folds.
  `auto_range = TRUE` falling back to geometric blocks, `"buffered_loo"`
  with a buffer that excludes no neighbour, and NNDM folds left short of
  their target by `min_train` now raise R warnings.

- **`make_folds(method = "nndm")` returned plain leave-one-out without a
  warning when the prediction points were nearer the data than
  leave-one-out reaches.** A warning of class
  `spatialkit_nndm_out_of_reach` now says that the cross-validated error
  is an upper bound for those locations. NNDM also frees its neighbour
  tables as soon as it has them, lowering its peak memory.

- **[`plot_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_folds.md)
  failed at print when its layers disagreed on having a CRS.** A layer
  without a CRS is now brought into the points’ CRS, as
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  does: reprojected from lon/lat when its coordinates look like it,
  stamped with a warning otherwise.

#### Fit a model

- **[`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  accepted families and responses it could not score.** A two-level
  factor response under
  [`brms::bernoulli()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  is now refused before compiling,
  [`brms::categorical()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  and `mixture()` families fit, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) on an ordinal or
  categorical fit stops with advice where it returned `NA` as a
  “posterior draw failed”.
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  refuses the ordinal and categorical families before sampling any fold.

- **[`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  returned fits it should have refused, and called an unchecked fit
  converged.** A fit with no posterior draws is now an error, and a
  response of one value stops before compiling.
  `check_convergence = FALSE` sets `convergence_ok` to `NA`, where it
  read `TRUE`, and the convergence check no longer raises dozens of “The
  ESS has been capped” warnings.

- **[`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  sized `gp_k` for the default `gp_c` whatever `gp_c` was set to.** With
  `gp_k = NULL` the derived `gp_k` now matches the `gp_c` used. The
  cached fitted values of a fit can no longer come from another model.

- **[`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  judged collinearity on a predictor’s origin.** It called windows
  collinear because of where a predictor’s units start (a temperature in
  kelvin against degrees C), never checked a one-predictor model, and
  raised false warnings for a predictor named twice. The global and
  local indices are now computed on centred predictors.

- **[`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  capped an adaptive bandwidth above the number of points with no
  warning**, could choose a bandwidth at which a term is estimable at no
  location, and let local regressions that interpolate the data win on
  AICc. It now warns of the cap, skips such bandwidths, and reports the
  AICc of an interpolating fit as `NA`;
  [`gwr_model_selection()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gwr_model_selection.md)
  ranks such models last.

- **[`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  accepted a character or factor response.** It now stops with “response
  ‘y’ is not numeric”, as
  [`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  and
  [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  do. Below 20 points, `bandwidth = NULL` now fits at the bandwidth the
  search chose. [`print()`](https://rdrr.io/r/base/print.html) shows a
  fixed bandwidth with its unit and an adaptive one as a number of
  neighbours.

- **[`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  hid ranger’s errors.** ranger wrote its diagnosis to stderr and threw
  “User interrupt or internal error”; the error now carries ranger’s
  reason, and [`predict()`](https://rdrr.io/r/stats/predict.html) on a
  forest stops with it, where it returned all `NA`. A forest in which
  every tree sampled some rows, so they have no out-of-bag prediction,
  now warns with the count. The `include_coords = TRUE` caution prints
  once per session, also under
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md).

- **A fit saved from
  [`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  or
  [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  carried its engine twice**, through the environment of its formula.
  The formulas now carry the global environment, as one typed at the
  console does.

#### Use a fitted model

- **[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a fit
  failed in two cases.** A custom `spatial_fit` without a
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) method stopped
  with “could not extract residuals”; its residuals are now the response
  minus [`fitted()`](https://rdrr.io/r/stats/fitted.values.html). The
  subtitle of `type = "variogram"` ran off the figure, and is now
  wrapped.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) on a GWR fit
  lost every prediction to one location it could not estimate.**
  Predictions now come from the package’s own local regressions, one per
  new location, and only a location with no estimable prediction is
  `NA`, with a warning that counts them.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) on a Bayesian GP
  fit let one row spoil the others.** A row of `newdata` with a factor
  level the model was not fitted with made every row `NA`; now that row
  alone is `NA`, with a warning of class `spatialkit_new_levels`. On
  brms 2.17 to 2.22 one far-off row moved every prediction; the GP
  boundary is now held at its fitted value, and a row beyond it is `NA`
  with a warning.

#### Check a fit in sample

- **[`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  set unlike numbers side by side.** It put LOOIC and AICc of fits on
  different rows, or of different responses, in one column, and
  out-of-bag forest metrics beside in-sample ones, unlabelled. Such
  columns are now `NA` with a warning, and a `metric_basis` column says
  what each row is computed on. A significantly negative residual
  Moran’s I is no longer read as missed spatial structure.

- **[`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  and
  [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md)
  failed on a list holding no `spatial_fit`.** Both now stop with an
  error that names `fits`. `compare_models(fits, newdata = )` no longer
  labels training-residual Moran’s I as a `newdata` metric.

- **[`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md)
  and the scores read the response’s units.** R² against `newdata` used
  another baseline than the `cv_*()` functions; it now uses the training
  mean. R², MAPE and RMSE were `NA` or wrong for a response in very
  small or very large units, or whose squares overflow. A character or
  factor response is an error, where it gave `n = 0` and every metric
  `NA`, and `draws = TRUE` is refused by name.

- **[`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  accepted inputs it could not use.** `k` was not checked, a `weights`
  matrix with `NA` or `Inf` aborted inside a guard, an empty geometry
  kept its row, and a custom fit without a
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) method had no
  statistic. Each is now refused by name or handled: empty rows are
  dropped with a count, and a custom fit is scored on the response minus
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html), as
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) scores it.

#### Cross-validate and compare

- **[`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  ranked models scored on different rows.** When the predicted rows
  differ, every model is now rescored on the rows all of them predicted,
  with a warning; `overall` carries `n_pred`. The shared blocks place
  polygon rows by the same point every model is fitted at.

- **The `cv_*()` functions ignored `block_size` and `auto_range = TRUE`,
  with no warning, when `folds` was supplied.** They now raise a warning
  of class `spatialkit_fold_args_ignored`. `cv_rf(parallel = )` prints
  its core-count message once.

- **[`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  rounded coverage levels to a whole percent, so close levels overwrote
  each other, and every CRPS was `NA` above 46,340 posterior draws.**
  Columns are now named at full precision (`coverage_97.5`), a level
  outside (0, 1) or given twice is an error, and the CRPS is computed in
  double precision.

- **`cv_gwr(parallel = n)` hung once a GWR had been fitted in the
  session.** It now runs its folds one after another whenever `parallel`
  would fork, and says so in a warning.

- **[`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  checked too little of what a fold’s fit returns.** It scored a fold’s
  predictions against `response_var` without checking that the fit
  models it, failed after every fold when `..per_row` came back from
  some folds only, and let a `..per_row` column overwrite `predictions`.
  Each case now fails the fold or the call with a message, and the error
  of a `fold_info_fn` is named in `fold_status$message`.

- **[`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md),
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md),
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  and
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  lost folds with no warning.** When some folds failed, `overall` left
  them out without a warning, and a parallel run discarded the folds
  that shared a worker with a failure. Each fold now runs in its own
  worker, and the functions warn, naming the failed folds and the rows
  `overall` covers. Re-using a result’s `$folds` keeps its fold numbers.

- **[`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  and the other `cv_*()` functions checked folds saved by spatialkit
  2.0.0 by a rule that
  [`sf::sf_use_s2()`](https://r-spatial.github.io/sf/reference/s2.html)
  changed.** Saved folds on lon/lat polygons were refused after the
  setting was toggled, folds built on a pointized copy of a polygon
  layer were refused as built from other data, and on data with a
  polygon s2 refuses they were applied without a check. The check now
  gives the same answer under either setting.

#### Choose predictors

- **[`gwr_model_selection()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gwr_model_selection.md)
  failed with bare messages on some inputs.** A layer with no rows
  stopped with an sp error, a fixed bandwidth in the wrong units with
  “inv(): matrix is singular”, and an adaptive bandwidth was checked
  less strictly than in
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md).
  Each is now refused in
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)’s
  words.

- **[`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md)
  could pick a variable for making folds fail.** Every candidate is now
  scored on one fixed set of rows, a set that leaves any of them
  unpredicted scores `NA` with a warning, and `history` gains `n_pred`.

- **[`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md)
  did not say when `fit_fn` ignored the variables it was handed.** Two
  predictor sets that score the same to the last digit at the first step
  now raise a warning that names the fix. The same data warning is no
  longer repeated for every candidate set.

#### Predict a surface

- **[`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  returned a threshold of 0 from repeat visits or duplicated training
  rows.** Without folds a row’s reference is now its nearest row with
  different predictor values; with folds a threshold of 0 raises a
  warning of class `spatialkit_aoa_zero_threshold` with the remedy.
  Without FNN, exact copies of training rows get a distance of 0.

- **[`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  marked some extrapolation as inside.** Rows that differ from the
  training data on a predictor with no training variance now get
  `DI = Inf` and count outside, and a fractional `chunk_size` is
  refused. All-zero weights, which `pmax(importance, 0)` gives when no
  predictor helped, now give equal weights with a warning, where they
  were refused.

- **[`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  refused or misapplied folds.** Folds built before
  [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  dropped a row stopped it with “fold 1 refers to rows outside 1:n”; the
  dropped rows are now taken out, as the `cv_*()` functions take them
  out. Folds built on other rows are refused with the `cv_*()` message,
  and character fold labels are numbered as there.

- **[`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md)
  built its grid and took covariates from the wrong points.** A polygon
  grid took covariates from an arbitrary point in each cell, the
  automatic grid could lose a column or row and left part of the
  training extent uncovered to the east and north, and a reused grid
  kept its old `.pred_se`. The grid is now reduced to one point per
  cell, covers the box, and is centred on it. `draws = TRUE` is refused
  by name.

#### Set options, catch conditions and clear caches

- **Logging could abort or hide the package’s messages.** A `logger`
  configuration made before loading the package could abort its
  functions and receive its log lines, and deleting the session’s
  temporary directory made every function that logs fail. Logging is now
  isolated and never aborts the caller, and logged cautions appear in
  knitted documents as R messages.

- **[`create_grid_polygons_cached()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons_cached.md)
  kept an entry for every `cache_env` it was given after that
  environment was gone.** A fresh `cache_env` per call left one entry
  behind each time; a finalizer now removes it with its environment.

### Documentation

- The documentation is published as a website at
  <https://elkronos.github.io/gis_modeling_toolkit/>, with the home
  page, every help page grouped by pipeline step, the articles and this
  changelog. The articles are grouped as Get started, Step by step,
  Worked example and Help, and formulas on the help pages render as
  mathematics.

- Eight articles join the North Carolina example: “Get started”,
  “Choosing a resolution”, “Building cells and summarising them”,
  “Spatial cross-validation”, “Fitting and checking models”, “Exporting
  and reporting results”, “Troubleshooting and performance” and “Terms
  used on these pages”. Those with code run when the site is built and
  skip the parts whose optional packages are absent.
  [`vignette("spatialkit_nc_demo")`](https://elkronos.github.io/gis_modeling_toolkit/articles/spatialkit_nc_demo.md)
  is retitled “Worked example: North Carolina” and matches its own
  output. The site’s earlier Diagnostics article is split between the
  cells and models articles, and its address now leads to “Fitting and
  checking models”.

- The reference index follows the pipeline, from preparing the data to
  predicting a surface, and the “See also” of every help page lists the
  other functions in its section of the index. Three help topics are
  new:
  [`?"spatialkit-geometry"`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit-geometry.md)
  (how input geometry is read),
  [`?"spatialkit-conditions"`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit-conditions.md)
  (every condition class, what it means and what to do) and
  [`?"spatialkit-options"`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit-options.md)
  (the two options that bound the package’s work).

- Ten numbered scripts are installed in
  `system.file("scripts", package = "spatialkit")`, each covering one
  topic on a simulated field with known structure; `00-run-all.R` runs
  them in order. `SPATIALKIT_TOUR_OUTPUT` writes their figures to a
  folder and `SPATIALKIT_TOUR_PAUSE = "no"` skips the pause after each
  figure. The home page is generated from `README.Rmd`, so its figures
  and numbers are computed when it is built.

- The help pages and articles describe a cross-validated error as the
  error at the distance the folds put between held-out points and their
  training data. Random folds give the error of predicting among the
  samples, and blocks give the error of predicting into gaps of their
  size. The pages no longer call random folds optimistic or the blocked
  score the one to report.
  [`fold_separation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fold_separation.md)
  compares the folds with the locations of the map you will predict.

- [`?summarize_by_cell`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  says what `..se_*` covers at each `deff`: at the default `deff = 1`,
  the cell’s own mean when its observations are spread through the cell;
  under `"kish"`, `"variogram"` or a number, the cell mean as an
  estimate of the population mean. The numbers are those of 2.0.0.

- [`?select_features_forward`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md)
  says that `$score` is the cross-validated metric of the winning set,
  which the selection itself flatters, and not an estimate of how the
  selected model performs. Running the selection inside
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)’s
  `fit_fn` gives that estimate.

- [`?fit_bayesian_spatial_model`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  gains a section on spatial confounding, and
  [`?model_metrics`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md)
  says which metrics suit a response that is not Gaussian: RMSE and MAE
  suit any numeric response, and
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)’s
  CRPS and interval coverage are the proper scores for counts and
  bounded responses.

## spatialkit 2.0.0

CRAN release: 2026-09-11

Everything below is relative to 1.0.0 (published on CRAN 2026-08-07).
Three exported functions are removed and several defaults change
results; read Breaking changes before upgrading.

These notes describe what changed for a user of 1.0.0.

Throughout, *raises a warning* means a genuine R
[`warning()`](https://rdrr.io/r/base/warning.html), which
`tryCatch(warning = )` catches,
[`suppressWarnings()`](https://rdrr.io/r/base/warning.html) suppresses
and `options(warn = 2)` escalates. *Logs a warning* means a `logger`
message in the `"spatialkit"` namespace, which none of those touch.

### Breaking changes

#### Corrections that change results

- **[`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  no longer puts weight on a point’s own residual.**
  [`FNN::get.knn()`](https://rdrr.io/pkg/FNN/man/get.knn.html) reports a
  point’s OWN index among its neighbours whenever exact duplicate
  coordinates are present, which put `1/k` on the diagonal of a matrix
  Moran’s I is only defined for with a zero diagonal. On 40 sites x 4
  repeats with a response carrying **no** spatial structure, 120 of 160
  rows gained a self-weight, mean I came out at +0.086 against E\[I\] =
  -0.0063, and **77% of samples were “significant” at p \< 0.05**
  against a nominal 5%. Repeat observations at one site are exactly what
  `make_folds(method = "leave_location_out")` is for. The dense fallback
  never had the fault, so the statistic also depended silently on
  whether **FNN** happened to be installed; the two paths now share one
  neighbour lookup and agree exactly.

  Requesting `k + 1` neighbours and dropping self is **not** sufficient
  on its own; the slot self occupied displaced a genuine co-located
  neighbour and left a farther point standing in for it (75 of 400
  retained pairs sat at distance 121 where a neighbour at distance 0
  existed). Duplicate coordinates are now grouped and answered exactly.

- **[`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  gains a `null` argument, defaulting to `"auto"`.** Model residuals are
  not exchangeable (they are orthogonal to the design matrix) so the
  classical randomisation moments are wrong for them. At n = 120 with
  six smooth covariates and independent errors, OLS residuals had mean I
  = -0.031 against the exchangeable E\[I\] = -0.008, and the z-score
  averaged -0.54 with sd 0.90 instead of 0 and 1. The Cliff & Ord (1981,
  sec. 8.3) regression-residual moments restore mean z = -0.09, sd 1.03
  and a 4.3% rejection rate against a nominal 5%, and **agree with
  [`spdep::lm.morantest()`](https://r-spatial.github.io/spdep/reference/lm.morantest.html)
  to machine precision** (verified at 1e-16 through the public
  function). `"auto"` applies them only when the fit’s residuals really
  are the OLS residuals on the rebuilt design, which a forest’s and a
  working GWR’s are not; the null actually used is reported in the
  return value.

- **[`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  standard errors under a design effect were too small.**
  `s / sqrt(n / deff)` corrects the mean’s variance for clustering but
  leaves `s^2` biased low by the same clustering: for exchangeable
  correlation rho, `E[s^2] = sigma^2 (n - deff)/(n - 1)`. The two errors
  compound. Measured 95% CI coverage at n = 20: **0.905 at rho = 0.3,
  0.796 at rho = 0.6, 0.632 at rho = 0.8**; after rescaling by
  `sqrt((n-1)/(n-deff))`, 0.952 / 0.952 / 0.953. Applies to
  `deff = "kish"`, `deff = "variogram"` and a fixed numeric `deff`.
  **The default `deff = 1` path is bit-identical to before.**

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  ranks model-aware candidates on the standardised deviate, not on
  \|Moran’s I\|.** E\[I\] and Var(I) both depend on the cell count, so
  \|I\| shrinks as k grows whether or not the finer tessellation
  captures anything. Over 300 replicates of a response with **no**
  spatial structure, mean \|I\| fell monotonically from 0.114 at k = 10
  to 0.050 at k = 60; an \|I\| ranking prefers the largest candidate for
  arithmetic reasons alone. Candidates are now ordered by \|z\| using
  the Cliff & Ord residual moments (exact here, since the cell-level
  residuals are OLS residuals by construction); over the same runs z had
  mean ~0, sd ~1 and a 5% rejection rate of 0.040-0.057 at every k. The
  `"diagnostics"` attribute now carries `moran_z` alongside `moran_i`.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  sweeps four azimuths, not two.** A +/-22.5 degree window around 0 and
  90 covers exactly **90 of the 180 distinct azimuths**; every direction
  between 23 and 67 degrees, and between 113 and 157, fell into neither.
  On simulated fields with 3:1 anisotropy and a true major-axis range of
  300, the estimate came back at 255 and 249 for major axes at 0 and 90
  degrees but **151 and 147 at 45 and 135**. Since
  `make_folds(auto_range = TRUE)` sizes blocks from this number, a
  diagonally oriented field silently got blocks half as wide as the
  correlation they were meant to separate. `c(0, 45, 90, 135)` tiles all
  180 azimuths; the same fields now return 255 / 245 / 249 /

  228. A direction whose variogram never reaches a sill is excluded
       rather than taken as a long range, and the `directional`
       attribute now has four named entries.

- **[`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)’s
  calibrated length-scale prior never reached Stan.**
  `brms::set_prior(spec, class = "lscale")` with no `coef` is a *global*
  prior, and brms applies a global prior only to coefficients with no
  individual prior of their own; every `lscale` coefficient always has
  one. brms dropped it with a note and Stan received brms’s defaults,
  which made
  [`gp_lengthscale_bounds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gp_lengthscale_bounds.md),
  the tail calibration and `$info$gp_lscale_prior` dead weight.
  Confirmed with
  [`brms::make_stancode()`](https://paulbuerkner.com/brms/reference/stancode.html):
  the requested prior is absent under the global form and present under
  the coefficient-level form, which is now used. `$info$gp_lscale_prior`
  is read back from
  [`brms::validate_prior()`](https://paulbuerkner.com/brms/reference/validate_prior.html),
  so it records what brms will actually use.

- **The GP basis was sized against the wrong domain measure.** brms
  builds the boundary as `choose_L(x, c) = c * max(1, max(x) - min(x))`
  over the pooled, column-centred covariates, the **full range**, not
  the per-axis half-range in which Riutort-Mayol et al. state their
  inequalities. Recovering the boundary from `make_standata()`’s
  eigenvalues confirms `L = c * full range` exactly at every `c`, so the
  old convention built a boundary **twice as wide** as `gp_k` was sized
  for: the GP was under-resolved, and `$info$gp_ell_min` (the diagnostic
  meant to catch exactly that) was twice too lenient to fire. The `c`
  floor is now brms’s own default 1.25 rather than 1.2.

- **[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) on a
  `gwr_fit` could return a coefficient surface.** The search for
  GWmodel’s fitted-value column matched the whole candidate name vector
  with `%in%` and took the first hit in the *SDF’s* column order, and
  the local coefficients come first. A predictor named `fit`, `pred`,
  `prediction`, `fitted` or `yhat` therefore returned its own
  coefficient column, silently: executed in-sample R^2 was **-1.18**
  against a true 0.981, and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md),
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  and every
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  fold consumed it without a warning. The search now runs in preference
  order and excludes any candidate that is also a model term; all five
  colliding names now give R^2 = 0.981, identical to the renamed
  control.

- **[`coef.gwr_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-coef.md)
  returned GWmodel’s whole SDF data slot**: 15 columns for a
  two-predictor fit, of which 3 are coefficients and the rest are
  standard errors, t-values, the response, the fitted values, residuals
  and `Local_R2`. It now returns the model terms only; reach for
  `object$engine$SDF` for the rest.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  is reproducible, and no longer disturbs the caller’s RNG.** `seed` now
  defaults to `123L` rather than `NULL`. The `n_max` subsample is an
  internal approximation, not part of the answer, and leaving it
  unseeded made the returned range differ between runs on identical
  input (19531 / 19589 / 19605 on three calls) while silently advancing
  the caller’s stream, and `make_folds(auto_range = TRUE)` sizes its
  blocks from that number. Pass `seed = NULL` for the old behaviour.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  rejects a non-numeric response.**
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html) on a factor
  returns its level codes, so a factor response produced a variogram of
  an arbitrary integer relabelling of the categories and the estimated
  range changed when the levels were reordered (3700 against 2497 on the
  same data). Factors and character columns are now an error naming the
  column; logicals are read as 0/1.

- **Fold sets built from a different dataset are refused.** Fold splits
  are lists of `..row_id` values, and row IDs are `seq_len(nrow())`
  unless supplied, so passing
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  a `folds` object built from another dataset of the same size applied
  cleanly; every ID matched, every fold was populated, and the model was
  scored on splits describing other observations.
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  now records a small projection-invariant row fingerprint in
  `params$row_probe`, and
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md),
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md),
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  and
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md)
  error rather than proceed. Fold objects from earlier versions carry no
  fingerprint and are passed through unchecked.

- **[`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md)
  rejects duplicated names in `fits`.** `model` is the key
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  joins its metric and Moran’s I tables on, so two fits called `"GWR"`
  produced a 2x2 cross-join: four rows, every one carrying the first
  fit’s numbers, with the second fit never scored at all.

- **[`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  rejects a non-numeric predictor.** `gwr.basic()` expands contrasts via
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) and
  fits, but `gwr.predict()` does not and fails, so the model appeared to
  fit and then silently predicted all `NA`.

- **[`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  no longer rejects a two-valued continuous response.** The “binary”
  error is now gated on the response being integer-like. A left-censored
  or saturated measurement (every observation at a detection limit or a
  ceiling) has two distinct values and is perfectly continuous; it now
  warns instead. The guard also runs once per fold inside
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md),
  where a small training fold can legitimately hold only two distinct
  values.

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returning the
  wrong length, or nothing, is now an error in
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md)
  rather than a plausible row count over an all-`NA` comparison.
  [`new_spatial_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/new_spatial_fit.md)
  is the documented extension point, so a subclass with a missing or
  mis-sized [`fitted()`](https://rdrr.io/r/stats/fitted.values.html)
  method is user-reachable.

- The cached [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) on
  a `bayesian_fit` is stamped with the `n` and a digest of the data it
  was computed from. The cache environment has reference semantics
  (which is what makes it survive copy-on-modify) so `fit2 <- fit` gave
  both objects the *same* cache, and assigning different data to the
  copy returned the original’s values at the original’s length.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  drops rows with empty or non-finite coordinates, with a logged warning
  naming the count, rather than letting an `EMPTY` POINT reach
  `block_kfold`’s nearest-block rescue and die with “replacement has
  length zero”.

- When every fold fails, the warning now names the first underlying
  error. Previously “all 5 folds failed” was the whole diagnosis even
  when the cause was simply that **brms** or **GWmodel** was not
  installed.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  records the CRS the folds were built in as `params$crs`. Geographic
  input is projected by
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  to a CRS the caller never chose, and `block_size`, `sac_range` and
  `buffer` are lengths in *that* CRS.

- `.morans_i_for_k()` returns `NA` at or below nine cells, where every
  cell neighbours every other and Moran’s I collapses to exactly
  `-1/(k-1)` for any residual vector, a function of the cell count
  alone.

- `residual_morans_i(fit, k = 1)` works on machines without **FNN**.
  [`apply()`](https://rdrr.io/r/base/apply.html) simplified the length-1
  result to a vector, making the neighbour index a 1 x n matrix and
  every row after the first out of bounds.

- **`summarize_by_cell(deff = "kish")` under-estimated the predictor ICC
  by about a factor of `m`.** The pooled one-way ANOVA grouped the `m`
  z-scored predictor columns under the same cell label, so independent
  per-column cell effects averaged away in the shared cell mean and the
  between-cell sum of squares shrank by ~1/m. Measured at true rho = 0.5
  with m = 4: pooled ICC **0.12** against 0.495 per column, so every
  predictor SE was ~44% too small. The pooled group is now (variable,
  cell), which recovers 0.49.

- **Design effects are built from what a column actually observes.** A
  cell of 10 rows with 2 finite responses had its response SE formed at
  the 10-row design effect, then applied to a 2-observation mean: adding
  8 NA-response rows moved the SE from 8.46 to **26.38**. Each column’s
  design effect now uses its own non-missing count, with the mean
  pairwise correlation recomputed over the observed locations when a
  cell has NAs; `cell_weight` is the effective count of the primary
  variable, not of rows (`n` still counts rows).

- **CRS-less coordinates get ONE interpretation, wherever they enter.**
  [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  assumed EPSG:4326 for CRS-less data that looked like lon/lat and
  projected it, while every
  [`predict()`](https://rdrr.io/r/stats/predict.html) method passed the
  fit’s CRS as a target, a branch that *stamped* it onto the raw
  numbers. The same rows sat in two different places, and
  `predict(fit, newdata = training rows)` disagreed with `fitted(fit)`
  by up to one response SD (R² 0.98 in-sample, 0.64 via newdata). The
  heuristic is now a single function used by both branches; a fit
  records the assumption it was built under and replays it on CRS-less
  `newdata`. Two further symptoms of the same split, CRS-less
  LINESTRINGs aborting in
  [`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  (“crs not found”), and hex/square
  [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  refusing input voronoi accepted, are fixed with it. The assumption is
  now announced with a real R warning.

- **[`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  refuses a malformed `weights` matrix** instead of silently
  substituting the default k-NN(8) matrix (I = 0.874 returned for four
  malformed shapes against 0.805 for the weights actually supplied).

- **The fold-provenance fingerprint no longer refuses the caller’s own
  data.** Three defects in the version introduced last pass: a character
  `..row_id` was coerced to all-`NA` (and matched row 1 everywhere);
  coordinates were compared as `"%.7g"` strings and flipped on the ~1 in
  5000 that a reprojection moved by 5e-9°; and polygon input was probed
  *after* pointization, so a different `pointize` in the cv call read as
  different data. Both sides now probe the geometry as supplied, keep
  IDs in their own type, and compare numerically within 1e-6°.

- **`n_folds_attempted` counts the folds supplied.** A fold whose test
  rows were all removed as incomplete vanished before fitting and was
  absent from both counts, so five supplied folds reported `4/4`. It is
  announced with a real warning.

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)’s
  elbow uses the signed deviation below the chord.**
  [`abs()`](https://rdrr.io/r/base/MathFun.html) let a concave bump
  *above* the chord (a k where k-means fell into a worse local optimum)
  win with the same magnitude.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  returns `NA` for a constant variable** (an exactly explained response,
  or a constant one) instead of a fitted “range” of 168 or 673 from a
  variogram that is identically zero. `make_folds(auto_range = TRUE)` no
  longer re-opens the unseeded subsample by forwarding its own
  `seed = NULL`.

- **[`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  attaches a user-supplied *global* `lscale` prior at coefficient
  level**, the same way it does its own, so
  `set_prior(..., class = "lscale")` reaches Stan instead of being
  discarded.

- **[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) on a
  `gwr_fit` returns the prediction when a predictor is named
  `prediction`.** The model-term exclusion added last pass was applied
  to `gwr.predict()`’s SDF too, where coefficients are suffixed `_coef`
  and the column literally named `prediction` *is* the prediction;
  [`predict()`](https://rdrr.io/r/stats/predict.html) returned all `NA`.

- Smaller: a logical response meets the same binary-response guard as
  `0/1`;
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md)
  errors on a non-numeric response instead of returning `n = 0`;
  [`fitted.bayesian_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-fitted.md)
  errors when the posterior cannot be drawn instead of returning silent
  `NA`;
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  refuses a grid above `max_cells` (default 1e6) up front;
  `make_folds(method = "buffered_loo")` states its guard in bytes
  (splits are ~4n² bytes; the old n = 20000 cap admitted 1.6 GB); `-0`
  and `0` are the same coordinate in the duplicate-aware k-NN;
  `.morans_i_for_k()` returns the `NA` pair whenever the moments are
  unavailable.

- **Documented warnings are now R warnings.** Eight paths the manual
  described as warning only wrote a logger line, invisible to
  `tryCatch(warning = )`, `expect_warning()` and `options(warn = 2)`:
  [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  returning `NULL`, the CRS assumption in
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  and stamping in
  [`harmonize_crs()`](https://elkronos.github.io/gis_modeling_toolkit/reference/harmonize_crs.md),
  GWR collinearity, seed clamping in
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md)
  /
  [`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md),
  dropped rows in
  [`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md),
  and the dropped column in
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md).
  Three deliberate methodological cautions (`include_coords = TRUE`,
  `random_kfold` feature selection, non-standardised Moran weights) stay
  logged and their documentation now says so.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) on a Bayesian GP
  fit depended on which other rows shared the call.** brms 2.x stores
  `Xgp`, `dmax` and `cmeans` in a fit’s GP basis but **not** the
  Hilbert-space boundary `L`, so `brms:::.data_gp()` recomputes it from
  whatever rows [`predict()`](https://rdrr.io/r/stats/predict.html) is
  handed. Every eigenfunction of the approximation therefore moved with
  the newdata bounding box while the fitted basis coefficients stayed
  put. Measured: `L` was 5.57 at fit time, 4.02 for a five-row `newdata`
  and 3.63 for one row;
  [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md)
  on the same 10,000-cell grid differed by **1.78** between
  `chunk_size = 5000` (the documented default) and a single call; and
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md),
  which predicts each test fold separately, scored **every** fold
  against a basis the model was never fitted with.
  [`predict.bayesian_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-predict.md)
  now pins the boundary by appending the training coordinate extrema and
  dropping them again, so the chunked, fold-wise and single-call answers
  are identical.

- **A predictor whose name is not a syntactic R name fitted a different
  model.** Every backend builds its formula from these names, so a
  column called `"B5-B4"` was fitted as `B5 - B4` (a different model,
  silently, with `$predictor_vars` still reporting `"B5-B4"`) and
  `"band 4"` died inside
  [`str2lang()`](https://rdrr.io/r/base/parse.html) with a parser error
  naming no column.
  [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  now refuses such names up front and says which column and what to do
  about it. (Backticking is not a fix: the `sp` coercion GWmodel needs
  runs the names through
  [`make.names()`](https://rdrr.io/r/base/make.names.html) anyway, after
  which the formula and the data disagree.)

- **`summarize_by_cell(deff = "kish")` weighted the response with a
  predictor’s ICC.** The fallback to the predictor ICC is for the case
  where no response was supplied; applying it whenever the response’s
  own ICC came out non-positive meant that merely adding a predictor to
  the call changed the response’s regression weight by a factor of
  **20**, while the response SE was (correctly) left at `deff = 1`.

- **A column literally named `n` was summarised as the row count.**
  [`dplyr::summarise()`](https://dplyr.tidyverse.org/reference/summarise.html)
  makes each new column visible to the expressions after it, so the row
  count shadowed a response or predictor named `n`: `resp_mean_n` came
  back equal to `n`, with `sd` and `se` `NA`, and no message.

- **Variogram models are fitted with a nugget.** A nugget-free model
  forces the curve through the origin, and gstat’s default `N/h^2`
  weights buy that constraint by collapsing the range: with a 50% nugget
  the fitted range came back at about **0.45** of the truth, so
  `make_folds(auto_range = TRUE)` built blocks less than half the
  correlation length it reported.

- **The directional maximum is used only when anisotropy is
  established.** Splitting 180 degrees four ways leaves each directional
  variogram about a quarter of the point pairs, and the maximum of four
  noisy estimates is biased upward: on isotropic simulated fields the
  returned range ran about **40%** above the truth and the “notable
  anisotropy” warning fired on the majority of them. An omnidirectional
  variogram is now fitted alongside and is the default answer; the
  directional maximum is used when all four directions fit, their ratio
  exceeds 1.5, **and** the widest stands more than 1.5x above the
  all-pairs estimate. On the package’s own test field (true range 80)
  the old rule returned 248 and the new one returns 84; genuine 3:1
  anisotropy is still recovered.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) replays the CRS
  decision the fit was made under, including a negative one.** When
  CRS-less training data were passed through as planar, nothing recorded
  that, so every [`predict()`](https://rdrr.io/r/stats/predict.html)
  re-ran the lon/lat heuristic on `newdata` alone; and a **subset** of
  those same training rows, whose own bounding box sits inside the
  lon/lat envelope, was judged differently from the whole: taken for
  degrees, reprojected, and predicted about 1e6 m from where it was
  fitted. `predict(fit, training_subset)` disagreed with
  `fitted(fit)[subset]` by more than the response’s standard deviation
  while `predict(fit, full_data)` agreed exactly.

- **Antimeridian data are no longer flattened onto EPSG:3857.** A
  bounding box cannot distinguish global coverage from a layer
  straddling +/-180 degrees, but the coordinates can (one very large gap
  in the sorted longitudes). Web Mercator *splits* such a layer: two
  stations 41 km apart came out **40,068 km** apart, destroying every
  distance downstream. Only genuinely global coverage now falls back to
  EPSG:3857.

- **The projection for a wide extent is chosen by measurement, not by
  rule of thumb.** Albers standard parallels came from the bounding box
  while the conic/azimuthal branch came from the centroid latitude, so a
  trans-equatorial extent put the parallels either side of the equator:
  at `lat_1 = -lat_2` PROJ refused the string outright and
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md),
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  and
  [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  all aborted with an internal-looking “invalid crs”, and just short of
  it the projection distorted distances by **15.6%** against the single
  UTM zone’s 1.65%. The candidates are now scored by projecting a sample
  of the data’s own points and comparing planar with geodesic distances,
  using WGS84 ellipsoidal distances (Vincenty), not
  [`sf::st_distance()`](https://r-spatial.github.io/sf/reference/geos_measures.html)’s
  s2 sphere, whose 0.24–0.56% gap from the ellipsoid is the size of the
  errors being ranked and mis-ordered the candidates on 16 of 40 random
  wide extents; the message reports both figures.

- **[`fitted.gwr_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-fitted.md)
  could return a coefficient surface.** Which GWmodel call produced an
  SDF was inferred from its column names, so a *predictor* ending in
  `_coef` made a `gwr.basic()` SDF look like a `gwr.predict()` one and
  switched off the model-term exclusion; with a second predictor named
  `yhat`, [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) then
  returned that predictor’s local coefficient surface (R2 **-2.28**
  against 0.986) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md)
  followed it. The mode is now passed explicitly.

- **A logical predictor supplied as text was silently mis-coded.**
  `is.numeric`, `is.factor` and `is.character` are all `FALSE` for a
  logical, so the type guard skipped it entirely: a `"TRUE"`/`"FALSE"`
  character column (what a CSV round trip produces) was factor-coded 1/2
  against splits built on 0/1, sending every row to the `TRUE` side
  (correlation **0.21** with the correct predictions).

- **[`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  scores every model on identical folds.** The documented guarantee only
  held when `folds` was supplied: with `folds = NULL` each backend built
  its own from `k`, `seed`, `block_size` and the rest, so a per-model
  `block_size` put **104 of 150 rows** in different folds for GWR and
  RF, and `seed = NULL` did the same with no overrides at all. The folds
  are now built once, and the arguments that decide the split are
  protected.

- **User weights with a non-zero diagonal.** Every moment of Moran’s I
  assumes no observation is its own neighbour. A self-inclusive
  row-standardised kNN matrix (an easy thing to build by hand) rejected
  the null on **75%** of white-noise residuals at a nominal 5%, with no
  condition raised. The diagonal is now zeroed with a warning.

- **`build_tessellation()$index` no longer snaps outside points to the
  nearest cell.** Points outside every cell were assigned to whichever
  was closest, so a summary built from the index counted all 40 points
  of a layer whose study area held 10, while
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  on the same cells correctly reported 30 misses. Only a point within a
  thousandth of a cell width is snapped now; the rest are `NA`, and the
  count is logged.

- **[`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md)
  is stable across projections again.** The sort key was the raw double
  centroid, so cells sharing an exact `x` in one CRS differed by ~1e-11
  degrees after a round trip through another: **14 of 16** cells got a
  different ID depending on which CRS the layer arrived in, the exact
  failure the function exists to prevent. The key is now rounded to 7
  decimals (about a centimetre).

- **A numeric `deff` is applied as the uniform inflation it is
  documented to be.** The `E[s^2]` correction the estimated design
  effects apply is derived from within-cell correlation and is
  unjustified for a constant the caller chose: `deff = 2` doubled a
  3-point cell’s SE instead of multiplying it by `sqrt(2)`, and returned
  `NA` for every cell with `n <= deff`.

- **The Kish ICC guard matches its documentation.** The docs promise “at
  least 2 cells with 2+ observations; falls back to `deff = 1`
  otherwise”, and the check was only `k >= 2, N >= 4`: all-singleton
  cells give a within-group sum of squares of 0 and therefore an ICC of
  exactly **1**, a design effect of `n` from data carrying no
  within-cell information at all.

- **[`gp_lengthscale_bounds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gp_lengthscale_bounds.md)
  and the GP basis use two dimensions and unique locations.**
  [`stats::dist()`](https://rdrr.io/r/stats/dist.html) uses every
  column, so POINT Z geometry gave 3-D length-scale bounds in mixed
  units; and
  [`brms::gp()`](https://paulbuerkner.com/brms/reference/gp.html)
  defaults to `gr = TRUE` and reduces its covariates to unique rows
  before taking the boundary, so replicated locations made the package’s
  `S` (and with it `gp_c` and the basis-adequacy threshold `gp_ell_min`)
  wrong by that factor (0.68x with one heavily-sampled station).

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  and
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  drop the Z dimension.**
  [`gstat::variogram()`](https://r-spatial.github.io/gstat/reference/variogram.html)
  and
  [`sf::st_distance()`](https://r-spatial.github.io/sf/reference/geos_measures.html)
  use every coordinate dimension, so an XYZ layer had its elevation
  folded into each lag: the returned “range” was a length in 3-D (413.6
  against 136.8 for the same stations) while the block grid, the
  buffered-LOO buffer, NNDM’s neighbour distances and
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  all work in 2-D map distance.

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  returns the elbow first.** Under the geometric criterion (the default,
  and the fallback every model-aware call takes below the nine-cell
  floor) the candidates came back sorted ascending, so the knee sat in
  the middle: `k[1]` and `top_n = 1`, both documented as “the top-ranked
  candidate”, returned **knee − 1** on every such call, and the help
  example answered `1` for two clearly separated clusters. The vector is
  now knee first, then its lower and upper neighbours, so position 1
  means the same thing on both paths. The quick-start data’s answer
  moves from `3 4 5` to `4 3 5`. Same code in 1.0.0.

- **[`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  is invariant to rotating the layer.** Two things were not. The lag
  cutoff was a fraction of the bounding-box *diagonal*, a property of
  the axes rather than of the points, which grows by up to √2 when the
  same layer is rotated 45°; it is now a fraction of the farthest pair
  (found on the convex hull), as the documentation always said. And the
  directional maximum is **never** preferred over a usable all-pairs
  fit. The 1.0.0 code returned the widest of two axis-aligned
  directions; the three hurdles later put in front of it (all four
  directions fitted, ratio above 1.5, maximum above 1.5× the all-pairs
  fit) still let the noise through; on one isotropic field rotated in
  10° steps they “established” anisotropy in **14 of 18** orientations
  and returned ranges from 225 to 529, a 2.35× spread produced by
  nothing but the direction the axes pointed. The four directional
  ranges are still reported, as a diagnostic, in the `directional`
  attribute; `anisotropy_used` is `TRUE` only when the all-pairs fit
  itself failed. A field *known* to be anisotropic should size its
  blocks from `max(attr(range, "directional"))` explicitly, and the log
  line says so.

  The variogram fit itself no longer depends on gstat’s single starting
  value. `fit.variogram()` starts the optimiser at a third of the
  longest lag; for a field whose range is a small fraction of the extent
  that start is ten times too long, and whether the iteration landed or
  collapsed to a singular model depended on floating-point details; the
  same 250-point field fitted on Linux and came back singular on an
  arm64 Mac, where the estimate then fell through to the directional
  maximum (315 against a true range of 80). Shorter and longer starting
  ranges are tried as well, the converged, non-singular fit with the
  smallest weighted sum of squares (gstat’s own criterion) is kept, and
  a converged spherical fit is preferred over an exponential one that
  did not converge. When no model fits at all (a flat, nugget-only
  variogram) the `NA` now carries the empirical variogram, so
  `plot(fit, type = "variogram")` draws it and says why there is no
  range instead of refusing.

- **[`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  splits tied neighbour distances.** The k-nearest neighbour weights
  broke ties at the k-th distance by whichever point came first (in row
  order on the dense path, in kd-tree order under **FNN**) so the same
  data in a different row order gave a different I, z and p whenever
  observations shared a location (repeat visits), and on gridded data
  the answer depended on whether FNN was installed. Points tied at the
  k-th distance now share the remaining weight equally, on both paths,
  which is the only rule that is a function of the geometry alone; the
  matrix is row-standardised as before. Where no distances tie the
  weights equal `spdep`’s k-NN weights exactly; on repeat-visit data
  every co-located twin is retained with its share, and the statistic no
  longer changes when the rows are shuffled or when **FNN** is
  installed. Same code in 1.0.0.

- \*\*[`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)‘s
  collinearity diagnostic is the scaled condition index, thresholded at
  30.\*\* It was [`kappa()`](https://rdrr.io/r/base/kappa.html) on the
  raw, unscaled predictor matrix at 1e6; a number that depends on the
  predictors’ units, so rescaling a column changed it and the threshold
  was a threshold on nothing: a design with a scaled condition index of
  1322, whose local coefficients ran from −86 to +150 around a true
  value of 2, raised nothing. Belsley’s index (every column scaled to
  unit length, intercept included, the ratio of the largest to the
  smallest singular value) is now computed for the global design and for
  each sampled local window, and the conventional 30 is the threshold in
  both. Expect the warning on designs that were silent before.

#### API and default changes

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  returns `NA` instead of a number when the fitted range runs past the
  longest observed lag, or the optimiser stopped at its iteration limit.
  Such a range is *unidentified*, not long (the empirical variogram
  never reached a sill) and sizing blocks or design effects with it is
  worse than declining to. The refusal carries `rejected_range` and
  `rejected_reason` attributes and keeps the fitted variogram, so
  `plot(type = "variogram")` can draw it; the result is classed
  `sac_range`, so it prints as a bare `NA` rather than dumping the fit
  to the console. Callers that fed the old number straight into
  `make_folds(block_size = )` now need to handle `NA`; that is the
  point.

- Removed the legacy wrappers `evaluate_models()`,
  `evaluate_models_cv()` and `phi_prior_bounds()`. Use
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md),
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  and
  [`gp_lengthscale_bounds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gp_lengthscale_bounds.md).

- [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  gains an `"RF"` branch and an `rf_args` argument, so a `ranger` forest
  can be compared against GWR and the Bayesian GP on identical folds.
  Unrecognised model names now raise a warning and are dropped, and a
  request with nothing recognised left is an error. Previously a bare
  [`intersect()`](https://rdrr.io/r/base/sets.html) discarded anything
  outside `c("GWR", "Bayesian")` and fell back to GWR, so
  `models = "RF"` silently ran GWR and reported it as the answer.

- [`coef()`](https://rdrr.io/r/stats/coef.html) on a `spatial_fit` now
  either returns coefficients or errors; it never returns `NULL`.
  [`coef.gwr_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-coef.md)
  and
  [`coef.bayesian_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-coef.md)
  used to return `NULL` on failure, which is indistinguishable from
  “this model has no fixed effects”, so `lapply(fits, coef)` quietly
  produced a short answer.
  [`coef.rf_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-coef.md)
  errors as before, since a forest has no coefficients; use
  `fit$info$importance`. See
  [`?new_spatial_fit`](https://elkronos.github.io/gis_modeling_toolkit/reference/new_spatial_fit.md).

- Every [`predict()`](https://rdrr.io/r/stats/predict.html) method
  errors when the number of predictions does not match the number of
  rows that survived cleaning. It used to recycle silently: two
  predictions for four clean rows produced a four-row answer.

- [`create_grid_polygons_cached()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons_cached.md)’s
  default `type` is now `"square"`, matching
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md).
  The two disagreed, so cached and uncached calls built different grids
  from the same arguments.

- [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  keeps `cell_id` on `"hex"` and `"square"` grids instead of deleting it
  after indexing, so all four methods return the same ID column and
  `plot_tessellation_map(fill_col = "cell_id")` works on a grid.
  `poly_id` is retained alongside it. `params$expand` now echoes the
  value passed rather than a hard-coded `0`; the grid and triangle
  methods still ignore `expand`, which is now documented.

- [`clip_target_for()`](https://elkronos.github.io/gis_modeling_toolkit/reference/clip_target_for.md)
  projects lon/lat input before applying `expand`. The
  fraction-of-extent form was computed from a bounding box in degrees
  and handed to
  [`sf::st_buffer()`](https://r-spatial.github.io/sf/reference/geos_unary.html),
  which reads `dist` as metres. The returned clip target is therefore in
  the projected CRS, not the input CRS, and says so.

- Voronoi, grid and triangle clipping union the boundary first. Against
  a multi-feature boundary,
  [`st_intersection()`](https://r-spatial.github.io/sf/reference/geos_binary_ops.html)
  split every straddling cell into one row per boundary feature and
  grafted the boundary’s attribute columns onto the result.

- `predict.bayesian_fit(newdata = NULL)` honours `summary`, `type` and
  `draws`. It short-circuited to
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html), which caches
  epred column means and nothing else, so `summary = "median"` returned
  means and `type = "predict"` returned expected values, silently.

- [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  accepts `predictor_vars = character(0)`, making intercept-only spatial
  GP models reachable from
  [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md).
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  and
  [`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  reject an empty set explicitly.

- `fit_bayesian_spatial_model(control = )` is *merged* over the package
  defaults (`adapt_delta = 0.9`, `max_treedepth = 12`) rather than
  replacing them. Passing `list(max_treedepth = 15)` silently dropped
  `adapt_delta`, the setting the divergence warning tells you to raise.

- [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)’s
  `predictive_coverage` is averaged across folds **weighted by each
  fold’s `n_pred`**. The per-fold values are means over that fold’s test
  rows, so an unweighted average is not the pooled quantity once fold
  sizes differ, and `block_kfold` tolerates a 3:1 imbalance before it
  even logs a warning.

- The three seeding functions
  ([`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md),
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md),
  [`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md))
  all emit `seed_id` and `method` columns, so they are drop-in
  interchangeable.
  [`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md)
  returns seeds in the boundary’s CRS for every method; per-branch
  alignment had made the final alignment block unreachable.

- Geometry-type checks require **every** geometry to be an accepted
  type, not merely one of them. A mixed POINT/POLYGON layer passed a
  POINT-only check.

- [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  errors on a `target_crs` that does not resolve to a usable CRS, rather
  than returning the input unchanged and letting unprojected coordinates
  flow into distance and area computations.

- [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  derives the GP basis count (`gp_k`) and boundary factor (`gp_c`) from
  the ratio of the estimated length-scale to the domain size, rather
  than from the number of observations.

  [`brms::gp()`](https://paulbuerkner.com/brms/reference/gp.html) builds
  a full tensor grid, so `gp(..x, ..y, k = gp_k)` carries `gp_k^2` basis
  functions; `gp_k` is the count *per dimension*. The previous rule
  reduced to `max(15, floor(sqrt(n)))` for any `n` above 45, making
  `gp_k^2` identically `n`: at n = 10,000 the model carried 10,000 basis
  functions and an n × n design matrix, at which point the approximation
  was no longer approximating anything.

  Across the scenarios in `dev/baseline-structural.rds` the derived
  value is 22–24 per dimension and largely independent of `n`: at n =
  2,000 the basis count falls from 1,936 to 576, at n = 10,000 from
  10,000 to 529, and at n = 200 it *rises*, 15 to 23. It is a
  correction, not an optimisation, so results move in both directions.
  `gp_c` was hard-coded at 1.5, too small whenever the length-scale
  exceeds roughly half the domain half-range; the derived value ranges
  2.85–3.59 over the same scenarios. Pass `gp_k` and `gp_c` explicitly
  to restore the old behaviour. For scale, a 4-fold cross-validated fit
  at n = 2,000 with 2 chains × 1,000 iterations takes 1,186 s on the
  reference machine at cross-validated R² 0.927
  (`dev/baseline-accuracy.rds`, 2026-08-20); no comparable timing was
  captured for 1.0.0, so none is quoted.

- The GP term is built with `scale = FALSE`, changing the default result
  of every Bayesian fit.
  [`brms::gp()`](https://paulbuerkner.com/brms/reference/gp.html)
  otherwise rescales its covariates so the maximum pairwise distance is
  1 and reports `lscale` in that space, while this package standardises
  the coordinates itself and expresses the length-scale prior, `gp_c`
  and the basis adequacy threshold in those units. The two
  normalisations differed by roughly the maximum pairwise distance (~4.9
  for standardised 2D coordinates), leaving the automatic prior about
  five times too diffuse, a likely contributor to divergent transitions
  and rejected initial values. There is now exactly one coordinate
  scaling.

- The GP fits one length-scale per coordinate axis (`gp_iso = FALSE`), a
  second change to default Bayesian results. Coordinates are
  standardised per axis, so a single shared length-scale made the kernel
  anisotropic in the original CRS by the ratio `sd(X)/sd(Y)`, a property
  of the sampling layout, not of the process. Pass `gp_iso = TRUE` for
  the previous behaviour; cost is unchanged, since the tensor grid is
  `gp_k^2` either way.

- The automatic GP length-scale prior is a calibrated inverse-gamma
  rather than `normal(0, sd)`, a third change to default Bayesian
  results. A half-normal on a positive parameter puts its mode at zero,
  so most of its mass sat at length-scales shorter than the basis can
  resolve, where the Hilbert-space approximation develops a funnel and
  the sampler diverges. The replacement pins 1% of its mass below the
  estimated lower bound and 1% above the upper. The two tail conditions
  have one exact solution (a one-dimensional root in the shape) and that
  is how it is found, so the calibration succeeds for any bounds with
  `upper > lower`; degenerate bounds fall back to the half-normal with a
  logged note. The prior applied is recorded in `$info$gp_lscale_prior`.

- [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  no longer forces continental-extent data into a single UTM zone.
  Transverse Mercator scale error grows quadratically with distance from
  the central meridian, so data spanning the contiguous United States
  carried distance errors of roughly 7.5% near the extent edge,
  propagating silently into
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md),
  `make_folds(block_kfold)` block sizing, GWR bandwidth selection and
  the GP length-scale. Extents reaching more than 5° from the candidate
  zone’s central meridian now receive an equal-area projection centred
  on the data, with a logged explanation. Only longitude offset triggers
  the switch, since `cos(lat)` shrinks the distance from the central
  meridian and a tall narrow north-south extent is UTM’s design case.
  (Which equal-area projection is no longer decided by latitude band;
  see *The projection for a wide extent is chosen by measurement* below,
  which also replaced the EPSG:3857 fallback for wide bounding boxes
  with antimeridian detection.) Pass `target_crs` to override.

- Core counts follow the session’s `mc.cores` opt-in, and are capped.
  [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)’s
  documented default was
  `cores = max(1L, parallel::detectCores() - 1L)`, and
  `cv_*(parallel = TRUE)` auto-detected the same way with no cap; 63
  workers on a 64-core host, and a hard error wherever
  `_R_CHECK_LIMIT_CORES_` is set. The Bayesian default is now
  `getOption("mc.cores", 1L)`; the auto-detect path is capped by that
  option when it is set; and every worker count, explicit or not, is
  capped at the machine’s core count (with a message) and at two under
  `R CMD check`.

#### Guards, messages and stricter input handling

- [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  now drops rows whose geometry is empty or whose coordinates are not
  finite, and counts them in its existing log line.
  [`st_geometry_type()`](https://r-spatial.github.io/sf/reference/st_geometry_type.html)
  calls an EMPTY POINT a “POINT”, so nothing ever looked at the
  coordinates: such a row reached GWmodel as a raw `sp` coercion error
  naming no row, `ranger(include_coords = TRUE)` as “Missing data in
  columns”, and brms at predict time as an infinite GP boundary that
  made **every** basis function on the surface `NaN`. It also refuses a
  response listed among its own predictors, which was leakage in the
  forest, a silently reduced model in GWR, and duplicated rows plus a
  phantom `<none>` entry in the GWR selection table.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  validates `k`. A non-integer `k` truncated inside
  `rep(floor(n/k), k)`: only `floor(k)` folds were built, the last rows
  of the permutation landed in **no** test set, and `k` was echoed back
  unchanged, so `length(folds) != k`.

- `make_folds(block_kfold)` refuses a grid it cannot build. There was no
  cap on `nx * ny`, so `block_size` in the wrong unit asked for 1e8-1e11
  cells and exhausted memory; the message now names the implied cell
  count, the extent and the CRS units, as
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  already did.
  [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md)
  gained the same guard on `cell_size` and `n_cells`.

- Hand-built `folds` are checked. Train and test overlapping is not
  cross-validation (the model is fitted and scored on the same rows and
  the result is reported as a CV score: RMSE 0.50 against 0.97 for the
  same data properly split), and is now refused; fold IDs that name no
  row were dropped silently by `na.omit(match())` and are now counted
  and logged.

- The fold provenance probe tolerates a row it could not measure. It was
  taken before the empty-geometry filter, so it carried `NaN`
  coordinates and every later `cv_*()` call on the same data died with
  R’s internal “missing value where TRUE/FALSE needed”.

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  drops rows with unusable coordinates instead of returning `NA` for the
  whole layer under the message “variogram model fit failed”, which
  blamed the fit rather than the row and disagreed with
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  on the same data.

- GWR’s local collinearity spot-check now runs **after** the bandwidth
  is chosen, includes the intercept column, and treats a non-finite
  condition number as extreme. On the default path (`bandwidth = NULL`)
  it used a stand-in window, so the documented warning never fired;
  without the intercept it could not see an indicator constant inside a
  window; and `is.finite(cn) && cn > 1e6` discarded exactly singular
  designs. A new post-fit warning counts local regressions that returned
  non-finite coefficients; previously
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md)
  silently reported metrics computed from the survivors (n = 18 of 200,
  R2 = 0.96).

- [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  warns when a fixed bandwidth is implausibly small for the data’s
  extent. The bandwidth is a distance in the CRS the fit runs in, which
  [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  may have chosen: 0.2 supplied for lon/lat data is 0.2 metres, and
  every local window came back empty with nothing raised. The argument’s
  documentation now says so.

- [`summary.spatial_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summary.spatial_fit.md)
  applies the same response-type guard as
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md).
  A character response still produced `n = 0` and all-`NA` metrics
  there, and a factor died inside
  [`abs()`](https://rdrr.io/r/base/MathFun.html).

- [`print.spatial_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/print.spatial_fit.md)
  prints the CRS (which its documentation has always promised) and one
  `Formula` line. [`sprintf()`](https://rdrr.io/r/base/sprintf.html)
  vectorised over a multi-element
  [`deparse()`](https://rdrr.io/r/base/deparse.html), so every
  `bayesian_fit` printed its formula as two mangled fields; the `gp()`
  term this package builds is always long.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  warns when `cells_sf` carries duplicated IDs (each summary row is then
  repeated per matching cell, so `sum(n)` exceeds the number of points),
  and realigns **every** per-cell vector in `deff_applied` after the
  join, not only `deff`: `$rbar` was left in pre-join order, so
  `deff[i]` and `rbar[i]` described different cells.

- [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  warns when no feature falls in any polygon instead of returning an
  empty layer silently.

- `create_grid_polygons(target_cells = )` builds square cells for
  `type = "square"`. `cellsize = c(w/nx, h/ny)` forced an exact bbox
  tiling, so the cells were rectangles (aspect 10.5 on a 1000:1 strip).
  For `type = "hex"` a differing `cellsize[2]` is now collapsed with a
  warning before the `max_cells` estimate, which used both components
  and was therefore off by their ratio.

- [`create_grid_polygons_cached()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons_cached.md)’s
  renumbering is documented: it applies
  [`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md)
  and
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  does not, so the same cell carries a different `poly_id` from the two
  builders.

- `get_voronoi_seeds(method = "kmeans")` clusters in two dimensions and
  drops rows with unusable coordinates, matching
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md).
  It used every column of
  [`st_coordinates()`](https://r-spatial.github.io/sf/reference/st_coordinates.html),
  so POINT Z geometry was clustered in 3-D with elevation dominating,
  and an EMPTY POINT crashed inside
  [`kmeans()`](https://rdrr.io/r/stats/kmeans.html).

- [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  refuses a factor or character response, which
  [`as.numeric()`](https://rdrr.io/r/base/numeric.html) silently turned
  into level codes: re-ordering the levels of the same factor changed
  the chosen number of levels and every `moran_z`.

- [`plot_tessellation_map()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_tessellation_map.md)
  brings CRS-less layers into the plot’s CRS instead of passing them
  through to fail inside
  [`ggplot_build()`](https://ggplot2.tidyverse.org/reference/ggplot_build.html)
  at print time with sf’s message, naming no layer; and it borrows a CRS
  from an overlay when the tessellation itself has none.

- Documentation corrected where it did not match behaviour:
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  states how it chooses a projection for a wide extent (by centroid
  latitude when that entry was written, by measured distortion in this
  release) and that the choice is announced rather than silent;
  `.looks_like_lonlat()`’s two tests are a disjunction and the extent
  test decides first, so a small planar survey inside the lon/lat
  envelope IS taken for degrees; the trade and its reasoning are now
  stated;
  [`harmonize_crs()`](https://elkronos.github.io/gis_modeling_toolkit/reference/harmonize_crs.md)
  no longer claims to match
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  while doing something else;
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  states which estimand its standard errors are for (the grand mean,
  where measured coverage is 0.95, not the cell’s own mean, where the
  naive SE is the better estimate) and that the variogram path applies
  one correlation function to every column.

- **A misspelt `newdata` is an error, not an in-sample answer.**
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md),
  [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md)
  and
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  forward `...` to [`predict()`](https://rdrr.io/r/stats/predict.html),
  which checks it only on the out-of-sample branch, so
  `model_metrics(fit, newdta = hold)` silently took the in-sample branch
  and returned an RMSE of **1.086** where the held-out answer was
  **25.24**, with the same return shape. Arguments in `...` with no
  `newdata` are now refused by name.
  [`predict()`](https://rdrr.io/r/stats/predict.html) on a `gwr_fit` or
  a `bayesian_fit` likewise refuses unknown arguments instead of
  swallowing them;
  [`predict.rf_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-predict.md)
  accepts only ranger’s own predict arguments through `...`.

- **[`predict()`](https://rdrr.io/r/stats/predict.html) enforces one
  `newdata` contract on all three fit classes.** A bare `sfc` died
  inside two of them with R’s “argument must be coercible to
  non-negative integer”; a numeric-at-fit predictor that arrived as
  character (a CSV round-trip) was refused by name by `rf_fit` and
  `bayesian_fit` and returned all-`NA` with a generic backend warning
  from `gwr_fit`; a missing column was reported by two different
  functions in two wordings. All three now run the same check first, so
  the message is the same whichever fit is behind it.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  validates `block_size` the way it validates `k`: a single finite
  positive number, else an error naming the argument. `NA` and a
  length-2 vector used to die as internal R errors, and a negative, zero
  or character value was silently ignored, yet echoed back in
  `params$block_size` as if it had been used. The grid-size guard also
  formats its own message: a `block_size` in the wrong unit could ask
  for a grid past 2³¹ cells on a side, which `%d` refused with “invalid
  format” instead of the documented refusal.

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  says which variable it modelled. A predictor name absent from the data
  was dropped silently by
  [`intersect()`](https://rdrr.io/r/base/sets.html), and with every name
  unknown the **raw** response was modelled; so
  `make_folds(auto_range = TRUE)` sized blocks from a range of 88.5
  instead of the residual range of 362.2 with nothing said. An unknown
  predictor is now an error, as it is everywhere else; a detrending fit
  that fails (an all-`NA` column) raises a warning and falls back to the
  raw response; and a new `detrended` attribute records which was used.

- `make_folds(block_kfold, boundary = )` refuses a boundary containing
  none of the points (almost always two layers in different places, a
  CRS that could only be stamped) and raises a warning counting the
  points that fall outside a boundary that contains some, since the
  region is silently extended to cover them. The single-block error
  names what produced the grid (the block size, `block_nx`/`block_ny`,
  or the automatic grid) rather than always blaming
  `block_nx`/`block_ny`, which the caller may never have passed.

- Rows that no fold names are reported. The `folds` ↔︎ data guard was
  one-directional: fold IDs naming no row were counted and dropped, but
  rows in the data that appear in no fold’s train or test set passed
  with no condition at any level: a `folds` object built on
  `site[1:45, ]` and applied to all 90 rows scored 45 of them and
  reported `n_folds_attempted = n_folds_succeeded = 3`. Every `cv_*()`
  now raises a warning with the count and an example row ID.

- User-facing conditions name the function the user called. The cross-
  validation path leaked two internal names into ordinary console
  output, `.remap_folds():` and `.cv_run_folds():`, and
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md),
  a wrapper around
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md),
  reported every message, warning and error in
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)’s
  name. The `sf`-input assertion shared by the tessellation and seeding
  functions said “Expected an sf object” with no function named; it now
  names the caller and, when handed a whole
  [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  result, says to pass its `$cells`.
  `coerce_to_points(mode = "line_midpoint")`’s MULTILINESTRING refusal
  is prefixed like every other.

- `clear_grid_cache(cache_env = )` removes only its own entries. It
  removed every binding in the environment it was handed and counted
  them all as “entries removed”, so a user who passed a project
  environment lost unrelated objects. Cache keys now carry a
  `spatialkit_grid::` prefix and nothing else is touched.

- `summarize_by_cell(deff = "variogram")` now uses **every** structured
  component of a nested variogram model, each weighted by its partial
  sill, which is the correlation the model implies
  (`1 - gamma(h) / sill`). It read the single largest component, so a
  user-built `Nug + Exp + Sph` model gave a correlation of 0.108 at 200
  m where
  [`gstat::variogramLine()`](https://r-spatial.github.io/gstat/reference/variogramLine.html)
  implies 0.197, and the design effects and standard errors with it.
  Models from
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  are single-component and are unaffected. A model of a family the
  function does not implement (Matern, power, circular, …) was silently
  read as exponential; it now falls back to `deff = 1` with a warning
  that names the family. Exponential, spherical and Gaussian are
  supported.

- `cv_bayes()$predictions$yhat_sd` is the posterior predictive standard
  deviation of each held-out row, from the same draws that give the
  coverage columns. It was an unconditional `NA` placeholder. It stays
  `NA` when `compute_pred_intervals = FALSE` or the draws failed for a
  fold, and it is documented.

- [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  refuses `n <= p + 1` observations with one error, before touching the
  backend. Such a fit cannot have a residual degree of freedom in any
  window; `n = 2` used to warn three times (“only 2 observations”,
  “fallback bandwidth”, “2 of 2 local regressions singular”) and return
  a fit whose fitted values were all `NA`.

- [`create_grid_polygons_cached()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons_cached.md)
  gains `max_entries` (default 50): once the cache holds that many
  grids, adding one evicts the earliest-added. It never evicted, so a
  loop over a thousand boundaries held every grid (about 2 MB per 2,500
  cells) for the life of the session. Nothing but the grids is written
  into a caller-supplied `cache_env`; the insertion order lives inside
  the package. The cache key also hashes the package version, so a cache
  that outlives an upgrade cannot serve a grid built by an older
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md).

- [`spatialkit_quiet()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit_quiet.md)
  accepts a `logger` threshold as well as `TRUE`/`FALSE`, and the value
  it returns can be passed back:
  `old <- spatialkit_quiet(); spatialkit_quiet(old)` restores exactly
  the level that was in force. `spatialkit_quiet(FALSE)` put back the
  package default (WARN) whatever had been set, and the returned value
  was refused as “must be TRUE or FALSE”.

- `.onUnload()` disarms both `logger` appenders, so the `spatialkit`
  logger namespace no longer keeps pointing at the session’s temp-file
  path after `unloadNamespace("spatialkit")`. `.onLoad()` re-registers
  them.

- [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  documents the second reason `"residual"` (and `"auto"`) falls back to
  the randomisation null: fewer than four residual degrees of freedom,
  where the residual variance formula divides by `(n - p)(n - p + 2)`.
  `"residual"` logs a warning when it does, `"auto"` does not, and `df`
  is then `n - 1`.

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  states what “effective range” is for each model, three times the range
  parameter for the exponential fit (95% of the sill), the range
  parameter itself for the spherical fallback (100%), and its
  return-value documentation matches the code: the no-model case (both
  fits singular) returns the classed `NA` with `rejected_reason` set,
  and only the cannot-even-start cases (no `gstat`, too few values, no
  variance, a degenerate extent) return a bare `NA`. Its example now
  demonstrates a fitted range on a simulated field with a known one (3 x
  100 = 300), and a refusal on a field whose range the data cannot pin
  down.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  documents what `block_multiplier` does (the automatic grid aims for
  `block_multiplier * k` blocks, so each fold holds out about that many;
  3 is a compromise, not a published constant), cites Roberts et al.

  2017. and `blockCV` (Valavi et al. 2019) for sizing blocks from the
        autocorrelation range, and notes that `blockCV` takes the fitted
        variogram’s range *parameter* where `auto_range` takes the
        *effective* range, three times that parameter for an exponential
        fit, so larger blocks. `phi` for `method = "nndm"` is explained
        as Mila et al. (2022) define it: the autocorrelation range
        beyond which matching is unnecessary, which
        [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
        supplies.

- `summarize_by_cell(deff = "kish")` says which ICC estimator it is
  (ANOVA with Donner’s `n0`, not REML) and how far the two can differ on
  an unbalanced draw, so the difference is not read as a defect;
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)’s
  training-DI sentence now says what the code does (each fold’s actual
  training rows, not “everything outside the fold”);
  [`?spatialkit`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit-package.md)
  no longer lists [`coef()`](https://rdrr.io/r/stats/coef.html) among
  the methods all three backends share (a forest has none); the internal
  elbow helper no longer claims to match Kneedle, which it does not on
  shouldered curves; the GP basis diagnostic’s code comment attributes
  its 10% posterior-mass trigger to this package rather than to
  Riutort-Mayol et al. (2023).

- [`summary()`](https://rdrr.io/r/base/summary.html) on a fit prints
  `R^2` and `Adj R^2` in ASCII with aligned labels (the superscript two
  rendered as `R<U+00B2>` on non-UTF-8 consoles, and `Adj R²=` had no
  space); [`print()`](https://rdrr.io/r/base/print.html) on a random
  forest likewise; the six console messages that carried an em dash use
  `--`. [`coef()`](https://rdrr.io/r/stats/coef.html) on an `rf_fit`
  prefixes its error `coef.rf_fit():` like its siblings.

- `get_voronoi_seeds(method = "kmeans")` sizes its candidate cloud in
  double precision; `50L * as.integer(n)` overflowed to `NA` above
  42,949,672 seeds.

- README: the opening leakage example says it needs `ranger`; the
  no-viable-models example is assigned so that it does not print every
  fold table on a machine that has the backends; the `auto_range` and
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  failure examples show every line the console actually prints; the
  installation table no longer suggests installing `loo` separately
  (`brms` installs and calls it); the “logged note” from
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  is identified as an INFO-level line in the session log file, not
  console output; the roxygen2 sentence no longer names a version or a
  `RoxygenNote` field.

- The memory-guard test for `make_folds(block_kfold)` stubs out
  [`sf::st_make_grid()`](https://r-spatial.github.io/sf/reference/st_make_grid.html)
  for the two refused calls, so a regression of the guard fails fast by
  name instead of attempting an 8000 x 8000 grid.

- Every `cv_*()` refuses a fold list whose splits carry no
  `train`/`test` element, with an error that names the problem. It read
  `f$train` / `f$test` straight, got `NULL` for both, and built empty
  folds, so the row-coverage warning fired and blamed folds “built on a
  different or subsetted layer”, which was not the cause, and the run
  returned an all-`NA` `overall` with `n_folds_succeeded = 0`.
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  had always refused the same input by name; the two now agree. When the
  splits look positional (two unnamed vectors each) the error says so
  and points at the fold label vector instead.

- The `folds` argument of every `cv_*()` documents all three shapes it
  accepts (a
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  result, a list of `list(train =, test =)` splits, or a vector of fold
  labels), where the help listed only the first two. The label vector is
  what makes folds from another package usable directly:
  `blockCV::cv_spatial()` returns one as `$folds_ids` (its `$folds_list`
  holds two unnamed vectors per fold, which is the shape now refused by
  name).

- `MAPE` and `SMAPE` are documented as what they are: averages over the
  rows whose denominator is non-zero. Both have a denominator that can
  vanish (`MAPE` where the observation is zero, `SMAPE` where
  observation and prediction are both zero) and each drops those rows
  rather than returning `Inf`, which is the right arithmetic but was
  reported nowhere. On a response taking exact zeros (counts, rainfall,
  abundance) the consequence is material: with 62 zeros out of 120,
  `MAPE` is an average over 58 rows presented as though it covered 120,
  and `SMAPE` drops precisely the rows a well-fitted model got right, so
  it reads worse than the fit deserves. The new “Percentage errors on
  responses with zeros” section on
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md),
  inherited by
  [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md),
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md),
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md),
  [`summary()`](https://rdrr.io/r/base/summary.html) and all four
  `cv_*()`, says so, notes that the `n` column is the finite-pair count
  and not the row count either percentage error used, and points at
  RMSE/MAE/R-squared (and, for a Bayesian fit, CRPS and interval
  coverage) as the metrics unaffected by it. No computed value changes;
  returning the per-metric row count would alter the metric frame’s
  column set and is deferred.

### Bug fixes

- Data carrying **no CRS** works again throughout.
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  now rejects a `target_crs` that does not resolve to a usable CRS
  (previously a typo silently made the call a no-op), but internal
  callers derive that target from another object,
  `st_crs(training_data)`, and that object is allowed to have no CRS.
  Passing `NA_crs_` through turned every CRS-less workflow into a hard
  error: [`predict()`](https://rdrr.io/r/stats/predict.html) on all
  three backends, `make_folds(method = "nndm")`,
  `make_folds(boundary = )`, `prep_model_data(boundary = )` and
  [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md).
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md)
  was worse than an error; the per-fold
  [`predict()`](https://rdrr.io/r/stats/predict.html) threw, so every
  fold “failed” and `$overall` came back with `n_pred = 0` and
  `RMSE = NA` behind a generic warning. Internal call sites now pass
  `NULL` (“choose one automatically”) when the source has no CRS; the
  user-facing validation is unchanged.

- `build_tessellation(crs = )`, `create_voronoi_polygons(crs = )` and
  `create_grid_polygons(crs = )` errored with sf’s “cannot transform sfc
  object with missing crs” whenever the input had no CRS, exactly the
  users most likely to pass `crs =`. Reprojection is impossible there,
  but assumption is not: the target CRS is now stamped on with a loud
  warning, matching what
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  already documents. Input that *does* carry a CRS is still reprojected,
  not relabelled.

- [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  built its argument list with `c(list(...), rf_args)`, so any
  `gwr_args`/`rf_args` entry whose name collided with one the function
  sets itself produced two entries of that name and
  [`do.call()`](https://rdrr.io/r/base/do.call.html) died with “formal
  argument ‘seed’ matched by multiple actual arguments”. Since
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md)
  has both `k` and `seed` as formals, `rf_args = list(seed = 3)`
  (straight from the documented usage) was enough to trigger it. Extras
  now replace base entries by name. `data_sf`, `response_var`,
  `predictor_vars` and `folds` are protected and dropped with a warning,
  because a per-model override of those would silently make the models
  incomparable.

- [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  given a single bare `spatial_fit` reported all-`NA` Moran’s I columns
  and logged “‘fit’ is not a spatial_fit object” once per component. A
  `spatial_fit` is itself a list, so it passed the
  [`is.list()`](https://rdrr.io/r/base/list.html) check and the loops
  then iterated the fit’s own components as though they were models. It
  is now wrapped into a one-element named list, exactly as
  [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md)
  already did.

- [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  failed on its own documented fast path. With `FNN` and `Matrix`
  installed the weights are a sparse `Matrix`, and
  [`base::crossprod()`](https://rdrr.io/r/base/crossprod.html) does not
  S4-dispatch on the `dgeMatrix` that `W %*% resid` produces, so the
  call died with “requires numeric/complex matrix/vector arguments”,
  taking
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md),
  which calls it automatically, down with it. Rewritten as
  `sum(resid_c * (W %*% resid_c))`, which is numerically identical and
  uses only dispatching primitives.
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  carried the same bug.

- [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  no longer errors on constant non-zero residuals: the degeneracy guard
  tested the raw sum of squares where Moran’s I is a function of the
  *centred* residuals, so `VI` came out `NaN` and `if (VI > 0)` raised
  “missing value where TRUE/FALSE needed”. A non-finite `VI` is handled
  too.

- `.build_knn_weights()`’s n \> 5,000 guard tests for both `FNN` **and**
  `Matrix`. Keyed on `FNN` alone, an unbounded dense n × n allocation
  went through whenever `FNN` was present but `Matrix` was not.

- [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  drops columns of `features_sf` that would collide with the polygon ID
  column, with a logged warning.
  [`sf::st_join()`](https://r-spatial.github.io/sf/reference/st_join.html)
  suffixed them (`poly_id.x` / `poly_id.y`), which defeated the rename
  afterwards and left the result with **no rows**, reachable simply by
  re-assigning already-assigned points. A join that still fails to
  produce the ID column now errors and names the columns it did produce.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  keeps the `"deff_applied"` attribute when `cells_sf` is supplied;
  [`dplyr::left_join()`](https://dplyr.tidyverse.org/reference/mutate-joins.html)
  rebuilds attributes from its `x` template and dropped it. The per-cell
  vector is remapped onto the joined row order, `NA` for cells holding
  no observations.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  joins on the native ID type when both sides agree. Coercing
  unconditionally made the returned ID type depend on an unrelated
  argument and turned integer IDs into `"1"`, `"10"`, `"2"`, …. A
  genuine class mismatch still coerces both to character and logs why.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  coerces non-POINT geometry before computing a variogram-based design
  effect.
  [`sf::st_coordinates()`](https://r-spatial.github.io/sf/reference/st_coordinates.html)
  returns one row per *vertex*, so a POLYGON or multi-vertex MULTIPOINT
  feature misaligned the coordinate matrix with the data and fed the
  wrong points into every cell.

- `make_folds(method = "buffered_loo")` errors when the buffer excludes
  so much of the data that no fold retains two training points. Those
  folds used to sail through and be dropped one at a time inside the CV
  loop, so the only symptom was a generic “all folds failed” warning at
  the very end.

- `make_folds(method = "block_kfold")` refuses a block size yielding a
  single block covering the whole extent; one fold with an empty
  training set, reported as a run that merely happened to score `NA`. An
  accepted autocorrelation range could trigger it:
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  rejects ranges above half the bounding-box *diagonal* while block
  construction needs half the *width*.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  coerces MULTIPOINT geometry rather than merely accepting it, for the
  [`st_coordinates()`](https://r-spatial.github.io/sf/reference/st_coordinates.html)
  reason above; every fold was misaligned silently.

- Cross-validation no longer renumbers folds. `.remap_folds()` dropped
  unusable folds from a list, shifting every later fold’s index, so
  `fold_metrics$fold` and `predictions$fold` stopped lining up with
  `make_folds()$assignment$fold`. The original index is carried through.
  Folds left with fewer than two training rows are detected there and
  logged, instead of failing one at a time deeper in.

- [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  rejects a `fit_fn` whose
  [`predict()`](https://rdrr.io/r/stats/predict.html) returns the wrong
  number of values. Both the metric computation and the prediction frame
  recycled silently, so two predictions against four test rows yielded a
  four-row frame with metrics computed against fabricated pairs.

- Cross-validation under `parallel = TRUE` reports a fold that died in a
  worker.
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
  returns a `try-error` rather than `NULL`, which the `NULL` filter
  kept, and the failure surfaced as “subscript out of bounds”.
  [`conditionMessage()`](https://rdrr.io/r/base/conditions.html) has no
  method for a `try-error`, so the diagnostic branch itself threw; the
  condition is now taken from the object’s attribute.

- Cross-validation under `parallel = TRUE` is reproducible from `seed`
  and gives results identical to `parallel = FALSE`. `.cv_run_folds()`
  called
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
  without seeding the fork streams, so each worker seeded itself from
  the clock and process ID. One seed per fold is now drawn in the
  parent, making each fold’s stream a function of `(seed, fold index)`
  alone.

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  rejects a singular variogram fit.
  [`gstat::fit.variogram()`](https://r-spatial.github.io/gstat/reference/fit.variogram.html)
  signals failure by setting `attr(., "singular")` and returning
  normally, so testing only for a `try-error` made the spherical
  fallback unreachable *and* let a singular fit’s `range` flow out as
  the estimated autocorrelation range, which
  `make_folds(auto_range = TRUE)` then sizes spatial blocks from.

- `.extract_gwr_values()` requires **every** model-matrix column to
  match a column of GWmodel’s `SDF` before multiplying the local
  coefficients through. A partial match reconstructed a linear predictor
  missing one or more terms and returned it as the fitted value;
  plausible numbers that were simply wrong, feeding
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and every metric
  with no warning. A non-numeric coefficient column is refused rather
  than coerced.

- [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  separates the three degenerate response cases. Folded together, an
  all-dropped dataset was reported as “binary (0 unique values)” and a
  constant response as “binary (1 unique value)”, while a genuinely
  binary non-integer response (1.5 / 2.5) failed the integer-like gate
  and passed unremarked.

- [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  and
  [`gwr_model_selection()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gwr_model_selection.md)
  validate `bandwidth`. Unvalidated, `NA` gave “missing value where
  TRUE/FALSE needed”, a length-2 vector gave “the condition has length
  \> 1”, and with `adaptive = FALSE` a zero or negative distance reached
  GWmodel untouched.

- [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)’s
  local-collinearity spot-check no longer touches the RNG at all. It
  sampled its 30 locations from the global stream and fires only when
  `n > 30` with at least two numeric predictors, so the same script
  produced different fold assignments depending on how many predictors a
  model happened to carry;
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  calls it once per fold. The 30 locations are now evenly spaced ranks
  of the observations ordered by x, then y, reproducible, independent of
  the row order, and drawing no random numbers.

- [`predict.gwr_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-predict.md)
  returns an all-`NA` vector when every row of `newdata` is dropped as
  incomplete, matching the other two backends, rather than surfacing a
  raw sf-to-`Spatial` coercion error.

- [`predict.bayesian_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatial_fit-predict.md)
  transforms `newdata` to the training CRS *before* cleaning it, and
  derives the surviving rows from one sentinel column instead of a
  second, separately-maintained copy of the cleaning rules. It errors
  when a predictor standardised at fit time is absent from `newdata` or
  has arrived as character; silently skipping it handed brms an unscaled
  column against a model fitted on a scaled one. Its failure path
  returns a matrix when `draws = TRUE`, honouring the documented return
  shape.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on a
  `spatial_fit` errors when there are no finite residuals, instead of
  producing a uniformly grey map from `limits = c(Inf, -Inf)`. A
  *perfect* fit is handled too: all-zero residuals gave
  `limits = c(0, 0)`, a degenerate diverging scale whose breaks collapse
  onto one value.

- [`plot_tessellation_map()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_tessellation_map.md)
  logs a warning for a `fill_col` that is not present, instead of
  drawing an unfilled outline map with nothing to say anything had gone
  wrong; a mistyped `label_col` already warned. `xlim`/`ylim` are
  validated, and the `theme` default moved out of the formals so a
  Suggests package never appears in an exported function’s default
  arguments.

- [`harmonize_crs()`](https://elkronos.github.io/gis_modeling_toolkit/reference/harmonize_crs.md)
  announces when it *stamps* a CRS rather than reprojecting.
  [`sf::st_set_crs()`](https://r-spatial.github.io/sf/reference/st_crs.html)
  only relabels; the coordinates do not move.
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  already made that assumption loudly.

- [`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md)
  rejects an EMPTY LINESTRING rather than misaligning the result.
  [`st_line_sample()`](https://r-spatial.github.io/sf/reference/st_line_sample.html)
  yields no midpoint for one (and segfaults in sf 1.0.x), so the sampled
  midpoints stopped corresponding 1:1 with the rows they are scattered
  back into. A count check backstops any other divergence.

- [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md)
  errors on an unnamed list. The loop is over `names(fits)`, so an
  unnamed list iterated zero times and returned `NULL` silently;
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md)
  then died in `seq_len(nrow(...))` nowhere near the cause.

- [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  coerces MULTIPOINT geometry rather than admitting it, and errors on a
  factor or character predictor by name instead of dying inside
  [`colMeans()`](https://rdrr.io/r/base/colSums.html) with “‘x’ must be
  numeric”.

- [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  passes both `cellsize` and `n` to
  [`sf::st_make_grid()`](https://r-spatial.github.io/sf/reference/st_make_grid.html)
  when both are known;
  [`st_make_grid()`](https://r-spatial.github.io/sf/reference/st_make_grid.html)
  does not ignore `n` in the presence of `cellsize` for square grids,
  and omitting it made sf recompute `nx = ceiling(w / cellsize)`, which
  floating-point division pushes one past the intended count. `n` is
  parsed and validated once, up front, instead of being silently coerced
  to `NULL` in one branch and erroring in the other.

- The grid cache key no longer truncates `target_cells`.
  [`as.integer()`](https://rdrr.io/r/base/integer.html) made 25.2 and
  25.7 collide on one key, so the second call silently received the
  first one’s grid, and a `NULL` `target_cells` collapsed
  [`paste0()`](https://rdrr.io/r/base/paste.html) to `character(0)`,
  crashing the lookup.

- [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  normalises a CRS-less `points_sf` to `NULL` rather than `NA_crs_`,
  which is a list and so was not treated as “no CRS supplied”
  downstream. Hex and square grids are built in the points’ CRS, so the
  grid and the points no longer end up in different CRSs and break the
  point-to-cell index.

- `build_tessellation(method = "triangles")` triangulates the **point
  set** when `geometry` is unavailable, via
  [`sf::st_triangulate()`](https://r-spatial.github.io/sf/reference/geos_unary.html)
  on the unioned points. The fallback previously triangulated the convex
  hull *polygon*, discarding every interior point. The result is still
  the Delaunay triangulation of the input; only the resolution of
  degenerate configurations can differ from qhull’s, and the logged
  warning now says so.

- [`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md)
  logs a warning naming the geometry types when it drops non-polygonal
  rows, which it silently did before.

- [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md)
  and
  [`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md)
  validate their inputs
  ([`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md)
  also accepts the `sfc` its documentation always promised), and
  clamping `k` to the number of distinct positions is logged.
  `get_voronoi_seeds(method = "provided")` logs a warning when `n`
  disagrees with `nrow(seeds)`, which it ignores.

- [`gp_lengthscale_bounds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gp_lengthscale_bounds.md)
  validates `coords_xy` and `q_small`. A vector `coords_xy` failed
  inside `.safe_dist()` with “argument is of length zero” and an
  out-of-range `q_small` inside
  [`quantile()`](https://rdrr.io/r/stats/quantile.html), neither naming
  the argument.

- [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  validates the response before handing it to Stan, where nothing points
  back at the column, and validates `gp_k`, `gp_c` and `control`. The
  inverse-gamma prior is written with `%.10g` rather than `%.6f`: a
  small scale rounded to the literal `"0.000000"` and Stan rejected
  `inv_gamma(a, 0)` from deep inside the model block. Tightly clustered
  coordinates get there. The half-normal fallback’s scale is guarded the
  same way.

- [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  names, in a warning, any `gwr_args` entry it drops.
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  has no `...`, so entries meant for
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  alone (e.g. `longlat`) were discarded silently and simply had no
  effect.

- `.compute_reg_metrics()` errors on a `y_train_mean` that is neither a
  scalar baseline nor one value per observation, instead of recycling it
  against the filtered response and silently distorting R².

- **[`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  no longer truncates the grid when `cellsize` and `n` are both
  supplied. This changes results.**
  [`sf::st_make_grid()`](https://r-spatial.github.io/sf/reference/st_make_grid.html)
  does not ignore `n` when `cellsize` is given: for square grids it
  takes the cell dimensions from `cellsize` *and* the counts from
  `nx = n[1]`, `ny = n[2]`, anchored at the bounding-box corner.
  `cellsize = 25` with `n = 2` on a 100 × 100 boundary therefore
  produced 4 cells covering 2,500 of 10,000 square units and silently
  left three quarters of the study area with no cells at all; and
  because `clip = TRUE` had nothing outside the boundary to discard, the
  result looked like an ordinary, complete grid. `cellsize` now wins,
  `n` is dropped with a logged warning naming what it would have done,
  and the same call returns 16 cells covering the whole boundary. `n` is
  still forwarded when the *package* derived `cellsize` from it or from
  `target_cells`, which is what the original code was written for:
  omitting it there lets sf recompute `ceiling(w / cellsize)` and
  floating-point division pushes the count one past the intended value.

- **[`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  no longer refuses a continuous response that happens to take two
  values. This changes results: fits that used to error now run.** The
  guard rejected any response with exactly two distinct finite values as
  “binary” and pointed at `GWmodel::ggwr.basic(family = "binomial")`.
  Two distinct values is not the same thing as binary: a measurement
  censored at a detection limit or saturated at a ceiling (0.0031 /
  12.7401) is perfectly continuous, Gaussian GWR on it is a well-defined
  least-squares problem, and the advice to switch to a binomial family
  is nonsense for such values. The hard stop is now gated on the
  response also being integer-like, which is what the surrounding code
  already used to separate coded categories from measurements. A
  two-valued non-integer response raises a
  [`warning()`](https://rdrr.io/r/base/warning.html) naming the two
  values and asking you to confirm it is genuinely continuous, then
  fits. This also mattered inside
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md),
  where the guard runs once per fold and a small training fold can
  legitimately hold only two distinct values.

- **[`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  no longer reports a Moran’s I that is arithmetically fixed. This
  changes which cell counts it returns.** `.morans_i_for_k()` builds a
  `min(8, n_cells - 1)`-nearest-neighbour weight matrix, so at nine
  cells or fewer every cell neighbours every other one. The
  row-standardised matrix is then complete, `W %*% e = -e/(n - 1)` for
  *any* mean-zero residual vector, and Moran’s I collapses to exactly
  `-1/(n_cells - 1)` whatever the data are. That is not merely
  uninformative: `|I| = 1/(n_cells - 1)` falls monotonically in the
  number of cells, so `criterion = "morans_i"` ranked the largest
  evaluated candidate first every time, and `"combined"` carried the
  same tilt at half weight. Candidates below the floor now return
  `NA_real_` and are excluded from the model-aware ranking; when none
  clears it (the usual outcome at the default `max_levels = 12`, since
  the search evaluates a window around the elbow) the call falls back to
  the geometric ranking and logs a warning. Raise `max_levels` above
  roughly 10 for the model-aware criteria to contribute at all.
  `predictor_vars` also accepts logical columns now, read as 0/1,
  matching
  [`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)/[`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md)/[`predict()`](https://rdrr.io/r/stats/predict.html);
  factor and character predictors are still refused by name.

- `residual_morans_i(fit, k = 1)` no longer errors with “subscript out
  of bounds” on a machine without `FNN`. In the dense fallback the inner
  function returns a scalar at `k = 1`, so
  [`apply()`](https://rdrr.io/r/base/apply.html) simplified the
  neighbour table to a length-n vector and
  [`t()`](https://rdrr.io/r/base/t.html) made it a 1 × n matrix;
  indexing `nn_idx[i, ]` then failed for every `i > 1`. The result is
  now forced to `n × k`.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  no longer dies on an empty or non-finite geometry.
  [`st_coordinates()`](https://r-spatial.github.io/sf/reference/st_coordinates.html)
  yields one all-`NA` row per EMPTY POINT rather than zero rows, so a
  row-count check let them through: `block_kfold`’s
  [`st_intersects()`](https://r-spatial.github.io/sf/reference/geos_binary_pred.html)
  returned `integer(0)`, `..block_id` went `NA`, and the nearest-block
  rescue aborted with “replacement has length zero”. Unusable rows are
  now dropped with a warning naming the count, after `..row_id` is
  stamped so the survivors keep their original row identities, and for
  every method rather than just `block_kfold`; `random_kfold` would
  otherwise put an unplottable point in a fold, and `nndm` and
  `buffered_loo` both feed the coordinates to distance code. The rescue
  itself uses [`vapply()`](https://rdrr.io/r/base/lapply.html) rather
  than [`apply()`](https://rdrr.io/r/base/apply.html), so a point whose
  distances are all `NA` keeps its `NA` instead of collapsing the
  assignment. `points_sf` with no usable coordinates at all is an error
  naming that, not a downstream one.

- Every cross-validation wrapper names the cause when folds fail.
  `.cv_run_folds()` returns each fold’s error text rather than a bare
  `NULL`, and
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md),
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  and
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  append `First error: ...` to both the logged and the R-level “all N
  folds failed” message. Running
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  without `brms` installed previously produced five `fold N fit failed`
  warnings and an all-`NA` `$overall` with `n_pred = 0` in which the
  word “brms” never appeared.

- **The package’s log lines no longer depend on the user’s global
  `logger` configuration.** `logger` seeds a new namespace from the
  global one, so the `"spatialkit"` namespace inherited whatever
  formatter the user had set before loading, and every logging helper
  hands `logger` an *already formatted* string. Under a user’s
  `formatter_sprintf`, every package message containing a literal `%`,
  the CRS distortion figures in
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md),
  the local collinearity percentage in
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md),
  hard-errored with “too few arguments”, and because the helper logs
  *before* it raises the R warning, the warning the manual promises died
  with it. Under the default `formatter_glue` a `{...}` inside a fold
  error was re-evaluated. The namespace’s formatter is now pinned to
  `formatter_paste`, so the message logged is the message written.

- `fit_bayesian_spatial_model(backend = "auto")` chooses **cmdstanr**
  only when a CmdStan build is actually available. It chose it whenever
  the **cmdstanr** *package* could be loaded (a thin interface that is
  often installed without the toolchain it drives) so on such a machine
  every fit died inside the sampler with “CmdStan path has not been set
  yet. See ?set_cmdstan_path”. The package’s own weekly `check-brms` job
  was one such machine: it installs **cmdstanr** to satisfy Suggests and
  never builds CmdStan, and every scheduled run since the Stan smoke
  tests landed failed there. “auto” now falls back to **rstan**, which
  **brms** always brings, and logs the choice; an explicit
  `backend = "cmdstanr"` with no usable build is an error that says to
  run
  [`cmdstanr::install_cmdstan()`](https://mc-stan.org/cmdstanr/reference/install_cmdstan.html).

- `cv_bayes(seed = )` reaches the sampler.
  [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  carries `seed = 123` and the per-fold `fit_args` never set it, so
  every fold of every run sampled from Stan seed 123 and changing `seed`
  changed nothing on fixed folds. Each fold now draws its own sampler
  seed from the fold’s seeded stream, as
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md)
  does for the forest; a `seed` in `fit_args` still overrides it for
  every fold.

- `cv_*(seed = NULL)` is reproducible from
  [`set.seed()`](https://rdrr.io/r/base/Random.html) under
  `parallel > 1`, as the README promised without qualification. With
  `seed = NULL` no per-fold seeds were drawn, so each forked worker was
  seeded by `mclapply()` from the clock and the process ID; three runs
  after the same `set.seed(777)` gave 0.5687, 0.5649 and 0.5623 while
  the sequential call was reproducible. The per-fold seeds are now drawn
  from the caller’s current stream (advancing it, as any RNG-consuming
  call would), so the sequential and parallel paths are the same
  function of the state
  [`set.seed()`](https://rdrr.io/r/base/Random.html) left.

- Warnings raised inside a fold reach the caller from the parallel path.
  R conditions do not cross a fork, so under `parallel > 1` every
  warning raised by the model, including
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)’s
  documented integer-response warning, raised in every fold, reached
  nobody, while the numbers came back identical and the run looked like
  a clean version of the same analysis. The worker now collects them and
  the parent re-raises each distinct message once.

- [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  (and therefore
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md))
  returns the same typed, zero-row `fold_metrics` frame as
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  and
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  when every fold failed, so `subset(fold_metrics, RMSE < 5)` works
  instead of erroring on a missing column.

- [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)
  refuses `k` large enough to make the neighbour matrix dense. The only
  size guard (n \> 5000) applied to the dense fallback; with **FNN** and
  **Matrix** present, `k >= n - 1` allocated `n (n − 1)` pairs
  unguarded. Requests above 2e7 pairs are now an error naming `k` and
  `n`.

### New features

- New
  [`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  and
  [`cv_rf()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_rf.md):
  a `ranger` random forest as a first-class backend, returning an
  `rf_fit` that works with
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md),
  [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md),
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) like any
  other model. Three defaults are opinionated: `include_coords = FALSE`
  (a forest given the coordinates memorises location and fails wherever
  it has not been, Meyer et al. 2019,
  <https://doi.org/10.1016/j.ecolmodel.2019.108815>, and random CV does
  not catch it);
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns
  **out-of-bag** predictions, so
  [`summary()`](https://rdrr.io/r/base/summary.html) on an `rf_fit` is
  not comparable with the other backends and says so
  (`$info$fitted_are_oob`); and importance defaults to permutation
  rather than impurity, which is biased toward continuous and
  high-cardinality predictors (Strobl et al. 2007,
  <https://doi.org/10.1186/1471-2105-8-25>). Compare backends with
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md),
  which now has an RF branch.

  [`predict()`](https://rdrr.io/r/stats/predict.html) on an `rf_fit`
  refuses the type confusions `ranger` would otherwise absorb silently:
  a numeric-at-fit predictor supplied as text (which ranger
  factor-codes, then applies numeric split thresholds to the codes), a
  logical-at-fit predictor supplied as text, and a categorical level the
  forest was never *grown* with; the level set is not enough, since a
  spatial fold holding out a whole class leaves a level with no training
  rows. Arguments that make ranger return a matrix
  (`predict.all = TRUE`, `type = "quantiles"`) are rejected rather than
  flattened column-major. A constant seed is supplied to ranger’s
  predict unless the caller passes one, so prediction does not consume
  the global RNG and `predict_surface(chunk_size = )` (a performance
  knob) cannot shift later random draws. `cv_rf(seed = )` reaches the
  forest in every fold, and gains `pointize`. Passing ranger’s own
  spelling of an argument the wrapper already sets (`num.trees`,
  `min.node.size`, `num.threads`, `mtry`, `importance`, `seed`) through
  `...` is an error naming the wrapper argument to use, rather than
  reaching `ranger()` twice. `num_threads` defaults to
  `getOption("mc.cores", 1L)` (one thread unless the session has opted
  in) for both the fit and
  [`predict()`](https://rdrr.io/r/stats/predict.html), rather than
  ranger’s own default of every core on the machine, and
  `cv_rf(parallel = )` runs each forked fold’s forest on one thread
  unless told otherwise, so the worker count is never multiplied by a
  thread count. See
  [`?fit_rf_model`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md).

- Every `cv_*()` and
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  accept `folds` as a vector of fold labels, one per row (such as
  `make_folds()$assignment$fold`), in addition to a
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  result and a list of `train`/`test` splits, the three shapes
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md)
  already took. The label vector used to fail with R’s “\$ operator is
  invalid for atomic vectors”.

- New
  [`area_of_applicability()`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md),
  implementing the dissimilarity index of Meyer & Pebesma (2021,
  <https://doi.org/10.1111/2041-210X.13650>). Predictors are centred and
  scaled on the training data’s own statistics, optionally weighted by
  variable importance (by the importance itself, not its square root,
  matching `CAST`). A prediction point’s DI is its distance to the
  nearest training point in that space over the mean pairwise training
  distance, and the threshold is the outlier-removed maximum of the
  training data’s own DI. Pass the
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  result you actually validated with; the area is defined relative to a
  performance estimate, and a blocked estimate is a claim about
  predicting further away.

  A model fitted with `include_coords = TRUE` is measured in coordinate
  space, since an index that ignores location would report a point far
  outside the training extent as *inside* on ordinary covariate values
  alone; weights for the two coordinate columns default to the mean of
  those supplied, as the caller has never seen them. Non-`POINT`
  `newdata` is reduced to points, and a CRS present on one side is
  applied to the other. The zero-variance test is relative to each
  column’s magnitude rather than an absolute tolerance, so a predictor
  is not dropped for the **unit** it was recorded in. Categorical
  predictors are refused rather than dummy-coded; logicals are read as
  0/1. A
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  result is resolved by its `..row_id` **values**, which coincide with
  row positions only when the input carried no prior IDs. See
  [`?area_of_applicability`](https://elkronos.github.io/gis_modeling_toolkit/reference/area_of_applicability.md).

- New
  [`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md):
  greedy forward feature selection with **spatially blocked inner
  folds**, which is the whole point of having it. Random inner folds
  inside blocked outer folds select variables that look predictive only
  because nearby points leak between train and test, and the outer loop
  then reports honest-looking numbers for a dishonestly chosen feature
  set. `method` defaults to `"block_kfold"` and logs a warning if set to
  `"random_kfold"`. The empty set is scored first where the backend can
  fit it, so the first variable is judged against a null-model baseline
  rather than accepted unconditionally, and `history` carries that
  baseline as a `step = 0` row. Every candidate set is scored on the
  same observations (the completeness filter matches
  [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  exactly, finiteness test included, so a candidate carrying a single
  `Inf` cannot be preferred for having an easier subset), and the inner
  folds are built once, before the sweep, rather than rebuilt per
  candidate. A `max_fits` budget guards against nesting a sweep inside
  leave-one-out outer folds. Where the backend cannot fit the empty set
  at all
  ([`fit_rf_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_rf_model.md)
  and
  [`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md)
  both refuse a zero-length `predictor_vars`), the probe is silent on
  the console: its per-fold failures go to the file trace only, rather
  than printing the same lines a genuinely failed run prints.

- New
  [`gwr_model_selection()`](https://elkronos.github.io/gis_modeling_toolkit/reference/gwr_model_selection.md):
  wraps
  [`GWmodel::gwr.model.selection()`](https://rdrr.io/pkg/GWmodel/man/gwr.model.selection.html)
  (Lu et al. 2014, <https://doi.org/10.1080/10095020.2014.917453>) and
  returns a ranked table instead of two loosely-coupled lists. It is the
  fast, in-sample counterpart to
  [`select_features_forward()`](https://elkronos.github.io/gis_modeling_toolkit/reference/select_features_forward.md);
  the same forward search scored by **AICc**, read from the documented
  `c(bandwidth, AIC, AICc, RSS)` layout of GWmodel’s `GWR.df`, which
  carries no column names; the result records whether the table arrived
  in that shape. Candidates must be numeric, and `dmat_max_n = Inf`
  means *always precompute* the distance matrix. Both limitations are
  documented rather than papered over: one bandwidth is shared by every
  candidate (which is what makes the criteria comparable), and the null
  model is never evaluated, so the result always names at least one
  predictor. When it disagrees with the blocked estimate, believe the
  blocked estimate. See
  [`?gwr_model_selection`](https://elkronos.github.io/gis_modeling_toolkit/reference/gwr_model_selection.md).

- New
  [`predict_surface()`](https://elkronos.github.io/gis_modeling_toolkit/reference/predict_surface.md):
  builds a regular grid over the training extent (or a grid you supply),
  joins covariates, predicts in chunks and returns `sf`. Supports
  `boundary` clipping, `cell_size` or approximate `n_cells`, and
  `se = TRUE` for a posterior-SD surface where the backend exposes
  draws.

- New [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
  for `spatial_fit`, with `type = "residuals"`, `"observed_predicted"`
  and `"variogram"` (the empirical residual variogram with the fitted
  model and effective range overlaid, so the fit can be judged rather
  than trusted). The variogram’s distance axis is labelled in the units
  of the CRS it was actually fitted in (metres of an auto-chosen zone
  for a lon/lat fit, not the caller’s degrees), it names the azimuth
  when a single direction is drawn, and a fit that did not converge says
  so in the caption. New
  [`plot_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_folds.md)
  maps a fold scheme, which is the fastest way to see whether spatial
  blocks separate the data or are smaller than the autocorrelation range
  and therefore leaking.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  gains `method = "leave_location_out"`, which keeps every observation
  from a location (named by the new `group_var`) in the same fold.
  Repeated measurements at one site were previously unrepresentable:
  random k-fold splits them across folds, so the model is scored partly
  on sites it trained on.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  gains `method = "nndm"`, implementing the distance-matching principle
  of Milà et al. (2022, <https://doi.org/10.1111/2041-210X.13851>), as
  in `CAST::nndm()`. Rather than choosing a `buffer` with nothing to
  justify it, the exclusion around each held-out point is sized so the
  training-to-test distance distribution reproduces the distances from
  your actual prediction locations (the new `prediction_points`) to the
  training data. The procedure follows the paper’s iterative exclusion
  removal for removal and is deterministic: no random numbers are drawn,
  so the caller’s RNG is untouched, and ties in the nearest-neighbour
  distance (every mutual-nearest-neighbour pair, all of a regular grid)
  are broken by the point’s position rather than by its row index, so
  identical data give identical folds whatever order the rows arrive in
  (`CAST` breaks them by row). `params$target_median`,
  `params$realised_median` and `params$max_ecdf_excess` record how close
  the match came, and `min_train` (default 0.5) and `phi` control it.
  Matching is as close as the training configuration permits; the
  achievable distances are discrete order statistics. When prediction
  locations sit no further from the training data than training points
  sit from each other, plain leave-one-out already reproduces the target
  and nothing is excluded; that is the correct outcome. A non-POINT
  `prediction_points` layer is reduced to points first, since
  point-to-polygon distances are zero for any cell containing a training
  point and would collapse the scheme towards plain LOO.

- [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  gains `deff = "variogram"`, computing a per-cell design effect from a
  fitted variogram rather than one pooled intra-class correlation. For
  `n` points in a cell with correlation matrix `R` the effective sample
  size of the mean is `n^2 / sum(R)`, so `deff = sum(R) / n`. This
  generalises the Kish option (a constant off-diagonal correlation
  recovers `1 + (n - 1) * rho` exactly) but lets correlation decay with
  distance, which is what having fitted a variogram is for. Pass the fit
  via the new `sac` argument, or it is estimated when `response_var` is
  supplied, and it is fitted to the **response**, not on OLS residuals,
  even when `predictor_vars` are listed: the `..se_resp_*` columns
  estimate the SE of the cell mean as an estimate of the response’s
  grand mean, so the correlation to correct for is the response’s own
  (measured grand-mean coverage 0.93 with the response variogram against
  0.51 with the residual one on a field with a smooth predictor). Pass a
  residual variogram through `sac` if that is the field you want. Large
  cells are subsampled at `deff_max_n` (default 500), with the
  correlation scaled back to the cell’s own size. A `sac_range` whose
  fit was *rejected* carries no usable correlation function, so both the
  supplied and the internally estimated path fall back to `deff = 1` and
  say so rather than saturating the correlation at every within-cell
  distance. One correlation function is fitted and applied to every
  numeric column, response and predictors alike, because a variogram is
  a property of the field rather than of a variable type.

- [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  supports intercept-only models (`predictor_vars = character(0)`): the
  response is explained by the intercept and the spatial GP alone, the
  natural null for asking how much of a surface is spatial structure
  rather than covariate effect.

- [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)
  checks the posterior length-scale against the smallest scale the
  chosen basis can resolve and logs a warning when more than 10% of the
  posterior mass falls below it, the adequacy diagnostic recommended by
  Riutort-Mayol et al. (2023,
  <https://doi.org/10.1007/s11222-022-10167-2>), and what makes the
  smaller default `gp_k` safe rather than merely cheaper. `$info` gains
  `gp_c`, `gp_n_basis`, `gp_ell_min` and `gp_lengthscale_bounds`, and
  [`print()`](https://rdrr.io/r/base/print.html) on a `bayesian_fit` and
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)’s
  `fold_metrics` report the total basis count alongside the
  per-dimension rank.

- [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  raises a condition when folds fail, matching
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md)
  and
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md);
  an all-failing `fit_fn` previously returned an all-`NA` `overall` and
  an empty `fold_metrics` with nothing at R condition level. The result
  records `n_folds_attempted` and `n_folds_succeeded`; compare them
  before trusting `overall`.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  records the CRS the folds were built in as `params$crs`
  (`"EPSG:32632"`, an input string, or a WKT). `block_size` and
  `sac_range` are lengths in *that* CRS, which is not necessarily the
  one the caller passed: geographic input is projected by
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  to a CRS chosen for the extent. Without the label the units of a
  recorded block size were not recoverable from the result.

- [`spatialkit_quiet()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit_quiet.md)
  is a new exported helper. Both
  [`logger::log_appender()`](https://daroczig.github.io/logger/reference/log_appender.html)
  and
  [`logger::log_threshold()`](https://daroczig.github.io/logger/reference/log_threshold.html)
  default to `index = 1`, which is the temp-file trace, so the two-line
  recipe in the README could not redirect or quieten the **console**
  echo (index 2); there was no documented way to silence the package.
  The README now says so too.

### Documentation

- [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  documents its three return shapes (a range, a rejected range, and no
  fit at all) and which attributes each carries.

- [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  documents that `k` is not always honoured: `buffered_loo` and `nndm`
  always return `k = n`, and `block_kfold` and `leave_location_out`
  lower it when the geometry or the grouping cannot support the request.
  Read `folds$k`.

- [`new_spatial_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/new_spatial_fit.md)
  documents the [`coef()`](https://rdrr.io/r/stats/coef.html) contract;
  [`summary.spatial_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summary.spatial_fit.md)
  and
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md)
  document that their metrics are in-sample for a `gwr_fit` and a
  `bayesian_fit` but out-of-bag for an `rf_fit`;
  [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md)
  documents that the projected CRS is not an unconditional guarantee,
  since
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md)
  passes a CRS-less dataset through unchanged when its coordinates do
  not look like lon/lat.

- The vignette and `inst/scripts/example_nc_demo.R` read fit quality
  from `fit$metrics$r_squared` and CV results from `cv$summary$rmse`.
  Neither field has ever existed. Because
  [`sprintf()`](https://rdrr.io/r/base/sprintf.html) returns
  `character(0)` when any argument has length zero, the reporting lines
  printed *nothing* rather than erroring, so the shipped vignette
  silently omitted every number it claimed to show. Both now use
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md)
  and `$overall`.

- The demo’s Voronoi tessellation was built from all 300 observations
  rather than from the 40 k-means seeds it computed one line earlier,
  one cell per observation, a nearest-neighbour interpolation rather
  than an aggregation, compared side by side against two ~50-cell grids.
  The seeds are now used.

- The vignette builds as
  [`rmarkdown::html_vignette`](https://pkgs.rstudio.com/rmarkdown/reference/html_vignette.html)
  rather than `html_document`, guards its `ggplot2` and `geometry` use,
  demonstrates
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  instead of reimplementing it with `group_by()`/`summarise()`, and adds
  a spatial cross-validation section contrasting `block_kfold` against
  `random_kfold` on the same data.

- The package-level help page
  ([`?spatialkit`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit-package.md))
  gains “The pipeline, in order” and “Where to start” sections, so
  [`help(package = "spatialkit")`](https://elkronos.github.io/gis_modeling_toolkit/reference)
  leads somewhere rather than presenting 40 exports in alphabetical
  order.

- Every exported function’s description now says *when to reach for it*
  rather than only what it does, and `@family` / `@seealso` links
  connect each step of the pipeline to the one before and after it:
  [`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md)
  to
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md),
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  to
  [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md),
  [`new_spatial_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/new_spatial_fit.md)
  to
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md),
  and the two seeding functions to each other.
  [`create_voronoi_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_voronoi_polygons.md)
  versus
  [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md),
  and
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md)
  versus
  [`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md),
  each say which to pick and why.

- [`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  documents that `boundary` is **required** for `method = "hex"` and
  `method = "square"` (the grid methods have no extent of their own) and
  optional for `"voronoi"` and `"triangles"`, which derive one from the
  points. The error existed; the requirement was not written down
  anywhere.

- [`create_grid_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons.md)
  documents that `target_cells`, `cellsize` and `n` are three ways of
  sizing one grid and that exactly one should be supplied, that
  `cellsize` is in the units of the working CRS, and that `cellsize`
  takes precedence over `n`.

- [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  documents the nine-cell resolution floor on the model-aware criteria,
  why it exists, and that the whole call falls back to the geometric
  ranking when no candidate clears it.

- [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md)
  documents that dropping every requested backend is an error
  (`"no viable models."`) rather than an empty comparison, and that the
  returned frame carries only the models that actually ran, so callers
  should check which names are present rather than assuming one row per
  request.

- [`new_spatial_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/new_spatial_fit.md)
  documents the two obligations on a custom backend: return an object
  built by the constructor, and define a `predict.<subclass>()` method,
  because
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md)
  scores folds through the
  [`predict()`](https://rdrr.io/r/stats/predict.html) generic, so
  without one every fold fails.

- **README.** A new “Your own data” section shows both entry points,
  [`st_read()`](https://r-spatial.github.io/sf/reference/st_read.html)
  for a spatial file and
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) +
  [`st_as_sf()`](https://r-spatial.github.io/sf/reference/st_as_sf.html)
  for a table of coordinates, using the `nc.shp` demo shapefile shipped
  with `sf` so it runs anywhere. The README previously manufactured
  every example inline with a hard-coded `crs = 32632` and never showed
  data entering the package at all. A companion “CRS: what the numbers
  are in” subsection states that block sizes, buffers, bandwidths,
  variogram ranges and `expand` distances are in the units of the
  working CRS; that geographic input is projected automatically to a CRS
  chosen for the extent; and how to pin one.

- **README.** New guidance where none existed: how to choose among the
  four tessellation methods, how `k` and `block_size` trade off against
  the autocorrelation range, what to do when
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  returns `NA`, how to read a design effect, which model backend to
  reach for (with the recorded cost of each), and a “Troubleshooting”
  section covering the errors a new user actually hits first. A worked
  hex-grid example replaces the previous picture-only coverage of the
  grid methods.

- **README.** Three corrections. The
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  example showed a rejected range printing its attributes, which
  [`print.sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md)
  has not done since the attribute dump was removed; it now shows the
  bare `NA` and reads the attributes explicitly. The
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  passage claimed the residual-autocorrelation criterion was doing work
  at cell counts where it is arithmetically degenerate. The test-suite
  paragraph said “exactly one” test guards on `brms`; six do, five of
  them additionally gated behind `SPATIALKIT_TEST_BRMS` so they never
  run in the matrix.

- **`inst/scripts/example_nc_demo.R`** said EPSG:2264 was projected “so
  distances are metric”. Its unit is the US survey foot, which is what
  the script’s own “Autocorrelation range: %.0f ft” line reports. The
  comment now says planar, and names the unit every distance, bandwidth
  and block size in the script is in.

- **Vignette.** `print(rf_fit)` and `summary(rf_fit)` report the same
  OOB RMSE but different R² (0.4733 against 0.4715). The vignette now
  explains why:
  [`print.rf_fit()`](https://elkronos.github.io/gis_modeling_toolkit/reference/print.spatial_fit.md)
  echoes `ranger`’s `r.squared` (`1 - MSE/var(y)`, unbiased n − 1
  variance) while [`summary()`](https://rdrr.io/r/base/summary.html)
  recomputes `1 - SS_res/SS_tot` from the same out-of-bag predictions
  with an n denominator, so the unexplained fractions differ by exactly
  n/(n − 1).

- Every exported function has runnable examples: the eleven that shipped
  without any
  ([`clear_fitted_cache()`](https://elkronos.github.io/gis_modeling_toolkit/reference/clear_fitted_cache.md),
  [`clear_grid_cache()`](https://elkronos.github.io/gis_modeling_toolkit/reference/clear_grid_cache.md),
  [`clip_target_for()`](https://elkronos.github.io/gis_modeling_toolkit/reference/clip_target_for.md),
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md),
  [`create_grid_polygons_cached()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons_cached.md),
  [`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md),
  [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md),
  [`harmonize_crs()`](https://elkronos.github.io/gis_modeling_toolkit/reference/harmonize_crs.md),
  [`model_metrics()`](https://elkronos.github.io/gis_modeling_toolkit/reference/model_metrics.md),
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md)
  and
  [`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md))
  gained one, and the two `\dontrun{}` blocks say why they cannot be run
  (a Stan toolchain and minutes of MCMC).

- [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md)’s
  default null is described correctly: `null = "auto"` uses the Cliff &
  Ord *regression-residual* moments whenever the residuals are OLS
  residuals on the rebuilt design, and the randomisation null otherwise;
  the README said “the randomisation variance” without qualification.
  The type-I error of a random forest’s residual test is attributed to
  what the package actually feeds it (out-of-bag residuals, which are
  honest out-of-sample errors with their own spatial structure) not to
  “shrunk in-sample residuals”.
  [`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)
  gives the real reason for its nine-cell floor (the standardised
  deviate is 0/0 there, so the criterion carries no information) rather
  than an argument from `|I|` that its own details section had just
  called wrong.
  [`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)
  notes that the “use the naive SE for the cell’s own mean” advice is
  calibrated under uniform within-cell sampling. `cv_gwr(bandwidth = )`
  states its units and semantics like its siblings. `quiet` is
  documented as “suppress this function’s progress messages” everywhere,
  with a pointer to
  [`spatialkit_quiet()`](https://elkronos.github.io/gis_modeling_toolkit/reference/spatialkit_quiet.md)
  for the console log echo it does not touch.

- README: the square-grid call returns 36 cells, not 32; the
  installation section no longer promises a specific version from CRAN;
  the resolution figure and the quick-start output are regenerated for
  the elbow-first ordering (`4 3 5`, `k = 4`).

- The DESCRIPTION now cites the methods it implements (Lu et al. (2014)
  for `GWmodel`, Riutort-Mayol et al. (2023) for the Hilbert space
  Gaussian process, Strobl et al. (2007) for the permutation importance,
  Mila et al. (2022) for NNDM folds and Meyer and Pebesma (2021) for the
  area of applicability), each with its DOI, and quotes only software
  names. The Riutort-Mayol reference on
  [`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md)’s
  help page gives the article number (33, 17) rather than “33, 1”.

- No example is wrapped in `\donttest{}` any more: the fifteen that were
  (every fit, cross-validation, comparison, plotting and surface example
  that needs a Suggests package) run unconditionally behind their
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) guards,
  the slowest in under 2 s. The two Stan examples
  ([`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md),
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md))
  keep `\dontrun{}` because they need a C++ toolchain and minutes of
  MCMC, and say so in a leading comment.

## spatialkit 1.0.0

CRAN release: 2026-08-07

First CRAN release, published 2026-08-07.

- CRS management:
  [`ensure_projected()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_projected.md),
  [`harmonize_crs()`](https://elkronos.github.io/gis_modeling_toolkit/reference/harmonize_crs.md),
  [`coerce_to_points()`](https://elkronos.github.io/gis_modeling_toolkit/reference/coerce_to_points.md),
  [`prep_model_data()`](https://elkronos.github.io/gis_modeling_toolkit/reference/prep_model_data.md).
- Voronoi, hexagonal, square and Delaunay tessellation
  ([`build_tessellation()`](https://elkronos.github.io/gis_modeling_toolkit/reference/build_tessellation.md)
  and the `create_*_polygons()` functions), with boundary clipping,
  stable reproducible cell IDs
  ([`ensure_stable_poly_id()`](https://elkronos.github.io/gis_modeling_toolkit/reference/ensure_stable_poly_id.md))
  and a memoised grid builder
  ([`create_grid_polygons_cached()`](https://elkronos.github.io/gis_modeling_toolkit/reference/create_grid_polygons_cached.md)).
- Seeding
  ([`get_voronoi_seeds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/get_voronoi_seeds.md),
  [`voronoi_seeds_kmeans()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_kmeans.md),
  [`voronoi_seeds_random()`](https://elkronos.github.io/gis_modeling_toolkit/reference/voronoi_seeds_random.md))
  and resolution selection
  ([`determine_optimal_levels()`](https://elkronos.github.io/gis_modeling_toolkit/reference/determine_optimal_levels.md)).
- Feature-to-polygon assignment
  ([`assign_features_to_polygons()`](https://elkronos.github.io/gis_modeling_toolkit/reference/assign_features_to_polygons.md))
  and cell-level aggregation with design-effect-corrected standard
  errors
  ([`summarize_by_cell()`](https://elkronos.github.io/gis_modeling_toolkit/reference/summarize_by_cell.md)).
- GWR
  ([`fit_gwr_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_gwr_model.md))
  and Bayesian spatial Gaussian process
  ([`fit_bayesian_spatial_model()`](https://elkronos.github.io/gis_modeling_toolkit/reference/fit_bayesian_spatial_model.md))
  backends behind a common `spatial_fit` S3 class.
- Spatial cross-validation:
  [`make_folds()`](https://elkronos.github.io/gis_modeling_toolkit/reference/make_folds.md)
  with `random_kfold`, `block_kfold` and `buffered_loo`;
  [`estimate_sac_range()`](https://elkronos.github.io/gis_modeling_toolkit/reference/estimate_sac_range.md);
  [`cv_gwr()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_gwr.md),
  [`cv_bayes()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_bayes.md)
  and
  [`cv_spatial()`](https://elkronos.github.io/gis_modeling_toolkit/reference/cv_spatial.md).
- Model comparison and diagnostics:
  [`compare_models()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models.md),
  [`compare_models_cv()`](https://elkronos.github.io/gis_modeling_toolkit/reference/compare_models_cv.md),
  [`evaluate_insample()`](https://elkronos.github.io/gis_modeling_toolkit/reference/evaluate_insample.md),
  [`residual_morans_i()`](https://elkronos.github.io/gis_modeling_toolkit/reference/residual_morans_i.md).
- Tessellation mapping
  ([`plot_tessellation_map()`](https://elkronos.github.io/gis_modeling_toolkit/reference/plot_tessellation_map.md))
  and scoped logging.
