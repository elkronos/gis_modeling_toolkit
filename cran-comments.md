# cran-comments

## What this submission is

This is an update from 3.0.0 to 3.1.0. It adds spatial generalised additive
models through 'mgcv' (`fit_gam_model()`, `cv_gam()`), `model_outcomes()`, which
fits and cross-validates many outcomes in one call, and the fixes from three
reviews of the whole package. It now requires sf 1.0-18 or later. NEWS.md lists
the fixes that change results under "Results that change".

## Test environments

* Ubuntu 24.04, R 4.6.2, `R CMD check --as-cran --no-manual`: 0 errors, 1
  warning, 1 note. The warning is that the machine has no `en_US.UTF-8` locale.
  The note is `cmdstanr` (see below) and URLs its network does not allow. The
  tests take 54 seconds.
* win-builder, R-devel and R release: <FILL IN>
* GitHub Actions `check-macos.yaml` (macOS 26.7.3, aarch64, R 4.6.2): 0 errors,
  0 warnings, 0 notes; 80,622 expectations pass, none fails. Run on commit
  3eef22a, from which the submitted package differs only in its version number
  and the heading of NEWS.md.
* GitHub Actions `R-CMD-check.yaml`, on commit 457d511, whose package files are
  those submitted: windows-latest R 4.6.2; ubuntu-latest R-devel (2026-12-27
  r91164), R 4.6.2 and R 4.5.3; and ubuntu-latest R 4.6.2 with the optional
  backends but `brms`, `cmdstanr`, `loo` and `patchwork`. 0 errors, 0 warnings,
  0 notes on each.
* GitHub Actions `check-brms.yaml`, run by hand on commit 662d7ff, whose package
  files are those submitted (Ubuntu 26.04.1, R 4.6.2): 0 errors, 0 warnings, 0
  notes; 84,523 expectations pass, none fails. It fits the Stan models, which
  no other job does.

## R CMD check results

0 errors | 0 warnings | 0 notes on GitHub Actions. The local check has 1 warning
and 1 note, both from that machine (see above). win-builder: <FILL IN>

**Two check messages recur and are not the package.**

* *"checking CRAN incoming feasibility": possibly misspelled words in
  DESCRIPTION.* Linnenbrink, Mayol, Milà, Pebesma, Riutort and Strobl are
  surnames of the authors of the references cited in the Description, with
  Riutort-Mayol split on its hyphen; "et" and "al" come from "et al.", and
  "lon" from "lon/lat". Delaunay and Voronoi appear under some aspell
  configurations. All seven DOIs were resolved against Crossref for this release
  and match their citations. `inst/WORDLIST` affects the `spelling` package and
  leaves the aspell run inside `R CMD check` as it is.
* *"Package suggested but not available for checking: 'cmdstanr'"*, on any
  machine that does not have `cmdstanr` installed, whether or not it can reach
  <https://stan-dev.r-universe.dev>. R 4.6.1 reports this as INFO rather than a
  NOTE. Where the repository is reachable the incoming check also reports
  `cmdstanr   yes`. See the standing note below.

## Check results of the current release

3.0.0 shows an ERROR on r-devel-linux-x86_64-fedora-clang and fedora-gcc and is
OK on the other 11 flavors. The example of `plot.resolution_profile()` fails and
the vignettes reach the 30-minute limit.

The cause is OpenBLAS built with OpenMP: a large product or factorisation never
returns when `OMP_THREAD_LIMIT` is below the number of threads OpenBLAS asks
for. `chol()` of a 400 x 400 matrix in plain R is enough, and gives the warning
in the fedora-clang log, "Cannot form a team with 48 threads, using 2 instead".
With that setting the package as it was before the fix hangs in the same example.

3.1.0 lowers the number of OpenMP threads to that limit when it is loaded,
through `RhpcBLASctl` (new in Suggests, used conditionally). Where it is not
installed, the examples and vignettes that would hang are left out. With the
limit set and such an OpenBLAS, `R CMD check --as-cran` passes both with and
without `RhpcBLASctl`. I could not run it on the Fedora machines themselves.

## Reverse dependencies

spatialkit has no reverse dependencies on CRAN
(`tools::package_dependencies("spatialkit", reverse = TRUE, which = "all")`, 29
December 2026).

## Standing notes

* Test time. Under CRAN settings the tests run the 59 of 367 test files listed
  in `tests/cran-tests.txt`, which together call every exported function. Every
  CI job but ubuntu release sets `NOT_CRAN=true` and runs all 367.

* `cmdstanr` (Suggests) is not on CRAN; it is available from the repository
  declared in `Additional_repositories` (https://stan-dev.r-universe.dev). It is
  an optional backend for `brms`, used only conditionally via
  `requireNamespace()`; the `rstan` backend that ships with `brms` is used
  otherwise.

* The optional model backends (`brms`, `ranger`), the `sp` classes that
  `fit_gwr_model()` needs and other heavy dependencies live in Suggests and are
  used strictly conditionally. `GWmodel` is also in Suggests, but no package
  code calls it: the GWR is implemented here, the tests compare against
  `GWmodel` when it is installed, and the help and messages name its functions.
  All package code, examples, tests **and the nine vignettes** guard their use
  with `requireNamespace()` and skip or degrade gracefully when the package is
  absent. Each vignette resolves the optional packages it uses in its setup
  chunk and gates the relevant chunks on the result. Where every chunk depends
  on a package (`ggplot2` in the North Carolina demo; `gstat` and `ggplot2` in
  the resolution and spatial cross-validation vignettes; `ranger`, `sp`, `gstat`
  and `ggplot2` in the models vignette), the gate is global, so on a machine
  without it the vignette builds as code without output rather than failing
  `R CMD build`. The `R-CMD-check.yaml` matrix builds the vignettes with the
  hard dependencies plus `ggplot2` and `gstat` (and what `gstat` pulls in), so
  the chunks gated on `ranger`, `geometry` or `patchwork` are skipped there, and
  so is the whole models vignette, which needs `ranger`; the pkgdown workflow
  builds them with every package they gate on.

* Exactly four examples are wrapped in `\dontrun{}`:
  `fit_bayesian_spatial_model()`, `cv_bayes()`, `plot_calibration()`, whose
  example has to run `cv_bayes()` to have something to plot, and
  `clear_fitted_cache()`, whose example has to fit a model to have a cache to
  clear. These are the "missing additional software" case the CRAN cookbook
  gives for `\dontrun{}`: all four compile a Stan model, which needs a working
  C++ toolchain (or a CmdStan build) that neither this package nor `brms` can
  supply, and then run minutes of MCMC. Each block opens with a comment saying
  so, and `brms` itself wraps its own fitting examples the same way.

  `\donttest{}` would put a Stan compilation on CRAN's machines, because
  `--run-donttest` is exercised on several CRAN platforms: minutes of C++ per
  example, on shared infrastructure. If the preference is nonetheless for
  `\donttest{}`, say so and it will be changed.

  No other example uses either tag. Every other example runs unconditionally,
  behind a `requireNamespace()` guard where it needs a Suggests package. The
  longest takes about 1 s on macOS (`--timings`).

* Logging writes INFO+ to a session `tempdir()` file and WARN+ to the console
  (see `.onLoad` in `R/zzz.R`), all within a package-specific `logger` namespace
  so the user's global `logger` configuration is never modified. Logging writes
  nothing outside `tempdir()`. The demo script `inst/scripts/example_nc_demo.R`
  writes its PNGs to `tempdir()` unless `SPATIALKIT_DEMO_OUTPUT` names somewhere
  else. The numbered tour scripts draw to the active graphics device, which in a
  non-interactive session is `Rplots.pdf` in the working directory, unless
  `SPATIALKIT_TOUR_OUTPUT` names a folder for their PNGs. Script 07 writes its
  surface files to that folder or to `tempdir()`.

* RNG state is saved and restored around seeded operations via an internal
  `.with_seed()` helper: the per-fold streams used by the parallel
  cross-validation path, the k-means seeding functions, the NNDM and subsampled
  paths. No function body calls `set.seed()` with a literal, and most seeds are
  arguments the caller can change or set to `NULL`. There are two exceptions.
  `fit_bayesian_spatial_model(seed = )` must be a number, because `brms::brm()`
  refuses `NULL`. `gp_lengthscale_bounds()`, which
  `fit_bayesian_spatial_model()` calls, and
  `summarize_by_cell(deff = "variogram")` subsample large inputs under an
  internal seed of 42 that has no argument, and `.with_seed()` restores the
  caller's stream afterwards. `fit_gwr_model()`'s local-collinearity spot-check,
  which used to draw its sample under a constant seed, now draws no random
  numbers at all. Where `seed` is `NULL`, nothing is seeded and nothing is
  restored: unseeded functions advance the caller's stream the way any other
  unseeded R function does, rather than re-initialising it.

* Core use is bounded. No function defaults to `parallel::detectCores()`:
  `fit_bayesian_spatial_model(cores = )` and `fit_rf_model(num_threads = )`
  default to `getOption("mc.cores", 1L)`, `predict()` on a random forest passes
  the same, `cv_*(parallel = TRUE)` is capped by that option and by the machine,
  and every forked worker count is capped at two when `_R_CHECK_LIMIT_CORES_` is
  set. That cap does not apply to `cores` or `num_threads`, which take the
  caller's value or `mc.cores`. `cv_rf(parallel = )` runs each forked fold's
  forest on one thread unless the caller passes `num_threads`.
  `cv_bayes(parallel = )` does not reduce the sampler's cores, so with
  `options(mc.cores = 4)` and `parallel = 2` each of the two workers uses four
  cores. With `mc.cores` unset, each uses one.
