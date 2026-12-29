# OpenBLAS built with OpenMP never returns from a large matrix operation when
# OMP_THREAD_LIMIT is below the number of threads it asks for.  Loading the
# package lowers the number of threads to the limit.

.no_limit <- c(OMP_THREAD_LIMIT = NA, KMP_DEVICE_THREAD_LIMIT = NA,
               KMP_ALL_THREADS = NA, OMP_NUM_THREADS = NA)

test_that("the limit is the lowest one set, and unusable values are none", {
  skip_if_not_installed("withr")
  withr::local_envvar(.no_limit)
  expect_identical(spatialkit:::.omp_thread_limit(), NA_integer_)
  withr::local_envvar(OMP_THREAD_LIMIT = "4")
  expect_identical(spatialkit:::.omp_thread_limit(), 4L)
  withr::local_envvar(KMP_ALL_THREADS = "2")
  expect_identical(spatialkit:::.omp_thread_limit(), 2L)
  withr::local_envvar(KMP_ALL_THREADS = NA)
  for (bad in c("", "none", "0", "-1", "NaN", "Inf")) {
    withr::local_envvar(OMP_THREAD_LIMIT = bad)
    expect_identical(spatialkit:::.omp_thread_limit(), NA_integer_)
  }
  withr::local_envvar(OMP_THREAD_LIMIT = "99999999999")
  expect_identical(spatialkit:::.omp_thread_limit(), .Machine$integer.max)
})

test_that("threads are lowered to the limit, never raised, and left alone without one", {
  skip_if_not_installed("RhpcBLASctl")
  old <- RhpcBLASctl::omp_get_max_threads()
  skip_if(is.na(old), "no OpenMP")
  on.exit(RhpcBLASctl::omp_set_num_threads(old), add = TRUE)
  RhpcBLASctl::omp_set_num_threads(3L)
  expect_false(spatialkit:::.omp_cap_threads(NA_integer_))
  expect_false(spatialkit:::.omp_cap_threads(8L))
  expect_identical(as.integer(RhpcBLASctl::omp_get_max_threads()), 3L)
  expect_true(spatialkit:::.omp_cap_threads(2L))
  expect_identical(as.integer(RhpcBLASctl::omp_get_max_threads()), 2L)
})

test_that("without RhpcBLASctl nothing fails, and a note says what to do", {
  skip_if_not_installed("withr")
  withr::local_envvar(.no_limit)
  withr::local_envvar(OMP_NUM_THREADS = "8,2")
  local_mocked_bindings(.has_blasctl = function() FALSE, .package = "spatialkit")
  expect_false(spatialkit:::.omp_cap_threads(2L))
  note <- spatialkit:::.omp_hang_note(2L, "/usr/lib/libopenblas.so.0")
  expect_match(note, "RhpcBLASctl", fixed = TRUE)
  expect_match(note, "OMP_NUM_THREADS=2", fixed = TRUE)
  # No limit, a limit that is high enough, or another BLAS: nothing to say.
  expect_null(spatialkit:::.omp_hang_note(NA_integer_, "libopenblas.so"))
  expect_null(spatialkit:::.omp_hang_note(8L, "libopenblas.so"))
  expect_null(spatialkit:::.omp_hang_note(2L, "/usr/lib/R/lib/libRblas.so"))
})

test_that("nothing is said where RhpcBLASctl can prevent the hang", {
  local_mocked_bindings(.has_blasctl = function() TRUE, .package = "spatialkit")
  expect_null(spatialkit:::.omp_hang_note(1L, "libopenblas.so"))
})
