# Tests for the shared headline procedure (R/production.R). No Stan model is
# needed for the paths tested here, so placeholders stand in for the models.

hier <- structure(list(), class = "hier"); shared <- structure(list(), class = "shared")

test_that("the plan picks the model by family", {
  ds <- datasets_MVD
  p <- production_fit_plan("lognormal", ds, hier, shared)
  expect_null(p$skip)
  expect_identical(p$stan_model, hier)
  expect_false(p$shared_phi)
  expect_identical(production_fit_plan("weibull", ds, hier, shared)$stan_model, hier)
  expect_error(production_fit_plan("normal", ds, hier, shared))
})

test_that("gamma is planned on the shared model with no data-based gate", {
  # Dengue has a large implied shape. No model is compiled, so this also
  # shows the plan runs no optimiser for gamma.
  p <- production_fit_plan("gamma", datasets_Dengue, hier, shared)
  expect_null(p$skip)
  expect_identical(p$stan_model, shared)
  expect_true(p$shared_phi)
  tight <- list(d1 = list(median = 10, Q1 = 9.2, Q3 = 10.8, n = 50),
                d2 = list(median = 12, Q1 = 11.1, Q3 = 12.9, n = 60))
  expect_false(gamma_type2_reliable(tight, verbose = FALSE))
  expect_null(production_fit_plan("gamma", tight, hier, shared)$skip)
})

test_that("a forced skip and the generalised gamma gate are reported by name", {
  p <- production_fit_plan("gamma", datasets_MVD, hier, shared, force_skip = TRUE)
  expect_identical(p$skip, "force_skip")
  expect_identical(p$stan_model, shared)
  expect_false(should_attempt_gg(datasets_MVD, verbose = FALSE))
  expect_identical(production_fit_plan("gengamma", datasets_MVD, hier, shared)$skip,
                   "identifiability_heuristic")
  expect_null(production_fit_plan("gengamma", datasets_MVD, hier, shared, gg_gate = FALSE)$skip)
})

test_that("the filter keeps the datasets every family keeps and reuses cached checks", {
  ds <- datasets_SARS
  kept <- list(lognormal = ds[-1], weibull = ds[-2], burr = ds)
  asked <- character(0)
  f <- production_filter(ds, hier, families = c("lognormal", "weibull", "burr"),
                         cached = function(d) { asked <<- c(asked, d); list(datasets = kept[[d]]) },
                         on_checked = function(...) stop("nothing new should be checked"),
                         verbose = FALSE)
  expect_identical(asked, c("lognormal", "weibull", "burr"))
  expect_named(f$datasets, names(ds)[-(1:2)])
  expect_identical(f$by_family$weibull$datasets, kept$weibull)
  expect_length(f$failed, 0)
  expect_identical(f$datasets, .common_filtered_datasets(ds, kept))
})

test_that("new checks are passed to on_checked and its result is kept", {
  ds <- datasets_MVD
  testthat::local_mocked_bindings(pre_inference_checks = function(datasets, ...) list(datasets = datasets[1]))
  seen <- NULL
  f <- production_filter(ds, hier, families = "lognormal", verbose = FALSE,
                         on_checked = function(d, checks) { seen <<- d; c(checks, list(tag = "saved")) })
  expect_identical(seen, "lognormal")
  expect_identical(f$by_family$lognormal$checks$tag, "saved")
  expect_named(f$datasets, names(ds)[1])
})

test_that("a family whose checks fail leaves no common list", {
  ds <- datasets_MVD
  testthat::local_mocked_bindings(pre_inference_checks = function(...) stop("no model"))
  f <- production_filter(ds, hier, families = "lognormal", verbose = FALSE)
  expect_identical(f$failed, "lognormal")
  expect_null(f$datasets)
  expect_null(f$by_family$lognormal$datasets)
})

test_that("seeded draws are reproducible and leave the random stream alone", {
  set.seed(5); a <- stats::runif(1)
  set.seed(5); x <- .with_seed(9, stats::rnorm(3)); b <- stats::runif(1)
  expect_identical(a, b)
  expect_identical(x, .with_seed(9, stats::rnorm(3)))
  expect_false(identical(x, .with_seed(10, stats::rnorm(3))))
})
