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

test_that("a forced skip is reported by name and the generalised gamma gate is recorded, not applied", {
  p <- production_fit_plan("gamma", datasets_MVD, hier, shared, force_skip = TRUE)
  expect_identical(p$skip, "force_skip")
  expect_identical(p$stan_model, shared)
  expect_false(should_attempt_gg(datasets_MVD, verbose = FALSE))
  gg <- production_fit_plan("gengamma", datasets_MVD, hier, shared)
  expect_null(gg$skip)
  expect_identical(gg$stan_model, hier)
  expect_false(gg$gg_gate)
  expect_true(is.na(production_fit_plan("lognormal", datasets_MVD, hier, shared)$gg_gate))
  expect_true(is.na(p$gg_gate))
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

test_that("chains that disagree on a study's dispersion are found against the best chain", {
  lp <- c(-650, -627, -648, -649)
  phi <- rbind(c(2.1, 0.55, 3.0), c(2.0, 2.9, 3.1), c(2.2, 0.56, 3.2), c(1.9, 2.8, 0.6))
  off <- .chains_off_means(lp, phi)
  expect_equal(off$best, 2L)
  expect_equal(off$chains, c(1L, 3L, 4L))
  expect_equal(off$studies, 2:3)
  expect_length(.chains_off_means(lp, phi, factor = 10)$chains, 0L)
  expect_length(.chains_off_means(lp, phi * c(1, 1.5, 1, 0.7))$chains, 3L)
  expect_length(.chains_off_means(c(-1, -2), rbind(c(2, 3), c(2.5, 2.2)))$chains, 0L)
})
