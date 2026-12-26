# Tests for predictions at given covariate values. `sims` mimics the output of
# rstan::extract() for a hierarchical fit.

make_sims <- function(D, n_loc = 1, n_disp = 1, n = 6) {
  set.seed(1)
  s <- list(mu0 = rnorm(n, 1.8, 0.1), tau = runif(n, 0.2, 0.4), log_phi0 = rnorm(n, -1, 0.1),
            omega = runif(n, 0.1, 0.3), kappa = rep(1, n),
            loc_d_raw = matrix(rnorm(n * D), n), log_phi_d_raw = matrix(rnorm(n * D), n),
            beta_loc = matrix(rnorm(n * n_loc, 0.5, 0.1), n, n_loc),
            gamma_disp = matrix(rnorm(n * n_disp, 0.3, 0.1), n, n_disp))
  s$phi0 <- exp(s$log_phi0)
  X <- rep(0:1, length.out = D)
  s$loc_d <- s$mu0 + s$tau * s$loc_d_raw
  s$phi_d <- exp(s$log_phi0 + s$omega * s$log_phi_d_raw)
  if (n_loc  == 1) s$loc_d <- s$loc_d + s$beta_loc[, 1] %o% X
  if (n_disp == 1) s$phi_d <- s$phi_d * exp(s$gamma_disp[, 1] %o% X)
  s
}
params <- function(s, x, ..., idx = 2, L = 50) {
  set.seed(9)
  .new_study_params(s, idx, L, .check_x_new(s, x, ...))
}

test_that("covariates shift location and scale dispersion on the same draws", {
  for (D in c(4, 8)) {
    s <- make_sims(D)
    p0 <- params(s, 0); p1 <- params(s, 1)
    expect_equal(p1$loc - p0$loc, rep(s$beta_loc[2, 1], 50))
    expect_equal(p1$phi / p0$phi, rep(exp(s$gamma_disp[2, 1]), 50))
  }
})

test_that("with few studies the fitted covariate effects are removed first", {
  s <- make_sims(4)
  p0 <- params(s, 0)
  expect_equal(p0$loc[1], mean(s$loc_d[2, ] - s$beta_loc[2, 1] * c(0, 1, 0, 1)))
  expect_equal(p0$phi[1], mean(s$phi_d[2, ] / exp(s$gamma_disp[2, 1] * c(0, 1, 0, 1))))
})

test_that("x_new_disp can differ from x_new", {
  s <- make_sims(8)
  p <- params(s, 1, x_new_disp = 0)
  expect_equal(p$loc, params(s, 1)$loc)
  expect_equal(p$phi, params(s, 0)$phi)
})

test_that("models with a covariate on one parameter only accept x_new", {
  loc_only <- make_sims(8, n_disp = 0)
  expect_equal(params(loc_only, 1)$phi, params(loc_only, 0)$phi)
  disp_only <- make_sims(8, n_loc = 0)
  expect_equal(params(disp_only, 1)$loc, params(disp_only, 0)$loc)
  expect_false(isTRUE(all.equal(params(disp_only, 1)$phi, params(disp_only, 0)$phi)))
})

test_that("x_new is checked against the model", {
  none <- make_sims(8, n_loc = 0, n_disp = 0)
  expect_length(.check_x_new(none, 0)$loc, 0)
  expect_error(.check_x_new(none, 1), "no matching covariate")
  expect_error(.check_x_new(make_sims(8, n_disp = 0), 1, x_new_disp = 1), "no matching covariate")
  expect_error(.check_x_new(make_sims(8, n_loc = 2), c(1, 0, 1)), "length 1 or 2")
  expect_error(.check_x_new(make_sims(8), NA_real_), "missing values")
})

test_that("reported median and P95 match the closed form for a new study", {
  n <- 400
  s <- list(mu0 = rep(1.8, n), tau = rep(0.45, n), phi0 = rep(0.4, n), log_phi0 = rep(log(0.4), n),
            omega = rep(0, n), kappa = rep(1, n), loc_d_raw = matrix(0, n, 8),
            log_phi_d_raw = matrix(0, n, 8), loc_d = matrix(1.8, n, 8), phi_d = matrix(0.4, n, 8))
  local_mocked_bindings(extract = function(...) s, .package = "rstan")
  set.seed(1)
  p <- .predictive_draws(NULL, "lognormal", n_draws = n)
  expect_equal(median(p$median), exp(1.8), tolerance = 0.02)
  expect_equal(median(p$q95), qlnorm(0.95, 1.8, sqrt(0.45^2 + 0.4^2)), tolerance = 0.02)
})

test_that("the prediction target is explicit and independent of the number of datasets", {
  x0 <- list(loc = numeric(0), disp = numeric(0))
  for (D in c(3, 8)) {
    s <- make_sims(D, n_loc = 0, n_disp = 0)
    s$beta_loc <- s$gamma_disp <- NULL
    ref <- .new_study_params(s, 2, 20, x0, "reference")
    expect_equal(ref$loc, rep(s$mu0[2], 20))
    expect_equal(ref$phi, rep(s$phi0[2], 20))
    obs <- .new_study_params(s, 2, 20, x0, "observed")
    expect_equal(obs$loc, rep(mean(s$loc_d[2, ]), 20))
    expect_equal(obs$phi, rep(mean(s$phi_d[2, ]), 20))
    new <- .new_study_params(s, 2, 20, x0, "new_study")
    expect_gt(stats::sd(new$loc), 0)
    expect_gt(stats::sd(new$phi), 0)
  }
  expect_equal(.resolve_target("auto", 4), "observed")
  expect_equal(.resolve_target("auto", 5), "new_study")
  expect_equal(.resolve_target("reference", 2), "reference")
})

test_that("reference and new-study P95 match the closed forms at any number of datasets", {
  n <- 400
  s <- list(mu0 = rep(1.8, n), tau = rep(0.45, n), phi0 = rep(0.4, n), log_phi0 = rep(log(0.4), n),
            omega = rep(0, n), kappa = rep(1, n), loc_d_raw = matrix(0, n, 3),
            log_phi_d_raw = matrix(0, n, 3), loc_d = matrix(1.8, n, 3), phi_d = matrix(0.4, n, 3))
  local_mocked_bindings(extract = function(...) s, .package = "rstan")
  set.seed(1)
  expect_equal(median(.predictive_draws(NULL, "lognormal", n_draws = n, target = "reference")$q95),
               qlnorm(0.95, 1.8, 0.4), tolerance = 0.01)
  expect_equal(median(.predictive_draws(NULL, "lognormal", n_draws = n, target = "new_study")$q95),
               qlnorm(0.95, 1.8, sqrt(0.45^2 + 0.4^2)), tolerance = 0.02)
  expect_error(compute_predictive_cdf(NULL, "lognormal", target = "population"), "should be one of")
})
