# Tests for the study-level covariate fields passed to Stan.

ds <- list(d1 = list(median = 7, min = 3, max = 14, n = 20),
           d2 = list(median = 9, Q1 = 5, Q3 = 12, n = 30),
           d3 = list(freq_value = 4:6, freq_count = c(2, 5, 3)))
prep <- function(...) suppressWarnings(prepare_stan_data_from_datasets(ds, ...))
cov_fields <- c("n_cov_loc", "X_loc", "beta_loc_sd", "n_cov_disp", "X_disp", "gamma_disp_sd")

test_that("covariates are off by default for every family", {
  for (k in 1:5) {
    sd <- prep(dist_type = k)
    expect_equal(c(sd$n_cov_loc, sd$n_cov_disp), c(0, 0))
    expect_equal(dim(sd$X_loc), c(3L, 0L))
    expect_equal(dim(sd$X_disp), c(3L, 0L))
  }
})

test_that("vectors and matrices become one column per covariate", {
  sd <- prep(loc_covariates = c(1, 1, 0), disp_covariates = cbind(a = c(1, 1, 0), b = 1:3))
  expect_equal(sd$X_loc, matrix(c(1, 1, 0)))
  expect_equal(sd$n_cov_loc, 1L)
  expect_equal(dim(sd$X_disp), c(3L, 2L))
  expect_equal(prep(loc_covariates = c(TRUE, TRUE, FALSE))$X_loc, sd$X_loc)
})

test_that("invalid covariates are rejected", {
  expect_error(prep(loc_covariates = c(1, 0)), "one row per dataset")
  expect_error(prep(loc_covariates = c(1, NA, 0)), "missing values")
  expect_error(prep(loc_covariates = c("S", "S", "I")), "numeric")
  expect_error(prep(dist_type = 2, disp_covariates = c(1, 1, 0)), "gamma")
  expect_equal(prep(dist_type = 2, loc_covariates = c(1, 1, 0))$n_cov_loc, 1L)
})

test_that("named covariates must follow the dataset order", {
  x <- c(d1 = 1, d2 = 1, d3 = 0)
  expect_equal(prep(loc_covariates = x)$X_loc, matrix(c(1, 1, 0)))
  expect_error(prep(loc_covariates = x[3:1]), "same order")
  expect_error(prep(disp_covariates = cbind(x[3:1])), "same order")
})

test_that("shared-phi models refuse dispersion covariates", {
  # the class is looked up in rstan, which the installed package does not attach
  shared <- methods::new(methods::getClass("stanmodel", where = asNamespace("rstan")),
                         model_code = "vector[n_cov_loc] beta_loc;")
  sd <- prep(dist_type = 4, disp_covariates = c(1, 1, 0))
  expect_error(fit_with_escalation(sd, shared, verbose = FALSE), "dispersion covariates")
})

test_that("covariate prior SDs can be overridden", {
  sd <- prep(custom_priors = list(beta_loc_sd = 0.25))
  expect_equal(c(sd$beta_loc_sd, sd$gamma_disp_sd), c(0.25, 0.5))
})

test_that("ensure_covariate_fields() upgrades old data and keeps existing values", {
  full <- prep(loc_covariates = c(1, 1, 0))
  old  <- full[setdiff(names(full), cov_fields)]
  expect_equal(ensure_covariate_fields(old)[cov_fields], prep()[cov_fields],
               ignore_attr = TRUE)
  expect_identical(ensure_covariate_fields(full), full)
})

test_that("initial values match the number of covariates", {
  init <- make_stan_init_fn(prep(loc_covariates = c(1, 1, 0)))()
  expect_equal(as.vector(init$beta_loc), 0)
  expect_length(init$gamma_disp, 0L)
})

test_that("the simulation generator emits the covariate fields", {
  sim <- generate_hierarchical_data_mixed(
    n_datasets = 3, n_obs = 20, dist_type = "lognormal",
    mu0 = 1.8, tau = 0.4, phi = 0.4, summary_type = c(1, 2, 3)
  )
  expect_true(all(cov_fields %in% names(sim$obs_data)))
})

test_that("the tau prior is half-normal with scale 1 unless custom_priors says otherwise", {
  expect_equal(prep()$tau_half_normal_scale, 1)
  expect_equal(prep(custom_priors = list(tau_half_normal_scale = 0.5))$tau_half_normal_scale, 0.5)
  expect_equal(prep(custom_priors = list(tau_half_normal_scale = 0))$tau_half_normal_scale, 0)
  # asking for the normal prior on log_tau by its mean or SD switches to it
  expect_equal(prep(custom_priors = list(log_tau_mean = -1))$tau_half_normal_scale, 0)
  expect_equal(prep(custom_priors = list(log_tau_sd = 0.3))$tau_half_normal_scale, 0)
  both <- prep(custom_priors = list(log_tau_mean = -1, log_tau_sd = 0.3, tau_half_normal_scale = 0))
  expect_equal(c(both$tau_half_normal_scale, both$log_tau_mean, both$log_tau_sd), c(0, -1, 0.3))
  # contradictory or invalid requests fail
  expect_error(prep(custom_priors = list(tau_half_normal_scale = 0.5, log_tau_mean = -1)), "not both")
  expect_error(prep(custom_priors = list(tau_half_normal_scale = -1)), "zero or positive")
  expect_equal(prep(custom_priors = list(tau_half_normal_scale = NULL))$tau_half_normal_scale, 1)
  expect_error(prep(custom_priors = list(tau_half_normal_scale = Inf)), "zero or positive")
  # stan_data stored before the field existed was fitted with the normal prior
  old <- prep(); old$tau_half_normal_scale <- NULL
  expect_equal(ensure_covariate_fields(old)$tau_half_normal_scale, 0)
})

test_that("starting values for log_tau sit at the centre of the prior in use", {
  expect_equal(.log_tau_centre(list(tau_half_normal_scale = 1, log_tau_mean = 0.2)), log(qnorm(0.75)))
  expect_equal(.log_tau_centre(list(tau_half_normal_scale = 0, log_tau_mean = 0.2)), 0.2)
  expect_equal(.log_tau_centre(list(log_tau_mean = 0.2)), 0.2)
})
