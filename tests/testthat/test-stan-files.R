# Syntax check only (no C++ compile), so it is cheap enough for CI and catches
# functions dropped by newer Stan releases.
test_that("all Stan files pass stanc on the installed rstan", {
  files <- list.files(system.file("stan", package = "ddsynth"), "\\.stan$", full.names = TRUE)
  expect_length(files, 4L)
  for (f in files) expect_true(rstan::stanc(f)$status, info = basename(f))
})

test_that("order-statistic ranks are identical and fractional in all Stan files", {
  files <- list.files(system.file("stan", package = "ddsynth"), "\\.stan$", full.names = TRUE)
  for (f in files) {
    code <- readLines(f)
    expect_false(any(grepl("%/%", code, fixed = TRUE)), info = basename(f))
    expect_equal(sum(grepl("real k_median = (n + 1) / 2.0;", code, fixed = TRUE)), 4L,
                 info = basename(f))
  }
})

test_that("covariate terms are present in all Stan files", {
  files <- list.files(system.file("stan", package = "ddsynth"), "\\.stan$", full.names = TRUE)
  for (f in files) {
    code <- paste(readLines(f), collapse = "\n")
    has  <- function(x) grepl(x, code, fixed = TRUE)
    expect_true(has("loc_d += X_loc * beta_loc;"), info = basename(f))
    expect_true(has("beta_loc ~ normal(0, beta_loc_sd);"), info = basename(f))
    shared <- grepl("shared_phi", f)
    expect_equal(has("phi_d .* exp(X_disp * gamma_disp);"), !shared, info = basename(f))
    expect_equal(has("gamma_disp ~ normal(0, gamma_disp_sd);"), !shared, info = basename(f))
  }
})

test_that("every model puts the half-normal prior on tau with its Jacobian", {
  files <- list.files(system.file("stan", package = "ddsynth"), "\\.stan$", full.names = TRUE)
  for (f in files) {
    code <- gsub("\\s+", " ", paste(sub("//.*$", "", readLines(f)), collapse = " "))
    expect_true(grepl("if (tau_half_normal_scale > 0) { tau ~ normal(0, tau_half_normal_scale); target += log_tau; } else { log_tau ~ normal(log_tau_mean, log_tau_sd); }",
                      code, fixed = TRUE), info = basename(f))
  }
})

test_that("every model shares interval endpoints for the gamma families in the model and in log_lik", {
  files <- list.files(system.file("stan", package = "ddsynth"), "\\.stan$", full.names = TRUE)
  for (f in files) {
    code <- paste(sub("//.*$", "", readLines(f)), collapse = " ")
    expect_equal(lengths(regmatches(code, gregexpr("shared_endpoint_loglik(ep_value", code, fixed = TRUE))), 4L, info = basename(f))
    expect_true(grepl("int share_ep = (dist_type == 2 || dist_type == 5);", code, fixed = TRUE), info = basename(f))
  }
})
