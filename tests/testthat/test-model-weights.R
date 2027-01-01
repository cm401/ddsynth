# Tests for the model weights behind the stacking table.

fake_loo <- function(elpd) {
  list(pointwise = cbind(elpd_loo = elpd),
       estimates = matrix(sum(elpd), 1, 1, dimnames = list("elpd_loo", "Estimate")))
}

test_that("weights sum to one and favour the better model", {
  w <- .stacking_weights_safe(list(a = fake_loo(rep(-1, 10)), b = fake_loo(rep(-3, 10))))
  expect_equal(sum(w), 1)
  expect_equal(names(w)[1], "a")
  expect_equal(attr(w, "method"), "stacking")
})

test_that("models with different numbers of studies get NA weights", {
  fits <- list(a = fake_loo(rep(-1, 10)), b = fake_loo(rep(-1, 5)))
  expect_warning(w <- .stacking_weights_safe(fits, "Zika"), "Zika.*a = 10, b = 5")
  expect_equal(w, c(a = NA_real_, b = NA_real_))
})

test_that("one study or one family is labelled as not stacked", {
  suppressMessages(w <- .stacking_weights_safe(list(a = fake_loo(-1), b = fake_loo(-2))))
  expect_equal(attr(w, "method"), "elpd_softmax")
  expect_equal(w[["a"]], exp(1) / (1 + exp(1)))
  expect_equal(attr(.stacking_weights_safe(list(a = fake_loo(rep(-1, 5)))), "method"), "single_family")
})

test_that("each study counts once, whatever its format", {
  # median+IQR uses three terms, a frequency table one
  ll <- cbind(1, 2, 3, 10, 0, 0)[c(1, 1), ]
  expect_equal(.study_log_lik(ll, c("iqr", "tab")), cbind(iqr = c(6, 6), tab = c(10, 10)))
  expect_error(.study_log_lik(ll, "iqr"), "three terms")
  ll[2, 4] <- -Inf
  expect_error(.study_log_lik(ll, c("iqr", "tab")), "not finite for: tab")
})

test_that("only fits with acceptable Rhat and divergences are usable", {
  local_mocked_bindings(get_sampler_params = function(object, ...)
    list(cbind(divergent__ = rep(1:0, c(object, 1000 - object)))), .package = "rstan")
  r <- function(rhat, div) list(fit = div, max_rhat = rhat)
  expect_true(.result_is_usable(r(1.01, 0)))
  expect_true(.result_is_usable(r(1.049, 9)))
  expect_false(.result_is_usable(r(1.05, 0)))
  expect_false(.result_is_usable(r(1.01, 10)))
  expect_false(.result_is_usable(r(NA_real_, 0)))
  expect_false(.result_is_usable(NULL))
  expect_false(.result_is_usable(list(skipped = TRUE)))
  expect_false(.result_is_usable(list(fit = NULL, max_rhat = 1)))
})

test_that("unusable fits get no weight", {
  local_mocked_bindings(
    get_sampler_params = function(object, ...) list(cbind(divergent__ = rep(0, 100))),
    extract = function(object, ...) list(log_lik = object$ll), .package = "rstan")
  set.seed(1)
  r <- function(shift, rhat) list(max_rhat = rhat, datasets = list(x = 1, y = 2, z = 3),
                                  fit = list(ll = matrix(rnorm(900, shift, 0.05), 100)))
  res <- list(bad = r(0, 2), good = r(-1, 1), poor = r(-2, 1))
  w <- suppressWarnings(compute_pathogen_model_bayes_factors(list(P = list(filtered = res))))$P
  expect_setequal(names(w), c("good", "poor"))
  expect_equal(names(w)[1], "good")
})

test_that("a generalised gamma fit that failed its gate gets no weight", {
  local_mocked_bindings(
    get_sampler_params = function(object, ...) list(cbind(divergent__ = rep(0, 100))),
    extract = function(object, ...) list(log_lik = object$ll), .package = "rstan")
  set.seed(1)
  r <- function(shift, gate = NULL) c(list(max_rhat = 1, datasets = list(x = 1, y = 2, z = 3),
                                           fit = list(ll = matrix(rnorm(900, shift, 0.05), 100))),
                                      if (!is.null(gate)) list(gg_gate = gate))
  weights <- function(gate) suppressWarnings(compute_pathogen_model_bayes_factors(
    list(P = list(filtered = list(lognormal = r(-1, NA), gengamma = r(0, gate))))))$P
  expect_equal(names(weights(FALSE)), "lognormal")
  expect_equal(names(weights(TRUE))[1], "gengamma")
  expect_equal(names(weights(NULL))[1], "gengamma")
})
