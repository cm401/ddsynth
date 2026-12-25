# Tests for the model weights behind the stacking table.

fake_loo <- function(elpd) {
  list(pointwise = cbind(elpd_loo = elpd),
       estimates = matrix(sum(elpd), 1, 1, dimnames = list("elpd_loo", "Estimate")))
}

test_that("weights sum to one and favour the better model", {
  w <- .stacking_weights_safe(list(a = fake_loo(rep(-1, 10)), b = fake_loo(rep(-3, 10))))
  expect_equal(sum(w), 1)
  expect_equal(names(w)[1], "a")
})

test_that("models with different numbers of log_lik terms get NA weights", {
  fits <- list(a = fake_loo(rep(-1, 10)), b = fake_loo(rep(-1, 5)))
  expect_warning(w <- .stacking_weights_safe(fits, "Zika"), "Zika.*a = 10, b = 5")
  expect_equal(w, c(a = NA_real_, b = NA_real_))
})
