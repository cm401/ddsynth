# Compiles Stan code, so it runs only when DDSYNTH_STAN_TESTS is set.
# Maths in POINT1_LIKELIHOOD_MATHS.md Part K.

stan_functions_block <- function() {
  path <- system.file("stan", "hierarchical_data_synthesis_summary_stats_shared_phi.stan",
                      package = "ddsynth")
  code <- paste(readLines(path), collapse = "\n")
  substr(code, regexpr("functions \\{", code), regexpr("\ndata \\{", code) - 1)
}

test_that("incomplete gamma functions match pgamma in value and gradient", {
  skip_on_cran()
  skip_if(!nzchar(Sys.getenv("DDSYNTH_STAN_TESTS")), "set DDSYNTH_STAN_TESTS to run")
  skip_if_not_installed("rstan")

  code <- paste0(stan_functions_block(), "
data { int which; }
parameters { real la; real lz; }
model {
  if (which == 1) target += log_gamma_p(exp(la), exp(lz));
  if (which == 2) target += log_gamma_q(exp(la), exp(lz));
  if (which == 3) target += sum(log_gamma_pq(exp(la), exp(lz)));
}")
  model <- rstan::stan_model(model_code = code)
  fits <- lapply(1:3, function(w) suppressWarnings(suppressMessages(
    rstan::sampling(model, data = list(which = w), chains = 0))))
  ref <- function(w) function(th) {
    p <- stats::pgamma(exp(th[2]), exp(th[1]), log.p = TRUE)
    q <- stats::pgamma(exp(th[2]), exp(th[1]), lower.tail = FALSE, log.p = TRUE)
    c(p, q, p + q)[w]
  }
  num_grad <- function(f, th, h = 1e-5) vapply(1:2, function(i) {
    e <- replace(numeric(2), i, h)
    (-f(th + 2 * e) + 8 * f(th + e) - 8 * f(th - e) + f(th - 2 * e)) / (12 * h)
  }, numeric(1))

  # whole-number shapes are where a value-based stopping rule loses the gradient
  shapes <- c(0.05, 0.5, 1, 2, 5, 15.5, 26, 50, 300, 3000)
  probs <- c(1e-50, 1e-6, 0.05, 0.5, 0.95, 1 - 1e-6)
  for (a in shapes) for (p in probs) for (w in 1:3) {
    z <- stats::qgamma(p, a)
    if (z < 1e-250) next   # the quantile underflows at tiny shapes
    th <- c(log(a), log(z))
    target <- ref(w)(th)
    value <- rstan::log_prob(fits[[w]], th, adjust_transform = FALSE)
    grad <- as.numeric(rstan::grad_log_prob(fits[[w]], th, adjust_transform = FALSE))
    info <- sprintf("shape %g, probability %g, function %d", a, p, w)
    expect_equal(value, target, tolerance = 1e-9, info = info)
    expect_equal(grad, num_grad(ref(w), th), tolerance = 1e-5, info = info)
  }

  # an absurd shape must return at once (the term counts are capped)
  for (la in c(50, 300)) for (w in 1:2) {
    th <- c(la, la + 1e-3)
    expect_lt(system.time(v <- rstan::log_prob(fits[[w]], th, adjust_transform = FALSE))[["elapsed"]], 5)
  }

  # the upper tail far beyond double precision of 1 - P
  th <- c(log(20), log(stats::qgamma(1e-100, 20, lower.tail = FALSE)))
  expect_equal(rstan::log_prob(fits[[2]], th, adjust_transform = FALSE), log(1e-100),
               tolerance = 1e-9)
})
