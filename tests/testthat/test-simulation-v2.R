# Tests for the Point 2 generator and truth calculator (R/simulation_v2.R).

fam <- list(
  lognormal = list(phi0 = 0.40, kappa = 1),
  gamma     = list(phi0 = 5.0,  kappa = 1),
  weibull   = list(phi0 = 2.9,  kappa = 1),
  burr      = list(phi0 = 2.5,  kappa = 1.4),
  gengamma  = list(phi0 = 0.17, kappa = 0.74)
)
design5 <- data.frame(type = c(1, 2, 3, 4, 5), n = c(30, 40, 50, 60, 25))
cell_of <- function(dist = "lognormal", ..., design = design5, D = nrow(design)) {
  args <- c(list(dist = dist, D = D, design = design), fam[[dist]], list(...))
  do.call(simulation_cell, args[!duplicated(names(args), fromLast = TRUE)])
}

test_that("quantile and CDF functions invert each other in every family", {
  u <- c(0.01, 0.25, 0.5, 0.9, 0.999)
  for (f in names(fam)) {
    dt <- .SIM_DIST[[f]]
    x <- .sim_quantile(u, dt, 1.8, fam[[f]]$phi0, fam[[f]]$kappa)
    expect_equal(.sim_cdf(x, dt, 1.8, fam[[f]]$phi0, fam[[f]]$kappa), u, tolerance = 1e-10, info = f)
    expect_equal(.sim_cdf(c(-1, 0), dt, 1.8, fam[[f]]$phi0, fam[[f]]$kappa), c(0, 0), info = f)
    dens <- function(v) exp(.dist_logpdf_r(v, dt, 1.8, fam[[f]]$phi0, fam[[f]]$kappa))
    expect_equal(stats::integrate(dens, 0, x[3])$value, 0.5, tolerance = 1e-6, info = f)
  }
})

test_that("a replicate is reproducible and leaves the random stream alone", {
  cell <- cell_of()
  set.seed(1); a <- stats::runif(1)
  set.seed(1); r1 <- simulate_replicate(cell, 7); b <- stats::runif(1)
  expect_identical(a, b)
  expect_identical(r1, simulate_replicate(cell, 7))
  expect_false(identical(r1$datasets, simulate_replicate(cell, 8)$datasets))
})

test_that("each study is reported in its format and read back as that type", {
  for (f in names(fam)) {
    r <- simulate_replicate(cell_of(f, widths = c(0, 2, 5)), 3)
    sd <- suppressWarnings(prepare_stan_data_from_datasets(r$datasets, dist_type = .SIM_DIST[[f]]))
    expect_equal(as.integer(sd$summary_type), 1:5, info = f)
    expect_equal(as.integer(sd$n_obs), as.integer(design5$n), info = f)
    expect_equal(vapply(r$datasets, dataset_format_group, ""), c("S", "S", "S", "I", "I"),
                 ignore_attr = TRUE, info = f)
  }
})

test_that("operators at zero strength reproduce the base replicate", {
  base <- simulate_replicate(cell_of(widths = c(0, 3)), 11)
  off <- list(
    list(mix_weight = 0, mix_shift = 0.7, mix_share = 1),
    list(mix_weight = 0.4, mix_shift = 0.7, mix_share = 0),
    list(trunc_share = 1, trunc_tail = 0),
    list(trunc_share = 0, trunc_tail = 0.15),
    list(heap_prob = 0), list(window_days = 0), list(bias_S = 0), list(disp_S = 0),
    list(era_share = 0, era_shift = 0.5), list(era_share = 1, era_shift = 0)
  )
  for (a in off) {
    r <- simulate_replicate(do.call(cell_of, c(list(widths = c(0, 3)), a)), 11)
    expect_identical(r$datasets, base$datasets, info = paste(names(a), collapse = " "))
  }
})

test_that("studies are shared between cells with different numbers of studies", {
  big <- data.frame(type = rep(1:5, 3), n = 40)
  r15 <- simulate_replicate(cell_of(design = big), 5)
  r6  <- simulate_replicate(cell_of(design = big[1:6, ]), 5)
  expect_identical(r15$datasets[1:6], r6$datasets)
  # a smaller study is the first rows of the larger one
  one <- function(n) simulate_replicate(cell_of(design = data.frame(type = 4, n = n)), 5)$datasets$d1
  small <- one(20); large <- one(60)
  expect_true(all(small$freq_value %in% large$freq_value))
})

test_that("generated values follow the study's distribution", {
  for (f in names(fam)) {
    cell <- cell_of(f, design = data.frame(type = rep(4, 40), n = 300), tau = 0.3, omega = 0.2)
    r <- simulate_replicate(cell, 21)
    below <- mapply(function(d, loc, phi) {
      med <- .sim_quantile(0.5, cell$dist_type, loc, phi, cell$kappa)
      sum(d$freq_count[d$freq_value + 0.5 <= med])   # counts wholly below the median
    }, r$datasets, r$studies$loc, r$studies$phi)
    upto <- mapply(function(d, loc, phi) {
      med <- .sim_quantile(0.5, cell$dist_type, loc, phi, cell$kappa)
      sum(d$freq_count[d$freq_value - 0.5 <= med])
    }, r$datasets, r$studies$loc, r$studies$phi)
    expect_lt(sum(below) / (40 * 300), 0.5 + 0.02)
    expect_gt(sum(upto) / (40 * 300), 0.5 - 0.02)
  }
})

test_that("zero-day values are reported, not floored", {
  cell <- cell_of(design = data.frame(type = 4, n = 300), mu0 = log(0.6), phi0 = 0.8)
  d <- simulate_replicate(cell, 2)$datasets$d1
  expect_true(0 %in% d$freq_value)
})

test_that("type 5 intervals hold the true delay and follow the widths", {
  cell <- cell_of(design = data.frame(type = 5, n = 300), widths = c(0, 4))
  r <- simulate_replicate(cell, 9)
  d <- r$datasets$d1
  expect_equal(sum(d$freq_count), 300L)
  w <- d$freq_upper - d$freq_lower
  expect_true(all(w >= 0 & w <= 6))
  expect_true(any(w == 0) && any(w >= 4))
  expect_true(all(d$freq_lower >= 0))
  expect_equal(anyDuplicated(paste(d$freq_lower, d$freq_upper)), 0L)
  win <- simulate_replicate(cell_of(design = data.frame(type = 5, n = 50), window_days = 7), 9)$datasets$d1
  expect_true(all(win$freq_upper - win$freq_lower >= 7 | win$freq_lower == 0))
})

test_that("truncation, bias and dispersion shift act as defined", {
  des <- data.frame(type = c(4, 1), n = 300)
  base <- simulate_replicate(cell_of(design = des), 4)
  tr <- simulate_replicate(cell_of(design = des, trunc_share = 1, trunc_tail = 0.15), 4)
  cap <- .sim_quantile(0.85, 1L, tr$studies$loc[1], tr$studies$phi[1], 1)
  expect_lte(max(tr$datasets$d1$freq_value), round(cap))
  expect_true(all(tr$studies$truncated))
  expect_lt(tr$datasets$d2$max, base$datasets$d2$max)

  bi <- simulate_replicate(cell_of(design = des, bias_S = 0.3, resolution = 1e-6), 4)
  b0 <- simulate_replicate(cell_of(design = des, resolution = 1e-6), 4)
  expect_equal(bi$datasets$d2$median, b0$datasets$d2$median * exp(0.3), tolerance = 1e-4)
  expect_identical(bi$datasets$d1, b0$datasets$d1)

  ds <- simulate_replicate(cell_of(design = des, disp_S = 0.3), 4)
  expect_equal(ds$studies$phi, base$studies$phi * exp(c(0, 0.3)))
})

test_that("a study never reports an SD of 0 and small interval studies stay individual-level", {
  heap <- cell_of(design = data.frame(type = 3, n = 2), heap_prob = 0.5)
  sds <- vapply(1:400, function(s) simulate_replicate(heap, s)$datasets$d1$sd, numeric(1))
  expect_true(all(sds > 0))
  win <- cell_of(design = data.frame(type = 5, n = 3), window_days = 7)
  grp <- vapply(1:400, function(s) dataset_format_group(simulate_replicate(win, s)$datasets$d1), "")
  expect_true(all(grp == "I"))
})

test_that("mixture and heaping change only what they should", {
  des <- data.frame(type = c(4, 3), n = 300)
  base <- simulate_replicate(cell_of(design = des), 6)
  mx <- simulate_replicate(cell_of(design = des, mix_weight = 0.4, mix_shift = 0.7), 6)
  expect_gt(mx$datasets$d2$mean, base$datasets$d2$mean)
  hp <- simulate_replicate(cell_of(design = des, heap_prob = 1), 6)
  expect_identical(hp$datasets$d1, base$datasets$d1)   # individual-level study untouched
  expect_false(identical(hp$datasets$d2, base$datasets$d2))
  expect_error(cell_of(mix_weight = 0.2, mix_shift = 0.7, trunc_share = 1, trunc_tail = 0.1), "combined")
})

test_that("designs are drawn from the pool, by era when asked", {
  pool <- data.frame(type = c(1, 2, 3, 4, 5), n = c(10, 20, 30, 40, 50))
  cell <- simulation_cell("lognormal", D = 40, phi0 = 0.4, pool = pool, widths = 2,
                          era_share = 0.5, era_shift = 0.5, era_p_S = c(0, 1))
  st <- simulate_replicate(cell, 13)$studies
  expect_true(all((st$type <= 3) == st$old_era))
  expect_true(any(st$old_era) && !all(st$old_era))
  expect_true(all(paste(st$type, st$n) %in% paste(pool$type, pool$n)))
  expect_error(simulation_cell("lognormal", phi0 = 0.4), "exactly one")
  expect_error(simulation_cell("lognormal", phi0 = 0.4, design = design5), "one row per study")
})

test_that("the corpus pool covers types 1 to 5 with sensible sizes", {
  cp <- simulation_design_pool()
  expect_setequal(unique(cp$pool$type), 1:5)
  expect_true(all(cp$pool$n >= 1))
  expect_gt(nrow(cp$pool), 150)
  expect_true(length(cp$widths) > 0 && all(cp$widths >= 0))
  expect_false("CCHF" %in% cp$pool$pathogen)
})

test_that("the normal quadrature rule integrates normal moments", {
  g <- .normal_rule(201L)
  expect_equal(sum(g$weights), 1)
  expect_equal(sum(g$weights * g$nodes^2), 1, tolerance = 1e-10)
  expect_equal(sum(g$weights * g$nodes^4), 3, tolerance = 1e-10)
  expect_equal(sum(g$weights * exp(0.9 * g$nodes)), exp(0.9^2 / 2), tolerance = 1e-10)
})

test_that("population truth matches the closed form for the lognormal", {
  cell <- cell_of(tau = 0.45, phi0 = 0.4)
  q <- true_population_quantiles(cell)
  expect_named(q, c("P50", "P95", "P99"))
  expect_equal(unname(q), stats::qlnorm(c(0.5, 0.95, 0.99), 1.8, sqrt(0.45^2 + 0.4^2)), tolerance = 1e-6)
  expect_equal(true_population_cdf(c(-1, 0), cell), c(0, 0))
  flat <- cell_of(tau = 0, omega = 0)
  expect_equal(unname(true_population_quantiles(flat, 0.95)), stats::qlnorm(0.95, 1.8, 0.4), tolerance = 1e-8)
})

test_that("population truth matches Monte Carlo with operators on", {
  skip_on_cran()
  set.seed(42)
  n <- 2e6
  for (f in names(fam)) {
    cell <- cell_of(f, omega = if (f == "gamma") 0 else 0.3, mix_weight = 0.4, mix_shift = 0.7,
                    mix_share = 0.3, era_share = 0.25, era_shift = -0.3,
                    bias_S = 0.3, trunc_share = 0, heap_prob = 0.5)
    loc <- cell$mu0 + cell$tau * stats::rnorm(n) +
      0.7 * (stats::runif(n) < 0.3 * 0.4) - 0.3 * (stats::runif(n) < 0.25)
    phi <- cell$phi0 * exp(cell$omega * stats::rnorm(n))
    x <- .sim_quantile(stats::runif(n), cell$dist_type, loc, phi, cell$kappa)
    q <- true_population_quantiles(cell)
    expect_equal(true_population_cdf(unname(q), cell), c(0.5, 0.95, 0.99), tolerance = 1e-8, info = f)
    expect_equal(c(mean(x <= q[1]), mean(x <= q[2]), mean(x <= q[3])), c(0.5, 0.95, 0.99),
                 tolerance = 2e-3, info = f)
  }
})

test_that("quadrature has converged at the default node counts", {
  for (f in names(fam)) {
    cell <- cell_of(f, tau = 0.8, omega = if (f == "gamma") 0 else 0.6)
    expect_equal(true_population_quantiles(cell), true_population_quantiles(cell, n_loc = 1201L, n_phi = 361L),
                 tolerance = 1e-5, info = f)
  }
})

test_that("the observed target is the distribution at the mean study", {
  r <- simulate_replicate(cell_of(omega = 0.3), 17)
  q <- true_observed_quantiles(r, c(0.5, 0.95))
  expect_equal(unname(q), stats::qlnorm(c(0.5, 0.95), mean(r$studies$loc), mean(r$studies$phi)), tolerance = 1e-8)
  rm <- simulate_replicate(cell_of(mix_weight = 0.4, mix_shift = 0.7), 17)
  expect_gt(true_observed_quantiles(rm, 0.5), stats::qlnorm(0.5, mean(rm$studies$loc), mean(rm$studies$phi)))
})
