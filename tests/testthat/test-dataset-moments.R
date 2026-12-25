# Tests for .dataset_moments(), the per-dataset mean, SD and degrees of freedom
# behind Check 1, the phi prior and the reliability gates.

test_that("range and IQR estimates recover the SD at any sample size", {
  set.seed(1)
  for (n in c(4, 8, 25, 200)) {
    est <- replicate(4000, {
      x <- sort(rnorm(n, 50, 3))
      q <- quantile(x, c(0.25, 0.75), type = 6, names = FALSE)
      c(range = .dataset_moments(list(median = 50, min = x[1], max = x[n], n = n))[["sd"]],
        iqr   = .dataset_moments(list(median = 50, Q1 = q[1], Q3 = q[2], n = n))[["sd"]])
    })
    expect_equal(rowMeans(est), c(range = 3, iqr = 3), tolerance = 0.05)
  }
})

test_that("mean and SD, tables and intervals", {
  expect_equal(.dataset_moments(list(mean = 5, sd = 2, n = 9)), c(mean = 5, sd = 2, df = 8))
  x <- c(3, 3, 5, 8)
  expect_equal(.dataset_moments(list(freq_value = c(3, 5, 8), freq_count = c(2, 1, 1))),
               c(mean = mean(x), sd = sd(x), df = 3))
  expect_equal(.dataset_moments(list(freq_lower = c(2, 4, 7), freq_upper = c(4, 6, 9),
                                     freq_count = c(2, 1, 1))), c(mean = mean(x), sd = sd(x), df = 3))
})

test_that("line lists do not count the width of the exposure window as spread", {
  set.seed(2)
  n <- 20000
  expo  <- runif(n, 0, 6)
  onset <- expo + rgamma(n, 16, 1.6)
  d <- list(expo_lower = rep(0, n), expo_upper = rep(6, n),
            event_lower = onset, event_upper = onset, freq_count = rep(1, n))
  expect_equal(.dataset_moments(d), c(mean = 10, sd = 2.5, df = n - 1), tolerance = 0.03)
  # censored rows of a truncated line list are left out
  d2 <- lapply(d, c, 0)
  d2$event_observed <- c(rep(1, n), 0)
  expect_equal(.dataset_moments(d2), .dataset_moments(d))
})

test_that("no estimate is NA rather than zero or an error", {
  none <- c(mean = NA_real_, sd = NA_real_, df = NA_real_)
  expect_equal(.dataset_moments(list(n = 3)), none)
  expect_equal(.dataset_moments(list(median = 5, min = 5, max = 5, n = 1)), none)
  expect_equal(.dataset_moments(list(freq_value = 5, freq_count = 1)), none)
  expect_equal(.dataset_moments(list(freq_value = 5, freq_count = 7)), none)
})

test_that("range moments match the published control-chart constants", {
  # d2 and d3 of the standard normal range
  expect_equal(unname(sapply(c(2, 5, 10, 25), function(n) .range_moments(n)[["mean"]])),
               c(1.128, 2.326, 3.078, 3.931), tolerance = 5e-4)
  expect_equal(unname(sapply(c(2, 5, 10, 25), function(n) .range_moments(n)[["sd"]])),
               c(0.853, 0.864, 0.797, 0.708), tolerance = 1e-3)
  # two values carry one degree of freedom
  expect_equal(.range_moments(2)[["df"]], 1, tolerance = 0.15)
  expect_lt(.range_moments(1000)[["df"]], 100)
})

test_that("degrees of freedom give SD intervals with about 95% coverage", {
  set.seed(3)
  cover <- function(n, make) mean(replicate(3000, {
    m <- .dataset_moments(make(sort(rnorm(n, 50, 3))))
    lim <- m[["sd"]] * sqrt(m[["df"]] / qchisq(c(0.975, 0.025), m[["df"]]))
    lim[1] < 3 && 3 < lim[2]
  }))
  for (n in c(5, 30, 300)) {
    expect_gt(cover(n, function(x) list(median = 50, min = x[1], max = x[n], n = n)), 0.90)
    expect_gt(cover(n, function(x) {
      q <- quantile(x, c(0.25, 0.75), type = 6, names = FALSE)
      list(median = 50, Q1 = q[1], Q3 = q[2], n = n)
    }), 0.90)
  }
})

test_that("implied phi limits bracket the estimate and widen for small samples", {
  ds <- list(a = list(mean = 10, sd = 3, n = 5), b = list(mean = 10, sd = 3, n = 500),
             c = list(median = 10, min = 4, max = 16), d = list(n = 3))
  for (fam in 1:5) {
    tab <- .implied_phi_table(ds, fam, 2)
    expect_true(all(tab$phi_lo[1:3] <= tab$implied_phi[1:3] & tab$implied_phi[1:3] <= tab$phi_hi[1:3]))
    expect_gt(tab$phi_hi[1] / tab$phi_lo[1], tab$phi_hi[2] / tab$phi_lo[2])
    expect_equal(tab$phi_lo[3], tab$phi_hi[3])           # no n, no interval
    expect_equal(c(tab$phi_lo[4], tab$phi_hi[4]), c(0, Inf))
  }
})

test_that("Check 1 judges a dataset by the interval of its implied phi", {
  base <- lapply(1:6, function(i) list(mean = 10, sd = 3, n = 200))
  names(base) <- paste0("d", 1:6)
  flagged <- function(...) {
    tab <- .check1_flags(.implied_phi_table(c(base, list(...)), 1, 1))
    tab$dataset[tab$is_outlier]
  }
  expect_equal(flagged(x = list(mean = 10, sd = 0.3, n = 200)), "x")
  # the same spread from three people is not evidence of an outlier
  expect_equal(flagged(x = list(median = 10, min = 9.7, max = 10.3, n = 3)), character(0))
  # two datasets at opposite ends, neither far enough from the median
  expect_equal(flagged(x = list(mean = 10, sd = 0.8, n = 200), y = list(mean = 10, sd = 9.5, n = 200)),
               c("x", "y"))
  expect_equal(flagged(x = list(mean = 10, sd = 0.8, n = 4), y = list(mean = 10, sd = 9.5, n = 4)),
               character(0))
})
