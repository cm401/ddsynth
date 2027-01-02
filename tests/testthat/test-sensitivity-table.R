# Tests for compute_sensitivity_table() and the line-list row of the data table.

test_that("each usable sensitivity fit is compared with the headline of its family", {
  res <- function(ids, median, ok = TRUE) {
    list(fit = median, usable = ok, datasets = setNames(lapply(ids, function(i) list()), ids))
  }
  local_mocked_bindings(
    .result_is_usable = function(result, ...) isTRUE(result$usable),
    .predictive_draws = function(fit, ...) list(median = rep(fit, 10), q95 = rep(2 * fit, 10))
  )
  all_results <- list(Nipah = list(
    all                = list(gamma = res("d1", 1)),
    filtered           = list(lognormal = res(c("d1", "d2"), 9), gamma = res(c("d1", "d2"), 8),
                              burr = res(c("d1", "d2"), 7, FALSE)),
    with_sensitivity   = list(lognormal = res(c("d1", "d2", "s1"), 10), burr = res("d1", 7)),
    filtered_by_family = list(gamma = res("d1", 6))
  ), MVD = list(filtered = list(lognormal = res("d1", 5))))
  out <- compute_sensitivity_table(
    all_results, list(Nipah = c(burr = 0.6, gamma = 0.3, lognormal = 0.1), MVD = c(lognormal = 1)))

  expect_equal(out$analysis, c("with_sensitivity", "filtered_by_family"))
  expect_equal(out$family, c("lognormal", "gamma"))
  expect_equal(out$is_headline, c(FALSE, TRUE))   # Burr XII did not converge
  expect_equal(out$added, c("s1", ""))
  expect_equal(out$removed, c("", "d2"))
  expect_equal(out$D_main, c(2, 2))
  expect_equal(out$D_sens, c(3, 1))
  expect_equal(out$median_main, c(9, 8))
  expect_equal(out$p95_sens, c(20, 12))
  expect_equal(nrow(compute_sensitivity_table(all_results["MVD"], list(MVD = c(lognormal = 1)))), 0)
})

test_that("line lists appear in the data table with their range of possible delays", {
  d <- list(expo_lower = c(1, 4), expo_upper = c(3, 4), event_lower = c(8, 10),
            event_upper = c(8, 11), freq_count = c(1, 2), source = "A (2000), doi: 10.1/x")
  expect_equal(.detect_type(d), "F")
  expect_match(.fmt_summary_cell(d), "Range: 5.0--7.0", fixed = TRUE)
  expect_equal(.derive_n(d), 3L)
})

test_that("pathogens with fewer than five studies get both predictive targets", {
  res <- function(n, median, ok = TRUE) {
    list(fit = median, usable = ok, datasets = setNames(vector("list", n), paste0("d", seq_len(n))))
  }
  local_mocked_bindings(
    .result_is_usable = function(result, ...) isTRUE(result$usable),
    .predictive_draws = function(fit, dist_name, ..., target = "auto") {
      k <- if (target == "new_study") 3 else 1
      list(median = rep(k * fit, 10), q95 = rep(2 * k * fit, 10))
    }
  )
  all_results <- list(
    MVD   = list(filtered = list(lognormal = res(2, 5), gamma = res(2, 4), burr = res(2, 9, FALSE))),
    Nipah = list(filtered = list(lognormal = res(6, 8)))
  )
  out <- compute_sparse_target_table(
    all_results, list(MVD = c(burr = 0.5, gamma = 0.3, lognormal = 0.2), Nipah = c(lognormal = 1)))

  expect_equal(out$pathogen, c("MVD", "MVD"))
  expect_equal(out$family, c("lognormal", "gamma"))
  expect_equal(out$is_headline, c(FALSE, TRUE))   # Burr XII did not converge
  expect_equal(out$D, c(2, 2))
  expect_equal(out$median_observed, c(5, 4))
  expect_equal(out$p95_new_study, c(30, 24))
  expect_equal(nrow(compute_sparse_target_table(all_results["Nipah"], list(Nipah = c(lognormal = 1)))), 0)
})
