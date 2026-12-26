# Tests for the joint model's composite-quadrature panel allocation.

test_that("allocation is balanced across dimensions, not proportional", {
  p <- ddsynth:::.joint_panel_counts(16, 6, 2)
  expect_equal(p[1, 1], p[1, 2])
  expect_equal(p[1, 2], p[1, 3])
})

test_that("allocation respects the node budget", {
  for (budget in c(343L, 2744L, 10000L, 50000L)) {
    p <- ddsynth:::.joint_panel_counts(24, 24, 24, node_budget = budget)
    expect_lte(7 * p[1, 2] * 7 * (p[1, 1] + p[1, 3]), budget)
  }
})

test_that("easy datasets cost less than the cap", {
  expect_equal(as.vector(ddsynth:::.joint_panel_counts(1, 1, 1)), c(1L, 1L, 1L))
  expect_equal(as.vector(ddsynth:::.joint_panel_counts(2, 2, 2)), c(2L, 2L, 2L))
})

test_that("difficulty is taken from the hardest of the three statistics", {
  # a single hard dimension should lift the whole (balanced) allocation
  expect_equal(as.vector(ddsynth:::.joint_panel_counts(8, 1, 1)),
               as.vector(ddsynth:::.joint_panel_counts(8, 8, 8)))
})

test_that("panel counts are never below 1", {
  p <- ddsynth:::.joint_panel_counts(0, 0, 0)
  expect_true(all(p >= 1L))
})

test_that("it is vectorised over datasets", {
  p <- ddsynth:::.joint_panel_counts(c(16, 2, 1), c(6, 2, 1), c(2, 2, 1))
  expect_equal(nrow(p), 3L)
  expect_equal(p[2, 1], 2L)
  expect_equal(p[3, 1], 1L)
})

test_that("ensure_joint_panel_fields() upgrades an older stan_data", {
  sd_old <- list(n_datasets = 2L,
                 n_panels_stat1 = c(16L, 2L),
                 n_panels_stat2 = c(6L, 2L),
                 n_panels_stat3 = c(2L, 2L))
  sd_new <- ddsynth:::ensure_joint_panel_fields(sd_old)
  expect_false(is.null(sd_new$n_panels_joint1))
  expect_length(as.vector(sd_new$n_panels_joint1), 2L)

  # counts stored under an older cap are recomputed
  sd_has <- sd_new
  sd_has$n_panels_joint1 <- as.array(c(3L, 2L))
  expect_equal(as.vector(ddsynth:::ensure_joint_panel_fields(sd_has)$n_panels_joint1),
               c(10L, 2L))

  # without the factorised counts, existing joint counts are kept
  sd_only <- list(n_panels_joint1 = 9L, n_panels_joint2 = 9L, n_panels_joint3 = 9L)
  expect_identical(ddsynth:::ensure_joint_panel_fields(sd_only), sd_only)
})

test_that("ensure_joint_panel_fields() completes a partly filled stan_data", {
  sd_part <- list(n_panels_stat1 = 3L, n_panels_stat2 = 3L, n_panels_stat3 = 3L,
                  n_panels_joint1 = as.array(3L))
  expect_true(all(paste0("n_panels_joint", 1:3) %in% names(ensure_joint_panel_fields(sd_part))))
})

test_that("ensure_joint_panel_fields() errors informatively without stat panels", {
  expect_error(ddsynth:::ensure_joint_panel_fields(list(n_datasets = 1L)),
               regexp = "n_panels_stat1")
})
