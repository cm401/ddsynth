# Tests for simulation_scenario_row() in R/utils.R - the point-2 scenario schema.

P1 <- c(p1 = 1, p2 = 0, p3 = 0, p4 = 0)

test_that("defaults reproduce the well-specified case", {
  r <- ddsynth:::simulation_scenario_row("B", "base", "lognormal", 15, 30,
                                         log(7), 0.3, 0.5, 1, P1)
  expect_equal(r$fit_dist_type, r$dist_type)
  expect_equal(r$omega, 0)
  expect_equal(r$fit_variant, "auto")
  expect_true(r$round_order_stats)
  expect_equal(r$resolution, 1)
  expect_equal(r$mix_weight, 0)
  expect_true(is.na(r$trunc_time))
  expect_equal(r$format_rule, "independent")
  expect_equal(r$ipd_fraction, 0)
})

test_that("summary_props must sum to 1", {
  expect_error(
    ddsynth:::simulation_scenario_row("B", "g", "lognormal", 5, 30, 1, 0.3, 0.5, 1,
                                      c(p1 = 0.5, p2 = 0.2, p3 = 0, p4 = 0)),
    regexp = "sum to 1"
  )
})

test_that("summary types 5-7 default to zero when not supplied", {
  r <- ddsynth:::simulation_scenario_row("B", "g", "lognormal", 5, 30, 1, 0.3, 0.5, 1, P1)
  expect_equal(r$summary_type_5_prop, 0)
  expect_equal(r$summary_type_6_prop, 0)
  expect_equal(r$summary_type_7_prop, 0)
})

test_that("scalar summary_type is the index when one type has all the mass, NA for a mix", {
  r1 <- ddsynth:::simulation_scenario_row("B", "g", "lognormal", 5, 30, 1, 0.3, 0.5, 1, P1)
  expect_equal(r1$summary_type, 1L)

  r3 <- ddsynth:::simulation_scenario_row("B", "g", "lognormal", 5, 30, 1, 0.3, 0.5, 1,
                                          c(p1 = 0, p2 = 0, p3 = 1, p4 = 0))
  expect_equal(r3$summary_type, 3L)

  rm <- ddsynth:::simulation_scenario_row("B", "g", "lognormal", 5, 30, 1, 0.3, 0.5, 1,
                                          c(p1 = 0.5, p2 = 0.5, p3 = 0, p4 = 0))
  expect_true(is.na(rm$summary_type))
})

test_that("misspecification arms are expressible and bind into one grid", {
  base  <- ddsynth:::simulation_scenario_row("B", "base", "lognormal", 15, 30,
                                             log(7), 0.3, 0.5, 1, P1)
  wrong <- ddsynth:::simulation_scenario_row("W", "wrong_family", "burr12", 15, 30,
                                             log(7), 0.3, 3, 2, P1, fit_dist = "lognormal")
  disp  <- ddsynth:::simulation_scenario_row("D", "dispersion", "lognormal", 15, 30,
                                             log(7), 0.3, 0.5, 1, P1,
                                             omega = 0.4, fit_variant = "shared_phi")
  trunc <- ddsynth:::simulation_scenario_row("T", "truncation", "lognormal", 15, 30,
                                             log(7), 0.3, 0.5, 1,
                                             c(p1 = 0, p2 = 0, p3 = 0, p4 = 0,
                                               p5 = 0, p6 = 1, p7 = 0),
                                             trunc_time = 30)

  expect_equal(wrong$dist_type, "burr12")
  expect_equal(wrong$fit_dist_type, "lognormal")
  expect_equal(disp$omega, 0.4)
  expect_equal(disp$fit_variant, "shared_phi")
  expect_equal(trunc$summary_type_6_prop, 1)
  expect_equal(trunc$trunc_time, 30)

  grid <- rbind(base, wrong, disp, trunc)
  expect_equal(nrow(grid), 4L)
  expect_equal(ncol(grid), ncol(base))
})

test_that("fit_variant and format_rule are validated", {
  expect_error(
    ddsynth:::simulation_scenario_row("B", "g", "lognormal", 5, 30, 1, 0.3, 0.5, 1, P1,
                                      fit_variant = "nonsense")
  )
  expect_error(
    ddsynth:::simulation_scenario_row("B", "g", "lognormal", 5, 30, 1, 0.3, 0.5, 1, P1,
                                      format_rule = "nonsense")
  )
})

test_that("simulation scripts refuse scenario controls they do not implement", {
  row <- function(...) simulation_scenario_row("x", "g", "lognormal", 5, 20, 1.8, 0.4, 0.4, 1,
                                               summary_props = c(p1 = 1), ...)
  expect_true(.check_scenario_supported(row()))
  expect_true(.check_scenario_supported(list(scenario_name = "old", dist_type = "gamma")))
  expect_error(.check_scenario_supported(row(omega = 0.3)), "omega")
  expect_error(.check_scenario_supported(row(fit_variant = "shared_phi")), "fit_variant")
  expect_error(.check_scenario_supported(row(fit_dist = "gamma")), "fit_dist_type")
  expect_error(.check_scenario_supported(row(round_order_stats = FALSE)), "round_order_stats")
  expect_error(.check_scenario_supported(row(resolution = 0.5)), "resolution")
  expect_error(.check_scenario_supported(row(trunc_time = 20)), "trunc_time")
  expect_error(.check_scenario_supported(row(format_rule = "by_era")), "format_rule")
  expect_error(.check_scenario_supported(row(n_reps = 10L)), "n_reps")
})
