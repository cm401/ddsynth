test_that("scoring recovers quantiles, intervals and exceedance from known CDFs", {
  set.seed(1)
  mu <- rnorm(2000, log(5), 0.1)
  truth <- qlnorm(c(0.5, 0.95), log(5), 0.4)
  x <- sort(unique(c(.quantile_grid(2 * max(truth), 300L, 40L), truth)))
  cdf_mat <- t(vapply(mu, function(m) plnorm(x, m, 0.4), numeric(length(x))))
  sc <- .sim_score_cdf(cdf_mat, x, truth, c(0.5, 0.95))

  expect_equal(sc$measure, rep(c("quantile", "exceedance"), each = 2))
  q <- sc[sc$measure == "quantile", ]
  expect_equal(q$estimate, qlnorm(c(0.5, 0.95), median(mu), 0.4), tolerance = 1e-3)
  expect_equal(q$lo95, qlnorm(c(0.5, 0.95), quantile(mu, 0.025), 0.4), tolerance = 1e-3)
  expect_equal(q$hi95, qlnorm(c(0.5, 0.95), quantile(mu, 0.975), 0.4), tolerance = 1e-3)
  expect_true(all(q$lo95 < q$lo80 & q$lo80 < q$lo50 & q$lo50 < q$estimate & q$estimate < q$hi50))
  expect_equal(q$off_grid, c(0, 0))

  e <- sc[sc$measure == "exceedance", ]
  expect_equal(e$truth, c(0.5, 0.05))
  expect_equal(e$estimate, 1 - plnorm(truth, median(mu), 0.4), tolerance = 1e-3)
  expect_error(.sim_score_cdf(cdf_mat, x, truth + 1e-3, c(0.5, 0.95)), "point of the grid")
})

test_that("draws that never reach a probability are counted as off the grid", {
  x <- c(0, 1, 2)
  cdf_mat <- rbind(c(0, 0.5, 0.99), c(0, 0.4, 0.8))
  sc <- .sim_score_cdf(cdf_mat, x, truth = 2, probs = 0.95)
  expect_equal(sc$off_grid[sc$measure == "quantile"], 0.5)
})

test_that("evaluate_fit checks the truth before touching the fit", {
  expect_error(evaluate_fit(NULL, "lognormal", c(1, 2, 3)), "named by target")
  expect_error(evaluate_fit(NULL, "lognormal", list(other = 1:3)), "named by target")
  expect_error(evaluate_fit(NULL, "lognormal", list(new_study = 1:2)), "one value per probability")
})

test_that("simulation_method validates its arguments", {
  m <- simulation_method("I-only", subset = "I", custom_priors = list(tau_half_normal_scale = 0.5))
  expect_s3_class(m, "simulation_method")
  expect_true(m$gg_gate)
  expect_false(simulation_method("GG-NOGATE", gg_gate = FALSE)$gg_gate)
  expect_equal(m$subset, "I")
  expect_null(m$family)
  expect_error(simulation_method("a__b"), "one word")
  expect_error(simulation_method("x", family = "normal"))
})

test_that("tasks pair seeds across cells and a rerun skips stored results", {
  dir <- tempfile("simtasks")
  on.exit(unlink(dir, recursive = TRUE))
  pool <- data.frame(type = c(1L, 3L, 4L), n = c(20L, 50L, 30L))
  cells <- list(simulation_cell("lognormal", phi0 = 0.4, pool = pool, name = "ln"),
                simulation_cell("weibull", phi0 = 2.9, pool = pool, name = "wb"))
  methods <- list(simulation_method("PROD"), simulation_method("LN", family = "lognormal"))
  models <- list(hier = "h", shared = "s")
  tasks <- simulation_tasks(cells, 1:3, methods, models, dir)

  expect_length(tasks, 12)
  expect_equal(anyDuplicated(vapply(tasks, `[[`, character(1), "output_file")), 0L)
  expect_equal(sort(unique(vapply(tasks, `[[`, integer(1), "seed"))), 1:3)
  fam <- vapply(tasks, function(t) paste(t$cell$name, t$method$name, t$family), character(1))
  expect_true(all(c("wb PROD weibull", "wb LN lognormal") %in% fam))
  expect_equal(unname(tasks[[1]]$truth), unname(true_population_quantiles(cells[[1]])))
  expect_true(all(vapply(tasks, function(t) is.function(t$run), logical(1))))

  saveRDS(list(), tasks[[1]]$output_file)
  expect_length(simulation_tasks(cells, 1:3, methods, models, dir), 11)
  saveRDS(list(error = "timed out after 10s"), tasks[[2]]$output_file)
  expect_length(simulation_tasks(cells, 1:3, methods, models, dir), 10)
  expect_length(simulation_tasks(cells, 1:3, methods, models, dir, retry_errors = TRUE), 11)

  cells[[2]]$name <- "ln"
  expect_error(simulation_tasks(cells, 1, methods, models, dir), "own 'name'")
  expect_error(simulation_tasks(cells[1], 1, methods, list(hier = 1), dir), "hier")
  expect_error(simulation_tasks(cells[1], 1, simulation_method("ORIG", model = "orig"), models, dir), "'orig'")
})

test_that("results of fitted, skipped and failed tasks are collected together", {
  dir <- tempfile("simres")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  est <- data.frame(target = "new_study", measure = "quantile", prob = 0.5, truth = 5, estimate = 5.1)
  saveRDS(list(cell = "ln", replicate = 1L, method = "PROD", family = "lognormal", status = "fitted",
               estimates = est, hyper = data.frame(parameter = "mu0", estimate = 1.8),
               diagnostics = data.frame(max_rhat = 1.01, converged = TRUE)),
          file.path(dir, "ln__PROD__r0001.rds"))
  saveRDS(list(cell = "ln", replicate = 2L, method = "PROD", family = "gengamma", status = "skipped",
               reason = "identifiability_heuristic"), file.path(dir, "ln__PROD__r0002.rds"))
  saveRDS(list(error = "timed out after 10s"), file.path(dir, "ln__PROD__r0003.rds"))

  out <- collect_simulation_results(dir)
  expect_equal(nrow(out$estimates), 1L)
  expect_equal(out$estimates$replicate, 1L)
  expect_equal(nrow(out$hyper), 1L)
  expect_equal(out$runs$status, c("fitted", "skipped", "error"))
  expect_equal(out$runs$replicate, 1:3)
  expect_equal(out$runs$reason, c(NA, "identifiability_heuristic", "timed out after 10s"))
})

test_that("a task with its own function is run and stored by the pool", {
  skip_on_os("windows")
  dir <- tempfile("simpool")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  mk <- function(label, run) list(label = label, output_file = file.path(dir, paste0(label, ".rds")), run = run)
  tasks <- list(mk("ok", function(task) list(value = task$label)),
                mk("bad", function(task) stop("no")))
  suppressMessages(fit_corpus_parallel(tasks, reserve_cores = 4))
  expect_equal(readRDS(tasks[[1]]$output_file)$value, "ok")
  expect_match(readRDS(tasks[[2]]$output_file)$error, "task function failed")
})

test_that("run_simulation_tasks returns at once with nothing to do", {
  expect_identical(run_simulation_tasks(list()), character(0))
})

test_that("zeros are moved to 0.1 days for the original model, and only zeros", {
  ds <- list(a = list(median = 1, min = 0, max = 5, n = 10),
             b = list(mean = 3, sd = 2, n = 20),
             c = list(freq_value = c(0, 1, 2), freq_count = c(2, 5, 3)),
             d = list(freq_lower = c(0, 0, 1), freq_upper = c(0, 2, 3), freq_count = c(1, 2, 3)))
  sd <- suppressWarnings(prepare_stan_data_from_datasets(ds, dist_type = 1L))
  od <- .orig_stan_data(sd)
  expect_equal(od$obs_stat2[1], 0.1)
  expect_equal(od$obs_stat3[2], sd$obs_stat3[2])
  expect_equal(od$freq_value[sd$freq_value == 0 & rep(sd$summary_type, sd$freq_len) == 4], 0.1)
  i5 <- which(rep(sd$summary_type, sd$freq_len) == 5)
  expect_equal(as.numeric(od$freq_lower[i5]), c(0.1, 0.1, 1))
  expect_equal(as.numeric(od$freq_upper[i5]), c(0.1, 2, 3))
  changed <- setdiff(names(sd)[!mapply(identical, sd, od[names(sd)])],
                     c("obs_stat2", "freq_value", "freq_lower", "freq_upper"))
  expect_length(changed, 0)
})

test_that("the original model file is shipped unchanged in its own folder", {
  f <- system.file("stan", "original", "hierarchical_data_synthesis_summary_stats_main.stan",
                   package = "ddsynth")
  expect_true(nzchar(f))
  code <- paste(readLines(f), collapse = "\n")
  expect_true(grepl("real log_phi;", code, fixed = TRUE))
  expect_false(grepl("resolution", code, fixed = TRUE))
})
