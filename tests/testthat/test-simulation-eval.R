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

  fitted <- function(task, ...) {
    list(cell = task$cell$name, replicate = task$replicate, method = task$method$name,
         family = task$family, fingerprint = task$fingerprint, status = "fitted",
         diagnostics = data.frame(converged = TRUE, ...))
  }
  saveRDS(fitted(tasks[[1]]), tasks[[1]]$output_file)
  expect_length(simulation_tasks(cells, 1:3, methods, models, dir), 11)
  saveRDS(list(error = "timed out after 10s"), tasks[[2]]$output_file)
  expect_length(simulation_tasks(cells, 1:3, methods, models, dir), 10)
  expect_length(simulation_tasks(cells, 1:3, methods, models, dir, retry_errors = TRUE), 11)

  # a fit cut off by the time limit is retried, a finished one is not
  saveRDS(fitted(tasks[[3]], timed_out = TRUE), tasks[[3]]$output_file)
  again <- simulation_tasks(cells, 1:3, methods, models, dir, retry_errors = TRUE)
  expect_true(all(c(tasks[[2]]$label, tasks[[3]]$label) %in% vapply(again, `[[`, character(1), "label")))
  expect_false(tasks[[1]]$label %in% vapply(again, `[[`, character(1), "label"))
  expect_length(simulation_tasks(cells, 1:3, methods, models, dir), 9)

  cells[[2]]$name <- "ln"
  expect_error(simulation_tasks(cells, 1, methods, models, dir), "own 'name'")
  expect_error(simulation_tasks(cells[1], 1, methods, list(hier = 1), dir), "hier")
  expect_error(simulation_tasks(cells[1], 1, simulation_method("ORIG", model = "orig"), models, dir), "'orig'")
})

test_that("stored results are tied to the design that produced them", {
  dir <- tempfile("simdesign")
  on.exit(unlink(dir, recursive = TRUE))
  pool <- data.frame(type = c(1L, 3L, 4L), n = c(20L, 50L, 30L))
  cell <- simulation_cell("lognormal", phi0 = 0.4, pool = pool, name = "ln")
  method <- simulation_method("PROD")
  models <- list(hier = "h", shared = "s")
  tasks <- simulation_tasks(cell, 1:2, method, models, dir)
  for (t in tasks) {
    saveRDS(list(cell = "ln", replicate = t$replicate, method = "PROD", family = t$family,
                 fingerprint = t$fingerprint, status = "skipped", reason = "x"), t$output_file)
  }

  # a longer run reuses what is stored and extends the manifest
  more <- simulation_tasks(cell, 1:4, method, models, dir)
  expect_equal(vapply(more, `[[`, integer(1), "replicate"), 3:4)
  expect_equal(nrow(attr(more, "manifest")), 4L)
  expect_equal(nrow(.sim_read_manifest(file.path(dir, "manifest.csv"))), 4L)
  expect_length(simulation_tasks(cell, 1:2, method, models, dir, timeout_secs = 60), 0)

  # any input that decides a result stops the call
  other <- simulation_cell("lognormal", phi0 = 0.4, mu0 = 2, pool = pool, name = "ln")
  expect_error(simulation_tasks(other, 1:2, method, models, dir), "different design")
  expect_error(simulation_tasks(cell, 1:2, method, list(hier = "h2", shared = "s"), dir), "different design")
  expect_error(simulation_tasks(cell, 1:2, method, models, dir, probs = c(0.5, 0.9)), "different design")
  tight <- simulation_method("PROD", custom_priors = list(tau_half_normal_scale = 0.5))
  expect_error(simulation_tasks(cell, 1:2, tight, models, dir), "different design")
  # also for tasks that have no result yet
  expect_error(simulation_tasks(other, 3:4, method, models, dir), "different design")
  expect_equal(nrow(.sim_read_manifest(file.path(dir, "manifest.csv"))), 4L)
})

test_that("each stored result has one class", {
  fit <- function(...) list(status = "fitted", diagnostics = data.frame(converged = FALSE, ...))
  expect_equal(.sim_result_class(fit(timed_out = FALSE, stopped = NA_character_)), "fitted")
  expect_equal(.sim_result_class(fit(timed_out = TRUE, stopped = NA_character_)), "partial")
  expect_equal(.sim_result_class(fit(timed_out = FALSE, stopped = "time budget")), "budget_stop")
  expect_equal(.sim_result_class(list(status = "skipped", reason = "gate")), "gate_skip")
  expect_equal(.sim_result_class(list(status = "no_datasets")), "no_fit")
  expect_equal(.sim_result_class(list(error = "timed out after 10s")), "timeout")
  expect_equal(.sim_result_class(list(error = "task function failed")), "error")
  expect_equal(.sim_result_class(list(error = "no output file written")), "corrupt")
  expect_equal(.sim_result_class(list(error = "unreadable result file: x")), "corrupt")
  expect_equal(.sim_result_class(list()), "corrupt")
  expect_equal(.sim_result_class(NULL), "corrupt")
})

test_that("collection audits the folder against the manifest", {
  dir <- tempfile("simres")
  on.exit(unlink(dir, recursive = TRUE))
  pool <- data.frame(type = c(1L, 3L, 4L), n = c(20L, 50L, 30L))
  cell <- simulation_cell("lognormal", phi0 = 0.4, pool = pool, name = "ln")
  tasks <- simulation_tasks(cell, 1:8, simulation_method("PROD"), list(hier = "h", shared = "s"), dir)
  expect_error(collect_simulation_results(tempdir()), "manifest")

  est <- data.frame(target = "new_study", measure = "quantile", prob = 0.5, truth = 5, estimate = 5.1)
  fitted <- function(t, ..., fingerprint = t$fingerprint) {
    list(cell = "ln", replicate = t$replicate, method = "PROD", family = "lognormal",
         fingerprint = fingerprint, status = "fitted", estimates = est,
         hyper = data.frame(parameter = "mu0", estimate = 1.8),
         diagnostics = data.frame(max_rhat = 1.01, converged = TRUE, timed_out = FALSE, ...))
  }
  f <- function(i) tasks[[i]]$output_file
  saveRDS(fitted(tasks[[1]]), f(1))
  saveRDS(list(cell = "ln", replicate = 2L, method = "PROD", family = "lognormal",
               fingerprint = tasks[[2]]$fingerprint, status = "skipped",
               reason = "identifiability_heuristic"), f(2))
  saveRDS(list(error = "timed out after 10s"), f(3))
  saveRDS(fitted(tasks[[4]], fingerprint = "other"), f(4))
  writeLines("not an rds file", f(5))
  # replicate 6 has no file, 7 is a failed rerun of a partial fit
  saveRDS(list(error = "timed out after 10s"), f(7))
  prev <- fitted(tasks[[7]])
  prev$diagnostics$timed_out <- TRUE
  saveRDS(prev, paste0(f(7), ".prev"))
  # a result stored under the name of another replicate
  saveRDS(fitted(tasks[[1]]), f(8))
  saveRDS(fitted(tasks[[1]]), file.path(dir, "old__PROD__r0001.rds"))

  out <- collect_simulation_results(dir)
  expect_equal(out$runs$replicate, 1:8)
  expect_equal(out$runs$class, c("fitted", "gate_skip", "timeout", "incompatible", "corrupt",
                                 "missing", "partial", "incompatible"))
  expect_equal(out$runs$reason[2:3], c("identifiability_heuristic", "timed out after 10s"))
  expect_equal(out$estimates$replicate, c(1L, 7L))
  expect_equal(out$estimates$class, c("fitted", "partial"))
  expect_equal(out$estimates$converged, c(TRUE, TRUE))
  expect_equal(nrow(out$hyper), 2L)
  expect_equal(out$extra, "old__PROD__r0001")

  sub <- collect_simulation_results(dir, manifest = attr(tasks, "manifest")[1:2, ])
  expect_equal(sub$runs$class, c("fitted", "gate_skip"))
  expect_length(sub$extra, 6)
})

test_that("a rerun keeps the old result until the new one is written", {
  skip_on_os("windows")
  dir <- tempfile("simprev")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  mk <- function(label, run) list(label = label, output_file = file.path(dir, paste0(label, ".rds")),
                                  run = run, timeout_secs = 60)
  tasks <- list(mk("bad", function(task) stop("no")))
  saveRDS(list(old = TRUE), tasks[[1]]$output_file)
  suppressMessages(run_simulation_tasks(tasks, reserve_cores = 4))
  expect_match(readRDS(tasks[[1]]$output_file)$error, "task function failed")
  expect_true(readRDS(paste0(tasks[[1]]$output_file, ".prev"))$old)
})

test_that("a forced model runs no gate and a finished task clears its leftovers", {
  dir <- tempfile("simforce")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  pool <- data.frame(type = c(1L, 3L, 4L), n = c(20L, 50L, 30L))
  cell <- simulation_cell("lognormal", phi0 = 0.4, pool = pool, name = "ln")
  seen <- new.env()
  local_mocked_bindings(
    production_fit_plan = function(...) stop("gate called"),
    fit_with_escalation = function(stan_data, stan_model, ...) {
      seen$model <- stan_model
      list(fit = NULL, converged = TRUE, tier_label = "sim", tiers_tried = data.frame(a = 1),
           runtime_secs = 1)
    },
    evaluate_fit = function(fit, dist_name, truth, ..., summary_type = NULL) {
      seen$summary_type <- summary_type
      list(estimates = data.frame(), hyper = data.frame(), diagnostics = data.frame(max_rhat = 1))
    })
  task <- simulation_tasks(cell, 1, simulation_method("HIER", family = "burr", model = "hier"),
                           list(hier = "h", shared = "s"), dir)[[1]]
  file.create(paste0(task$output_file, c(".partial", ".prev")))
  res <- .run_simulation_task(task)
  expect_equal(res$status, "fitted")
  expect_equal(res$fingerprint, task$fingerprint)
  expect_equal(res$diagnostics$model, "hier")
  expect_true(is.na(res$diagnostics$burr_fallback))
  expect_equal(seen$model, "h")
  expect_true(all(seen$summary_type %in% c(1L, 3L, 4L)))
  expect_false(any(file.exists(paste0(task$output_file, c(".partial", ".prev")))))

  expect_false(is.null(res$fit_key))
  expect_true(is.na(res$diagnostics$copied_from))

  # a second method that ends in the same fit copies the stored result
  saveRDS(res, task$output_file)
  twin <- task
  twin$method <- simulation_method("HIER2", family = "burr", model = "hier")
  twin$output_file <- sub("HIER", "HIER2", task$output_file, fixed = TRUE)
  seen$model <- NULL
  copy <- .run_simulation_task(twin)
  expect_null(seen$model)
  expect_equal(copy$method, "HIER2")
  expect_equal(copy$diagnostics$copied_from, "HIER")
  expect_equal(copy$fit_key, res$fit_key)
  # another replicate, another model or an unfinished fit is not copied
  other <- twin; other$replicate <- 2L; other$seed <- 2L
  other$output_file <- sub("r0001", "r0002", twin$output_file, fixed = TRUE)
  expect_true(is.na(.run_simulation_task(other)$diagnostics$copied_from))
  part <- res; part$diagnostics$timed_out <- TRUE
  saveRDS(part, task$output_file)
  expect_true(is.na(.run_simulation_task(twin)$diagnostics$copied_from))
  unlink(task$output_file)

  task$method <- simulation_method("SHARED", family = "burr", model = "shared")
  expect_equal(.run_simulation_task(task)$diagnostics$model, "shared")
  expect_equal(seen$model, "s")
  task$method <- simulation_method("PROD", family = "burr")
  expect_error(.run_simulation_task(task), "gate called")
})

test_that("the Burr XII barrier diagnostic follows the studies the penalty acts on", {
  # kappa as rstan::extract() returns it
  sims <- list(kappa = array(c(2, 2, 2)), phi0 = array(c(3, 3, 3)),
               phi_d = cbind(c(2.1, 3, 3), c(1, 1, 1), c(2.5, 2.2, 3)))
  type <- c(3L, 1L, 3L)
  # population product is 6, the type 3 studies fall below 4.5 in two draws
  expect_equal(.sim_near_barrier(sims, "burr", type), 2 / 3)
  expect_true(is.na(.sim_near_barrier(sims, "burr", c(1L, 1L, 4L))))
  expect_true(is.na(.sim_near_barrier(sims, "burr", NULL)))
  expect_true(is.na(.sim_near_barrier(sims, "weibull", type)))
  expect_error(.sim_near_barrier(sims, "burr", type[1:2]), "does not match")
  shared <- list(kappa = c(2, 2), phi = c(2.2, 3))
  expect_equal(.sim_near_barrier(shared, "burr", type), 0.5)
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

test_that("simulation_method() refuses a filtered method without the gate", {
  expect_error(simulation_method("X", filter = TRUE, gg_gate = FALSE), "gg_gate")
})
