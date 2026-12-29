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

test_that("the best scored fit survives repeated failed reruns", {
  skip_on_os("windows")
  dir <- tempfile("simprev")
  on.exit(unlink(dir, recursive = TRUE))
  pool <- data.frame(type = c(1L, 3L, 4L), n = c(20L, 50L, 30L))
  cell <- simulation_cell("lognormal", phi0 = 0.4, pool = pool, name = "ln")
  task <- simulation_tasks(cell, 1, simulation_method("PROD"), list(hier = "h", shared = "s"), dir)[[1]]
  scored <- function(rhat, timed_out, tiers = 1L, converged = FALSE) {
    list(cell = "ln", replicate = 1L, method = "PROD", family = "lognormal",
         fingerprint = task$fingerprint, status = "fitted",
         estimates = data.frame(target = "new_study", measure = "quantile", prob = 0.5, truth = 5, estimate = rhat),
         hyper = data.frame(parameter = "mu0", estimate = 1.8),
         diagnostics = data.frame(max_rhat = rhat, converged = converged, timed_out = timed_out, tiers_tried = tiers))
  }
  prev_file <- paste0(task$output_file, ".prev")
  run <- function(fun) {
    task$run <- fun
    suppressMessages(run_simulation_tasks(list(task), reserve_cores = 4))
  }
  collect <- function() collect_simulation_results(dir)

  saveRDS(scored(1.3, timed_out = TRUE), task$output_file)
  # two failed reruns in a row leave the partial fit as the backup
  for (i in 1:2) {
    run(function(task) stop("no"))
    expect_match(readRDS(task$output_file)$error, "task function failed")
    expect_equal(readRDS(prev_file)$diagnostics$max_rhat, 1.3)
    out <- collect()
    expect_equal(out$runs$class, "partial")
    expect_match(out$runs$last_failure, "task function failed")
    expect_equal(out$estimates$estimate, 1.3)
  }
  # a lost or unreadable primary file also falls back on it
  unlink(task$output_file)
  expect_equal(collect()$runs$class, "partial")
  expect_equal(collect()$runs$last_failure, "missing")
  writeLines("not an rds file", task$output_file)
  expect_equal(collect()$runs$class, "partial")
  # a backup of another design is not used
  other <- scored(1.3, timed_out = TRUE); other$fingerprint <- "other"
  saveRDS(other, prev_file)
  expect_equal(collect()$runs$class, "corrupt")
  saveRDS(scored(1.3, timed_out = TRUE), prev_file)

  # a second cut-off fit that is worse gives way to the backup
  run(function(task) scored(2.5, timed_out = TRUE))
  expect_equal(readRDS(task$output_file)$diagnostics$max_rhat, 1.3)
  expect_false(file.exists(prev_file))
  # a better one replaces it
  run(function(task) scored(1.1, timed_out = TRUE, tiers = 2L))
  expect_equal(readRDS(task$output_file)$diagnostics$max_rhat, 1.1)
  expect_false(file.exists(prev_file))
  # a finished fit replaces a cut-off one and clears the leftovers
  file.create(paste0(task$output_file, ".partial"))
  run(function(task) { file.create(paste0(task$output_file, ".partial")); scored(1.01, timed_out = FALSE, converged = TRUE) })
  expect_equal(collect()$runs$class, "fitted")
  expect_true(is.na(collect()$runs$last_failure))
  expect_false(any(file.exists(paste0(task$output_file, c(".partial", ".prev")))))
})

test_that("scored fits are ranked by convergence, tier and Rhat", {
  f <- function(conv, tiers, rhat) list(diagnostics = data.frame(converged = conv, tiers_tried = tiers, max_rhat = rhat))
  expect_true(.sim_better(f(TRUE, 1, 1.04), f(FALSE, 3, 1.06)))
  expect_true(.sim_better(f(FALSE, 2, 1.5), f(FALSE, 1, 1.2)))
  expect_true(.sim_better(f(FALSE, 1, 1.2), f(FALSE, 1, 1.5)))
  expect_false(.sim_better(f(FALSE, 1, 1.2), f(FALSE, 1, 1.2)))
  expect_false(.sim_better(list(), f(FALSE, 1, 1.2)))
  expect_true(.sim_better(f(FALSE, 1, 1.2), list()))
})

test_that("failed checks, an emptied list and an empty subset are told apart", {
  dir <- tempfile("simfilter")
  on.exit(unlink(dir, recursive = TRUE))
  pool <- data.frame(type = c(1L, 3L, 4L), n = c(20L, 50L, 30L))
  cell <- simulation_cell("lognormal", phi0 = 0.4, pool = pool, name = "ln")
  methods <- list(simulation_method("FILT", filter = TRUE), simulation_method("I", subset = "I"))
  models <- list(hier = "h", shared = "s")
  tasks <- simulation_tasks(cell, 1:3, methods, models, dir)
  filt <- Filter(function(t) t$method$name == "FILT", tasks)

  local_mocked_bindings(production_filter = function(datasets, ...) list(datasets = NULL, failed = c("weibull", "burr")))
  err <- .run_simulation_task(filt[[1]])
  expect_equal(err$status, "filter_error")
  expect_match(err$reason, "weibull, burr")
  local_mocked_bindings(production_filter = function(datasets, ...) list(datasets = list(), failed = character(0)))
  empty <- .run_simulation_task(filt[[2]])
  expect_equal(empty$status, "filtered_empty")
  local_mocked_bindings(dataset_format_group = function(d) "S")
  none <- .run_simulation_task(Filter(function(t) t$method$name == "I", tasks)[[1]])
  expect_equal(none$status, "no_datasets")

  expect_equal(.sim_result_class(err), "filter_error")
  expect_equal(.sim_result_class(list(status = "filter_failed")), "filter_error")
  expect_equal(.sim_result_class(empty), "no_fit")
  expect_equal(.sim_result_class(none), "no_fit")

  saveRDS(err, filt[[1]]$output_file)
  saveRDS(empty, filt[[2]]$output_file)
  saveRDS(none, Filter(function(t) t$method$name == "I", tasks)[[1]]$output_file)
  runs <- collect_simulation_results(dir)$runs
  runs <- runs[!runs$class == "missing", ]
  expect_setequal(paste(runs$class, runs$status), c("filter_error filter_error", "no_fit filtered_empty", "no_fit no_datasets"))
  expect_match(runs$reason[runs$class == "filter_error"], "checks failed for weibull, burr")
  # only the failed checks are run again
  again <- simulation_tasks(cell, 1:3, methods, models, dir, retry_errors = TRUE)
  expect_length(again, 4)
  expect_true(filt[[1]]$label %in% vapply(again, `[[`, "", "label"))
  expect_false(filt[[2]]$label %in% vapply(again, `[[`, "", "label"))
  expect_length(simulation_tasks(cell, 1:3, methods, models, dir), 3)
})

test_that("a fingerprint does not depend on the other methods of the call", {
  pool <- data.frame(type = c(1L, 3L, 4L), n = c(20L, 50L, 30L))
  cell <- simulation_cell("lognormal", phi0 = 0.4, pool = pool, name = "ln")
  PROD <- simulation_method("PROD"); ORIG <- simulation_method("ORIG", model = "orig")
  HIER <- simulation_method("HIER", model = "hier"); SHARED <- simulation_method("SHARED", model = "shared")
  fp <- function(methods, models) {
    dir <- tempfile("simfp"); on.exit(unlink(dir, recursive = TRUE))
    m <- attr(simulation_tasks(cell, 1, methods, models, dir), "manifest")
    stats::setNames(m$fingerprint, m$method)
  }
  models <- list(hier = "h", shared = "s", orig = "o")
  alone <- fp(list(PROD), models)
  all4 <- fp(list(ORIG, SHARED, HIER, PROD), models)
  expect_equal(all4[["PROD"]], alone[["PROD"]])
  expect_equal(fp(list(PROD, ORIG), models)[["ORIG"]], all4[["ORIG"]])
  # a model a method cannot reach leaves it alone, one it can reach does not
  new_orig <- fp(list(ORIG, SHARED, HIER, PROD), list(hier = "h", shared = "s", orig = "o2"))
  expect_equal(new_orig[c("PROD", "HIER", "SHARED")], all4[c("PROD", "HIER", "SHARED")])
  expect_false(new_orig[["ORIG"]] == all4[["ORIG"]])
  new_shared <- fp(list(ORIG, SHARED, HIER, PROD), list(hier = "h", shared = "s2", orig = "o"))
  expect_equal(new_shared[c("HIER", "ORIG")], all4[c("HIER", "ORIG")])
  expect_false(new_shared[["PROD"]] == all4[["PROD"]])
  expect_false(new_shared[["SHARED"]] == all4[["SHARED"]])
  # a stored result stays usable when a comparator is added
  dir <- tempfile("simfp2"); on.exit(unlink(dir, recursive = TRUE))
  t1 <- simulation_tasks(cell, 1, PROD, models, dir)[[1]]
  saveRDS(list(cell = "ln", replicate = 1L, method = "PROD", family = "lognormal",
               fingerprint = t1$fingerprint, status = "skipped", reason = "x"), t1$output_file)
  expect_equal(vapply(simulation_tasks(cell, 1, list(PROD, ORIG), models, dir), function(t) t$method$name, ""), "ORIG")
})

test_that("the LOO of a fit comes with a status that explains a gap", {
  ll <- matrix(rnorm(200 * 9, -3, 0.1), 200, 9)
  local_mocked_bindings(extract = function(fit, pars) list(log_lik = fit), .package = "rstan")
  ok <- .sim_loo(ll, c("a", "b", "c"))
  expect_equal(ok$loo$dataset, c("a", "b", "c"))
  expect_equal(ok$status$loo_status, "ok")
  expect_equal(c(ok$status$loo_n_expected, ok$status$loo_n_observed, ok$status$loo_n_bad_k), c(3, 3, 0))
  bad <- .sim_loo(ll, c("a", "b"))
  expect_null(bad$loo)
  expect_equal(bad$status$loo_status, "failed")
  expect_match(bad$status$loo_error, "three terms")
  expect_equal(c(bad$status$loo_n_expected, bad$status$loo_n_observed), c(2, 0))
  ll[1:3, 1:3] <- -60
  expect_equal(.sim_loo(ll, c("a", "b", "c"))$status$loo_status, "high_k")
  off <- .sim_loo(ll, c("a", "b", "c"), compute = FALSE)
  expect_null(off$loo)
  expect_equal(off$status$loo_status, "not_computed")
})


test_that("a forced model runs no gate and identical fits are shared", {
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
  res <- .run_simulation_task(task)
  expect_equal(res$status, "fitted")
  expect_equal(res$fingerprint, task$fingerprint)
  expect_equal(res$diagnostics$model, "hier")
  expect_true(is.na(res$diagnostics$burr_fallback))
  expect_equal(seen$model, "h")
  expect_true(all(seen$summary_type %in% c(1L, 3L, 4L)))
  expect_equal(res$diagnostics$loo_status, "failed")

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
