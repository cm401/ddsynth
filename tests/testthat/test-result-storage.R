# Resume and storage helpers behind fit_corpus_parallel() and main_analysis.R.

ds <- list(a = list(median = 5, Q1 = 4, Q3 = 7, n = 20), b = list(mean = 6, sd = 2, n = 30))

test_that("atomic save round-trips, overwrites and leaves no temporary file", {
  dir <- tempfile(); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
  f <- file.path(dir, "x.rds")
  .save_rds_atomic(1, f); .save_rds_atomic(2, f)
  expect_equal(readRDS(f), 2)
  expect_equal(list.files(dir), "x.rds")
})

test_that("missing and truncated files are read as errors", {
  f <- tempfile(fileext = ".rds"); on.exit(unlink(f))
  expect_match(.read_rds_safe(f)$error, "no output file")
  saveRDS(rnorm(1e4), f)
  writeBin(readBin(f, "raw", 2000), f)
  expect_match(.read_rds_safe(f)$error, "unreadable")
})

test_that("stored results are reused only for the same data and without errors", {
  ok <- list(fit = 1, datasets = ds, stan_data = list(tau_half_normal_scale = 1))
  changed <- ds; changed$a$median <- 6
  expect_true(.result_is_current(ok, ds))
  expect_false(.result_is_current(ok, changed))
  expect_false(.result_is_current(ok, ds["a"]))
  expect_false(.result_is_current(NULL, ds))
  expect_false(.result_is_current(list(fit = NULL, datasets = ds), ds))
  expect_false(.result_is_current(list(error = "timed out"), ds))
  expect_true(.result_is_current(list(error = "timed out"), ds, retry_failed = FALSE))
  expect_false(.result_is_current(list(error = "x", datasets = ds), changed, retry_failed = FALSE))
})

test_that("stored results and checks can be tied to the Stan model version", {
  ok <- list(fit = 1, datasets = ds, model_md5 = "new", stan_data = list(tau_half_normal_scale = 1))
  expect_true(.result_is_current(ok, ds, model_md5 = c("new", "other")))
  expect_false(.result_is_current(ok, ds, model_md5 = "newer"))
  expect_false(.result_is_current(list(fit = 1, datasets = ds), ds, model_md5 = "new"))
  expect_false(.result_is_current(list(skipped = TRUE, datasets = ds), ds, model_md5 = "new"))
  chk <- list(mom_consistency = data.frame(dataset = c("a", "b")), datasets = ds)
  expect_false(.checks_are_current(chk, ds, model_md5 = "new"))
  now <- c(chk, model_md5 = "new", checks_version = .CHECKS_VERSION)
  expect_true(.checks_are_current(now, ds, model_md5 = "new"))
  # made with the same model but older check rules
  expect_false(.checks_are_current(c(chk, model_md5 = "new"), ds, model_md5 = "new"))
})

test_that("cached checks are tied to the datasets they were computed from", {
  chk <- list(mom_consistency = data.frame(dataset = c("a", "b")), datasets = ds["a"])
  changed <- ds; changed$a$median <- 6
  expect_true(.checks_are_current(chk, ds))
  expect_false(.checks_are_current(chk, changed))
  expect_false(.checks_are_current(chk, c(ds, list(z = ds$a))))
  expect_false(.checks_are_current(list(datasets = ds), ds))   # cached failure
  expect_false(.checks_are_current(NULL, ds))
  # a change to a dataset the filter removed is seen via input_datasets
  chk$input_datasets <- ds
  changed_b <- ds; changed_b$b$mean <- 9
  expect_true(.checks_are_current(chk, ds))
  expect_false(.checks_are_current(chk, changed_b))
})

test_that("fit_corpus_parallel() records timeouts and replaces old files", {
  skip_on_cran(); skip_on_os("windows")
  f <- tempfile(fileext = ".rds"); on.exit(unlink(f))
  saveRDS(list(fit = "old"), f)
  # stands in for a stuck fit
  local_mocked_bindings(fit_with_escalation = function(...) Sys.sleep(60))
  seen <- NULL
  suppressMessages(fit_corpus_parallel(
    list(list(label = "t", datasets = ds, dist_name = "lognormal", stan_model = NULL, output_file = f)),
    task_timeout_secs = 1, on_complete = function(task, result) seen <<- result
  ))
  expect_match(seen$error, "timed out")
  expect_match(readRDS(f)$error, "timed out")
  expect_identical(readRDS(f)$datasets, ds)
})

test_that("entries of the secondary scripts are tied to their run key", {
  key <- list(datasets = ds, model_md5 = "m", settings = list(iter = 2000))
  expect_true(.run_is_current(list(fit = 1, run_key = key), key))
  expect_true(.run_is_current(list(identical_likelihood = TRUE, run_key = key), key))
  expect_false(.run_is_current(list(fit = NULL, run_key = key), key))
  expect_false(.run_is_current(list(fit = 1), key))
  expect_false(.run_is_current(NULL, key))
  expect_false(.run_is_current(list(fit = 1, run_key = key), replace(key, "model_md5", "new")))
})

test_that("the headline uses the datasets that every family keeps", {
  d <- c(ds, list(c = ds$a, e = ds$b))
  local_mocked_bindings(should_attempt_gg = function(datasets, ...) length(datasets) >= 3)
  common <- function(...) names(.common_filtered_datasets(d, list(...)))
  expect_equal(common(lognormal = d[-1], burr = d[-3]), c("b", "e"))
  # generalised gamma counts only when it would be fitted
  expect_equal(common(lognormal = d, gengamma = d[-2]), c("a", "c", "e"))
  expect_equal(common(lognormal = d[1:2], gengamma = d[3]), c("a", "b"))
  expect_equal(common(lognormal = d, gengamma = d[1:2]), names(d))
  expect_null(.common_filtered_datasets(d, list(lognormal = d, gengamma = NULL)))
  expect_null(.common_filtered_datasets(d, list(lognormal = d, burr = NULL)))
  expect_length(.common_filtered_datasets(d, list(lognormal = d[1], burr = d[2])), 0)
})

test_that("an unknown core count means one fit at a time", {
  local_mocked_bindings(detectCores = function(...) NA_integer_, .package = "parallel")
  expect_message(fit_corpus_parallel(list()), "one fit at a time")
})

test_that("a timeout keeps the best tier that finished", {
  skip_on_cran(); skip_on_os("windows")
  f <- tempfile(fileext = ".rds"); on.exit(unlink(c(f, paste0(f, ".partial"))))
  local_mocked_bindings(fit_with_escalation = function(..., on_tier) {
    on_tier(list(fit = "tier 1", tier_label = "cheap", max_rhat = 1.2, converged = FALSE))
    Sys.sleep(60)
  })
  seen <- NULL
  suppressMessages(fit_corpus_parallel(
    list(list(label = "t", datasets = ds, dist_name = "lognormal", stan_model = NULL,
              output_file = f, timeout_secs = 2)),
    on_complete = function(task, result) seen <<- result
  ))
  expect_equal(seen$fit, "tier 1")
  expect_true(seen$timed_out)
  expect_false(seen$converged)
  expect_false(file.exists(paste0(f, ".partial")))
  # retried like any other failure
  expect_false(.result_is_current(seen, ds))
  expect_true(.result_is_current(seen, ds, retry_failed = FALSE))
})

test_that("the forked pool returns results in order and survives failures", {
  skip_on_cran(); skip_on_os("windows")
  out <- .run_forked_pool(5, function(i) {
    if (i == 2) Sys.sleep(60)
    if (i == 3) stop("x")
    i * 10
  }, workers = 3, timeout_secs = 2)
  expect_equal(out, list(10, NULL, NULL, 40, 50))
  expect_equal(.run_forked_pool(0, identity), list())
})

test_that("generalised gamma checks are skipped only when it cannot be fitted", {
  d <- c(ds, list(c = ds$a, e = ds$b))
  local_mocked_bindings(should_attempt_gg = function(datasets, ...) length(datasets) >= 3)
  expect_true(.gg_checks_needed(d, list(lognormal = d, burr = d[-1])))
  expect_false(.gg_checks_needed(d, list(lognormal = d[1:2], burr = d)))
  expect_false(.gg_checks_needed(d, list(lognormal = d[1], burr = d[2])))
  # a family whose checks failed leaves the question open
  expect_true(.gg_checks_needed(d, list(lognormal = d, burr = NULL)))
})

test_that("fits are started with the most expensive first", {
  task <- function(dist, n) list(dist_name = dist, datasets = rep(ds, length.out = n))
  tasks <- list(task("lognormal", 4), task("gamma", 4), task("burr", 20), task("weibull", 4))
  expect_equal(.longest_first(tasks), c(3, 2, 4, 1))
  expect_equal(.longest_first(list()), integer(0))
})

test_that("starting values depend only on the seed", {
  sd_obj <- prepare_stan_data_from_datasets(ds, dist_type = 1)
  set.seed(9); before <- runif(1); set.seed(9)
  a <- .prior_inits(sd_obj, chains = 3, seed = 5)
  expect_equal(runif(1), before)
  expect_equal(a, .prior_inits(sd_obj, chains = 3, seed = 5))
  expect_length(a, 3)
  expect_false(identical(a[[1]], a[[2]]))
  expect_equal(length(a[[1]]$loc_d_raw), 2)
  expect_equal(dim(a[[1]]$beta_loc), 0L)
})

test_that("a stored fit is not reused when a prior override has changed", {
  ds <- list(a = list(n = 5))
  ok <- list(fit = 1, datasets = ds, stan_data = list(tau_half_normal_scale = 0.5))
  expect_true(.result_is_current(ok, ds, custom_priors = list(tau_half_normal_scale = 0.5)))
  expect_false(.result_is_current(ok, ds, custom_priors = list(tau_half_normal_scale = 0.3)))
  expect_false(.result_is_current(list(fit = 1, datasets = ds), ds,
                                  custom_priors = list(tau_half_normal_scale = 0.5)))
  # a fit stored under the earlier default prior, with or without the field
  expect_false(.result_is_current(list(fit = 1, datasets = ds, stan_data = list(tau_half_normal_scale = 0)), ds))
  expect_false(.result_is_current(list(fit = 1, datasets = ds, stan_data = list(n_datasets = 1)), ds))
  expect_false(.result_is_current(list(fit = 1, datasets = ds), ds))
  expect_true(.result_is_current(list(fit = 1, datasets = ds, stan_data = list(n_datasets = 1)), ds,
                                 custom_priors = list(tau_half_normal_scale = 0)))
  expect_true(.result_is_current(list(fit = 1, datasets = ds, stan_data = list(tau_half_normal_scale = 1)), ds))
  expect_true(.result_is_current(list(fit = 1, datasets = ds, stan_data = list(tau_half_normal_scale = 0)), ds,
                                 custom_priors = list(tau_half_normal_scale = 0)))
})

test_that("a skip marker is current only while its family is on the forced list", {
  ds <- list(a = list(n = 5))
  forced <- list(skipped = TRUE, reason = "force_skip", datasets = ds)
  gate <- list(skipped = TRUE, reason = "identifiability_heuristic", datasets = ds)
  fitted <- list(fit = 1, datasets = ds)
  expect_true(.result_is_current(forced, ds, force_skip = TRUE))
  expect_true(.result_is_current(forced, ds, force_skip = TRUE, model_md5 = "new",
                                 custom_priors = list(tau_half_normal_scale = 0.5)))
  # taken off the list, the family is fitted again
  expect_false(.result_is_current(forced, ds))
  # put on the list, a stored fit or gate skip gives way to the marker
  expect_false(.result_is_current(fitted, ds, force_skip = TRUE))
  expect_false(.result_is_current(gate, ds, force_skip = TRUE))
  # a gate skip is decided again on every run
  expect_false(.result_is_current(gate, ds))
  expect_false(.result_is_current(forced, list(a = list(n = 6)), force_skip = TRUE))
})

test_that("temporary files of a finished child are removed, and only those", {
  t0 <- Sys.time()
  mk <- function(name) { f <- file.path(tempdir(), name); file.create(f); f }
  own <- mk("file1abcdeadbeef.so"); own2 <- mk("file1abc00")
  longer <- mk("file1abcd1234.so")       # child 0x1abcd is still running
  other <- mk("file2abc1234.so")
  old <- mk("file1abc9999"); Sys.setFileTime(old, t0 - 3600)
  on.exit(unlink(c(own, own2, longer, other, old)))
  .clean_child_temp(as.character(0x1abc), t0, running = as.character(c(0x1abc, 0x1abcd, 0x2abc)))
  expect_false(any(file.exists(c(own2))))
  expect_true(all(file.exists(c(longer, other, old))))
  # the name of the first file also starts with the longer id, so it is kept
  expect_true(file.exists(own))
  .clean_child_temp(as.character(0x1abc), t0, running = character(0))
  expect_false(file.exists(own))
  expect_true(file.exists(old))
})
