# Simulation study, evaluation and runner (POINT2_SIMULATION_DESIGN.md
# sections 5, 9 and 12).

.SIM_LEVELS <- c(0.5, 0.8, 0.95)

# First tier for simulated data, the setting the budget was measured at.
.SIM_FIRST_TIER <- list(label = "sim", chains = 4, iter = 2000, warmup = 1000,
                        control = list(adapt_delta = 0.9, max_treedepth = 10))

# Seconds of a task's time limit kept back for scoring the fit.
.SIM_SCORE_SECS <- 180

# Part of every task fingerprint. Raise it when the R code for generation,
# priors, fitting or scoring changes, which the fingerprint cannot see.
.SIM_VERSION <- 5L

# Upper end of the Burr XII moment penalty in the Stan models (kappa * phi).
.SIM_BARRIER_END <- 4.5

# Result classes that 'retry_errors' runs again.
.SIM_RETRY <- c("error", "timeout", "partial", "corrupt", "filter_error")

# Classes of a result that holds a scored fit.
.SIM_SCORED <- c("fitted", "budget_stop", "partial")

# One row of point estimate and central intervals from per-draw values.
.sim_summarise_draws <- function(x, levels = .SIM_LEVELS) {
  out <- data.frame(estimate = stats::median(x, na.rm = TRUE), mean = mean(x, na.rm = TRUE))
  for (lv in levels) {
    q <- stats::quantile(x, c((1 - lv) / 2, (1 + lv) / 2), na.rm = TRUE, names = FALSE)
    out[[paste0("lo", 100 * lv)]] <- q[1]
    out[[paste0("hi", 100 * lv)]] <- q[2]
  }
  out
}

# Scores per-draw CDFs on grid x against true quantiles. Quantiles are the
# crossings used for Table 1. Exceedance is 1 - CDF at each true quantile, so
# its truth is 1 - p.
.sim_score_cdf <- function(cdf_mat, x, truth, probs, levels = .SIM_LEVELS) {
  quant <- lapply(seq_along(probs), function(j) {
    draws <- .cdf_crossings(cdf_mat, x, probs[j])
    cbind(data.frame(measure = "quantile", prob = probs[j], truth = truth[[j]]),
          .sim_summarise_draws(draws, levels),
          off_grid = mean(cdf_mat[, ncol(cdf_mat)] < probs[j], na.rm = TRUE))
  })
  exceed <- lapply(seq_along(probs), function(j) {
    col <- match(truth[[j]], x)
    if (is.na(col)) stop("each true quantile must be a point of the grid.", call. = FALSE)
    cbind(data.frame(measure = "exceedance", prob = probs[j], truth = 1 - probs[j]),
          .sim_summarise_draws(1 - cdf_mat[, col], levels), off_grid = 0)
  })
  do.call(rbind, c(quant, exceed))
}

# Posterior summaries of the hyperparameters, by exact name.
.sim_hyper <- function(sims, has_kappa = TRUE) {
  pars <- intersect(c("mu0", "tau", "phi", "phi0", "omega", if (has_kappa) "kappa"), names(sims))
  do.call(rbind, lapply(pars, function(p) {
    q <- stats::quantile(sims[[p]], c(0.025, 0.5, 0.975), names = FALSE)
    data.frame(parameter = p, estimate = q[2], lo95 = q[1], hi95 = q[3])
  }))
}

# Share of draws in which the Burr XII moment penalty is active. It acts on
# kappa times the dispersion of each mean and SD study, so it is NA without one.
.sim_near_barrier <- function(sims, dist_name, summary_type) {
  if (dist_name != "burr" || is.null(summary_type) || !any(summary_type == 3L)) return(NA_real_)
  phi_d <- sims[["phi_d"]]
  if (is.null(phi_d)) return(mean(sims[["kappa"]] * sims[["phi"]] < .SIM_BARRIER_END))
  if (ncol(phi_d) != length(summary_type)) stop("'summary_type' does not match the fit.", call. = FALSE)
  # extract() returns kappa as a one-dimensional array
  kc <- as.vector(sims[["kappa"]]) * phi_d[, summary_type == 3L, drop = FALSE]
  mean(apply(kc, 1L, min) < .SIM_BARRIER_END)
}

#' Score one fit against the truth of its simulation cell
#'
#' Computes the predictive quantiles and exceedance probabilities reported in
#' Table 1, with 50, 80 and 95 percent intervals, for each prediction target
#' that has a truth. Nothing from the fit is kept beyond these summaries.
#'
#' @param fit A `stanfit`.
#' @param dist_name Fitted family, as in [production_fit_plan()].
#' @param truth Named list of true quantiles, one numeric vector per target
#'   (`"new_study"`, `"observed"`), each of the length of `probs`.
#' @param probs Probabilities of the quantiles.
#' @param n_draws,L Posterior draws and study-level draws per posterior draw,
#'   as in [compute_predictive_cdf()].
#' @param seed Seed for the predictive draws.
#' @param summary_type Summary types of the fitted studies, for the Burr XII
#'   barrier diagnostic. `NULL` leaves that diagnostic `NA`.
#'
#' @return A list with `estimates` (one row per target, measure and
#'   probability), `hyper` (posterior summaries of the hyperparameters) and
#'   `diagnostics` (one row).
#' @export
evaluate_fit <- function(fit, dist_name, truth, probs = c(0.5, 0.95, 0.99),
                         n_draws = 4000L, L = 250L, seed = 1L, summary_type = NULL) {
  dist_name <- match.arg(dist_name, names(.SIM_DIST))
  if (!is.list(truth) || is.null(names(truth)) ||
      !all(names(truth) %in% c("new_study", "observed"))) {
    stop("'truth' must be a list named by target, 'new_study' or 'observed'.", call. = FALSE)
  }
  if (any(lengths(truth) != length(probs))) {
    stop("each element of 'truth' needs one value per probability.", call. = FALSE)
  }

  estimates <- do.call(rbind, lapply(names(truth), function(target) {
    tq <- as.numeric(truth[[target]])
    x <- sort(unique(c(.quantile_grid(2 * max(tq), 300L, 40L), tq)))
    # the observed target has one study-level value per draw
    cdf <- .with_seed(seed, compute_predictive_cdf(
      fit, .DIST_CDF_NAME[[dist_name]], x_seq = x, n_draws = n_draws,
      L = if (target == "observed") 1L else L, target = target))
    cbind(target = target, .sim_score_cdf(cdf$cdf_mat, x, tq, probs))
  }))
  rownames(estimates) <- NULL

  sims <- rstan::extract(fit)
  s <- rstan::summary(fit)$summary
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  phi <- if (!is.null(sims[["phi0"]])) sims[["phi0"]] else sims[["phi"]]
  barrier <- .sim_near_barrier(sims, dist_name, summary_type)
  diagnostics <- data.frame(
    max_rhat = max(s[, "Rhat"], na.rm = TRUE),
    min_ess = min(s[, "n_eff"], na.rm = TRUE),
    divergences = sum(vapply(sp, function(z) sum(z[, "divergent__"]), numeric(1))),
    draws = sum(vapply(sp, nrow, integer(1))),
    # share of draws with a mean and SD study inside the Burr XII penalty
    near_barrier = barrier,
    # the same for the population dispersion, whether or not a penalty applies
    near_barrier_pop = if (dist_name == "burr") mean(sims[["kappa"]] * phi < .SIM_BARRIER_END) else NA_real_
  )
  list(estimates = estimates, hyper = .sim_hyper(sims, dist_name %in% c("burr", "gengamma")), diagnostics = diagnostics)
}

#' Fitting methods of the simulation study
#'
#' Describes how one method treats a replicate, for [simulation_tasks()].
#'
#' @param name Label of the method, used in file names and results.
#' @param family Fitted family. `NULL` fits the family that generated the data.
#' @param subset `"F"` fits all studies, `"I"` and `"S"` only those of that
#'   format group ([dataset_format_group()]).
#' @param filter Run [production_filter()] first, as the headline analysis.
#' @param model `"plan"` follows [production_fit_plan()], `"hier"` and
#'   `"shared"` force the dispersion model, `"orig"` fits the model of the
#'   submitted paper ([compile_original_model()]).
#' @param custom_priors Passed to [prepare_stan_data_from_datasets()].
#'
#' @return A list of class `simulation_method`.
#' @export
simulation_method <- function(name = "PROD", family = NULL, subset = c("F", "I", "S"),
                              filter = FALSE, model = c("plan", "hier", "shared", "orig"),
                              custom_priors = list()) {
  if (!is.character(name) || length(name) != 1L || !grepl("^[A-Za-z0-9+-]+$", name)) {
    stop("'name' must be one word of letters, digits, '+' or '-'.", call. = FALSE)
  }
  if (!is.null(family)) family <- match.arg(family, names(.SIM_DIST))
  structure(list(name = name, family = family, subset = match.arg(subset), filter = isTRUE(filter),
                 model = match.arg(model), custom_priors = custom_priors),
            class = "simulation_method")
}

#' Compile the model of the submitted paper
#'
#' The Stan file of the `main` branch at the time of submission, kept unchanged
#' in `inst/stan/original`. Used only as the ORIG arm of the simulation study.
#'
#' @return A compiled `stanmodel` object.
#' @export
compile_original_model <- function() {
  stan_file <- system.file("stan", "original", "hierarchical_data_synthesis_summary_stats_main.stan",
                           package = "ddsynth")
  if (!nzchar(stan_file)) stop("The original Stan model file was not found.", call. = FALSE)
  rstan::stan_model(stan_file)
}

# Data for the original model, which cannot take a value or bound of zero.
# Zeros are moved to 0.1 days, as the submitted analysis coded same-day onset.
.orig_stan_data <- function(stan_data, zero = 0.1) {
  os <- stan_data$summary_type %in% 1:2
  for (f in c("obs_stat1", "obs_stat2", "obs_stat3")) stan_data[[f]][os & stan_data[[f]] == 0] <- zero
  if (stan_data$n_freq_total > 0) {
    type <- rep(stan_data$summary_type, stan_data$freq_len)
    stan_data$freq_value[type == 4 & stan_data$freq_value == 0] <- zero
    # a zero lower bound gives the Burr XII CDF a NaN gradient in that model
    stan_data$freq_upper[type == 5 & stan_data$freq_upper == 0] <- zero
    stan_data$freq_lower[type == 5 & stan_data$freq_lower == 0] <- zero
  }
  stan_data
}

# Result of a task that ended before a fit could be scored.
.sim_no_fit <- function(task, status, ...) {
  c(list(cell = task$cell$name, replicate = task$replicate, method = task$method$name,
         family = task$family, fingerprint = task$fingerprint, status = status), list(...))
}

# md5 of an R object. The serialisation header holds the R version, so it is
# left out.
.sim_md5 <- function(x) {
  tmp <- tempfile()
  on.exit(unlink(tmp), add = TRUE)
  writeBin(serialize(x, NULL, version = 2)[-(1:14)], tmp)
  unname(tools::md5sum(tmp))
}

# Identifies everything that decides the result of a cell and method, apart
# from the replicate. Models enter through their Stan code.
.sim_fingerprint <- function(cell, method, family, probs, model_ids) {
  .sim_md5(list(version = .SIM_VERSION, cell = unclass(cell), method = unclass(method),
                family = family, probs = probs, levels = .SIM_LEVELS, first_tier = .SIM_FIRST_TIER,
                models = model_ids))
}

.sim_model_id <- function(m) .sim_md5(if (inherits(m, "stanmodel")) m@model_code else m)

# One class per stored result, used for scheduling and for collection.
# "partial" is a fit cut off by the time limit and scored at an earlier tier,
# "budget_stop" one that ended the ladder early by itself.
.sim_result_class <- function(r) {
  if (!is.list(r)) return("corrupt")
  if (!is.null(r$error)) {
    return(if (grepl("^unreadable|^no output", r$error)) "corrupt" else
      if (grepl("timed out", r$error)) "timeout" else "error")
  }
  if (is.null(r$status)) return("corrupt")
  if (r$status == "skipped") return("gate_skip")
  # "filter_failed" is the status written before the two cases were told apart
  if (r$status %in% c("filter_error", "filter_failed")) return("filter_error")
  if (r$status != "fitted") return("no_fit")
  d <- r$diagnostics
  if (isTRUE(d$timed_out)) return("partial")
  if (identical(as.character(d$stopped), "time budget")) "budget_stop" else "fitted"
}

# Text columns are read as text, so a fingerprint of digits stays one.
.sim_read_manifest <- function(file) {
  utils::read.csv(file, stringsAsFactors = FALSE,
                  colClasses = c(label = "character", cell = "character", method = "character",
                                 replicate = "integer", family = "character", fingerprint = "character"))
}

# Adds the rows of a task list to the manifest of its folder. A label that is
# already there with another fingerprint belongs to a different design.
.sim_write_manifest <- function(manifest, out_dir) {
  file <- file.path(out_dir, "manifest.csv")
  if (file.exists(file)) {
    old <- .sim_read_manifest(file)
    both <- merge(old, manifest, by = "label", suffixes = c(".old", ".new"))
    clash <- both$label[both$fingerprint.old != both$fingerprint.new]
    if (length(clash) > 0L) {
      stop(length(clash), " task(s) in '", out_dir, "' were set up for a different design, first ",
           clash[1], ". Use a new folder.", call. = FALSE)
    }
    manifest <- rbind(old, manifest[!manifest$label %in% old$label, names(old)])
  }
  tmp <- paste0(file, ".tmp", Sys.getpid())
  utils::write.csv(manifest, tmp, row.names = FALSE)
  file.rename(tmp, file)
  invisible(manifest)
}

# Pointwise LOO of a fit, one row per study, for stacking across the fits of
# one replicate, with a one-row status that says why it may be missing.
.sim_loo <- function(fit, dataset_names, compute = TRUE) {
  n <- length(dataset_names)
  status <- function(status, error = NA_character_, k = numeric(0)) {
    data.frame(loo_status = status, loo_error = error, loo_n_expected = n, loo_n_observed = length(k),
               loo_max_pareto_k = if (length(k) > 0L) max(k) else NA_real_,
               loo_n_bad_k = if (length(k) > 0L) sum(k > 0.7) else NA_integer_, stringsAsFactors = FALSE)
  }
  if (!compute) return(list(loo = NULL, status = status("not_computed")))
  tryCatch({
    ll <- .study_log_lik(rstan::extract(fit, "log_lik")$log_lik, dataset_names)
    lo <- suppressWarnings(loo::loo(ll))
    k <- unname(lo$diagnostics$pareto_k)
    if (nrow(lo$pointwise) != n) stop("LOO has ", nrow(lo$pointwise), " terms for ", n, " studies")
    list(loo = data.frame(dataset = dataset_names, elpd_loo = unname(lo$pointwise[, "elpd_loo"]),
                          pareto_k = k, stringsAsFactors = FALSE),
         status = status(if (any(k > 0.7)) "high_k" else "ok", k = k))
  }, error = function(e) list(loo = NULL, status = status("failed", conditionMessage(e))))
}

# Is result `a` a better scored fit than `b`? Converged first, then the fit
# that got further up the ladder, then the smaller Rhat.
.sim_better <- function(a, b) {
  key <- function(r) {
    d <- r$diagnostics
    if (is.null(d$tiers_tried) || is.null(d$max_rhat)) return(NA_real_)
    c(isTRUE(d$converged), d$tiers_tried, -d$max_rhat)
  }
  ka <- key(a); kb <- key(b)
  if (length(ka) != 3L || anyNA(ka)) return(FALSE)
  if (length(kb) != 3L || anyNA(kb)) return(TRUE)
  d <- (ka - kb)[ka != kb]
  length(d) > 0L && d[1] > 0
}

# A scored result of this task's design in `file`, or NULL.
.sim_scored_result <- function(file, fingerprint) {
  if (!file.exists(file)) return(NULL)
  r <- .read_rds_safe(file)
  if (.sim_result_class(r) %in% .SIM_SCORED && identical(r$fingerprint, fingerprint)) r else NULL
}

# Before a rerun, the stored scored fit becomes the backup. A failure marker
# never replaces a backup.
.sim_keep_backup <- function(task) {
  if (is.null(.sim_scored_result(task$output_file, task$fingerprint))) return(invisible(FALSE))
  file.copy(task$output_file, paste0(task$output_file, ".prev"), overwrite = TRUE)
}

# After a run, the backup goes once the new result is on disk and at least as
# good. A cut-off fit that is worse than the backup gives way to it. After a
# failure the backup stays.
.sim_settle_backup <- function(task) {
  prev_file <- paste0(task$output_file, ".prev")
  new <- .read_rds_safe(task$output_file)
  class <- .sim_result_class(new)
  if (class %in% c("error", "timeout", "corrupt", "filter_error")) return(invisible(class))
  unlink(paste0(task$output_file, ".partial"))
  prev <- .sim_scored_result(prev_file, task$fingerprint)
  if (class == "partial" && !is.null(prev) && .sim_better(prev, new)) {
    .save_rds_atomic(prev, task$output_file)
  }
  unlink(prev_file)
  invisible(class)
}

# A finished result of the same replicate and cell whose fit has the same key,
# so the same data, priors, model, seed and scoring. NULL if there is none.
.sim_twin_result <- function(task, fit_key) {
  own <- basename(task$output_file)
  files <- list.files(dirname(task$output_file), pattern = sprintf("__r%04d\\.rds$", task$replicate))
  files <- setdiff(files[startsWith(files, paste0(task$cell$name, "__"))], own)
  for (f in files) {
    r <- .read_rds_safe(file.path(dirname(task$output_file), f))
    if (.sim_result_class(r) == "fitted" && identical(r$fit_key, fit_key)) return(r)
  }
  NULL
}

# One simulation task, which generates, filters, plans, fits and scores, returning the
# compact result that the pool stores.
.run_simulation_task <- function(task) {
  t0 <- Sys.time()
  method <- task$method
  rep <- simulate_replicate(task$cell, task$seed)
  datasets <- rep$datasets
  if (method$subset != "F") {
    keep <- vapply(datasets, dataset_format_group, character(1)) == method$subset
    datasets <- datasets[keep]
    if (length(datasets) == 0L) return(.sim_no_fit(task, "no_datasets"))
  }
  n_subset <- length(datasets)

  if (method$filter) {
    filtered <- production_filter(datasets, task$models$hier, seed = task$seed, verbose = FALSE)
    # failed checks are an error to retry, an empty list is a result
    if (length(filtered$failed) > 0L || is.null(filtered$datasets)) {
      return(.sim_no_fit(task, "filter_error",
                         reason = paste("checks failed for", paste(filtered$failed, collapse = ", "))))
    }
    if (length(filtered$datasets) == 0L) return(.sim_no_fit(task, "filtered_empty"))
    datasets <- filtered$datasets
  }

  # only the production method chooses its model, a forced model has no plan
  plan <- if (method$model != "plan") list(burr_fallback = NA, shared_phi = method$model != "hier") else
    production_fit_plan(task$family, datasets, task$models$hier, task$models$shared)
  if (!is.null(plan$skip)) return(.sim_no_fit(task, "skipped", reason = plan$skip))
  # generalised gamma gate, recorded and not applied
  gg_gate <- if (task$family == "gengamma") should_attempt_gg(datasets, verbose = FALSE) else NA
  model_used <- if (method$model != "plan") method$model else if (plan$shared_phi) "shared" else "hier"
  stan_model <- task$models[[model_used]]

  stan_data <- prepare_stan_data_from_datasets(datasets, dist_type = .SIM_DIST[[task$family]],
                                               custom_priors = method$custom_priors)
  stan_data <- update_phi_prior(stan_data, datasets)
  if (model_used == "orig") stan_data <- .orig_stan_data(stan_data)

  # mean and SD studies generated without a fourth moment (Burr XII data only)
  st <- rep$studies[match(names(datasets), paste0("d", rep$studies$study)), ]
  n_no_moment4 <- if (task$cell$dist == "burr") sum(st$type == 3L & task$cell$kappa * st$phi <= 4) else NA_integer_

  # replicates of up to five studies are scored against both targets (design section 12.1)
  truth <- list(new_study = task$truth)
  if (length(datasets) <= 5L && method$subset == "F" && !method$filter) {
    truth$observed <- true_observed_quantiles(rep, task$probs)
  }
  # Methods that end in the same fit share it, e.g. PROD and a forced model.
  fit_key <- .sim_md5(list(.SIM_VERSION, stan_data, task$model_ids[[model_used]], task$family,
                           task$seed, task$probs, truth, .SIM_FIRST_TIER))
  twin <- .sim_twin_result(task, fit_key)
  if (!is.null(twin)) {
    twin$diagnostics$copied_from <- twin$method
    twin$diagnostics$burr_fallback <- plan$burr_fallback
    twin$diagnostics$gg_gate <- gg_gate
    twin$diagnostics$n_subset <- n_subset
    twin$diagnostics$n_no_moment4 <- n_no_moment4
    twin$diagnostics$total_secs <- as.numeric(Sys.time() - t0, units = "secs")
    twin$method <- method$name
    twin$fingerprint <- task$fingerprint
    return(twin)
  }
  score <- function(res, timed_out = FALSE) {
    scored <- evaluate_fit(res$fit, task$family, truth, probs = task$probs, seed = task$seed,
                           summary_type = if (model_used != "orig") stan_data$summary_type)
    loo <- .sim_loo(res$fit, names(datasets), compute = model_used != "orig")
    scored$diagnostics <- cbind(scored$diagnostics, loo$status, data.frame(
      converged = res$converged, tier = res$tier_label, tiers_tried = sum(!res$tiers_tried$restart %in% "before"),
      stopped = if (is.null(res$stopped)) NA_character_ else res$stopped, timed_out = timed_out,
      restarted = isTRUE(res$restarted),
      model = model_used, copied_from = NA_character_, burr_fallback = plan$burr_fallback, gg_gate = gg_gate,
      n_subset = n_subset, n_fitted = length(datasets), n_no_moment4 = n_no_moment4,
      fit_secs = if (is.null(res$runtime_secs)) NA_real_ else res$runtime_secs,
      total_secs = as.numeric(Sys.time() - t0, units = "secs")))
    c(list(cell = task$cell$name, replicate = task$replicate, method = method$name,
           family = task$family, fingerprint = task$fingerprint, fit_key = fit_key, status = "fitted",
           loo = loo$loo), scored)
  }
  # An unconverged tier is scored and kept, in case a later tier is cut off.
  # The fit stops early enough to leave time for scoring, net of the checks.
  partial_file <- paste0(task$output_file, ".partial")
  res <- fit_with_escalation(
    stan_data, stan_model, seed = task$seed, init = "prior", verbose = FALSE,
    time_budget_secs = task$timeout_secs - .SIM_SCORE_SECS - as.numeric(Sys.time() - t0, units = "secs"),
    first_tier = .SIM_FIRST_TIER,
    on_tier = function(best) .save_rds_atomic(score(best, timed_out = TRUE), partial_file))
  # leftovers are cleared by run_simulation_tasks() once the result is stored
  score(res)
}

#' Task list for the simulation study
#'
#' One task per cell, replicate and method, for [fit_corpus_parallel()]. The
#' replicate number is the seed, so a study is the same in every cell. Tasks
#' whose result file exists are left out, which makes a rerun resume. Each task
#' carries a fingerprint of its cell, method, scoring and Stan code, written to
#' `manifest.csv` in `out_dir`. A stored result with another fingerprint stops
#' the call, since it belongs to a different design. A task whose fit would
#' repeat a finished fit of the same replicate copies that result
#' (`copied_from` in its diagnostics).
#'
#' @param cells List of cells from [simulation_cell()], each with a `name`.
#' @param replicates Integer vector of replicate numbers.
#' @param methods List of methods from [simulation_method()].
#' @param models List with the compiled models `hier` and `shared`, and `orig`
#'   if a method uses it.
#' @param out_dir Folder for the result files.
#' @param probs Probabilities of the scored quantiles.
#' @param timeout_secs Time limit of one task.
#' @param retry_errors Rerun tasks that ended in an error, a timeout or failed
#'   checks of the filter, and fits cut off by the time limit and scored at an
#'   earlier tier.
#'
#' @return A list of tasks, with the manifest of all tasks of the call,
#'   stored or not, as attribute `"manifest"`.
#' @export
simulation_tasks <- function(cells, replicates, methods, models, out_dir,
                             probs = c(0.5, 0.95, 0.99), timeout_secs = 30 * 60,
                             retry_errors = FALSE) {
  if (inherits(cells, "simulation_cell")) cells <- list(cells)
  if (inherits(methods, "simulation_method")) methods <- list(methods)
  cell_names <- vapply(cells, function(cl) if (is.null(cl$name)) NA_character_ else cl$name, character(1))
  if (anyNA(cell_names) || anyDuplicated(cell_names) || any(grepl("__", cell_names, fixed = TRUE))) {
    stop("every cell needs its own 'name', without a double underscore.", call. = FALSE)
  }
  if (anyDuplicated(vapply(methods, `[[`, character(1), "name"))) {
    stop("method names must differ.", call. = FALSE)
  }
  needed <- c("hier", "shared", if (any(vapply(methods, `[[`, character(1), "model") == "orig")) "orig")
  if (!all(needed %in% names(models))) {
    stop("'models' needs the elements ", paste0("'", needed, "'", collapse = ", "), ".", call. = FALSE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  model_ids <- vapply(models[needed], .sim_model_id, character(1))
  # the models a method can reach, so that other methods do not change its fingerprint
  reach <- function(m) switch(m$model, plan = c("hier", "shared"), m$model)
  tasks <- list(); manifest <- list(); foreign <- character(0)
  for (cl in cells) {
    truth <- true_population_quantiles(cl, probs)
    for (m in methods) {
      family <- if (is.null(m$family)) names(.SIM_DIST)[cl$dist_type] else m$family
      own_ids <- model_ids[union(if (m$filter || m$model == "plan") c("hier", "shared"), reach(m))]
      fingerprint <- .sim_fingerprint(cl, m, family, probs, own_ids)
      labels <- sprintf("%s__%s__r%04d", cl$name, m$name, replicates)
      manifest[[length(manifest) + 1L]] <- data.frame(
        label = labels, cell = cl$name, method = m$name, replicate = as.integer(replicates), family = family,
        fingerprint = fingerprint, stringsAsFactors = FALSE)
      for (i in seq_along(replicates)) {
        file <- file.path(out_dir, paste0(labels[i], ".rds"))
        if (file.exists(file)) {
          stored <- .read_rds_safe(file)
          class <- .sim_result_class(stored)
          # the pool writes errors and timeouts without a fingerprint
          if (!class %in% c("error", "timeout", "corrupt") &&
              !identical(stored$fingerprint, fingerprint)) {
            foreign <- c(foreign, labels[i])
            next
          }
          if (!(retry_errors && class %in% .SIM_RETRY)) next
        }
        tasks[[length(tasks) + 1L]] <- list(
          label = labels[i], output_file = file, run = .run_simulation_task, cell = cl,
          replicate = replicates[i], seed = as.integer(replicates[i]), method = m, family = family,
          models = models, truth = truth, probs = probs, timeout_secs = timeout_secs,
          fingerprint = fingerprint, model_ids = model_ids)
      }
    }
  }
  if (length(foreign) > 0L) {
    stop(length(foreign), " stored result(s) in '", out_dir, "' come from a different design, first ",
         foreign[1], ". Use a new folder.", call. = FALSE)
  }
  manifest <- do.call(rbind, manifest)
  .sim_write_manifest(manifest, out_dir)
  attr(tasks, "manifest") <- manifest
  tasks
}

#' Run simulation tasks in parallel
#'
#' Runs the tasks of [simulation_tasks()] through [fit_corpus_parallel()], one
#' task per core with its chains in sequence, so no chain workers are spawned.
#' A stored scored fit that is run again is kept as `.prev` until a result at
#' least as good is on disk, and stays the fallback after a failed rerun.
#'
#' @param tasks Tasks from [simulation_tasks()].
#' @param reserve_cores Cores left free.
#'
#' @return Invisibly, the paths of the result files.
#' @export
run_simulation_tasks <- function(tasks, reserve_cores = 4) {
  if (length(tasks) == 0L) return(invisible(character(0)))
  # the pool deletes a task's old result before it starts
  for (t in tasks) .sim_keep_backup(t)
  old <- options(mc.cores = 1L)
  on.exit(options(old), add = TRUE)
  files <- fit_corpus_parallel(tasks, chains_per_fit = 1, reserve_cores = reserve_cores,
                               task_timeout_secs = max(vapply(tasks, `[[`, numeric(1), "timeout_secs")))
  for (t in tasks) .sim_settle_backup(t)
  invisible(files)
}

# Row-binds data frames whose columns differ, filling the gaps with NA.
.rbind_fill <- function(dfs) {
  dfs <- Filter(Negate(is.null), dfs)
  if (length(dfs) == 0L) return(data.frame())
  cols <- unique(unlist(lapply(dfs, names)))
  out <- do.call(rbind, lapply(dfs, function(d) {
    d[setdiff(cols, names(d))] <- NA
    d[cols]
  }))
  rownames(out) <- NULL
  out
}

#' Collect the stored results of the simulation study
#'
#' Reads the results listed in the manifest of the folder and classes each one
#' with the classifier that scheduling uses. Results of another design, files
#' outside the manifest and unreadable files are reported and left out.
#'
#' @param out_dir Folder written by the tasks of [simulation_tasks()].
#' @param manifest Data frame of the tasks to collect, as the `"manifest"`
#'   attribute of [simulation_tasks()]. Defaults to `manifest.csv` in `out_dir`.
#'
#' @return A list of data frames. `runs` has one row per task of the manifest
#'   with its `class` (`"fitted"`, `"budget_stop"`, `"partial"`, `"gate_skip"`,
#'   `"no_fit"`, `"filter_error"`, `"error"`, `"timeout"`, `"corrupt"`,
#'   `"incompatible"` or `"missing"`), the `status` the task stored (which
#'   tells `"no_datasets"` from `"filtered_empty"`) and `last_failure` when a
#'   backup stands in for a failed rerun. `estimates` and `hyper` hold the scored fits, with `class`
#'   and `converged`, and `loo` their pointwise LOO per study, for stacking.
#'   `extra` lists result files outside the manifest.
#' @export
collect_simulation_results <- function(out_dir, manifest = NULL) {
  if (is.null(manifest)) {
    file <- file.path(out_dir, "manifest.csv")
    if (!file.exists(file)) stop("'", out_dir, "' has no manifest.csv.", call. = FALSE)
    manifest <- .sim_read_manifest(file)
  }
  if (anyDuplicated(manifest$label)) stop("the manifest lists a task twice.", call. = FALSE)
  stored <- sub("\\.rds$", "", list.files(out_dir, pattern = "\\.rds$"))
  ids <- c("cell", "method", "replicate", "family")
  read <- function(i) {
    m <- manifest[i, ]
    file <- file.path(out_dir, paste0(m$label, ".rds"))
    r <- if (file.exists(file)) .read_rds_safe(file) else NULL
    class <- if (is.null(r)) "missing" else .sim_result_class(r)
    # a failed or lost rerun falls back on the scored fit it was meant to replace
    last_failure <- NA_character_
    if (class %in% c("missing", "error", "timeout", "corrupt", "filter_error")) {
      prev <- .sim_scored_result(paste0(file, ".prev"), m$fingerprint)
      if (!is.null(prev)) {
        last_failure <- if (!is.null(r$error)) r$error else class
        r <- prev
        class <- .sim_result_class(r)
      }
    }
    if (class == "missing") return(list(class = class))
    r$last_failure <- last_failure
    if (!class %in% c("error", "timeout", "corrupt")) {
      same <- identical(r$cell, m$cell) && identical(r$method, m$method) &&
        isTRUE(r$replicate == m$replicate)
      if (!same || !identical(r$fingerprint, m$fingerprint)) return(list(class = "incompatible"))
    }
    c(r, list(class = class))
  }
  res <- lapply(seq_len(nrow(manifest)), read)
  class <- vapply(res, `[[`, character(1), "class")
  scored <- class %in% .SIM_SCORED
  part <- function(name) .rbind_fill(lapply(which(scored), function(i) {
    if (is.null(res[[i]][[name]])) return(NULL)
    cbind(manifest[i, ids], class = class[i], converged = isTRUE(res[[i]]$diagnostics$converged),
          res[[i]][[name]], row.names = NULL)
  }))
  runs <- .rbind_fill(lapply(seq_along(res), function(i) {
    r <- res[[i]]
    extra <- if (scored[i]) r$diagnostics else
      data.frame(reason = if (!is.null(r$reason)) r$reason else if (!is.null(r$error)) r$error else NA_character_)
    cbind(manifest[i, ids], class = class[i], status = if (is.null(r$status)) NA_character_ else r$status,
          last_failure = if (is.null(r$last_failure)) NA_character_ else r$last_failure, extra, row.names = NULL)
  }))
  list(estimates = part("estimates"), hyper = part("hyper"), loo = part("loo"), runs = runs,
       extra = setdiff(stored, manifest$label))
}
