# The headline procedure, shared by analysis/main_analysis.R and the Point 2
# simulation study (POINT2_SIMULATION_DESIGN.md section 12.2).

#' Datasets of the headline analysis
#'
#' Runs [pre_inference_checks()] with `filter = TRUE` for each family and keeps
#' the datasets that every family keeps. Generalised gamma is checked last, and
#' only where the datasets the other families keep pass [should_attempt_gg()].
#'
#' @param datasets Named list of datasets.
#' @param stan_model Compiled hierarchical model.
#' @param families Families to check, generalised gamma last.
#' @param cached Optional `function(dist_name)` returning a stored
#'   [pre_inference_checks()] result to reuse, or `NULL`.
#' @param on_checked Optional `function(dist_name, checks)` called with each new
#'   result, for example to save it. A list it returns replaces the result.
#' @param loo_timeout_secs,loo_workers,seed Passed to [pre_inference_checks()].
#' @param verbose Print progress.
#'
#' @return A list with `datasets` (the common list, or `NULL` if a family's
#'   checks failed), `by_family` (each family's own list and checks) and
#'   `failed` (families whose checks raised an error).
#' @export
production_filter <- function(datasets, stan_model,
                              families = c("lognormal", "weibull", "burr", "gengamma"),
                              cached = NULL, on_checked = NULL,
                              loo_timeout_secs = 240, loo_workers = 1L, seed = 123,
                              verbose = TRUE) {
  say <- function(...) if (verbose) message(...)
  by_family <- list()
  failed <- character(0)

  for (dist_name in families) {
    if (dist_name == "gengamma" &&
        !.gg_checks_needed(datasets, lapply(by_family, `[[`, "datasets"))) {
      say("\n  Checks for gengamma not run: the common datasets do not pass its gate.")
      next
    }

    stored <- if (is.null(cached)) NULL else cached(dist_name)
    if (!is.null(stored)) {
      by_family[[dist_name]] <- list(datasets = stored$datasets, checks = stored)
      say("\n  Recovered filtered datasets for ", dist_name, " from cached checks.")
      next
    }

    say("\n  Running pre_inference_checks for filter (", dist_name, ")...")
    checks <- tryCatch(
      suppressWarnings(pre_inference_checks(
        datasets, stan_model, dist_type = .SIM_DIST[[dist_name]], verbose = FALSE, filter = TRUE,
        loo_timeout_secs = loo_timeout_secs, loo_workers = loo_workers, seed = seed
      )),
      error = function(e) {
        say("  [WARN] pre_inference_checks failed for ", dist_name, ": ", conditionMessage(e),
            ". Rerun to retry.")
        NULL
      }
    )
    # A failure is not "no datasets removed", so the family gets no list.
    if (is.null(checks)) {
      failed <- c(failed, dist_name)
      by_family[[dist_name]] <- list(datasets = NULL, checks = NULL)
      next
    }
    if (!is.null(on_checked)) {
      replaced <- on_checked(dist_name, checks)
      if (is.list(replaced)) checks <- replaced
    }
    by_family[[dist_name]] <- list(datasets = checks$datasets, checks = checks)
    removed <- setdiff(names(datasets), names(checks$datasets))
    say("  Filter (", dist_name, ")", if (length(removed) > 0)
      paste0(" removed ", length(removed), " dataset(s): ", paste(removed, collapse = ", ")) else
      ": no datasets removed.")
  }

  list(datasets = .common_filtered_datasets(datasets, lapply(by_family, `[[`, "datasets")),
       by_family = by_family, failed = failed)
}

#' Reliability gates and model choice for one fit
#'
#' Decides whether a family is fitted to a set of datasets and with which
#' model. Gamma uses the shared-dispersion model. The other families use the
#' per-study dispersion model, and Burr XII falls back to the shared model when
#' [burr_phid_reliable()] fails. No family is skipped because of its data. The
#' outcome of [should_attempt_gg()] is returned as a diagnostic.
#'
#' @param dist_name Family, one of `"lognormal"`, `"gamma"`, `"weibull"`,
#'   `"burr"` or `"gengamma"`.
#' @param datasets Named list of datasets.
#' @param stan_model,stan_model_shared_phi Compiled per-study and shared
#'   dispersion models.
#' @param force_skip Skip this fit regardless of the data.
#'
#' @return A list with `skip` (`NULL` or `"force_skip"`), `stan_model` (the
#'   model to use), `shared_phi`, `burr_fallback` and `gg_gate` (does the
#'   generalised gamma pass [should_attempt_gg()], `NA` for other families).
#' @export
production_fit_plan <- function(dist_name, datasets, stan_model, stan_model_shared_phi,
                                force_skip = FALSE) {
  dist_name <- match.arg(dist_name, names(.SIM_DIST))
  plan <- function(skip = NULL, shared = dist_name == "gamma", fallback = FALSE) {
    list(skip = skip, stan_model = if (shared) stan_model_shared_phi else stan_model,
         shared_phi = shared, burr_fallback = fallback,
         gg_gate = if (dist_name == "gengamma") should_attempt_gg(datasets, verbose = FALSE) else NA)
  }
  if (force_skip) return(plan("force_skip"))
  if (dist_name == "burr" && !burr_phid_reliable(datasets, stan_model, verbose = FALSE)) {
    return(plan(shared = TRUE, fallback = TRUE))
  }
  plan()
}
