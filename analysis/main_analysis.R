# =============================================================================
# main_analysis.R
# -----------------------------------------------------------------------------
# Primary analysis script for the incubation period synthesis paper.
#
# For every pathogen the script runs:
#   (a) "all"      — full dataset, no filtering
#   (b) "filtered", the headline: every family fitted to the same datasets,
#       those that no family's pre_inference_checks() flagged
#   (c) "filtered_by_family", a sensitivity analysis: each family fitted to its
#       own filtered list, only where that differs from (b)
#   (d) "with_sensitivity", a sensitivity analysis: (b) plus the pathogen's
#       entries in datasets_sensitivity, only where it has any
#   (e) "tau_half_normal" and "tau_lognormal", sensitivity analyses that fit
#       (b) with a tighter half-normal prior on tau (scale
#       TAU_HALF_NORMAL_SCALE) and with the normal prior on log tau of the
#       submitted analysis
#   (f) "no_mean_sd", a sensitivity analysis: (b) without its mean and SD
#       datasets, only where it has some and others remain
#   (g) Any subgroup analyses defined in `subgroup_config` below
#
# Each of these is fitted with up to five parametric distributions (log-normal,
# gamma, Weibull, Burr, Generalised Gamma), giving 8+ fits per pathogen.
# The Generalised Gamma is always fitted. Each of its results stores the
# outcome of the identifiability heuristic (should_attempt_gg()) as `gg_gate`.
#
# Results are written to `results/main_results.rds` as a nested list:
#
#   all_results[[pathogen]][[analysis]][[distribution]]
#     $fit        rstan stanfit object
#     $stan_data  list passed to Stan
#     $datasets   the dataset list used (possibly filtered / subsetted)
#     $checks     this family's pre_inference_checks() output (filtered runs only)
#     $tier, $max_rhat, $divergences, $converged, $runtime_secs
#                 diagnostics from fit_with_escalation() (R/utils.R)
#
# Fitting itself is queued across every pathogen first, then dispatched in
# one parallel batch (fit_corpus_parallel(), reserving RESERVE_CORES cores -
# see section 1) rather than one fit at a time. Each individual fit is
# additionally saved to its own file the moment it completes
# (results/main_analysis_tasks/), independent of the merged
# results/main_results.rds written once at the end - so a crash partway
# through only loses fits that hadn't completed yet, not the whole run, and
# re-running the script reuses any stored fit that succeeded and was made from
# the same datasets. Fits from an older Stan model are handled by OLD_MODEL_FITS.
# =============================================================================

# load_all() instead of library() so that unexported package objects
# (datasets_Nipah, datasets_SARS, etc.) are always loaded fresh from source.
# library(ddsynth) only puts *exported* symbols on the search path, so those
# dataset objects would resolve to whatever stale .GlobalEnv copy exists.
devtools::load_all(here::here(), quiet = TRUE)

# Remove any stale datasets_* objects that may be sitting in .GlobalEnv from a
# previous source() or load_all() call.  Because .GlobalEnv is searched before
# the package namespace, stale copies shadow the freshly-loaded versions and
# cause subgroup analyses to return 0 datasets (the old copies lack subgroup
# fields added since).
local({
  pkg_datasets <- grep("^datasets_",
                       ls(asNamespace("ddsynth")),
                       value = TRUE)
  stale <- intersect(ls(envir = .GlobalEnv), pkg_datasets)
  if (length(stale) > 0L) {
    message("Removing ", length(stale), " stale dataset object(s) from .GlobalEnv: ",
            paste(stale, collapse = ", "))
    rm(list = stale, envir = .GlobalEnv)
  }
})

library(rstan)

rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())


# ── 1. Sampling settings ──────────────────────────────────────────────────────
#
# Fitting now goes through fit_with_escalation() (R/utils.R), which tries
# increasingly conservative settings until Rhat<RHAT_TARGET and divergence
# rate <1%, falling back to the original fixed settings below (kept exactly
# as they were, not relaxed - they were originally needed for some chains to
# converge at all) as the final tier. There is no longer a single CHAINS/
# ITER/CONTROL to set here; SEED is still passed through directly.

SEED        <- 123
RHAT_TARGET <- 1.05

# Scale of the half-normal prior on tau in the "tau_half_normal" analysis. The
# headline uses the package default, a scale of 1.
TAU_HALF_NORMAL_SCALE <- 0.5

# Hard requirement, not a tuning default: leave this many cores free so the
# machine stays usable while a run is in progress. Do not reduce without
# being told to.
RESERVE_CORES <- 4

# Per-task wall-clock ceiling. A stuck fit never errors on its own; past
# this the task is killed and recorded as timed out so the run keeps moving.
TASK_TIMEOUT_SECS <- 90 * 60

# Per-dataset ceiling for pre_inference_checks()'s Check 5 LOO fits (a much
# smaller, fixed-settings single-dataset fit, not a full escalation-ladder
# corpus fit). Each fit runs its chains one after the other on one core.
CHECKS_LOO_TIMEOUT_SECS <- 240

# Check 5 fits run side by side, one core each.
CHECKS_LOO_WORKERS <- max(parallel::detectCores() - RESERVE_CORES, 1L, na.rm = TRUE)

DIST_CODES <- c(lognormal = 1L, gamma = 2L, weibull = 3L, burr = 4L,
                gengamma  = 5L)

# Pathogens listed here have their stored results wiped before the loop runs,
# forcing a full re-fit from scratch even if results already exist.
# Leave as character(0) for a normal resume run.
# Example: FORCE_RERUN <- c("SARS", "MERS")
FORCE_RERUN <- c()

# Refit tasks whose stored result is a failure or timeout. Set to FALSE to
# keep known failures (e.g. to avoid repeating 90 minute timeouts).
RETRY_FAILED <- TRUE

# Stored fits made with a different version of the Stan files. "stop" ends the
# run before fitting, "refit" replaces those fits and their cached checks, and
# "keep" reuses them and lists them at the end.
OLD_MODEL_FITS <- "stop"
OLD_MODEL_FITS <- match.arg(OLD_MODEL_FITS, c("stop", "refit", "keep"))

# Distribution fits to skip unconditionally, regardless of data.
# Specified as a named list: pathogen key -> character vector of dist names.
# Example: FORCE_SKIP <- list(SARS = c("burr"), Nipah = c("gamma", "weibull"))
FORCE_SKIP <- list()

# ── 2. Output path ────────────────────────────────────────────────────────────

OUTPUT_DIR  <- here::here("results")
OUTPUT_FILE <- file.path(OUTPUT_DIR, "main_results.rds")
dir.create(OUTPUT_DIR, showWarnings = FALSE)

# Each (pathogen, analysis, distribution) fit is saved to its own file the
# moment it completes (fit_corpus_parallel(), R/utils.R), independent of
# whether/when the merged all_results list below is next written. This is
# the resume unit: a task whose file already exists is skipped even if a
# crash happened before the merge step ran.
TASK_DIR <- file.path(OUTPUT_DIR, "main_analysis_tasks")
dir.create(TASK_DIR, showWarnings = FALSE)

# pre_inference_checks() results (one per pathogen x hierarchical family),
# cached independently of TASK_DIR/main_results.rds so recovery of the
# "filtered" dataset list doesn't depend on whether the corresponding fit -
# or any fit at all - has completed yet.
CHECKS_DIR <- file.path(OUTPUT_DIR, "main_analysis_checks")
dir.create(CHECKS_DIR, showWarnings = FALSE)


# ── 3. Pathogen registry ──────────────────────────────────────────────────────
# Add or remove pathogens here.  The name on the left is used as the key in
# the results list and in all output labels.

pathogen_registry <- list(
  Nipah          = datasets_Nipah,
  MVD            = datasets_MVD,        # really not enough data for a meaningful analysis, but included for completeness
  EVD            = datasets_EVD,
  Lassa          = datasets_Lassa,
  SARS           = datasets_SARS,
  MERS           = datasets_MERS,
  Zika           = datasets_Zika,
  Measles        = datasets_Measles,
  Mpox           = datasets_Mpox,
  Cholera        = datasets_Cholera,
  RVF            = datasets_RVF,
  #CCHF           = datasets_CCHF,
  CCHF           = datasets_CCHF_extended,
  COVID_19       = datasets_COVID_19,
  Dengue         = datasets_Dengue,
  YFV            = datasets_YFV,
  Typhoid        = datasets_typhoid,
  Smallpox       = datasets_Smallpox,
  Flu            = datasets_flu
)


# ── 4. Subgroup analysis config ───────────────────────────────────────────────
# For each pathogen, define zero or more named subgroup analyses.
# Each entry is a list of arguments forwarded to filter_datasets():
#   subgroup  character vector of subgroup values to retain  (or NULL)
#   location  character vector of location values to retain  (or NULL)
#
# Example — if datasets_CCHF entries carry subgroup/location fields:
#
#   CCHF = list(
#     tick_bite  = list(subgroup = "tick-bite"),
#     nosocomial = list(subgroup = "nosocomial"),
#     turkey     = list(location = "Turkey")
#   )
#
# Leave empty list() for pathogens with no subgroup analyses.

subgroup_config <- list(
  Nipah         = list(
    Bangladesh = list(subgroup = "Bangladesh")
  ),
  #MVD           = list(),   # insufficient data
  EVD           = list(
    WestAfrica    = list(subgroup = "West Africa"),
    nonWestAfrica = list(subgroup = "non-West Africa")
  ),
  Lassa         = list(),
  SARS          = list(
    HongKong  = list(subgroup = "Hong Kong"),
    Canada    = list(subgroup = "Canada"),
    Taiwan    = list(subgroup = "Taiwan"),
    China     = list(subgroup = "China"),
    Singapore = list(subgroup = "Singapore")
  ),
  MERS          = list(
    SaudiArabia = list(subgroup = "Saudi Arabia"),
    SouthKorea  = list(subgroup = "Republic of Korea")
  ),
  Zika          = list(),
  Measles       = list(),
  Mpox          = list(),
  Cholera       = list(
    O1_El_Tor    = list(subgroup = "O1 El Tor"),
    O1_El_Tor_Ogawa = list(subgroup = "O1 El Tor Ogawa"),
    O139         = list(subgroup = "O139"),
    O1_Classical = list(subgroup = "O1 Classical")
  ),
  RVF           = list(),
  #CCHF          = list(),
  CCHF          = list(
    tick_bite  = list(subgroup = "tick-bite"),
    nosocomial = list(subgroup = "nosocomial")
  ),
  COVID_19      = list(
    Wildtype = list( subgroup = "Wildtype" ),
    Alpha    = list( subgroup = "Alpha" ),
    Delta    = list( subgroup = "Delta" ),
    Omicron  = list( subgroup = "Omicron" )
  ),
  Dengue        = list(
    inoculation = list(subgroup='inoculation'),
    mosquito    = list(subgroup='mosquito bite')
  ),
  YFV           = list(),
  Typhoid       = list(
    CateredMeal  = list(subgroup = 'Catered meal'),
    Experimental = list(subgroup = 'Experimental' ),
    Other        = list(subgroup = 'Other'),
    Water        = list(subgroup = 'Water')
  ),
  Smallpox      = list(),
  Flu           = list(
    H1N1 = list(subgroup = 'H1N1'),
    H5N1 = list(subgroup = 'H5N1'),
    InfluenzaA = list(subgroup = 'Influenza A'),
    InfluenzaB = list(subgroup = 'Influenza B'),
    # Reporting split (2026-08-19): pooling H5N1 (avian, primarily
    # zoonotic transmission) with seasonal flu under one "Flu" headline
    # estimate produces a P95 that isn't comparable to any external
    # benchmark (e.g. Lessler et al.) - no source pools them. H2N2 is
    # grouped with "seasonal" on transmission biology (human-adapted,
    # person-to-person, like H1N1/H3N2) despite having caused the 1957
    # pandemic, unlike H5N1's avian route. "nonseasonal" holds the avian
    # subtypes H5N1, H5N6 and H7N9.
    seasonal    = list(subgroup = c('H1N1', 'H2N2', 'H3N2', 'Influenza A', 'Influenza B')),
    nonseasonal = list(subgroup = c('H5N1', 'H5N6', 'H7N9'))
  )
)


unknown <- setdiff(names(datasets_sensitivity), names(pathogen_registry))
if (length(unknown) > 0)
  stop("datasets_sensitivity has unknown pathogen(s): ", paste(unknown, collapse = ", "))

# A label that matches no dataset is a typo, not an empty analysis.
for (p in names(subgroup_config)) {
  for (sg in names(subgroup_config[[p]])) {
    n_match <- length(do.call(filter_datasets, c(list(datasets = pathogen_registry[[p]]),
                                                 subgroup_config[[p]][[sg]])))
    if (n_match == 0L) stop("Subgroup '", p, " / ", sg, "' matches no datasets.")
  }
}


# ── 5. Compile Stan models (once) ─────────────────────────────────────────────
# Set to "factorised" (default) or "joint" to switch between Stan models.
#
# Two models are compiled per STAN_MODEL choice: the hierarchical per-study
# `phi_d` model (used for lognormal, Weibull, Burr XII and gengamma), and
# the pre-point-4 shared-scalar-`phi` model
# (used for gamma). See POINT4_LIKELIHOOD_MATHS.md Part E.5: gamma's shape
# parameter is a concentration-type parameter whose per-study information
# vanishes as phi grows, creating a genuine hierarchical funnel (not just a
# prior-calibration problem) rather than a family that can safely take the
# phi_d/omega reparameterization.
STAN_MODEL <- "factorised"
if (!STAN_MODEL %in% c("factorised", "joint"))
  stop('STAN_MODEL must be "factorised" or "joint", got: "', STAN_MODEL, '"')

stan_model_file <- switch(STAN_MODEL,
  factorised = "hierarchical_data_synthesis_summary_stats.stan",
  joint      = "hierarchical_data_synthesis_summary_stats_joint.stan"
)
stan_model_shared_phi_file <- switch(STAN_MODEL,
  factorised = "hierarchical_data_synthesis_summary_stats_shared_phi.stan",
  joint      = "hierarchical_data_synthesis_summary_stats_joint_shared_phi.stan"
)

stan_file  <- system.file("stan", stan_model_file, package = "ddsynth")
if (!nzchar(stan_file))
  stop("Stan file '", stan_model_file, "' not found in ddsynth installation.")
stan_model <- rstan::stan_model(stan_file)

stan_file_shared_phi <- system.file("stan", stan_model_shared_phi_file, package = "ddsynth")
if (!nzchar(stan_file_shared_phi))
  stop("Stan file '", stan_model_shared_phi_file, "' not found in ddsynth installation.")
stan_model_shared_phi <- rstan::stan_model(stan_file_shared_phi)

# Families using the hierarchical phi_d model vs. the shared-scalar-phi model
# (POINT4_LIKELIHOOD_MATHS.md Part E.5). Gen. gamma is always hierarchical.
HIERARCHICAL_FAMILIES <- c("lognormal", "weibull", "burr", "gengamma")
SHARED_PHI_FAMILIES    <- c("gamma")


# ── 6. Helper: resolve which compiled model a family uses ────────────────────
# (data prep, phi-prior update, and the escalation ladder itself are now
# handled inside fit_corpus_parallel()/fit_with_escalation(), R/utils.R)

# Identifies the Stan code behind each stored fit.
.model_md5 <- unname(c(tools::md5sum(stan_file), tools::md5sum(stan_file_shared_phi)))

.current_md5 <- if (OLD_MODEL_FITS == "refit") .model_md5 else NULL

.stop_if_old_fits <- function(labels) {
  if (OLD_MODEL_FITS != "stop" || length(labels) == 0) return(invisible())
  stop(length(labels), " stored fit(s) came from a different version of the Stan model, e.g. ",
       paste(utils::head(labels, 5), collapse = ", "), ". Set OLD_MODEL_FITS to \"refit\" to ",
       "replace them or \"keep\" to reuse them. Nothing was fitted.",
       call. = FALSE)
}

.task_file <- function(pathogen, analysis_label, dist_name) {
  file.path(TASK_DIR, paste0(pathogen, "__", analysis_label, "__", dist_name, ".rds"))
}

.checks_file <- function(pathogen, dist_name) {
  file.path(CHECKS_DIR, paste0(pathogen, "__", dist_name, ".rds"))
}


# ── 7. Load results and apply force-rerun ────────────────────────────────────

all_results <- if (file.exists(OUTPUT_FILE)) {
  message("Resuming from existing results file: ", OUTPUT_FILE)
  readRDS(OUTPUT_FILE)
} else {
  list()
}

# Checked before FORCE_RERUN deletes anything, and before the slow checks.
# Pathogens in FORCE_RERUN are refitted anyway, so their old fits do not count.
.stop_if_old_fits(unlist(lapply(
  setdiff(intersect(names(all_results), names(pathogen_registry)), FORCE_RERUN),
  function(p) lapply(names(all_results[[p]]), function(a) {
    old <- vapply(all_results[[p]][[a]], function(r) {
      !is.null(r$fit) && !isTRUE(r$model_md5 %in% .model_md5)
    }, logical(1))
    if (any(old)) paste(p, a, names(which(old)), sep = "/")
  })
)))

# Wipe stored results for any pathogen listed in FORCE_RERUN so it is
# re-processed from scratch.
if (length(FORCE_RERUN) > 0) {
  unknown <- setdiff(FORCE_RERUN, names(pathogen_registry))
  if (length(unknown) > 0)
    warning("FORCE_RERUN contains unrecognised pathogen(s): ",
            paste(unknown, collapse = ", "), call. = FALSE)
  # The task files must go too, or section 9 merges the old fits back in.
  for (p in intersect(FORCE_RERUN, names(pathogen_registry))) {
    stale_tasks <- Sys.glob(file.path(TASK_DIR, paste0(p, "__*.rds")))
    message("Force-rerun: clearing stored results for '", p, "' (",
            length(stale_tasks), " task file(s)).")
    all_results[[p]] <- NULL
    unlink(stale_tasks)
  }

  # A force-rerun should also recompute pre_inference_checks(), not just the
  # fits - otherwise the cache below would keep serving the old filtered
  # dataset list straight through the "cleared" run.
  for (p in intersect(FORCE_RERUN, names(pathogen_registry))) {
    stale_checks <- Sys.glob(file.path(CHECKS_DIR, paste0(p, "__*.rds")))
    if (length(stale_checks) > 0) {
      message("Force-rerun: clearing ", length(stale_checks),
              " cached pre_inference_checks() result(s) for '", p, "'.")
      unlink(stale_checks)
    }
  }
}


# ── 8. Build the analysis table for every pathogen, and one global task list ─
#
# Building `analyses` (all/filtered/subgroups) stays per-pathogen and serial,
# as before - it's comparatively cheap and each pathogen's "filtered" variant
# depends on that pathogen's own pre_inference_checks() result. What changes
# is the fitting step: rather than fitting each (pathogen, analysis, family)
# combination immediately and serially, every combination that still needs
# fitting is appended to one task list across ALL pathogens, dispatched in a
# single parallel batch at the end (section 9) so the concurrency-limited
# core budget stays continuously busy instead of idling between pathogens.

tasks <- list()
checks_failed <- character(0)
old_models    <- character(0)   # reused fits from another version of the Stan code

for (pathogen in names(pathogen_registry)) {

  message("\n", strrep("=", 70))
  message("PATHOGEN: ", pathogen)
  message(strrep("=", 70))

  datasets_full <- pathogen_registry[[pathogen]]
  if (is.null(all_results[[pathogen]])) all_results[[pathogen]] <- list()

  # ── Build the analysis table for this pathogen ──────────────────────────────
  # For each analysis (all, filtered, subgroups) we need a dataset list.
  #
  # On a resume run the filtered dataset list comes from the cached
  # pre_inference_checks() output, provided that was computed from the current
  # corpus. Stored fits are reused under the same condition.

  analyses <- list()

  # "all" analysis — always the full dataset, nothing to recover
  analyses[["all"]] <- list(datasets = datasets_full, checks = NULL)

  # Checks are run per family (see POINT4_LIKELIHOOD_MATHS.md Part E.10). Gamma
  # has none of its own and is protected by its reliability gates instead.
  # Cached checks are reused if they were computed from the current corpus.
  filtered <- production_filter(
    datasets_full, stan_model, families = HIERARCHICAL_FAMILIES,
    cached = function(dist_name) {
      checks_file <- .checks_file(pathogen, dist_name)
      prior  <- all_results[[pathogen]][["filtered"]][[dist_name]]
      cached <- if (file.exists(checks_file)) .read_rds_safe(checks_file) else prior$checks
      if (!.checks_are_current(cached, datasets_full,
                               if (OLD_MODEL_FITS != "keep") .model_md5[1])) return(NULL)
      if (!file.exists(checks_file)) .save_rds_atomic(cached, checks_file)
      cached
    },
    # Only successful checks are cached, so a one-off failure is retried.
    on_checked = function(dist_name, checks) {
      checks$model_md5 <- .model_md5[1]
      .save_rds_atomic(checks, .checks_file(pathogen, dist_name))
      checks
    },
    loo_timeout_secs = CHECKS_LOO_TIMEOUT_SECS, loo_workers = CHECKS_LOO_WORKERS, seed = SEED
  )
  by_family <- filtered$by_family
  if (length(filtered$failed) > 0) {
    checks_failed <- c(checks_failed, paste(pathogen, filtered$failed, sep = "/"))
  }

  # The headline uses one set of datasets for every family, so that weights and
  # estimates compare like with like.
  common <- filtered$datasets
  analyses[["filtered"]] <- list(datasets = common, by_family = by_family)
  if (is.null(common)) {
    message("  [WARN] 'filtered' is not fitted: a family's checks failed.")
  } else {
    dropped <- setdiff(names(datasets_full), names(common))
    message("  'filtered': ", length(common), " of ", length(datasets_full), " dataset(s)",
            if (length(dropped) > 0) paste0(", without ", paste(dropped, collapse = ", ")), ".")
  }

  # Sensitivity analysis, only for families whose own list differs.
  differs <- vapply(by_family, function(b) {
    !is.null(common) && !is.null(b$datasets) && !setequal(names(b$datasets), names(common))
  }, logical(1))
  analyses[["filtered_by_family"]] <- list(by_family = by_family[differs])

  # Sensitivity analysis, the headline plus data that measure something else
  with_sens <- .with_sensitivity_datasets(common, pathogen)
  if (is.null(with_sens)) {
    all_results[[pathogen]][["with_sensitivity"]] <- NULL
  } else {
    analyses[["with_sensitivity"]] <- list(datasets = with_sens)
    message("  'with_sensitivity': adds ", paste(setdiff(names(with_sens), names(common)), collapse = ", "), ".")
  }

  # Prior sensitivity analyses, the headline data under two other priors on tau
  if (!is.null(common)) {
    analyses[["tau_half_normal"]] <- list(datasets = common,
      custom_priors = list(tau_half_normal_scale = TAU_HALF_NORMAL_SCALE))
    analyses[["tau_lognormal"]] <- list(datasets = common,
      custom_priors = list(tau_half_normal_scale = 0))
  }

  # Sensitivity analysis, the headline without its mean and SD datasets
  is_mean_sd <- vapply(common, function(d) !is.null(d$mean) && !is.null(d$sd) && is.null(d$median),
                       logical(1))
  if (any(is_mean_sd) && !all(is_mean_sd)) {
    analyses[["no_mean_sd"]] <- list(datasets = common[!is_mean_sd])
    message("  'no_mean_sd': leaves out ", paste(names(common)[is_mean_sd], collapse = ", "), ".")
  } else {
    all_results[[pathogen]][["no_mean_sd"]] <- NULL
  }

  # Subgroup analyses, always built from the current corpus
  for (sg_name in names(subgroup_config[[pathogen]])) {
    sg_datasets <- do.call(filter_datasets, c(list(datasets = datasets_full),
                                              subgroup_config[[pathogen]][[sg_name]]))
    analyses[[sg_name]] <- list(datasets = sg_datasets, checks = NULL)
    message("  Subgroup '", sg_name, "': ", length(sg_datasets), " dataset(s).")
  }

  # NULL means there is nothing to fit for this family.
  .datasets_for <- function(label, dist_name) {
    if (label == "filtered_by_family") analyses[[label]]$by_family[[dist_name]]$datasets
    else analyses[[label]]$datasets
  }

  # ── Drop stored results that failed or belong to different datasets ─────────
  for (label in names(analyses)) {
    for (dist_name in names(DIST_CODES)) {
      stored <- all_results[[pathogen]][[label]][[dist_name]]
      if (!is.null(stored) &&
          !.result_is_current(stored, .datasets_for(label, dist_name), RETRY_FAILED,
                              .current_md5, analyses[[label]]$custom_priors,
                              force_skip = dist_name %in% FORCE_SKIP[[pathogen]])) {
        # a gate skip is decided again below, without a message
        if (!isTRUE(stored$skipped) || identical(stored$reason, "force_skip")) {
          message("  Discarding stored result for ", label, " / ", dist_name,
                  if (is.null(stored$error)) " (datasets, priors, model or forced skip changed)." else " (failed earlier).")
        }
        all_results[[pathogen]][[label]][[dist_name]] <- NULL
      } else if (!is.null(stored$fit) && !isTRUE(stored$model_md5 %in% .model_md5)) {
        old_models <- c(old_models, paste(pathogen, label, dist_name, sep = "/"))
      }
    }
  }

  # ── Fast-skip if this pathogen is entirely complete ─────────────────────────
  # A slot is complete when it holds a fit or a forced skip that still applies.
  # Skips decided by a gate were dropped above and are decided again below.
  all_done <- all(vapply(names(analyses), function(label) {
    all(vapply(names(DIST_CODES), function(dist_name) {
      length(.datasets_for(label, dist_name)) == 0 ||
        !is.null(all_results[[pathogen]][[label]][[dist_name]])
    }, logical(1)))
  }, logical(1)))

  if (all_done) {
    message("  All fits already complete — nothing new to do.")
    next
  }

  # ── Decide what needs fitting; queue it rather than fit immediately ────────
  for (analysis_label in names(analyses)) {

    if (is.null(all_results[[pathogen]][[analysis_label]]))
      all_results[[pathogen]][[analysis_label]] <- list()

    for (dist_name in names(DIST_CODES)) {

      analysis_datasets <- .datasets_for(analysis_label, dist_name)

      if (is.null(analysis_datasets)) next
      if (length(analysis_datasets) == 0) {
        message("\n  [SKIP] ", analysis_label, " / ", dist_name, ": 0 datasets remaining.")
        next
      }

      # Skip if already done
      if (!is.null(all_results[[pathogen]][[analysis_label]][[dist_name]])) {
        message("\n  [SKIP] ", pathogen, " / ", analysis_label, " / ", dist_name,
                " — already in results.")
        next
      }

      # Reliability gates and model choice (production_fit_plan(), R/production.R).
      # A skipped slot stores a sentinel with its reason.
      plan <- production_fit_plan(dist_name, analysis_datasets, stan_model, stan_model_shared_phi,
                                  force_skip = dist_name %in% FORCE_SKIP[[pathogen]])
      if (!is.null(plan$skip)) {
        message("\n  [SKIP] ", pathogen, " / ", analysis_label, " / ", dist_name,
                " (", plan$skip, ").")
        all_results[[pathogen]][[analysis_label]][[dist_name]] <-
          list(skipped = TRUE, reason = plan$skip, datasets = analysis_datasets)
        next
      }
      if (plan$burr_fallback) {
        message("\n  [INFO] ", pathogen, " / ", analysis_label,
                " / burr falls back to shared-phi Burr XII (burr_phid_reliable() check failed).")
      }
      task_stan_model <- plan$stan_model

      out_file <- .task_file(pathogen, analysis_label, dist_name)
      task <- list(
        label       = paste(pathogen, analysis_label, dist_name, sep = "/"),
        pathogen    = pathogen,
        analysis_label = analysis_label,
        dist_name   = dist_name,
        datasets    = analysis_datasets,
        stan_model  = task_stan_model,
        output_file = out_file,
        model_md5   = .model_md5[if (identical(task_stan_model, stan_model)) 1L else 2L],
        checks      = analyses[[analysis_label]]$by_family[[dist_name]]$checks,
        custom_priors = analyses[[analysis_label]]$custom_priors,
        gg_gate     = if (dist_name == "gengamma") plan$gg_gate
      )

      tasks[[length(tasks) + 1]] <- task
    }
  }
}

# ── 9. Merge already-done tasks up front ─────────────────────────────────────
# A task file is reused only if it holds a successful fit to the same datasets
# (or a known failure, when RETRY_FAILED is FALSE). Everything else is refitted
# and fit_corpus_parallel() replaces the old file.

needs_fit <- logical(length(tasks))
for (i in seq_along(tasks)) {
  task   <- tasks[[i]]
  result <- if (file.exists(task$output_file)) .read_rds_safe(task$output_file) else NULL
  needs_fit[i] <- !.result_is_current(result, task$datasets, RETRY_FAILED,
                                       if (OLD_MODEL_FITS == "refit") task$model_md5,
                                       task$custom_priors)
  if (needs_fit[i]) next
  if (!identical(result$model_md5, task$model_md5)) old_models <- c(old_models, task$label)
  if (is.null(result$error)) result$checks <- task$checks
  all_results[[task$pathogen]][[task$analysis_label]][[task$dist_name]] <- result
}
rm(result)
.stop_if_old_fits(old_models)
to_fit <- tasks[needs_fit]
to_fit <- to_fit[.longest_first(to_fit)]

# ── 10. Dispatch every remaining task ───────────────────────────────────────
# Each fit is saved to its own task file as it finishes, so an interrupted run
# loses only fits in progress. The merged file is written once, at the end.

message("\n", strrep("=", 70))
message(length(tasks), " total (pathogen, analysis, family) combinations queued; ",
        length(to_fit), " need fitting (", length(tasks) - length(to_fit), " already done).")
message(strrep("=", 70))

if (length(to_fit) > 0) {
  fit_corpus_parallel(
    to_fit, reserve_cores = RESERVE_CORES, rhat_target = RHAT_TARGET,
    task_timeout_secs = TASK_TIMEOUT_SECS,
    on_complete = function(task, result) {
      if (is.null(result$error)) result$checks <- task$checks
      all_results[[task$pathogen]][[task$analysis_label]][[task$dist_name]] <<- result
    }
  )
}
.save_rds_atomic(all_results, OUTPUT_FILE)

message("\n", strrep("=", 70))
if (length(checks_failed) > 0)
  message("WARNING: pre_inference_checks() failed, so 'filtered' may be missing for: ",
          paste(checks_failed, collapse = ", "))
if (length(old_models) > 0)
  message("WARNING: ", length(old_models), " reused fit(s) came from a different version of the ",
          "Stan model. Set OLD_MODEL_FITS to \"refit\" to replace them: ", paste(old_models, collapse = ", "))
message("All done.  Results written to: ", OUTPUT_FILE)
message(strrep("=", 70))
