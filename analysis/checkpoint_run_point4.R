# =============================================================================
# checkpoint_run_point4.R
# -----------------------------------------------------------------------------
# Quick, reduced-settings checkpoint run (NOT the final production run) to
# sanity-check that points 1 and 4 produce reasonable results across a
# representative subset of pathogens, using the family-gated dispersion
# hierarchy decided in POINT4_LIKELIHOOD_MATHS.md Part E.5:
#   - gamma uses the pre-point-4 shared-scalar-phi model
#   - lognormal, Weibull, Burr XII, gen. gamma (if should_attempt_gg() passes)
#     use the new hierarchical phi_d/omega model
#
# Deliberately writes to its own output file (NOT results/main_results.rds,
# which holds a large pre-revision production run) and uses much cheaper
# sampling settings than analysis/main_analysis.R's production defaults.
# =============================================================================

devtools::load_all(here::here(), quiet = TRUE)
library(rstan)
rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())

CHAINS  <- 2
ITER    <- 600
WARMUP  <- 300
CONTROL <- list(adapt_delta = 0.9)
SEED    <- 123

DIST_CODES <- c(lognormal = 1L, gamma = 2L, weibull = 3L, burr = 4L, gengamma = 5L)
SHARED_PHI_FAMILIES <- c("gamma")

OUTPUT_FILE <- here::here("results", "checkpoint_point4_results.rds")

pathogen_registry <- list(
  COVID_19 = datasets_COVID_19,
  SARS     = datasets_SARS,
  Cholera  = datasets_Cholera,
  Dengue   = datasets_Dengue
)

message("Compiling Stan models...")
stan_model            <- rstan::stan_model(system.file("stan", "hierarchical_data_synthesis_summary_stats.stan", package = "ddsynth"))
stan_model_shared_phi <- rstan::stan_model(system.file("stan", "hierarchical_data_synthesis_summary_stats_shared_phi.stan", package = "ddsynth"))
message("Done compiling.")

.fit_one <- function(datasets, dist_name, pathogen) {
  dist_type <- DIST_CODES[[dist_name]]
  stan_data <- tryCatch(
    prepare_stan_data_from_datasets(datasets, dist_type = dist_type),
    error = function(e) {
      message("  [SKIP] prepare_stan_data failed for ", pathogen, "/", dist_name, ": ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(stan_data)) return(NULL)
  stan_data <- update_phi_prior(stan_data, datasets)

  model_to_use <- if (dist_name %in% SHARED_PHI_FAMILIES) stan_model_shared_phi else stan_model

  t0 <- Sys.time()
  fit <- tryCatch(
    rstan::sampling(model_to_use, data = stan_data, chains = CHAINS, iter = ITER,
                     warmup = WARMUP, control = CONTROL, seed = SEED, refresh = 0),
    error = function(e) {
      message("  [FAIL] sampling failed for ", pathogen, "/", dist_name, ": ", conditionMessage(e))
      NULL
    }
  )
  dt <- round(as.numeric(Sys.time() - t0, units = "secs"), 1)

  if (is.null(fit)) return(NULL)

  s <- rstan::summary(fit)$summary
  max_rhat <- max(s[, "Rhat"], na.rm = TRUE)
  div <- sum(sapply(rstan::get_sampler_params(fit, inc_warmup = FALSE), function(x) sum(x[, "divergent__"])))
  message(sprintf("  %-10s: %.1fs  max_Rhat=%.3f  divergences=%d  model=%s",
                   dist_name, dt, max_rhat, div,
                   if (dist_name %in% SHARED_PHI_FAMILIES) "shared_phi" else "hierarchical"))

  list(fit = fit, stan_data = stan_data, datasets = datasets,
       runtime_secs = dt, max_rhat = max_rhat, divergences = div)
}

all_results <- if (file.exists(OUTPUT_FILE)) readRDS(OUTPUT_FILE) else list()

for (pathogen in names(pathogen_registry)) {
  message("\n", strrep("=", 60))
  message("PATHOGEN: ", pathogen)
  message(strrep("=", 60))

  datasets <- pathogen_registry[[pathogen]]
  if (is.null(all_results[[pathogen]])) all_results[[pathogen]] <- list()

  for (dist_name in names(DIST_CODES)) {
    if (!is.null(all_results[[pathogen]][[dist_name]])) {
      message("  [SKIP] ", pathogen, "/", dist_name, " already done.")
      next
    }

    if (dist_name == "gengamma" && !should_attempt_gg(datasets, verbose = FALSE)) {
      message("  [SKIP] ", pathogen, "/gengamma — failed should_attempt_gg().")
      all_results[[pathogen]][["gengamma"]] <- list(skipped = TRUE, reason = "identifiability_heuristic")
      next
    }
    if (dist_name == "gamma" && !gamma_type2_reliable(datasets, verbose = FALSE)) {
      message("  [SKIP] ", pathogen, "/gamma — failed gamma_type2_reliable().")
      all_results[[pathogen]][["gamma"]] <- list(skipped = TRUE, reason = "gamma_type2_reliable")
      next
    }

    message("\n  Fitting: ", pathogen, " / ", dist_name)
    result <- .fit_one(datasets, dist_name, pathogen)
    all_results[[pathogen]][[dist_name]] <- result

    saveRDS(all_results, OUTPUT_FILE)
  }
}

message("\n", strrep("=", 60))
message("Checkpoint run complete. Results: ", OUTPUT_FILE)
message(strrep("=", 60))
