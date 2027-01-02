
#' Summarise simulation results by scenario
#'
#' Averages coverage, bias, error and scores over the converged replicates of
#' each scenario. Skipped replicates are left out.
#'
#' @param results Data frame with one row per replicate, from the simulation
#'   runner.
#' @param scenarios Optional data frame from [generate_scenario_library()].
#'   Needed only if `results` has no `summary_type` column.
#' @return A data frame with one row per scenario, the input of the
#'   `create_*_plot()` functions.
#' @export
create_results_summary <- function(results, scenarios = NULL)
{
  # ── 1. Normalise predictive-quantile column names ─────────────────────────
  # Legacy runner (run_simulation_study_generalized) uses the names
  # coverage_median / coverage_p95 / bias_median / bias_p95.
  # Rename them to the current convention so the rest of the function is uniform.
  if (!"coverage_pred_median" %in% names(results) &&
        "coverage_median"      %in% names(results)) {
    results <- dplyr::rename(results,
      coverage_pred_median = coverage_median,
      coverage_pred_q95    = coverage_p95,
      bias_pred_median     = bias_median,
      bias_pred_q95        = bias_p95
    )
  }

  # ── 2. Ensure summary_type is present ─────────────────────────────────────
  # The legacy runner does not embed summary_type in per-replicate rows; it
  # lives only in the scenarios data frame that was passed separately.
  if (!"summary_type" %in% names(results)) {
    if (is.null(scenarios))
      stop(paste0(
        "'summary_type' is absent from results and no scenarios data frame ",
        "was supplied. Pass the scenarios tibble from generate_scenario_library() ",
        "as the second argument."
      ))
    results <- dplyr::left_join(
      results,
      dplyr::select(scenarios, scenario_name, summary_type),
      by = "scenario_name"
    )
  }

  # ── 3. Ensure skipped_reason is present (legacy results lack it) ──────────
  if (!"skipped_reason" %in% names(results)) {
    results <- dplyr::mutate(results, skipped_reason = NA_character_)
  }

  # ── 4. Filter to converged, non-skipped runs ──────────────────────────────
  results_filtered <- results %>%
    dplyr::filter(converged, is.na(skipped_reason))

  # ── 5. Aggregate ──────────────────────────────────────────────────────────
  summary_results <- results_filtered %>%
    group_by(scenario_name, dist_type, n_datasets, summary_type, n_obs_mean) %>%
    summarise(
      n_converged = n(),
      # Coverage of 95% CIs for model parameters (should be close to 0.95)
      coverage_mu0    = mean(coverage_mu0, na.rm = TRUE),
      coverage_tau    = mean(coverage_tau, na.rm = TRUE),
      coverage_phi    = mean(coverage_phi, na.rm = TRUE),
      # Median bias of parameter estimates (should be close to 0)
      median_bias_mu0 = median(bias_mu0, na.rm = TRUE),
      median_bias_tau = median(bias_tau, na.rm = TRUE),
      median_bias_phi = median(bias_phi, na.rm = TRUE),
      # Mean absolute error of parameter estimates
      mae_mu0 = mean(abs(bias_mu0), na.rm = TRUE),
      mae_tau = mean(abs(bias_tau), na.rm = TRUE),
      mae_phi = mean(abs(bias_phi), na.rm = TRUE),
      # Coverage and bias for predictive quantiles (names normalised in step 1)
      coverage_pred_median = mean(coverage_pred_median, na.rm = TRUE),
      coverage_pred_q95    = mean(coverage_pred_q95,    na.rm = TRUE),
      bias_pred_median     = median(bias_pred_median,   na.rm = TRUE),
      bias_pred_q95        = median(bias_pred_q95,      na.rm = TRUE),
      # IQD: integrated quadratic distance
      mean_iqd   = mean(iqd,   na.rm = TRUE),
      median_iqd = median(iqd, na.rm = TRUE),
      sd_iqd     = sd(iqd,     na.rm = TRUE),
      # WIS: weighted interval score
      mean_wis   = mean(wis,   na.rm = TRUE),
      median_wis = median(wis, na.rm = TRUE),
      sd_wis     = sd(wis,     na.rm = TRUE),
      .groups = "drop"
    )

  # ── 6. n_obs alias for plot helpers that reference n_obs ──────────────────
  summary_results <- summary_results %>%
    mutate(n_obs = n_obs_mean)

  # ── 7. Optional extra columns from the scenarios data frame ───────────────
  # Merges scenario_group, vary_n, etc. when present in scenarios but absent
  # from the per-replicate results (always the case for legacy results).
  if (!is.null(scenarios)) {
    extra_cols <- setdiff(
      c("scenario_group", "n_obs_sd", "n_obs_min", "n_obs_max", "vary_n"),
      names(summary_results)
    )
    if (length(extra_cols) > 0L) {
      summary_results <- summary_results %>%
        left_join(
          dplyr::select(scenarios, scenario_name, dplyr::any_of(extra_cols)),
          by = "scenario_name"
        )
    }
  }

  return(summary_results)
}

#' Plot simulation performance by scenario
#'
#' One plot per performance measure, split by distribution family and summary
#' type. The first four show `mu0`, `tau` and `phi` or the whole distribution,
#' the others the predictive median, the predictive 95th percentile and the
#' weighted interval score.
#'
#' @param summary_res Data frame from [create_results_summary()].
#' @return A ggplot object.
#' @name simulation_performance_plots
NULL

#' @rdname simulation_performance_plots
#' @export
create_coverage_plot <- function(summary_res)
{
  coverage_long <- summary_res %>%
    select(dist_type, summary_type, n_datasets, n_obs, coverage_mu0, coverage_tau, coverage_phi) %>%
    pivot_longer(cols = starts_with("coverage_"), names_to = "parameter", values_to = "coverage") %>%
    mutate(parameter = str_remove(parameter, "coverage_"),
           summary_type_label = factor(summary_type, levels = 1:5, labels = c("Median+Range", "Median+IQR", "Mean+SD","Freq Table", "Mixed"))) %>%
    mutate(
      n_obs_bucket = case_when(
        n_obs == 5  ~ "5",
        n_obs == 10 ~ "10",
        n_obs == 20 ~ "20",
        n_obs > 25  ~ "25+",
      ) %>% factor(levels = c("5", "10", "20", "25+")),
      n_datasets_bucket = case_when(
        n_datasets < 10 ~ "<10",
        n_datasets < 20 ~ "<20",
        n_datasets < 30 ~ "<30",
        n_datasets >= 30 ~ "30+",
      ) %>% factor(levels = c("<10", "<20", "<30","30+"))
    )


  plt <- ggplot(coverage_long, aes(x = parameter, y = coverage, color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_hline(yintercept = 0.95, linetype = "dashed", color = "red") +
    geom_point(alpha = 0.7, size = 1.5, position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    scale_x_discrete(labels = c("mu0" = expression(mu[0]), "phi" = expression(phi), "tau" = expression(tau))) +
    facet_grid(summary_type_label ~ dist_type, labeller = label_value) +
    labs(title = "Coverage of 95% Credible Intervals", subtitle = "Red line indicates nominal 95% coverage",
         x = "Parameter", y = "Empirical Coverage", color = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(hjust = 1))

  return(plt)
}


#' @rdname simulation_performance_plots
#' @export
create_bias_plot <- function(summary_res)
{
  bias_long <- summary_res %>%
    select(dist_type, summary_type, n_datasets, n_obs, median_bias_mu0, median_bias_tau, median_bias_phi) %>%
    pivot_longer(cols = starts_with("median_bias_"), names_to = "parameter", values_to = "bias") %>%
    mutate(parameter = str_remove(parameter, "median_bias_"),
           summary_type_label = factor(summary_type, levels = 1:5, labels = c("Median+Range", "Median+IQR", "Mean+SD","Freq Table", "Mixed"))) %>%
    mutate(
      n_obs_bucket = case_when(
        n_obs == 5  ~ "5",
        n_obs == 10 ~ "10",
        n_obs == 20 ~ "20",
        n_obs > 25  ~ "25+",
      ) %>% factor(levels = c("5", "10", "20", "25+")),
      n_datasets_bucket = case_when(
        n_datasets < 10 ~ "<10",
        n_datasets < 20 ~ "<20",
        n_datasets < 30 ~ "<30",
        n_datasets >= 30 ~ "30+",
      ) %>% factor(levels = c("<10", "<20", "<30","30+"))
    )

  plt <- ggplot(bias_long, aes(x = parameter, y = bias, color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    geom_point(alpha = 0.7, size = 1.5, position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    scale_x_discrete(labels = c("mu0" = expression(mu[0]), "phi" = expression(phi), "tau" = expression(tau))) +
    facet_grid(summary_type_label ~ dist_type, labeller = label_value, scales = 'free_y') +
    labs(title = "Median Bias of Parameter Estimates", subtitle = "Red line indicates zero bias",
         x = "Parameter", y = "Median Bias", color = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(hjust = 1))

  return(plt)
}

#' @rdname simulation_performance_plots
#' @export
create_mae_plot <- function(summary_res)
{
  bias_long <- summary_res %>%
    select(dist_type, summary_type, n_datasets, n_obs, mae_mu0, mae_tau, mae_phi) %>%
    pivot_longer(cols = starts_with("mae_"), names_to = "parameter", values_to = "mae") %>%
    mutate(parameter = str_remove(parameter, "mae_"),
           summary_type_label = factor(summary_type, levels = 1:5, labels = c("Median+Range", "Median+IQR", "Mean+SD","Freq Table", "Mixed"))) %>%
    mutate(
      n_obs_bucket = case_when(
        n_obs == 5  ~ "5",
        n_obs == 10 ~ "10",
        n_obs == 20 ~ "20",
        n_obs > 25  ~ "25+",
      ) %>% factor(levels = c("5", "10", "20", "25+")),
      n_datasets_bucket = case_when(
        n_datasets < 10 ~ "<10",
        n_datasets < 20 ~ "<20",
        n_datasets < 30 ~ "<30",
        n_datasets >= 30 ~ "30+",
      ) %>% factor(levels = c("<10", "<20", "<30","30+"))
    )

  plt <- ggplot(bias_long, aes(x = parameter, y = mae, color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    geom_point(alpha = 0.7, size = 1.5, position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    scale_x_discrete(labels = c("mu0" = expression(mu[0]), "phi" = expression(phi), "tau" = expression(tau))) +
    facet_grid(summary_type_label ~ dist_type, labeller = label_value, scales = 'free_y') +
    labs(title = "Mean Absolute Error of Parameter Estimates", subtitle = "Red line indicates Mean Absolute Error",
         x = "Parameter", y = "Mean Absolute Error", color = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(hjust = 1))

  return(plt)
}

#' @rdname simulation_performance_plots
#' @export
create_iqd_plot <- function(summary_res)
{
  summary_res <- summary_res %>%
    mutate(
      summary_type_label = factor(summary_type, levels = 1:5,
                                  labels = c("Median+Range", "Median+IQR",
                                             "Mean+SD", "Freq Table", "Mixed"))
    ) %>%
    mutate(
      n_obs_bucket = case_when(
        n_obs == 5  ~ "5",
        n_obs == 10 ~ "10",
        n_obs == 20 ~ "20",
        n_obs > 25  ~ "25+",
      ) %>% factor(levels = c("5", "10", "20", "25+")),
      n_datasets_bucket = case_when(
        n_datasets < 10  ~ "<10",
        n_datasets < 20  ~ "<20",
        n_datasets < 30  ~ "<30",
        n_datasets >= 30 ~ "30+",
      ) %>% factor(levels = c("<10", "<20", "<30", "30+"))
    )

  plt <- ggplot(summary_res, aes(x = summary_type_label, y = mean_iqd,
                                 color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_point(alpha = 0.7, size = 1.5,
               position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    facet_wrap(~ dist_type, nrow = 1, labeller = label_value, scales = "free_y") +
    labs(title    = "Integrated Quadratic Distance (IQD)",
         subtitle = "Lower values indicate better predictive performance",
         x        = "Summary type", y = "Mean IQD",
         color    = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 40, hjust = 1))

  return(plt)
}

# Internal helper: shared bucketing for pred quantile plots
.pred_buckets <- function(df) {
  df %>%
    mutate(
      summary_type_label = factor(summary_type, levels = 1:5,
                                  labels = c("Median+Range", "Median+IQR",
                                             "Mean+SD", "Freq Table", "Mixed")),
      n_obs_bucket = case_when(
        n_obs == 5  ~ "5",
        n_obs == 10 ~ "10",
        n_obs == 20 ~ "20",
        n_obs > 25  ~ "25+",
      ) %>% factor(levels = c("5", "10", "20", "25+")),
      n_datasets_bucket = case_when(
        n_datasets < 10  ~ "<10",
        n_datasets < 20  ~ "<20",
        n_datasets < 30  ~ "<30",
        n_datasets >= 30 ~ "30+",
      ) %>% factor(levels = c("<10", "<20", "<30", "30+"))
    )
}

#' @rdname simulation_performance_plots
#' @export
create_pred_median_coverage_plot <- function(summary_res)
{
  dat <- .pred_buckets(summary_res)

  plt <- ggplot(dat, aes(x = summary_type_label, y = coverage_pred_median,
                         color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_hline(yintercept = 0.95, linetype = "dashed", color = "red") +
    geom_point(alpha = 0.7, size = 1.5,
               position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    facet_wrap(~ dist_type, nrow = 1, labeller = label_value) +
    labs(title    = "Coverage of 95% CI, Predictive Median (P50)",
         subtitle = "Red line indicates nominal 95% coverage",
         x        = "Summary type", y = "Empirical Coverage",
         color    = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 40, hjust = 1))

  return(plt)
}

#' @rdname simulation_performance_plots
#' @export
create_pred_q95_coverage_plot <- function(summary_res)
{
  dat <- .pred_buckets(summary_res)

  plt <- ggplot(dat, aes(x = summary_type_label, y = coverage_pred_q95,
                         color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_hline(yintercept = 0.95, linetype = "dashed", color = "red") +
    geom_point(alpha = 0.7, size = 1.5,
               position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    facet_wrap(~ dist_type, nrow = 1, labeller = label_value) +
    labs(title    = "Coverage of 95% CI, Predictive 95th Percentile (P95)",
         subtitle = "Red line indicates nominal 95% coverage",
         x        = "Summary type", y = "Empirical Coverage",
         color    = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 40, hjust = 1))

  return(plt)
}

#' @rdname simulation_performance_plots
#' @export
create_pred_median_bias_plot <- function(summary_res)
{
  dat <- .pred_buckets(summary_res)

  plt <- ggplot(dat, aes(x = summary_type_label, y = bias_pred_median,
                         color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    geom_point(alpha = 0.7, size = 1.5,
               position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    facet_wrap(~ dist_type, nrow = 1, labeller = label_value, scales = "free_y") +
    labs(title    = "Median Bias, Predictive Median (P50)",
         subtitle = "Red line indicates zero bias; bias = posterior median estimate \u2212 true value",
         x        = "Summary type", y = "Median Bias (days)",
         color    = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 40, hjust = 1))

  return(plt)
}

#' @rdname simulation_performance_plots
#' @export
create_pred_q95_bias_plot <- function(summary_res)
{
  dat <- .pred_buckets(summary_res)

  plt <- ggplot(dat, aes(x = summary_type_label, y = bias_pred_q95,
                         color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    geom_point(alpha = 0.7, size = 1.5,
               position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    facet_wrap(~ dist_type, nrow = 1, labeller = label_value, scales = "free_y") +
    labs(title    = "Median Bias, Predictive 95th Percentile (P95)",
         subtitle = "Red line indicates zero bias; bias = posterior median estimate \u2212 true value",
         x        = "Summary type", y = "Median Bias (days)",
         color    = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 40, hjust = 1))

  return(plt)
}

#' @rdname simulation_performance_plots
#' @export
create_wis_plot <- function(summary_res)
{
  summary_res <- summary_res %>%
    mutate(
      summary_type_label = factor(summary_type, levels = 1:5,
                                  labels = c("Median+Range", "Median+IQR",
                                             "Mean+SD", "Freq Table", "Mixed"))
    ) %>%
    mutate(
      n_obs_bucket = case_when(
        n_obs == 5  ~ "5",
        n_obs == 10 ~ "10",
        n_obs == 20 ~ "20",
        n_obs > 25  ~ "25+",
      ) %>% factor(levels = c("5", "10", "20", "25+")),
      n_datasets_bucket = case_when(
        n_datasets < 10  ~ "<10",
        n_datasets < 20  ~ "<20",
        n_datasets < 30  ~ "<30",
        n_datasets >= 30 ~ "30+",
      ) %>% factor(levels = c("<10", "<20", "<30", "30+"))
    )

  plt <- ggplot(summary_res, aes(x = summary_type_label, y = mean_wis,
                                 color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_point(alpha = 0.7, size = 1.5,
               position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    facet_wrap(~ dist_type, nrow = 1, labeller = label_value, scales = "free_y") +
    labs(title    = "Weighted Interval Score (WIS)",
         subtitle = "Lower values indicate better predictive performance",
         x        = "Summary type", y = "Mean WIS",
         color    = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 40, hjust = 1))

  return(plt)
}

#' Plot convergence of the simulation fits
#'
#' @param res_out Data frame with one row per replicate, from the simulation
#'   runner.
#' @param scenarios Optional data frame from [generate_scenario_library()].
#'   Used only if `res_out` has no `summary_type` column.
#' @return A ggplot object.
#' @export
create_convergence_plot <- function(res_out, scenarios = NULL)
{
  # summary_type is already present in res_out when produced by the new runner.
  # If a legacy scenarios data frame is supplied, join summary_type from it
  # (dropping any existing column first to avoid .x/.y suffixes).
  if (!is.null(scenarios) && !"summary_type" %in% names(res_out)) {
    res_tmp <- res_out %>%
      left_join(dplyr::select(scenarios, scenario_name, summary_type),
                by = "scenario_name")
  } else {
    res_tmp <- res_out
  }

  # Ensure skipped_reason exists before filtering (absent in legacy outputs)
  if (!"skipped_reason" %in% names(res_tmp)) {
    res_tmp <- dplyr::mutate(res_tmp, skipped_reason = NA_character_)
  }

  res_tmp <- res_tmp %>%
    dplyr::filter(is.na(skipped_reason)) %>%
    mutate(summary_type_label = factor(summary_type, levels = 1:5,
                                       labels = c("Median+Range", "Median+IQR",
                                                  "Mean+SD", "Freq Table", "Mixed")),
           n_obs = n_obs_mean) %>%
    mutate(
      n_obs_bucket = case_when(
        n_obs == 5  ~ "5",
        n_obs == 10 ~ "10",
        n_obs == 20 ~ "20",
        n_obs > 25  ~ "25+",
      ) %>% factor(levels = c("5", "10", "20", "25+")),
      n_datasets_bucket = case_when(
        n_datasets < 10 ~ "<10",
        n_datasets < 20 ~ "<20",
        n_datasets < 30 ~ "<30",
        n_datasets >= 30 ~ "30+",
      ) %>% factor(levels = c("<10", "<20", "<30","30+"))
    )


  convergence_summary <- res_tmp %>% group_by(scenario_idx, dist_type, summary_type_label, n_datasets_bucket, n_obs_bucket) %>%
    summarise( convergence_rate = mean(converged),.groups = "drop" ) %>%
    filter(!is.na(summary_type_label))

  plt <- ggplot(convergence_summary, aes(x = n_obs_bucket, y = convergence_rate, color = n_datasets_bucket, shape = n_obs_bucket)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
    geom_point(alpha = 0.7, size = 1.5, position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4)) +
    scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)) +
    scale_color_aaas() +
    facet_grid(summary_type_label ~ dist_type, labeller = label_value, scales = "free_y") +
    labs(title = "Convergence ratio of Bayesian data-synthesis models",
         x = "Number of observations", y = "Convergence ratio", color = "N datasets", shape = "N obs") +
    theme_minimal() +
    theme(axis.text.x = element_text(hjust = 1))

  return(plt)
}


#' Plot true CDFs for simulation study input scenarios
#'
#' Generates a faceted CDF plot for all distribution families used in the
#' simulation study, coloured by family (Lancet palette) and differentiated
#' by linetype for Burr XII and generalised gamma sub-scenarios. CDFs are
#' evaluated at the population mean (\code{loc = mu0}); between-study
#' heterogeneity (\code{tau = 0.4}) is not shown.
#'
#' @return A \code{ggplot} object.
#' @export
generate_cdf_plot_simulation_study_input <- function()
{
  # ── Parameter table ──────────────────────────────────────────────────────────
  scenarios <- tibble::tribble(
    ~label,                              ~dist_type,  ~mu0,    ~phi, ~kappa,
    "Lognormal",                         "lognormal", 2.00000, 0.35,   1.0,
    "Gamma",                             "gamma",     2.00000, 3.50,   1.0,
    "Weibull",                           "weibull",   2.00000, 2.00,   1.0,
    "Burr XII (\u03c6=2, \u03ba=2)",    "burr12",    1.94591, 2.00,   2.0,
    "Burr XII (\u03c6=3, \u03ba=2)",    "burr12",    1.94591, 3.00,   2.0,
    "Burr XII (\u03c6=2, \u03ba=5)",    "burr12",    1.94591, 2.00,   5.0,
    "Burr XII (\u03c6=3, \u03ba=5)",    "burr12",    1.94591, 3.00,   5.0,
    "Burr XII (\u03c6=2.5, \u03ba=3)",  "burr12",    1.94591, 2.50,   3.0,
    "GG (Q=0.1)",                        "gengamma",  1.94591, 0.50,   0.1,
    "GG (Q=0.5)",                        "gengamma",  1.94591, 0.50,   0.5,
    "GG (Q=1.0)",                        "gengamma",  1.94591, 0.50,   1.0,
    "GG (Q=2.0)",                        "gengamma",  1.94591, 0.50,   2.0,
    "GG (Q=3.0)",                        "gengamma",  1.94591, 0.50,   3.0
  ) |>
    mutate(dist_label = factor(
      dist_type,
      levels = c("lognormal","gamma","weibull","burr12","gengamma"),
      labels = c("Lognormal","Gamma","Weibull","Burr XII","Generalised Gamma")
    ))
  
  # ── CDF function ─────────────────────────────────────────────────────────────
  pcdf <- function(x, dist_type, mu0, phi, kappa) {
    switch(dist_type,
           lognormal = plnorm(x, meanlog = mu0, sdlog = phi),
           gamma     = pgamma(x, shape = phi, rate = phi / exp(mu0)),
           weibull   = pweibull(x, shape = phi, scale = exp(mu0)),
           burr12    = 1 - (1 + (x / exp(mu0))^phi)^(-kappa),
           gengamma  = {
             gs <- 1 / kappa^2
             u  <- exp((log(x) - mu0) * kappa / phi) / kappa^2
             pgamma(u, shape = gs, rate = 1)
           }
    )
  }
  
  # ── Build CDF data ────────────────────────────────────────────────────────────
  x_grid <- seq(0.1, 30, length.out = 600)
  
  cdf_data <- scenarios |>
    rowwise() |>
    mutate(cdf = list(tibble(x = x_grid,
                             y = pcdf(x_grid, dist_type, mu0, phi, kappa)))) |>
    ungroup() |>
    unnest(cdf)
  
  # ── Scales ───────────────────────────────────────────────────────────────────
  # Linetypes: single-line families → solid; multi-line families → varied
  lt_values <- c(
    "Lognormal"                         = "solid",
    "Gamma"                             = "solid",
    "Weibull"                           = "solid",
    "Burr XII (\u03c6=2, \u03ba=2)"    = "solid",
    "Burr XII (\u03c6=3, \u03ba=2)"    = "dashed",
    "Burr XII (\u03c6=2, \u03ba=5)"    = "dotted",
    "Burr XII (\u03c6=3, \u03ba=5)"    = "dotdash",
    "Burr XII (\u03c6=2.5, \u03ba=3)"  = "longdash",
    "GG (Q=0.1)"                        = "solid",
    "GG (Q=0.5)"                        = "dashed",
    "GG (Q=1.0)"                        = "dotted",
    "GG (Q=2.0)"                        = "dotdash",
    "GG (Q=3.0)"                        = "longdash"
  )
  
  # Only show Burr XII and GG sub-scenarios in the linetype legend
  lt_breaks <- c(
    "Burr XII (\u03c6=2, \u03ba=2)",  "Burr XII (\u03c6=3, \u03ba=2)",
    "Burr XII (\u03c6=2, \u03ba=5)",  "Burr XII (\u03c6=3, \u03ba=5)",
    "Burr XII (\u03c6=2.5, \u03ba=3)",
    "GG (Q=0.1)", "GG (Q=0.5)", "GG (Q=1.0)", "GG (Q=2.0)", "GG (Q=3.0)"
  )
  
  panel_labels <- c(
    lognormal = "Lognormal", gamma = "Gamma", weibull = "Weibull",
    burr12 = "Burr XII",    gengamma = "Generalised Gamma"
  )
  
  # ── Plot ─────────────────────────────────────────────────────────────────────
  ggplot(cdf_data, aes(x = x, y = y,
                       colour   = dist_label,
                       linetype = label)) +
    geom_line(linewidth = 0.8) +
    facet_wrap(
      ~factor(dist_type, levels = c("lognormal","gamma","weibull","burr12","gengamma")),
      ncol     = 2,
      scales   = "free_x",
      labeller = as_labeller(panel_labels)
    ) +
    ggsci::scale_colour_lancet(name = "Distribution") +
    scale_linetype_manual(
      values = lt_values,
      breaks = lt_breaks,
      name   = "Sub-scenario"
    ) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       breaks = seq(0, 1, 0.25)) +
    labs(
      x       = "Delay (days)",
      y       = "Cumulative probability",
      title   = "True CDFs at population mean (\u03bc\u2080)",
      caption = "loc\u00a0=\u00a0\u03bc\u2080; between-study heterogeneity (\u03c4\u00a0=\u00a00.4) not shown"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position      = c(0.75, 0.17),   # centre of empty bottom-right cell
      legend.justification = c(0.5, 0.5),
      legend.box           = "vertical",
      legend.box.spacing   = unit(2, "pt"),
      legend.text          = element_text(size = 8),
      legend.title         = element_text(size = 9, face = "bold"),
      legend.background    = element_rect(fill = "white", colour = "grey80"),
      legend.key.width     = unit(1.2, "cm"),
      strip.background     = element_rect(fill = "grey92"),
      panel.grid.minor     = element_blank()
    ) +
    guides(
      colour   = guide_legend(
        order        = 1,
        nrow         = 1,          # single horizontal row of 5
        override.aes = list(linetype = "solid", linewidth = 1)
      ),
      linetype = guide_legend(
        order        = 2,
        ncol         = 2,          # 2 cols × 5 rows beneath the colour row
        override.aes = list(colour = "grey30")
      )
    )
}


#' Matched-moments distribution comparison plot
#'
#' Solves for the parameters of each distribution family such that all curves
#' share the same mean and coefficient of variation (CV) as the reference
#' Gamma scenario (mu0\,=\,2, phi\,=\,3.5). The resulting PDFs are plotted on
#' a faceted panel so that differences in distributional \emph{shape} — tail
#' heaviness, skewness, modality — are visible even when the first two moments
#' are identical.
#'
#' @param burr_kappas Numeric vector of kappa (k) values for Burr XII curves.
#'   Default: \code{c(2, 3, 5)}.
#' @param gg_kappas Numeric vector of Q values for the generalised gamma curves.
#'   Default: \code{c(0.1, 0.5, 1.0, 2.0, 3.0)}.
#' @return A \code{ggplot} object.
#' @export
generate_matched_moments_plot <- function(burr_kappas = 2,
                                          gg_kappas   = c(0.5, 1.5)) {

  # ── Target moments (Gamma: mu0=2, phi=3.5) ────────────────────────────────
  target_mean <- exp(2.0)
  target_cv   <- 1 / sqrt(3.5)   # ≈ 0.5345

  # ── CV functions (exp(mu0) cancels in the ratio) ──────────────────────────
  cv_weibull <- function(phi) {
    sqrt(gamma(1 + 2/phi) / gamma(1 + 1/phi)^2 - 1)
  }
  cv_burr12 <- function(phi, kappa) {
    m1 <- kappa * exp(lbeta(kappa - 1/phi, 1 + 1/phi))
    m2 <- kappa * exp(lbeta(kappa - 2/phi, 1 + 2/phi))
    sqrt(m2 / m1^2 - 1)
  }
  cv_gengamma <- function(phi, kappa) {
    gs      <- 1 / kappa^2
    log_cv2 <- lgamma(gs + 2*phi/kappa) + lgamma(gs) - 2*lgamma(gs + phi/kappa)
    sqrt(exp(log_cv2) - 1)
  }

  # ── Solve for (mu0, phi) per distribution ────────────────────────────────
  # Lognormal — closed form
  phi_ln  <- sqrt(log(1 + target_cv^2))
  mu0_ln  <- log(target_mean) - phi_ln^2 / 2

  # Gamma — already at reference
  phi_gam <- 1 / target_cv^2   # = 3.5
  mu0_gam <- log(target_mean)  # = 2.0

  # Weibull — numerical
  phi_w <- uniroot(function(phi) cv_weibull(phi) - target_cv, c(0.1, 20))$root
  mu0_w <- log(target_mean / gamma(1 + 1/phi_w))

  # Burr XII — one curve per kappa
  burr_list <- lapply(burr_kappas, function(kappa) {
    lb  <- 2 / kappa + 1e-6   # requires kappa*phi > 2 for variance
    phi <- uniroot(function(phi) cv_burr12(phi, kappa) - target_cv,
                   c(lb, 20))$root
    m1  <- kappa * exp(lbeta(kappa - 1/phi, 1 + 1/phi))
    mu0 <- log(target_mean) - log(m1)
    list(label = paste0("Burr XII (\u03ba=", kappa, ")"),
         dist_type = "burr12", mu0 = mu0, phi = phi, kappa = kappa)
  })

  # GG — one curve per Q (kappa)
  gg_list <- lapply(gg_kappas, function(kappa) {
    gs  <- 1 / kappa^2
    phi <- uniroot(function(phi) cv_gengamma(phi, kappa) - target_cv,
                   c(1e-4, 20))$root
    mu0 <- log(target_mean) -
      (2*phi/kappa) * log(kappa) -
      lgamma(gs + phi/kappa) + lgamma(gs)
    list(label = paste0("GG (Q=", kappa, ")"),
         dist_type = "gengamma", mu0 = mu0, phi = phi, kappa = kappa)
  })

  # ── Parameter table ───────────────────────────────────────────────────────
  list_to_row <- function(p)
    tibble::tibble(label = p$label, dist_type = p$dist_type,
                   mu0 = p$mu0, phi = p$phi, kappa = p$kappa)

  params <- dplyr::bind_rows(
    tibble::tibble(
      label     = c("Lognormal", "Gamma", "Weibull"),
      dist_type = c("lognormal", "gamma", "weibull"),
      mu0       = c(mu0_ln, mu0_gam, mu0_w),
      phi       = c(phi_ln, phi_gam, phi_w),
      kappa     = 1.0
    ),
    dplyr::bind_rows(lapply(burr_list, list_to_row)),
    dplyr::bind_rows(lapply(gg_list,   list_to_row))
  ) |>
    dplyr::mutate(
      dist_label = factor(
        dist_type,
        levels = c("lognormal","gamma","weibull","burr12","gengamma"),
        labels = c("Lognormal","Gamma","Weibull","Burr XII","Generalised Gamma")
      )
    )

  # ── PDF function ──────────────────────────────────────────────────────────
  dpdf <- function(x, dist_type, mu0, phi, kappa) {
    switch(dist_type,
      lognormal = dlnorm(x, meanlog = mu0, sdlog = phi),
      gamma     = dgamma(x, shape = phi, rate = phi / exp(mu0)),
      weibull   = dweibull(x, shape = phi, scale = exp(mu0)),
      burr12    = {
        lambda <- exp(mu0)
        phi * kappa / lambda * (x/lambda)^(phi-1) *
          (1 + (x/lambda)^phi)^(-(kappa+1))
      },
      gengamma  = {
        gs <- 1 / kappa^2
        w  <- (log(x) - mu0) / phi
        exp(log(kappa) - log(phi) - log(x) +
              gs*log(gs) + gs*kappa*w - gs*exp(kappa*w) - lgamma(gs))
      }
    )
  }

  # ── Build PDF data ─────────────────────────────────────────────────────────
  x_grid <- seq(0.01, 30, length.out = 600)

  pdf_data <- params |>
    dplyr::rowwise() |>
    dplyr::mutate(pdf = list(tibble::tibble(
      x       = x_grid,
      density = dpdf(x_grid, dist_type, mu0, phi, kappa)
    ))) |>
    dplyr::ungroup() |>
    tidyr::unnest(pdf)

  # ── Linetype mapping ───────────────────────────────────────────────────────
  lt_pool    <- c("solid","dashed","dotted","dotdash","longdash","twodash")
  burr_lbls  <- sapply(burr_list, `[[`, "label")
  gg_lbls    <- sapply(gg_list,   `[[`, "label")

  lt_values <- c(
    stats::setNames(rep("solid", 3), c("Lognormal","Gamma","Weibull")),
    stats::setNames(lt_pool[seq_along(burr_kappas)], burr_lbls),
    stats::setNames(lt_pool[seq_along(gg_kappas)],   gg_lbls)
  )

  # ── Plot ───────────────────────────────────────────────────────────────────
  ggplot2::ggplot(
    pdf_data,
    ggplot2::aes(x = x, y = density, colour = dist_label, linetype = label)
  ) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_vline(
      xintercept = target_mean, linetype = "dotted",
      colour = "grey50", linewidth = 0.4
    ) +
    ggsci::scale_colour_lancet(name = "Distribution") +
    ggplot2::scale_linetype_manual(
      values = lt_values,
      breaks = c(burr_lbls, gg_lbls),
      name   = "Sub-scenario"
    ) +
    ggplot2::scale_x_continuous(limits = c(0, 30), breaks = seq(0, 30, 10)) +
    ggplot2::scale_y_continuous(labels = scales::label_number(accuracy = 0.001)) +
    ggplot2::labs(
      x        = "Delay (days)",
      y        = "Density",
      title    = "Matched-moments distribution comparison",
      subtitle = sprintf(
        "All curves: mean\u00a0=\u00a0%.2f days, CV\u00a0=\u00a0%.3f (SD\u00a0\u2248\u00a0%.2f days)",
        target_mean, target_cv, target_mean * target_cv
      ),
      caption  = paste0(
        "Dotted line marks the common mean (",
        round(target_mean, 2), " days). ",
        "Parameters solved by moment matching."
      )
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      legend.position  = "right",
      legend.text      = ggplot2::element_text(size = 9),
      legend.title     = ggplot2::element_text(size = 10, face = "bold"),
      legend.key.width = ggplot2::unit(1.2, "cm"),
      panel.grid.minor = ggplot2::element_blank()
    ) +
    ggplot2::guides(
      colour   = ggplot2::guide_legend(
        order        = 1,
        override.aes = list(linetype = "solid", linewidth = 1)
      ),
      linetype = ggplot2::guide_legend(
        order        = 2,
        override.aes = list(colour = "grey30")
      )
    )
}


# =============================================================================
# Main analysis figure
# =============================================================================

# ── Internal constants ────────────────────────────────────────────────────────

# One colour per distribution (matches the vignette palette)
.DIST_COLORS <- c(
  lognormal = "#2166AC",   # blue
  gamma     = "#1A9641",   # green
  weibull   = "#D73027",   # red
  burr      = "#762A83",   # purple
  gengamma  = "#E08214"    # orange
)

# Human-readable distribution labels for in-panel annotation
.DIST_LABELS <- c(
  lognormal = "Log-normal",
  gamma     = "Gamma",
  weibull   = "Weibull",
  burr      = "Burr\u00a0XII",
  gengamma  = "Gen.\u00a0Gamma"
)

# compute_predictive_cdf() uses "gg" for generalised gamma, not "gengamma"
.DIST_CDF_NAME <- c(
  lognormal = "lognormal",
  gamma     = "gamma",
  weibull   = "weibull",
  burr      = "burr",
  gengamma  = "gg"
)

# Qualitative palette for subgroup lines (up to 8; ColorBrewer Set1 + extras)
.SUBGROUP_PALETTE <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00",
  "#984EA3", "#A65628", "#F781BF", "#666666"
)

# Default pathogen display labels
.PATHOGEN_LABELS <- c(
  Nipah         = "Nipah",
  MVD           = "Marburg (MVD)",
  EVD           = "Ebola (EVD)",
  Lassa         = "Lassa fever",
  SARS          = "SARS",
  MERS          = "MERS",
  Zika          = "Zika",
  Measles       = "Measles",
  Mpox          = "Mpox",
  Cholera       = "Cholera",
  RVF           = "Rift Valley fever",
  CCHF          = "CCHF",
  COVID_19      = "COVID-19",
  Dengue        = "Dengue",
  YFV           = "Yellow fever",
  Typhoid       = "Typhoid",
  Smallpox      = "Smallpox",
  Flu           = "Influenza"
)

# ── Internal panel helpers ────────────────────────────────────────────────────

# Placeholder panel shown for pathogens whose results are not yet available
.pending_panel <- function(label, base_size = 9) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.55, label = label,
                      hjust = 0.5, vjust = 0.5, size = 3.2,
                      fontface = "bold", colour = "gray40") +
    ggplot2::annotate("text", x = 0.5, y = 0.42, label = "No results yet",
                      hjust = 0.5, vjust = 0.5, size = 2.4,
                      colour = "gray60", fontface = "italic") +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::theme_void(base_size = base_size) +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(
        fill = "gray97", colour = "gray80", linewidth = 0.4
      )
    )
}

# Panel listing pathogens for which no systematic review data are available
.no_data_panel <- function(pathogen_names, base_size = 9) {
  n      <- length(pathogen_names)
  n_col1 <- ceiling(n / 2L)
  col1   <- pathogen_names[seq_len(n_col1)]
  col2   <- if (n > n_col1) pathogen_names[(n_col1 + 1L):n] else character(0L)

  y_start <- 0.86
  y_step  <- min(0.11, 0.80 / max(n_col1, 1L))

  p <- ggplot2::ggplot() +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::annotate(
      "text", x = 0.5, y = 0.97,
      label = "No systematic review data available",
      hjust = 0.5, vjust = 1, fontface = "bold",
      size = 2.8, colour = "gray20"
    ) +
    ggplot2::annotate(
      "segment", x = 0.05, xend = 0.95, y = 0.90, yend = 0.90,
      colour = "gray70", linewidth = 0.3
    ) +
    ggplot2::theme_void(base_size = base_size) +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(
        fill = "gray97", colour = "gray80", linewidth = 0.4
      )
    )

  for (i in seq_along(col1)) {
    p <- p + ggplot2::annotate(
      "text",
      x = 0.04, y = y_start - (i - 1L) * y_step,
      label = paste0("\u2022 ", col1[i]),
      hjust = 0, vjust = 1, size = 2.3, colour = "gray30"
    )
  }
  for (i in seq_along(col2)) {
    p <- p + ggplot2::annotate(
      "text",
      x = 0.52, y = y_start - (i - 1L) * y_step,
      label = paste0("\u2022 ", col2[i]),
      hjust = 0, vjust = 1, size = 2.3, colour = "gray30"
    )
  }
  p
}

# Stored analyses that are not subgroups.
.MAIN_ANALYSES <- c("all", "filtered", "filtered_by_family", "with_sensitivity", "tau_half_normal",
                    "tau_lognormal", "no_mean_sd")

# Can this stored result be weighted and reported? Same rule as
# fit_with_escalation(), Rhat below the threshold and under 1% divergences.
# FALSE for missing, skipped and failed fits, and on any error.
.result_is_usable <- function(result, rhat_threshold = 1.05, max_div_rate = 0.01) {
  if (is.null(result) || isTRUE(result$skipped) || is.null(result$fit)) return(FALSE)
  tryCatch({
    rhat <- if (!is.null(result$max_rhat)) result$max_rhat else
      max(rstan::summary(result$fit)$summary[, "Rhat"], na.rm = TRUE)
    div  <- unlist(lapply(rstan::get_sampler_params(result$fit, inc_warmup = FALSE),
                          function(x) x[, "divergent__"]))
    is.finite(rhat) && rhat < rhat_threshold && mean(div) < max_div_rate
  }, error = function(e) FALSE)
}

# A generalised gamma fit whose data failed the identifiability gate. Such
# fits are reported but take no part in family weights or the headline choice.
.gg_gate_failed <- function(result) isFALSE(result$gg_gate)

# Build the CDF panel for one pathogen.
#
# Shows the posterior predictive CDF (ribbon + median line) for the overall
# "filtered" analysis, with dashed/dotted segments marking the P50 and P95
# uncertainty ranges.  Subgroup median CDFs are overlaid as thinner lines in a
# qualitative colour palette; the overall analysis is identified by the thicker
# line and its ribbon — it does not appear in the legend to keep the legend
# compact.  The chosen distribution is annotated in the bottom-right corner.
.build_pathogen_panel <- function(
  pathogen_label,
  result_filtered,    # all_results[[p]][["filtered"]][[best_dist]]
  subgroup_results,   # named list: sg → all_results[[p]][[sg]][[best_dist]]
  best_dist,
  best_weight   = NULL,
  x_max         = NULL,   # NULL → auto-derive from 99th pct; numeric → use as-is
  n_draws       = 500L,
  max_subgroups = 8L,
  base_size     = 9,
  show_title    = TRUE,   # set FALSE to suppress the panel title
  point_highlights = NULL # numeric vector of x-days to mark with red stars
) {
  dist_col   <- .DIST_COLORS[[best_dist]]
  dist_label <- .DIST_LABELS[[best_dist]]
  cdf_dname  <- .DIST_CDF_NAME[[best_dist]]

  # ── Dynamic x_max: nearest 5-day step at or above the 99th percentile ─────
  if (is.null(x_max)) {
    cdf_coarse <- tryCatch(
      compute_predictive_cdf(
        result_filtered$fit, cdf_dname,
        x_seq   = seq(0, 150, length.out = 100L),
        n_draws = 50L
      ),
      error = function(e) NULL
    )
    x99 <- if (!is.null(cdf_coarse)) {
      idx <- which(cdf_coarse$summary$median >= 0.99)[1L]
      if (!is.na(idx)) cdf_coarse$summary$x[idx] else 60
    } else 60
    # Round up to the nearest 5-day boundary, then add an extra 5-day buffer
    x_max <- max(10, ceiling(x99 / 5) * 5 + 5L)
  }

  x_seq <- seq(0, x_max, length.out = 300L)

  # ── Overall (filtered) CDF ─────────────────────────────────────────────────
  # Quantile intervals use a longer grid than the one plotted.
  cdf_ov <- compute_predictive_cdf(
    result_filtered$fit, cdf_dname,
    x_seq = .quantile_grid(x_max, n = 300L), n_draws = n_draws
  )
  q_df <- extract_quantiles(
    cdf_ov$summary, probs = c(0.5, 0.95), cdf_mat = cdf_ov$cdf_mat
  )
  cdf_ov$summary <- cdf_ov$summary[seq_along(x_seq), ]
  overall_df <- dplyr::mutate(cdf_ov$summary, analysis_ = "Overall")

  # ── Subgroup CDFs ──────────────────────────────────────────────────────────
  sg_show <- head(names(subgroup_results), max_subgroups)
  sg_dfs  <- list()
  for (sg in sg_show) {
    r <- subgroup_results[[sg]]
    if (is.null(r) || is.null(r$fit)) next
    sg_cdf <- tryCatch(
      compute_predictive_cdf(
        r$fit, cdf_dname,
        x_seq   = x_seq,
        n_draws = ceiling(n_draws / 2L)
      ),
      error = function(e) NULL
    )
    if (!is.null(sg_cdf))
      sg_dfs[[sg]] <- dplyr::mutate(sg_cdf$summary, analysis_ = sg)
  }

  n_sg   <- length(sg_dfs)
  all_df <- dplyr::bind_rows(c(list(overall_df), sg_dfs))
  all_df$analysis_ <- factor(all_df$analysis_,
                              levels = c("Overall", names(sg_dfs)))

  # ── Colour / size scales ───────────────────────────────────────────────────
  sg_cols   <- if (n_sg > 0L)
    setNames(.SUBGROUP_PALETTE[seq_len(n_sg)], names(sg_dfs))
  else
    character(0L)

  color_map <- c("Overall" = dist_col, sg_cols)
  lwd_map   <- c("Overall" = 0.9,  setNames(rep(0.55, n_sg), names(sg_dfs)))
  alpha_map <- c("Overall" = 1.0,  setNames(rep(0.80, n_sg), names(sg_dfs)))

  # ── Plot ───────────────────────────────────────────────────────────────────
  p <- ggplot2::ggplot(all_df, ggplot2::aes(x = x)) +

    # 95 % credible ribbon — overall only
    ggplot2::geom_ribbon(
      data  = dplyr::filter(all_df, analysis_ == "Overall"),
      ggplot2::aes(ymin = low, ymax = high),
      fill  = dist_col, alpha = 0.15, colour = NA
    ) +

    # Median CDF lines for all analyses
    ggplot2::geom_line(
      ggplot2::aes(y         = median,
                   colour    = analysis_,
                   linewidth = analysis_,
                   alpha     = analysis_)
    ) +

    # P50 and P95 uncertainty segments (overall only, dashed)
    ggplot2::geom_segment(
      data = q_df,
      ggplot2::aes(x = x_low, xend = x_high,
                   y = quantile, yend = quantile),
      colour    = dist_col,
      linetype  = "dashed",
      linewidth = 0.35,
      alpha     = 0.70
    ) +

    # Highlighted observations (e.g. external case reports not used in inference)
    # Rendered as upward-pointing red arrows terminating at the CDF curve.
    {
      if (!is.null(point_highlights) && length(point_highlights) > 0L) {
        hi_y  <- stats::approx(overall_df$x, overall_df$median,
                               xout = point_highlights, rule = 2)$y
        hi_df <- data.frame(x = point_highlights, y = hi_y)
        ggplot2::geom_segment(
          data        = hi_df,
          ggplot2::aes(x = x, xend = x, y = y - 0.20, yend = y - 0.01),
          colour      = "red",
          linewidth   = 0.5,
          arrow       = ggplot2::arrow(
            length = ggplot2::unit(0.15, "cm"),
            type   = "closed"
          ),
          inherit.aes = FALSE
        )
      } else {
        NULL
      }
    } +

    # Scales — legend shows only subgroups; "Overall" is identified by the ribbon
    ggplot2::scale_colour_manual(
      values = color_map,
      breaks = names(sg_cols)
    ) +
    ggplot2::scale_linewidth_manual(values = lwd_map,   guide = "none") +
    ggplot2::scale_alpha_manual(     values = alpha_map, guide = "none") +
    ggplot2::scale_y_continuous(
      breaks = c(0, 0.25, 0.5, 0.75, 0.95, 1),
      labels = c("0", ".25", ".5", ".75", ".95", "1"),
      limits = c(0, 1), expand = c(0, 0)
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, x_max), expand = c(0.01, 0)
    ) +
    ggplot2::labs(
      title  = if (isTRUE(show_title)) pathogen_label else NULL,
      x      = "Days",
      y      = "Cumulative probability",
      colour = NULL
    ) +

    # Distribution name — bottom-right, colour-coded, italic.
    # Parameters (phi, kappa, mean) are omitted here; see the parameter table.
    {
      # Sanitise the distribution label: replace non-breaking spaces (\u00a0)
      # with ordinary spaces so the plotmath parser accepts them inside quotes.
      dl_safe <- gsub("\u00a0", " ", dist_label)
      annot_label <- sprintf("italic('%s')", dl_safe)

      ggplot2::annotate(
        "text",
        x = x_max * 0.97, y = 0.02,
        label  = annot_label,
        colour = dist_col,
        size   = 3.5,
        hjust  = 1, vjust = 0,
        parse  = TRUE
      )
    }

  # Model weight annotation — only when one distribution clearly dominates
  if (!is.null(best_weight) && best_weight >= 0.75) {
    p <- p + ggplot2::annotate(
      "text",
      x = x_max * 0.03, y = 0.97,
      label  = sprintf("w = %.2f", best_weight),
      colour = "gray50", size = 2.0, hjust = 0, vjust = 1
    )
  }

  p +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(
        hjust = 0.5, face = "bold", size = base_size,
        margin = ggplot2::margin(b = 2)
      ),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major   = ggplot2::element_line(colour = "gray92"),
      # Subgroup legend: bottom-right, anchored at its bottom-right corner so
      # it sits just above the distribution / parameter annotation text.
      legend.position      = if (n_sg > 0L) c(0.97, 0.26) else "none",
      legend.justification = c(1, 0),
      legend.text        = ggplot2::element_text(size = base_size * 0.72),
      legend.key.size    = ggplot2::unit(0.28, "cm"),
      legend.key.width   = ggplot2::unit(0.45, "cm"),
      legend.background  = ggplot2::element_rect(
        fill = "white", colour = "gray80", linewidth = 0.3
      ),
      legend.margin      = ggplot2::margin(2, 4, 2, 4),
      axis.title         = ggplot2::element_text(size = base_size * 0.85),
      axis.text          = ggplot2::element_text(size = base_size * 0.75),
      plot.margin        = ggplot2::margin(3, 5, 3, 5)
    )
}


# ── Exported functions ────────────────────────────────────────────────────────

#' Compute LOO-based model weights for all pathogens
#'
#' @description
#' For each pathogen, computes Leave-One-Out cross-validation (LOO-CV) for
#' every valid distribution fit in the chosen `analysis` slot, then converts
#' the ELPD differences into pseudo-Bayes-factor model weights.
#'
#' **Why not bridge sampling?**  `bridgesampling::bridge_sampler()` requires
#' the compiled C++ Stan model to be present in memory.  When a `stanfit` is
#' saved to RDS and reloaded the internal model object is not serialised and
#' the call fails.  LOO-CV operates entirely on the stored MCMC draws
#' (`log_lik` parameter) so it works correctly on reloaded fits.
#'
#' **Method**: each study is one left-out unit, whatever its format, so a
#' study's `log_lik` terms are summed before `loo::loo()`. Only fits with
#' acceptable Rhat and divergences are compared, and a generalised gamma fit
#' whose data failed its identifiability gate is left out. Weights are stacking weights;
#' with a single study, or if stacking fails, they are a softmax of the ELPDs
#' instead. The `"method"` attribute of each entry says which was used.
#'
#' @param all_results Nested list produced by `analysis/main_analysis.R`.
#' @param analysis Character scalar.  Which analysis slot to use
#'   (default `"filtered"`).
#'
#' @return A named list, one entry per pathogen.  Each entry is a named
#'   numeric vector of model weights (summing to 1) sorted in decreasing
#'   order, keyed by distribution name.  Pathogens with fewer than one valid
#'   fit return `NULL`.
#'
#' @seealso [plot_main_figure()]
#' @export
compute_pathogen_model_bayes_factors <- function(all_results, analysis = "filtered") {
  pathogens     <- names(all_results)
  result        <- vector("list", length(pathogens))
  names(result) <- pathogens

  for (pathogen in pathogens) {
    dist_results <- all_results[[pathogen]][[analysis]]
    if (is.null(dist_results)) next

    loo_list <- .pathogen_family_loo_list(dist_results)
    if (length(loo_list) == 0L) next

    w <- .stacking_weights_safe(loo_list, context = pathogen)
    if (!anyNA(w)) result[[pathogen]] <- w
  }

  result
}

# Compute per-family loo::loo() objects for one pathogen's dist_results list
# (e.g. all_results[[pathogen]][["filtered"]]), with one term per study.
# Shared by compute_pathogen_model_bayes_factors() and
# compute_pathogen_model_averaging_table() so both use identical fits.
#
# elpd_loo is a sum over studies, so families are compared on the datasets they
# share. main_analysis.R fits them all to one set; the restriction matters for
# results where they differ.
#
# @return A named list of `loo` objects (only families where loo()
#   succeeded), with `attr(., "common_datasets")` set. Empty list if no
#   family is usable or no datasets are common to all of them.
.pathogen_family_loo_list <- function(dist_results) {
  usable <- Filter(function(nm) {
    r <- dist_results[[nm]]
    .result_is_usable(r) && !is.null(r$datasets) && !.gg_gate_failed(r)
  }, names(dist_results))
  if (length(usable) == 0L) return(list())

  common_datasets <- Reduce(intersect, lapply(usable, function(nm) names(dist_results[[nm]]$datasets)))
  if (length(common_datasets) == 0L) return(list())

  loo_list <- list()
  for (dist_name in usable) {
    r <- dist_results[[dist_name]]

    lo <- tryCatch({
      ll <- .study_log_lik(rstan::extract(r$fit, "log_lik")$log_lik, names(r$datasets))
      loo::loo(ll[, common_datasets, drop = FALSE])
    }, error = function(e) {
      message("  [WARN] loo() failed for ", dist_name, ": ", conditionMessage(e))
      NULL
    })

    if (!is.null(lo)) loo_list[[dist_name]] <- lo
  }

  attr(loo_list, "common_datasets") <- common_datasets
  loo_list
}

# Log-likelihood per study (draws x studies). Stan stores three terms per study
# in dataset order, with unused ones zero.
.study_log_lik <- function(log_lik, dataset_names) {
  n <- length(dataset_names)
  if (ncol(log_lik) != 3L * n) stop("log_lik does not have three terms per dataset")
  first <- 3L * seq_len(n) - 2L
  ll <- log_lik[, first, drop = FALSE] + log_lik[, first + 1L, drop = FALSE] +
    log_lik[, first + 2L, drop = FALSE]
  colnames(ll) <- dataset_names
  bad <- colSums(!is.finite(ll)) > 0
  if (any(bad)) {
    stop("log_lik is not finite for: ", paste(dataset_names[bad], collapse = ", "))
  }
  ll
}

# Proper Bayesian stacking weights (Yao et al. 2018) from a named list of loo
# objects - Reviewer 2, point 11: "Stacking or model averaging would be
# appropriate" as an alternative to the plain ELPD-softmax ("pseudo-BF")
# weighting this replaced.
#
# Deliberately does NOT use loo::loo_model_weights()'s convenience wrapper:
# it validates that every loo object has identical dim() (which for a
# psis_loo object is c(n_posterior_draws, n_observations), not just the
# observation count), so it rejects a perfectly valid comparison whenever
# two families converged at different fit_with_escalation() tiers (e.g. one
# at "cheap" with 8000 draws, another needing "production" with 40000) -
# which happens routinely by design here, not as an edge case. Confirmed via
# a real run: 5 of 18 pathogens hit exactly this and silently fell back.
# The actual stacking computation (loo::stacking_weights()) only needs each
# model's pointwise elpd_loo (already reduced to one N-length vector,
# independent of how many draws produced it), so building that matrix
# directly and calling stacking_weights() bypasses the spurious check
# entirely - not a workaround for a bug, this is exactly what
# loo_model_weights.default() does internally before its own validation.
#
# The "method" attribute is "stacking", "elpd_softmax" or "single_family".
.stacking_weights_safe <- function(loo_list, context = "") {
  if (length(loo_list) == 1L)
    return(structure(setNames(1.0, names(loo_list)), method = "single_family"))

  # Weights compare models observation by observation, so the counts must match.
  # NA weights keep one affected pathogen from stopping the others.
  n_point <- vapply(loo_list, function(lo) nrow(lo$pointwise), integer(1))
  if (length(unique(n_point)) > 1L) {
    warning("No model weights for ", context, ", the models have different numbers of ",
            "studies (", paste(names(n_point), n_point, sep = " = ", collapse = ", "),
            ").", call. = FALSE)
    return(setNames(rep(NA_real_, length(loo_list)), names(loo_list)))
  }

  method <- "stacking"
  w <- tryCatch({
    if (n_point[[1]] < 2L) stop("stacking needs at least two studies")
    lpd_point <- do.call(cbind, lapply(loo_list, function(lo) lo$pointwise[, "elpd_loo"]))
    ww <- as.numeric(loo::stacking_weights(lpd_point))
    names(ww) <- names(loo_list)
    ww
  }, error = function(e) {
    message("  [WARN] stacking weights failed for ", context, ": ", conditionMessage(e),
            " - falling back to ELPD softmax.")
    method <<- "elpd_softmax"
    elpds  <- vapply(loo_list, function(lo) lo$estimates["elpd_loo", "Estimate"], numeric(1))
    elpd_c <- elpds - max(elpds)
    ww     <- exp(elpd_c) / sum(exp(elpd_c))
    names(ww) <- names(loo_list)
    ww
  })

  structure(sort(w, decreasing = TRUE), method = method)
}


#' Multi-family model comparison table (Reviewer 2, point 11)
#'
#' Reviewer 2: *"Pareto k diagnostics are not reported. Stacking or model
#' averaging would be appropriate, or at minimum a table of the median and
#' 95th percentile under all five families with weights."*
#' [compute_pathogen_model_bayes_factors()] already computes stacking
#' weights but only returns them (discarding the per-family LOO fit
#' reliability and predictive quantities); this returns the full row-per-
#' pathogen-per-family table the point asks for, reusing the identical LOO
#' fits (same common-dataset restriction) so the weights in both outputs
#' always agree.
#'
#' @param all_results Nested list produced by `analysis/main_analysis.R`.
#' @param analysis Character scalar. Which analysis slot to use (default
#'   `"filtered"`).
#' @param probs Numeric vector `c(lo, mid, hi)` for the median/p95 credible
#'   interval (default `c(0.025, 0.5, 0.975)`, a 95% CI).
#'
#' @return A data frame, one row per (pathogen, family): `pathogen`,
#'   `family`, `n_datasets_common` (the common-dataset count the comparison
#'   is restricted to - see [compute_pathogen_model_bayes_factors()]),
#'   `weight`, `weight_method` (`"stacking"`, `"elpd_softmax"` or
#'   `"single_family"`), `elpd_loo`, `max_pareto_k`,
#'   `n_pareto_k_bad`/`pct_pareto_k_bad` (count/percent of LOO folds flagged
#'   "bad" or "very bad" by [loo::pareto_k_table()]'s sample-size-adjusted
#'   threshold), `median`, `p95` (posterior predictive, `"point (lo, hi)"`
#'   formatted, from [compute_predictive_cdf()] - the same machinery Table 1
#'   uses, not the Stan `pred_*` fields, for the reasons in
#'   `REVISION_TODO.md`'s task 17/68 entries).
#'
#' @section Cost:
#' Calls [compute_predictive_cdf()] once per (pathogen, family) row - unlike
#' [compute_pathogen_model_bayes_factors()] (LOO only, seconds per pathogen),
#' this takes roughly 15-20s per row. Budget several minutes for a full
#' 18-pathogen x up to 5-family table; cache the result rather than
#' recomputing.
#'
#' @seealso [compute_pathogen_model_bayes_factors()]
#' @export
compute_pathogen_model_averaging_table <- function(all_results, analysis = "filtered",
                                                    probs = c(0.025, 0.5, 0.975)) {
  pathogens <- names(all_results)
  rows <- list()

  for (pathogen in pathogens) {
    dist_results <- all_results[[pathogen]][[analysis]]
    if (is.null(dist_results)) next

    loo_list <- .pathogen_family_loo_list(dist_results)
    if (length(loo_list) == 0L) next
    common_datasets <- attr(loo_list, "common_datasets")

    w <- .stacking_weights_safe(loo_list, context = pathogen)

    for (dist_name in names(loo_list)) {
      lo <- loo_list[[dist_name]]
      r  <- dist_results[[dist_name]]

      k     <- lo$diagnostics$pareto_k
      k_tbl <- tryCatch(loo::pareto_k_table(lo), error = function(e) NULL)
      n_bad <- if (!is.null(k_tbl)) sum(k_tbl[-1, "Count"]) else NA_integer_
      pct_bad <- if (!is.null(k_tbl)) round(100 * n_bad / sum(k_tbl[, "Count"]), 1) else NA_real_

      cells <- tryCatch(
        .extract_fit_cells(r$fit, dist_name, probs, n_datasets = length(r$datasets)),
        error = function(e) { message("  [WARN] .extract_fit_cells failed for ",
                                       pathogen, "/", dist_name, ": ", conditionMessage(e)); NULL }
      )

      rows[[length(rows) + 1L]] <- data.frame(
        pathogen           = pathogen,
        family              = dist_name,
        n_datasets_common  = length(common_datasets),
        weight              = round(unname(w[[dist_name]]), 3),
        weight_method       = if (is.null(attr(w, "method"))) NA_character_ else attr(w, "method"),
        elpd_loo            = round(lo$estimates["elpd_loo", "Estimate"], 1),
        max_pareto_k        = round(max(k), 2),
        n_pareto_k_bad      = n_bad,
        pct_pareto_k_bad    = pct_bad,
        median              = if (!is.null(cells)) cells$median else NA_character_,
        p95                 = if (!is.null(cells)) cells$q95    else NA_character_,
        stringsAsFactors    = FALSE
      )
    }
  }

  if (length(rows) == 0L) return(data.frame())
  out <- do.call(rbind, rows)
  out[order(out$pathogen, -out$weight), ]
}


#' Build the main incubation-period analysis figure
#'
#' @description
#' Produces a multi-panel figure with one tile per pathogen.  Each tile shows
#' the posterior predictive CDF (95 % credible ribbon + median line) for the
#' best-fitting distribution selected by LOO-based model weights (pseudo-Bayes
#' factors; see [compute_pathogen_model_bayes_factors()]).  Dashed segments at the P50 and P95 marks span the 95 % posterior
#' uncertainty of those quantiles.
#'
#' When subgroup analyses are present (e.g. country or variant strata), their
#' median CDFs are overlaid as thin coloured lines without ribbons; the overall
#' "filtered" analysis remains the primary visual element.  The chosen
#' distribution is labelled in the bottom-right corner together with the
#' posterior median of the mean delay and shape parameter(s).  A model-weight
#' annotation (\eqn{w}) is shown in the top-left when one model clearly
#' dominates (\eqn{w \ge 0.75}).
#'
#' @param all_results Nested list produced by `analysis/main_analysis.R`.
#' @param pathogens Optional character vector of pathogen names to include.
#'   `NULL` (default) includes all.
#' @param pathogen_labels Optional named character vector overriding display
#'   labels (e.g. `c(COVID_19 = "COVID-19")`).
#' @param x_max Upper limit of the x-axis (days).  `NULL` (default) derives
#'   each panel's limit automatically as the nearest 5-day step at or above the
#'   99th percentile of the posterior predictive CDF (minimum 10 days).
#'   Alternatively, supply a single numeric applied to all panels, or a named
#'   numeric vector with per-pathogen overrides plus an optional `"default"`
#'   entry.
#' @param n_draws Integer.  Posterior draws for [compute_predictive_cdf()]
#'   for the overall analysis.  Subgroup CDFs use `ceiling(n_draws / 2)`.
#' @param model_weights Pre-computed output from [compute_pathogen_model_bayes_factors()].
#'   If `NULL`, weights are computed internally — this is slow (1–2 hours for
#'   a full set of pathogens).  Pre-compute and cache this object.
#' @param show_subgroups Logical.  Overlay subgroup median CDFs (default TRUE).
#' @param max_subgroups Integer.  Maximum subgroup lines per panel (default 8).
#' @param ncol Integer.  Columns in the assembled figure (default 4).
#' @param base_size Numeric.  Base font size for [ggplot2::theme_bw()]
#'   (default 9).
#' @param show_title Logical.  Show the overall figure title (default `TRUE`).
#' @param pathogen_highlights Optional named list, pathogen name to a numeric
#'   vector of days to mark on that pathogen's curve.
#'
#' @return A \pkg{patchwork} ggplot object.
#'
#' @seealso [compute_pathogen_model_bayes_factors()]
#' @export
plot_main_figure <- function(
  all_results,
  pathogens            = NULL,
  pathogen_labels      = NULL,
  x_max                = NULL,
  n_draws              = 500L,
  model_weights        = NULL,
  show_subgroups       = TRUE,
  max_subgroups        = 8L,
  ncol                 = 4L,
  base_size            = 9,
  show_title           = TRUE,
  pathogen_highlights  = NULL  # named list: pathogen key → numeric vector of x-days
) {

  # ── Pathogen subset filter ─────────────────────────────────────────────────
  if (!is.null(pathogens))
    all_results <- all_results[intersect(pathogens, names(all_results))]

  # ── Display labels ─────────────────────────────────────────────────────────
  labels <- .PATHOGEN_LABELS
  if (!is.null(pathogen_labels))
    labels[names(pathogen_labels)] <- pathogen_labels

  # ── Model weights ──────────────────────────────────────────────────────────
  if (is.null(model_weights)) {
    message(
      "No model_weights supplied, running compute_pathogen_model_bayes_factors() now.\n",
      "Consider pre-computing and caching: mw <- compute_pathogen_model_bayes_factors(all_results)\n",
      "This may take 1-2 hours for a full result set."
    )
    model_weights <- compute_pathogen_model_bayes_factors(all_results)
  }

  # ── Build per-pathogen panels ──────────────────────────────────────────────
  panels <- list()

  for (pathogen in names(all_results)) {
    label   <- labels[[pathogen]]
    if (is.null(label)) label <- pathogen

    weights <- model_weights[[pathogen]]
    if (is.null(weights) || length(weights) == 0L) {
      panels[[pathogen]] <- .pending_panel(label, base_size)
      next
    }

    # Walk through weight-ranked distributions until we find one that
    # (a) has a valid fit, and (b) has acceptable Rhat and divergences.
    # This guards against cases like Nipah where the top-weighted model
    # has poor mixing and produces implausible credible bands.
    best_dist    <- NULL
    best_wt      <- NULL
    filtered_res <- NULL

    for (.cand in names(weights)) {
      .r <- all_results[[pathogen]][["filtered"]][[.cand]]
      if (is.null(.r) || isTRUE(.r$skipped) || is.null(.r$fit)) next
      if (!.result_is_usable(.r)) {
        message("  [CONV] ", pathogen, "/", .cand,
                ": Rhat or divergences too high; skipping for figure.")
        next
      }
      best_dist    <- .cand
      best_wt      <- weights[[.cand]]
      filtered_res <- .r
      break
    }

    if (is.null(best_dist)) {
      message("  [WARN] ", pathogen, ": no converged fit found, using pending panel.")
      panels[[pathogen]] <- .pending_panel(label, base_size)
      next
    }

    # Resolve per-panel x_max
    # NULL → pass NULL to .build_pathogen_panel which auto-derives from 99th pct
    if (is.null(x_max)) {
      panel_xmax <- NULL
    } else if (length(x_max) > 1L) {
      panel_xmax <- x_max[[pathogen]]
      if (is.null(panel_xmax)) panel_xmax <- x_max[["default"]]
      if (is.null(panel_xmax)) panel_xmax <- NULL   # fall back to auto
    } else {
      panel_xmax <- x_max
    }

    # Subgroup results using the same distribution
    sg_results <- list()
    if (show_subgroups) {
      for (key in setdiff(names(all_results[[pathogen]]), .MAIN_ANALYSES)) {
        r <- all_results[[pathogen]][[key]][[best_dist]]
        if (.result_is_usable(r))
          sg_results[[key]] <- r
      }
    }

    panels[[pathogen]] <- tryCatch(
      .build_pathogen_panel(
        pathogen_label   = label,
        result_filtered  = filtered_res,
        subgroup_results = sg_results,
        best_dist        = best_dist,
        best_weight      = best_wt,
        x_max            = panel_xmax,
        n_draws          = n_draws,
        max_subgroups    = max_subgroups,
        base_size        = base_size,
        show_title       = TRUE,
        point_highlights = if (!is.null(pathogen_highlights)) pathogen_highlights[[pathogen]] else NULL
      ),
      error = function(e) {
        message("  [WARN] Panel build failed for '", pathogen,
                "': ", conditionMessage(e))
        .pending_panel(label, base_size)
      }
    )
  }

  # ── Assemble with patchwork ────────────────────────────────────────────────
  patchwork::wrap_plots(panels, ncol = ncol) +
    patchwork::plot_annotation(
      title = if (isTRUE(show_title)) "Incubation period distributions - main analysis" else NULL,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(
          face = "bold", size = base_size + 3L,
          hjust = 0.5, margin = ggplot2::margin(b = 8)
        )
      )
    )
}

#' Split main figure into three panels by data availability
#'
#' Calls [plot_main_figure()] three times — once per pathogen group — and
#' assembles the results into a single vertically-stacked figure labelled A,
#' B, and C.
#'
#' @param all_results Nested results list (same as [plot_main_figure()]).
#' @param group_a Character vector of pathogen keys for panel A (high data).
#' @param group_b Character vector of pathogen keys for panel B (moderate data).
#' @param group_c Character vector of pathogen keys for panel C (low data).
#' @param panel_labels Length-3 character vector of panel labels.
#' @param model_weights Pre-computed model weights from
#'   [compute_pathogen_model_bayes_factors()].  If `NULL`, computed once and
#'   shared across all three panels.
#' @param ncol Number of columns within each panel group.
#' @param ... Additional arguments forwarded to [plot_main_figure()].
#' @return A patchwork figure.
#' @export
plot_main_figure_split <- function(
  all_results,
  group_a       = c("SARS", "COVID_19", "Flu", "Measles"),
  group_b       = c("Nipah", "EVD", "MERS", "CCHF",
                    "Cholera", "Typhoid", "Dengue", "YFV", "Mpox", "Smallpox"),
  group_c       = c("MVD", "Lassa", "Zika", "RVF"),
  panel_labels  = c("A", "B", "C"),
  model_weights = NULL,
  ncol          = 4L,
  ...
) {
  # Pre-compute model weights once to avoid 3x recomputation
  if (is.null(model_weights))
    model_weights <- compute_pathogen_model_bayes_factors(all_results)

  fig_a <- plot_main_figure(
    all_results, pathogens = group_a,
    model_weights = model_weights, ncol = ncol, show_title = FALSE, ...
  )
  fig_b <- plot_main_figure(
    all_results, pathogens = group_b,
    model_weights = model_weights, ncol = ncol, show_title = FALSE, ...
  )
  fig_c <- plot_main_figure(
    all_results, pathogens = group_c,
    model_weights = model_weights, ncol = ncol, show_title = FALSE, ...
  )

  # Heights proportional to number of rows in each group
  n_rows  <- function(g) ceiling(length(g) / ncol)
  heights <- c(n_rows(group_a), n_rows(group_b), n_rows(group_c))

  # wrap_elements() prevents patchwork from looking inside each group when
  # applying tags — ensures A/B/C label the groups, not individual sub-panels
  (patchwork::wrap_elements(fig_a) /
   patchwork::wrap_elements(fig_b) /
   patchwork::wrap_elements(fig_c)) +
    patchwork::plot_layout(heights = heights) +
    patchwork::plot_annotation(
      tag_levels = list(panel_labels),
      theme = ggplot2::theme(
        plot.tag = ggplot2::element_text(face = "bold")
      )
    )
}


# Internal core builder shared by the main and sensitivity simulation figures.
# x_var:     column to put on the x-axis ("summary_type_label" or "dist_type").
# facet_var: column to facet by, or NULL for no faceting.
# color_var / shape_var: columns mapped to colour and shape aesthetics.
.sim_figure_core <- function(summary_res, base_size = 9,
                             x_var     = "summary_type_label",
                             x_lab     = "Summary type",
                             facet_var = "dist_type",
                             color_var = "n_datasets_bucket",
                             shape_var = "n_obs_bucket",
                             color_lab = "N datasets",
                             shape_lab = "N obs per study") {
  dat <- .pred_buckets(summary_res)

  .row <- function(data, y_col, ref_line = NULL, y_lab,
                   hide_x = FALSE, hide_strip = FALSE) {
    p <- ggplot(data,
                aes(x     = .data[[x_var]],
                    y     = .data[[y_col]],
                    color = .data[[color_var]],
                    shape = .data[[shape_var]]))

    if (!is.null(ref_line))
      p <- p + geom_hline(yintercept = ref_line, linetype = "dashed",
                          color = "red", linewidth = 0.4)

    p <- p +
      geom_point(alpha    = 0.7,
                 size     = 1,
                 position = position_jitterdodge(jitter.width = 0.1,
                                                 dodge.width  = 0.4)) +
      scale_color_aaas() +
      labs(x = if (hide_x) NULL else x_lab,
           y = y_lab,
           color = color_lab, shape = shape_lab) +
      theme_minimal(base_size = base_size) +
      theme(
        axis.text.x  = if (hide_x) element_blank() else element_text(angle = 40, hjust = 1),
        axis.ticks.x = if (hide_x) element_blank() else element_line(),
        strip.text   = if (hide_strip) element_blank() else element_text()
      )

    if (!is.null(facet_var))
      p <- p + facet_wrap(reformulate(facet_var), nrow = 1,
                          labeller = label_value, scales = "free_x")

    return(p)
  }

  p1 <- .row(dat, "mean_wis",             ref_line = NULL, y_lab = "Mean WIS",
             hide_x = TRUE,  hide_strip = FALSE)
  p2 <- .row(dat, "coverage_pred_median", ref_line = 0.95, y_lab = "Coverage - P50",
             hide_x = TRUE,  hide_strip = TRUE)
  p3 <- .row(dat, "bias_pred_median",     ref_line = 0,    y_lab = "Bias - P50 (days)",
             hide_x = TRUE,  hide_strip = TRUE)
  p4 <- .row(dat, "coverage_pred_q95",    ref_line = 0.95, y_lab = "Coverage - P95",
             hide_x = TRUE,  hide_strip = TRUE)
  p5 <- .row(dat, "bias_pred_q95",        ref_line = 0,    y_lab = "Bias - P95 (days)",
             hide_x = FALSE, hide_strip = TRUE)

  patchwork::wrap_plots(p1, p2, p3, p4, p5, ncol = 1) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom",
          plot.tag = element_text(face = "bold"))
}

#' Main-text simulation study figure
#'
#' Assembles a five-row composite figure from the simulation study summary,
#' excluding sensitivity scenarios (\code{TauSens} / \code{Mu0Sens}).
#'
#' @param summary_res A data frame returned by \code{create_results_summary()}.
#' @param base_size   Base font size passed to \code{theme_minimal()}.
#' @return A \code{patchwork} object.
#' @export
plot_simulation_study_figure <- function(summary_res, base_size = 9) {
  summary_res <- summary_res %>%
    filter(!grepl("TauSens|Mu0Sens", scenario_name))
  fig <- .sim_figure_core(summary_res, base_size = base_size)
  fig & scale_shape_manual(values = c("5" = 4, "10" = 3, "20" = 8, "25+" = 5))
}

#' Publication-ready simulation study figure (Figure 2)
#'
#' Two-panel figure (A: coverage, B: bias) showing predictive performance
#' across distribution families, summary types, and number of contributing
#' datasets.  Colour is mapped to summary type via the AAAS palette, matching
#' the scheme used elsewhere in the package.
#'
#' @param summary_res A data frame returned by \code{create_results_summary()}.
#' @param base_size   Base font size (default 9.5).
#' @return A \code{patchwork} object.
#' @export
plot_simulation_study_figure2 <- function(summary_res, base_size = 9.5) {

  dist_labels <- c(
    burr12   = "Burr Type XII", gamma    = "Gamma",
    gengamma = "Gen. Gamma",    lognormal = "Log-normal",
    weibull  = "Weibull"
  )
  summary_labels <- c("1" = "Median+Range", "2" = "Median+IQR",
                      "3" = "Mean+SD",      "5" = "Mixed")

  by_nd <- summary_res %>%
    filter(summary_type != 4) %>%
    mutate(
      dist_label    = factor(dist_labels[dist_type],
                             levels = c("Burr Type XII", "Gamma", "Gen. Gamma",
                                        "Log-normal", "Weibull")),
      summary_label = factor(summary_labels[as.character(summary_type)],
                             levels = c("Median+Range", "Median+IQR",
                                        "Mean+SD", "Mixed"))
    ) %>%
    group_by(dist_label, summary_label, n_datasets) %>%
    summarise(
      coverage_p50 = mean(coverage_pred_median, na.rm = TRUE),
      coverage_p95 = mean(coverage_pred_q95,    na.rm = TRUE),
      bias_p50     = median(bias_pred_median,   na.rm = TRUE),
      bias_p95     = median(bias_pred_q95,      na.rm = TRUE),
      mean_wis     = mean(mean_wis,             na.rm = TRUE),
      .groups = "drop"
    )

  fig_theme <- theme_minimal(base_size = base_size, base_family = "Helvetica") +
    theme(
      panel.grid.minor     = element_blank(),
      panel.grid.major.x   = element_blank(),
      panel.grid.major.y   = element_line(colour = "grey90", linewidth = 0.2),
      panel.background     = element_rect(fill = "white", colour = NA),
      panel.border         = element_rect(colour = "grey40", fill = NA, linewidth = 0.45),
      panel.spacing.x      = unit(5, "pt"),
      panel.spacing.y      = unit(6, "pt"),
      strip.text           = element_text(size = 8.5, face = "bold",
                                          colour = "grey15",
                                          margin = margin(b = 3, t = 3)),
      strip.background     = element_rect(fill = "grey96", colour = NA),
      axis.text            = element_text(size = 7,  colour = "grey25"),
      axis.title           = element_text(size = 9,  colour = "grey10"),
      axis.ticks           = element_line(colour = "grey40", linewidth = 0.25),
      axis.ticks.length    = unit(2, "pt"),
      legend.title         = element_text(size = 8.5, face = "bold"),
      legend.text          = element_text(size = 7.5),
      legend.key.size      = unit(12, "pt"),
      legend.key.spacing.x = unit(2, "pt"),
      plot.tag             = element_text(face = "bold", size = 12),
      plot.margin          = margin(4, 6, 4, 4)
    )

  # ── Panel A: Coverage ──────────────────────────────────────────────────────
  cov_long <- dplyr::bind_rows(
    by_nd %>% transmute(dist_label, summary_label, n_datasets,
                        quantile = "Predictive median", value = coverage_p50),
    by_nd %>% transmute(dist_label, summary_label, n_datasets,
                        quantile = "95th percentile",   value = coverage_p95)
  ) %>%
    mutate(quantile = factor(quantile,
                             levels = c("Predictive median", "95th percentile")))

  pA <- ggplot(cov_long) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.90, ymax = 1.0,
             fill = "#4CAF50", alpha = 0.12) +
    geom_hline(yintercept = 0.95, linewidth = 0.4, colour = "grey40",
               linetype = "dotted") +
    geom_line(aes(x = n_datasets, y = value, colour = summary_label,
                  group = summary_label),
              linewidth = 0.65, alpha = 0.85) +
    geom_point(aes(x = n_datasets, y = value, colour = summary_label),
               size = 1.5, alpha = 0.9) +
    facet_grid(quantile ~ dist_label) +
    ggsci::scale_colour_aaas(name = "Summary type") +
    scale_x_continuous(breaks = c(3, 5, 10, 20, 30), limits = c(NA, 33)) +
    scale_y_continuous(limits = c(NA, 1.02)) +
    xlab(NULL) + ylab("Coverage") +
    fig_theme +
    theme(legend.position = "none") +
    labs(tag = "A")

  # ── Panel B: Bias ──────────────────────────────────────────────────────────
  bias_long <- dplyr::bind_rows(
    by_nd %>% transmute(dist_label, summary_label, n_datasets,
                        quantile = "Predictive median", value = bias_p50),
    by_nd %>% transmute(dist_label, summary_label, n_datasets,
                        quantile = "95th percentile",   value = bias_p95)
  ) %>%
    mutate(quantile = factor(quantile,
                             levels = c("Predictive median", "95th percentile")))

  pB <- ggplot(bias_long) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.5, ymax = 0.5,
             fill = "#4CAF50", alpha = 0.12) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey40",
               linetype = "dotted") +
    geom_line(aes(x = n_datasets, y = value, colour = summary_label,
                  group = summary_label),
              linewidth = 0.65, alpha = 0.85) +
    geom_point(aes(x = n_datasets, y = value, colour = summary_label),
               size = 1.5, alpha = 0.9) +
    facet_grid(quantile ~ dist_label, scales = "free_y") +
    ggsci::scale_colour_aaas(name = "Summary type") +
    scale_x_continuous(breaks = c(3, 5, 10, 20, 30), limits = c(NA, 33)) +
    xlab("Number of contributing datasets") + ylab("Bias (days)") +
    fig_theme +
    theme(strip.text.x = element_blank()) +
    labs(tag = "B")

  # ── Assemble ───────────────────────────────────────────────────────────────
  patchwork::wrap_plots(pA, pB, ncol = 1) +
    patchwork::plot_layout(heights = c(1, 1), guides = "collect") &
    theme(legend.position = "bottom",
          legend.box      = "horizontal",
          legend.margin   = margin(t = 3))
}


#' Supplementary information simulation study figure
#'
#' Three-panel figure (A: coverage, B: bias, C: mean WIS) using jittered points
#' coloured by number of datasets and shaped by observations per study.  All
#' summary types (including Freq Table) are shown on the x-axis.
#'
#' @param summary_res A data frame returned by \code{create_results_summary()}.
#' @param base_size   Base font size (default 10).
#' @return A \code{patchwork} object.
#' @export
plot_simulation_study_si_figure <- function(summary_res, base_size = 10) {

  dist_labels <- c(
    burr12    = "Burr Type XII", gamma     = "Gamma",
    gengamma  = "Gen. Gamma",    lognormal = "Log-normal",
    weibull   = "Weibull"
  )
  summary_labels <- c(
    "1" = "Median+Range", "2" = "Median+IQR", "3" = "Mean+SD",
    "4" = "Freq Table",   "5" = "Mixed"
  )

  ndataset_colours <- c("<10" = "#2ca02c", "<20" = "#ff7f0e",
                        "<30" = "#1f77b4", "30+" = "#d62728")
  nobs_shapes      <- c("5" = 4, "10" = 3, "20" = 8, "25+" = 5)

  # Keep one row per scenario (preserves sub-scenario spread, e.g. Burr XII κ clusters).
  # Sensitivity scenarios (TauSens/Mu0Sens) are excluded — they belong to the
  # sensitivity figure and would dilute the κ clusters and stretch the y-axis.
  ss <- summary_res %>%
    filter(!grepl("TauSens|Mu0Sens", scenario_name)) %>%
    mutate(
      dist_label    = factor(dist_labels[dist_type],
                             levels = c("Burr Type XII", "Gamma", "Gen. Gamma",
                                        "Log-normal", "Weibull")),
      summary_label = factor(summary_labels[as.character(summary_type)],
                             levels = c("Median+Range", "Median+IQR", "Mean+SD",
                                        "Freq Table", "Mixed")),
      n_datasets_bin = cut(n_datasets, breaks = c(0, 9, 19, 29, Inf),
                           labels = c("<10", "<20", "<30", "30+")),
      n_obs_bin      = cut(n_obs_mean, breaks = c(0, 7.5, 15, 22.5, Inf),
                           labels = c("5", "10", "20", "25+"))
    ) %>%
    rename(
      coverage_p50 = coverage_pred_median,
      coverage_p95 = coverage_pred_q95,
      bias_p50     = bias_pred_median,
      bias_p95     = bias_pred_q95
    )

  fig_theme <- theme_minimal(base_size = base_size, base_family = "Helvetica") +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.2),
      panel.background   = element_rect(fill = "white", colour = NA),
      panel.border       = element_rect(colour = "grey50", fill = NA, linewidth = 0.4),
      panel.spacing.x    = unit(6, "pt"),
      panel.spacing.y    = unit(6, "pt"),
      strip.text         = element_text(size = 9, face = "bold", colour = "grey15"),
      strip.background   = element_rect(fill = "grey96", colour = NA),
      axis.text.x        = element_text(size = 7, colour = "grey25",
                                        angle = 45, hjust = 1),
      axis.text.y        = element_text(size = 7, colour = "grey25"),
      axis.title         = element_text(size = 9.5),
      axis.ticks         = element_line(colour = "grey50", linewidth = 0.25),
      axis.ticks.length  = unit(2, "pt"),
      legend.title       = element_text(size = 9, face = "bold"),
      legend.text        = element_text(size = 8),
      legend.key.size    = unit(12, "pt"),
      plot.tag           = element_text(face = "bold", size = 13),
      plot.margin        = margin(4, 6, 4, 4)
    )

  # ── Panel A: Coverage ──────────────────────────────────────────────────────
  cov_long <- dplyr::bind_rows(
    ss %>% transmute(dist_label, summary_label, n_datasets_bin, n_obs_bin,
                     quantile = "Median (P50)",          value = coverage_p50),
    ss %>% transmute(dist_label, summary_label, n_datasets_bin, n_obs_bin,
                     quantile = "95th percentile (P95)", value = coverage_p95)
  ) %>%
    mutate(quantile = factor(quantile,
                             levels = c("Median (P50)", "95th percentile (P95)")))

  pA <- ggplot(cov_long, aes(x = summary_label, y = value)) +
    geom_hline(yintercept = 0.95, linetype = "dashed",
               colour = "#d62728", linewidth = 0.4) +
    geom_point(aes(colour = n_datasets_bin, shape = n_obs_bin),
               size = 2.2, alpha = 0.8,
               position = position_jitter(width = 0.25, height = 0, seed = 42)) +
    facet_grid(quantile ~ dist_label) +
    scale_colour_manual("N datasets",      values = ndataset_colours) +
    scale_shape_manual( "N obs per study", values = nobs_shapes) +
    scale_y_continuous(limits = c(0, 1.05)) +
    xlab(NULL) + ylab("Coverage") +
    fig_theme +
    theme(legend.position = "none") +
    labs(tag = "A")

  # ── Panel B: Bias ──────────────────────────────────────────────────────────
  bias_long <- dplyr::bind_rows(
    ss %>% transmute(dist_label, summary_label, n_datasets_bin, n_obs_bin,
                     quantile = "Median (P50)",          value = bias_p50),
    ss %>% transmute(dist_label, summary_label, n_datasets_bin, n_obs_bin,
                     quantile = "95th percentile (P95)", value = bias_p95)
  ) %>%
    mutate(quantile = factor(quantile,
                             levels = c("Median (P50)", "95th percentile (P95)")))

  pB <- ggplot(bias_long, aes(x = summary_label, y = value)) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "#d62728", linewidth = 0.4) +
    geom_point(aes(colour = n_datasets_bin, shape = n_obs_bin),
               size = 2.2, alpha = 0.8,
               position = position_jitter(width = 0.25, height = 0, seed = 42)) +
    facet_grid(quantile ~ dist_label, scales = "free_y") +
    scale_colour_manual("N datasets",      values = ndataset_colours) +
    scale_shape_manual( "N obs per study", values = nobs_shapes) +
    xlab(NULL) + ylab("Bias (days)") +
    fig_theme +
    theme(legend.position = "none",
          strip.text.x = element_blank()) +
    labs(tag = "B")

  # ── Panel C: Mean WIS ──────────────────────────────────────────────────────
  pC <- ggplot(ss, aes(x = summary_label, y = mean_wis)) +
    geom_point(aes(colour = n_datasets_bin, shape = n_obs_bin),
               size = 2.2, alpha = 0.8,
               position = position_jitter(width = 0.25, height = 0, seed = 42)) +
    facet_wrap(~ dist_label, nrow = 1) +
    scale_colour_manual("N datasets",      values = ndataset_colours) +
    scale_shape_manual( "N obs per study", values = nobs_shapes) +
    xlab(NULL) + ylab("Mean WIS") +
    fig_theme +
    theme(strip.text = element_blank()) +
    labs(tag = "C")

  # ── Assemble ───────────────────────────────────────────────────────────────
  patchwork::wrap_plots(pA, pB, pC, ncol = 1) +
    patchwork::plot_layout(heights = c(1, 1, 0.55), guides = "collect") &
    theme(legend.position = "bottom",
          legend.box      = "horizontal",
          legend.margin   = margin(t = 4))
}


#' Supplementary simulation study figure — sensitivity scenarios
#'
#' Same layout as \code{plot_simulation_study_figure()} but restricted to
#' \code{TauSens} and \code{Mu0Sens} scenarios.
#'
#' @param summary_res A data frame returned by \code{create_results_summary()}.
#' @param base_size   Base font size passed to \code{theme_minimal()}.
#' @return A \code{patchwork} object.
#' @export
plot_simulation_study_sens_figure <- function(summary_res, base_size = 9) {
  summary_res <- summary_res %>%
    filter(grepl("TauSens|Mu0Sens", scenario_name)) %>%
    mutate(
      sens_type = if_else(grepl("TauSens", scenario_name),
                          "\u03c4 sensitivity", "\u03bc\u2080 sensitivity"),
      sens_value = case_when(
        grepl("TauSens", scenario_name) ~
          paste0("\u03c4 = ", stringr::str_extract(scenario_name, "(?<=tau)[0-9.]+")),
        TRUE ~
          stringr::str_replace(
            scenario_name,
            "^Mu0Sens_(?:lognormal|gamma|weibull|burr12|gengamma)_(.+)_D\\d+.*",
            "\u03bc\u2080 = \\1"
          )
      )
    ) %>%
    mutate(
      sens_value = forcats::fct_reorder(sens_value, grepl("\u03bc", sens_value))
    )

  fig <- .sim_figure_core(summary_res, base_size = base_size,
                          x_var     = "dist_type",
                          x_lab     = "Distribution",
                          facet_var = NULL,
                          color_var = "sens_value",
                          shape_var = "sens_type",
                          color_lab = "Parameter value",
                          shape_lab = "Sensitivity")

  fig & guides(color = guide_legend(nrow = 2, byrow = FALSE),
               shape = guide_legend(nrow = 2, byrow = FALSE))
}


# ── Temporal trend diagnostics for type-7 line list fits ──────────────────────

#' Extract posterior draws of distribution parameters from a stanfit object
#'
#' Returns a list with elements \code{loc}, \code{phi}, and \code{kappa}
#' (each a vector of posterior draws), plus \code{dist_type} (integer).
#' Designed for use with the type-7 temporal diagnostic functions below.
#'
#' By default the draws follow the same rule as
#' [compute_predictive_cdf()]. With fewer than 5 datasets the population
#' parameters are not identified, so the mean of the study-level parameters
#' is used (for a single line list, that study's own parameters). Models with
#' covariates need `dataset`, as there is no single population value.
#'
#' @param fit       A \code{stanfit} object returned by \code{rstan::sampling()}.
#' @param stan_data The Stan data list passed to fit (needed for \code{dist_type}).
#' @param dataset   Optional index of one dataset in the fit. If given, that
#'   study's own location and dispersion are returned.
#' @return A list with draws of loc, phi, kappa, and the dist_type integer.
#' @export
extract_posterior_draws <- function(fit, stan_data, dataset = NULL) {
  draws <- rstan::extract(fit)
  loc_d <- draws[["loc_d"]]
  phi_d <- draws[["phi_d"]]   # NULL for the shared-phi models
  if (is.null(dataset) && length(draws[["beta_loc"]]) + length(draws[["gamma_disp"]]) > 0) {
    stop("This model has covariates, so choose one study with 'dataset' or use ",
         "compute_predictive_cdf() with 'x_new'.", call. = FALSE)
  }
  if (!is.null(dataset)) {
    loc_d <- loc_d[, dataset, drop = FALSE]
    if (!is.null(phi_d)) phi_d <- phi_d[, dataset, drop = FALSE]
  }
  study_level <- !is.null(dataset) || ncol(loc_d) < 5L
  list(
    loc       = if (study_level) rowMeans(loc_d) else as.numeric(draws[["mu0"]]),
    phi       = if (study_level && !is.null(phi_d)) rowMeans(phi_d) else
      as.numeric(.population_phi_draws(draws)),
    kappa     = as.numeric(draws[["kappa"]]),
    dist_type = stan_data$dist_type
  )
}

# Internal: CDF of the fitted distribution evaluated at scalar x
.dist_cdf <- function(x, dist_type, loc, phi, kappa) {
  if (x <= 0) return(0)
  if (dist_type == 1L) return(plnorm(x, meanlog = loc, sdlog = phi))
  if (dist_type == 2L) { rate <- phi / exp(loc); return(pgamma(x, shape = phi, rate = rate)) }
  if (dist_type == 3L) return(pweibull(x, shape = phi, scale = exp(loc)))
  stop("dist_type ", dist_type, " not supported in temporal diagnostics")
}

# Internal: quantile of the delay distribution *truncated* at max_delay.
# Returns the p-th quantile of F_D(d) / F_D(max_delay).
.trunc_quantile <- function(p, max_delay, dist_type, loc, phi, kappa) {
  F_max <- .dist_cdf(max_delay, dist_type, loc, phi, kappa)
  if (F_max <= 0) return(NA_real_)
  target_p <- p * F_max
  if (dist_type == 1L) return(qlnorm(target_p, meanlog = loc, sdlog = phi))
  if (dist_type == 2L) { rate <- phi / exp(loc); return(qgamma(target_p, shape = phi, rate = rate)) }
  if (dist_type == 3L) return(qweibull(target_p, shape = phi, scale = exp(loc)))
  stop("dist_type ", dist_type, " not supported in temporal diagnostics")
}

# Internal: PIT value = F_D(delay) / F_D(max_delay) for one observation.
.pit_value <- function(delay, max_delay, dist_type, loc, phi, kappa) {
  F_max <- .dist_cdf(max_delay, dist_type, loc, phi, kappa)
  if (!is.finite(F_max) || F_max <= 0) return(NA_real_)
  .dist_cdf(delay, dist_type, loc, phi, kappa) / F_max
}

#' Temporal trend diagnostics for a type-7 line list fit
#'
#' Produces a two-panel diagnostic plot:
#'
#' \describe{
#'   \item{Panel A, truncation envelope}{Individual observed delays vs exposure
#'     date (window midpoint), overlaid with posterior median quantile curves (50th, 75th, 95th
#'     percentile) of the delay distribution *truncated* at each individual's
#'     maximum observable delay (\code{T - expo_mid}).  If points track the
#'     envelope, truncation accounts for the apparent shortening of delays
#'     over time.  If points fall systematically below the envelope, delays
#'     are genuinely shrinking faster than truncation predicts.}
#'   \item{Panel B, PIT over time}{Probability integral transform values
#'     \eqn{F_D(d_i) / F_D(T - x_i)} for each observed case plotted against
#'     exposure date.  Exposure is used because the null holds given
#'     exposure; given onset, long delays cluster at late dates by construction.  Under the null (truncation only, no trend) PIT values are
#'     approximately Uniform(0, 1) with no temporal pattern.  A downward loess
#'     trend indicates a genuine reduction in delays over time.}
#' }
#'
#' @param dataset     A single type-7 dataset list (the element passed to
#'   \code{prepare_stan_data_from_datasets()}).
#' @param posterior   A list returned by \code{extract_posterior_draws()}.
#' @param reference_date A \code{Date} giving day 0 of the calendar axis.
#'   If \code{NULL}, the x-axis is labelled in days from reference.
#' @param probs       Numeric vector of quantile levels for Panel A.
#'   Default: \code{c(0.5, 0.75, 0.95)}.
#' @param n_draws     Number of posterior draws to use for envelope uncertainty.
#'   Default: 200.
#' @return A patchwork of two ggplot objects.
#' @export
plot_temporal_trend <- function(dataset, posterior,
                                reference_date = NULL,
                                probs          = c(0.5, 0.75, 0.95),
                                n_draws        = 200L) {

  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("Package 'patchwork' is required for plot_temporal_trend().")

  # ── extract observed rows only ─────────────────────────────────────────────
  obs_mask   <- !is.na(dataset$event_lower)
  expo_lower <- dataset$expo_lower[obs_mask]
  expo_upper <- dataset$expo_upper[obs_mask]
  evl        <- dataset$event_lower[obs_mask]
  evu        <- dataset$event_upper[obs_mask]
  counts     <- dataset$freq_count[obs_mask]
  T_val      <- dataset$truncation_time

  if (sum(obs_mask) == 0L)
    stop("No observed (non-censored) rows found in dataset.")

  expo_mid   <- (expo_lower + expo_upper) / 2
  event_mid  <- (evl + evu) / 2
  delay_obs  <- event_mid - expo_mid
  max_delay  <- T_val - expo_mid

  # Expand counts to individual rows
  idx <- rep(seq_along(delay_obs), times = counts)
  df  <- data.frame(
    expo_mid  = expo_mid[idx],
    event_mid = event_mid[idx],
    delay_obs = delay_obs[idx],
    max_delay = max_delay[idx]
  )

  # Convert to dates if reference_date is provided
  if (!is.null(reference_date)) {
    df$expo_date <- reference_date + df$expo_mid
    x_lab <- "Exposure date"
  } else {
    df$expo_date <- df$expo_mid
    x_lab <- "Exposure (days from reference)"
  }

  # ── sample posterior draws ─────────────────────────────────────────────────
  n_post     <- length(posterior$loc)
  draw_idx   <- sample.int(n_post, min(n_draws, n_post))
  dist_type  <- posterior$dist_type

  # ── Panel A: truncation envelope ──────────────────────────────────────────
  # For a grid of exposure dates, compute posterior-median truncated quantiles.
  expo_grid <- seq(min(df$expo_date), max(df$expo_date), length.out = 60)

  if (!is.null(reference_date)) {
    max_del_grid <- T_val - as.numeric(expo_grid - reference_date)
  } else {
    max_del_grid <- T_val - expo_grid
  }

  env_list <- lapply(seq_along(probs), function(pi) {
    p <- probs[pi]
    draws_mat <- vapply(draw_idx, function(j) {
      vapply(seq_along(expo_grid), function(g) {
        .trunc_quantile(p, max_del_grid[g],
                        dist_type, posterior$loc[j],
                        posterior$phi[j], posterior$kappa[j])
      }, numeric(1))
    }, numeric(length(expo_grid)))
    data.frame(
      expo_date = expo_grid,
      q_med      = apply(draws_mat, 1, median, na.rm = TRUE),
      q_lo       = apply(draws_mat, 1, quantile, 0.1, na.rm = TRUE),
      q_hi       = apply(draws_mat, 1, quantile, 0.9, na.rm = TRUE),
      prob_label = paste0(round(p * 100), "th percentile")
    )
  })
  env_df <- do.call(rbind, env_list)

  pA <- ggplot2::ggplot(df, ggplot2::aes(x = expo_date, y = delay_obs)) +
    ggplot2::geom_point(alpha = 0.4, size = 1.5, colour = "steelblue") +
    ggplot2::geom_ribbon(
      data = env_df,
      ggplot2::aes(x = expo_date, ymin = q_lo, ymax = q_hi,
                   fill = prob_label, y = NULL),
      alpha = 0.15, inherit.aes = FALSE
    ) +
    ggplot2::geom_line(
      data = env_df,
      ggplot2::aes(x = expo_date, y = q_med, colour = prob_label),
      linewidth = 0.8, inherit.aes = FALSE
    ) +
    ggplot2::scale_colour_brewer(palette = "Dark2", name = "Truncation envelope") +
    ggplot2::scale_fill_brewer(palette = "Dark2", name = "Truncation envelope") +
    ggplot2::labs(x = x_lab, y = "Observed delay (days)",
                  title = "A: Truncation envelope") +
    ggplot2::theme_bw(base_size = 11)

  # ── Panel B: PIT over time ─────────────────────────────────────────────────
  # Compute posterior-median PIT per individual.
  pit_vals <- vapply(seq_len(nrow(df)), function(i) {
    pit_draws <- vapply(draw_idx, function(j) {
      .pit_value(df$delay_obs[i], df$max_delay[i],
                 dist_type, posterior$loc[j],
                 posterior$phi[j], posterior$kappa[j])
    }, numeric(1))
    median(pit_draws, na.rm = TRUE)
  }, numeric(1))

  df$pit <- pit_vals

  pB <- ggplot2::ggplot(df, ggplot2::aes(x = expo_date, y = pit)) +
    ggplot2::geom_jitter(alpha = 0.4, size = 1.5, colour = "steelblue",
                         height = 0.01, width = 0) +
    ggplot2::geom_smooth(method = "loess", formula = y ~ x,
                         se = TRUE, colour = "firebrick",
                         fill = "firebrick", alpha = 0.15, linewidth = 0.8) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed",
                        colour = "grey40", linewidth = 0.5) +
    ggplot2::scale_y_continuous(limits = c(0, 1),
                                labels = scales::label_number(accuracy = 0.1)) +
    ggplot2::labs(x = x_lab,
                  y = expression(F[D](d[i]) / F[D](T - x[i])),
                  title = "B: PIT over time",
                  caption = paste0(
                    "Dashed line = 0.5 (expected under no trend).\n",
                    "Downward loess trend indicates genuine delay reduction."
                  )) +
    ggplot2::theme_bw(base_size = 11)

  patchwork::wrap_plots(pA, pB, ncol = 1)
}
