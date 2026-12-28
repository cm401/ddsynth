# Point 2 simulation study: data generator and truth calculator.
# Design and conventions are in POINT2_SIMULATION_DESIGN.md (sections 2, 3, 12).

.SIM_DIST  <- c(lognormal = 1L, gamma = 2L, weibull = 3L, burr = 4L, gengamma = 5L)
.SIM_N_MAX <- 300L   # cap on the size of a simulated study
.SIM_D_MAX <- 64L    # cap on the number of studies in a replicate

# Quantile function of a family at probabilities u. Vectorised over all arguments.
.sim_quantile <- function(u, dist_type, loc, phi, kappa) {
  exp(loc - .solve_loc_for_quantile(1, u, dist_type, phi, kappa))
}

# CDF of a family, 0 for x <= 0. Vectorised over x, loc and phi.
.sim_cdf <- function(x, dist_type, loc, phi, kappa) {
  xp <- pmax(x, 0)
  p <- switch(as.character(dist_type),
    "1" = stats::plnorm(xp, meanlog = loc, sdlog = phi),
    "2" = stats::pgamma(xp, shape = phi, rate = phi / exp(loc)),
    "3" = stats::pweibull(xp, shape = phi, scale = exp(loc)),
    "4" = 1 - (1 + (xp / exp(loc))^phi)^(-kappa),
    "5" = { a <- 1 / kappa^2
            stats::pgamma(a * exp(kappa * (log(xp) - loc) / phi), shape = a, rate = 1) },
    stop("Unknown dist_type.", call. = FALSE)
  )
  p[rep_len(x <= 0, length(p))] <- 0
  p
}

#' Define one cell of the simulation study
#'
#' A cell holds the true parameters, the study design and the strength of each
#' misspecification operator. Every operator defaults to off. See
#' `POINT2_SIMULATION_DESIGN.md` sections 2 and 12.
#'
#' @param dist Generating family, one of `"lognormal"`, `"gamma"`, `"weibull"`,
#'   `"burr"` or `"gengamma"`.
#' @param D Number of studies.
#' @param mu0,tau Mean and SD of the study locations (log scale).
#' @param phi0,omega Median and log-scale SD of the study dispersions.
#' @param kappa Second shape parameter (Burr XII and generalised gamma).
#' @param design Data frame with columns `type` (1 to 5) and `n`, one row per
#'   study. If `NULL`, each study draws a row of `pool`.
#' @param pool Data frame of (`type`, `n`) pairs to draw study designs from,
#'   for example from [simulation_design_pool()].
#' @param resolution Reporting resolution in days.
#' @param widths Exposure window widths in days for type 5 studies, drawn with
#'   equal probability per person.
#' @param mix_weight,mix_shift,mix_share Within-study mixture. A share
#'   `mix_share` of studies has a fraction `mix_weight` of its observations
#'   from a component with location shifted by `mix_shift`.
#' @param heap_prob Probability that a value of 7 days or more in a summary
#'   study is reported to the nearest week.
#' @param window_days Width of the exposure window. Delays are then measured
#'   from its midpoint, and type 5 studies report the interval.
#' @param trunc_share,trunc_tail Right truncation. A share `trunc_share` of
#'   studies observes only delays below its own `1 - trunc_tail` quantile.
#' @param bias_S Log-scale inflation of delays in summary studies (types 1 to 3).
#' @param disp_S Log-scale shift of the dispersion parameter in summary studies.
#' @param era_share,era_shift,era_p_S Era effect. A share `era_share` of
#'   studies is old, with location shifted by `era_shift`. `era_p_S` holds the
#'   probability of a summary format for recent and for old studies.
#' @param name Label of the cell.
#'
#' @return A list of class `simulation_cell`.
#' @export
simulation_cell <- function(dist, D = 11L, mu0 = 1.8, tau = 0.45, phi0, omega = 0, kappa = 1,
                            design = NULL, pool = NULL, resolution = 1, widths = 0,
                            mix_weight = 0, mix_shift = 0, mix_share = 1,
                            heap_prob = 0, window_days = 0,
                            trunc_share = 0, trunc_tail = 0,
                            bias_S = 0, disp_S = 0,
                            era_share = 0, era_shift = 0, era_p_S = NULL,
                            name = NA_character_) {
  dist <- match.arg(dist, names(.SIM_DIST))
  D <- as.integer(D)
  num1 <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  in01 <- function(x) num1(x) && x >= 0 && x <= 1
  fail <- function(...) stop(..., call. = FALSE)

  if (is.na(D) || D < 1L || D > .SIM_D_MAX) fail("'D' must be between 1 and ", .SIM_D_MAX, ".")
  if (!num1(mu0)) fail("'mu0' must be a single number.")
  for (a in c("tau", "omega", "heap_prob", "window_days")) {
    if (!num1(get(a)) || get(a) < 0) fail("'", a, "' must be a single non-negative number.")
  }
  for (a in c("phi0", "kappa", "resolution")) {
    if (!num1(get(a)) || get(a) <= 0) fail("'", a, "' must be a single positive number.")
  }
  for (a in c("mix_weight", "mix_share", "heap_prob", "trunc_share", "era_share")) {
    if (!in01(get(a))) fail("'", a, "' must lie in [0, 1].")
  }
  if (!num1(trunc_tail) || trunc_tail < 0 || trunc_tail >= 1) fail("'trunc_tail' must lie in [0, 1).")
  for (a in c("mix_shift", "bias_S", "disp_S", "era_shift")) {
    if (!num1(get(a))) fail("'", a, "' must be a single number.")
  }
  if (!is.numeric(widths) || length(widths) == 0L || any(!is.finite(widths)) || any(widths < 0)) {
    fail("'widths' must hold non-negative numbers.")
  }
  if (mix_weight > 0 && trunc_share > 0 && trunc_tail > 0) {
    fail("The mixture and truncation operators cannot be combined.")
  }
  if (!is.null(era_p_S) && (length(era_p_S) != 2L || !all(vapply(era_p_S, in01, logical(1))))) {
    fail("'era_p_S' must hold two probabilities.")
  }

  check_design <- function(x, arg) {
    if (!is.data.frame(x) || !all(c("type", "n") %in% names(x)) || nrow(x) == 0L) {
      fail("'", arg, "' must be a data frame with columns 'type' and 'n'.")
    }
    if (!all(x$type %in% 1:5)) fail("'", arg, "' may only hold types 1 to 5.")
    if (any(!is.finite(x$n)) || any(x$n < 1) || any(x$n != round(x$n))) {
      fail("'", arg, "' needs whole sample sizes of at least 1.")
    }
    if (any(x$n[x$type == 3L] < 2)) fail("Mean and SD studies need at least 2 observations.")
    data.frame(type = as.integer(x$type), n = as.integer(pmin(x$n, .SIM_N_MAX)))
  }
  if (is.null(design) == is.null(pool)) fail("Give exactly one of 'design' and 'pool'.")
  if (!is.null(design)) {
    design <- check_design(design, "design")
    if (nrow(design) != D) fail("'design' must have one row per study.")
    if (!is.null(era_p_S)) fail("'era_p_S' needs 'pool', not 'design'.")
  } else {
    pool <- check_design(pool, "pool")
    is_S <- pool$type <= 3L
    if (!is.null(era_p_S) && (!any(is_S) || all(is_S))) {
      fail("'era_p_S' needs a pool with both summary and individual-level designs.")
    }
  }

  structure(list(
    name = name, dist = dist, dist_type = .SIM_DIST[[dist]], D = D,
    mu0 = mu0, tau = tau, phi0 = phi0, omega = omega, kappa = kappa,
    design = design, pool = pool, resolution = resolution, widths = widths,
    mix_weight = mix_weight, mix_shift = mix_shift, mix_share = mix_share,
    heap_prob = heap_prob, window_days = window_days,
    trunc_share = trunc_share, trunc_tail = trunc_tail,
    bias_S = bias_S, disp_S = disp_S,
    era_share = era_share, era_shift = era_shift, era_p_S = era_p_S
  ), class = "simulation_cell")
}

#' Study designs and exposure window widths of the built-in corpus
#'
#' Returns the (summary type, sample size) pair of every dataset, used to draw
#' realistic study designs, and the per-person window widths of the type 5
#' datasets.
#'
#' @param corpus Named list of dataset lists. Defaults to the built-in corpus
#'   as analysed (the extended CCHF list, no sensitivity-only entries).
#'
#' @return A list with `pool`, a data frame with columns `pathogen`, `dataset`,
#'   `type` and `n`, and `widths`, a numeric vector with one entry per person.
#' @export
simulation_design_pool <- function(corpus = NULL) {
  if (is.null(corpus)) {
    ns <- asNamespace("ddsynth")
    nm <- setdiff(grep("^datasets_", ls(ns), value = TRUE), c("datasets_sensitivity", "datasets_CCHF"))
    corpus <- stats::setNames(mget(nm, envir = ns), sub("^datasets_", "", nm))
  }
  pool <- list(); widths <- list()
  for (p in names(corpus)) {
    sd <- suppressWarnings(prepare_stan_data_from_datasets(corpus[[p]], dist_type = 1))
    pool[[p]] <- data.frame(pathogen = p, dataset = names(corpus[[p]]),
                            type = as.integer(sd$summary_type), n = as.integer(sd$n_obs))
    for (d in corpus[[p]][sd$summary_type == 5L]) {
      if (.is_group_range(d$freq_lower, d$freq_upper, d$freq_count)) next
      widths[[length(widths) + 1L]] <- rep(d$freq_upper - d$freq_lower, d$freq_count)
    }
  }
  pool <- do.call(rbind, pool)
  rownames(pool) <- NULL
  list(pool = pool[pool$type %in% 1:5, ], widths = unlist(widths))
}

# Latent draws of one study. They depend on the study's seed only, so a study
# is the same in every cell and for every number of studies.
.sim_study_latent <- function(seed) {
  .with_seed(seed, list(z_loc = stats::rnorm(1), z_phi = stats::rnorm(1), u = stats::runif(8),
                        obs = matrix(stats::runif(.SIM_N_MAX * 6L), nrow = .SIM_N_MAX)))
}

# Index into a vector of length n from a uniform draw.
.sim_pick <- function(u, n) pmin(floor(u * n) + 1L, n)

# The reported dataset of one study, in the format of R/ddsynth_datasets.R.
.sim_report <- function(type, y, lower, upper, res, y_raw = y) {
  r <- function(v) round(v / res) * res
  if (type == 1L) {
    return(list(median = r(stats::median(y)), min = r(min(y)), max = r(max(y)), n = length(y)))
  }
  if (type == 2L) {
    q <- stats::quantile(y, c(0.25, 0.5, 0.75), type = 6, names = FALSE)
    return(list(median = r(q[2]), Q1 = r(q[1]), Q3 = r(q[3]), n = length(y)))
  }
  if (type == 3L) {
    # A study whose reported values are all equal gives the SD before rounding
    s <- stats::sd(r(y))
    return(list(mean = mean(r(y)), sd = if (s > 0) s else stats::sd(y_raw), n = length(y)))
  }
  if (type == 4L) {
    tab <- table(r(y))
    return(list(freq_value = as.numeric(names(tab)), freq_count = as.integer(tab)))
  }
  key <- paste(lower, upper)
  first <- !duplicated(key)
  ord <- order(lower[first], upper[first])
  # Marked as individual-level, so a small study is not read as a group range
  list(freq_lower = lower[first][ord], freq_upper = upper[first][ord],
       freq_count = as.integer(table(factor(key, levels = key[first][ord]))), format_group = "I")
}

#' Simulate one replicate of a simulation cell
#'
#' Draws the studies of one replicate and reports each in its format, as a
#' dataset list like those in the built-in corpus. All randomness comes from
#' per-study latent draws fixed by `seed`, so cells that differ only in an
#' operator share everything else. See `POINT2_SIMULATION_DESIGN.md` section 12.
#'
#' @param cell A [simulation_cell()].
#' @param seed Whole number identifying the replicate.
#'
#' @return A list with `datasets`, `studies` (one row per study with its true
#'   location, dispersion, format and operator flags), `cell` and `seed`.
#' @export
simulate_replicate <- function(cell, seed) {
  if (!inherits(cell, "simulation_cell")) stop("'cell' must come from simulation_cell().", call. = FALSE)
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) || seed != round(seed)) {
    stop("'seed' must be a whole number.", call. = FALSE)
  }
  study_seeds <- .with_seed(seed, sample.int(.Machine$integer.max, .SIM_D_MAX))

  dt <- cell$dist_type; res <- cell$resolution
  datasets <- vector("list", cell$D)
  studies  <- vector("list", cell$D)

  for (d in seq_len(cell$D)) {
    lat <- .sim_study_latent(study_seeds[d])
    old_era <- lat$u[4] < cell$era_share

    if (!is.null(cell$design)) {
      type <- cell$design$type[d]; n <- cell$design$n[d]
    } else {
      rows <- seq_len(nrow(cell$pool))
      if (!is.null(cell$era_p_S)) {
        want_S <- lat$u[5] < cell$era_p_S[1L + old_era]
        rows <- rows[(cell$pool$type <= 3L) == want_S]
      }
      row  <- rows[.sim_pick(lat$u[1], length(rows))]
      type <- cell$pool$type[row]; n <- cell$pool$n[row]
    }
    is_S <- type <= 3L

    loc_d <- cell$mu0 + cell$tau * lat$z_loc + if (old_era) cell$era_shift else 0
    phi_d <- cell$phi0 * exp(cell$omega * lat$z_phi + if (is_S) cell$disp_S else 0)

    mixed     <- lat$u[2] < cell$mix_share && cell$mix_weight > 0
    truncated <- lat$u[3] < cell$trunc_share && cell$trunc_tail > 0

    o <- lat$obs[seq_len(n), , drop = FALSE]
    in_second <- mixed & o[, 2] < cell$mix_weight
    u_x <- if (truncated) o[, 1] * (1 - cell$trunc_tail) else o[, 1]
    x <- .sim_quantile(u_x, dt, loc_d + in_second * cell$mix_shift, phi_d, cell$kappa)
    if (is_S) x <- x * exp(cell$bias_S)

    lower <- upper <- NULL
    if (type == 5L) {
      w <- if (cell$window_days > 0) rep(cell$window_days, n) else
        cell$widths[.sim_pick(o[, 5], length(cell$widths))]
      late  <- x + o[, 4] * w     # delay from the start of the exposure window
      upper <- ifelse(w > 0, ceiling(late / res) * res, round(x / res) * res)
      lower <- ifelse(w > 0, pmax(floor((late - w) / res) * res, 0), upper)
      y <- y_raw <- x
    } else {
      y <- y_raw <- pmax(x + (o[, 4] - 0.5) * cell$window_days, 0)
      if (is_S && cell$heap_prob > 0) {
        heaped <- y >= 7 & o[, 3] < cell$heap_prob
        y[heaped] <- round(y[heaped] / 7) * 7
      }
    }

    datasets[[d]] <- .sim_report(type, y, lower, upper, res, y_raw)
    studies[[d]]  <- data.frame(study = d, type = type, n = n, loc = loc_d, phi = phi_d,
                                old_era = old_era, mixed = mixed, truncated = truncated)
  }
  names(datasets) <- paste0("d", seq_len(cell$D))
  list(datasets = datasets, studies = do.call(rbind, studies), cell = cell, seed = seed)
}

# Trapezoid rule for a standard normal variable on [-8.5, 8.5]. It converges
# geometrically for smooth integrands and copes with sharp ones by refinement.
.normal_rule <- function(n) {
  if (n == 1L) return(list(nodes = 0, weights = 1))
  z <- seq(-8.5, 8.5, length.out = n)
  w <- stats::dnorm(z) * (z[2] - z[1])
  list(nodes = z, weights = w / sum(w))
}

# Location components of the population (weight and shift), from the mixture
# and era operators.
.sim_components <- function(cell) {
  w_mix <- cell$mix_share * cell$mix_weight
  comp <- expand.grid(mix = c(FALSE, TRUE), era = c(FALSE, TRUE))
  comp$weight <- ifelse(comp$mix, w_mix, 1 - w_mix) * ifelse(comp$era, cell$era_share, 1 - cell$era_share)
  comp$shift  <- comp$mix * cell$mix_shift + comp$era * cell$era_shift
  comp[comp$weight > 0, c("weight", "shift")]
}

#' True population distribution of a simulation cell
#'
#' The distribution of the delay in a new study, averaged over study locations
#' and dispersions by quadrature. It includes the mixture and
#' era operators. The reporting operators (bias, truncation, heaping, exposure
#' windows, dispersion shift) leave it unchanged.
#'
#' @param x Delays in days.
#' @param cell A [simulation_cell()].
#' @param n_loc,n_phi Number of quadrature nodes for location and dispersion.
#'
#' @return `true_population_cdf()` returns the CDF at `x`.
#' @export
true_population_cdf <- function(x, cell, n_loc = 401L, n_phi = 121L) {
  if (!inherits(cell, "simulation_cell")) stop("'cell' must come from simulation_cell().", call. = FALSE)
  gl <- .normal_rule(if (cell$tau > 0) n_loc else 1L)
  gp <- .normal_rule(if (cell$omega > 0) n_phi else 1L)
  grid <- expand.grid(l = seq_along(gl$nodes), p = seq_along(gp$nodes))
  loc <- cell$mu0 + cell$tau * gl$nodes[grid$l]
  phi <- cell$phi0 * exp(cell$omega * gp$nodes[grid$p])
  wt  <- gl$weights[grid$l] * gp$weights[grid$p]
  comp <- .sim_components(cell)
  vapply(x, function(xi) {
    sum(vapply(seq_len(nrow(comp)), function(k) {
      comp$weight[k] * sum(wt * .sim_cdf(xi, cell$dist_type, loc + comp$shift[k], phi, cell$kappa))
    }, numeric(1)))
  }, numeric(1))
}

# Root of cdf(x) = p on the log scale.
.sim_solve_quantile <- function(cdf, p, start) {
  lo <- log(start) - 1; hi <- log(start) + 1
  while (cdf(exp(lo)) > p) lo <- lo - 2
  while (cdf(exp(hi)) < p) hi <- hi + 2
  exp(stats::uniroot(function(lx) cdf(exp(lx)) - p, c(lo, hi), tol = 1e-10)$root)
}

#' @rdname true_population_cdf
#' @param probs Probabilities of the quantiles wanted.
#' @return `true_population_quantiles()` returns the quantiles at `probs`.
#' @export
true_population_quantiles <- function(cell, probs = c(0.5, 0.95, 0.99), n_loc = 401L, n_phi = 121L) {
  if (any(!is.finite(probs)) || any(probs <= 0) || any(probs >= 1)) {
    stop("'probs' must lie strictly between 0 and 1.", call. = FALSE)
  }
  cdf <- function(x) true_population_cdf(x, cell, n_loc, n_phi)
  q <- vapply(probs, function(p) .sim_solve_quantile(cdf, p, exp(cell$mu0)), numeric(1))
  stats::setNames(q, paste0("P", 100 * probs))
}

#' True distribution at the mean of a replicate's studies
#'
#' The target reported for pathogens with fewer than 5 datasets, a study at the
#' mean location and mean dispersion of the studies in the replicate.
#'
#' @param replicate Output of [simulate_replicate()].
#' @param probs Probabilities of the quantiles wanted.
#'
#' @return Named numeric vector of quantiles.
#' @export
true_observed_quantiles <- function(replicate, probs = c(0.5, 0.95, 0.99)) {
  cell <- replicate$cell; st <- replicate$studies
  w <- mean(st$mixed) * cell$mix_weight
  loc <- mean(st$loc); phi <- mean(st$phi)
  cdf <- function(x) {
    (1 - w) * .sim_cdf(x, cell$dist_type, loc, phi, cell$kappa) +
      (if (w > 0) w * .sim_cdf(x, cell$dist_type, loc + cell$mix_shift, phi, cell$kappa) else 0)
  }
  q <- vapply(probs, function(p) .sim_solve_quantile(cdf, p, exp(loc)), numeric(1))
  stats::setNames(q, paste0("P", 100 * probs))
}
