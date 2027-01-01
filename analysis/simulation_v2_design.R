# Cells and methods of the core simulation design
# (POINT2_SIMULATION_DESIGN.md sections 2.5, 8 and 12). Sourced by
# analysis/run_simulation_v2.R.
#
# Blocks not defined here yet are A-corpus, C2, the covariate arms (COV, M6b,
# M6c) and the paired compression experiment.

# Location that gives a Burr XII cell the median of the lognormal base cell.
SIM_MEDIAN <- exp(1.8)
burr_mu0 <- function(phi0, kappa) log(SIM_MEDIAN) - log(2^(1 / kappa) - 1) / phi0
burr_family <- function(phi0, kappa, omega) {
  list(dist = "burr", phi0 = phi0, omega = omega, kappa = kappa, mu0 = burr_mu0(phi0, kappa))
}

# Burr XII cells by moment index kappa * phi0 (11, 8, 6, 5 and 3.5). The cells
# at 6 and 5 have one dispersion for all studies.
SIM_FAMILIES <- list(
  LN   = list(dist = "lognormal", phi0 = 0.40, omega = 0.3),
  WB   = list(dist = "weibull",   phi0 = 2.9,  omega = 0.3),
  GA   = list(dist = "gamma",     phi0 = 5.0,  omega = 0),
  BM   = burr_family(5.0, 2.2, 0.3),
  BH8  = burr_family(2.5, 3.2, 0.3),
  GG   = list(dist = "gengamma",  phi0 = 0.30, omega = 0.3, kappa = 0.5),
  BH6F = burr_family(2.5, 2.4, 0),
  BH5F = burr_family(2.5, 2.0, 0),
  BHS  = burr_family(2.5, 1.4, 0.3)
)
# Families that run through every block, and the first replicate of the
# validation run. Replicates below it were used while the design was set.
SIM_CORE_FAMILIES   <- c("LN", "WB", "GA", "BM", "BH8", "GG")
SIM_FIRST_REPLICATE <- 1001L

# The design pool is read from two files, so that a change of the corpus does
# not change the simulated studies. sim_freeze_pool() rewrites them from the
# current corpus and starts a new design, which needs a new output folder.
SIM_POOL_FILE   <- "analysis/simulation_v2_pool.csv"
SIM_WIDTHS_FILE <- "analysis/simulation_v2_widths.csv"

sim_freeze_pool <- function() {
  cp <- simulation_design_pool()
  utils::write.csv(cp$pool, SIM_POOL_FILE, row.names = FALSE)
  utils::write.csv(data.frame(width = unname(cp$widths)), SIM_WIDTHS_FILE, row.names = FALSE)
  invisible(cp)
}

sim_frozen_pool <- function() {
  if (!all(file.exists(c(SIM_POOL_FILE, SIM_WIDTHS_FILE)))) {
    stop("No frozen design pool, run sim_freeze_pool() first.", call. = FALSE)
  }
  list(pool = utils::read.csv(SIM_POOL_FILE, stringsAsFactors = FALSE),
       widths = utils::read.csv(SIM_WIDTHS_FILE)$width)
}

# One entry per group of cells that share methods and replicate count.
sim_core_design <- function() {
  cp <- sim_frozen_pool()
  pool <- cp$pool
  widths <- round(cp$widths)
  cell <- function(fam, name, ..., pool. = pool) {
    args <- utils::modifyList(SIM_FAMILIES[[fam]], list(...))
    do.call(simulation_cell, c(args, list(pool = pool., widths = widths, name = paste0(name, "_", fam))))
  }
  cells <- function(fams, name, ...) lapply(fams, cell, name = name, ...)
  entry <- function(block, cells, methods, R) list(block = block, cells = cells, methods = methods, R = R)

  PROD   <- simulation_method("PROD")
  FILT   <- simulation_method("FILT", filter = TRUE)
  HIER   <- simulation_method("HIER", model = "hier")
  SHARED <- simulation_method("SHARED", model = "shared")
  ORIG   <- simulation_method("ORIG", model = "orig")
  HN     <- simulation_method("HN", custom_priors = list(tau_half_normal_scale = 0.5))
  OLD    <- simulation_method("OLDPRIOR", custom_priors = list(tau_half_normal_scale = 0))
  fam_method <- function(f) simulation_method(paste0("FAM-", f), family = SIM_FAMILIES[[f]]$dist)

  pool_S   <- pool[pool$type <= 3L, ]
  pool_I   <- pool[pool$type >= 4L, ]
  # mean and SD designs repeated until they are about half of the pool
  pool_msd <- rbind(pool, pool[rep(which(pool$type == 3L), 4L), ])
  short <- log(1.5)
  all_fams <- SIM_CORE_FAMILIES

  out <- list()
  add <- function(...) out[[length(out) + 1L]] <<- entry(...)

  # A-D, number of studies. Gamma only at D = 5 and 11. GG has no D = 25 cell,
  # its fits are the slowest. Every GG fit records the outcome of its gate.
  for (D in c(1L, 3L, 5L, 25L)) {
    fams <- setdiff(all_fams, c(if (D != 5L) "GA", if (D == 25L) "GG"))
    add("A-D", cells(fams, paste0("D", D), D = D), list(PROD), 100L)
  }
  base <- cells(all_fams, "D11")
  names(base) <- all_fams
  is_gg <- all_fams == "GG"
  add("A-D", base[!is_gg], list(PROD, FILT), 200L)
  add("A-D", base[is_gg], list(PROD), 200L)

  # M1, each family fitted to every family's base cell. GG as fitted family
  # is the PROD fit of the GG cell only.
  for (f in c("LN", "WB", "BM")) {
    add("M1", Filter(function(cl) cl$dist != SIM_FAMILIES[[f]]$dist, base), list(fam_method(f)), 100L)
  }
  add("M1", Filter(function(cl) cl$dist != "gamma", base), list(fam_method("GA")), 50L)

  # A-tau and the prior arms (tau = 0.45 is the base cell). OLDPRIOR is the
  # prior of the submitted analysis with the current likelihood.
  add("A-tau", cells(c("LN", "BH8"), "tau080", tau = 0.80), list(PROD), 100L)
  add("A-tau", c(cells(c("LN", "BH8"), "tau010", tau = 0.10), cells(c("LN", "BH8"), "tau025", tau = 0.25)),
      list(PROD, HN), 200L)
  add("HN", base[c("LN", "BH8")], list(HN), 200L)
  add("OLDPRIOR", c(base[c("LN", "WB", "BM")], cells("LN", "tau025", tau = 0.25), cells("LN", "D5", D = 5L)),
      list(OLD), 50L)

  # A-fmt and A-short. The C1 cells among them get ORIG, SHARED and HIER.
  c1 <- list(HIER, SHARED, ORIG)
  add("A-fmt", c(cells(c("LN", "BM", "BH8"), "Sonly", pool. = pool_S),
                 cells(c("LN", "BM", "BH8"), "Ionly", pool. = pool_I)), list(PROD), 100L)
  add("C1", cells(c("LN", "BM", "BH6F", "BHS"), "msd", pool. = pool_msd), c(list(PROD), c1), 200L)
  add("C1", cells("LN", "short", mu0 = short), c(list(PROD), c1), 200L)
  add("A-short", cells("WB", "short", mu0 = short), list(PROD), 100L)
  add("C1", base[c("LN", "BH8")], c1, 200L)

  # Burr XII at the moment boundary, all formats and mean and SD enriched
  add("B-bound", c(cells(c("BH5F", "BHS"), "D11"), cells("BH5F", "msd", pool. = pool_msd)), list(PROD), 100L)

  # M2, within-study mixture
  for (w in c(0.2, 0.4)) for (sh in c(0.3, 1)) {
    add("M2", cells(c("LN", "BH8"), sprintf("mix%02d-%03d", 100 * w, 100 * sh),
                    mix_weight = w, mix_shift = 0.7, mix_share = sh), list(PROD, FILT), 100L)
  }

  # M3, study-specific dispersion (omega = 0.3 for LN, WB and BM is the base
  # cell). Gamma at one level.
  for (om in c(0, 0.6)) {
    add("M3", cells(c("LN", "WB", "BM"), sprintf("om%02d", 10 * om), omega = om), list(HIER, SHARED), 100L)
  }
  add("M3", base[c("WB", "BM")], list(HIER, SHARED), 100L)
  add("M3", cells("GA", "om03", omega = 0.3), list(HIER, SHARED), 100L)

  # M4, week heaping and exposure windows
  add("M4", c(cells(c("LN", "BH8"), "heap", heap_prob = 0.5),
              cells(c("LN", "BH8"), "win3", window_days = 3),
              cells(c("LN", "BH8"), "win7", window_days = 7),
              cells(c("LN", "BH8"), "win1short", window_days = 1, mu0 = short)), list(PROD), 100L)

  # M5, right truncation
  for (sh in c(0.4, 1)) for (s in c(0.05, 0.15)) {
    add("M5", cells(c("LN", "BH8"), sprintf("trunc%03d-%02d", 100 * sh, 100 * s),
                    trunc_share = sh, trunc_tail = s), list(PROD), 100L)
  }

  # M6a, bias in summary studies, fitted to all, filtered, I only and S only
  for (b in c(0.15, 0.30)) {
    add("M6a", cells(c("LN", "BH8"), sprintf("bias%02d", 100 * b), bias_S = b),
        list(simulation_method("F"), FILT, simulation_method("I", subset = "I"),
             simulation_method("S", subset = "S")), 200L)
  }
  out
}

# Tasks of the design, with at most `max_R` replicates per cell.
sim_core_tasks <- function(design, models, out_dir, max_R = Inf, timeout_secs = 45 * 60,
                           retry_errors = FALSE, gg_timeout_secs = 60 * 60) {
  tasks <- list(); manifest <- NULL
  for (e in design) {
    new <- simulation_tasks(e$cells, SIM_FIRST_REPLICATE - 1L + seq_len(min(e$R, max_R)), e$methods, models, out_dir,
                            timeout_secs = timeout_secs, retry_errors = retry_errors)
    manifest <- rbind(manifest, attr(new, "manifest"))
    tasks <- c(tasks, lapply(new, function(t) {
      t$block <- e$block
      # generalised gamma fits are the slowest
      if (t$family == "gengamma") t$timeout_secs <- max(timeout_secs, gg_timeout_secs)
      t
    }))
  }
  # one cell and method can sit in two blocks (base cells), so keep the first
  tasks <- tasks[!duplicated(vapply(tasks, `[[`, character(1), "label"))]
  attr(tasks, "manifest") <- manifest[!duplicated(manifest$label), ]
  tasks
}

# Number of fits per block, family and method, for budgeting.
sim_core_counts <- function(design, max_R = Inf) {
  rows <- do.call(rbind, lapply(design, function(e) {
    R <- min(e$R, max_R)
    expand.grid(block = e$block, cell = vapply(e$cells, `[[`, character(1), "name"),
                method = vapply(e$methods, `[[`, character(1), "name"), R = R,
                stringsAsFactors = FALSE)
  }))
  rows <- rows[order(-rows$R), ]
  rows[!duplicated(rows[c("cell", "method")]), ]
}
