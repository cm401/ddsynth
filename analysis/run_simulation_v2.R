# Runner of the simulation study (POINT2_SIMULATION_DESIGN.md section 12.8).
# Run from the repo root. A rerun resumes from the stored result files.
#   nohup Rscript analysis/run_simulation_v2.R 10 results/simulation_v2_pilot > sim_pilot.log 2>&1 &
# Arguments are the largest number of replicates per cell (default all), the
# output folder, and "retry" to run failed and cut-off tasks again.

devtools::load_all()
source("analysis/simulation_v2_design.R")

args    <- commandArgs(trailingOnly = TRUE)
MAX_R   <- if (length(args) >= 1L) as.numeric(args[1]) else Inf
OUT_DIR <- if (length(args) >= 2L) args[2] else "results/simulation_v2"
RETRY   <- length(args) >= 3L && args[3] == "retry"
RESERVE_CORES     <- 4
TASK_TIMEOUT_SECS <- 45 * 60

# Compile once, before any worker is forked.
rstan::rstan_options(auto_write = TRUE)
models <- list(
  hier   = rstan::stan_model("inst/stan/hierarchical_data_synthesis_summary_stats.stan"),
  shared = rstan::stan_model("inst/stan/hierarchical_data_synthesis_summary_stats_shared_phi.stan"),
  orig   = compile_original_model()
)

design <- sim_core_design()
tasks  <- sim_core_tasks(design, models, OUT_DIR, max_R = MAX_R, timeout_secs = TASK_TIMEOUT_SECS,
                         retry_errors = RETRY)
# long fits first, so the pool does not end on a few slow tasks
slow <- vapply(tasks, function(t) (t$family == "gamma") + t$method$filter, numeric(1))
# forced models after the production method, whose fit they can copy
forced <- vapply(tasks, function(t) t$method$model != "plan", logical(1))
tasks <- tasks[order(-slow, forced)]
message(length(tasks), " tasks to run, results in ", OUT_DIR)

t0 <- Sys.time()
run_simulation_tasks(tasks, reserve_cores = RESERVE_CORES)
message("Finished in ", round(as.numeric(Sys.time() - t0, units = "hours"), 2), " hours.")
