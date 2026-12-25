

devtools::load_all()
# These simulation results predate the revised model (see POINT2_SIMULATION_DESIGN.md).
res_out    <- readRDS(paste0(here::here(),"/vignettes/new_simulation_results_all.rds"))
summary_res <- create_results_summary(res_out)
sim_fig <- plot_simulation_study_figure(summary_res)
ggsave("results/simulation_study_figure.pdf", sim_fig, width = 18, height = 17, units = "cm", device = cairo_pdf)

sim_fig2 <- plot_simulation_study_figure2(summary_res)
ggsave("results/simulation_study_figure2.pdf", sim_fig2, width = 10, height = 8, units = "in", device = cairo_pdf)
ggsave("results/simulation_study_figure2.png", sim_fig2, width = 10, height = 8, units = "in", dpi = 300)

si_fig <- plot_simulation_study_si_figure(summary_res)
ggsave("results/simulation_study_si_figure.pdf", si_fig, width = 12, height = 14, units = "in", device = cairo_pdf)

sens_fig <- plot_simulation_study_sens_figure(summary_res)
ggsave("results/simulation_study_sens_figure.pdf", sens_fig, width = 16, height = 17, units = "cm", device = cairo_pdf)


# Several GB, so reloaded only when the file has changed since it was last read.
results_file <- "results/main_results.rds"
if (!exists("all_results") || !exists("all_results_mtime") ||
    all_results_mtime != file.mtime(results_file)) {
  all_results       <- readRDS(results_file)
  all_results_mtime <- file.mtime(results_file)
}
# Always computed from the loaded fits, so the two cannot disagree.
mw <- compute_pathogen_model_bayes_factors(all_results)
saveRDS(mw, "results/model_weights.rds")
#fig <- plot_main_figure(all_results, model_weights = mw, show_title = FALSE)
#ggsave("results/main_figure.pdf", fig, width = 18, height = 17, units = "cm")

p <- plot_main_figure_split(all_results, 
                            model_weights = mw,
                            pathogen_highlights = list(MVD = c(23, 26)))

ggsave("results/main_figure.pdf", p, width = 25, height = 29, units = "cm")

# Map ---------------------------------------------------------------------
set.seed(1234)
s <- extract_dataset_summary()
table(s$pathogen)   # should show all 18 pathogens including Flu, Typhoid, Smallpox
p <- create_data_map(s,title= "Geographic distribution of incubation period datasets")
ggsave("results/map_figure.pdf", p, width = 25, height = 10, units = "cm")
print(p)


# Main text table ---------------------------------------------------------
devtools::load_all()
cat(generate_results_table(all_results, model_weights = mw))




# this is the data collected for SI:
cat(generate_data_table(c(list(
  EVD      = datasets_EVD,
  MVD      = datasets_MVD,
  Lassa    = datasets_Lassa,
  CCHF     = datasets_CCHF_extended,
  SARS     = datasets_SARS,
  MERS     = datasets_MERS,
  COVID_19 = datasets_COVID_19,
  Flu      = datasets_flu,
  RVF      = datasets_RVF,
  Zika     = datasets_Zika,
  Dengue   = datasets_Dengue,
  YFV      = datasets_YFV,
  Nipah    = datasets_Nipah,
  Mpox     = datasets_Mpox,
  Smallpox = datasets_Smallpox,
  Measles  = datasets_Measles,
  Cholera  = datasets_Cholera,
  Typhoid  = datasets_typhoid
), setNames(datasets_sensitivity,
            paste(names(datasets_sensitivity), "(sensitivity analysis only)")))))

# headline against the sensitivity analyses, for SI:
sens_table <- compute_sensitivity_table(all_results, model_weights = mw)
write.csv(sens_table, "results/sensitivity_table.csv", row.names = FALSE)
