# Runs the WGCNA pipeline on the selected molecules in order, from the project folder:
#   Rscript scripts/6_wgcna_selected/run_all.R
# Settings live in 00_setup.R. Each step reads what the earlier ones saved, so any step can be rerun on its own.

source("scripts/6_wgcna_selected/00_setup.R")
steps <- c("01_filter_molecules", "02_clinical_traits", "03_prepare_matrices", "04_network", "05_module_traits",
           "06_cross_omics", "07_network_figures", "08_report_figures")
for (s in steps) {
  message("\n==== ", s)
  set.seed(SEED)
  source(file.path(PIPE, paste0(s, ".R")))
}
parts <- lapply(steps, function(s) c(paste("#", s), readLines(file.path(OUT, "summary", paste0(s, ".txt"))), ""))
writeLines(unlist(parts), file.path(OUT, "summary", "all_steps.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
message("done: ", file.path(OUT, "summary", "all_steps.txt"))
