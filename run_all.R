# Runs the whole analysis in the report, in order. From the project folder:
#   Rscript run_all.R              steps 1-3 (everything the report needs)
#   Rscript run_all.R --checks     also step 0, the descriptive omics data checks
# or open MESA_T2D_Project.Rproj in RStudio and source this file.
# Each step runs in its own R process and the run stops at the first step that fails.

checks <- "--checks" %in% commandArgs(trailingOnly = TRUE)
# Where the MESA files are (see README, "Getting the data"). Set MESA_DATA_DIR to keep them outside the project folder.
data_dir <- Sys.getenv("MESA_DATA_DIR", "data")
if (!dir.exists(data_dir)) stop("MESA data folder not found: ", normalizePath(data_dir, mustWork = FALSE),
                                ". Put the MESA files there or set MESA_DATA_DIR; see README.md, 'Getting the data'.")
Sys.setenv(MESA_DATA_DIR = data_dir)   # every step reads the same folder
rscript <- file.path(R.home("bin"), "Rscript")

steps <- list(
  list("0  omics data checks (optional)", "scripts/0_omics_data_checks/run_all.R", c(shQuote(data_dir), "output/omics_data_checks")),
  list("1  molecule selection (pooled logistic regression)", "scripts/1_molecule_selection/run_all.R", c(shQuote(data_dir), "output/molecule_selection")),
  list("2  T2D cohort: outcome tables and selected molecules per exam", "scripts/2_t2d_cohort/build_t2d_cohort.R", character()),
  list("3a supervised PCA (54 models)", "scripts/3_supervised_pca/run_supervised_pca.R", character()),
  list("3b model summary (Table 7, Figure 3)", "scripts/3_supervised_pca/summarize_models.R", character())
)
if (!checks) steps <- steps[-1]

for (s in steps) {
  cat("\n========== Step", s[[1]], "==========\n")
  t0 <- Sys.time()
  status <- system2(rscript, c(shQuote(s[[2]]), s[[3]]))
  if (status != 0) stop("Step ", s[[1]], " failed (", s[[2]], "); see the messages above")
  cat("Step", s[[1]], "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
writeLines(capture.output(sessionInfo()), file.path("output", "sessionInfo.txt"))
cat("\nAll steps finished. R session details: output/sessionInfo.txt\n")
