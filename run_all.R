# =============================================================================
# Run the whole iPOP practice analysis and the MESA simulation, in order.
# Each step lives in its own folder and reads its inputs from local paths,
# so this script copies each step's inputs into place before running it.
#
# Run from the repository root:  Rscript run_all.R
# Base R plus the recommended packages that ship with R (cluster, survival, nlme).
# =============================================================================
root = normalizePath(".")

run_step = function(folder, script) {
  message("\n==== ", folder, "/", script, " ====")
  old = setwd(file.path(root, folder)); on.exit(setwd(old))
  status = system2(file.path(R.home("bin"), "Rscript"), script)
  if (status != 0) stop("Step failed: ", folder, "/", script)
}
copy_in = function(from, to) {
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(from, to, overwrite = TRUE)) stop("Could not copy ", from, " to ", to)
}
copy_meta = function(folder) {
  for (f in list.files(file.path(root, "data", "meta"), full.names = TRUE))
    copy_in(f, file.path(root, folder, "meta", basename(f)))
}

# ---- 1. Data acquisition -------------------------------------------------------
run_step("01_data_acquisition", "download_iPOP_metabolome_proteome.R")  # Stanford portal
run_step("01_data_acquisition", "get_ipop_metadata.R")                  # subject + visit tables
hmp = file.path(root, "01_data_acquisition", "iPOP_HMP")
copy_in(file.path(hmp, "metabolome_log2.csv"), file.path(root, "data", "metabolome_log2.csv"))
copy_in(file.path(hmp, "proteome_log2.csv"),   file.path(root, "data", "proteome_log2.csv"))

# ---- 2. Metabolome cleaning ----------------------------------------------------
copy_in(file.path(root, "data", "metabolome_log2.csv"), file.path(root, "02_metabolome_cleaning", "metabolome_log2.csv"))
copy_meta("02_metabolome_cleaning")
run_step("02_metabolome_cleaning", "metabolome_next_steps.R")

# ---- 3. Suzuki-style clustering (metabolites + proteins) ------------------------
s3 = "03_suzuki_style_clustering"
copy_in(file.path(root, "02_metabolome_cleaning", "results", "metabolome_log2_clean.csv"), file.path(root, s3, "data", "metabolome_log2_clean.csv"))
copy_in(file.path(root, "data", "proteome_log2.csv"), file.path(root, s3, "data", "proteome_log2.csv"))
copy_meta(s3)
run_step(s3, "suzuki_style_clustering.R")
run_step(s3, "plot_clusters_labeled.R")
run_step(s3, "plot_proteomics_view.R")

# ---- 4. Follow-up checks (Dr. Wood's feedback) ----------------------------------
s4 = "04_followup_checks"
copy_in(file.path(root, "data", "metabolome_log2.csv"), file.path(root, s4, "data", "metabolome_log2_raw.csv"))
copy_in(file.path(root, "data", "proteome_log2.csv"),   file.path(root, s4, "data", "proteome_log2.csv"))
copy_in(file.path(root, s3, "results", "suzuki_style_results.rds"), file.path(root, s4, "data", "suzuki_style_results.rds"))
copy_meta(s4)
run_step(s4, "ipop_followup_checks.R")

# ---- 5. MESA pipeline tested on simulated data (no real data needed) ------------
run_step("05_mesa_pipeline_simulation", "run_simulation.R")

message("\nAll steps finished. Results are in each step's results/ folder.")
