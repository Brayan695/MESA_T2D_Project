# targets pipeline for the clinical outcome tables and the T2D omics selection
# (same definitions as scripts/1_metadata/*.R). Run from the project folder: targets::tar_make()
# Definitions: scripts/1_metadata/README.md

library(targets)

tar_option_set(packages = c("readr", "dplyr", "data.table"))
tar_source(c("scripts/1_metadata/MESA_Metadata_Functions.R", "scripts/1_metadata/MESA_Omics_Functions.R"))

list(
  # raw MESA files (tracked so a new download reruns everything)
  tar_target(exam1_file, share_path("data", "Exam1Main"), format = "file"),
  tar_target(exam5_file, share_path("data", "Exam5Main"), format = "file"),
  tar_target(exam6_file, share_path("data", "Exam6Main"), format = "file"),
  tar_target(events_file, share_path("data", "EventsThruYear2022"), format = "file"),
  tar_target(olink_file, find_one("data/Proteomics_Olink_3K_SIDNO_All_20251210", "Protein_Clean.*\\.csv$"), format = "file"),
  tar_target(metab_files, unlist(lapply(OMICS_EXAMS, function(e) sapply(METAB_METHODS, function(m)
    list.files(metab_dir("data", m, e), full.names = TRUE)))), format = "file"),
  tar_target(selected_files, c("data/selected_proteins.csv", "data/selected_metabolites.csv"), format = "file"),

  # everyone
  tar_target(outcomes, {
    c(exam1_file, exam5_file, exam6_file, events_file)   # dependencies
    build_all_outcomes("data")
  }),
  tar_target(outcome_csvs, write_outcomes(outcomes, "output/patient_outcomes"), format = "file"),

  # T2D at each exam with a sample at that exam
  tar_target(selection, {
    c(olink_file, metab_files, selected_files)          # dependencies
    select_t2d_with_samples("data", outcomes)
  }),
  tar_target(outcome_csvs_t2d, write_outcomes(selection$outcomes, "output/patient_outcomes", suffix = "_T2D_Only"),
             format = "file"),
  tar_target(filtered_csvs, write_filtered(selection, "data/filtered"), format = "file")
)
