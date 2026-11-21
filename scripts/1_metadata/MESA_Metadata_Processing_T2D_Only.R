#====================================================
# T2D group with omics samples, per exam: outcome tables and selected molecules
# Run from the project folder: Rscript scripts/1_metadata/MESA_Metadata_Processing_T2D_Only.R
#
# T2D group as in Step 1 (molecule selection): the 746 with T2D at Exam 1 and the 608 new cases at Exam 5 or 6; once
# diabetic, diabetic at every later exam. Exam 1 file: the Exam 1 group; Exam 5: + new cases at Exam 5; Exam 6: + new
# cases at Exam 6. Each exam keeps those with a proteomics or metabolomics sample at that exam.
# Writes
#   output/patient_outcomes/Exam_{1,5,6}_Patient_Outcomes_T2D_Only.csv
#     SHARE ID NUMBER + the OUTCOME_FAMILIES columns (MESA_Omics_Functions.R), same names at every exam:
#     that exam's BMI, glucose, insulin, kidney disease, and events through 2022
#   output/patient_outcomes/Thru_Year_2022_Patient_Outcomes_T2D_Only.csv   events with days to event, everyone kept
#   data/filtered/{proteins,metabolites,samples}_E{1,5,6}.csv, molecule_key.csv, selection_counts.csv
#     samples_E*.csv also say when T2D was first seen (1, 5 or 6)
#     (+ not_found.csv when a selected metabolite is missing from an exam's files)
# Stops, saying what is missing, if an exam's samples or diabetes status cannot be found.
# Definitions: scripts/1_metadata/README.md
#====================================================

suppressPackageStartupMessages(library(data.table))
source("scripts/1_metadata/MESA_Metadata_Functions.R")
source("scripts/1_metadata/MESA_Omics_Functions.R")

data_dir = Sys.getenv("MESA_DATA_DIR", "data")
out_dir = Sys.getenv("MESA_OUTCOMES_DIR", file.path("output", "patient_outcomes"))
filtered_dir = file.path(data_dir, "filtered")

selection = select_t2d_with_samples(data_dir, build_all_outcomes(data_dir))

cat("T2D group: ", nrow(selection$cohort), " people (first seen at Exam 1: ", sum(selection$cohort$first_seen == 1),
    ", Exam 5: ", sum(selection$cohort$first_seen == 5), ", Exam 6: ", sum(selection$cohort$first_seen == 6), ")\n", sep = "")
cat("Kept per exam (counts only):\n")
print(selection$counts)
if (nrow(selection$not_found))
  cat(nrow(selection$not_found), "selected metabolite x exam combinations not found; see", file.path(filtered_dir, "not_found.csv"), "\n")
summarize_outcomes(selection$outcomes)
print(write_outcomes(selection$outcomes, out_dir, suffix = "_T2D_Only"))
print(write_filtered(selection, filtered_dir))
